"""``nbreg ..., irr``: a count model too, so Stata labels it ``IRR`` and adds a second note.

Round 198 fixed the label for ``poisson`` by checking ``_stata_command.startswith("poisson")``. ``nbreg`` is a count
model with the same transform and was left behind -- it printed "Odds ratio" and "baseline odds".

MEASURED on StataNow 19.5::

    nbreg yn x, irr
      yn |        IRR   Std. err.      z    P>|z|     [95% conf. interval]
    x    |   1.431865   .0767746     6.70   0.000     1.289026    1.590531
    _cons|   1.310806   .0744734     4.76   0.000     1.172674    1.465209
    -------------+----------------------------------------------------------------
    /lnalpha |  -14.44923   447.8617                      -892.242    863.3435
    -------------+----------------------------------------------------------------
    alpha    |   5.31e-07   .0002376                             0           .
    Note: Estimates are transformed only in the first equation to incidence-rate
          ratios.
    Note: _cons estimates baseline incidence rate.

TWO NOTES, AND THE HYPHEN MATTERS: the first says "incidence-rate" hyphenated, while the `poisson` form's single note
says "baseline incidence rate" unhyphenated. Both are reproduced.

THE DISPERSION ROW IS NOT TRANSFORMED. `/lnalpha` keeps its raw -14.44923 (ours: -13.71764) and `alpha` is exp of it;
exponentiating the printed row the way the coefficients are would be wrong.

WHY THE COEFFICIENT DIFFERS SLIGHTLY. Ours is 0.35896107 against Stata's ln(1.431865) = 0.35897779, a 1.7e-5 gap.
That is a STOPPING POINT difference on a surface where /lnalpha runs from -13.7 to -14.45 (both essentially at the
alpha -> 0 boundary), not a likelihood difference -- the same category recorded for the 300-row fixture in section
13.198. The label is what this round claims; the coefficients are recorded, not pinned to Stata's digits.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

IRR_NOTE = "Note: _cons estimates baseline incidence rate."
TRANSFORM_NOTE = "Note: Estimates are transformed only in the first equation to incidence-rate"


def _frame(seed: int = 4401, n: int = 250) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    return pd.DataFrame({"yn": rng.poisson(np.exp(0.3 + 0.4 * x)).astype(float), "x": x})


def _fit(**kwargs):
    return ws.NegativeBinomial.from_formula("yn ~ x", _frame()).fit(**kwargs)


def _text(**kwargs) -> str:
    return str(_fit(**kwargs).summary())


def test_the_header_is_irr_not_odds_ratio() -> None:
    """THE FIX. `nbreg` is a count model, so its exponentiated view is an incidence-rate ratio."""

    text = _text(eform=True)
    assert "IRR" in text
    assert "Odds ratio" not in text


def test_the_baseline_note_names_the_incidence_rate() -> None:
    text = _text(eform=True)
    assert IRR_NOTE in text
    assert "baseline odds" not in text


def test_the_transform_note_is_also_present_and_hyphenated() -> None:
    """Stata prints a SECOND note here, and spells "incidence-rate" with a hyphen -- unlike the poisson form."""

    text = _text(eform=True)
    assert TRANSFORM_NOTE in text


def test_the_dispersion_row_is_not_transformed() -> None:
    """`/lnalpha` stays on its raw scale, exactly as `/cut` does in the ordered models. Exponentiating the printed
    row the way the coefficients are would be wrong, and it is the row most likely to be swept up by a blanket
    transform."""

    result = _fit(eform=True)
    names = [str(n) for n in result.param_names]
    assert "/lnalpha" in names
    index = names.index("/lnalpha")
    raw = float(np.asarray(result.params, dtype=float)[index])
    text = _text(eform=True)
    printed = [
        float(line.split("|", 1)[1].split()[0])
        for line in text.split("\n")
        if "/lnalpha" in line and "|" in line
    ]
    assert printed, "the /lnalpha row must be in the table"
    # The printed value equals the RAW coefficient, not exp() of it.
    assert printed[0] == pytest.approx(raw, rel=1e-3)
    assert printed[0] != pytest.approx(float(np.exp(raw)), rel=1e-3)


def test_poisson_keeps_its_single_note() -> None:
    """The contrast that stops a blanket "add both notes everywhere": poisson prints ONE note, without the hyphen."""

    rng = np.random.default_rng(4401)
    frame = pd.DataFrame(
        {"yn": rng.poisson(np.exp(0.3 + 0.4 * rng.normal(size=250))).astype(float), "x": rng.normal(size=250)}
    )
    text = str(ws.Poisson.from_formula("yn ~ x", frame).fit(eform=True).summary())
    assert IRR_NOTE in text
    assert TRANSFORM_NOTE not in text


def test_without_the_option_the_header_is_coefficient() -> None:
    text = _text()
    assert "Coefficient" in text
    assert "IRR" not in text


def test_the_option_does_not_move_the_estimates() -> None:
    plain = np.asarray(_fit().params, dtype=float)
    viewed = np.asarray(_fit(eform=True).params, dtype=float)
    np.testing.assert_allclose(plain, viewed, rtol=0.0, atol=0.0)


def test_the_first_column_is_exp_of_the_coefficient() -> None:
    """The definition, independent of Stata's digits: the printed ratio is exp(b) for the slope."""

    result = _fit(eform=True)
    names = [str(n) for n in result.param_names]
    slope = float(np.asarray(result.params, dtype=float)[names.index("x")])
    text = _text(eform=True)
    printed = [
        float(line.split("|", 1)[1].split()[0])
        for line in text.split("\n")
        if line.strip().startswith("x |") and "|" in line
    ]
    assert printed[0] == pytest.approx(float(np.exp(slope)), rel=1e-6)
