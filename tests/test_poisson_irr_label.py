"""``poisson ..., irr``: the numbers were right and the WORD was wrong.

Round 186 gave ``_DiscreteBase.fit`` an ``eform`` flag that set ``_odds_ratio``, and the values it produced for a
Poisson fit were already exactly Stata's: 1.431841 / .0767774 / 6.69. But the header said "Odds ratio" and the
closing note said "baseline odds", where Stata says **"IRR"** and **"baseline incidence rate"**.

MEASURED on StataNow 19.5::

    poisson yn x, irr     yn |  IRR   Std. err. ...   x 1.431841 .0767774 6.69   _cons 1.310677 .0744696 4.76
                          Note: _cons estimates baseline incidence rate.

    mlogit yo x, rr       yo |  RRR   Std. err. ...
                          Note: _cons estimates baseline relative risk for each outcome.

    logit yb x, or        yb | Odds ratio ...
                          Note: _cons estimates baseline odds.

All three exponentiate the estimate, its standard error and both endpoints and leave z and p alone. **The arithmetic
cannot distinguish them; only the word can.** That is why ``_eform_label`` now carries the header TEXT rather than a
boolean, and why ``_eform_note`` carries the closing sentence: a shared transform with a model-specific name.

WHY THIS MATTERS MORE THAN COSMETICS: an "Odds ratio" header on a count model invites the wrong sentence in a write-up
-- "a one-unit increase multiplies the odds by 1.43" is not what a Poisson coefficient means. The number is right and
the interpretation it invites is wrong.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `poisson yn x, irr`, order (x, _cons): (estimate, se, z).
STATA_IRR = {
    "x": (1.431841, 0.0767774, 6.69),
    "_cons": (1.310677, 0.0744696, 4.76),
}
IRR_NOTE = "Note: _cons estimates baseline incidence rate."
ODDS_NOTE = "Note: _cons estimates baseline odds."


def _count_frame(seed: int = 4401, n: int = 250) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    return pd.DataFrame({"yn": rng.poisson(np.exp(0.3 + 0.4 * x)).astype(float), "x": x})


def _binary_frame(seed: int = 4401, n: int = 250) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    return pd.DataFrame({"yb": (rng.uniform(size=n) < 0.5).astype(float), "x": x})


def _rows(text: str) -> dict[str, tuple[float, ...]]:
    rows = {}
    for line in text.split("\n"):
        if "|" not in line:
            continue
        name, rest = line.split("|", 1)
        pieces = rest.split()
        if len(pieces) < 3:
            continue
        try:
            rows[name.strip()] = tuple(float(piece) for piece in pieces[:3])
        except ValueError:
            continue
    return rows


def test_the_header_is_irr_not_odds_ratio() -> None:
    """THE FIX. Round 186 made the values correct and left the label as the logit one."""

    text = str(ws.Poisson.from_formula("yn ~ x", _count_frame()).fit(eform=True).summary())
    assert "IRR" in text
    assert "Odds ratio" not in text


def test_the_closing_note_says_incidence_rate() -> None:
    """The note names what the constant means on the exponentiated scale; "odds" is a different quantity."""

    text = str(ws.Poisson.from_formula("yn ~ x", _count_frame()).fit(eform=True).summary())
    assert IRR_NOTE in text
    assert ODDS_NOTE not in text


def test_the_values_were_already_right_and_stay_right() -> None:
    """Pinned so a future label change cannot disturb the arithmetic -- round 186 had these exact numbers."""

    rows = _rows(str(ws.Poisson.from_formula("yn ~ x", _count_frame()).fit(eform=True).summary()))
    for name, expected in STATA_IRR.items():
        assert rows[name][0] == pytest.approx(expected[0], rel=1e-6), name
        assert rows[name][1] == pytest.approx(expected[1], rel=1e-4), name
        assert rows[name][2] == pytest.approx(expected[2], abs=0.02), name


def test_logit_keeps_its_own_label_and_note() -> None:
    """The contrast: same transform, different word. A fix that renamed everything would break this."""

    text = str(ws.Logit.from_formula("yb ~ x", _binary_frame()).fit(eform=True).summary())
    assert "Odds ratio" in text
    assert "IRR" not in text
    assert ODDS_NOTE in text
    assert IRR_NOTE not in text


def test_the_label_is_a_string_on_the_result() -> None:
    """`_eform_label` carries text, not a flag -- the mechanism that lets one transform have several names."""

    result = ws.Poisson.from_formula("yn ~ x", _count_frame()).fit(eform=True)
    assert getattr(result, "_eform_label", None) == "IRR"


def test_without_the_option_the_header_is_coefficient() -> None:
    text = str(ws.Poisson.from_formula("yn ~ x", _count_frame()).fit().summary())
    assert "Coefficient" in text
    assert "IRR" not in text


def test_the_option_does_not_move_the_estimates() -> None:
    plain = ws.Poisson.from_formula("yn ~ x", _count_frame()).fit()
    viewed = ws.Poisson.from_formula("yn ~ x", _count_frame()).fit(eform=True)
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(viewed.params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )
