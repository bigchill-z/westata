"""``ologit ..., or``: the transform was computed and then never printed, and ``oprobit`` must refuse it.

Two defects in one option, found by checking what the ordered family does with the parameter it accepts.

**1. ``ologit ..., or`` DID NOTHING.** ``_apply_ordered_or_display`` filled ``result.or_b`` / ``or_se`` / ``or_ci``
and then no renderer read them, so the table came out identical to the plain fit. MEASURED on StataNow 19.5::

    yo     | Odds ratio   Std. err.      z    P>|z|     [95% conf. interval]
    x      |   1.878549   .2206464     5.37   0.000     1.492258    2.364836
    -------------+----------------------------------------------------------------
    /cut1  |   -1.16544   .1384932                     -1.436881   -.8939978
    /cut2  |   1.007887   .1342048                      .7448504    1.270924

    Note: Estimates are transformed only in the first equation to odds ratios.

Ours now reproduces every digit, including the note.

**2. ``oprobit ..., or`` WAS ACCEPTED BUT STAT AS REJECTS IT.** ``_Ordered.fit`` is shared, so the probit subclass
inherited the option and rendered an "Odds ratio" header -- on a model whose link has no odds. MEASURED:

    ologit yo x, or        ACCEPTED
    oprobit yo x, or       r(198) "option or not allowed"
    oprobit yo x, eform    r(198) "option eform not allowed"

Offering an option the reference implementation refuses is not extra capability, it is a way to report a quantity
that does not exist.

WHY THE CUT ROWS ARE THE LOAD-BEARING ASSERTION: Stata transforms ONLY the regressor rows. Applying exp() to every
row would print e^-1.17 = .31 where Stata prints -1.16544 -- and a threshold on an odds scale looks like a number, so
nothing downstream would flag it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, `ologit yo x, or`.
STATA_OR = (1.878549, 0.2206464, 5.37, 1.492258, 2.364836)
#: The cut points, UNTRANSFORMED.
STATA_CUTS = {
    "/cut1": (-1.16544, 0.1384932, -1.436881, -0.8939978),
    "/cut2": (1.007887, 0.1342048, 0.7448504, 1.270924),
}
NOTE = "Note: Estimates are transformed only in the first equation to odds ratios."


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = np.digitize(0.4 * x + rng.normal(size=n), bins=[-0.6, 0.6]).astype(float) + 1
    return pd.DataFrame({"yo": y, "x": x})


def _fit(**kwargs):
    return ws.OrderedLogit.from_formula("yo ~ x", _frame()).fit(**kwargs)


def _rows(text: str) -> dict[str, tuple[float, ...]]:
    rows = {}
    for line in text.split("\n"):
        if "|" not in line:
            continue
        name, rest = line.split("|", 1)
        pieces = rest.split()
        if len(pieces) < 2:
            continue
        key = name.strip()
        try:
            rows[key] = tuple(float(piece) for piece in pieces[:5])
        except ValueError:
            continue
    return rows


def test_or_now_changes_the_output() -> None:
    """THE FIRST FIX. Before it, `fit(or_=True)` and `fit()` produced byte-identical tables."""

    assert str(_fit().summary()) != str(_fit(or_=True).summary())


def test_the_header_becomes_odds_ratio() -> None:
    assert "Odds ratio" in str(_fit(or_=True).summary())


def test_the_regressor_row_matches_stata() -> None:
    rows = _rows(str(_fit(or_=True).summary()))
    observed = rows["x"]
    assert observed[0] == pytest.approx(STATA_OR[0], rel=1e-5)
    assert observed[1] == pytest.approx(STATA_OR[1], rel=1e-5)
    assert observed[2] == pytest.approx(STATA_OR[2], abs=0.02)


def test_the_cut_points_are_not_transformed() -> None:
    """THE LOAD-BEARING ASSERTION. Stata leaves the thresholds on their raw scale; exponentiating them would print
    .31 where it prints -1.16544."""

    rows = _rows(str(_fit(or_=True).summary()))
    for name, expected in STATA_CUTS.items():
        observed = rows[name]
        assert observed[0] == pytest.approx(expected[0], rel=1e-5), name
        assert observed[1] == pytest.approx(expected[1], rel=1e-5), name


def test_the_cut_points_are_negative_where_the_odds_scale_would_hide_it() -> None:
    """/cut1 is negative on the raw scale and would have to be positive after exp(). Its sign is what distinguishes
    a correct implementation from one that transformed every row."""

    rows = _rows(str(_fit(or_=True).summary()))
    assert rows["/cut1"][0] < 0.0
    assert rows["/cut2"][0] > 0.0


def test_the_closing_note_is_present() -> None:
    assert NOTE in str(_fit(or_=True).summary())


def test_there_is_no_baseline_odds_note() -> None:
    """That note belongs to the single-equation odds models; an ordered fit has no `_cons` to describe."""

    assert "baseline odds" not in str(_fit(or_=True).summary())


def test_the_estimates_are_unchanged_by_the_option() -> None:
    plain = _fit()
    viewed = _fit(or_=True)
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(viewed.params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_probit_refuses_or_like_stata() -> None:
    """THE SECOND FIX. Stata returns r(198) 'option or not allowed'; the shared `_Ordered.fit` used to accept it and
    print an Odds-ratio header on a link that has no odds."""

    with pytest.raises(UnsupportedError, match="oprobit"):
        ws.OrderedProbit.from_formula("yo ~ x", _frame()).fit(or_=True)


def test_probit_still_fits_without_the_option() -> None:
    """The refusal must not break the supported path."""

    result = ws.OrderedProbit.from_formula("yo ~ x", _frame()).fit()
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_probit_header_stays_coefficient() -> None:
    text = str(ws.OrderedProbit.from_formula("yo ~ x", _frame()).fit().summary())
    assert "Coefficient" in text
    assert "Odds ratio" not in text
