"""``lrtest ..., df(#) / stats``: override the printed degrees of freedom, or append the information criteria.

Section 9.4 recorded both options as missing. They are implemented this round.

MEASURED on StataNow 19.5 (300 rows, ``y ~ x1 + x2`` against ``y ~ x1``)::

    lrtest big
        LR chi2(1) =  19.71        Prob > chi2 = 0.0000

    lrtest big, df(5)
        LR chi2(5) =  19.71        Prob > chi2 = 0.0014

    lrtest big, stats
        LR chi2(1) =  19.71        Prob > chi2 = 0.0000
        (then an estat ic table:)
           Model |          N   ll(null)  ll(model)      df        AIC        BIC
               . |        300  -474.4381  -433.2814       2   870.5628   877.9704
             big |        300  -474.4381  -423.4284       3   852.8568   863.9682

``df(#)`` OVERRIDES THE HEADER AND THE P-VALUE BUT NOT THE STATISTIC -- 19.71 in all three forms. That is the whole
subtlety: the option exists for models whose parameter count cannot be read off the coefficient list, so it changes
what the statistic is compared against, not the statistic. Recomputing the statistic from the new df would be wrong,
and so would leaving the p-value at the old df's value.

``stats`` is Stata's ``estat ic`` for the two models side by side, with the same AIC/BIC arithmetic as ``estat ic``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA_STATISTIC = 19.71
STATA_P_DF1 = 0.0000
STATA_P_DF5 = 0.0014
STATA_IC_ROWS = [
    (300, -474.4381, -433.2814, 2, 870.5628, 877.9704),
    (300, -474.4381, -423.4284, 3, 852.8568, 863.9682),
]


def _models():
    rng = np.random.default_rng(4401)
    n = 300
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = 1.0 + 0.5 * x1 + 0.3 * x2 + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x1": x1, "x2": x2})
    return (
        ws.Regress.from_formula("y ~ x1 + x2", frame).fit(),
        ws.Regress.from_formula("y ~ x1", frame).fit(),
    )


def test_df_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    big, small = _models()
    assert big.lrtest(small, df=5).df == 5.0


def test_the_statistic_is_unchanged_by_df() -> None:
    """19.71 in every form -- this is what separates `df(#)` from re-testing."""

    big, small = _models()
    for override in (None, 2, 5, 10):
        reported = big.lrtest(small, df=override)
        assert reported.statistic == pytest.approx(STATA_STATISTIC, abs=0.005)


def test_the_p_value_is_recomputed_from_the_new_df() -> None:
    """0.0014 at df = 5 against 0.0000 at df = 1. Keeping the old p would make the table self-contradictory."""

    big, small = _models()
    assert big.lrtest(small, df=5).pvalue == pytest.approx(STATA_P_DF5, abs=5e-5)
    assert big.lrtest(small).pvalue < 5e-5


def test_the_header_shows_the_overridden_df() -> None:
    big, small = _models()
    assert "LR chi2(5) = " in str(big.lrtest(small, df=5))


def test_without_the_override_the_degrees_of_freedom_are_the_difference() -> None:
    """The default must still come from the parameter counts."""

    big, small = _models()
    assert big.lrtest(small).df == 1.0


def test_stats_is_accepted() -> None:
    big, small = _models()
    assert "information criterion" in str(big.lrtest(small, stats=True))


def test_the_information_criteria_match_stata() -> None:
    """Read the numbers out of the rendered block, not the objects."""

    big, small = _models()
    text = str(big.lrtest(small, stats=True))
    for row in STATA_IC_ROWS:
        for value in row[1:]:
            formatted = f"{value:.7g}" if abs(value) not in (300.0,) else "300"
            assert formatted in text, (value, formatted)


def test_the_stats_block_has_two_rows() -> None:
    big, small = _models()
    text = str(big.lrtest(small, stats=True))
    ic_rows = [
        line
        for line in text.split("\n")
        if "|" in line and "Model" not in line and "---" not in line and "LR chi2" not in line
    ]
    assert len(ic_rows) == 2


def test_the_ll_null_cell_is_shared() -> None:
    """Both models were fit against the same constant-only model, so ll(null) is the same on both rows."""

    big, small = _models()
    text = str(big.lrtest(small, stats=True))
    ic_rows = [
        line
        for line in text.split("\n")
        if "|" in line and "Model" not in line and "---" not in line and "LR chi2" not in line
    ]
    left = [row.split("|", 1)[1].split()[1] for row in ic_rows]
    assert left[0] == left[1]


def test_the_block_still_prints_without_stats() -> None:
    big, small = _models()
    text = str(big.lrtest(small))
    assert "information criterion" not in text
    assert "LR chi2(1) = " in text


def test_both_options_together() -> None:
    """`df()` affects the test; `stats` appends a block. They do not interact."""

    big, small = _models()
    text = str(big.lrtest(small, df=5, stats=True))
    assert "LR chi2(5) = " in text
    assert "information criterion" in text
    assert "870.5628" in text


def test_the_aic_arithmetic_is_the_estat_ic_formula() -> None:
    """Verified arithmetically, independent of the transcription: AIC = -2 ll + 2k and BIC = -2 ll + ln(N) k."""

    big, small = _models()
    reported = big.lrtest(small, stats=True)
    for loglike, k, expected_aic, expected_bic in (
        (reported.ll_restricted, reported.k_restricted, 870.5628, 877.9704),
        (reported.ll_unrestricted, reported.k_unrestricted, 852.8568, 863.9682),
    ):
        aic = -2.0 * loglike + 2.0 * k
        bic = -2.0 * loglike + float(np.log(reported.nobs)) * k
        assert aic == pytest.approx(expected_aic, abs=5e-4)
        assert bic == pytest.approx(expected_bic, abs=5e-4)
