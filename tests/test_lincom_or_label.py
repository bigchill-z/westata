"""``lincom ..., or``: two defects the flag exposed -- the standard error stayed untransformed, and the header lied.

Section 9.3 recorded ``lincom``'s ``or``/``hr``/``shr``/``irr``/``rr`` label variants as missing while noting
``eform`` itself worked. Checking it found ``eform`` did NOT work correctly.

MEASURED on StataNow 19.5 (``logit ybin x`` then ``lincom x`` and ``lincom x, or``)::

     lincom x         ybin | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
                       (1) |   .6215858   .1394829     4.46   0.000     .3482044    .8949672

     lincom x, or     ybin | Odds ratio   Std. err.      z    P>|z|     [95% conf. interval]
                       (1) |   1.861878   .2597001     4.46   0.000     1.416522    2.447256

**DEFECT 1: THE STANDARD ERROR WAS NOT EXPONENTIATED.** ``.2597001 = .1394829 * 1.861878`` -- the delta method's
``se(exp(b)) = exp(b) * se(b)``. Leaving it raw printed a standard error of .1394829 beside an estimate of 1.861878,
which reads as z = 13.35 where Stata prints 4.46.

**DEFECT 2: THE HEADER STILL SAID "Coefficient".** And it is LEFT-aligned at column 15, not right-aligned into the
``Coefficient`` field: ``Odds ratio`` starts where the longer word started, and the following columns stay put.

**DEFECT 3, found while fixing 2: the rebuild dropped the response name.** The ``eform`` branch constructs a new
result object and lost ``response_name``, so the left column went empty and every column shifted one place.

``z`` AND ``p`` ARE UNCHANGED in both forms -- they come from the untransformed pair, exactly as in ``logit ..., or``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `logit ybin x`: (estimate, se, z) untransformed and exponentiated.
STATA_RAW = (0.6215858, 0.1394829, 4.46)
STATA_OR = (1.861878, 0.2597001, 4.46)


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    return pd.DataFrame({"ybin": (0.3 + 0.5 * x + rng.normal(size=n) > 0).astype(float), "x": x})


def _fit():
    return ws.Logit.from_formula("ybin ~ x", _frame()).fit()


def _header(text: str) -> str:
    return next(line for line in text.split("\n") if "Std. err." in line)


def _row(text: str) -> str:
    return next(line for line in text.split("\n") if "(1) |" in line)


def test_the_raw_values_match_stata() -> None:
    text = str(_fit().lincom("x"))
    # Stata omits the leading zero, so `.6215858` is the form that appears -- formatting the value with `:.7f`
    # would look for "0.6215858" and fail against a correct table.
    assert ".6215858" in text
    assert ".1394829" in text


def test_the_estimate_is_exponentiated() -> None:
    row = _row(str(_fit().lincom("x", eform=True)))
    printed = float(row.split("|", 1)[1].split()[0])
    assert printed == pytest.approx(STATA_OR[0], abs=5e-7)


def test_the_standard_error_is_exponentiated_too() -> None:
    """DEFECT 1. It printed .1394829 -- the untransformed value -- beside a transformed estimate."""

    row = _row(str(_fit().lincom("x", eform=True)))
    printed = float(row.split("|", 1)[1].split()[1])
    assert printed == pytest.approx(STATA_OR[1], abs=5e-7)
    # And explicitly the delta-method product, so the relation is pinned rather than one number.
    assert printed == pytest.approx(STATA_OR[0] * STATA_RAW[1], rel=1e-6)


def test_the_statistic_is_unchanged_by_eform() -> None:
    """`z` comes from the UNtransformed pair; a table that recomputed it from the ratio would print 13.35."""

    row = _row(str(_fit().lincom("x", eform=True)))
    printed = float(row.split("|", 1)[1].split()[2])
    assert printed == pytest.approx(STATA_OR[2], abs=0.02)
    assert printed != pytest.approx(STATA_OR[0] / STATA_OR[1], rel=1e-3)


def test_the_header_says_odds_ratio() -> None:
    """DEFECT 2."""

    assert "Odds ratio" in _header(str(_fit().lincom("x", eform=True)))
    assert "Coefficient" not in _header(str(_fit().lincom("x", eform=True)))


def test_the_default_header_is_unchanged() -> None:
    header = _header(str(_fit().lincom("x")))
    assert "Coefficient" in header
    assert "Odds ratio" not in header


def test_the_response_name_survives_the_rebuild() -> None:
    """DEFECT 3. The `eform` branch builds a new result and had dropped `response_name`, emptying the left column."""

    header = _header(str(_fit().lincom("x", eform=True)))
    assert "ybin" in header


def test_the_header_matches_stata_column_for_column() -> None:
    """`Odds ratio` is LEFT-aligned at column 15 -- it does not get right-aligned into the `Coefficient` field."""

    header = _header(str(_fit().lincom("x", eform=True)))
    assert header.index("Odds ratio") == 15
    assert header.index("|") == 13


def test_the_whole_block_matches_stata() -> None:
    """The two content lines, compared as text: this is the claim the round makes."""

    lines = str(_fit().lincom("x", eform=True)).split("\n")
    header = next(line for line in lines if "Std. err." in line)
    row = next(line for line in lines if "(1) |" in line)
    assert header == (
        "        ybin | Odds ratio   Std. err.      z    P>|z|     [95% conf. interval]"
    )
    assert row == (
        "         (1) |   1.861878   .2597001     4.46   0.000     1.416522    2.447256"
    )


def test_the_interval_is_exp_of_the_untransformed_bounds() -> None:
    """Arithmetic rather than transcription: exp(b +/- z*se) from the raw pair."""

    from scipy import stats

    z = float(stats.norm.ppf(0.975))
    estimate, std_err, _ = STATA_RAW
    lower = float(np.exp(estimate - z * std_err))
    upper = float(np.exp(estimate + z * std_err))
    row = _row(str(_fit().lincom("x", eform=True)))
    pieces = row.split("|", 1)[1].split()
    assert float(pieces[4]) == pytest.approx(lower, abs=5e-6)
    assert float(pieces[5]) == pytest.approx(upper, abs=5e-6)


def test_eform_does_not_change_the_estimates() -> None:
    """The option is presentational: point estimates and the covariance are identical."""

    raw = _fit().lincom("x")
    viewed = _fit().lincom("x", eform=True)
    assert float(viewed.estimate) == pytest.approx(float(np.exp(float(raw.estimate))), rel=1e-12)
