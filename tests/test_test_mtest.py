"""``test ..., mtest()``: per-restriction tests with multiplicity-adjusted p-values.

Audit 9.3 listed `mtest` under the `test` command's unimplemented options. It is implemented now, and the
non-obvious part was not the adjustment -- that helper already existed for `estat hettest, mtest()` -- but the
RESTRICTION SPLITTING.

MEASURED on StataNow 19.5 (`regress y x1 x2 x3; test x1 x2 x3, mtest(bonferroni)`):

       |   F(df,196)     df      p > F
    (1) |       70.00      1     0.0000*
    (2) |        9.06      1     0.0089*
    (3) |       21.01      1     0.0000*
    All |       33.30      3     0.0000

Ours: F = 70.0039 / 9.0605 / 21.0074 with adjusted p = 0.0000 / 0.0089 / 0.0000, joint F = 33.3044.

THE SPLITTING PROBLEM. `test x1 x2 x3` is ONE joint hypothesis but THREE restrictions, and the existing
expander collapses it to one spec because it only splits on commas -- correct for the joint test, wrong for
the per-restriction table. The first version of this implementation produced a single row whose statistic was
the joint F, i.e. it silently reported the joint test three times rather than once per restriction. Splitting
a bare coefficient list on whitespace (and a comma list on commas) is the rule Stata applies.

THE ADJUSTMENT IS SHARED. `adjust_pvalues` is the same helper `estat hettest, mtest()` calls, so the four
methods (bonferroni, holm, sidak, noadjust) cannot drift between the two commands. A second implementation
would eventually disagree with the first, which is the failure mode this project has recorded for the
numerical-Hessian copies (R6.1).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "rows": [(70.00, 0.0000), (9.06, 0.0089), (21.01, 0.0000)],
    "joint": 33.30,
}


def _fit():
    rng = np.random.default_rng(4401)
    n = 200
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    x3 = rng.normal(size=n)
    y = 1.0 + 0.5 * x1 - 0.3 * x2 + 0.2 * x3 + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x1": x1, "x2": x2, "x3": x3})
    return ws.Regress.from_formula("y ~ x1 + x2 + x3", frame).fit()


def test_the_restrictions_produce_one_row_each() -> None:
    """THE SPLITTING FIX. The first version produced ONE row carrying the joint statistic, which looked like
    a working table and was a silent duplicate."""

    out = _fit().test("x1 x2 x3", mtest="bonferroni")
    assert len(out["rows"]) == 3


def test_each_statistic_matches_stata() -> None:
    out = _fit().test("x1 x2 x3", mtest="bonferroni")
    for row, (statistic, _) in zip(out["rows"], STATA["rows"]):
        assert row["statistic"] == pytest.approx(statistic, rel=0.01), row["restriction"]


def test_each_adjusted_p_value_matches_stata() -> None:
    """Bonferroni is the sharpest check: 0.00296 * 3 = 0.0089 exactly, and Stata prints 0.0089."""

    out = _fit().test("x1 x2 x3", mtest="bonferroni")
    for row, (_, adjusted) in zip(out["rows"], STATA["rows"]):
        assert row["pvalue_adjusted"] == pytest.approx(adjusted, abs=5e-5), row["restriction"]


def test_the_joint_test_is_unchanged() -> None:
    """`mtest` adds a table; it must not alter the joint hypothesis."""

    out = _fit().test("x1 x2 x3", mtest="bonferroni")
    assert float(out["joint"].statistic) == pytest.approx(STATA["joint"], rel=0.01)
    plain = _fit().test("x1 x2 x3")
    assert float(out["joint"].statistic) == pytest.approx(float(plain.statistic), rel=1e-12)


def test_bonferroni_is_the_unadjusted_value_times_the_count() -> None:
    """The arithmetic, asserted directly so a wrong adjustment length cannot hide behind a plausible table."""

    out = _fit().test("x1 x2 x3", mtest="bonferroni")
    for row in out["rows"]:
        assert row["pvalue_adjusted"] == pytest.approx(
            min(1.0, row["pvalue"] * len(out["rows"])), abs=1e-12
        )


def test_the_noadjust_method_leaves_p_values_alone() -> None:
    out = _fit().test("x1 x2 x3", mtest="noadjust")
    for row in out["rows"]:
        assert row["pvalue_adjusted"] == pytest.approx(row["pvalue"], abs=1e-12)


def test_every_documented_method_is_accepted() -> None:
    """The four methods come from the shared MTEST_METHODS tuple, so they cannot diverge from hettest."""

    for method in ws.MTEST_METHODS:
        assert _fit().test("x1 x2 x3", mtest=method)["method"] == method


def test_an_unknown_method_is_refused() -> None:
    with pytest.raises(ValueError, match="mtest"):
        _fit().test("x1 x2 x3", mtest="somethingelse")


def test_comma_separated_equalities_also_split() -> None:
    """The other spelling Stata accepts, and the one the joint expander already handled."""

    out = _fit().test("x1 = 0, x2 = 0", mtest="bonferroni")
    assert len(out["rows"]) == 2


def test_without_mtest_the_result_is_the_plain_wald_test() -> None:
    """The option must be additive: no `mtest`, no wrapper."""

    plain = _fit().test("x1 x2 x3")
    assert not isinstance(plain, dict)
    assert hasattr(plain, "statistic")
