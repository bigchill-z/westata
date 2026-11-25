"""``testnl ..., mtest()``: per-constraint tests with multiplicity-adjusted p-values.

Audit 9.3 listed `mtest` under `testnl`'s missing options. It works now, and the implementation reuses the
`test` command's machinery rather than duplicating it.

MEASURED on StataNow 19.5 (`regress y x1 x2; testnl (_b[x1] = 0.5) (_b[x2] = 0), mtest(bonferroni)`):

    --------------------------------------
           |        chi2     df   p > chi2
    -------+------------------------------
      (1)  |        0.00      1     1.0000*
      (2)  |       33.88      1     0.0000*
    -------+------------------------------
      All  |       33.99      2     0.0000

Ours: chi2 0.0027 / 33.8773 with adjusted p 1.0000 / 0.0000, and the joint 33.9894 -- matching every printed
digit Stata shows.

THE JOINT ROW IS UNCHANGED. Plain `testnl` already reports 33.9894, so `mtest` is purely additive; a test
asserts the joint value is identical with and without the option, which is the property that would break if
the per-constraint loop accidentally consumed or reordered the shared arguments.

NOTE THE SYNTAX DIFFERENCE FROM `test`, measured and worth recording because it cost a probe: `testnl` needs
PARENTHESISED constraints,

    testnl (_b[x1] = 0.5) (_b[x2] = 0)

while the space-separated form `test` accepts (`test x1 x2`) is parsed by Stata as one malformed constraint and
fails with `invalid n`. The package's own separator is the comma, which is what the tests use.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "first": (0.00, 1.0000),
    "second": (33.88, 0.0000),
    "joint": 33.99,
}


def _fit():
    rng = np.random.default_rng(4401)
    n = 200
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = 1.0 + 0.5 * x1 - 0.3 * x2 + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x1": x1, "x2": x2})
    return ws.Regress.from_formula("y ~ x1 + x2", frame).fit()


SPEC = "_b[x1] = 0.5, _b[x2] = 0"


def test_the_option_is_accepted() -> None:
    """THE FEATURE: `mtest` was not a parameter before."""

    out = ws.testnl(_fit(), SPEC, mtest="bonferroni")
    assert out is not None


def test_one_row_per_constraint() -> None:
    out = ws.testnl(_fit(), SPEC, mtest="bonferroni")
    assert len(out["rows"]) == 2


def test_the_statistics_match_stata() -> None:
    out = ws.testnl(_fit(), SPEC, mtest="bonferroni")
    assert out["rows"][0]["statistic"] == pytest.approx(STATA["first"][0], abs=5e-3)
    assert out["rows"][1]["statistic"] == pytest.approx(STATA["second"][0], abs=5e-3)


def test_the_adjusted_p_values_match_stata() -> None:
    """Bonferroni caps at 1, which is why the first row's adjusted value is 1.0000 even though its raw
    p-value is .9586 -- that cap is part of the method, not a rounding artefact."""

    out = ws.testnl(_fit(), SPEC, mtest="bonferroni")
    assert out["rows"][0]["pvalue_adjusted"] == pytest.approx(STATA["first"][1], abs=1e-4)
    assert out["rows"][1]["pvalue_adjusted"] == pytest.approx(STATA["second"][1], abs=1e-4)


def test_the_joint_test_is_identical_with_and_without_the_option() -> None:
    """`mtest` is additive: the `All` row must be what plain `testnl` already reports."""

    plain = ws.testnl(_fit(), SPEC)
    wrapped = ws.testnl(_fit(), SPEC, mtest="bonferroni")
    assert float(wrapped["joint"].statistic) == pytest.approx(float(plain.statistic), rel=1e-12)
    assert float(wrapped["joint"].statistic) == pytest.approx(STATA["joint"], rel=0.01)


def test_bonferroni_multiplies_by_the_row_count() -> None:
    out = ws.testnl(_fit(), SPEC, mtest="bonferroni")
    for row in out["rows"]:
        assert row["pvalue_adjusted"] == pytest.approx(
            min(1.0, row["pvalue"] * len(out["rows"])), abs=1e-12
        )


def test_noadjust_leaves_p_values_alone() -> None:
    out = ws.testnl(_fit(), SPEC, mtest="noadjust")
    for row in out["rows"]:
        assert row["pvalue_adjusted"] == pytest.approx(row["pvalue"], abs=1e-12)


def test_every_documented_method_is_accepted() -> None:
    for method in ws.MTEST_METHODS:
        assert ws.testnl(_fit(), SPEC, mtest=method)["method"] == method


def test_an_unknown_method_is_refused() -> None:
    with pytest.raises(ValueError, match="mtest"):
        ws.testnl(_fit(), SPEC, mtest="somethingelse")


def test_df_still_selects_the_f_distribution() -> None:
    """`df=` and `mtest=` are independent: the degrees-of-freedom switch must survive the new branch."""

    plain = ws.testnl(_fit(), SPEC)
    with_df = ws.testnl(_fit(), SPEC, df=10)
    # `df(#)` DOES move the statistic for a multi-constraint test: chi2(2) = 33.9894 becomes F(2, 10) =
    # 16.9947, i.e. chi2/q with q = 2 -- Stata divides by the constraint count. (For q = 1 the statistic is
    # unchanged, which is the case the module docstring's measured table covers.) The p-value moves too.
    assert float(with_df.statistic) == pytest.approx(float(plain.statistic) / 2.0, rel=1e-9)
    assert float(with_df.pvalue) != pytest.approx(float(plain.pvalue), rel=1e-3)


def test_the_single_constraint_case_still_works() -> None:
    """A one-constraint `testnl` must behave the same with and without the option."""

    plain = ws.testnl(_fit(), "_b[x1] = 0.5")
    wrapped = ws.testnl(_fit(), "_b[x1] = 0.5", mtest="bonferroni")
    assert len(wrapped["rows"]) == 1
    assert wrapped["rows"][0]["statistic"] == pytest.approx(float(plain.statistic), rel=1e-12)
