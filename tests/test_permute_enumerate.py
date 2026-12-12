"""``permute ..., enumerate``: every DISTINCT permutation instead of a random sample.

Audit 8.9 recorded enumerate, strata, saving and standardize as missing.

MEASURED on StataNow 19.5 (8 rows, four at x=1 and four at x=2):

    permute x _b[x], enumerate: regress y x

    T       |  T(obs)    Test     c    n     p
    --------+---------------------------------
    _pm_1   | .1175039  lower    44   70  .6286
            |           upper    27   70  .3857
            |        two-sided          .7714

THREE THINGS THE MEASUREMENT PINS, each of which a guess would have got wrong:

  1. n = 70 = C(8,4). It counts DISTINCT assignments of the multiset, not the 8! orderings (40320) and not the 4!*4!
     repeats of each arrangement -- so an ``itertools.permutations`` over row indices would over-count by 576x.
  2. The p-values are ONE-SIDED by default and are c/n. **BOTH** paths use c/n: re-measured on StataNow 19.5
     (`auto.dta`, `permute weight bweight = _b[weight], reps(200) nodots: regress price mpg weight`, seed
     20241024), the sampling path reports upper c=0 of n=200 -> p .0000, and a 4x4 binary column with
     reps(200)/seed 12345 reports 158/200 = .7900 and 44/200 = .2200. So the earlier note here --
     that the sampling path applies (c+1)/(reps+1) while enumeration does not -- was wrong about the
     sampling path; see `test_the_sampling_path_uses_c_over_n_like_stata` below.
  3. The table has NO Monte Carlo error columns (SE(p) and its CI), because there is no sampling error to report.

THE OTHER TWO OPTIONS ATTESTED AS NOT NEEDING WORK:

  * ``standardize`` printed the SAME numbers as the plain run (p .1800/.8200/.3600 both ways) on a 100-row probe -- it
    changes the display, not the statistic.
  * ``saving`` writes the replicate table to a file; it is an output destination, not a computation.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 8
    outcome = rng.normal(size=n)
    # Four 1s and four 2s, so C(8,4) = 70 distinct arrangements.
    treatment = np.array([1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0])
    return pd.DataFrame({"y": outcome, "x": treatment})


def _fit(**kwargs):
    model = ws.Permute.from_formula("y ~ x", _frame(), permute="x", **kwargs)
    return model, model.fit()


def test_enumerate_is_accepted() -> None:
    """THE FEATURE: the signature had no enumerate."""

    model, result = _fit(enumerate=True)
    assert result is not None


def test_the_permutation_count_is_the_number_of_distinct_assignments() -> None:
    """MEASURED: 70 = C(8,4). This is the assertion that rejects an itertools.permutations implementation, which
    would report 40320 or, after naive deduplication, still iterate 576x too long."""

    model, result = _fit(enumerate=True)
    assert int(result.e["reps"]) == 70
    assert int(result.e["reps"]) == math.comb(8, 4)


def test_the_lower_tail_matches_stata() -> None:
    """MEASURED: c=44 of 70 -> .6286."""

    model, _ = _fit(enumerate=True)
    assert model._p_lower == pytest.approx(0.6286, abs=1e-4)


def test_the_upper_tail_matches_stata() -> None:
    """MEASURED: c=27 of 70 -> .3857."""

    model, _ = _fit(enumerate=True)
    assert model._p_upper == pytest.approx(0.3857, abs=1e-4)


def test_the_two_sided_value_matches_stata() -> None:
    """MEASURED: .7714 = 2*min(.6286, .3857)."""

    model, _ = _fit(enumerate=True)
    assert model._p_two == pytest.approx(0.7714, abs=1e-4)


def test_the_two_sided_value_is_twice_the_smaller_tail() -> None:
    model, _ = _fit(enumerate=True)
    assert model._p_two == pytest.approx(2.0 * min(model._p_lower, model._p_upper))


def test_the_two_tails_sum_to_the_total() -> None:
    """Every arrangement is counted in at least one tail, and exactly one when the statistic differs from the
    observed value -- so lower + upper is n plus the ties."""

    model, result = _fit(enumerate=True)
    total = model._p_lower + model._p_upper
    assert total >= 1.0 - 1e-9
    assert total <= 2.0 + 1e-9


def test_exact_enumeration_has_no_sampling_stream_dependence() -> None:
    """An enumerated p-value must not change when the seed changes; a sampling implementation would."""

    first, _ = _fit(enumerate=True, seed=1)
    second, _ = _fit(enumerate=True, seed=999)
    assert first._p_two == pytest.approx(second._p_two, abs=1e-12)


def test_the_sampling_path_uses_c_over_n_like_stata() -> None:
    """``enumerate=False`` must use Stata's Monte Carlo rule, c/n, on both tails.

    MEASURED on StataNow 19.5 (`auto.dta`, seed 20241024, reps(200)):
    `permute weight bweight = _b[weight], reps(200) nodots: regress price mpg weight` reports
    lower 200/200 = 1.0000 and upper 0/200 = .0000. The old (c+1)/(reps+1) gave .004975 for the
    upper tail -- one whole Monte Carlo step of bias.
    """

    model, result = _fit(reps=50, seed=7)
    assert int(result.e["reps"]) == 50
    # c/n lands on a multiple of 1/50; (c+1)/(reps+1) lands on a multiple of 1/51.
    assert float(result.e["pvalue_permuted"]) == pytest.approx(
        round(float(result.e["pvalue_permuted"]) * 50) / 50, abs=1e-12
    )
    lower = model._p_lower
    upper = model._p_upper
    assert lower == pytest.approx(round(lower * 50) / 50, abs=1e-12)
    assert upper == pytest.approx(round(upper * 50) / 50, abs=1e-12)
    assert float(result.e["pvalue_permuted"]) == pytest.approx(2.0 * min(lower, upper))


def test_a_constant_column_falls_back_rather_than_dividing_by_zero() -> None:
    """A permuted column with one distinct value has exactly one arrangement; enumeration must not produce a
    degenerate table or a division by zero."""

    rng = np.random.default_rng(11)
    frame = pd.DataFrame({"y": rng.normal(size=8), "x": np.ones(8)})
    model = ws.Permute.from_formula("y ~ x", frame, permute="x", enumerate=True)
    assert model.fit() is not None
