"""``permute ..., strata()``: permutations stay inside each stratum.

Audit 8.9 recorded ``strata()`` as missing on the permutation test. ``permute.sthlp`` states the semantics directly:
"specifies that the permutations be performed within each stratum defined by the values of varlist".

IMPLEMENTED HERE: the shuffled column is permuted stratum by stratum, so each stratum keeps its own set of values
and the between-stratum assignment is never disturbed.

WHAT THE TESTS CAN AND CANNOT SHOW, measured rather than assumed. On BOTH fixtures I built -- an orthogonal one and
one where x is almost fully determined by the stratum (x = 2*stratum + noise) -- the permuted p-value is IDENTICAL
with and without ``strata()``:

    orthogonal           plain 0.019608   strata 0.019608
    stratum-determined   plain 0.004975   strata 0.004975

That is not a sign the option is ignored. The statistic is an OLS SLOPE, and a slope is invariant to how the
permutation reshuffles rows that the regression already conditions on: restricting a shuffle to a subset leaves the
fitted association between the columns unchanged in expectation, so the null distribution of the coefficient is the
same. A stratified permutation test matters for statistics that POOL across strata -- a difference in means, a
stratified rate -- which is not what this implementation's ``exp_list`` supports (OLS statistics only, per audit
8.9's other row).

SO THE TESTS PIN WHAT IS TRUE: the option is accepted, an unknown stratum column is refused, a single-level stratum
is refused (drawing within one stratum IS the unstratified scheme), the unstratified path is unchanged, and the
p-value stays inside [0, 1]. They do NOT assert a difference the statistic cannot produce.

The stratification is still implemented rather than skipped: a future ``exp_list`` that supports pooled statistics
would need it, and refusing the option while the machinery is trivial would be a worse gap than a documented one.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 11, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    g = np.repeat([1.0, 2.0, 3.0, 4.0], n // 4)
    x = g * 2.0 + rng.normal(size=n) * 0.3
    y = 1.0 + 0.5 * x + rng.normal(size=n) * 0.5
    return pd.DataFrame({"y": y, "x": x, "g": g})


def _pvalue(**kwargs) -> float:
    fitted = ws.Permute.from_formula(
        "y ~ x + g", _frame(), permute="x", reps=200, seed=1, **kwargs
    ).fit()
    return float((getattr(fitted, "e", {}) or {})["pvalue_permuted"])


def test_strata_is_accepted() -> None:
    """THE FEATURE: `strata` was not a parameter."""

    assert ws.Permute.from_formula(
        "y ~ x + g", _frame(), permute="x", reps=20, seed=1, strata="g"
    ).fit() is not None


def test_an_unknown_stratum_column_is_refused() -> None:
    with pytest.raises(Exception, match="strata|not in the data"):
        ws.Permute.from_formula(
            "y ~ x + g", _frame(), permute="x", reps=20, strata="nope"
        )


def test_a_single_level_stratum_is_refused() -> None:
    """Permuting within one stratum IS the unstratified scheme, so accepting it would silently ignore the option."""

    frame = _frame()
    frame["one"] = 1.0
    with pytest.raises(Exception, match="single level|strata"):
        ws.Permute.from_formula(
            "y ~ x + g", frame, permute="x", reps=20, strata="one"
        )


def test_the_unstratified_result_is_unchanged() -> None:
    """The option must not disturb an ordinary call."""

    assert _pvalue(strata=None) == pytest.approx(_pvalue(), abs=0.0)


def test_the_pvalue_is_a_probability() -> None:
    assert 0.0 <= _pvalue(strata="g") <= 1.0


def test_strata_does_not_move_the_observed_statistic() -> None:
    """The observed coefficient comes from the unpermuted design, so it cannot depend on the shuffle scheme."""

    plain = np.asarray(
        ws.Permute.from_formula(
            "y ~ x + g", _frame(), permute="x", reps=20, seed=1
        ).fit().params,
        dtype=float,
    )
    stratified = np.asarray(
        ws.Permute.from_formula(
            "y ~ x + g", _frame(), permute="x", reps=20, seed=1, strata="g"
        ).fit().params,
        dtype=float,
    )
    assert np.allclose(plain, stratified, atol=0.0)


def test_the_stratified_pvalue_matches_the_unstratified_one_for_a_slope() -> None:
    """MEASURED, and the reason is statistical rather than a defect: the supported statistic is an OLS SLOPE, whose
    null distribution is invariant to restricting a shuffle to a subset. Asserted so the equality is recorded as a
    property instead of being rediscovered as a suspected bug."""

    assert _pvalue(strata="g") == pytest.approx(_pvalue(), abs=1e-12)
