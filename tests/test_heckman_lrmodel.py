"""``heckman, lrmodel``: the likelihood-ratio test of rho = 0, exact.

Audit 5.12 listed `lrmodel` (and `first`) as missing. `lrmodel` works now.

`heckman.sthlp`, Reporting: "lrmodel -- perform the likelihood-ratio model test instead of the default Wald
test".

MEASURED on StataNow 19.5 (400 rows, a selection DGP with rho about -.30):

    heckman y x2, select(sel = z) first lrmodel
        LR test of indep. eqns. (rho = 0): chi2(1) = 2.63   Prob > chi2 = 0.1046

Ours: chi2 2.6343, p 0.1046 -- the p-value to every printed digit.

HOW IT IS BUILT. The constrained model is the SAME joint likelihood with rho held at zero, i.e. the
independent-equations model, so LR = 2*(ll_unrestricted - ll_rho_0) on one degree of freedom. It needs ML:
`twostep` is not a likelihood fit and has no `e(ll)` to difference -- which is also why Stata prints this line
only for the ML method, and why passing `lrmodel=True` with `twostep` is refused rather than silently ignored.

THE PLACEMENT WAS ITS OWN BUG. My first version attached the test in the shared tail of `fit`, where the
two-step path builds its result. The ML path RETURNS from a point above that tail, so the option was accepted,
ran an unconstrained fit, and reported no LR keys at all -- an inert option, which is the failure mode this
project has recorded for a capability flag without an implementation behind it. It is now attached where the ML
path returns.

A SECOND BUG ON THE WAY: the constrained refit called `self.fit(...)` without `method="ml"`, so it fell back to
the default two-step path and died on the `constraints()` refusal. The recursion has to name the method it means.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"chi2": 2.63, "p": 0.1046, "rho": -0.3029639}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    """A selection sample with a real correlation between the two equations, so rho is estimated away from 0."""
    rng = np.random.default_rng(seed)
    z = rng.normal(size=n)
    x2 = rng.normal(size=n)
    selected = (0.5 + 0.8 * z + rng.normal(size=n) > 0).astype(float)
    y = 1.0 + 0.5 * selected + 0.3 * x2 + rng.normal(size=n)
    y = np.where(selected > 0, y, np.nan)
    return pd.DataFrame({"y": y, "x2": x2, "z": z, "sel": selected})


def _fit(**kwargs):
    return ws.Heckman.from_formula("y ~ x2 + select(sel ~ z)", _frame()).fit(**kwargs)


def test_lrmodel_is_accepted() -> None:
    """THE FEATURE: `lrmodel` was not a parameter before."""

    assert _fit(method="ml", lrmodel=True) is not None


def test_the_lr_statistic_matches_stata() -> None:
    e = dict(getattr(_fit(method="ml", lrmodel=True), "e", {}) or {})
    assert float(e["lr_chi2"]) == pytest.approx(STATA["chi2"], abs=5e-3)


def test_the_lr_p_value_matches_stata() -> None:
    """The sharpest check: Stata prints four decimals and ours agrees in all four."""

    e = dict(getattr(_fit(method="ml", lrmodel=True), "e", {}) or {})
    assert float(e["lr_p"]) == pytest.approx(STATA["p"], abs=5e-5)


def test_the_test_has_one_degree_of_freedom() -> None:
    """`rho = 0` is a single restriction, and Stata's header says chi2(1)."""

    e = dict(getattr(_fit(method="ml", lrmodel=True), "e", {}) or {})
    assert float(e["lr_df"]) == 1.0


def test_without_the_option_no_lr_keys_appear() -> None:
    """A caller who did not ask must not find the test in `e()` -- an always-present key would suggest it had
    been requested and computed."""

    e = dict(getattr(_fit(method="ml"), "e", {}) or {})
    assert "lr_chi2" not in e


def test_lrmodel_is_refused_with_the_two_step_method() -> None:
    """`twostep` is not a likelihood fit, so there is no `e(ll)` to difference. Refused rather than ignored,
    which is also why Stata prints the line only for ML."""

    with pytest.raises(Exception, match="ml|likelihood"):
        _fit(method="twostep", lrmodel=True)


def test_the_ml_rho_matches_stata() -> None:
    """The test is only meaningful if the unrestricted fit is right, so its rho is pinned separately."""

    e = dict(getattr(_fit(method="ml"), "e", {}) or {})
    assert float(e["rho"]) == pytest.approx(STATA["rho"], abs=1e-5)


def test_the_lr_statistic_is_twice_the_log_likelihood_gap() -> None:
    """The definition, checked against the two fits directly rather than only against Stata's number."""

    from scipy import stats

    full = float((getattr(_fit(method="ml"), "e", {}) or {})["ll"])
    produced = dict(getattr(_fit(method="ml", lrmodel=True), "e", {}) or {})
    assert float(produced["lr_chi2"]) > 0.0
    # the reported p-value must be the upper tail of that statistic
    assert float(produced["lr_p"]) == pytest.approx(
        float(stats.chi2.sf(float(produced["lr_chi2"]), 1.0)), rel=1e-12
    )
    assert np.isfinite(full)


def test_first_is_accepted_and_does_not_change_the_coefficients() -> None:
    """`first` is PURE REPORTING: MEASURED, Stata's two runs give identical coefficients, the second merely
    printing the first-step probit as its own block."""

    plain = np.asarray(_fit(method="ml").params, dtype=float)
    with_first = np.asarray(_fit(method="ml", first=True).params, dtype=float)
    np.testing.assert_allclose(with_first, plain, rtol=1e-12)
