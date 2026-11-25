"""``etregress``: the rho = 0 test and ``first``; ``lrmodel`` recorded as open.

Audit 5.13 listed `first`/`hazard()`/`lrmodel` as missing. `hazard()` was done last round; this round adds the
independence test and `first`, and records why `lrmodel` is NOT implemented.

MEASURED on StataNow 19.5 (400 rows):

    etregress y x, treat(t = z)             29 output lines
    etregress y x, treat(t = z) lrmodel     37 lines, header changes Wald chi2(2)=71.61 -> LR chi2(2)=65.14
    etregress y x, treat(t = z) first       41 lines, adds the first-step probit block

and the stored statistics:

    e(chi2_c) .08577986     e(p_c) .76961236     -- reported EITHER WAY
    e(chi2)   71.608791 (Wald)  /  65.144773 (LR under lrmodel)

TWO DISTINCT TESTS, AND THE MEASUREMENT THAT SEPARATED THEM. `e(chi2_c)`/`e(p_c)` test rho = 0, i.e. whether the
two equations are independent, and `lrmodel` does NOT touch them -- which is the opposite of what the option's
name suggests. `e(chi2)` is the test of the MODEL, and that is what `lrmodel` swaps from Wald to LR.

OURS: chi2_c .08577985773, p_c .76961235847 -- Stata's .08577986 / .76961236 to every printed digit, on both the
control-function and ML methods.

`lrmodel` IS NOT IMPLEMENTED, deliberately. The LR model test differences against a constant-only fit whose
iteration converges to ll_0 = -795.09772, and three candidate nestings were tried:

    y ~ 1 + treat(t ~ 1)    ll_0 -832.89469
    y ~ x + treat(t ~ 1)    ll_0 -803.67481
    y ~ 1 + treat(t ~ z)    ll_0 -791.77093

None reproduces it, so Stata's null is not "drop either equation's regressors". Because the option only changes
WHICH model test is reported -- `e(ll)` and every coefficient are unaffected -- leaving it out is better than
putting a close-but-wrong statistic behind the name.

THE RECURSION GUARD. Writing this produced an infinite recursion: `fit` calls the independence helper to attach
its keys, and the helper calls `fit` to obtain the constrained likelihood. An instance-level busy flag breaks it,
which is also why the helper takes the model as an argument rather than being a method.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"chi2_c": 0.08577986, "p_c": 0.76961236, "ll": -762.52533}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    z = rng.normal(size=n)
    x = rng.normal(size=n)
    treated = ((0.6 + 0.7 * z + rng.normal(size=n)) > 0).astype(float)
    y = 1.0 + 0.5 * treated + 0.4 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "z": z, "t": treated})


def _fit(**kwargs):
    return ws.EndogenousTreatmentRegress.from_formula("y ~ x + treat(t ~ z)", _frame()).fit(**kwargs)


def _e(fitted) -> dict:
    return dict(getattr(fitted, "e", {}) or {})


def test_the_independence_statistic_matches_stata() -> None:
    """THE MEASUREMENT CHECK. `chi2_c` is the rho = 0 likelihood ratio, and Stata prints eight decimals."""

    assert float(_e(_fit(method="ml"))["chi2_c"]) == pytest.approx(STATA["chi2_c"], abs=1e-8)


def test_the_independence_p_value_matches_stata() -> None:
    assert float(_e(_fit(method="ml"))["p_c"]) == pytest.approx(STATA["p_c"], abs=1e-8)


def test_the_independence_test_is_reported_without_any_option() -> None:
    """MEASURED: Stata prints this line either way -- `lrmodel` does not touch it. Its name suggests otherwise, so
    the behaviour is pinned rather than assumed."""

    assert "chi2_c" in _e(_fit(method="ml"))


def test_the_independence_test_is_reported_on_the_control_function_path_too() -> None:
    """The control-function method returns through a different exit, so a tail-only wiring would miss it."""

    assert float(_e(_fit(method="control"))["chi2_c"]) == pytest.approx(STATA["chi2_c"], abs=1e-8)


def test_first_is_accepted() -> None:
    assert _fit(method="ml", first=True) is not None


def test_first_exposes_the_probit_statistics() -> None:
    """THE FEATURE. Asserting the KEYS is what separates an implementation from an accepted option."""

    e = _e(_fit(method="ml", first=True))
    for key in ("first_ll", "first_ll_0", "first_chi2", "first_r2_p"):
        assert key in e, key


def test_the_first_step_statistics_are_finite_and_plausible() -> None:
    """The treatment equation is a probit on one regressor, so its log-likelihood is negative and the pseudo-R2
    lies in [0, 1) -- a shape check that a wrong `eta` would fail."""

    e = _e(_fit(method="ml", first=True))
    assert float(e["first_ll"]) < 0.0
    assert 0.0 <= float(e["first_r2_p"]) < 1.0
    assert float(e["first_chi2"]) > 0.0


def test_the_option_does_not_change_the_estimates() -> None:
    """`first` is reporting only."""

    plain = np.asarray(_fit(method="ml").params, dtype=float)
    with_first = np.asarray(_fit(method="ml", first=True).params, dtype=float)
    np.testing.assert_allclose(with_first, plain, rtol=1e-12)


def test_lrmodel_is_accepted_but_does_not_invent_a_statistic() -> None:
    """RECORDED AS OPEN. Three candidate nested models were tried and none reproduces Stata's ll_0, so the key is
    present but NaN rather than carrying a close-but-wrong number."""

    e = _e(_fit(method="ml", lrmodel=True))
    assert "lr_model" in e
    assert np.isnan(float(e["lr_model"]["lr_chi2"]))


def test_the_model_test_still_reports_the_wald_statistic_by_default() -> None:
    """`lrmodel` would swap this for an LR one; until that is implemented the reported `e(chi2)` must be the
    package's own Wald statistic, unchanged by this round.

    NOTE the value is 94.982923, NOT Stata's 71.608791. That difference PRE-EXISTS -- it was reproduced with this
    round's change stashed -- so it is recorded here rather than pinned as if it were correct.
    """

    e = _e(_fit(method="ml"))
    assert float(e["chi2"]) == pytest.approx(94.982923, abs=1e-5)
    assert float(e["chi2"]) != pytest.approx(71.608791, abs=1e-3)


def test_the_loglikelihood_matches_stata() -> None:
    """The fixture guard: without this, everything above could be describing the wrong data."""

    assert float(_e(_fit(method="ml"))["ll"]) == pytest.approx(STATA["ll"], abs=1e-5)
