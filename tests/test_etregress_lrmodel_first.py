"""Tests of etregress independence, first-stage statistics and the model LR test.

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

The LR null drops all outcome slopes, including the treatment coefficient,
while leaving the treatment equation unrestricted.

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


@pytest.mark.parametrize("first", [False, True])
def test_twostep_posts_hazard_and_probit_statistics(first):
    """StataNow 19.5 etregress y x, treat(t=z) twostep."""
    result = _fit(method="twostep", first=first)
    e = result.e
    assert e["ll_p"] == pytest.approx(-214.63873031265118, abs=1e-10)
    assert e["lambda"] == result.params["lambda"] == pytest.approx(-0.04627483122937221, abs=1e-10)
    assert e["selambda"] == result.bse["lambda"] == pytest.approx(0.15108033431906895, abs=1e-10)
    if first:
        assert e["first_ll"] == e["ll_p"]
        assert e["first_chi2"] == pytest.approx(82.21317911000966, abs=1e-10)
    else:
        assert "first_ll" not in e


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


@pytest.mark.parametrize("split,ll_null,chi2,p", [
    (False, -795.0977211830608, 65.14477289616593, 7.144836634628507e-15),
    (True, -792.074540707097, 60.85168866261688, 6.112567945749202e-14),
])
def test_lrmodel_matches_stata(split, ll_null, chi2, p):
    e = _e(_fit(method="ml", lrmodel=True, poutcomes=split))
    assert e["ll_0"] == pytest.approx(ll_null, abs=1e-9)
    assert e["chi2type"] == "LR"
    assert e["df_m"] == e["lr_model"]["lr_df"] == 2
    assert e["chi2"] == e["lr_model"]["lr_chi2"] == pytest.approx(chi2, abs=1e-9)
    assert e["p"] == e["lr_model"]["lr_p"] == pytest.approx(p, rel=1e-9, abs=0)


def test_the_model_test_still_reports_the_wald_statistic_by_default() -> None:
    """Stata tests the outcome slopes x and t, excluding both intercepts."""
    e = _e(_fit(method="ml"))
    assert e["df_m"] == 2
    assert float(e["chi2"]) == pytest.approx(71.60879099056518, rel=1e-9)


def test_the_loglikelihood_matches_stata() -> None:
    """The fixture guard: without this, everything above could be describing the wrong data."""

    assert float(_e(_fit(method="ml"))["ll"]) == pytest.approx(STATA["ll"], abs=1e-5)


@pytest.mark.parametrize("options", [
    {"method": "twostep"},
    {"method": "ml", "cov_type": "robust"},
    {"method": "ml", "constraints": ["y:x = 0"]},
])
def test_lrmodel_rejects_incompatible_options(options):
    with pytest.raises(ValueError, match="lrmodel"):
        _fit(lrmodel=True, **options)
