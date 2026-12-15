"""StataNow 19.5 etregress independence tests on the same 400-row fixture.

The stored likelihood ratio uses pooled OLS plus probit as its null. An
explicit zero-correlation fit with poutcomes retains separate arm variances.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

SINGLE_ARM = {"chi2_c": 0.08577986, "p_c": 0.76961236}
STATA_DOUBLE = {"chi2_c": 1.8390566, "p_c": 0.39870707}
POOLED_NULL_LL = -762.5682246638435
CONSTRAINED_LL = -762.52228
FULL_LL = -761.6487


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


def test_the_single_arm_test_is_unchanged_and_exact() -> None:
    e = _e(_fit(method="ml"))
    assert float(e["chi2_c"]) == pytest.approx(SINGLE_ARM["chi2_c"], abs=1e-8)
    assert float(e["p_c"]) == pytest.approx(SINGLE_ARM["p_c"], abs=1e-8)
    assert float(e["df_c"]) == 1.0


def test_the_poutcomes_test_has_two_degrees_of_freedom() -> None:
    """THE STRUCTURAL FIX: two correlations to hold at zero, not one."""

    e = _e(_fit(method="ml", poutcomes=True))
    assert float(e["df_c"]) == 2.0


def test_the_poutcomes_statistic_is_the_likelihood_ratio_it_claims_to_be() -> None:
    """Checked against the two log-likelihoods directly, so the number cannot drift from its definition."""

    fitted = _fit(method="ml", poutcomes=True)
    e = _e(fitted)
    constrained = ws.EndogenousTreatmentRegress.from_formula(
        "y ~ x + treat(t ~ z)", _frame()
    ).fit(method="ml", poutcomes=True, constraints=["/athrho0 = 0", "/athrho1 = 0"])
    full_ll = float(e["ll"])
    null_ll = float((getattr(constrained, "e", {}) or {})["ll"])
    assert full_ll == pytest.approx(FULL_LL, abs=1e-5)
    assert null_ll == pytest.approx(CONSTRAINED_LL, abs=1e-5)
    assert 2 * (full_ll - null_ll) == pytest.approx(1.7471592, abs=1e-6)
    assert e["chi2_ct"] == "LR"
    assert e["chi2_c"] == pytest.approx(2 * (full_ll - POOLED_NULL_LL), rel=1e-12)
    assert e["chi2_c"] == pytest.approx(STATA_DOUBLE["chi2_c"], abs=1e-7)
    assert e["p_c"] == pytest.approx(STATA_DOUBLE["p_c"], abs=1e-8)


@pytest.mark.parametrize("split,option,statistic,pvalue,model_test", [
    (False, "robust", 0.08539419230983572, 0.7701162442578547, 76.44205827240663),
    (False, "cluster", 0.13060735194970546, 0.717803144984141, 77.29539815739109),
    (False, "constraint", 0.08331124662742112, 0.7728592724241357, 7.403020318952499),
    (True, "robust", 1.7450867317497059, 0.4178873560640427, 67.79501472212606),
    (True, "cluster", 2.07666648677647, 0.35404429612204746, 66.51974816206736),
    (True, "constraint", 1.7085783043495968, 0.425585610187997, 3.0234148580657085),
])
def test_wald_independence_uses_fitted_covariance(split, option, statistic, pvalue, model_test):
    options = {
        "robust": {"cov_type": "robust"},
        "cluster": {"cov_type": "cluster", "cov_kwds": {"groups": np.arange(400) % 40}},
        "constraint": {"constraints": ["y:x = .4"]},
    }
    e = _fit(method="ml", first=True, poutcomes=split, **options[option]).e
    assert e["chi2_ct"] == "Wald"
    assert e["df_c"] == 1 + int(split)
    assert e["chi2_c"] == pytest.approx(statistic, abs=1e-8)
    assert e["p_c"] == pytest.approx(pvalue, abs=1e-8)
    assert e["chi2"] == pytest.approx(model_test, abs=1e-7)
    assert e["df_m"] == (1 if option == "constraint" else 2)
    assert e["first_ll"] == pytest.approx(-214.63873031265118, abs=1e-10)


def test_the_poutcomes_estimates_are_untouched() -> None:
    """Nine coefficients and e(ll) must still be exact -- this round only changed the test."""

    fitted = _fit(method="ml", poutcomes=True)
    params = dict(
        zip([str(name) for name in fitted.param_names], np.asarray(fitted.params, dtype=float))
    )
    assert len(params) == 9
    assert float(params["y:x"]) == pytest.approx(0.39363147, abs=1e-5)
    assert float((getattr(fitted, "e", {}) or {})["ll"]) == pytest.approx(FULL_LL, abs=1e-5)


def test_a_constraint_naming_an_auxiliary_parameter_now_resolves() -> None:
    """THE ROOT CAUSE. The names handed to `build_constraint` were the single-arm pair regardless of the model, so
    `/athrho0` failed to resolve even though the unconstrained fit had nine parameters."""

    fitted = ws.EndogenousTreatmentRegress.from_formula(
        "y ~ x + treat(t ~ z)", _frame()
    ).fit(method="ml", poutcomes=True, constraints=["/athrho0 = 0"])
    assert fitted is not None
    assert len(list(fitted.param_names)) == 9
