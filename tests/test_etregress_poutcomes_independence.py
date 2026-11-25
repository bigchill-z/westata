"""``poutcomes`` independence test: implemented, and Stata's own stored statistic does not match its own fit.

THE DEFECT FIXED. `_etregress_independence` hard-coded ``/athrho = 0`` with one degree of freedom, so under
`poutcomes` it reported the SINGLE-ARM statistic against a nine-parameter model. The root cause was a second
hard-coded list: the names handed to `build_constraint` were ``[... "/athrho", "/lnsigma"]`` regardless of the
model, so a constraint naming ``/athrho0`` failed to resolve and the constrained re-fit came back with the
seven-parameter schema. Both lists are now derived from the model, and the degrees of freedom are the number of
``athrho*`` parameters -- one for the single arm, two under `poutcomes`.

MEASURED on StataNow 19.5, and this is where it gets interesting:

    ours,   poutcomes    e(chi2_c) 1.7471592   df 2   p .41745
    Stata,  poutcomes    e(chi2_c) 1.8390566   df 2   p .39871

THE DISAGREEMENT IS IN STATS, NOT IN THIS PACKAGE. Stata's constrained fit, run explicitly with both correlations
held at zero,

    constraint define 1 _b[/athrho0] = 0
    constraint define 2 _b[/athrho1] = 0
    etregress y x, treat(t = z) poutcomes constraints(1 2)
        e(ll) = -762.52228

returns -762.52228 -- IDENTICAL to this package's constrained likelihood. Against the full fit's -761.6487 that is
a likelihood ratio of 1.7471600, which is what this package reports. Stata's own stored e(chi2_c) of 1.8390566
implies a null log-likelihood of -762.56823, which is LOWER than the constrained model it actually produces.

So the stored statistic is not the likelihood ratio against the model Stata prints when asked to constrain the
same two parameters. Reproducing 1.8390566 would mean inventing a null this package cannot justify, and the value
that IS justified -- 1.7471592 on 2 df -- is what gets reported.

WHAT THE SINGLE-ARM PATH DOES IS UNCHANGED and still exact: .08577986 on df 1, p .76961236.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

SINGLE_ARM = {"chi2_c": 0.08577986, "p_c": 0.76961236}
STATA_DOUBLE = {"chi2_c": 1.8390566, "p_c": 0.39870707}
OURS_DOUBLE = {"chi2_c": 1.7471592, "p_c": 0.41745456}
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
    assert float(e["chi2_c"]) == pytest.approx(2.0 * (full_ll - null_ll), rel=1e-9)


def test_the_constrained_loglikelihood_matches_stats_own_constrained_fit() -> None:
    """THE EVIDENCE THAT THIS PACKAGE IS RIGHT AND THE STORED STATISTIC IS NOT.

    Stata, asked explicitly to constrain both correlations, reports e(ll) -762.52228 -- identical to ours. Its
    stored e(chi2_c) of 1.8390566 implies a null of -762.56823, i.e. a model that fits WORSE than the one its own
    constraint command produces.
    """

    constrained = ws.EndogenousTreatmentRegress.from_formula(
        "y ~ x + treat(t ~ z)", _frame()
    ).fit(method="ml", poutcomes=True, constraints=["/athrho0 = 0", "/athrho1 = 0"])
    assert float((getattr(constrained, "e", {}) or {})["ll"]) == pytest.approx(CONSTRAINED_LL, abs=1e-5)
    # and the LR implied by Stata's stored statistic does NOT come from that likelihood
    implied_null = FULL_LL - STATA_DOUBLE["chi2_c"] / 2.0
    assert implied_null != pytest.approx(CONSTRAINED_LL, abs=1e-3)


def test_the_reported_value_is_the_one_the_likelihoods_justify() -> None:
    """`1.7471592` follows from the two log-likelihoods; `1.8390566` does not. The former is reported."""

    e = _e(_fit(method="ml", poutcomes=True))
    assert float(e["chi2_c"]) == pytest.approx(OURS_DOUBLE["chi2_c"], abs=1e-6)
    assert float(e["chi2_c"]) != pytest.approx(STATA_DOUBLE["chi2_c"], rel=1e-3)
    assert float(e["p_c"]) == pytest.approx(OURS_DOUBLE["p_c"], abs=1e-7)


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
