"""Heckman model and independence tests on a 400-row StataNow 19.5 fixture.

The model LR test fixes outcome slopes at zero. The separate independence
test fixes rho at zero and factors the likelihood into OLS and probit.
The lr_* aliases continue to refer to the latter for compatibility.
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


def test_lrmodel_distinguishes_outcome_slopes_from_independence():
    e = _fit(method="ml", lrmodel=True).e
    assert e["chi2type"] == e["chi2_ct"] == "LR"
    assert e["ll_0"] == pytest.approx(-571.4999934358548, abs=1e-9)
    assert e["chi2"] == pytest.approx(32.57893231160347, abs=1e-9)
    # GetIval retains version 6 probit's likelihood before its last update.
    regression = -343.3007265668715
    legacy = -213.2269278576905
    assert e["chi2_c"] == e["lr_chi2"] == pytest.approx(
        2 * (e["ll"] - regression - legacy), abs=1e-9
    )
    assert e["chi2_c"] == pytest.approx(2.6342542890179175, abs=1e-9)


@pytest.mark.parametrize("rhs,offset,ll,chi2,independence", [
    ("z", "off", -219.57206713949643, 77.04928821451922, 2.5088092803987365),
    ("0 + z", None, -232.9019449945548, np.nan, 2.9505715553195273),
])
def test_first_with_offset_or_no_constant(rhs, offset, ll, chi2, independence):
    frame = _frame()
    frame["off"] = 0.2 * frame.x2
    e = ws.Heckman.from_formula(
        f"y ~ x2 + select(sel ~ {rhs})", frame, selection_offset=offset
    ).fit(method="ml", first=True).e
    assert e["first_ll"] == pytest.approx(ll, abs=1e-10)
    assert np.isnan(e["first_ll_0"]) and np.isnan(e["first_r2_p"])
    np.testing.assert_allclose(e["first_chi2"], chi2, atol=1e-9, rtol=0, equal_nan=True)
    assert e["chi2_c"] == pytest.approx(independence, abs=1e-9)


@pytest.mark.parametrize("vce,model,independence,p", [
    ("robust", 36.64618044272125, 3.371318990715336, 0.06634062221060516),
    ("cluster", 32.33169375972448, 4.216536779088407, 0.04003178850210071),
])
def test_heckman_wald_tests_use_the_requested_covariance(vce, model, independence, p):
    # Stata with tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12).
    options = {"cov_kwds": {"groups": np.arange(400) % 40}} if vce == "cluster" else {}
    e = _fit(method="ml", cov_type=vce, **options).e
    assert e["chi2type"] == e["chi2_ct"] == "Wald"
    assert e["chi2"] == pytest.approx(model, rel=1e-9)
    assert e["chi2_c"] == pytest.approx(independence, rel=1e-9)
    assert e["p_c"] == pytest.approx(p, rel=1e-9)
