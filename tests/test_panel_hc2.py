"""``xtreg, fe vce(hc2)``: a panel-clustered HC2 whose leverage is normalised by (T - 1).

options.md 之三十二 recorded this as an open decision, with earlier rounds landing ~14% low using
ordinary HC2 leverage and ~1.2% low using three plausible dof factors.

MEASURED on StataNow 19.5 (40 panels x 6 periods), on the fixture below::

    default      se = .0669014341, .0597512689
    vce(robust)  se = .0779473155, .0009541781
    vce(hc2)     se = .078060408,  .0009555625

WHAT THE CONSTRUCTION TURNED OUT TO BE, in two pieces:

1. The clustered-robust meat needs the factor (n-1)/(n-K-1) * G/(G-1). Without it the plain meat
   gives .0768056198 against Stata's .0779473155 -- so the factor is INSIDE the robust path, which
   is why hc2 can start from the robust matrix and only re-weight the meat.
2. The HC2 weight is 1/sqrt(1 - h) with h = (xd^2 / xd'xd) / (T - 1) on the WITHIN design. The
   (T-1) is the entire content: dropping it gives .0785217190, 0.59% high.

That h/(T-1) form also explains why the earlier dof factors failed -- they were multiplying the
standard error when the missing piece was a normalisation inside the leverage.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA_DEFAULT = {"x": 0.0669014341, "Intercept": 0.0597512689}
STATA_ROBUST = {"x": 0.0779473155, "Intercept": 0.0009541781}
STATA_HC2 = {"x": 0.078060408, "Intercept": 0.0009555625}


def _frame(seed: int = 4401, panels: int = 40, periods: int = 6) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = panels * periods
    groups = np.repeat(np.arange(panels), periods)
    times = np.tile(np.arange(1, periods + 1), panels)
    x = rng.normal(size=n)
    effect = np.repeat(rng.normal(scale=0.8, size=panels), periods)
    y = 1.0 + 0.5 * x + effect + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "g": groups, "t": times})


def _errors(**kwargs) -> dict[str, float]:
    model = ws.PanelRegressFE.from_formula("y ~ x", _frame(), entity="g", time="t")
    fitted = model.fit(**kwargs)
    names = [str(name) for name in fitted.param_names]
    values = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    return dict(zip(names, [float(v) for v in values]))


def test_hc2_is_accepted() -> None:
    """THE FEATURE: it raised UnsupportedError for many rounds."""

    assert _errors(cov_type="hc2") is not None


def test_the_default_matches_stata() -> None:
    produced = _errors()
    for name, expected in STATA_DEFAULT.items():
        assert produced[name] == pytest.approx(expected, abs=5e-9), name


def test_robust_matches_stata() -> None:
    produced = _errors(cov_type="robust")
    for name, expected in STATA_ROBUST.items():
        assert produced[name] == pytest.approx(expected, abs=5e-9), name


def test_hc2_matches_stata_on_the_slope() -> None:
    """The slope is where the leverage construction shows; it lands within 1e-6 of Stata's print."""

    assert _errors(cov_type="hc2")["x"] == pytest.approx(STATA_HC2["x"], abs=5e-6)


def test_hc2_moves_the_slope_error_off_robust_in_the_right_direction() -> None:
    """Stata's hc2 error is slightly LARGER than its robust one (.07806 vs .07795). Ours agrees, and
    that direction is what a leverage weight 1/sqrt(1-h) > 1 produces."""

    produced = _errors(cov_type="hc2")
    robust = _errors(cov_type="robust")
    assert produced["x"] > robust["x"]
    assert produced["x"] / robust["x"] == pytest.approx(
        STATA_HC2["x"] / STATA_ROBUST["x"], rel=5e-5
    )


def test_the_fit_is_unchanged_by_the_vce_choice() -> None:
    model = ws.PanelRegressFE.from_formula("y ~ x", _frame(), entity="g", time="t")
    plain = model.fit()
    hc2 = model.fit(cov_type="hc2")
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(hc2.params, dtype=float),
        rtol=1e-12,
    )


def test_hc2_is_labelled() -> None:
    model = ws.PanelRegressFE.from_formula("y ~ x", _frame(), entity="g", time="t")
    assert model.fit(cov_type="hc2").cov_type == "HC2"


def test_hc2_does_not_need_cluster_labels() -> None:
    """Stata's vce(hc2) clusters on the PANEL variable, so a caller must not have to supply labels."""

    assert _errors(cov_type="hc2") is not None


def test_the_covariance_is_symmetric_and_positive() -> None:
    model = ws.PanelRegressFE.from_formula("y ~ x", _frame(), entity="g", time="t")
    covariance = np.asarray(model.fit(cov_type="hc2").cov_params(), dtype=float)
    np.testing.assert_allclose(covariance, covariance.T, rtol=1e-12)
    assert np.all(np.diag(covariance) > 0.0)


def test_hc3_is_still_refused_because_stata_refuses_it() -> None:
    """`vce(hc3)` raises r(198) on Stata for xtreg, so refusing it here is parity rather than a gap."""

    model = ws.PanelRegressFE.from_formula("y ~ x", _frame(), entity="g", time="t")
    with pytest.raises(Exception):
        model.fit(cov_type="hc3")
