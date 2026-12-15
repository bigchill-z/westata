"""StataNow 19.5 MP, 600 observations from the time-series audit."""

import numpy as np
import pytest

import westata as ws
from westata.estimators.tseries import _stata_garch_loglik


@pytest.fixture(scope="module")
def series():
    rng = np.random.default_rng(777)
    y = np.zeros(600)
    h = 0.05 / (1 - 0.10 - 0.85)
    for t in range(y.size):
        h = 0.05 + 0.10 * (y[t - 1] ** 2 if t else h) + 0.85 * h
        y[t] = np.sqrt(h) * rng.normal()
    return y


@pytest.mark.parametrize("q,params,se", [
    (0, [-0.04575268722843095, 0.0915142764721637, 0.8781149511387681],
     [0.04013824346723137, 0.049137597486948764, 0.06071413169082559]),
    (1, [-0.03855928611822129, 0.1021076361382543, 0.8383573272237073, 0.05818581850545037],
     [0.0374032700763738, 0.03725869097545658, 0.057610175653255616, 0.0326489786824596]),
])
def test_default_arch_stopping_point_and_opg(series, q, params, se):
    """Default arch yg, arch(1) with and without garch(1)."""
    fit = ws.GARCH(series, p=1, q=q).fit()
    np.testing.assert_allclose(fit.params, params, rtol=1e-8, atol=0)
    np.testing.assert_allclose(fit.bse, se, rtol=1e-8, atol=0)


def test_full_opg_in_reported_order(series):
    """arch yg, arch(1) garch(1) tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12)."""
    fit = ws.GARCH(series, p=1, q=1).fit()
    expected = np.array([
        [1.3990025213431e-3, -1.6262589037185e-4, 1.7068827360040e-4, -2.1103929366928e-5],
        [-1.6262589037185e-4, 1.3882083069393e-3, -1.7519093828118e-3, 5.0482093628914e-4],
        [1.7068827360040e-4, -1.7519093828118e-3, 3.3189342943205e-3, -1.5863182636562e-3],
        [-2.1103929366928e-5, 5.0482093628914e-4, -1.5863182636562e-3, 1.0659555188850e-3],
    ])
    assert list(fit.param_names) == ["mu", "alpha[1]", "beta[1]", "omega"]
    np.testing.assert_allclose(fit.cov_params(), expected, rtol=2e-5)


@pytest.mark.parametrize("p,q,skip", [(1, 0, 0), (1, 1, 20), (2, 0, 0), (2, 2, 0)])
def test_returned_path_reconstructs_likelihood(series, p, q, skip):
    fit = ws.GARCH(series, p=p, q=q).fit(condobs=skip)
    resid = series[skip:] - fit.params["mu"]
    np.testing.assert_allclose(fit.resid, resid, atol=1e-14, rtol=0)
    assert len(fit.e["alpha"]) == p
    initial = np.mean(resid**2)
    h = np.empty_like(resid)
    for t in range(len(h)):
        h[t] = fit.e["omega"]
        for lag, a in enumerate(fit.e["alpha"], 1):
            h[t] += a * (resid[t - lag] ** 2 if t >= lag else initial)
        for lag, b in enumerate(fit.e["beta"], 1):
            h[t] += b * (h[t - lag] if t >= lag else initial)
    np.testing.assert_allclose(np.asarray(fit.fittedvalues) ** 2, h, rtol=1e-12)
    ll = -0.5 * np.sum(np.log(2 * np.pi * h) + resid**2 / h)
    assert fit.e["ll"] == pytest.approx(ll, abs=1e-9)


def test_second_order_likelihood_and_score(series):
    """arch yg, arch(1/2) garch(1/2), evaluated at Stata's default estimate."""
    names = ["omega", "alpha[1]", "alpha[2]", "beta[1]", "beta[2]"]
    theta = np.array([
        -0.0397073991479, np.log(0.1139588141911), 0.1199881560372,
        0.0731250876441, -0.1056480483968, 0.7957669488376,
    ])
    ll, _ = _stata_garch_loglik(theta, series, names)
    assert ll == pytest.approx(-823.632585005978, abs=1e-9)
    theta[0] += 0.2
    _, scores = _stata_garch_loglik(theta, series, names, want_score=True)
    for j, step in enumerate(np.eye(len(theta)) * 1e-6):
        up = _stata_garch_loglik(theta + step, series, names)[0]
        down = _stata_garch_loglik(theta - step, series, names)[0]
        assert scores[:, j].sum() == pytest.approx((up - down) / 2e-6, abs=1e-6)
