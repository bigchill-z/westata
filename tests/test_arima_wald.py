"""Wald model tests measured on StataNow 19.5 MP with OPG covariance.

The L-BFGS references use tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12).
"""

import numpy as np
import pytest
from scipy.stats import chi2

import westata as ws


@pytest.fixture(scope="module")
def series():
    x, u = np.random.default_rng(512).normal(size=(2, 300))
    for i in range(1, len(u)):
        u[i] += 0.6 * u[i - 1]
    return 1 + 0.35 * x + u, x


@pytest.mark.parametrize("d,stat,ll", [
    (0, 65.91252448744802, -434.94271143474117),
    (1, 66.18816555057714, -433.81400788231446),
])
def test_intercept_and_drift_are_not_tested(series, d, stat, ll):
    y, _ = series
    result = ws.ARIMA(y.cumsum() if d else y, order=(1, d, 0)).fit(technique="lbfgs")
    assert result.e["df_m"] == result.df_model == 1
    assert result.e["ll"] == pytest.approx(ll, abs=1e-7)
    assert result.e["chi2"] == pytest.approx(stat, rel=1e-6)
    assert result.e["p"] == pytest.approx(chi2.sf(result.e["chi2"], 1), rel=1e-10, abs=0)


def test_noconstant_keeps_first_regressor(series):
    y, x = series
    result = ws.ARIMA(y, order=(1, 0, 0), trend="n", exog=x).fit()
    assert result.param_names[0] == "x1"
    assert result.e["df_m"] == 2
    assert result.e["chi2"] == pytest.approx(297.99798607371883, rel=1e-6)


def test_constraint_removes_fixed_ar_from_rank_and_test(series):
    y, x = series
    result = ws.ARIMA(y, order=(1, 0, 0), exog=x).fit(constraints="ar.L1 = 0.5")
    assert result.e["rank"] == 3
    assert result.e["df_m"] == 1
    assert result.e["chi2"] == pytest.approx(50.62705762017773, rel=1e-5)
    only = ws.ARIMA(y, order=(1, 0, 0)).fit(constraints="ar.L1 = 0.5")
    assert only.e["rank"] == 2
    assert only.e["df_m"] == 0
    assert np.isnan(only.e["chi2"])


@pytest.mark.parametrize("order,seasonal,params,se,ll,wald", [
    ((1, 0, 0), False,
     [0.8157402956838543, 0.46635481256775524, 1.03093394844388],
     [0.1121153485564424, 0.05743349305298213, 0.04215656348686591],
     -434.9427126957805, 65.9329434954707),
    ((1, 1, 0), False,
     [0.8195897741726459, 0.46844675022557614, 1.0320631397583528],
     [0.11230223034866751, 0.05759313832202452, 0.04234700623025596],
     -433.81400962853917, 66.15748272227235),
    ((0, 1, 1), False,
     [0.8159646501340581, 0.4285175440527765, 1.0473910929831227],
     [0.08720054688171903, 0.05397862320058235, 0.042897285189780955],
     -438.2076894771926, 63.022207055713615),
    ((1, 1, 1), False,
     [0.8187659297223051, 0.3896772637183001, 0.10140375197931596, 1.0307015814102576],
     [0.10831180570640596, 0.11517362501677549, 0.11968592327260208, 0.04242900636422052],
     -433.4304984111142, 61.999846600945446),
    ((1, 0, 0), True,
     [0.8150293563999735, 0.46723715644418146, -0.04961330551553323, 1.029795305129036],
     [0.10669168637766684, 0.05742939861763559, 0.05958323106119472, 0.041996878938707946],
     -434.60819491822906, 66.24667866343728),
])
def test_default_arima_opg_and_wald(series, order, seasonal, params, se, ll, wald):
    """StataNow 19.5 MP with default convergence settings."""
    y, _ = series
    result = ws.ARIMA(
        y.cumsum() if order[1] else y, order=order,
        seasonal_order=(0, 0, 1, 4) if seasonal else (0, 0, 0, 0),
    ).fit()
    b = result.params.to_numpy(copy=True)
    errors = result.bse.to_numpy(copy=True)
    b[-1] = np.sqrt(b[-1])
    errors[-1] /= 2 * b[-1]
    np.testing.assert_allclose(b, params, rtol=1e-9, atol=0)
    np.testing.assert_allclose(errors, se, rtol=1e-9, atol=0)
    assert result.e["ll"] == pytest.approx(ll, abs=1e-9)
    assert result.e["chi2"] == pytest.approx(wald, rel=1e-9)
