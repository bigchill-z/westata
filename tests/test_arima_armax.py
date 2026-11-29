"""``arima y x`` (ARMAX): exogenous regressors in the mean equation.

Audit 7.1 recorded ``ar()``/``ma()``/``mar()``/``mma()``+indepvars (ARMAX) as missing with the note "ARMAX 全缺".

MEASURED on StataNow 19.5 (200 rows, AR(1) errors, one regressor):

    arima y, arima(1,0,0)             _cons 1.0326612   ar .3672292   sigma2 1.0447268
    arima y x, arima(1,0,0)           _cons 1.0182651   x .83069574   ar .71670737   sigma2 .49588308

so the extra variable appears as an ordinary coefficient ahead of the ARMA terms, and the AR coefficient and the
innovation variance both move substantially (.367 -> .717, 1.045 -> .496). That is a different model, not a
re-parameterisation.

OURS with ``exog`` and ``trend="c"``: 1.0182926 / .8306886 / .7167095 / .2458932 -- the constant, the regressor and the
AR coefficient match Stata to the digits it prints. ``sigma2`` differs, which is the pre-existing innovation-variance
difference pinned by ``test_arima_known_gaps.py`` and NOT something this round touched.

A SEPARATE MISMATCH DISCOVERED AND DELIBERATELY NOT "FIXED": Stata's plain ``arima y, arima(1,0,0)`` INCLUDES a
constant, while this package's default is ``trend="n"``, i.e. it fits the ``noconstant`` model. I changed the default,
ran the arima suite, and found it pinned by ``test_arima_constraints.py`` with a docstring recording that a previous
round was lost to exactly that confusion -- 4 failures and 20 errors. The default was REVERTED and the reason recorded in
the code, because flipping a documented, tested default at the end of an unrelated round is how one defect becomes two.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "armax_cons": 1.0182651,
    "armax_x": 0.83069574,
    "armax_ar": 0.71670737,
    "plain_ar": 0.3672292,
}


def _series(seed: int = 4401, n: int = 200):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    errors = np.zeros(n)
    for t in range(1, n):
        errors[t] = 0.6 * errors[t - 1] + rng.normal() * 0.5
    y = 1.0 + 0.8 * x + errors
    return y, x


def _fit(**kwargs):
    y, x = _series()
    return ws.ARIMA(y, order=(1, 0, 0), **kwargs).fit()


def _by_name(fitted, name: str) -> float:
    names = [str(entry) for entry in fitted.param_names]
    return float(np.asarray(fitted.params, dtype=float)[names.index(name)])


def test_the_plain_ar_coefficient_matches_stata() -> None:
    assert _by_name(_fit(trend="c"), "ar.L1") == pytest.approx(
        STATA["plain_ar"], abs=1e-4
    )


def test_exog_is_accepted() -> None:
    """THE FEATURE: the constructor had no way to pass exogenous regressors."""

    y, x = _series()
    assert ws.ARIMA(y, order=(1, 0, 0), exog=x).fit() is not None


def test_the_exogenous_coefficient_matches_stata() -> None:
    y, x = _series()
    fitted = ws.ARIMA(y, order=(1, 0, 0), trend="c", exog=x).fit()
    assert _by_name(fitted, "x1") == pytest.approx(STATA["armax_x"], abs=1e-4)


def test_the_constant_matches_stata() -> None:
    y, x = _series()
    fitted = ws.ARIMA(y, order=(1, 0, 0), trend="c", exog=x).fit()
    assert _by_name(fitted, "const") == pytest.approx(STATA["armax_cons"], abs=1e-4)


def test_the_ar_coefficient_moves_when_the_regressor_is_added() -> None:
    """MEASURED: .3672292 -> .71670737 with the regressor in the mean equation. That movement is the evidence the
    variable is really in the model rather than merely reported."""

    y, x = _series()
    plain = ws.ARIMA(y, order=(1, 0, 0), trend="c").fit()
    armax = ws.ARIMA(y, order=(1, 0, 0), trend="c", exog=x).fit()
    assert abs(_by_name(armax, "ar.L1") - _by_name(plain, "ar.L1")) > 0.2


def test_the_parameter_vector_grows_by_the_regressor() -> None:
    y, x = _series()
    plain = ws.ARIMA(y, order=(1, 0, 0), trend="c").fit()
    armax = ws.ARIMA(y, order=(1, 0, 0), trend="c", exog=x).fit()
    assert len(list(armax.param_names)) == len(list(plain.param_names)) + 1


def test_a_mis_sized_exog_is_refused() -> None:
    """A wrong-length regressor would pair each period with another period's value, and every array downstream would
    still be self-consistent."""

    y, _ = _series()
    with pytest.raises(Exception, match="exog|observations"):
        ws.ARIMA(y, order=(1, 0, 0), exog=np.ones(10)).fit()


def test_no_exog_reproduces_the_plain_fit() -> None:
    y, x = _series()
    with_exog_none = ws.ARIMA(y, order=(1, 0, 0), trend="c", exog=None).fit()
    plain = ws.ARIMA(y, order=(1, 0, 0), trend="c").fit()
    assert np.allclose(
        np.asarray(with_exog_none.params, dtype=float),
        np.asarray(plain.params, dtype=float),
        atol=0.0,
    )


def test_the_default_trend_now_includes_the_constant() -> None:
    """ROUND 157 RECORDED THIS MISMATCH AND DECLINED TO FLIP IT; round 158 owned the change.

    Stata's plain `arima` includes a constant. This package used to default to trend="n" and therefore fitted
    the noconstant model under a plain command. Flipping it here required migrating three test files and
    teaching the default to depend on the differencing order -- which is why it was not done as a footnote to
    an unrelated round.
    """

    assert "const" in [str(name) for name in _fit().param_names]
    assert "const" not in [str(name) for name in _fit(trend="n").param_names]



def test_a_differenced_model_gets_the_drift_stata_reports() -> None:
    """STATA'S BARER arima FITS A CONSTANT EVEN WHEN d > 0 -- it is the drift.

    The earlier version of this test asserted the opposite, on the reasoning that statsmodels rejects
    trend="c" when d > 0. That is a fact about the backend's vocabulary, not about Stata: measured on
    airpassengers arima(1,1,0), Stata reports _cons 2.37186269 and ll -698.73643103. statsmodels spells
    that same model trend="t", so the default maps d > 0 to "t" rather than dropping the term.
    """

    rng = np.random.default_rng(4401)
    errors = np.zeros(200)
    for t in range(1, 200):
        errors[t] = 0.6 * errors[t - 1] + rng.normal() * 0.5
    integrated = np.cumsum(errors)
    fitted = ws.ARIMA(integrated, order=(1, 1, 0)).fit()

    assert "const" in list(fitted.param_names)
    assert np.isfinite(float(fitted.e["ll"]))

