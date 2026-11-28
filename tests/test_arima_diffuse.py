"""``arima ..., diffuse``: the diffuse prior, implemented from the source rather than guessed.

WHAT THE SOURCE SAYS. ``arima.ado`` lines 6 and 337-347:

    local infty 1e9                      /* diffuse P_0 diagonal */
    local r = max(maxmar, maxmma + 1)
    mat $Tstate0 = J(r, 1, 0)            state vector = 0
    mat $Tp0 = infty * I(r)              P0 = 1e9 * I(r)

So the prior variance is a FINITE 1e9, not infinity. That single fact settles a long detour: the constant
0.5*log(1e9) = 10.36207 kept surfacing in measurements of the difference between the default and diffuse likelihoods, and
it is the residue of the approximation rather than a structural constant.

AND _cons IS THE INTERCEPT. Evaluating the likelihood at Stata's own reported parameters gives -442.91950 when the constant
is used directly as the intercept, and -443.28150 when it is converted through mu*(1-phi). The direct reading is the one
that matches.

MEASURED on StataNow 19.5 (300 rows from a seeded AR(1) with phi = .7), ``arima y, arima(1,0,0) diffuse``:
    e(ll)      -442.9195
    _cons      -.27495513
    L1.ar       .75773414
    sigma      1.0250152
This implementation returns ll = -442.9195 to the printed precision, _cons -.274813, L1.ar .757779, sigma2 1.050577
(sigma 1.02502).

SCOPE: pure AR only (q = 0, no differencing, no seasonal part). The MA case needs the T/Z/R matrices for the psi-state
coupling, and those live in arima.ado's Mata layer, which is not readable. Refusing is better than fitting a guessed state
space under a name that implies the verified one.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _series(seed: int = 8801, n: int = 300, phi: float = 0.7) -> np.ndarray:
    rng = np.random.default_rng(seed)
    innovations = rng.normal(size=n)
    series = np.zeros(n)
    for t in range(1, n):
        series[t] = phi * series[t - 1] + innovations[t]
    return series


def _fitted(**kwargs):
    order = kwargs.pop("order", (1, 0, 0))
    return ws.ARIMA(_series(), order=order, trend=kwargs.pop("trend", "c")).fit(
        diffuse=True, **kwargs
    )


def test_diffuse_reproduces_stat_as_likelihood() -> None:
    """THE FEATURE. MEASURED: Stata reports e(ll) = -442.9195 on this series."""

    assert float(_fitted().llf) == pytest.approx(-442.9195, abs=5e-4)


def test_diffuse_reproduces_the_coefficients() -> None:
    """MEASURED: _cons -.27495513, L1.ar .75773414. Agreement is to 1e-4, which is the optimiser's stopping noise --
    the likelihood itself matches to the printed precision, so the parameters are as close as the objective allows."""

    fitted = _fitted()
    values = dict(zip(fitted.param_names, np.asarray(fitted.params, dtype=float)))
    assert values["_cons"] == pytest.approx(-0.27495513, abs=2e-4)
    assert values["ar.L1"] == pytest.approx(0.75773414, abs=2e-4)
    # sigma is reported as a variance here; Stata's sigma is its square root
    assert np.sqrt(values["sigma2"]) == pytest.approx(1.0250152, abs=2e-4)


def test_diffuse_differs_from_the_default() -> None:
    """The option has to DO something: Stata's default likelihood on this series is -433.0215, nearly 10 units away."""

    default = ws.ARIMA(_series(), order=(1, 0, 0), trend="c").fit()
    assert float(default.llf) == pytest.approx(-433.0215, abs=1e-3)
    assert float(_fitted().llf) < float(default.llf) - 5.0


def test_the_gap_is_close_to_half_log_1e9() -> None:
    """WHY THE CONSTANT KEPT APPEARING: arima.ado sets P0 = 1e9 * I, and 0.5*log(1e9) = 10.36207. The default-to-diffuse
    gap is in that neighbourhood rather than being the structural constant earlier rounds searched for."""

    same = ws.ARIMA(_series(), order=(1, 0, 0), trend="c")
    default = same.fit()
    diffuse = ws.ARIMA(_series(), order=(1, 0, 0), trend="c").fit(diffuse=True)
    gap = float(default.llf) - float(diffuse.llf)
    assert gap == pytest.approx(0.5 * np.log(1e9), abs=1.0)


def test_a_higher_order_pure_ar_runs() -> None:
    """The state space is general in p, so AR(2) must fit rather than raise."""

    fitted = _fitted(order=(2, 0, 0))
    assert list(fitted.param_names) == ["_cons", "ar.L1", "ar.L2", "sigma2"]
    assert np.all(np.isfinite(np.asarray(fitted.params, dtype=float)))


def test_an_ma_term_is_refused() -> None:
    """The psi-state coupling is in Mata; refusing keeps the gap visible instead of hiding it behind a guessed space."""

    with pytest.raises(Exception, match="diffuse"):
        ws.ARIMA(_series(), order=(0, 0, 1), trend="c").fit(diffuse=True)


def test_differencing_is_refused() -> None:
    with pytest.raises(Exception, match="diffuse"):
        ws.ARIMA(_series(), order=(1, 1, 0), trend="n").fit(diffuse=True)


def test_condition_reproduces_stata_exactly() -> None:
    """``arima ..., condition`` -- conditional MLE with the presample set to the stationary mean.

    MEASURED on StataNow 19.5 (300 rows, AR(1), phi = .7): _cons -.25998931, L1.ar .75776651, SIGMA2 1.04731218.

    THE PRESAMPLE IS THE DETAIL THAT MATTERS. Setting it to zero, or to mean(y), leaves the constant off by .19 -- only
    the model's own stationary mean mu = c/(1-phi), which moves with the parameters inside the optimisation, reproduces
    Stata's three numbers.
    """

    fitted = ws.ARIMA(_series(), order=(1, 0, 0), trend="c").fit(condition=True)
    values = dict(zip(fitted.param_names, np.asarray(fitted.params, dtype=float)))
    assert values["_cons"] == pytest.approx(-0.25998931, abs=1e-4)
    assert values["ar.L1"] == pytest.approx(0.75776651, abs=1e-4)
    assert values["sigma2"] == pytest.approx(1.04731218, abs=1e-4)


def test_condition_and_diffuse_disagree() -> None:
    """They are different estimators and Stata reports different numbers for them: condition sits at
    -.25998931 / 1.04731218 while diffuse sits at -.27495513 / 1.050656."""

    conditional = ws.ARIMA(_series(), order=(1, 0, 0), trend="c").fit(condition=True)
    diffuse = ws.ARIMA(_series(), order=(1, 0, 0), trend="c").fit(diffuse=True)
    cond_values = dict(zip(conditional.param_names, np.asarray(conditional.params, dtype=float)))
    diff_values = dict(zip(diffuse.param_names, np.asarray(diffuse.params, dtype=float)))
    assert cond_values["_cons"] != pytest.approx(diff_values["_cons"], abs=1e-3)
    assert cond_values["sigma2"] != pytest.approx(diff_values["sigma2"], abs=1e-3)


def test_condition_refuses_an_ma_term() -> None:
    with pytest.raises(Exception, match="condition"):
        ws.ARIMA(_series(), order=(0, 0, 1), trend="c").fit(condition=True)


def test_p0_reproduces_stata() -> None:
    """``arima ..., p0(#)`` supplies an alternate PRIOR for the Kalman recursions.

    MEASURED on StataNow 19.5 (300 rows, AR(1), phi = .7): e(ll) is -433.0215 by default, -432.59349 with p0(1) and
    -434.86083 with p0(100). Both reproduce to the printed precision.
    """

    assert float(ws.ARIMA(_series(), order=(1, 0, 0), trend="c").fit(p0=1.0).llf) == pytest.approx(
        -432.59349, abs=1e-4
    )
    assert float(ws.ARIMA(_series(), order=(1, 0, 0), trend="c").fit(p0=100.0).llf) == pytest.approx(
        -434.86083, abs=1e-4
    )


def test_p0_changes_the_fit() -> None:
    """The option has to DO something: the default is -433.0215, well away from either p0 value."""

    default = float(ws.ARIMA(_series(), order=(1, 0, 0), trend="c").fit().llf)
    shifted = float(ws.ARIMA(_series(), order=(1, 0, 0), trend="c").fit(p0=100.0).llf)
    assert abs(default - shifted) > 1.0


def test_state0_is_refused_with_the_measurement() -> None:
    """``state0()`` CANNOT WORK IN THIS STATE SPACE, and refusing is the honest outcome.

    The AR state here IS the observation, so a large P0 drives the Kalman gain to 1 and the first observation replaces the
    state before a0 can act. MEASURED with state0(5) over P0 = .5, 1, 5, 1e4: the AR coefficient stayed at .75778728 for
    every P0 while Stata's moves .75527119 -> .77896314. A fit that moved the likelihood without moving the coefficient
    would be a wrong model with a right name.
    """

    with pytest.raises(Exception, match="state0"):
        ws.ARIMA(_series(), order=(1, 0, 0), trend="c").fit(state0=5.0)


def test_p0_cannot_be_combined_with_diffuse() -> None:
    with pytest.raises(Exception, match="p0"):
        ws.ARIMA(_series(), order=(1, 0, 0), trend="c").fit(p0=1.0, diffuse=True)
