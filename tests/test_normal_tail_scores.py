"""Likelihood and score consistency for rare selection and frontier residuals."""

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad
from scipy.special import log_ndtr

import westata as ws
from westata.estimators.limited import _heckman_ml_row_loglike, _heckman_ml_row_scores
from westata.estimators.nonlinear import (
    frontier_conditional_mean_loglike,
    frontier_gradient,
    frontier_loglike,
    frontier_tnormal_loglike,
)


@pytest.mark.parametrize("direction", [1, -1])
@pytest.mark.parametrize("distance,span", [(10., 47.), (1e6, np.inf), (1e8, 2.), (1e8, 1e-5)])
def test_truncated_regression_tail_matches_conditional_moments(direction, distance, span):
    # Integrate in units of the typical excess 1/distance, independently
    # of the estimator's boundary formulas and fixed quadrature nodes.
    sigma = 2.0
    u = np.array([0.25, 0.5, 1.5]) * min(1.0, span / 2)
    sample = pd.DataFrame({"y": direction * sigma * u / distance})
    far = sigma * span / distance if np.isfinite(span) else None
    bounds = dict(lower=0, upper=far) if direction > 0 else dict(upper=0, lower=None if far is None else -far)
    model = ws.TruncatedRegress.from_formula("y ~ 1", sample, **bounds)
    theta = np.array([-direction * distance * sigma, np.log(sigma)])

    def density(t):
        return np.exp(-t - 0.5 * (t / distance) ** 2)

    moments = [quad(lambda t: t**k * density(t), 0, span, epsabs=1e-14, epsrel=1e-13)[0]
               for k in range(3)]
    normalizer, first, second = moments
    centered = u - first / normalizer
    expected = np.log(density(u) * distance / (sigma * normalizer))
    score = [direction * centered.sum() / (distance * sigma),
             (2 * centered + (u**2 - second / normalizer) / distance**2).sum()]
    np.testing.assert_allclose(model._loglike_obs(theta), expected, atol=2e-13, rtol=0)
    np.testing.assert_allclose(model._score_obs(theta), score, rtol=2e-12, atol=1e-22)


def test_heckman_selected_and_censored_tail_scores():
    x = np.ones((2, 1))
    z = np.array([[-1.0], [1.0]])
    y = np.array([0.7, np.nan])
    theta = np.array([0.1, 45.0, 0.15, 0.1])
    scores = _heckman_ml_row_scores(theta, y, x, z)
    for i, step in enumerate(np.eye(4) * 1e-5):
        up = _heckman_ml_row_loglike(theta + step, y, x, z)
        down = _heckman_ml_row_loglike(theta - step, y, x, z)
        np.testing.assert_allclose(scores[:, i], (up - down) / 2e-5, rtol=1e-7, atol=5e-8)


@pytest.mark.parametrize("cost", [False, True])
def test_frontier_tail_gradient(cost):
    x = np.ones((1, 1))
    y = np.array([-60.0 if cost else 60.0])
    gradient = frontier_gradient(np.zeros(3), y, x, cost=cost)
    for i, step in enumerate(np.eye(3) * 1e-5):
        up = frontier_loglike(step, y, x, cost=cost)
        down = frontier_loglike(-step, y, x, cost=cost)
        assert gradient[i] == pytest.approx((up - down) / 2e-5, abs=1e-7, rel=1e-7)


def test_truncated_frontier_both_normal_probabilities_underflow():
    x = np.ones((1, 1))
    y = np.array([20.0])
    theta = np.array([0., -40., 0., 0.])
    expected = -0.5 * np.log(2 * np.pi) - 200 + log_ndtr(-60.) - log_ndtr(-40 * np.sqrt(2))
    for function, args in [(frontier_tnormal_loglike, ()),
                           (frontier_conditional_mean_loglike, (x,))]:
        assert function(theta, y, x, *args) == pytest.approx(expected, abs=2e-12)


@pytest.mark.parametrize("x", [10.1, 40., 1e4, 1e9])
def test_signed_mills_curvature_matches_conditional_variance(x):
    from scipy.integrate import quad

    from westata.estimators._normal_tail import inverse_mills, mills_curvature

    # For a standard normal U > x, integrate the excess x*(U-x) on a fixed scale.
    def moment(k):
        return quad(lambda t: t**k * np.exp(-t - 0.5 * (t/x)**2), 0, np.inf,
                    epsabs=1e-13, epsrel=1e-13)[0]

    variance = (moment(2) / moment(0) - (moment(1) / moment(0))**2) / x**2
    index = np.array([-x, x])
    signed = np.array([1., -1.]) * inverse_mills(-np.abs(index))
    np.testing.assert_allclose(abs(signed), x / moment(0), rtol=2e-15)
    np.testing.assert_allclose(mills_curvature(index, signed), 1 - variance, rtol=2e-15)


def test_selection_probit_covariance_is_invariant_to_units():
    from westata.estimators.limited import _probit_fit

    x = np.repeat([-1., 0., 1.], 10)
    design = np.column_stack([np.ones_like(x), x])
    selected = (np.tile(np.arange(10), 3) < 5 + 3*x).astype(float)
    units = np.array([1., 1e7])
    coef, cov = _probit_fit(selected, design)
    scaled_coef, scaled_cov = _probit_fit(selected, design * units)
    np.testing.assert_allclose(scaled_coef * units, coef, atol=1e-12)
    np.testing.assert_allclose(scaled_cov * np.outer(units, units), cov,
                               rtol=1e-12, atol=1e-14)
