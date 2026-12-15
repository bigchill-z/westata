"""Check ZIP/ZINB likelihood derivatives independently of the optimizer."""

import numpy as np
import pytest
from statsmodels.tools.numdiff import approx_fprime, approx_hess

from westata.estimators.counts import _CountLikelihood


@pytest.mark.parametrize("family", ["poisson", "nb"])
@pytest.mark.parametrize("link", ["logit", "probit"])
def test_mixture_derivatives(family, link):
    rng = np.random.default_rng(41)
    x, z = rng.normal(size=(2, 120))
    y = rng.poisson(1.3, size=x.size)
    y[::3] = 0
    design = np.column_stack((np.ones_like(x), x))
    model = _CountLikelihood(
        y, design, family=family, inflate_exog=np.column_stack((design, z)),
        inflate_link=link, exposure=np.exp(0.2*z),
    )
    theta = np.array([0.2, -0.3, -0.4, 0.1, 0.25])
    if family == "nb":
        theta = np.r_[theta, np.log(0.6)]
    reference = approx_fprime(theta, model.loglikeobs, centered=True)
    np.testing.assert_allclose(model.score_obs(theta), reference, atol=1e-8, rtol=1e-8)
    np.testing.assert_allclose(model.score(theta), reference.sum(axis=0), atol=1e-7)
    np.testing.assert_allclose(
        model.hessian(theta), approx_hess(theta, model.loglike, epsilon=1e-4),
        atol=5e-6, rtol=1e-6,
    )


def test_near_poisson_mass_matches_nb_probability_recurrence():
    from westata.estimators.counts import _nb_logpmf

    y = np.arange(12, dtype=float)
    mu = np.full_like(y, 2.5)
    a = 1e-9
    probability = [np.exp(-np.log1p(a * mu[0]) / a)]
    for k in range(1, len(y)):
        ratio = (1 + (k - 1) * a) * mu[0] / (k * (1 + a * mu[0]))
        probability.append(probability[-1] * ratio)
    np.testing.assert_allclose(_nb_logpmf(y, mu, a), np.log(probability), atol=1e-13, rtol=0)
