"""Independent probability sums and derivatives for truncated counts."""

import numpy as np
import pytest
from scipy import stats
from statsmodels.tools.numdiff import approx_fprime

from westata.estimators.counts import _CountLikelihood


@pytest.mark.parametrize("dispersion", ["constant", "mean"])
@pytest.mark.parametrize("lower, upper", [(1, None), (3, None), (2, 6), (35, 38)])
def test_conditional_mean_by_summation(dispersion, lower, upper):
    mu = np.array([0.4, 1.5, 4.0])
    model = _CountLikelihood(
        np.full(3, lower), np.log(mu)[:, None], family="nb",
        dispersion=dispersion, lower=lower, upper=upper,
    )
    a = 0.6
    size = mu / a if dispersion == "constant" else 1 / a
    y = np.arange(lower, (upper or 500) + 1)[:, None]
    mass = stats.nbinom.pmf(y, size, size / (size + mu))
    expected = (y * mass).sum(axis=0) / mass.sum(axis=0)
    np.testing.assert_allclose(model.predict([1, np.log(a)]), expected, rtol=1e-12)


@pytest.mark.parametrize("family", ["poisson", "nb"])
def test_weighted_positive_count_score(family):
    x = np.linspace(-2, 2, 40)
    model = _CountLikelihood(
        1 + np.arange(x.size) % 5, np.column_stack((np.ones_like(x), x)),
        family=family, lower=1, weights=x + 3, exposure=np.exp(x / 2),
    )
    theta = np.array([0.2, -0.3] + ([np.log(0.6)] if family == "nb" else []))
    expected = approx_fprime(theta, model.loglikeobs, centered=True)
    np.testing.assert_allclose(model.score_obs(theta), expected, atol=1e-8, rtol=1e-8)
    jacobian = approx_fprime(theta, model.score, centered=True)
    np.testing.assert_allclose(model.hessian(theta), jacobian, atol=1e-7, rtol=1e-8)


@pytest.fixture
def tnbreg_data():
    import pandas as pd

    # Reproduce the discrete audit draws through the frequency weights without importing its runner.
    rng = np.random.default_rng(20261024)
    x1, x2 = rng.normal(size=(2, 600))
    rng.integers(0, 3, size=600)
    rng.integers(0, 10, size=600)
    rng.binomial(1, 1 / (1 + np.exp(-(0.4 + 0.7 * x1 - 0.5 * x2))), size=600)
    mu = np.exp(0.3 + 0.5 * x1 - 0.3 * x2)
    rng.poisson(mu)
    y = rng.negative_binomial(2, 2 / (2 + mu))
    rng.random(600)
    rng.poisson(mu)
    rng.logistic(size=600)
    w = rng.integers(1, 4, size=600)
    return pd.DataFrame(dict(x1=x1, x2=x2, y=y, w=w)).query("y > 0").reset_index(drop=True)


@pytest.mark.parametrize("weight_type, iterations, alpha, se", [
    ("fweight", 6, -0.9529723411177655, 0.2147764894723282),
    ("pweight", 4, -0.9529723589820995, 0.3069175774945633),
])
def test_tnbreg_nonconcave_steps(tnbreg_data, weight_type, iterations, alpha, se):
    import westata as ws

    result = ws.TruncatedNegativeBinomial.from_formula(
        "y ~ x1 + x2", tnbreg_data, weights="w", weight_type=weight_type
    ).fit()
    assert result.e["ic"] == iterations
    assert result.params["/lnalpha"] == pytest.approx(alpha, abs=1e-11)
    assert result.bse["/lnalpha"] == pytest.approx(se, abs=1e-11)


def test_tnbreg_strict_stata_reference(tnbreg_data):
    import westata as ws

    model = ws.TruncatedNegativeBinomial.from_formula("y ~ x1 + x2", tnbreg_data)
    default = model.fit()
    np.testing.assert_allclose(
        default.params, [0.27123411980304024, 0.5937753605579895, -0.2383031453276135,
                         -0.8399447474058679], rtol=1e-11,
    )
    np.testing.assert_allclose(
        default.bse, [0.09225349478720558, 0.06814746052894065, 0.06180023113704627,
                      0.2996665069174221], rtol=1e-10,
    )
    assert default.e["ic"] == 4
    result = model.fit(tol=1e-12)
    # Stata 19.5, tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12).
    ref = [0.27123421034855066, 0.593775268253432, -0.2383031207428292, -0.839945361407504]
    np.testing.assert_allclose(result.params, ref, rtol=1e-8)
    np.testing.assert_allclose(np.asarray(result.predict(kind="n"))[0], 1.4058714429557015, rtol=1e-8)
    assert np.all(np.asarray(result.fittedvalues) >= 1)


@pytest.mark.parametrize("options, coef, se", [
    ({}, [0.32803835332387615, 0.7881197068474161],
     [0.09232800315789166, 0.07629610780713163]),
    ({"exposure": "t"}, [0.21175837625992716, 0.8302895010646807],
     [0.09286409398455994, 0.07719373109477919]),
    ({"offset": "z"}, [-0.4578283952221522, 0.9818761073399839],
     [0.09714561382958112, 0.08289559486627313]),
    ({"weights": "w", "weight_type": "fweight"}, [0.25595503004570935, 0.8165281619709595],
     [0.06819528195200425, 0.05460600536141871]),
    ({"weights": "w", "weight_type": "pweight"}, [0.25595503004570935, 0.8165281619709595],
     [0.10650117018020316, 0.07794817480937498]),
])
def test_ztp_default_stata_reference(options, coef, se):
    """StataNow 19.5 ztp after restricting to positive counts."""
    import pandas as pd
    import westata as ws

    rng = np.random.default_rng(39)
    x, z = rng.normal(size=(2, 250))
    y = rng.poisson(np.exp(0.2 + 0.8 * x + 0.3 * z))
    data = pd.DataFrame(dict(y=y, x=x, z=z, w=1 + np.arange(250) % 3, t=np.exp(0.3 * z)))
    data = data.query("y > 0").reset_index(drop=True)
    result = ws.TruncatedPoisson.from_formula("y ~ x", data, **options).fit()
    np.testing.assert_allclose(result.params, coef, rtol=1e-12)
    np.testing.assert_allclose(result.bse, se, rtol=1e-12)
