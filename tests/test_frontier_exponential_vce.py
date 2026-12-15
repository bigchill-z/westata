"""StataNow 19.5 MP, frontier y a b, distribution(exponential)."""

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _sample(weak=False):
    rng = np.random.default_rng(99)
    n = 500
    a, b, v = rng.normal(size=(3, n))
    u = abs(rng.normal(scale=0.7, size=n)) if weak else rng.exponential(size=n)
    y = 1 + 0.8 * a - 0.4 * b + v - u
    return pd.DataFrame(dict(y=y, a=a, b=b, g=np.arange(n) // 5, w=1 + np.arange(n) % 3))


@pytest.mark.parametrize("vce,expected", [
    ("nonrobust", [0.105339503628, 0.058603639435, 0.060894540080, 0.118669107394, 0.224715362357]),
    ("robust", [0.103682380519, 0.056596660643, 0.061061036732, 0.113388209361, 0.232863569304]),
    ("opg", [0.108717416896, 0.061086335693, 0.061004172797, 0.125322666027, 0.219464529242]),
    ("cluster", [0.095708816935, 0.053873552348, 0.058543079297, 0.119422131127, 0.210349104633]),
])
def test_exponential_vce(vce, expected):
    frame = _sample()
    model = ws.Frontier.from_formula("y ~ a + b", frame, distribution="exponential")
    result = model.fit(cov_type=vce, cov_kwds={"groups": frame.g} if vce == "cluster" else None)
    np.testing.assert_allclose(result.bse, expected, rtol=1e-6)
    np.testing.assert_allclose(result.e["ll"], -868.9326516880599, rtol=1e-12)


def test_exponential_pweight():
    """[pw=w], tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12)."""
    result = ws.Frontier.from_formula(
        "y ~ a + b", _sample(), distribution="exponential", pweight="w"
    ).fit()
    np.testing.assert_allclose(result.e["ll"], -1721.4175880064224, rtol=1e-12)
    np.testing.assert_allclose(
        result.params, [0.899763468691, 0.865250696846, -0.394037279233, 0.088393997564, -0.189559467651],
        rtol=1e-6,
    )
    np.testing.assert_allclose(
        result.bse, [0.104393640253, 0.058200102239, 0.064178112847, 0.117090427734, 0.228808068539],
        rtol=1e-6,
    )


def test_exponential_weak_signal_tight_stata_refit():
    """Audit DGP, tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12)."""
    result = ws.Frontier.from_formula(
        "y ~ a + b", _sample(weak=True), distribution="exponential"
    ).fit(technique="bfgs")
    np.testing.assert_allclose(result.e["ll"], -745.9702691902797, rtol=1e-12)
    np.testing.assert_allclose(
        result.bse, [0.591905924836, 0.047137865681, 0.049264931, 0.169682377566, 7.765839472141],
        rtol=1e-5,
    )


@pytest.mark.parametrize("distribution,params,se", [
    ("hnormal",
     [0.888841237923, 0.8575818595833, -0.3671225127622, 0.0473143026445, -1.2057823350325],
     [0.592402949953, 0.0471955062981, 0.0493030649833, 0.2858830778374, 2.7043831587925]),
    ("exponential",
     [0.6045384818694, 0.8573836293594, -0.3670439404366, 0.1257893076486, -3.7625943747974],
     [0.5691702635158, 0.0471384853759, 0.0492657168884, 0.1644743381608, 7.444304262613]),
])
def test_default_frontier_weak_signal(distribution, params, se):
    result = ws.Frontier.from_formula(
        "y ~ a + b", _sample(weak=True), distribution=distribution
    ).fit()
    np.testing.assert_allclose(result.params, params, rtol=1e-9)
    np.testing.assert_allclose(result.bse, se, rtol=1e-9)
