"""GARCH with a negative beta: the self-built fallback.

`arch` the package constrains beta >= 0, so data whose GARCH weight should be negative leave the
estimate parked on the boundary and report a worse likelihood than Stata.

MEASURED on StataNow 19.5, 400 periods, h_t = 1.0 + 0.30*e^2_{t-1} - 0.12*h_{t-1} (built so that beta
is negative):

    source   mu          omega      alpha      beta        ll
    Stata    .02267455   .86154206  .35528479  -.07730527  -582.87593
    package  .0226372    .8614547   .3541186   -.0775982   -582.878831   (after this change)

Before the fallback the package returned beta 0.0 and ll -583.416907 -- on the constraint boundary, 0.54
worse than Stata.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _negative_beta_series() -> np.ndarray:
    rng = np.random.default_rng(9901)
    n = 400
    y = np.zeros(n)
    e = rng.normal(size=n)
    h = np.zeros(n)
    h[0] = 1.0
    for t in range(1, n):
        h[t] = 1.0 + 0.30 * e[t - 1] ** 2 - 0.12 * h[t - 1]
        if h[t] <= 1e-8:
            h[t] = 1e-8
        y[t] = np.sqrt(h[t]) * e[t]
    return y


def test_beta_is_allowed_to_be_negative() -> None:
    """THE POINT OF THE CHANGE. The package's constraint would pin this at 0."""

    fitted = ws.GARCH(_negative_beta_series(), p=1, q=1).fit()
    beta = float(fitted.params["beta[1]"])

    assert beta < 0.0, f"beta stayed on the non-negative boundary: {beta}"
    assert beta == pytest.approx(-0.07730527, abs=5e-3)


def test_the_likelihood_is_close_to_stata() -> None:
    fitted = ws.GARCH(_negative_beta_series(), p=1, q=1).fit()

    assert float(fitted.e["ll"]) == pytest.approx(-582.87593, abs=5e-3)


def test_the_other_parameters_are_close_to_stata() -> None:
    """A fallback that moved beta but left alpha/omega wrong would pass the tests above."""

    fitted = ws.GARCH(_negative_beta_series(), p=1, q=1).fit()

    assert float(fitted.params["mu"]) == pytest.approx(0.02267455, abs=1e-3)
    assert float(fitted.params["omega"]) == pytest.approx(0.86154206, abs=5e-3)
    assert float(fitted.params["alpha[1]"]) == pytest.approx(0.35528479, abs=5e-3)


def test_a_normal_series_is_untouched() -> None:
    """The fallback must not fire when beta is interior -- that would replace a correct fit."""

    rng = np.random.default_rng(7701)
    n = 500
    y = np.zeros(n)
    e = rng.normal(size=n)
    h = np.zeros(n)
    h[0] = 1.0
    for t in range(1, n):
        h[t] = 0.05 + 0.30 * e[t - 1] ** 2 + 0.60 * h[t - 1]
        y[t] = np.sqrt(h[t]) * e[t]

    fitted = ws.GARCH(y, p=1, q=1).fit()

    # Interior, not on the boundary: that is what makes the fallback a no-op here.
    assert 0.05 < float(fitted.params["beta[1]"]) < 0.95
    assert np.isfinite(float(fitted.e["ll"]))
