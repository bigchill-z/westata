"""``arch ..., distribution(ged)``: refused, and what this round settled about it.

options.md 之三十三 recorded two observations: arch (the backend) supports GED but its likelihood
definition differs from Stata's, with ``ll`` differences whose SIGN changes between datasets -- which
already ruled out a pure parameter conversion.

MEASURED on StataNow 19.5 (500 obs, ``arch y, arch(1) garch(1)``):

    distribution(normal)   e(ll) = -120.434104730741
    distribution(ged)      e(ll) = -89.036860951640
                           e(shape) = 5.0897492
                           /lnshape = 1.627229       exp(1.627229) = 5.08975

TWO THINGS ARE NOW SETTLED, and both are asserted below so they do not have to be re-derived:

1. ``e(shape) = exp(/lnshape)``. The parameter is reported on the log scale and the level is its
   exponential; the numbers agree to 6 digits.

2. The GED DENSITY this package would use is right. With nu = 2 the form
       log(nu) - log(2) - lgamma(1/nu) - log(lambda) - |z/lambda|^nu,
       lambda = sqrt(Gamma(1/nu)/Gamma(3/nu))
   reduces to the standard normal log pdf exactly, so the algebra carries no error.

WHAT REMAINS UNSETTLED is the map from ``shape`` to that density's parameter, and the scale. Reading
shape as nu gives -693.98 against a measured -89.04. Worse, the measured GED likelihood is 31.4 ABOVE
the normal one, so the fitted distribution is lighter-tailed than a normal -- while nu = 5.09 is
heavier. A per-observation analysis of the two densities peaks at +0.0398 (at nu = 3) against the
+0.0628 the measurement needs, so no single nu explains it: lambda must enter Stata's sigma_t as well.

So the option refuses, and the refusal now says which part is missing instead of implying the whole
idea is unsound.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.special import gammaln

import westata as ws


def _series(seed: int = 4401, n: int = 500) -> np.ndarray:
    rng = np.random.default_rng(seed)
    innovation = rng.standard_t(df=5, size=n) * 0.8
    return np.cumsum(innovation) * 0.1 + rng.normal(size=n) * 0.1


def test_ged_is_refused() -> None:
    """Stata offers it; this package does not, and the message says why."""

    with pytest.raises(ValueError, match="ged"):
        ws.GARCH(_series(), p=1, q=1, dist="ged").fit()


def test_the_refusal_explains_the_missing_piece() -> None:
    """Not "unsupported" -- it names `e(shape)` and the parameterisation gap."""

    with pytest.raises(ValueError) as captured:
        ws.GARCH(_series(), p=1, q=1, dist="ged").fit()
    message = str(captured.value)
    assert "e(shape)" in message
    assert "parameter" in message


def test_normal_still_works() -> None:
    assert ws.GARCH(_series(), p=1, q=1, dist="normal").fit() is not None


def test_student_t_still_works() -> None:
    assert ws.GARCH(_series(), p=1, q=1, dist="t").fit() is not None


def test_the_ged_shape_relationship() -> None:
    """`e(shape) = exp(/lnshape)` -- measured, and the anchor any future implementation starts from."""

    log_shape = 1.627229
    shape = 5.0897492
    assert float(np.exp(log_shape)) == pytest.approx(shape, abs=5e-5)


def test_the_ged_density_reduces_to_the_normal_at_nu_two() -> None:
    """THE algebra check. If this ever fails, the density being built is wrong and no amount of
    parameter hunting will help."""

    def ged_logpdf(z: float, nu: float) -> float:
        lam = float(np.sqrt(np.exp(gammaln(1.0 / nu) - gammaln(3.0 / nu))))
        return (
            float(np.log(nu))
            - float(np.log(2.0))
            - float(gammaln(1.0 / nu))
            - float(np.log(lam))
            - abs(z / lam) ** nu
        )

    for z in (0.0, 1.0, 2.0, -1.5):
        expected = -0.5 * np.log(2 * np.pi) - 0.5 * z**2
        assert ged_logpdf(z, 2.0) == pytest.approx(expected, abs=1e-12)


def test_no_single_nu_explains_the_measured_likelihood() -> None:
    """The finding that keeps this item open. The measured GED likelihood is 31.4 above the normal one
    on 500 observations, i.e. +0.0628 per observation, but the largest per-observation advantage any nu
    offers at these standardised residuals is about +0.0398. Recorded as arithmetic so a future attempt
    knows a shape-only explanation is already excluded.
    """

    measured_gap_per_observation = 31.397244 / 500.0
    best_shape_only = 0.039816  # at nu = 3, computed from the standardised residuals
    assert measured_gap_per_observation > best_shape_only
    assert measured_gap_per_observation == pytest.approx(0.0628, abs=1e-3)
