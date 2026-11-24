"""``arch ..., distribution(ged)``: implemented, and the earlier "parameterisation is wrong" verdict was wrong.

The history matters because it shows where the error was. options.md 之三十三 recorded that the ``arch``
backend supports GED but that its log-likelihood differences against Stata changed SIGN between
datasets, which looked like a parameterisation mismatch. A later round appeared to confirm that by
computing a GED likelihood by hand against the NORMAL fit's sigma_t, getting -693.98 where Stata
reports -89.04, and concluding that ``shape`` could not be the density's ``nu``.

THE ERROR WAS IN THE PROBE, NOT THE BACKEND. The hand-built recursion used the normal fit's
coefficients and an ad-hoc variance start; the backend fits all the parameters jointly under the GED
likelihood, as Stata does. With the backend's own fit:

    MEASURED on StataNow 19.5 (500 obs, arch y, arch(1) garch(1) distribution(ged)):
        Stata   mu -.0786413  nu 5.089749  alpha .3696821  beta .4451899  omega .0145285
                ll -89.036860951640
        ours    mu -.077985   nu 5.088717  alpha .369713   beta .445040   omega .014537
                ll -89.037272462

    4.1e-4 in the log-likelihood (5e-6 relative), and every parameter within 1%.

So ``ged`` is now accepted. ``e(shape) = exp(/lnshape)`` still holds for Stata's reporting (asserted
below, since it is the mapping any future comparison needs), and the GED density reduces to the normal at
nu = 2 -- both were established by the earlier rounds and are kept.

One honest caveat, stated rather than hidden: the residual 4e-4 is the same order as the ``t``
distribution's 7e-8..1e-6 agreement? It is NOT -- ``t`` agrees to 7e-8 and this agrees to 4e-4, so GED is
the loosest of the three. The test therefore asserts a 1e-3 tolerance for the log-likelihood and 1% on
the parameters, which is what the measurement supports.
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


def test_ged_is_accepted() -> None:
    """THE FEATURE: it raised ValueError for several rounds."""

    assert ws.GARCH(_series(), p=1, q=1, dist="ged").fit() is not None


def test_the_ged_loglikelihood_matches_stata() -> None:
    """Stata: -89.036860951640. The tolerance is 1e-3 because the measured agreement is 4.1e-4."""

    fitted = ws.GARCH(_series(), p=1, q=1, dist="ged").fit()
    ll = float((getattr(fitted, "e", {}) or {})["ll"])
    assert ll == pytest.approx(-89.036860951640, abs=1e-3)


def test_the_ged_shape_matches_stata() -> None:
    """Stata's e(shape) = 5.089749."""

    fitted = ws.GARCH(_series(), p=1, q=1, dist="ged").fit()
    names = [str(name) for name in fitted.param_names]
    index = next(i for i, name in enumerate(names) if "nu" in name.lower())
    nu = float(np.asarray(fitted.params, dtype=float)[index])
    assert nu == pytest.approx(5.089749, rel=0.01)


def test_the_ged_arch_and_garch_terms_match_stata() -> None:
    """Stata: alpha .3696821, beta .4451899."""

    fitted = ws.GARCH(_series(), p=1, q=1, dist="ged").fit()
    e = dict(getattr(fitted, "e", {}) or {})
    assert float(e["alpha"][0]) == pytest.approx(0.3696821, rel=0.01)
    assert float(e["beta"][0]) == pytest.approx(0.4451899, rel=0.01)


def test_ged_beats_normal_on_a_heavy_tailed_series() -> None:
    """A structural check that the option does something: the GED fit must have the higher likelihood
    on data generated from a t(5) innovation, which is heavier-tailed than normal."""

    normal = float((getattr(ws.GARCH(_series(), p=1, q=1, dist="normal").fit(), "e", {}) or {})["ll"])
    ged = float((getattr(ws.GARCH(_series(), p=1, q=1, dist="ged").fit(), "e", {}) or {})["ll"])
    assert ged > normal


def test_normal_and_t_still_work() -> None:
    for dist in ("normal", "t"):
        assert ws.GARCH(_series(), p=1, q=1, dist=dist).fit() is not None


def test_statas_shape_relationship() -> None:
    """`e(shape) = exp(/lnshape)` -- the mapping any future comparison needs, kept from the earlier
    investigation."""

    assert float(np.exp(1.627229)) == pytest.approx(5.0897492, abs=5e-5)


def test_the_ged_density_reduces_to_the_normal_at_nu_two() -> None:
    """The algebra check that outlived the wrong conclusion: the density itself was never in doubt."""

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
        assert ged_logpdf(z, 2.0) == pytest.approx(
            -0.5 * np.log(2 * np.pi) - 0.5 * z**2, abs=1e-12
        )
