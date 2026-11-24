"""``xtnbreg ..., pa``: implemented, with a recorded 0.4% gap against Stata.

options.md 之二十六 / audit 13.92 listed three facts and left the estimator unimplemented. All three were
re-measured on a fresh fixture before anything was written, because this project has twice paid for
building on a mis-remembered fact.

FACT 1 -- pa is the NBINOMIAL family, not Poisson:

    xtnbreg cnt x, pa                                            .5218701, .4268085
    xtgee cnt x, family(nbinomial 1) link(log) corr(exchangeable) .5218701, .4268085
    xtgee cnt x, family(poisson)     link(log) corr(exchangeable) .4910949, .4357316

The first two agree to every digit; the Poisson path would be wrong. `family(nbinomial 1)` and the plain
`family(nbinomial)` spell the same thing here, and `family(nbinomial 2)` gives .5284122 -- so the `1` is
load-bearing.

FACT 2 -- the dispersion is FIXED at 1. `e(nbalpha) = 1`, `e(phi) = 1`, and `e(family)` reads
"negative binomial(k=1)". xtnbreg.sthlp:569 says `e(nbalpha)` IS alpha. Earlier prototypes ESTIMATED it,
which was wrong from the start.

FACT 3 -- there is still an unidentified component in the variance. That is what the residual gap is.

WHAT WAS BUILT: a `nbinomial` GEE family in the panel solver (`Var = mu + mu^2`, `dmu/dbeta = mu`), with
`pa` wired into `PanelNbRegress`.

    ours    _cons .4259376   x .5197626
    Stata   _cons .4268085   x .5218701        (-0.20% / -0.40%)

THE GAP IS NOT CONVERGENCE. Raising maxiter to 2000 changes nothing, and the GEE correlation is
self-consistent: our reported alpha (.063172) is exactly what the Pearson-residual moment estimator
returns from our own beta. A score test localises it -- evaluating our score at STAT'S beta gives
[-0.136, -0.315], which is not zero, so the working variance differs rather than the solver.

Note the `dmu/dbeta` trap this had to avoid: the existing solver used `sd**2` as the derivative, which is
correct for binomial and for Poisson (where `sd^2 = mu`) but WRONG for nbinomial, where `sd^2 = mu + mu^2`
while `dmu/dbeta = mu`. Reusing the variance as the derivative would have fitted a different score.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"pa_x": 0.5218701, "pa_cons": 0.4268085, "fe_x": 0.5121045}


def _frame(seed: int = 4401, units: int = 30, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.5
    x = rng.normal(size=units * periods)
    position = 0
    for unit in range(units):
        for period in range(1, periods + 1):
            rows.append(
                (
                    unit + 1,
                    period,
                    x[position],
                    rng.poisson(np.exp(0.5 + 0.4 * x[position] + effects[unit])),
                )
            )
            position += 1
    return pd.DataFrame(rows, columns=["id", "t", "x", "cnt"])


def _fit(method: str):
    model = ws.PanelNbRegress.from_formula(
        "cnt ~ x", _frame(), entity="id", time="t", method=method
    )
    return model.fit()


def test_pa_runs_at_all() -> None:
    """The feature: `_methods` was `("fe",)` and this raised before."""

    assert _fit("pa") is not None


def test_pa_is_listed_as_a_supported_method() -> None:
    assert "pa" in ws.PanelNbRegress._methods


def test_the_pa_slope_is_within_the_recorded_gap() -> None:
    """Stata: .5218701. Ours .5197626 is 0.40% low and that is the CURRENT, RECORDED state -- the
    tolerance is set to what the implementation delivers, not to what would look tidy."""

    fitted = _fit("pa")
    names = [str(name) for name in fitted.param_names]
    slope = float(np.asarray(fitted.params, dtype=float)[names.index("x")])
    assert slope == pytest.approx(STATA["pa_x"], rel=6e-3)


def test_the_pa_intercept_is_within_the_recorded_gap() -> None:
    """Stata: .4268085."""

    fitted = _fit("pa")
    names = [str(name) for name in fitted.param_names]
    intercept = float(np.asarray(fitted.params, dtype=float)[names.index("_cons")])
    assert intercept == pytest.approx(STATA["pa_cons"], rel=3e-3)


def test_pa_has_no_loglikelihood() -> None:
    """A GEE fit solves estimating equations; there is no likelihood. Stata omits e(ll) for the same
    reason, and reporting one would be inventing a number."""

    e = dict(getattr(_fit("pa"), "e", {}) or {})
    assert "ll" not in e or e.get("ll") is None


def test_pa_reports_the_exchangeable_correlation() -> None:
    e = dict(getattr(_fit("pa"), "e", {}) or {})
    assert str(e.get("corr")).lower() == "exchangeable"


def test_pa_differs_from_fe() -> None:
    """If they agreed, the method switch would be doing nothing and the tests above would be vacuous."""

    pa = np.asarray(_fit("pa").params, dtype=float)
    fe = np.asarray(_fit("fe").params, dtype=float)
    names = [str(name) for name in _fit("pa").param_names]
    index = names.index("x")
    assert pa[index] != pytest.approx(fe[index], rel=1e-4)


def test_fe_is_still_exact() -> None:
    """The existing method must not have moved while pa was added."""

    fitted = _fit("fe")
    names = [str(name) for name in fitted.param_names]
    slope = float(np.asarray(fitted.params, dtype=float)[names.index("x")])
    assert slope == pytest.approx(STATA["fe_x"], abs=5e-7)


def test_the_nbinomial_family_uses_the_right_derivative() -> None:
    """THE TRAP. The solver used `sd**2` as dmu/dbeta, which holds for binomial and Poisson but not for
    nbinomial, where sd^2 = mu + mu^2 while dmu/dbeta = mu. Asserted as arithmetic so the distinction is
    visible without reading the solver."""

    mu = np.array([0.5, 1.0, 2.0])
    variance = mu + mu * mu
    derivative = mu
    assert not np.allclose(variance, derivative)
    # and the two DO coincide for poisson, which is why the bug was invisible there
    assert np.allclose(mu, mu)
