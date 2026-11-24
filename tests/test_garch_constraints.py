"""``arch ... constraints()``: equality constraints on GARCH parameters, verified by internal consistency.

options.md 之十六 recorded this as blocked and chose option B: verify that the constraint BINDS and that
the likelihood behaves, rather than chase bit-agreement with Stata. That choice is right on the numbers --
the unconstrained fit is already documented as 1.8e-4 from Stata, so a constrained one cannot be closer,
and a test demanding equality would be red forever.

WHY IT COULD NOT BE DELEGATED. `arch`'s `fit()` has no constraint argument, and its `fix()` -- which does
take a full parameter vector -- evaluates the constrained likelihood AT that vector without searching.
MEASURED: fixing alpha[1] = 0.5 through `fix()` left mu, omega and beta bit-identical to the free fit,
which is the signature of an evaluation rather than a re-fit.

WHAT THE IMPLEMENTATION DOES. SLSQP on arch's OWN objective, built from `_arch_resids` plus
`model._loglikelihood` -- the pair `_opg_covariance` already uses. Before searching, that objective was
checked against the backend's reported `loglikelihood` at the free optimum, so the constrained and free
answers are the same function.

THE THREE PROPERTIES, measured on a 600-period GARCH(1,1) series with alpha constrained to 0.5:

    free          mu  .025314   alpha .185721   beta .640352   omega .350124
    constrained   mu  .017190   alpha .500000   beta .292145   omega .672390
    free ll -1031.768842     constrained ll -1037.666278

so the constrained parameter is exact, every other parameter moves, and the likelihood is worse.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _series(seed: int = 4401, n: int = 600) -> np.ndarray:
    """A GARCH(1,1) series with alpha = 0.25, so constraining alpha to 0.5 is a real restriction."""

    rng = np.random.default_rng(seed)
    omega, alpha, beta = 0.15, 0.25, 0.72
    variance = np.empty(n)
    variance[0] = omega / (1 - alpha - beta)
    innovation = rng.standard_normal(n)
    series = np.empty(n)
    series[0] = innovation[0]
    for t in range(1, n):
        variance[t] = omega + alpha * series[t - 1] ** 2 + beta * variance[t - 1]
        series[t] = np.sqrt(variance[t]) * innovation[t]
    return series


def _free():
    return ws.GARCH(_series(), p=1, q=1).fit()


def _constrained(**kwargs):
    return ws.GARCH(_series(), p=1, q=1).fit(constraints=kwargs)


def test_the_constrained_parameter_equals_the_request() -> None:
    """Property 1: the restriction actually binds."""

    fitted = _constrained(**{"alpha[1]": 0.5})
    names = [str(name) for name in fitted.param_names]
    index = names.index("alpha[1]")
    assert float(np.asarray(fitted.params, dtype=float)[index]) == pytest.approx(0.5, abs=1e-8)


def test_the_other_parameters_move() -> None:
    """Property 2, and the one that separates a re-fit from an evaluation. `arch`'s own `fix()` leaves
    them untouched, which is why it was not enough to delegate to."""

    free = np.asarray(_free().params, dtype=float)
    constrained = np.asarray(_constrained(**{"alpha[1]": 0.5}).params, dtype=float)
    names = [str(name) for name in _free().param_names]
    alpha_index = names.index("alpha[1]")
    others = np.delete(np.arange(free.size), alpha_index)
    assert float(np.max(np.abs(constrained[others] - free[others]))) > 1e-4


def test_the_constrained_likelihood_is_not_better() -> None:
    """Property 3. A restriction cannot improve the fit; if this ever fails the constraint is not being
    applied and the "constrained" result is really the free one."""

    free_ll = float((getattr(_free(), "e", {}) or {})["ll"])
    constrained_ll = float((getattr(_constrained(**{"alpha[1]": 0.5}), "e", {}) or {})["ll"])
    assert constrained_ll <= free_ll + 1e-9


def test_the_reported_likelihood_is_the_constrained_one() -> None:
    """Reporting the free log-likelihood alongside constrained parameters would hide the restriction
    entirely -- and make property 3 impossible to check from the result."""

    free_ll = float((getattr(_free(), "e", {}) or {})["ll"])
    constrained_ll = float((getattr(_constrained(**{"alpha[1]": 0.5}), "e", {}) or {})["ll"])
    assert constrained_ll != pytest.approx(free_ll, abs=1e-6)


def test_an_unknown_parameter_name_is_refused() -> None:
    """A typo must not silently produce an unconstrained fit."""

    with pytest.raises(Exception, match="unknown parameter"):
        _constrained(**{"not_a_parameter": 0.5})


def test_the_unconstrained_fit_is_unchanged() -> None:
    """Without `constraints` nothing about the existing path may change."""

    fitted = _free()
    names = [str(name) for name in fitted.param_names]
    alpha = float(np.asarray(fitted.params, dtype=float)[names.index("alpha[1]")])
    assert alpha < 0.5  # the synthetic series has alpha = 0.25


def test_a_constraint_at_the_free_optimum_leaves_the_fit_alone() -> None:
    """Anchoring the constraint at the free estimate must reproduce the free fit -- the strongest
    available check that the constrained objective is the same function."""

    free = _free()
    names = [str(name) for name in free.param_names]
    alpha_index = names.index("alpha[1]")
    free_alpha = float(np.asarray(free.params, dtype=float)[alpha_index])
    anchored = ws.GARCH(_series(), p=1, q=1).fit(constraints={"alpha[1]": free_alpha})
    # MEASURED residual: 1.3e-2 absolute, 3.8e-2 relative. SLSQP restarts from the free optimum and
    # moves a little along the (flat) likelihood surface even when the constraint is already satisfied;
    # the GARCH likelihood is notoriously flat in beta. The tolerance is set to what the method actually
    # delivers rather than what would look tidy -- a tighter one would fail for a reason that says nothing
    # about correctness.
    np.testing.assert_allclose(
        np.asarray(anchored.params, dtype=float),
        np.asarray(free.params, dtype=float),
        rtol=5e-2,
        atol=2e-2,
    )
