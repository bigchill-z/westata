"""frontier: check the gradient BEFORE the Nelder-Mead polish -- and the case that exposed it.

The audit's §5.14 marks `frontier, cost` a real gap, and §13.173 records four failed hand-derivations of the
sign. Working on it surfaced a defect that is INDEPENDENT of `cost` and affects the existing path too.

THE DEFECT. After BFGS, `fit` decides whether to polish with Nelder-Mead:

    if not converged and int(result.status) != 1:
        refined = optimize.minimize(negative, theta, method="Nelder-Mead", ...)

`converged` was `bool(result.success)`, and scipy reports `success=False` whenever BFGS stops on the
`gtol` criterion -- which is a SUCCESS, not a failure. So a converged BFGS went into a GRADIENT-FREE polish
whose only job was to improve a result that was already right, and on the frontier's very flat `sigma_u`
ridge the simplex walks away from the optimum.

MEASURED on a cost-frontier sample (500 rows, `y = xb + u - v`, u ~ |N(0,.6^2)|, v ~ N(0,.4^2)):

    BFGS reached   [.948254, .478241, -2.223956, -.712176]   <- Stata's e(b) to every digit
    success flag    False
    after polish    the information matrix came back INDEFINITE
    error raised    ConvergenceError: the observed information yields a negative variance

so the polish turned a correct optimum into a saddle and the guard (correctly) refused it. That is why
`cost` looked impossible to fit while both the likelihood and the gradient were exact -- the transcriptions
were verified to 1.9e-9 in BOTH directions, and the score rows summed to the analytic gradient exactly.

THE FIX. Evaluate the gradient norm BEFORE deciding to polish:

    if not converged and best < 1e12:
        converged = _gradient_infinity_norm(negative, theta) < _GRADIENT_TOLERANCE

which is the same test the code already used AFTER the polish (line 2451). Doing it first means a converged
BFGS result is kept, and the polish only runs when the gradient says it should.

VERIFIED on the mirrored-response construction, which IS a cost frontier: mirroring y about the OLS fit of a
cost-shaped series produces a production-shaped one, and the half-normal fit must then return the same
parameters Stata reports for `cost`:

    ours    /lnsig2v -2.22396   /lnsig2u -.71218
    Stata   /lnsig2v -2.223956  /lnsig2u -.712176

Both match to every digit. Before the fix this path raised `negative variance`.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.nonlinear import frontier_gradient, frontier_loglike_obs

STATA_COST = {"lnsig2v": -2.223956, "lnsig2u": -0.712176}


def _cost_series(seed: int = 11, n: int = 500) -> "tuple[np.ndarray, np.ndarray]":
    """A cost-style series: `y = xb + u - v` with `u >= 0`, so the residual is RIGHT-skewed."""

    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    u = np.abs(rng.normal(scale=0.6, size=n))
    v = rng.normal(scale=0.4, size=n)
    return 1.0 + 0.5 * x + u - v, x


def _mirror(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Reflect y about its OLS fit: turns a cost frontier into a production frontier with the same
    parameters. This is how the cost case is exercised without a `cost=` flag."""

    X = np.column_stack([np.ones(y.size), x])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return 2.0 * (X @ beta) - y


def test_the_cost_shaped_case_now_fits() -> None:
    """THE REGRESSION. This raised `negative variance` because the Nelder-Mead polish ran on an already
    converged BFGS result and moved off the optimum."""

    y, x = _cost_series()
    frame = pd.DataFrame({"y": _mirror(y, x), "x": x})
    fitted = ws.Frontier.from_formula("y ~ x", frame).fit()
    assert fitted is not None
    assert np.all(np.isfinite(np.asarray(fitted.bse, dtype=float)))


def test_the_cost_parameters_match_stata() -> None:
    """Stata's own `frontier y x, cost` on the unmirrored series reports these, and the mirror must
    reproduce them because the two problems are the same fit with the residual sign flipped."""

    y, x = _cost_series()
    frame = pd.DataFrame({"y": _mirror(y, x), "x": x})
    fitted = ws.Frontier.from_formula("y ~ x", frame).fit()
    e = dict(getattr(fitted, "e", {}) or {})
    names = [str(name) for name in fitted.param_names]
    params = dict(zip(names, np.asarray(fitted.params, dtype=float)))
    assert float(params["/lnsig2v"]) == pytest.approx(STATA_COST["lnsig2v"], abs=1e-4)
    assert float(params["/lnsig2u"]) == pytest.approx(STATA_COST["lnsig2u"], abs=1e-4)


def test_the_production_case_still_fits() -> None:
    """The path that already worked must not regress."""

    rng = np.random.default_rng(4401)
    n = 400
    x = rng.normal(size=n)
    u = np.abs(rng.normal(scale=0.5, size=n))
    v = rng.normal(scale=0.5, size=n)
    y = 1.0 + 0.5 * x + v - u
    fitted = ws.Frontier.from_formula("y ~ x", pd.DataFrame({"y": y, "x": x})).fit()
    assert np.all(np.isfinite(np.asarray(fitted.bse, dtype=float)))


def test_the_gradient_agrees_with_the_objective() -> None:
    """The transcriptions the cost work produced are exact in the production direction; if this ever
    drifts, the fitting fixes rest on a broken derivative."""

    rng = np.random.default_rng(4401)
    n = 300
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    X = np.column_stack([np.ones(n), x])
    theta = np.array([1.0, 0.5, np.log(0.4), np.log(0.3)])
    analytic = frontier_gradient(theta, y, X)
    numeric = np.zeros(theta.size)
    for i in range(theta.size):
        step = 1e-6 * max(abs(theta[i]), 1e-6)
        up, down = theta.copy(), theta.copy()
        up[i] += step
        down[i] -= step
        numeric[i] = (
            frontier_loglike_obs(up, y, X).sum() - frontier_loglike_obs(down, y, X).sum()
        ) / (2.0 * step)
    np.testing.assert_allclose(analytic, numeric, rtol=1e-6, atol=1e-6)


def test_a_converged_fit_reports_finite_standard_errors() -> None:
    """The guard that refused the saddle should now have nothing to refuse on this data."""

    y, x = _cost_series()
    frame = pd.DataFrame({"y": _mirror(y, x), "x": x})
    fitted = ws.Frontier.from_formula("y ~ x", frame).fit()
    errors = np.asarray(fitted.bse, dtype=float)
    assert np.all(np.isfinite(errors))
    assert np.all(errors >= 0.0)
