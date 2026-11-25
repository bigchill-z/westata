"""``frontier ..., cost``: implemented, and exact on both the estimates and the standard errors.

The audit's §5.14 marked `cost` a real gap and §13.173 recorded FOUR hand-derivations of the sign that were
all wrong. Three separate defects had to be cleared, and each is worth naming because none of them was the
one the audit predicted.

DEFECT 1 -- THE GRADIENT. Threading `sign = -1 if cost else 1` through the existing hand-derived gradient
gave a result that disagreed with its own objective by a FACTOR OF 2 on the beta block. The exponential
family's docstring already prescribes the way out -- "the score in the ado file is the authority" -- so the
half-normal gradient was TRANSCRIBED from `fron_hn.ado` instead:

    z     = -S * e * lambda/sigma
    ztd1  =  S * lambda/sigma
    ztd2  = -S * e * (-lambda/sigma^2 * (0.5*sigmaV2/sigma) + 1/sigma * (-0.5*lambda))
    ztd3  = -S * e * (-lambda/sigma^2 * (0.5*sigmaU2/sigma) + 1/sigma * ( 0.5*lambda))

with `e = y - xb` independent of `S`, so the sign enters in exactly four places. Verified: central
differences agree to 1.9e-9 (production) and 1.6e-9 (cost), and the score rows sum to the analytic gradient
to 5e-10 in both directions. This is what closed the four-failure loop.

DEFECT 2 -- THE POLISH ORDER (fixed in the previous round). scipy sets `success=False` when BFGS stops on
`gtol`, which is a SUCCESS. The code then ran a GRADIENT-FREE Nelder-Mead polish on an already-correct
optimum, and on the flat `sigma_u` ridge it walked off it. Fixed by evaluating the gradient norm BEFORE
polishing.

DEFECT 3 -- THE HESSIAN'S GRADIENT. This one only became visible after the first two were fixed, and it is
the reason `cost` still raised `negative variance` with a perfect point estimate:

    hessian = _numerical_hessian(negative, theta, gradient=lambda point: -gradient_for(point, y, X))

the lambda had no `cost`, so the information matrix was built from the PRODUCTION gradient while `theta` was
the cost optimum. Mixed directions give an indefinite matrix.

MEASURED on StataNow 19.5 (500 rows, y = xb + u - v):

              ours                    Stata
    x         .478241   .023394        .478241   .0233941
    _cons     .948254   .054654        .9482539  .0546539
    /lnsig2v -2.223956  .235444       -2.223956  .2354441
    /lnsig2u  -.712176  .185382        -.712176  .1853821

Both the coefficients and the standard errors match to the printed precision, and the production frontier is
unchanged.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from westata.estimators.nonlinear import (
    frontier_gradient,
    frontier_loglike_obs,
    frontier_scores,
)
import westata as ws

# This package names the constant `Intercept`; Stata prints `_cons`. Looked up by name, never position --
# the parameter ORDER differs between the two as well.
STATA_COST = {
    "Intercept": (0.9482539, 0.0546539),
    "x": (0.478241, 0.0233941),
    "/lnsig2v": (-2.223956, 0.2354441),
    "/lnsig2u": (-0.712176, 0.1853821),
}


def _frame(seed: int = 11, n: int = 500) -> pd.DataFrame:
    """A cost-style series: `y = xb + u - v` with `u >= 0`, so the residual is RIGHT-skewed."""

    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    u = np.abs(rng.normal(scale=0.6, size=n))
    v = rng.normal(scale=0.4, size=n)
    return pd.DataFrame({"y": 1.0 + 0.5 * x + u - v, "x": x})


def _fit(cost: bool):
    return ws.Frontier.from_formula("y ~ x", _frame(), cost=cost).fit()


def test_cost_is_accepted() -> None:
    """THE FEATURE. This raised for several rounds."""

    assert _fit(True) is not None


def test_the_cost_coefficients_match_stata() -> None:
    fitted = _fit(True)
    names = [str(name) for name in fitted.param_names]
    params = dict(zip(names, np.asarray(fitted.params, dtype=float)))
    for name, (expected, _) in STATA_COST.items():
        assert float(params[name]) == pytest.approx(expected, abs=1e-5), name


def test_the_cost_standard_errors_match_stata() -> None:
    """The SEs are the part that depends on the information matrix -- and the hessian was the third defect,
    so this is the check that would have caught it."""

    fitted = _fit(True)
    names = [str(name) for name in fitted.param_names]
    errors = dict(zip(names, np.asarray(fitted.bse, dtype=float)))
    for name, (_, expected) in STATA_COST.items():
        assert float(errors[name]) == pytest.approx(expected, abs=1e-5), name


def test_the_two_frontiers_differ() -> None:
    """Without this, the option could be accepted and ignored."""

    cost = np.asarray(_fit(True).params, dtype=float)
    production = np.asarray(_fit(False).params, dtype=float)
    assert np.max(np.abs(cost - production)) > 1e-3


def test_cost_may_be_given_at_construction_or_at_fit() -> None:
    """Both routes must reach the same model -- the instance value is the fallback, not a separate switch."""

    via_construction = ws.Frontier.from_formula("y ~ x", _frame(), cost=True).fit()
    via_fit = ws.Frontier.from_formula("y ~ x", _frame()).fit(cost=True)
    np.testing.assert_allclose(
        np.asarray(via_construction.params, dtype=float),
        np.asarray(via_fit.params, dtype=float),
        rtol=1e-8,
    )


def test_the_gradient_is_exact_in_both_directions() -> None:
    """THE FIX FOR DEFECT 1. A central difference of the objective, checked separately for each direction --
    the hand-derived version failed this for cost while passing it for production."""

    rng = np.random.default_rng(7)
    n = 300
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    X = np.column_stack([np.ones(n), x])
    theta = np.array([1.0, 0.5, np.log(0.5), np.log(0.3)])
    for cost in (False, True):
        numeric = np.zeros(theta.size)
        for i in range(theta.size):
            step = 1e-6 * max(abs(theta[i]), 1e-6)
            up, down = theta.copy(), theta.copy()
            up[i] += step
            down[i] -= step
            numeric[i] = (
                frontier_loglike_obs(up, y, X, cost=cost).sum()
                - frontier_loglike_obs(down, y, X, cost=cost).sum()
            ) / (2.0 * step)
        analytic = frontier_gradient(theta, y, X, cost=cost)
        np.testing.assert_allclose(analytic, numeric, rtol=1e-6, atol=1e-6)


def test_the_scores_sum_to_the_gradient_in_both_directions() -> None:
    """The identity the information matrix relies on. It was violated when the hessian's gradient lacked
    `cost` (defect 3) while the point estimate was the cost optimum."""

    rng = np.random.default_rng(7)
    n = 300
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    X = np.column_stack([np.ones(n), x])
    theta = np.array([1.0, 0.5, np.log(0.5), np.log(0.3)])
    for cost in (False, True):
        scores = frontier_scores(theta, y, X, cost=cost).sum(axis=0)
        analytic = frontier_gradient(theta, y, X, cost=cost)
        np.testing.assert_allclose(scores, analytic, rtol=1e-7, atol=1e-6)


def test_the_production_frontier_is_unchanged() -> None:
    """The default path must not move while the flag was added."""

    fitted = _fit(False)
    names = [str(name) for name in fitted.param_names]
    params = dict(zip(names, np.asarray(fitted.params, dtype=float)))
    # Stata: x .4847905, _cons 1.51387, /lnsig2v -1.258513
    assert float(params["x"]) == pytest.approx(0.4847905, abs=1e-4)
    assert float(params["/lnsig2v"]) == pytest.approx(-1.258513, abs=1e-4)
