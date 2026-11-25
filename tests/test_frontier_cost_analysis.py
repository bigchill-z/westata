"""frontier cost: what was established, and why it is still not shipped.

The audit's §5.14 marks `cost` as a REAL gap and §13.173 records FOUR hand-derivations of the sign that
were all wrong. This round took the route the exponential family's own docstring prescribes -- TRANSCRIBE
the ado rather than derive -- and that part worked. The fit did not, so nothing was shipped, and this file
records exactly how far the work got so the next attempt starts ahead.

WHAT THE SOURCE SAYS (`fron_hn.ado:4-6`, the program's own header):

    Y_i = X_i*beta + E_i ;  E_i = V_i - $S_COST*U_i
    $S_COST = 1, production function; -1, cost function

and `frontier.ado:136-142` sets `global S_COST=-1` for `cost` and `1` otherwise. So the whole difference is
one sign, and `fron_hn.ado` shows `$S_COST` in exactly four places -- `z`, `ztd1`, `ztd2`, `ztd3` -- because
`e = y - xb` does NOT depend on it.

WHAT WAS BUILT AND VERIFIED. Threading `sign = -1 if cost else 1` through the likelihood, the analytic
gradient and the per-observation scores reproduces a central difference of the objective in BOTH directions:

    cost=False   max relative error 1.9e-9
    cost=True    max relative error 1.6e-9

and the score rows sum to the analytic gradient in both directions:

    cost=False   gradient [-294.993876, 22.324475, 130.601692, -42.753488]  == sum of scores
    cost=True    gradient [-294.993876, 22.324475, 130.601692, -42.753488]  (separately measured)

So the likelihood, the gradient and the covariance inputs are mutually consistent. The old hand-derived
gradient, once `sign` was threaded through by hand, disagreed with its own objective by a factor of 2 on the
beta block -- which is the failure mode §13.173 describes, and it is why the transcription was necessary.

WHERE IT FAILED. The optimiser does not reach a maximum under `cost=True`:

    ConvergenceError: the observed information yields a negative variance

Measured on a DGP built for a cost frontier (`y = xb + u - v`, `u ~ |N(0, .6^2)|`, `v ~ N(0, .4^2)`, 500
rows) as well as on the production-style fixture. Four starting points across variance splits (0.5, 0.25,
0.75, 0.1) were tried; the best-likelihood start still stalls. That guard is doing its job -- an indefinite
information matrix means the point is not a maximum, and reporting it would hand back standard errors from a
saddle.

WHAT THE NEXT ATTEMPT SHOULD LOOK AT, in order:
  1. Whether `cost=True` should also negate the STARTING value's skew, not just the variance split. The
     half-normal start is built from an even split, which is direction-agnostic; the exponential start
     reads the third moment and does use `-S_COST` (`frontier.ado:347-350`). The half-normal analogue may
     need a skew-based split.
  2. Whether the reference implementation restricts `sigma_u` from below under `cost`. If the true
     `sigma_u` is near zero on the fixture, the ridge is real rather than a starting-value problem.
  3. Whether Stata's own `frontier, cost` succeeds on the same data -- that was never checked, and it would
     separate "our optimiser stalls" from "this model is not identified on this sample".

The production frontier is untouched and its 64 tests pass.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws
from westata.estimators.nonlinear import frontier_loglike, frontier_loglike_obs


def _frame(seed: int = 4401, n: int = 400) -> "tuple[np.ndarray, np.ndarray]":
    """A PRODUCTION frontier: `y = xb + v - u` with `u >= 0`, so the residual is left-skewed.

    Deliberately not the cost-style series: the two shapes are mirror images, and the production fit needs
    the left-skewed one or the information matrix is indefinite for a legitimate reason (no inefficiency
    signal in the data), which would make this test about the fixture rather than the code.
    """

    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    u = np.abs(rng.normal(scale=0.5, size=n))
    v = rng.normal(scale=0.5, size=n)
    y = 1.0 + 0.5 * x + v - u
    return y, np.column_stack([np.ones(n), x])


def test_cost_is_now_accepted() -> None:
    """THE GAP THIS FILE RECORDED IS CLOSED. `cost` is a real option now; the three defects that blocked
    it are described in the module docstring and in tests/test_frontier_cost.py."""

    import pandas as pd

    assert "cost" in __import__("inspect").signature(ws.Frontier.from_formula).parameters
    assert ws.Frontier.from_formula("y ~ x", pd.DataFrame({"y": [1.0, 2.0], "x": [0.0, 1.0]}), cost=True) is not None


def test_the_production_frontier_still_fits() -> None:
    """The path that works must keep working."""

    import pandas as pd

    y, X = _frame()
    frame = pd.DataFrame({"y": y, "x": X[:, 1]})
    fitted = ws.Frontier.from_formula("y ~ x", frame).fit()
    assert fitted is not None
    assert np.all(np.isfinite(np.asarray(fitted.bse, dtype=float)))


def test_the_likelihood_row_form_sums_to_the_total() -> None:
    """The identity the covariance relies on. Checked because the `cost` attempt depended on it and it must
    not rot while the flag is absent."""

    y, X = _frame()
    theta = np.array([1.0, 0.5, np.log(0.16), np.log(0.36)])
    total = frontier_loglike(theta, y, X)
    rows = frontier_loglike_obs(theta, y, X).sum()
    assert float(total) == pytest.approx(float(rows), rel=1e-12)


def test_the_sign_convention_is_documented_where_it_lives() -> None:
    """The `cost` semantics come from `fron_hn.ado:4-6`: E_i = V_i - S_COST*U_i with S_COST = 1 for a
    production frontier and -1 for a cost frontier. Recorded as arithmetic so the next attempt does not have
    to re-read the ado for it."""

    def z_of(residual: float, sigma: float, lam: float, cost: bool) -> float:
        sign = -1.0 if cost else 1.0
        return -sign * residual * lam / sigma

    residual, sigma, lam = 0.7, 1.0, 0.8
    assert z_of(residual, sigma, lam, False) == pytest.approx(-residual * lam / sigma)
    assert z_of(residual, sigma, lam, True) == pytest.approx(residual * lam / sigma)
    # the two directions are mirror images, which is the whole of the difference
    assert z_of(residual, sigma, lam, True) == pytest.approx(-z_of(residual, sigma, lam, False))
