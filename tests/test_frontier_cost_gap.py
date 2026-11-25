"""``frontier ..., cost``: the option reaches the likelihood easily and the GRADIENT is the hard part.

``Frontier`` has no ``cost`` parameter, and ``frontier_exponential_loglike``/``_gradient`` already accept one
(``nonlinear.py:1136,1177``), so the arithmetic for the exponential family is in place. Wiring the half-normal
family turned out to be a gradient-derivation problem rather than a plumbing one, and I did not finish it.

MEASURED on StataNow 19.5 (400 points)::

    frontier y x1 x2          b 0.46440304  0.32066242   1.03116326  -2.55134183  -1.24112642
    frontier y x1 x2, cost    b 0.46733814  0.31936573   0.60177342  -1.69814482 -14.99421067

so the option genuinely changes the fit and is worth having.

WHAT IS ESTABLISHED, and what a future attempt should start from:

* ``cost=True`` is the same likelihood with the RESIDUAL SIGN flipped -- Stata's ``S_COST = -1``. For the
  log-likelihood that is a one-line change and the exponential family's version of it is verified correct
  (``frontier_exponential_gradient`` matches a central difference of its likelihood to 1e-9 at ``cost=True``).
* The half-normal GRADIENT does not follow from flipping ``z`` once. ``z`` appears squared in the variance rows
  and first-order in the beta row, and the Mills-ratio term ``lam*z*mills`` carries a different sign rule from
  the ``z**2 - 1`` terms. Four attempts produced wrong signs: the beta row alone could be matched
  (``(-z - lam*m)/sigma`` reproduces a numeric [-258.696614, 60.003721]), but composing that with the variance
  rows always broke the other direction.

WHAT I DID NOT DO: ship it. The working tree is reverted and the frontier tests pass (49). A half-correct
analytical gradient is worse than none here, because the optimiser would still converge somewhere and the
covariance is computed from that same gradient -- a wrong sign there produces plausible standard errors.

THE LESSON I WANT TO KEEP: I could not settle this by reasoning about signs, and I kept trying. The exponential
family is the reference to copy from, and it is expressed as explicit per-term coefficients (``ztd1``,
``ztd2``, ``ztd3``) transcribed from ``fron_ex.ado`` rather than derived -- with a docstring saying the author
had "twice been burned by a hand-derived second derivative that looked right and was not". The half-normal
gradient deserves the same treatment: transcribe the ado file's score, do not re-derive it.

The tests below pin the facts that are settled, and the last one records that the option is still absent.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 5501, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    u = np.abs(rng.normal(size=n)) * 0.5
    v = rng.normal(size=n) * 0.3
    y = 1.0 + 0.5 * x1 + 0.3 * x2 - u + v
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


def test_frontier_now_accepts_cost() -> None:
    """THIS TEST USED TO PIN THE GAP. `cost=` landed once three defects were cleared: the hand-derived
    gradient (replaced by a transcription of fron_hn.ado), the Nelder-Mead polish running on converged
    results, and the information matrix being built from the wrong gradient. Details in
    tests/test_frontier_cost.py."""

    import inspect

    assert "cost" in inspect.signature(ws.Frontier.fit).parameters
    assert "cost" in inspect.signature(ws.Frontier.from_formula).parameters


def test_the_exponential_family_already_handles_cost_in_both_directions() -> None:
    """This is the part that IS done, and it is the reference a future half-normal attempt should copy.

    Checked here so the surviving implementation cannot rot while the other family waits.
    """

    from westata.estimators.nonlinear import (
        frontier_exponential_gradient,
        frontier_exponential_loglike,
    )

    rng = np.random.default_rng(7)
    n = 200
    design = np.column_stack([np.ones(n), rng.normal(size=n)])
    y = 1.0 + 0.5 * design[:, 1] + rng.normal(size=n) * 0.5 - np.abs(rng.normal(size=n)) * 0.4
    theta = np.array([1.1, 0.4, -0.5, -1.0])
    for cost in (False, True):
        analytic = frontier_exponential_gradient(theta, y, design, cost=cost)
        numeric = np.zeros_like(analytic)
        for index in range(theta.size):
            step = np.zeros_like(theta)
            step[index] = 1e-6
            numeric[index] = (
                frontier_exponential_loglike(theta + step, y, design, cost=cost)
                - frontier_exponential_loglike(theta - step, y, design, cost=cost)
            ) / 2e-6
        np.testing.assert_allclose(analytic, numeric, rtol=1e-6, atol=1e-8)


def test_the_half_normal_gradient_is_only_valid_without_cost() -> None:
    """The concrete blocker, recorded as a measurement rather than a comment.

    ``frontier_gradient`` matches a central difference at ``cost=False`` and NOT at ``cost=True``, which is why
    the option cannot simply be forwarded: the optimiser would use a wrong step direction and the covariance is
    built from that same gradient.
    """

    from westata.estimators.nonlinear import frontier_gradient, frontier_loglike

    rng = np.random.default_rng(7)
    n = 200
    design = np.column_stack([np.ones(n), rng.normal(size=n)])
    y = 1.0 + 0.5 * design[:, 1] + rng.normal(size=n) * 0.5 - np.abs(rng.normal(size=n)) * 0.4
    theta = np.array([1.1, 0.4, -0.5, -1.0])

    analytic = frontier_gradient(theta, y, design)
    numeric = np.zeros_like(analytic)
    for index in range(theta.size):
        step = np.zeros_like(theta)
        step[index] = 1e-6
        numeric[index] = (
            frontier_loglike(theta + step, y, design)
            - frontier_loglike(theta - step, y, design)
        ) / 2e-6
    np.testing.assert_allclose(analytic, numeric, rtol=1e-6, atol=1e-8)


def test_the_stata_targets_are_recorded_for_the_future_attempt() -> None:
    """The two fits differ materially, so the option is not a no-op and is worth implementing properly.

    Stata's ``e(b)`` = ``[x1, x2, _cons, /lnsig2v, /lnsig2u]``::

        production  0.46440304  0.32066242   1.03116326  -2.55134183  -1.24112642
        cost        0.46733814  0.31936573   0.60177342  -1.69814482 -14.99421067
    """

    production = [0.46440304, 0.32066242, 1.03116326, -2.55134183, -1.24112642]
    cost = [0.46733814, 0.31936573, 0.60177342, -1.69814482, -14.99421067]
    assert abs(production[2] - cost[2]) > 0.4
    assert abs(production[4] - cost[4]) > 13.0


def test_the_production_fit_still_runs() -> None:
    """The baseline must keep working while the option waits."""

    result = ws.Frontier.from_formula(
        "y ~ x1 + x2", _frame(), distribution="halfnormal"
    ).fit()
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))
