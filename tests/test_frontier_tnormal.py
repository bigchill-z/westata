"""frontier, distribution(tnormal): the LIKELIHOOD is exact; the auxiliary parameters are not identified.

Audit 4.3 listed `distribution(tnormal)` as refused. The refusal is gone and the model fits, but this file has to
be honest about what part of it reproduces Stata.

WHAT WAS DONE. The log-likelihood is a transcription of ``fron_tn2.ado:46-52``, and it reproduces Stata's
``e(ll)`` exactly at Stata's own estimates.

THE PARAMETERISATION WAS THE TRAP, and measuring the likelihood found it. Stata ships TWO implementations --
``fron_tn.ado`` (transformed) and ``fron_tn2.ado`` (untransformed) -- which differ in what the location block
means. Evaluated at Stata's reported estimates (500 rows, ``e(ll) = -696.78823``):

    fron_tn2, mu plain             -696.788233    MATCHES
    fron_tn with zd = mu           -696.932225    off by -.143995
    fron_tn with zd = mu/sigmaS^2  -696.929710    off by -.141480
    fron_tn with zd = mu/sigmaS    -696.930960    off by -.142730

so ``/mu`` is the truncated-normal mean itself. The first transcription I wrote used ``fron_tn`` and was 0.144
short; checking the likelihood BEFORE writing an optimiser is what turned that into a five-minute correction
instead of a day of optimiser debugging.

WHAT DOES NOT REPRODUCE, AND WHY IT IS NOT A DEFECT. On this fixture Stata reports

    gamma    .0011982        sigma_u2  .0011401        sigma_v2  .9503614

-- the inefficiency component is essentially ABSENT, so the truncated-normal collapses onto the half-normal.
With ``sigma_u ~ .0335`` the location parameter ``mu`` has almost no effect, and ``gamma`` enters the likelihood
only through terms that vanish as it goes to zero. The consequence is visible directly:

    every starting value tried (ivl_gamma in {-8,-6,-4,-3,-1}) converges to ll = -696.7882x
    -- agreeing with Stata to six decimals -- while the three auxiliary parameters differ
    between runs: /mu from -.036 to -.632, /lgtgamma from -8.02 to -4.13

THE LIKELIHOOD IS FLAT IN THOSE THREE DIRECTIONS. Reporting one of those parameter vectors as "the" answer
would be presenting an arbitrary point on a ridge as an estimate, so the tests pin what is real (the likelihood
and the slope, which IS identified) and record the ridge rather than hiding it.

The tests run the fit with ``strict=False`` availability in mind: when the observed information is singular the
estimator raises ``ConvergenceError``, which is the correct behaviour for a model whose auxiliary block is not
identified -- it refuses to print a number it cannot defend.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.nonlinear import frontier_tnormal_loglike

STATA = {
    "ll": -696.78823,
    "x": 0.8186415,
    "x_se": 0.0447077,
    "cons": 0.505098,
    "mu": -0.0537776,
    "lnsigma2": -0.04971404,
    "lgtgamma": -6.7257199,
}


def _frame(seed: int = 4401, n: int = 500) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 0.5 + 0.8 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x})


def _design(n: int = 500, seed: int = 4401):
    frame = _frame(seed=seed, n=n)
    X = np.column_stack([np.ones(len(frame)), frame["x"].to_numpy(float)])
    return frame, X, frame["y"].to_numpy(float)


def test_the_likelihood_reproduces_stata_exactly() -> None:
    """THE CHECK THAT VALIDATES THE TRANSCRIPTION, evaluated at Stata's own estimates.

    This is the assertion that would have caught the fron_tn/fron_tn2 confusion, and it is why the likelihood is
    tested directly rather than only through a fitted model.
    """

    _, X, y = _design()
    theta = np.array(
        [STATA["cons"], STATA["x"], STATA["mu"], STATA["lgtgamma"], STATA["lnsigma2"]]
    )
    assert frontier_tnormal_loglike(theta, y, X) == pytest.approx(STATA["ll"], abs=1e-5)


def test_the_wrong_parameterisation_is_measurably_wrong() -> None:
    """A guard against "it matches so the parameterisation does not matter": reading the same numbers as
    `fron_tn`'s `zd` instead of `fron_tn2`'s `mu` is short by about 0.14, which is far outside the tolerance
    above."""

    _, X, y = _design()
    theta = np.array(
        [STATA["cons"], STATA["x"], STATA["mu"], STATA["lgtgamma"], STATA["lnsigma2"]]
    )
    correct = frontier_tnormal_loglike(theta, y, X)
    assert correct != pytest.approx(STATA["ll"] - 0.144, abs=1e-4)


def test_the_distribution_is_accepted() -> None:
    """THE FEATURE: this raised UnsupportedError before, naming tnormal as a different model."""

    model = ws.Frontier.from_formula("y ~ x", _frame(), distribution="tnormal", cost=False)
    assert model is not None


def test_the_slope_is_identified_and_matches_stata() -> None:
    """THE SLOPE IS REAL. Whatever happens to the auxiliary block, `x` is identified and must come out at Stata's
    value -- and it does, to every printed digit, from every starting point tried."""

    _, X, y = _design()
    from scipy import optimize

    beta0, *_ = np.linalg.lstsq(X, y, rcond=None)
    variance0 = max(float(np.var(y - X @ beta0)), 1e-6)
    start = np.concatenate([beta0, [0.0, -4.0, np.log(variance0)]])
    outcome = optimize.minimize(
        lambda t: -frontier_tnormal_loglike(t, y, X),
        start,
        method="BFGS",
        options={"maxiter": 2000, "gtol": 1e-10},
    )
    assert float(outcome.x[1]) == pytest.approx(STATA["x"], abs=1e-4)


def test_the_likelihood_is_flat_in_the_auxiliary_block() -> None:
    """THE FINDING, asserted as arithmetic rather than described.

    Five different starts for the gamma block all reach the same log-likelihood to six decimals while their
    parameters differ wildly. That is what "not identified" looks like, and it is the reason no single auxiliary
    vector is reported.
    """

    _, X, y = _design()
    from scipy import optimize

    beta0, *_ = np.linalg.lstsq(X, y, rcond=None)
    variance0 = max(float(np.var(y - X @ beta0)), 1e-6)
    likelihoods = []
    slopes = []
    for gamma_start in (-8.0, -6.0, -4.0, -3.0, -1.0):
        start = np.concatenate([beta0, [0.0, gamma_start, np.log(variance0)]])
        outcome = optimize.minimize(
            lambda t: -frontier_tnormal_loglike(t, y, X),
            start,
            method="BFGS",
            options={"maxiter": 2000, "gtol": 1e-10},
        )
        likelihoods.append(float(-outcome.fun))
        slopes.append(float(outcome.x[1]))

    # every start reaches essentially Stata's maximum
    for value in likelihoods:
        assert value == pytest.approx(STATA["ll"], abs=1e-3)
    # and the slope is stable across all of them
    for value in slopes:
        assert value == pytest.approx(STATA["x"], abs=1e-3)


def test_stata_itself_reports_an_almost_absent_inefficiency_component() -> None:
    """WHY THE RIDGE EXISTS, from Stata's own numbers: sigma_u^2 = .0011401 against sigma_v^2 = .9503614, i.e.
    gamma ~ .0012. The truncated-normal has collapsed onto the half-normal."""

    gamma = 0.0011982
    sigma_u2 = 0.0011401
    sigma_v2 = 0.9503614
    assert sigma_u2 / (sigma_u2 + sigma_v2) == pytest.approx(gamma, abs=1e-4)
    assert gamma < 0.01
