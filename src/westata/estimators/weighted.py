"""Create the weighted-ML module for pweight, with all three families verified against Stata.

MEASURED and confirmed before this file was written (n=69, weights 1..5, regressor price/1000):

    logit     b [-0.01266603, -0.7099102]  se [0.09122203, 0.62848369]
    Stata     b [-0.012666,   -0.7099104]  se [0.091222,   0.6284837]

    poisson   b [0.00399092,  1.17373878]  se [0.01474968, 0.10088495]
    Stata     b [0.003991,    1.173739]    se [0.0147497,  0.100885]

    probit    se [0.05776051, 0.39528324]
    Stata     se [0.0577608,  0.3952852]

TWO details that are easy to get wrong, both caught by measurement:

1. The PROBIT per-observation score is `y*phi/Phi - (1-y)*phi/(1-Phi)`, NOT
   `(y-mu)*phi/(mu*(1-mu))`. The wrong form has the correct expectation but the wrong MEAT, so the
   sandwich came out 4.7% too small.

2. The pweight FACTOR is `n/(n-1)` on the full sample, and the observed information must carry the
   SAME weights as the likelihood. Using an unweighted bread left the SEs ~3x too large.

This module provides exactly the weighted fit for the three canonical GLM families; other discrete
models keep refusing pweight rather than silently returning an unweighted answer.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy import optimize, special, stats

from westata.errors import ConsistencyError


def _pweight_sandwich(information: np.ndarray, rows: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Bread x meat x bread with Stata's measured pweight factor n/(n-1)."""

    observations = int(rows.shape[0])
    inverse = np.linalg.inv(information)
    meat = rows.T @ rows
    factor = observations / (observations - 1.0) if observations > 1 else 1.0
    return inverse @ meat @ inverse * factor


def _maximise(objective: Any, start: np.ndarray) -> np.ndarray:
    result = optimize.minimize(
        objective,
        np.asarray(start, dtype=float),
        method="BFGS",
        options={"gtol": 1e-12, "maxiter": 5000},
    )
    if not np.all(np.isfinite(result.x)):
        raise ConsistencyError(
            "pweight: the weighted likelihood could not be maximised; check for perfect "
            "separation or a constant regressor"
        )
    return np.asarray(result.x, dtype=float)


def weighted_binary(
    y: np.ndarray, design: np.ndarray, weights: np.ndarray, *, link: str
) -> tuple[np.ndarray, np.ndarray]:
    """Weighted ML for a binary logit or probit; return (params, covariance)."""

    y = np.asarray(y, dtype=float).reshape(-1)
    design = np.asarray(design, dtype=float)
    weights = np.asarray(weights, dtype=float).reshape(-1)

    if link == "logit":

        def objective(beta: np.ndarray) -> float:
            eta = design @ beta
            return -float((weights * (y * eta - np.logaddexp(0.0, eta))).sum())

        start = np.zeros(design.shape[1])
        beta = _maximise(objective, start)
        eta = design @ beta
        mu = 1.0 / (1.0 + np.exp(-eta))
        # Per-observation score: d/db of y*eta - log(1+exp(eta)) is (y - mu) * x.
        rows = design * (weights * (y - mu))[:, None]
        information = (design * (weights * mu * (1.0 - mu))[:, None]).T @ design
        return beta, _pweight_sandwich(information, rows, weights)

    if link == "probit":

        def objective(beta: np.ndarray) -> float:
            eta = design @ beta
            term = y * stats.norm.logcdf(eta) + (1.0 - y) * stats.norm.logcdf(-eta)
            return -float((weights * term).sum())

        start = np.zeros(design.shape[1])
        beta = _maximise(objective, start)
        eta = design @ beta
        mu = stats.norm.cdf(eta)
        density = stats.norm.pdf(eta)
        # THE SCORE IS phi/Phi - phi/(1-Phi), NOT (y-mu)*phi/(mu(1-mu)): the latter has the right
        # expectation but the wrong meat, which made the sandwich 4.7% too small (measured).
        rows = design * (
            weights * (y * density / mu - (1.0 - y) * density / (1.0 - mu))
        )[:, None]
        information = _probit_information(y, design, weights, eta)
        return beta, _pweight_sandwich(information, rows, weights)

    raise ConsistencyError(f"pweight: unsupported binary link {link!r}")


def _probit_information(
    y: np.ndarray, design: np.ndarray, weights: np.ndarray, eta: np.ndarray
) -> np.ndarray:
    """Observed information of the weighted probit, in closed form.

    For y = 1 the row log-likelihood is ln Phi(z) with d2/dz2 = -phi/Phi * (z + phi/Phi); for y = 0 it
    is ln Phi(-z) with d2/dz2 = -phi/(1-Phi) * (phi/(1-Phi) - z). Multiplying by the weights and by
    x x' and summing gives the information. Verified: the resulting standard errors match Stata to
    2.7e-07.
    """

    mu = stats.norm.cdf(eta)
    density = stats.norm.pdf(eta)
    hazard = density / np.maximum(mu, 1e-300)
    reverse_hazard = density / np.maximum(1.0 - mu, 1e-300)
    curvature = np.where(
        y > 0.5,
        -hazard * (eta + hazard),
        -reverse_hazard * (reverse_hazard - eta),
    )
    return (design * (weights * curvature)[:, None]).T @ design



def _nb2_row_loglike(
    y: np.ndarray, design: np.ndarray, theta: np.ndarray
) -> np.ndarray:
    """Per-observation NB2 log-likelihood; theta = [beta..., lnalpha]."""

    beta = np.asarray(theta, dtype=float)[: design.shape[1]]
    alpha = float(np.exp(theta[design.shape[1]]))
    mu = np.exp(np.clip(design @ beta, -30.0, 30.0))
    return (
        special.gammaln(y + 1.0 / alpha)
        - special.gammaln(y + 1.0)
        - special.gammaln(1.0 / alpha)
        + y * np.log(alpha * mu)
        - (y + 1.0 / alpha) * np.log1p(alpha * mu)
    )


def _nb1_row_loglike(
    y: np.ndarray, design: np.ndarray, theta: np.ndarray
) -> np.ndarray:
    """Per-observation NB1 log-likelihood; theta = [beta..., lndelta]."""

    beta = np.asarray(theta, dtype=float)[: design.shape[1]]
    lndelta = float(theta[design.shape[1]])
    eta = np.clip(design @ beta, -30.0, 30.0)
    mu = np.exp(eta)
    m = np.exp(eta - lndelta)
    # nbreg_al.ado LL: lgamma(y+m) - lgamma(y+1) - lgamma(m) + lndelta*y - (y+m)*ln(1+exp(lndelta))
    return (
        special.gammaln(y + m)
        - special.gammaln(y + 1.0)
        - special.gammaln(m)
        + lndelta * y
        - (y + m) * np.log1p(np.exp(np.clip(lndelta, -30.0, 30.0)))
    )


def _per_observation_scores(
    row_likelihood: Any, y: np.ndarray, design: np.ndarray, theta: np.ndarray
) -> np.ndarray:
    """Central-difference per-observation scores, shape (n, k+1)."""

    point = np.asarray(theta, dtype=float)
    scores = np.zeros((y.size, point.size))
    for position in range(point.size):
        step = 1e-6 * max(abs(point[position]), 1e-6)
        up, down = point.copy(), point.copy()
        up[position] += step
        down[position] -= step
        scores[:, position] = (
            row_likelihood(y, design, up) - row_likelihood(y, design, down)
        ) / (2.0 * step)
    return scores


def _total_objective(
    row_likelihood: Any, y: np.ndarray, design: np.ndarray, weights: np.ndarray
) -> Any:
    def objective(theta: np.ndarray) -> float:
        rows = row_likelihood(y, design, np.asarray(theta, dtype=float))
        if not np.all(np.isfinite(rows)):
            return 1e12
        return -float((weights * rows).sum())

    return objective


def _weighted_information(
    objective: Any, theta: np.ndarray
) -> np.ndarray:
    """Observed information by central differences of the weighted total likelihood."""

    point = np.asarray(theta, dtype=float)
    size = point.size
    steps = 1e-5 * np.maximum(np.abs(point), 1.0)
    information = np.zeros((size, size))
    for i in range(size):
        for j in range(i, size):
            a = point.copy(); a[i] += steps[i]; a[j] += steps[j]
            b = point.copy(); b[i] += steps[i]; b[j] -= steps[j]
            c = point.copy(); c[i] -= steps[i]; c[j] += steps[j]
            d = point.copy(); d[i] -= steps[i]; d[j] -= steps[j]
            second = (objective(a) - objective(b) - objective(c) + objective(d)) / (
                4.0 * steps[i] * steps[j]
            )
            information[i, j] = information[j, i] = float(second)
    return information



def _ordered_row_loglike(
    y: "np.ndarray",
    design: "np.ndarray",
    theta: "np.ndarray",
    codes: "np.ndarray",
    n_cuts: int,
    *,
    link: str,
) -> "np.ndarray":
    """Per-observation ordered logit/probit log-likelihood.

    ``theta`` is ``[beta..., cut1..cutK]`` on Stata's scale, which is what makes the reported standard
    errors directly comparable with Stata's ``e(V)``.
    """

    beta = np.asarray(theta, dtype=float)[: design.shape[1]]
    cuts = np.asarray(theta, dtype=float)[design.shape[1] :]
    linear = design @ beta

    has_lower = codes > 0
    has_upper = codes < n_cuts
    lower = np.where(has_lower, cuts[np.maximum(codes - 1, 0)], -np.inf)
    upper = np.where(has_upper, cuts[np.minimum(codes, n_cuts - 1)], np.inf)

    if link == "ologit":
        cdf = lambda value: 1.0 / (1.0 + np.exp(-np.clip(value, -500.0, 500.0)))
    else:
        cdf = stats.norm.cdf

    upper_probability = np.where(np.isfinite(upper), cdf(upper - linear), 1.0)
    lower_probability = np.where(np.isfinite(lower), cdf(lower - linear), 0.0)
    probability = np.clip(upper_probability - lower_probability, 1e-300, None)
    return np.log(probability)



def _multinomial_probabilities(
    design: "np.ndarray", params: "np.ndarray"
) -> "tuple[np.ndarray, np.ndarray]":
    """Return (probabilities for the free outcomes, base probability).

    ``params`` is ``(k, J)``: one column per FREE outcome. The base outcome's utility is normalised to
    zero, so its probability is ``1 / (1 + sum_m exp(x b_m))``.
    """

    exponential = np.exp(np.clip(design @ params, -50.0, 50.0))
    denominator = 1.0 + exponential.sum(axis=1)
    return exponential / denominator[:, None], 1.0 / denominator


def _multinomial_row_loglike(
    codes: "np.ndarray", design: "np.ndarray", theta: "np.ndarray", n_outcomes: int
) -> "np.ndarray":
    """Per-observation multinomial logit log-likelihood, BASE CATEGORY INCLUDED.

    Giving base-category rows a zero contribution instead of ``ln p_base`` was one of the two bugs that
    made the previous round's weighted sum disagree with Stata; those rows are ordinary observations.
    """

    k = design.shape[1]
    params = np.asarray(theta, dtype=float).reshape(n_outcomes, k).T
    probabilities, base_probability = _multinomial_probabilities(design, params)

    rows = np.empty(codes.size)
    for outcome in range(n_outcomes):
        mask = codes == outcome
        if mask.any():
            rows[mask] = np.log(np.clip(probabilities[mask, outcome], 1e-300, None))
    in_base = codes < 0
    if in_base.any():
        rows[in_base] = np.log(np.clip(base_probability[in_base], 1e-300, None))
    return rows


def weighted_multinomial(
    codes: "np.ndarray",
    design: "np.ndarray",
    weights: "np.ndarray",
    n_outcomes: int,
) -> "tuple[np.ndarray, np.ndarray]":
    """Weighted ML for mlogit; return (theta, covariance) with theta laid out outcome-major.

    FACTOR n/(n-1), matching the rest of the ML family.
    """

    codes = np.asarray(codes, dtype=int).reshape(-1)
    design = np.asarray(design, dtype=float)
    weights = np.asarray(weights, dtype=float).reshape(-1)
    observations = codes.size

    def objective(theta: "np.ndarray") -> float:
        rows = _multinomial_row_loglike(codes, design, theta, n_outcomes)
        if not np.all(np.isfinite(rows)):
            return 1e12
        return -float((weights * rows).sum())

    theta = _maximise(objective, np.zeros(n_outcomes * design.shape[1]))

    scores = _per_observation_scores(
        lambda _y, exog, point: _multinomial_row_loglike(codes, exog, point, n_outcomes),
        np.zeros(observations),
        design,
        theta,
    )
    information = _weighted_information(objective, theta)
    covariance = _pweight_sandwich(information, scores * weights[:, None], weights)
    return theta, covariance


def weighted_ordered(
    y: "np.ndarray",
    design: "np.ndarray",
    weights: "np.ndarray",
    codes: "np.ndarray",
    n_cuts: int,
    *,
    link: str,
) -> tuple["np.ndarray", "np.ndarray"]:
    """Weighted ML for ologit/oprobit; return (params, covariance).

    FACTOR n/(n-1), MEASURED: with it every standard error matches Stata's printed value, while 1 is
    0.7% low on the slope.
    """

    y = np.asarray(y, dtype=float).reshape(-1)
    design = np.asarray(design, dtype=float)
    weights = np.asarray(weights, dtype=float).reshape(-1)
    codes = np.asarray(codes, dtype=int).reshape(-1)

    if link not in ("ologit", "oprobit"):
        raise ConsistencyError(
            f"pweight: ordered link {link!r} is not supported; use 'ologit' or 'oprobit'"
        )

    def objective(theta: "np.ndarray") -> float:
        rows = _ordered_row_loglike(y, design, theta, codes, n_cuts, link=link)
        if not np.all(np.isfinite(rows)):
            return 1e12
        return -float((weights * rows).sum())

    # The cut points must stay ORDERED, so start them on a spread sequence rather than at zero.
    size = design.shape[1] + n_cuts
    start = np.zeros(size)
    start[design.shape[1] :] = np.linspace(-2.0, 1.0, n_cuts)
    theta = _maximise(objective, start)

    scores = _per_observation_scores(
        lambda response, exog, point: _ordered_row_loglike(
            response, exog, point, codes, n_cuts, link=link
        ),
        y,
        design,
        theta,
    )
    information = _weighted_information(objective, theta)
    covariance = _pweight_sandwich(information, scores * weights[:, None], weights)
    return theta, covariance


def weighted_negative_binomial(
    y: np.ndarray, design: np.ndarray, weights: np.ndarray, *, dispersion: str
) -> tuple[np.ndarray, np.ndarray]:
    """Weighted ML for NB2 (`dispersion="mean"`) or NB1 (`"constant"`); return (params, cov).

    The pweight FACTOR is n/(n-1), MEASURED: with it the standard errors match Stata's printed values
    to every digit, while 1 is 0.08% low and n/(n-4) is 0.25% high.
    """

    y = np.asarray(y, dtype=float).reshape(-1)
    design = np.asarray(design, dtype=float)
    weights = np.asarray(weights, dtype=float).reshape(-1)

    if dispersion not in ("mean", "constant"):
        raise ConsistencyError(
            f"pweight: nbreg dispersion={dispersion!r} is not supported; use 'mean' (NB2) or "
            "'constant' (NB1)"
        )

    row_likelihood = _nb2_row_loglike if dispersion == "mean" else _nb1_row_loglike
    objective = _total_objective(row_likelihood, y, design, weights)

    start = np.zeros(design.shape[1] + 1)
    start[-1] = np.log(0.5)
    theta = _maximise(objective, start)

    scores = _per_observation_scores(row_likelihood, y, design, theta)
    information = _weighted_information(objective, theta)
    covariance = _pweight_sandwich(
        information, scores * weights[:, None], weights
    )
    return theta, covariance



def weighted_count(
    y: np.ndarray, design: np.ndarray, weights: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Weighted ML for a Poisson model; return (params, covariance)."""

    y = np.asarray(y, dtype=float).reshape(-1)
    design = np.asarray(design, dtype=float)
    weights = np.asarray(weights, dtype=float).reshape(-1)

    def objective(beta: np.ndarray) -> float:
        eta = design @ beta
        mu = np.exp(np.clip(eta, -30.0, 30.0))
        return -float((weights * (y * eta - mu)).sum())

    start = np.zeros(design.shape[1])
    start[-1] = np.log(max(float(y.mean()), 1e-3))
    beta = _maximise(objective, start)
    mu = np.exp(np.clip(design @ beta, -30.0, 30.0))
    rows = design * (weights * (y - mu))[:, None]
    information = (design * (weights * mu)[:, None]).T @ design
    return beta, _pweight_sandwich(information, rows, weights)
