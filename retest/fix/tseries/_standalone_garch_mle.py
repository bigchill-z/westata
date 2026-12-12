"""A standalone, parameterised GARCH(1,1) MLE that reproduces both Stata runs.

Purpose: settle the ALGORITHM before any of it is wired into ``westata``.  The
earlier attempts in the library kept landing on ``beta = 1.01`` where the truth is
``beta = 0.10`` and ``ll = -1738.7683``, so the search -- not the recursion -- is
what needs to be established first.

Design, taken from the two reproducers that DID reach Stata:
* ``omega = exp(w)`` so the variance intercept cannot go negative;
  ``alpha``, ``beta`` stay unconstrained because Stata reports a negative ``alpha``
  on the homoskedastic series (``-.0313987``).
* the presample is Stata's ``e(archi) = mean(residual^2)`` and
  ``h_1 = omega + (alpha + beta) * archi``, recomputed at every parameter vector.
* an infeasible variance series returns ``nan``, so the line search rejects it
  instead of sliding along a constant penalty.
* BFGS from Stata's own neighbourhood, then a root step on the analytic score.

Targets (captured from StataNow 19.5, full precision):
    arch_reference.dta      GARCH(1,1)  e(ll) = -824.3779300105509
    arch_homoskedastic.dta  GARCH(1,1)  e(ll) = -1738.768311522023
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pandas as pd
from scipy import optimize

warnings.filterwarnings("ignore")

REFERENCE = "retest/fix/tseries/arch_reference.dta"
HOMOSKEDASTIC = "retest/fix/tseries/arch_homoskedastic.dta"


def ll_score(theta, y, want_score: bool = True):
    """Stata's conditional log-likelihood and per-observation scores.

    ``theta`` is ``(mu, log_omega, alpha, beta)``.  Returns ``(ll, score)`` with
    ``score`` of shape ``(n, 4)`` in the same parameterisation, or ``(nan, None)``
    when the recursion leaves the positive-variance region.
    """

    mu = float(theta[0])
    omega = math.exp(float(theta[1]))
    alpha = float(theta[2])
    beta = float(theta[3])
    n = y.size
    e = y - mu
    backcast = float(np.mean(e * e))
    h = np.empty(n)
    dh = np.zeros((n, 4)) if want_score else None
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        h[0] = omega + (alpha + beta) * backcast
        if not (h[0] > 0.0 and np.isfinite(h[0])):
            return float("nan"), None
        if want_score:
            dh[0, 0] = -2.0 * (alpha + beta) * float(np.mean(e))
            dh[0, 1] = omega          # d h_1 / d(log omega)
            dh[0, 2] = backcast
            dh[0, 3] = backcast
        for t in range(1, n):
            h[t] = omega + alpha * e[t - 1] ** 2 + beta * h[t - 1]
            if not (h[t] > 0.0 and np.isfinite(h[t])):
                return float("nan"), None
            if want_score:
                dh[t, 0] = -2.0 * alpha * e[t - 1] + beta * dh[t - 1, 0]
                dh[t, 1] = omega + beta * dh[t - 1, 1]
                dh[t, 2] = e[t - 1] ** 2 + beta * dh[t - 1, 2]
                dh[t, 3] = h[t - 1] + beta * dh[t - 1, 3]
        ll = -0.5 * np.sum(np.log(2.0 * np.pi) + np.log(h) + e * e / h)
        if not want_score:
            return float(ll), None
        w = 0.5 * (e * e / h - 1.0) / h
        score = np.empty((n, 4))
        score[:, 0] = e / h + w * dh[:, 0]
        score[:, 1:] = w[:, None] * dh[:, 1:]
    return float(ll), score


def objective(theta, y):
    """Objective for scipy; an infeasible variance series is strongly, FINITELY worse.

    ``nan`` was tried first and rejected by measurement: BFGS's first line search
    crosses the boundary, gets ``nan``, and gives up at iteration 1.  A large finite
    value keeps the line search working while making every infeasible point rank
    below every feasible one, so the search comes back into the region instead of
    stopping in it.
    """

    ll, _ = ll_score(theta, y, want_score=False)
    return 1e10 if not np.isfinite(ll) else -ll


def gradient(theta, y):
    ll, score = ll_score(theta, y)
    if score is None:
        # Point the step back toward the feasible region instead of returning nan.
        return np.full(4, -1e6)
    return -score.sum(axis=0)


def fit(y, start=None, verbose: bool = False):
    """MLE for Stata's arch(1) garch(1); returns (theta, ll, opg_se)."""

    mu0 = float(np.mean(y))
    var0 = float(np.var(y, ddof=1))
    x0 = np.array([mu0, math.log(0.9 * var0), 0.1, 0.5]) if start is None else np.asarray(start, float)
    outcome = optimize.minimize(
        objective, x0, args=(y,), jac=gradient, method="BFGS",
        options={"gtol": 1e-12, "maxiter": 50000},
    )
    if verbose:
        print("    BFGS  ll = %.12f  ok=%s  it=%d  %s"
              % (-outcome.fun, outcome.success, outcome.nit, outcome.message))
    theta = np.asarray(outcome.x, dtype=float)
    solved = optimize.root(gradient, theta, args=(y,), method="hybr",
                           options={"xtol": 1e-15})
    if np.all(np.isfinite(solved.x)):
        ll_solved, _ = ll_score(solved.x, y, want_score=False)
        if np.isfinite(ll_solved) and ll_solved >= -outcome.fun - 1e-7 * max(1.0, abs(outcome.fun)):
            theta = np.asarray(solved.x, dtype=float)
            if verbose:
                print("    root  ll = %.12f" % ll_solved)
    ll, score = ll_score(theta, y)
    information = score.T @ score
    se_theta = np.sqrt(np.diag(np.linalg.inv(information)))
    # DELTA METHOD FOR omega.  ``se_theta[1]`` is the standard error of LOG omega; Stata
    # reports the standard error of omega itself, so it is se(log omega) * exp(log omega).
    # Printing the raw value put it 16x off on the reference series (0.5611 against Stata's
    # 0.03265), which is exactly omega = exp(-3.24).
    se = np.array([se_theta[0], se_theta[1] * math.exp(float(theta[1])),
                   se_theta[2], se_theta[3]])
    return theta, float(ll), se, theta


def report(name, path, stata_ll, stata_b=None, stata_se=None):
    frame = pd.read_stata(path)
    y = frame[frame.columns[-1]].to_numpy(dtype=float)
    theta, ll, se, _ = fit(y, verbose=True)
    mu, log_omega, alpha, beta = theta
    values = np.array([mu, alpha, beta, math.exp(log_omega)])
    print()
    print("=" * 84)
    print(name, "   n =", y.size)
    print("=" * 84)
    print("  e(b)       = ", np.array2string(values, precision=10))
    print("  OPG se     = ", np.array2string(se[[0, 2, 3, 1]], precision=10))
    print("  e(ll)      = %.13f    Stata %.13f    gap %+.3e"
          % (ll, stata_ll, ll - stata_ll))
    print("  alpha+beta = %.10f" % (alpha + beta))
    if stata_b is not None:
        rel = np.abs(values - np.asarray(stata_b)) / np.abs(np.asarray(stata_b))
        print("  |b - Stata|/|Stata| = ", np.array2string(rel, precision=2))
    if stata_se is not None:
        rel = np.abs(se[[0, 2, 3, 1]] - np.asarray(stata_se)) / np.abs(np.asarray(stata_se))
        print("  |se - Stata|/|Stata| = ", np.array2string(rel, precision=2))
    print()


if __name__ == "__main__":
    report(
        "arch_reference.dta  (GARCH(1,1) with real dynamics)", REFERENCE,
        stata_ll=-824.3779300105509,
        stata_b=[-0.03855928611822129, 0.1021076361382543, 0.8383573272237073, 0.05818581850545037],
        stata_se=[0.037403270076, 0.037258690975, 0.057610175653, 0.032648978682],
    )
    report(
        "arch_homoskedastic.dta  (no volatility dynamics)", HOMOSKEDASTIC,
        stata_ll=-1738.768311522023,
        stata_b=[0.97340642, -0.03139867, 0.10065643, 0.98906638],
        stata_se=[0.0298392, 0.0322011, 0.995241, 1.06138],
    )
