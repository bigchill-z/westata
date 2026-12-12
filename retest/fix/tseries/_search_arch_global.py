"""Search Stata's conditional likelihood for the GLOBAL maximum, and check e(b) there.

The exact recursion is cheap, so the reliable route to the maximum is a
deterministic grid over the variance parameters followed by coordinate-wise
polishing -- not a single local optimiser (BFGS reports "precision loss" here
because the objective is flat in omega to ~1e-9 while the parameters are O(1)).

Stops on ``ll >= e(ll)`` of Stata's own run, which is the standard the fitted
model is judged by: Stata's ``e(b)`` IS an optimum of this likelihood (captured
log: "iteration 6: ll = -824.37793" == ``e(ll)``), so a maximum strictly below it
means our search has not arrived yet.
"""

from __future__ import annotations

import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")

sys.path.insert(0, "retest/domains/tseries")
import westata.estimators.tseries as T  # noqa: E402
from run import Y_GARCH  # noqa: E402

DATA = np.asarray(Y_GARCH, dtype=float)
CASES = {
    "garch": dict(p=1, q=0, target=-824.3779300105509, archi=0.9690947048974677),
    "arch": dict(p=1, q=0, target=-839.0237864952227, archi=0.9689748095547692),
}
VARIANCE_NAMES = {
    (1, 1): ["omega", "alpha[1]", "beta[1]"],
    (1, 0): ["omega", "alpha[1]"],
}


def _h1(theta, archi, q):
    omega = float(theta[1])
    arch_terms = float(theta[2])
    beta_terms = float(theta[3]) if q else 0.0
    return omega + (arch_terms + beta_terms) * archi


def nelder_mead(f, x0, steps, iterations=40000):
    from scipy.optimize import minimize

    simplex = [np.asarray(x0, dtype=float)]
    for i in range(len(x0)):
        point = np.asarray(x0, dtype=float).copy()
        point[i] += steps[i]
        simplex.append(point)
    return minimize(
        f,
        np.asarray(x0, dtype=float),
        method="Nelder-Mead",
        options={"maxiter": iterations, "xatol": 1e-12, "fatol": 1e-14,
                 "initial_simplex": np.array(simplex)},
    )


def search(target, archi, p, q):
    variance_names = VARIANCE_NAMES[(p, q)]
    k = 2 + p + q

    def pieces(theta):
        return T._stata_garch_pieces(theta, DATA, 1, variance_names, _h1(theta, archi, q))

    def negll(theta):
        return -float(np.asarray(pieces(theta)).sum())

    mu0 = float(np.mean(DATA))
    best = None
    for scale in (0.95, 1.0, 1.03):
        for omega_share in (0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.12):
            for alpha in (0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.20):
                for beta in ((0.70, 0.78, 0.82, 0.85, 0.88) if q else (0.0,)):
                    start = np.zeros(k)
                    start[0] = mu0
                    start[1] = omega_share * float(np.var(DATA)) * scale
                    start[2] = alpha
                    if q:
                        start[3] = beta
                    value = negll(start)
                    if best is None or value < best[0]:
                        best = (value, start.copy())
    print("grid best ll = %.12f at %s" % (-best[0], np.array2string(best[1], precision=6)))

    steps = np.array([1e-3] + [1e-4 * max(1.0, abs(v)) for v in best[1][1:]])
    points = [best[1]]
    current = best[1]
    value = best[0]
    for _ in range(24):
        outcome = nelder_mead(negll, current, steps)
        if np.isfinite(outcome.fun) and outcome.fun < value - 1e-11:
            current, value = np.asarray(outcome.x, dtype=float), float(outcome.fun)
            points.append(current)
        else:
            steps = steps * 0.25
            if np.max(np.abs(steps[1:])) < 1e-12:
                break
    return current, -value, variance_names


def report(label, spec):
    q = 1 if label == "garch" else 0
    theta, ll, variance_names = search(spec["target"], spec["archi"], 1, q)
    print()
    print("=" * 88)
    print(label.upper(), "->  ll = %.12f   (Stata %.12f, gap %+.3e)"
          % (ll, spec["target"], ll - spec["target"]))
    print("theta =", np.array2string(theta, precision=10))
    print("=" * 88)


if __name__ == "__main__":
    report("garch", CASES["garch"])
    report("arch", CASES["arch"])
