"""Cross-check the library's exact GARCH likelihood against a hand-written twin.

Every number this session has produced around ``test_arch_failure_signalling``'s
fixture has contradicted another one: a point that reports ``ll = -376`` when the
library evaluates it as ``-inf``, a point with ``beta > 1`` that evaluates fine, a
``-383.70`` from a search over starts that contains no such value.  Those
contradictions mean a DIAGNOSTIC is wrong somewhere, so this script stops trusting
any single evaluator: it computes the same likelihood twice, once through
``westata.estimators.tseries._stata_garch_loglik`` and once from the textbook
recursion written out here, and refuses to report a value unless they agree.

Targets, all captured from StataNow 19.5 at full precision:

    arch_reference.dta      -824.3779300105509
    arch_homoskedastic.dta  -1738.768311522023
    failure fixture         -439.6116430902305   (from the 2026-10-24 capture)
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

import westata.estimators.tseries as T  # noqa: E402

TOL = 1e-9


def fixture(seed: int = 3301, n: int = 800) -> np.ndarray:
    rng = np.random.default_rng(seed)
    noise = rng.normal(size=n)
    for index in range(1, n):
        noise[index] += 0.3 * noise[index - 1]
    return (0.001 + 0.3 * np.sqrt(0.0001 + 0.5 * noise**2)) * noise


def twin_ll(y: np.ndarray, mu: float, omega: float, alpha: float, beta: float) -> float:
    """The textbook recursion, written independently of the library."""

    n = y.size
    resid = y - mu
    backcast = float(np.mean(resid * resid))
    h = np.empty(n)
    h[0] = omega + (alpha + beta) * backcast
    for t in range(1, n):
        h[t] = omega + alpha * resid[t - 1] ** 2 + beta * h[t - 1]
        if not (h[t] > 0.0 and np.isfinite(h[t])):
            return float("-inf")
    return float(-0.5 * np.sum(np.log(2.0 * np.pi) + np.log(h) + resid * resid / h))


def library_ll(y: np.ndarray, mu: float, omega: float, alpha: float, beta: float) -> float:
    theta = np.array([mu, float(np.log(omega)), alpha, beta], dtype=float)
    value, _ = T._stata_garch_loglik(theta, y, ["omega", "alpha[1]", "beta[1]"])
    return float(value)


def agree(label: str, y: np.ndarray, params, target: float | None) -> None:
    mu, omega, alpha, beta = params
    one = twin_ll(y, mu, omega, alpha, beta)
    other = library_ll(y, mu, omega, alpha, beta)
    same = (np.isneginf(one) and np.isneginf(other)) or (
        np.isfinite(one) and np.isfinite(other) and abs(one - other) <= TOL * max(1.0, abs(one))
    )
    print("  %-42s twin %.12f  library %.12f  %s"
          % (label, one, other, "AGREE" if same else "*** DISAGREE ***"))
    if not same:
        raise SystemExit(f"{label}: the two evaluators disagree, stop here")
    if target is not None:
        print("  %-42s Stata %.12f   gap %+.3e" % ("", target, one - target))


def main() -> None:
    reference = pd.read_stata("retest/fix/tseries/arch_reference.dta")["yg"].to_numpy(float)
    homoskedastic = pd.read_stata("retest/fix/tseries/arch_homoskedastic.dta")["y"].to_numpy(float)
    failure = fixture()

    print("=" * 100)
    print("1. Evaluators agree at Stata's estimates on every series")
    print("=" * 100)
    agree("reference, Stata e(b)", reference,
          (-0.03855928611822129, 0.05818581850545037, 0.1021076361382543, 0.8383573272237073),
          -824.3779300105509)
    agree("homoskedastic, Stata e(b)", homoskedastic,
          (0.97340642, 0.98906638, -0.03139867, 0.10065643),
          -1738.768311522023)
    agree("failure fixture, Stata e(b)", failure,
          (-0.01312796, 0.26510387, 0.01691707, -0.52109403),
          -439.6116430902305)

    print()
    print("=" * 100)
    print("2. Which points are feasible, and what do they score")
    print("=" * 100)
    for label, params in (
        ("beta = 1.0290 (search artefact?)", (-0.0017129233948754135, 0.0014604320138566365, -0.03732153815597977, 1.0289936004320563)),
        ("beta = 1.0250 (search artefact?)", (-2.16641e-03, np.exp(-6.40596138), -3.480571e-02, 1.02498507)),
        ("beta = 0.6419 (library optimum)", (-0.01317665, 0.06679517, -0.02179981, 0.64185056)),
    ):
        agree(label, failure, params, None)

    print()
    print("=" * 100)
    print("3. The library's own fit on the failure fixture")
    print("=" * 100)
    theta, ll, se = T._stata_garch_optimize(failure, ["omega", "alpha[1]", "beta[1]"])
    params = (theta[0], float(np.exp(theta[1])), theta[2], theta[3])
    print("  library optimum: mu %.10f omega %.10f alpha %.10f beta %.10f"
          % params)
    print("  persistence alpha + beta = %.10f" % (params[2] + params[3]))
    agree("library optimum", failure, params, -439.6116430902305)


if __name__ == "__main__":
    main()
