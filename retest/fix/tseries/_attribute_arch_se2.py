"""Final attribution: evaluate OPG AT THE ARRIVED maximum and compare to Stata e(V).

Two questions, answered separately:

1. Is ``e(V)`` the OPG/BHHH matrix?  Compare ``inv(sum s s')`` with Stata's
   full-precision ``e(V)`` at several parameter points.
2. Does the stopping point explain the rest?  Stata's ARCH(1) run stops at
   ``e(ic)=3`` with ``omega = .878115`` while the recursion's maximum is
   ``.8781183``; evaluate the OPG at both and see how much of the standard-error
   difference is the point and how much is left over.
"""

from __future__ import annotations

import json
import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")

sys.path.insert(0, "retest/domains/tseries")
import westata.estimators.tseries as T  # noqa: E402
from run import Y_GARCH as DATA  # noqa: E402

CAPTURE = "retest/fix/tseries/_arch_stata_capture.json"

# parameter points, in the backend's [mu, omega, alpha, beta] order
OPTIMA = {
    "arch yg, arch(1) garch(1)": np.array(
        [-0.0385646526, 0.0581857241, 0.1021074119, 0.8383574924]
    ),
    "arch yg, arch(1)": np.array([-0.0457435767, 0.8781182763, 0.0915536877]),
}
CASES = {
    "arch yg, arch(1) garch(1)": dict(variance=["omega", "alpha[1]", "beta[1]",],
                                      order=[0, 3, 1, 2], labels=["mu", "omega", "arch", "garch"]),
    "arch yg, arch(1)": dict(variance=["omega", "alpha[1]"],
                             order=[0, 2, 1], labels=["mu", "omega", "arch"]),
}


def h1(theta, archi, with_garch):
    return float(theta[1]) + (float(theta[2]) + (float(theta[3]) if with_garch else 0.0)) * archi


def scores(theta, archi, variance, with_garch, step=1e-6):
    def pieces(point):
        return T._stata_garch_pieces(point, DATA, 1, variance, h1(point, archi, with_garch))

    out = np.empty((DATA.size, theta.size))
    for j in range(theta.size):
        h = step * max(1.0, abs(theta[j]))
        up = theta.copy(); up[j] += h
        down = theta.copy(); down[j] -= h
        out[:, j] = (pieces(up) - pieces(down)) / (2.0 * h)
    return out


def main():
    capture = json.load(open(CAPTURE, encoding="utf-8"))
    for command, spec in CASES.items():
        entry = capture[command]
        order = np.asarray(spec["order"])
        stata_b = np.asarray(entry["matrices"]["e(b)"], dtype=float).ravel()[order]
        stata_V = np.asarray(entry["matrices"]["e(V)"], dtype=float)[np.ix_(order, order)]
        stata_se = np.sqrt(np.diag(stata_V))
        archi = float(entry["scalars"]["e(archi)"])
        with_garch = command.endswith("garch(1)")
        labels = spec["labels"]

        print("=" * 90)
        print(command)
        print("=" * 90)
        print("%-7s %14s %14s %14s %12s" % ("", "Stata SE", "OPG@Stata b", "OPG@max", "max-min"))
        rows = {}
        for name, theta in (("at_stata_b", stata_b), ("at_max", OPTIMA[command])):
            S = scores(theta, archi, spec["variance"], with_garch)
            V = np.linalg.inv(S.T @ S)
            rows[name] = (V, np.sqrt(np.diag(V)))
        for i, label in enumerate(labels):
            print("%-7s %14.10f %14.10f %14.10f %12.1e"
                  % (label, stata_se[i], rows["at_stata_b"][1][i], rows["at_max"][1][i],
                     abs(rows["at_max"][1][i] - rows["at_stata_b"][1][i])))
        print()
        print("relative difference vs Stata:")
        for i, label in enumerate(labels):
            print("  %-7s OPG@Stata b %+.3e    OPG@max %+.3e    (gap between the two points %+.3e)"
                  % (label, rows["at_stata_b"][1][i] / stata_se[i] - 1,
                     rows["at_max"][1][i] / stata_se[i] - 1,
                     rows["at_max"][1][i] / rows["at_stata_b"][1][i] - 1))
        print()
        print("whole-matrix max relative difference vs Stata e(V):")
        for name in ("at_stata_b", "at_max"):
            V = rows[name][0]
            print("  OPG %-11s : %.3e"
                  % (name, float(np.max(np.abs(V - stata_V) / np.abs(stata_V)))))
        print()


if __name__ == "__main__":
    main()
