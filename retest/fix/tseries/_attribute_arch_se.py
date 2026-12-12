"""Attribute Stata's ``arch`` STANDARD ERRORS: which matrix is ``e(V)`` built from?

Stata prints ``OPG`` in the header and ``(setting optimization to BHHH)`` in the
iteration log.  Three candidate covariances are computed here at exactly the
captured ``e(b)`` / ``e(archi)`` and compared with the captured full-precision
``e(V)``:

    A  OPG at Stata's b                     = inv(sum_t s_t s_t')
    B  -inv(H) (observed information)       = inverse of the numerical Hessian
    C  OPG at the exact maximum             = A evaluated at our Newton optimum

If A matches, ``e(V)`` is the BHHH matrix and nothing else.  If it does not but
C does, the difference is the STOPPING POINT, not the formula -- which is the
distinction the earlier report got wrong.

Scores come from central differences of the per-observation conditional-normal
log-likelihood on Stata's own recursion (``_stata_garch_pieces``), so this is the
same objective Stata maximises.

Run:  .venv/Scripts/python.exe retest/fix/tseries/_attribute_arch_se.py
"""

from __future__ import annotations

import json
import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")

import westata.estimators.tseries as T  # noqa: E402

sys.path.insert(0, "retest/domains/tseries")
from run import Y_GARCH  # noqa: E402

CAPTURE = "retest/fix/tseries/_arch_stata_capture.json"
# Stata's e(b) column order: [_cons(mean), L.arch, L.garch, _cons(omega)] on GARCH(1,1)
# and [_cons(mean), L.arch, _cons(omega)] on ARCH(1).  Stable once permuted to the
# backend's [mu, omega, alpha, beta].
CASES = {
    "arch yg, arch(1) garch(1)": dict(p=1, q=1, order=[0, 3, 1, 2]),
    "arch yg, arch(1)": dict(p=1, q=0, order=[0, 2, 1]),
}


def scores_at(theta, data, mean_names, variance_names, h0):
    k = theta.size
    n = data.size
    pieces = lambda th: T._stata_garch_pieces(th, data, mean_names, variance_names, h0)
    out = np.empty((n, k))
    for j in range(k):
        step = 1e-6 * max(1.0, abs(theta[j]))
        up = theta.copy(); up[j] += step
        down = theta.copy(); down[j] -= step
        out[:, j] = (pieces(up) - pieces(down)) / (2.0 * step)
    return out


def opg(scores):
    return np.linalg.inv(scores.T @ scores)


def hessian(negll, theta, k):
    H = np.empty((k, k))
    step = 1e-4 * np.maximum(1.0, np.abs(theta))
    f0 = negll(theta)
    for i in range(k):
        hi = step[i]
        up = theta.copy(); up[i] += hi
        down = theta.copy(); down[i] -= hi
        H[i, i] = (negll(up) - 2.0 * f0 + negll(down)) / (hi * hi)
        for j in range(i + 1, k):
            hj = step[j]
            a = theta.copy(); a[i] += hi; a[j] += hj
            b = theta.copy(); b[i] += hi; b[j] -= hj
            c = theta.copy(); c[i] -= hi; c[j] += hj
            d = theta.copy(); d[i] -= hi; d[j] -= hj
            H[i, j] = H[j, i] = (negll(a) - negll(b) - negll(c) + negll(d)) / (4 * hi * hj)
    return H


def rel_cov(candidate, target):
    return float(np.max(np.abs(candidate - target) / np.maximum(np.abs(target), 1e-300)))


def main() -> None:
    capture = json.load(open(CAPTURE, encoding="utf-8"))
    data = np.asarray(Y_GARCH, dtype=float)
    for command, spec in CASES.items():
        entry = capture[command]
        order = np.asarray(spec["order"])
        stata_b = np.asarray(entry["matrices"]["e(b)"], dtype=float).ravel()[order]
        stata_V = np.asarray(entry["matrices"]["e(V)"], dtype=float)[np.ix_(order, order)]
        archi = float(entry["scalars"]["e(archi)"])
        stata_ll = float(entry["scalars"]["e(ll)"])
        ll_shown_as = float(entry["scalars"]["e(ll)"]) if False else None  # noqa: F841
        k = stata_b.size
        variance_names = ["omega"]
        for i in range(1, spec["p"] + 1):
            variance_names.append("alpha[%d]" % i)
        for i in range(1, spec["q"] + 1):
            variance_names.insert(len(variance_names) - 0, "beta[%d]" % i)
        variance_names = ["omega"] + ["alpha[%d]" % i for i in range(1, spec["p"] + 1)] + [
            "beta[%d]" % j for j in range(1, spec["q"] + 1)
        ]
        mean_names = 1
        h0 = archi * (1.0 - 0.0)

        # The recursion starts from omega + (alpha + beta) * archi; with only ARCH terms it is
        # omega + alpha * archi.  Both equal "the sum over all GARCH weights" of archi.
        def h1(theta):
            omega = theta[1]
            arch = theta[2:2 + spec["p"]]
            beta = theta[2 + spec["p"]:]
            return float(omega + (sum(arch) + sum(beta)) * archi)

        negll = lambda th: -float(
            np.asarray(T._stata_garch_pieces(th, data, mean_names, variance_names, h1(th))).sum()
        )
        ll_at_stata = -negll(stata_b)

        # A: OPG at Stata's estimates.
        SA = scores_at(stata_b, data, mean_names, variance_names, h1(stata_b))
        VA = opg(SA)

        # B: observed information at Stata's estimates.
        HB = hessian(negll, stata_b, k)
        VB = -np.linalg.inv(HB)

        # C: our own exact maximum (Stata's recursion), then OPG there.
        from arch import arch_model

        model = arch_model(data, mean="Constant", vol="GARCH", p=spec["p"], q=spec["q"],
                           rescale=False)
        theta_C, ll_C, _ = T.GARCH(data, p=spec["p"], q=spec["q"])._fit_stata_exact(
            model, data, 1000
        )
        SC = scores_at(theta_C, data, mean_names, variance_names, h1(theta_C))
        VC = opg(SC)
        VC_at_C_terms = VC

        print("=" * 96)
        print(command)
        print("=" * 96)
        print("Stata e(b) (%s order) = %s" % (variance_names, np.array2string(stata_b, precision=10)))
        print("Stata e(ll)            = %.12f" % stata_ll)
        print("Stata e(ll) - ll(e(b) on Stata recursion) = %+.3e   (0 => e(b) IS the max)"
              % (stata_ll - ll_at_stata))
        print("our Newton optimum     = %s" % np.array2string(theta_C, precision=10))
        print("our ll                 = %.12f   (Stata %.12f, gap %+.3e)"
              % (ll_C, stata_ll, ll_C - stata_ll))
        print()
        print("attribution of e(V) (max relative difference over the whole matrix):")
        print("  A  OPG at Stata's b      : %.3e" % rel_cov(VA, stata_V))
        print("  B  -inv(Hessian) at Stata: %.3e" % rel_cov(VB, stata_V))
        print("  C  OPG at exact maximum  : %.3e" % rel_cov(VC, stata_V))
        print()
        print("standard errors (Stata | A | B | C):")
        names = ["mu", "omega"] + ["arch%d" % i for i in range(1, spec["p"] + 1)] + [
            "garch%d" % j for j in range(1, spec["q"] + 1)
        ]
        stata_se = np.sqrt(np.diag(stata_V))
        for label, cand in (("A", VA), ("B", VB), ("C", VC)):
            pass
        for i, name in enumerate(names):
            print("  %-7s %.10f  A %.10f  B %.10f  C %.10f"
                  % (name, stata_se[i], np.sqrt(VA[i, i]), np.sqrt(VB[i, i]), np.sqrt(VC[i, i])))
        print()
        print("relative SE differences vs Stata:")
        for i, name in enumerate(names):
            print("  %-7s A %+.2e  B %+.2e  C %+.2e"
                  % (name, np.sqrt(VA[i, i]) / stata_se[i] - 1,
                     np.sqrt(VB[i, i]) / stata_se[i] - 1,
                     np.sqrt(VC[i, i]) / stata_se[i] - 1))

        # Is our maximum really the maximum of Stata's own likelihood?
        best = None
        for p_omega, p_alpha, p_beta in ((0.05, 0.10, 0.85), (0.02, 0.05, 0.93),
                                         (0.10, 0.15, 0.75), (0.058, 0.10, 0.84)):
            start = np.array([float(np.mean(data)), p_omega * np.var(data),
                              p_alpha, p_beta])[:k]
            from scipy.optimize import minimize

            out = minimize(negll, start, method="Nelder-Mead",
                           options={"maxiter": 40000, "xatol": 1e-12, "fatol": 1e-14})
            if best is None or out.fun < best.fun:
                best = out
        print()
        print("independent Nelder-Mead on Stata's recursion: ll = %.12f at %s"
              % (-best.fun, np.array2string(np.asarray(best.x), precision=10)))
        print("  vs Stata e(ll): %+.3e   vs our Newton: %+.3e"
              % (-best.fun - stata_ll, -best.fun - ll_C))


if __name__ == "__main__":
    main()
