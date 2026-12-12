"""Decompose Stata's ``arch`` log-likelihood gap on the reference GARCH series.

Stata reports e(ll) = -824.377930010551 for ``arch yg, arch(1) garch(1)`` while
evaluating its stated recursion (h_0 = e(archi), omega + a e^2 + b h) at its own
e(b) gives -824.3780305032 -- a 1.00e-04 gap.  This script tries the candidate
h_1 forms Stata's conditional-observation handling could use and reports which
one reproduces e(ll) at e(b).
"""

from __future__ import annotations

import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")

sys.path.insert(0, "retest/domains/tseries")
from run import Y_GARCH  # noqa: E402  (same data, same seed, bit-identical)

y = Y_GARCH
n = y.size

# Stata e(b) = [mu, L1.arch, L1.garch, _cons(omega)], and e(archi) from the
# capture in retest/domains/tseries/results.jsonl.
STATA = dict(mu=-0.038559286118, alpha=0.102107636138, beta=0.838357327224,
             omega=0.058185818505, ll=-824.377930010551)
ARCHI = 0.9690947048974677


def ll_with_h1(mu, omega, alpha, beta, h1):
    e = y - mu
    h = np.empty(n)
    h[0] = h1
    for t in range(1, n):
        h[t] = omega + alpha * e[t - 1] ** 2 + beta * h[t - 1]
    return float(-0.5 * (np.log(2 * np.pi * h) + e ** 2 / h).sum()), h


mu, omega, alpha, beta = (STATA[k] for k in ("mu", "omega", "alpha", "beta"))
e0 = y[0] - mu
h_full = omega + (alpha + beta) * ARCHI
h_archi = ARCHI
h_obs = omega + alpha * e0 ** 2 + beta * ARCHI
h_uncond = omega / (1 - alpha - beta)
h_omegasq = omega + alpha * e0 ** 2 + beta * e0 ** 2
h_alpha_e0 = alpha * e0 ** 2 + omega
cands = {
    "omega+(a+b)*archi (current)": h_full,
    "archi": h_archi,
    "omega+a*e0^2+b*archi": h_obs,
    "omega/(1-a-b)": h_uncond,
    "omega+a e0^2+b e0^2": h_omegasq,
    "omega+a e0^2": h_alpha_e0,
    "var(y)": float(np.var(y)),
    "mean(y^2)": float(np.mean(y ** 2)),
    "(1-a-b)*mean(e^2)": (1 - alpha - beta) * float(np.mean((y - mu) ** 2)),
}
print("Stata e(ll) = %.12f   (gap target = 0)" % STATA["ll"])
for name, h1 in cands.items():
    ll, _ = ll_with_h1(mu, omega, alpha, beta, h1)
    print("%-30s h1=%.10f  ll=%.10f  ll-stata=%+.3e  rel=%+.3e"
          % (name, h1, ll, ll - STATA["ll"], (ll - STATA["ll"]) / abs(STATA["ll"])))

# Wald chi2 with V = -H^{-1} at Stata's estimates (Stata's printed Wald chi2 = 73.82).
ll0, h = ll_with_h1(mu, omega, alpha, beta, h_full)


def ll_of(theta):
    return ll_with_h1(*theta, h1=omega + (alpha + beta) * ARCHI)[0]


theta = np.array([mu, omega, alpha, beta])
k = theta.size
H = np.empty((k, k))
for i in range(k):
    hi = 1e-5 * max(1.0, abs(theta[i]))
    for j in range(i, k):
        hj = 1e-5 * max(1.0, abs(theta[j]))
        a1 = theta.copy(); a1[i] += hi; a1[j] += hj
        a2 = theta.copy(); a2[i] += hi; a2[j] -= hj
        a3 = theta.copy(); a3[i] -= hi; a3[j] += hj
        a4 = theta.copy(); a4[i] -= hi; a4[j] -= hj
        H[i, j] = H[j, i] = (ll_of(a1) - ll_of(a2) - ll_of(a3) + ll_of(a4)) / (4 * hi * hj)
V = -np.linalg.inv(H)
se_hess = np.sqrt(np.diag(V))
# Stata's printed z statistics: mu -1.03, L1.arch 2.74, L1.garch 14.55, omega 1.78.
z_stata = np.array([-1.0309, 2.7387, 14.5512, 1.7817])
print()
print("Hessian-based SE  =", np.round(se_hess, 7))
print("SE implied by z   =", np.round(np.abs(theta) / np.abs(z_stata), 7))
print("ratio (hess/z)    =", np.round(se_hess / (np.abs(theta) / np.abs(z_stata)), 6))
