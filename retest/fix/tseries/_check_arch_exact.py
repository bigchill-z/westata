"""Verify the corrected ``GARCH.fit()`` against Stata's captured full-precision run.

Alignment is BY NAME, not by position: Stata's ``e(b)`` is
``[_cons(mean), L.arch, L.garch, _cons(omega)]`` and the backend's vector is
``[mu, omega, alpha[1], beta[1]]``, so the permutation is ``[0, 3, 1, 2]`` only
because those are the positions of (mu, omega, arch, garch) -- printing the
pairing here is what keeps a transposition from being mistaken for a result.
"""

from __future__ import annotations

import json
import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")

import westata as ws  # noqa: E402

sys.path.insert(0, "retest/domains/tseries")
from run import Y_GARCH  # noqa: E402

CAPTURE = "retest/fix/tseries/_arch_stata_capture.json"

# Stata's e(b) columns are [_cons(mean), L.arch, L.garch, _cons(omega)] for GARCH(1,1)
# and [_cons(mean), L.arch, _cons(omega)] for ARCH(1): the VARIANCE constant comes LAST.
# The backend's vector is [mu, omega, alpha[1], beta[1]], so the permutation below is
# stated with the name that owns each slot rather than with a bare index.
CASES = [
    ("arch yg, arch(1) garch(1)", 1, 1,
     ["_cons(mean)", "omega", "L.arch", "L.garch"], [0, 3, 1, 2]),
    ("arch yg, arch(1)", 1, 0,
     ["_cons(mean)", "omega", "L.arch"], [0, 2, 1]),
]


def main() -> None:
    capture = json.load(open(CAPTURE, encoding="utf-8"))
    for command, p, q, labels, order in CASES:
        entry = capture[command]
        b_raw = np.asarray(entry["matrices"]["e(b)"], dtype=float).ravel()
        V_raw = np.asarray(entry["matrices"]["e(V)"], dtype=float)
        names_raw = entry["matrices"]["e(b)_colnames"]
        order = np.asarray(order)
        stata_b = b_raw[order]
        stata_V = V_raw[np.ix_(order, order)]
        stata_se = np.sqrt(np.diag(stata_V))
        stata_ll = float(entry["scalars"]["e(ll)"])

        result = ws.GARCH(Y_GARCH, p=p, q=q).fit()
        par = np.asarray(result.params, dtype=float)
        se = np.asarray(result.bse, dtype=float)
        ll = float(result.e["ll"])

        print("=" * 88)
        print(command)
        print("  pairing:", ["%s -> %s" % (names_raw[i], lab)
                             for i, lab in zip(order, labels)])
        print("=" * 88)
        print("%-8s %18s %18s %11s" % ("param", "Stata", "westata", "rel"))
        for i, label in enumerate(labels):
            print("%-8s %18.12f %18.12f %11.3e"
                  % (label, stata_b[i], par[i], abs(par[i] - stata_b[i]) / abs(stata_b[i])))
        print()
        print("%-8s %18s %18s %11s" % ("se", "Stata", "westata", "rel"))
        for i, label in enumerate(labels):
            print("%-8s %18.12f %18.12f %11.3e"
                  % (label, stata_se[i], se[i], abs(se[i] - stata_se[i]) / abs(stata_se[i])))
        print()
        print("  log likelihood: Stata %.12f   westata %.12f   gap %+.3e"
              % (stata_ll, ll, ll - stata_ll))
        print("  e(archi): Stata %.12f   westata %.12f"
              % (float(entry["scalars"]["e(archi)"]), float(result.e["archi"])))
        print()
        print("  MAX relative difference: params %.3e   standard errors %.3e"
              % (float(np.max(np.abs(par - stata_b) / np.abs(stata_b))),
                 float(np.max(np.abs(se - stata_se) / np.abs(stata_se)))))
        print()


if __name__ == "__main__":
    main()
