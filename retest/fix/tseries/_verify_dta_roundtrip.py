"""Prove the .dta carries the exact reference series: re-run Stata from the file.

Reads ``retest/fix/tseries/arch_reference.dta`` (written from the numpy series),
runs both ``arch`` commands, and compares against the captured values.  If the
file were even one ulp off, ``e(ll)`` would move -- so equality here is what
makes the .dta a usable reproducer instead of a lookalike.
"""

from __future__ import annotations

import json
import sys

import numpy as np

sys.path.insert(0, "retest/lib")
from stata_probe import Stata  # noqa: E402

CAPTURE = "retest/fix/tseries/_arch_stata_capture.json"
DTA = "retest/fix/tseries/arch_reference.dta"


def main() -> None:
    captured = json.load(open(CAPTURE, encoding="utf-8"))
    with Stata() as st:
        st.run(f"use {DTA}, clear")
        st.run("tsset t")
        print("obs =", st.nobs())
        for command in captured:
            st.quiet(command)
            b = np.asarray(st.matrix("e(b)"), dtype=float).ravel()
            V = np.asarray(st.matrix("e(V)"), dtype=float)
            ll = st.scalar("e(ll)")
            archi = st.scalar("e(archi)")
            ref = captured[command]
            ref_b = np.asarray(ref["matrices"]["e(b)"], dtype=float).ravel()
            ref_V = np.asarray(ref["matrices"]["e(V)"], dtype=float)
            print()
            print(command)
            print("  e(b) equality   :", bool(np.array_equal(b, ref_b)),
                  " max diff %.3e" % float(np.max(np.abs(b - ref_b))))
            print("  e(V) equality   :", bool(np.array_equal(V, ref_V)),
                  " max diff %.3e" % float(np.max(np.abs(V - ref_V))))
            print("  e(ll)           : %.13f vs captured %.13f  diff %.3e"
                  % (ll, ref["scalars"]["e(ll)"], ll - ref["scalars"]["e(ll)"]))
            print("  e(archi)        : %.13f vs captured %.13f  diff %.3e"
                  % (archi, ref["scalars"]["e(archi)"], archi - ref["scalars"]["e(archi)"]))


if __name__ == "__main__":
    main()
