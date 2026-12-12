"""Capture Stata's FULL-PRECISION arch matrices and log for the reference series.

Writes ``retest/fix/tseries/_arch_stata_capture.json``:

* ``e(b)``, ``e(V)``, ``e(S)`` for ``arch yg, arch(1) garch(1)`` and
  ``arch yg, arch(1)`` (both full precision -- no printed-value rounding),
* every printed log line of those two runs (so the convergence messages can be
  read instead of guessed),
* ``e(archi)``, ``e(ll)``, ``e(converged)``, ``e(ic)``, ``e(N)``.

Nothing here is a comparison; it is evidence, and it is cited by name from the
attribution scripts.
"""

from __future__ import annotations

import io
import json
import sys
import warnings
from contextlib import redirect_stdout

import numpy as np

warnings.filterwarnings("ignore")

sys.path.insert(0, "retest/lib")
sys.path.insert(0, "retest/domains/tseries")

from stata_probe import Stata  # noqa: E402
from run import VOL  # noqa: E402  (same 600-observation GARCH series, seed 777)

OUT = "retest/fix/tseries/_arch_stata_capture.json"
COMMANDS = ["arch yg, arch(1) garch(1)", "arch yg, arch(1)"]
SCALARS = ["e(ll)", "e(archi)", "e(converged)", "e(ic)", "e(N)", "e(chi2)",
           "e(depvar)", "e(title)", "e(cmd)", "e(vcetype)"]
MATRICES = ["e(b)", "e(V)", "e(S)"]


def capture_log(st: Stata, command: str) -> str:
    buf = io.StringIO()
    with redirect_stdout(buf):
        st.stata.run(command, echo=True)
    return buf.getvalue()


def main() -> None:
    payload = {}
    with Stata() as st:
        print("StataNow", st.version, flush=True)
        st.send(VOL)
        st.run("tsset t")
        for command in COMMANDS:
            log = capture_log(st, command)
            st.quiet(command)
            entry = {"log": log, "scalars": {}, "matrices": {}}
            for name in SCALARS:
                entry["scalars"][name] = st.scalar(name)
            for name in MATRICES:
                matrix = st.matrix(name)
                if matrix is None:
                    continue
                entry["matrices"][name] = matrix.tolist()
                entry["matrices"][name + "_colnames"] = st.matrix_names(name)
                entry["matrices"][name + "_rownames"] = st.matrix_names(name)
            payload[command] = entry
            print(f"captured {command!r}", flush=True)

    with open(OUT, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)
    print("wrote", OUT)
    for command, entry in payload.items():
        print()
        print("=" * 78)
        print(command)
        print("=" * 78)
        print(entry["log"])
        print("scalars:", entry["scalars"])
        for name in ("e(V)", "e(S)"):
            if name in entry["matrices"]:
                print(name, "=")
                print(np.round(np.asarray(entry["matrices"][name]), 10))


if __name__ == "__main__":
    main()
