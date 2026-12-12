"""Full-precision comparison of westata's Areg / reghdfe against live StataNow 19.5.

The reference file explains WHY areg and reghdfe differ by sqrt((N-3)/(N-16)): areg
counts the 13 absorbed dummies in K for the cluster small-sample factor, reghdfe treats
FE nested within the cluster as redundant.  Both must be reproduced, and the domain
report recorded areg vs FEOLS (a different command), which is what produced its 5.11%
"failure".  This script asks which westata CLASS matches which Stata COMMAND.
"""

import sys

sys.path.insert(0, "retest/lib")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import westata as ws  # noqa: E402
from stata_probe import Stata  # noqa: E402

sys.path.insert(0, "retest/fix/ivar")
from _probe_areg import make_linear_iv  # noqa: E402


def rel(ours, theirs):
    return abs(float(ours) - float(theirs)) / max(abs(float(theirs)), 1e-300)


def main():
    frame = make_linear_iv()
    with Stata() as st:
        st.run("clear all")
        st.send(frame.drop(columns=["t"]))
        st.run("quietly areg y x1 x2, absorb(gid) vce(cluster gid)")
        areg_b = np.asarray(st.matrix("e(b)")).ravel()
        areg_se = np.sqrt(np.diag(st.matrix("e(V)")))
        areg_names = st.matrix_names("e(b)")
        st.run("quietly reghdfe y x1 x2, absorb(gid) vce(cluster gid)")
        rdf_b = np.asarray(st.matrix("e(b)")).ravel()
        rdf_se = np.sqrt(np.diag(st.matrix("e(V)")))
        rdf_names = st.matrix_names("e(b)")

    areg = ws.Areg.from_formula("y ~ x1 + x2", frame, absorb="gid").fit(
        cov_type="cluster", cov_kwds={"cluster": "gid"}
    )
    rdf = ws.RegressHighDimFixedEffects.from_formula(
        "y ~ x1 + x2 | gid", frame
    ).fit(cov_type="cluster", cov_kwds={"cluster": "gid"})

    print("Stata areg    :", areg_names, areg_b, areg_se)
    print("westata Areg  :", list(areg.param_names), np.asarray(areg.params),
          np.asarray(areg.bse))
    print()
    print("Stata reghdfe :", rdf_names, rdf_b, rdf_se)
    print("westata FEOLS :", list(rdf.param_names), np.asarray(rdf.params),
          np.asarray(rdf.bse))
    print()

    for name, sv, wv in (
        ("areg  coef", areg_b, np.asarray(areg.params)),
        ("areg  se  ", areg_se, np.asarray(areg.bse)),
        ("reghdfe coef", rdf_b, np.asarray(rdf.params)),
        ("reghdfe se  ", rdf_se, np.asarray(rdf.bse)),
    ):
        worst = max(rel(w, s) for s, w in zip(sv, wv))
        print(f"  {name}: max relative difference = {worst:.2e}")

    # The ratio the reference file predicts, checked on both sides.
    stata_ratio = areg_se[0] / rdf_se[0]
    ours_ratio = np.asarray(areg.bse)[0] / np.asarray(rdf.bse)[0]
    print()
    print(f"areg/reghdfe SE ratio  Stata {stata_ratio:.10f}   "
          f"westata {ours_ratio:.10f}   theory {np.sqrt(137 / 124):.10f}")
    print(f"  westata vs theory: {rel(ours_ratio, np.sqrt(137 / 124)):.2e}")


if __name__ == "__main__":
    main()
