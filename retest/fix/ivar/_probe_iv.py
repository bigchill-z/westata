"""IV (2SLS / LIML / GMM) full-precision comparison against live StataNow 19.5.

Three recorded "failures" in the linear_iv domain all come from comparing Stata's
``vce(robust)`` with westata ``cov_type="HC1"``.  The reference file states the rule
plainly (lines 48-51): Stata's ``vce(robust)`` is HC0 and carries no N/(N-K); the
recorded ratio 1.0109 is exactly sqrt(N/(N-K)).  This script checks BOTH the HC0 mapping
(which the same domain report already passes) and HC1 vs ``vce(robust) small``.
"""

import sys

sys.path.insert(0, "retest/lib")

import numpy as np  # noqa: E402

import westata as ws  # noqa: E402
from stata_probe import Stata  # noqa: E402

sys.path.insert(0, "retest/fix/ivar")
from _probe_areg import make_linear_iv  # noqa: E402


def rel(ours, theirs):
    return abs(float(ours) - float(theirs)) / max(abs(float(theirs)), 1e-300)


def compare(label, stata_b, stata_se, ours_b, ours_se, ours_names, stata_names):
    # Align by name: Stata writes _cons, westata writes Intercept (or _cons).
    alias = {"_cons": "Intercept", "Intercept": "_cons"}
    names = list(ours_names)
    index = []
    for name in stata_names:
        if name in names:
            index.append(names.index(name))
        elif alias.get(name) in names:
            index.append(names.index(alias[name]))
        else:
            raise ValueError(f"cannot align {name!r}: westata has {names}")
    aligned_b = np.asarray(ours_b)[index]
    aligned_se = np.asarray(ours_se)[index]
    worst_b = max(rel(w, s) for s, w in zip(stata_b, aligned_b))
    worst_se = max(rel(w, s) for s, w in zip(stata_se, aligned_se))
    print(f"  {label:<34} coef {worst_b:.2e}   se {worst_se:.2e}")
    return worst_b, worst_se


def main():
    frame = make_linear_iv()
    rows = []
    with Stata() as st:
        st.run("clear all")
        st.send(frame.drop(columns=["t"]))

        for label, command, kwargs in (
            ("2sls robust", "ivregress 2sls yiv x1 (e1 = z1 z2), vce(robust)",
             {"cov_type": "HC0"}),
            ("2sls robust small", "ivregress 2sls yiv x1 (e1 = z1 z2), vce(robust) small",
             {"cov_type": "HC1"}),
            ("liml robust", "ivregress liml yiv x1 (e1 = z1 z2), vce(robust)",
             {"cov_type": "HC0"}),
            ("liml robust small", "ivregress liml yiv x1 (e1 = z1 z2), vce(robust) small",
             {"cov_type": "HC1"}),
            ("gmm robust", "ivregress gmm yiv x1 (e1 = z1 z2), vce(robust)",
             {"cov_type": "HC0"}),
            ("gmm robust small", "ivregress gmm yiv x1 (e1 = z1 z2), vce(robust) small",
             {"cov_type": "HC1"}),
            ("liml cluster small",
             "ivregress liml yiv x1 (e1 = z1 z2), vce(cluster gid) small",
             {"cov_type": "cluster", "cov_kwds": {"clusters": frame["gid"]}}),
        ):
            st.run(f"quietly {command}")
            stata_b = np.asarray(st.matrix("e(b)")).ravel()
            stata_se = np.sqrt(np.diag(st.matrix("e(V)")))
            stata_names = st.matrix_names("e(b)")

            estimator = {
                "2sls": ws.IV2SLS,
                "liml": ws.IVLIML,
                "gmm": ws.IVGMM,
            }[label.split()[0]]
            # ``small`` is Stata's small-sample switch: for ivregress it maps to ssc
            # ``adj`` (adj=True for the nonrobust/hc1/cluster variants).  Without it a
            # comparison against ``..., small`` measures the switch, not the estimator.
            kwargs = dict(kwargs)
            if label.endswith("small"):
                from westata.vce.ssc import SSC

                kwargs["ssc"] = SSC(adj=True)
            fit = estimator.from_formula(
                "yiv ~ x1 + [e1 ~ z1 + z2]", frame
            ).fit(**kwargs)
            print(f"Stata   {label:<20} {stata_names} {stata_b} {stata_se.round(10)}")
            print(f"westata {label:<20} {list(fit.param_names)} "
                  f"{np.asarray(fit.params).round(10)} "
                  f"{np.asarray(fit.bse).round(10)}")
            rows.append(compare(label, stata_b, stata_se, fit.params, fit.bse,
                                fit.param_names, stata_names))
            print()

    print("worst coefficient relative difference:", max(r[0] for r in rows))
    print("worst standard-error relative difference:", max(r[1] for r in rows))


if __name__ == "__main__":
    main()
