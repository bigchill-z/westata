"""Re-check the three aligns that were fixed (tobit scale label, heckman/etregress
two intercepts) without running the slow bootstrap rows."""

import sys

sys.path.insert(0, "retest/lib")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import westata as ws  # noqa: E402
from stata_probe import Capture, Stata, compare  # noqa: E402


def make_tobit():
    rng = np.random.default_rng(2024)
    n = 500
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    ystar = 1.0 + 0.8 * x1 - 0.5 * x2 + rng.normal(size=n)
    return pd.DataFrame({"x1": x1, "x2": x2,
                         "y": np.clip(ystar, 0, None),
                         "yu": np.minimum(ystar, 2.5),
                         "yb": np.clip(ystar, 0, 2)})


def make_sel():
    rs = np.random.default_rng(7)
    ns = 600
    z1 = rs.normal(size=ns)
    z2 = rs.normal(size=ns)
    sx1 = rs.normal(size=ns)
    u = rs.normal(size=ns)
    v = 0.6 * u + np.sqrt(0.64) * rs.normal(size=ns)
    sel = (0.5 + 0.7 * z1 - 0.4 * z2 + u > 0).astype(float)
    yout = 1.0 + 0.9 * sx1 + v
    frame = pd.DataFrame({"x1": sx1, "z1": z1, "z2": z2, "s": sel, "y": yout})
    frame["y_sel"] = np.where(sel == 1, yout, np.nan)
    return frame


def renamed(cap, labels):
    """Give a capture positional labels (Stata reuses _cons for two equations)."""

    return Capture(command=cap.command, b=np.asarray(cap.b), V=np.asarray(cap.V),
                   names=list(labels), scalars=dict(cap.scalars),
                   macros=dict(cap.macros), nobs=cap.nobs, version=cap.version)


def main():
    tobit = make_tobit()
    sel = make_sel()
    with Stata() as st:
        st.run("clear all")
        st.send(tobit)
        rows = [
            ("tobit ll(0)", "tobit y x1 x2, ll(0)",
             lambda: ws.Tobit.from_formula("y ~ x1 + x2", tobit, lower=0).fit()),
            ("tobit ul(2.5)", "tobit yu x1 x2, ul(2.5)",
             lambda: ws.Tobit.from_formula("yu ~ x1 + x2", tobit, lower=None, upper=2.5).fit()),
            ("tobit ll(0) ul(2)", "tobit yb x1 x2, ll(0) ul(2)",
             lambda: ws.Tobit.from_formula("yb ~ x1 + x2", tobit, lower=0.0, upper=2.0).fit()),
        ]
        for name, cmd, fit in rows:
            cap = st.estimate(cmd)
            comp = compare(name, cap, fit(), scalars=("N", "ll", "chi2", "df_m"))
            print(f"{name:22s} status={comp.status:5s} param_rel={comp.param_rel:.3e} "
                  f"se_rel={comp.se_rel:.3e} mismatched={comp.mismatched}")

        st.send(sel)
        cap_h = st.estimate("heckman y_sel x1, select(s = z1 z2)")
        fit_h = ws.Heckman.from_formula(
            "y_sel ~ x1 + select(s ~ z1 + z2)", sel).fit(method="ml")
        comp = compare(
            "heckman ml",
            renamed(cap_h, ["y:x1", "y:Intercept", "select:z1", "select:z2",
                            "select:Intercept", "/athrho", "/lnsigma"]),
            fit_h,
        )
        print(f"{'heckman ml':22s} status={comp.status:5s} param_rel={comp.param_rel:.3e} "
              f"se_rel={comp.se_rel:.3e} mismatched={comp.mismatched}")

        cap_e = st.estimate("etregress y x1, treat(s = z1 z2)")
        fit_e = ws.EndogenousTreatmentRegress.from_formula(
            "y ~ x1 + treat(s ~ z1 + z2)", sel).fit(method="ml")
        comp = compare(
            "etregress ml",
            renamed(cap_e, ["y:x1", "y:s", "y:Intercept", "treat:z1", "treat:z2",
                            "treat:Intercept", "/athrho", "/lnsigma"]),
            fit_e,
        )
        print(f"{'etregress ml':22s} status={comp.status:5s} param_rel={comp.param_rel:.3e} "
              f"se_rel={comp.se_rel:.3e} mismatched={comp.mismatched}")


if __name__ == "__main__":
    main()
