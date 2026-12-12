"""Compare westata against live StataNow 19.5 on the two defects fixed this round.

1. ``nlcom _b[weight]/_b[foreign]`` after ``regress mpg weight foreign`` -- the
   symbolic gradient must be exact, beating the former central difference.
2. ``margins, dydx(weight) expression(exp(predict()))`` after ``logit`` -- the chain
   used to be dropped, so the row was the plain AME under a wrong heading.

Run: cd D:\myCodeProject\statapy && .venv\Scripts\python.exe retest/fix/postest/verify_stata.py
"""

import sys

sys.path.insert(0, "retest/lib")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import westata as ws  # noqa: E402
from stata_probe import Stata  # noqa: E402

AUTO = "tests/data/auto.dta"


def load():
    frame = pd.read_stata(AUTO, convert_categoricals=False)
    for column in ("mpg", "weight", "foreign", "rep78"):
        frame[column] = frame[column].astype(float)
    return frame


def rel(ours, theirs):
    return abs(ours - theirs) / max(abs(theirs), 1e-300)


def main():
    auto = load()
    with Stata() as st:
        st.run("sysuse auto, clear")

        # ------------------------------------------------ 1. nlcom ratio
        st.run("quietly regress mpg weight foreign")
        st.run("quietly nlcom _b[weight]/_b[foreign]")
        stata_b = float(st.matrix("r(b)").ravel()[0])
        stata_se = float(np.sqrt(st.matrix("r(V)").ravel()[0]))
        stata_z = float(st.scalar("r(z)") or float("nan"))

        model = ws.Regress.from_formula("mpg ~ weight + foreign", auto).fit()
        ours = model.nlcom("_b[weight]/_b[foreign]")
        parameters = np.asarray(model.params, dtype=float)
        covariance = np.asarray(model.cov_params(), dtype=float)
        names = list(model.param_names)
        i, j = names.index("weight"), names.index("foreign")
        block = covariance[np.ix_([i, j], [i, j])]
        gradient = np.array([1.0 / parameters[j], -parameters[i] / parameters[j] ** 2])
        analytic = float(np.sqrt(gradient @ block @ gradient))

        print("== nlcom _b[weight]/_b[foreign] ==")
        print(f"  estate   = {ours.estimate!r}")
        print(f"  Stata    = {stata_b!r}   rel {rel(ours.estimate, stata_b):.2e}")
        print(f"  e(se) analytic delta method = {analytic!r}")
        print(f"  westata  se = {ours.std_err!r}   rel vs analytic {rel(ours.std_err, analytic):.2e}")
        print(f"  Stata    se = {stata_se!r}   rel vs analytic {rel(stata_se, analytic):.2e}")
        print(f"  Stata    z  = {stata_z!r}   westata z = {ours.statistic!r}")
        print()

        # ------------------------------------------------ 2. margins expression + dydx
        st.run("quietly logit foreign weight mpg")
        st.run("quietly margins, dydx(weight) expression(exp(predict()))")
        stata_table = st.matrix("r(table)")
        logo = ws.Logit.from_formula("foreign ~ weight + mpg", auto).fit()
        row = ws.margins(logo, dydx="weight", expression="exp(predict())")

        print("== margins, dydx(weight) expression(exp(predict())) ==")
        for position, label in enumerate(("dy/dx", "std. err.", "z", "P>|z|", "lb", "ub")):
            theirs = float(stata_table[position, 0])
            ours_value = {
                "dy/dx": row.estimate,
                "std. err.": row.std_err,
                "z": row.statistic,
                "P>|z|": row.pvalue,
                "lb": row.ci_lower,
                "ub": row.ci_upper,
            }[label]
            print(f"  {label:<10} westata {ours_value!r:>24}   Stata {theirs!r:>24}"
                  f"   rel {rel(ours_value, theirs):.2e}")
        print(f"  Expression: {row.expression!r}")
        plain = ws.margins(logo, dydx="weight")
        print(f"  (plain dydx for contrast: {plain.estimate!r} -- the value the bug reported here)")
        print()

        # ------------------------------------------------ 3. predictive margin chain
        st.run("quietly margins, expression(exp(predict()))")
        stata_margin = float(st.matrix("r(table)")[0, 0])
        stata_margin_se = float(st.matrix("r(table)")[1, 0])
        margin = ws.margins(logo, expression="exp(predict())")
        print("== margins, expression(exp(predict())) ==")
        print(f"  margin  westata {margin.estimate!r}  Stata {stata_margin!r}"
              f"  rel {rel(margin.estimate, stata_margin):.2e}")
        print(f"  se      westata {margin.std_err!r}  Stata {stata_margin_se!r}"
              f"  rel {rel(margin.std_err, stata_margin_se):.2e}")


if __name__ == "__main__":
    main()
