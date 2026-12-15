"""Cao–Chen balanced-panel replication. Run with python -m westata.cao_chen DATA OUTPUT."""

from pathlib import Path

import numpy as np
import pandas as pd


from westata import reghdfe

CONTROLS = """drought flood disaster maize sweetpotato larea_after rug_after
popden1600_after wheat_after rice_after flood_after drought_after disaster_after
maize_after sweetpotato_after""".split()
EVENT = [f"c.canal#c.period{i}" for i in range(2, 15)]


def _fit(data, names, stage):
    effects = ["i.county", "i.year", "c.prerebel#i.year", "i.prov#i.year", "i.pref#c.year"]
    return reghdfe(
        "rebel ~ " + " + ".join(names), data, absorb=effects[: stage + 1], cluster="county"
    )


def cao_chen(data):
    """Return event regression, joint pretrend test and five nested DID models."""
    d = data.sort_values(["county", "year"]).copy()
    if (
        d.duplicated(["county", "year"]).any()
        or d[["county", "year", "pref", "prov", "prerebel"]].isna().any().any()
    ):
        raise ValueError("Invalid panel identifiers or missing absorbed variables")
    density = d.rebel_num.astype(float) / d.pop1600.replace(0, np.nan) * 1e6
    d["rebel"] = np.arcsinh(density.astype("float32").astype(float)).astype("float32")
    period = ((d.year.astype(float) - 1826) // 10 * 10).clip(lower=-60)
    for name, start in zip(EVENT, range(-50, 80, 10)):
        d[name.split("#c.")[1]] = (period == start).astype(float)
    event = _fit(d[period < 80], EVENT + CONTROLS, 3)
    test = event.test(*EVENT[:5])
    models = {
        name: _fit(d, ["canal_post"] + (CONTROLS if i == 5 else []), i)
        for i, name in enumerate(["fe", "prerebel", "prov", "pref", "cov"], 1)
    }
    return event, test, models


def export(data, output):
    """Write regression details, esttab-style comparison and original plot labels."""
    from matplotlib.figure import Figure

    event, test, models = cao_chen(data)
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    blocks = []
    for label, fit in {"event": event, **models}.items():
        frame = pd.concat(
            [fit.params, fit.bse, fit.params / fit.bse, fit.pvalues, fit.conf_int(0.05)], axis=1
        )
        frame.columns = ["b", "se", "t", "p", "lower", "upper"]
        frame.to_csv(out / f"{label}.csv")
        blocks.append(
            f"{label}   N = {fit.nobs}   R² = {fit.e['r2']:.4f}\n{frame.to_string(float_format='%.7f')}"
        )
        if label == "event":
            blocks.append(str(test))
            points = frame.loc[EVENT].copy()
            points.insert(0, "period", range(-50, 80, 10))
            points.to_csv(out / "periods.csv")
    table = pd.DataFrame(
        index=[item for term in models["cov"].params.index for item in (term, term + " se")]
        + ["N", "R-sq"]
    )
    for label, fit in models.items():
        for term, b in fit.params.items():
            stars = "*" * sum(fit.pvalues[term] < cut for cut in (0.1, 0.05, 0.01))
            table.loc[term, label] = f"{b:.3g}{stars}"
            table.loc[term + " se", label] = f"({fit.bse[term]:.3g})"
        table.loc["N", label] = str(fit.nobs)
        table.loc["R-sq", label] = f"{fit.e['r2']:.3f}"
    table = table.fillna("")
    table.to_csv(out / "esttab.csv")
    blocks.append(table.to_string() + "\n* p<0.1, ** p<0.05, *** p<0.01")
    (out / "replication.log").write_text("\n\n".join(blocks), encoding="utf8")
    fig = Figure(figsize=(9, 5), layout="constrained")
    ax = fig.subplots()
    x = np.arange(1, 14)
    ax.axvline(5.5, ls="--", lw=0.7, color="gray")
    ax.axhline(0, ls="--", lw=0.7, color="gray")
    bars = ax.errorbar(
        x, points.b, yerr=points.upper - points.b, fmt="o-", mfc="white", capsize=4, color="#204969"
    )
    bars[2][0].set_linestyle("--")
    ax.set_xticks(x, [*range(-50, 0, 10), *range(10, 90, 10)])
    ax.set_yticks(np.arange(-2, 7) / 20)
    ax.set(xlabel="Number of years since the 1826 Reform", ylabel="Coefficients")
    fig.savefig(out / "coefplot.png", dpi=180)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data")
    parser.add_argument("output")
    args = parser.parse_args()
    export(pd.read_stata(args.data, convert_categoricals=False), args.output)
