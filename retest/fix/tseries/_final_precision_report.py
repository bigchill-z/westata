"""Final precision report for the exact ``arch`` path, against both Stata captures."""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

import westata as ws

CASES = [
    (
        "arch_reference.dta",
        -824.3779300105509,
        [-0.03855928611822129, 0.1021076361382543, 0.8383573272237073, 0.05818581850545037],
        [0.037403270076, 0.037258690975, 0.057610175653, 0.032648978682],
    ),
    (
        "arch_homoskedastic.dta",
        -1738.768311522023,
        [0.97340642, -0.03139867, 0.10065643, 0.98906638],
        [0.0298392, 0.0322011, 0.995241, 1.06138],
    ),
]

KEYS = ["mu", "alpha[1]", "beta[1]", "omega"]


def main() -> None:
    for name, target, stata_b, stata_se in CASES:
        frame = pd.read_stata("retest/fix/tseries/" + name)
        y = frame[frame.columns[-1]].to_numpy(dtype=float)
        result = ws.GARCH(y, p=1, q=1).fit()
        values = np.array([float(result.params[k]) for k in KEYS])
        errors = np.array([float(result.bse[k]) for k in KEYS])
        mu = float(result.params["mu"])
        rebuilt = float(np.mean((y - mu) ** 2))
        print(name)
        print("  e(ll) gap        %+.3e   (Stata %.13f)" % (result.e["ll"] - target, target))
        print("  rel b            %s" % np.array2string(
            np.abs(values - np.asarray(stata_b)) / np.abs(np.asarray(stata_b)), precision=2))
        print("  rel se           %s" % np.array2string(
            np.abs(errors - np.asarray(stata_se)) / np.abs(np.asarray(stata_se)), precision=2))
        print("  e(archi) == mean((y-mu)^2):", bool(np.isclose(result.e["archi"], rebuilt, rtol=1e-12)))
        print()


if __name__ == "__main__":
    main()
