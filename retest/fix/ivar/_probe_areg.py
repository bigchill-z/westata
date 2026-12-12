"""Verify the areg vs reghdfe cluster-SE ratio claim against live StataNow 19.5.

The reference file (need_to_improve/linear_iv.py) claims:

    areg   : K = 2 slopes + _cons + 13 absorbed dummies = 16
    reghdfe: K = 3 (FE nested within cluster, counted redundant)
    SE ratio = sqrt((N-3)/(N-16)) = sqrt(137/124) = 1.05111

and reproduces Stata's `.0551253 / .0524447`.  This script rebuilds the SAME dataset
(the reference's generator, byte for byte) and asks Stata directly, so the claim is
checked against the command rather than against the reference's own numbers.
"""

import sys

sys.path.insert(0, "retest/lib")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from stata_probe import Stata  # noqa: E402


def make_linear_iv():
    """Identical to need_to_improve/linear_iv.py::make_linear_iv (RNG order matters)."""

    rng = np.random.default_rng(20261024)
    n, g = 140, 14
    gid = np.repeat(np.arange(g), 10)
    tt = np.tile(np.arange(10), g)
    cont = rng.choice([1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5], size=n)
    feg = rng.normal(0, 0.5, g)[gid]
    fet = rng.normal(0, 0.3, 10)[tt]
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = 1 + 2 * x1 - 0.5 * x2 + feg + fet + rng.normal(0, 0.7, n)
    w = rng.integers(1, 5, size=n).astype(float)
    z1 = rng.normal(size=n)
    z2 = rng.normal(size=n)
    e1 = 0.8 * z1 + 0.3 * z2 + rng.normal(size=n) + 0.5 * rng.normal(size=n)
    yiv = 1 + 2 * x1 - 0.4 * e1 + rng.normal(0, 0.7, n)
    return pd.DataFrame(
        {"y": y, "yiv": yiv, "x1": x1, "x2": x2, "gid": gid, "t": tt,
         "cont": cont, "w": w, "z1": z1, "z2": z2, "e1": e1}
    )


def cluster_meat(matrix, residual, gid, groups):
    u = np.zeros((groups, matrix.shape[1]))
    np.add.at(u, gid, matrix * residual[:, None])
    return u.T @ u


def within_fit(frame, absorb="gid", regressors=("x1", "x2"), k_vce=3):
    gid = frame[absorb].to_numpy()
    groups = int(gid.max()) + 1
    n = len(frame)
    design = frame[list(regressors)].to_numpy(float)
    response = frame["y"].to_numpy(float)

    def demean(values):
        means = np.bincount(gid, weights=values, minlength=groups) / np.bincount(
            gid, minlength=groups
        )
        return values - means[gid]

    xw = np.column_stack([demean(design[:, j]) for j in range(design.shape[1])])
    yw = demean(response)
    inverse = np.linalg.inv(xw.T @ xw)
    beta = inverse @ (xw.T @ yw)
    residual = yw - xw @ beta
    factor = groups / (groups - 1) * (n - 1) / (n - k_vce)
    covariance = factor * inverse @ cluster_meat(xw, residual, gid, groups) @ inverse
    return beta, np.sqrt(np.diag(covariance)), factor


def main():
    frame = make_linear_iv()
    data = frame.drop(columns=["t"])
    with Stata() as st:
        st.run("clear all")
        st.send(data)
        st.run("quietly areg y x1 x2, absorb(gid) vce(cluster gid)")
        areg_b = st.matrix("e(b)")
        areg_v = np.sqrt(np.diag(st.matrix("e(V)")))
        areg_names = st.matrix_names("e(b)")
        st.run("quietly reghdfe y x1 x2, absorb(gid) vce(cluster gid)")
        rdf_b = st.matrix("e(b)")
        rdf_v = np.sqrt(np.diag(st.matrix("e(V)")))
        rdf_names = st.matrix_names("e(b)")

    print("Stata names  areg:", areg_names)
    print("Stata names reghdfe:", rdf_names)
    print()

    for label, k in (("areg (K=16)", 16), ("reghdfe (K=3)", 3)):
        beta, se, factor = within_fit(frame, k_vce=k)
        print(f"{label}: beta={beta} se={se} factor={factor:.10f}")

    print()
    print("Stata areg    se:", np.asarray(areg_v).ravel()[:3])
    print("Stata reghdfe se:", np.asarray(rdf_v).ravel()[:3])
    print()
    ratio = float(np.asarray(areg_v).ravel()[0]) / float(np.asarray(rdf_v).ravel()[0])
    print(f"observed areg/reghdfe SE ratio = {ratio:.8f}")
    print(f"claimed sqrt(137/124)          = {np.sqrt(137 / 124):.8f}")
    print(f"relative gap                   = {abs(ratio - np.sqrt(137 / 124)) / ratio:.2e}")


if __name__ == "__main__":
    main()
