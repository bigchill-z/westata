"""Lock tebalance_summarize against Stata's live table, using the weights from the user's reference.

Stata's 32 cells for `atet nn(4)` on nsw_dw, and the reference script's definitions:

    w[treated] = 1
    w[matched] += 1 / |Omega_m(i)|
    weighted var denominator = sum(w) - 1

An earlier module docstring claimed 7/8 matched values reproduced and singled out `age`; the live
comparison is 32/32, so this test pins all of it.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\DeskBox\文件夹\计量经济学\python实现\data\nsw_dw.dta"
COV = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]

needs_nsw = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="nsw_dw.dta is not available"
)

# (raw std diff, matched std diff, raw variance ratio, matched variance ratio)
STATA = {
    "age": (0.1072771, 0.061887, 1.027755, 1.153742),
    "education": (0.1412198, 0.0607686, 1.551284, 1.243725),
    "black": (0.0438866, -0.0149333, 0.9250286, 1.029117),
    "hispanic": (-0.1745611, -0.0331603, 0.5828804, 0.8876522),
    "married": (0.0936407, 0.0034457, 1.180212, 1.005518),
    "nodegree": (-0.3039864, -0.0540638, 1.499755, 1.05468),
    "re74": (-0.0021599, 0.0510653, 0.7380953, 1.058297),
    "re75": (0.0838632, -0.0539357, 1.076344, 0.7848183),
}


@pytest.fixture(scope="module")
def balance():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    y = frame["re78"].to_numpy(float)
    d = frame["treat"].to_numpy(float)
    x = frame[COV].to_numpy(float)

    result = ws.teffects_psmatch(
        y, d, x, estimand="atet", nneighbor=4, generate="match"
    )
    ids = np.asarray(result.matched_ids)
    treated = np.flatnonzero(d == 1.0)
    controls = np.flatnonzero(d == 0.0)

    # The reference weights: treated 1, each matched control 1/|set|.
    weights = np.zeros(y.size)
    weights[treated] = 1.0
    for i in treated:
        picked = [v - 1 for v in ids[i] if v > 0]
        for j in picked:
            weights[j] += 1.0 / len(picked)

    return ws.tebalance_summarize(d, x, match_weights=weights, names=COV), weights, d, controls


@needs_nsw
def test_the_control_weights_sum_to_the_treated_count(balance) -> None:
    """Stata reports Control obs = 185 for the matched sample, not the 227 distinct donors."""
    _, weights, d, controls = balance
    assert weights[controls].sum() == pytest.approx(float((d == 1.0).sum()), rel=1e-12)
    assert int((weights[controls] > 0).sum()) > 185


@needs_nsw
def test_every_cell_matches_stata(balance) -> None:
    table, _, _, _ = balance
    text = str(table)

    for name, (raw_diff, mat_diff, raw_vr, mat_vr) in STATA.items():
        row = next(line for line in text.splitlines() if line.strip().startswith(name))
        printed = row.split("|")[1].split()
        got_raw_diff, got_mat_diff = float(printed[0]), float(printed[1])
        got_raw_vr, got_mat_vr = float(printed[2]), float(printed[3])
        assert got_raw_diff == pytest.approx(raw_diff, abs=1e-7), f"{name} raw diff"
        assert got_mat_diff == pytest.approx(mat_diff, abs=1e-7), f"{name} matched diff"
        assert got_raw_vr == pytest.approx(raw_vr, abs=1e-6), f"{name} raw vr"
        assert got_mat_vr == pytest.approx(mat_vr, abs=1e-6), f"{name} matched vr"


@needs_nsw
def test_age_is_not_an_exception(balance) -> None:
    """The old docstring singled out `age`; with the right weights it reproduces like the rest."""
    table, _, _, _ = balance
    row = next(line for line in str(table).splitlines() if "age" in line and "|" in line)
    printed = row.split("|")[1].split()
    assert float(printed[1]) == pytest.approx(0.061887, abs=1e-7)


@needs_nsw
def test_the_counts_row_matches_stata(balance) -> None:
    table, _, _, _ = balance
    text = str(table)
    assert "445          370" in text
    assert "185          185" in text
    assert "260          185" in text
