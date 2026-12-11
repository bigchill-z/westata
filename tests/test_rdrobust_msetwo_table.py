"""`rdrobust vote margin, bwselect(msetwo) all` -- all 20 lines against a live Stata run.

Two defects showed only when the two sides genuinely differ: `rho (h/b)` reused the shared
bandwidth/(bias bandwidth) ratio, printing the RIGHT side's 0.618 on both, and the header's `BW type`
and the interval's upper bound were padded to a fixed column instead of right-aligned to the end of
the line.
"""

from __future__ import annotations

import pathlib

import pandas as pd
import pytest

import westata as ws

FIXTURE = pathlib.Path(
    r"D:\DeskBox\文件夹\计量经济学\python实现\data\rdrobust_senate.dta"
)

needs_fixture = pytest.mark.skipif(not FIXTURE.exists(), reason="senate data not available")

RULE = "-" * 80
PANEL_RULE = "-" * 19 + "+" + "-" * 60

EXPECTED = [
    "Sharp RD estimates using local polynomial regression.",
    "",
    "      Cutoff c = 0 | Left of c  Right of c            Number of obs =       1297",
    "-------------------+----------------------            BW type       =     msetwo",
    "     Number of obs |       595         702            Kernel        = Triangular",
    "Eff. Number of obs |       336         326            VCE method    =         NN",
    "    Order est. (p) |         1           1",
    "    Order bias (q) |         2           2",
    "       BW est. (h) |    16.170      18.126",
    "       BW bias (b) |    27.104      29.344",
    "         rho (h/b) |     0.597       0.618",
    "",
    "Outcome: vote. Running variable: margin.",
    RULE,
    "            Method |   Coef.    Std. Err.    z     P>|z|    [95% Conf. Interval]",
    PANEL_RULE,
    "      Conventional |  7.4536     1.4972   4.9785   0.000    4.51924       10.388",
    "    Bias-corrected |  7.5335     1.4972   5.0319   0.000    4.59916      10.4679",
    "            Robust |  7.5335     1.7595   4.2817   0.000      4.085       10.982",
    RULE,
]


@needs_fixture
def test_the_msetwo_all_table_matches_stata_line_for_line() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, bwselect="msetwo", all_output=True
    ).fit()
    assert str(result).splitlines() == EXPECTED


@needs_fixture
def test_rho_is_computed_per_side() -> None:
    """h/b with each side's own pair: left 16.170/27.104 = 0.597, right 18.126/29.344 = 0.618."""

    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, bwselect="msetwo", all_output=True
    ).fit()
    row = next(line for line in str(result).splitlines() if "rho (h/b)" in line)
    left = result.bandwidth_left / result.bias_bandwidth_left
    right = result.bandwidth_right / result.bias_bandwidth_right
    assert left == pytest.approx(0.597, abs=5e-4)
    assert right == pytest.approx(0.618, abs=5e-4)
    assert f"{left:9.3f}" in row and f"{right:9.3f}" in row


@needs_fixture
def test_the_bw_type_and_upper_bound_are_right_aligned() -> None:
    """`msetwo` is longer than `mserd`, and `10.388` shorter than `10.4679`; both stay flush right."""

    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, bwselect="msetwo", all_output=True
    ).fit()
    lines = str(result).splitlines()
    bw_line = next(line for line in lines if "BW type" in line)
    assert bw_line.endswith(" msetwo") and len(bw_line) == 80
    for line in lines:
        if "Conventional" in line or "Bias-corrected" in line or "Robust" in line:
            if "|" in line and "Std" not in line:
                assert len(line) == 80
