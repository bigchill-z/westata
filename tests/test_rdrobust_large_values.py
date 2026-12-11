"""Large numbers switch to Stata's exponent form instead of overflowing their column.

MEASURED on `rdrobust population margin, all` (e(tau_cl) = -318527.7516):

    -318527.7516   ->  -3.2e+05     Coef
     653593.6096   ->   6.5e+05     Std. Err.
    -1599547.686  ->  -1.6e+06     CI lower
     962492.1836   ->   962492      CI upper (6 significant digits still fit)
     1157096.1193  ->   1.2e+06

Before this, the fixed-point value was printed at full length and pushed every following column out
of place.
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

# Captured from `rdrobust population margin, all`.
EXPECTED_ROWS = [
    "      Conventional | -3.2e+05    6.5e+05  -0.4873  0.626   -1.6e+06       962492",
    "    Bias-corrected | -3.7e+05    6.5e+05  -0.5681  0.570   -1.7e+06       909721",
    "            Robust | -3.7e+05    7.8e+05  -0.4761  0.634   -1.9e+06      1.2e+06",
]


@needs_fixture
def test_large_values_match_stata_line_for_line() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(
        frame["population"], frame["margin"], cutoff=0.0, order=1, all_output=True
    ).fit()
    lines = str(result).splitlines()
    start = next(i for i, line in enumerate(lines) if "Conventional" in line and "|" in line)
    assert lines[start : start + 3] == EXPECTED_ROWS


@needs_fixture
def test_every_row_stays_eighty_columns() -> None:
    """The whole point: a wide figure must not push the row past its width."""

    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(
        frame["population"], frame["margin"], cutoff=0.0, order=1, all_output=True
    ).fit()
    for line in str(result).splitlines():
        if "|" in line and ("Conventional" in line or "Bias-corrected" in line or "Robust" in line):
            assert len(line) == 80, line


@needs_fixture
def test_a_small_value_keeps_four_decimals() -> None:
    """The fallback must not fire for values that fit."""

    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, all_output=True
    ).fit()
    row = next(line for line in str(result).splitlines() if "Conventional" in line and "|" in line)
    assert "7.4141" in row and "1.4587" in row
    assert "e+" not in row
