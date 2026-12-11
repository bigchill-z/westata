"""The printed tables must match Stata character for character, not just numerically.

Stata's output is a fixed-column layout (`_col(n)` everywhere), so "looks similar" is not the bar:
every row is compared against the reference line captured from a live run.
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

# Captured from `rdplot vote margin, c(0) p(4) binselect(esmv)` and
# `rdrobust vote margin, c(0)` on rdrobust_senate.dta.
RDPLOT_HEADER = [
    "         Cutoff c = 0 | Left of c  Right of c        Number of obs  =       1297",
    "----------------------+----------------------        Kernel         =    Uniform",
    "        Number of obs |       595         702",
    "   Eff. Number of obs |       595         702",
    "  Order poly. fit (p) |         4           4",
    "     BW poly. fit (h) |   100.000     100.000",
    " Number of bins scale |     1.000       1.000",
]

RDROBUST_HEADER = [
    "      Cutoff c = 0 | Left of c  Right of c            Number of obs =       1297",
    "-------------------+----------------------            BW type       =      mserd",
    "     Number of obs |       595         702            Kernel        = Triangular",
    "Eff. Number of obs |       360         323            VCE method    =         NN",
    "    Order est. (p) |         1           1",
    "    Order bias (q) |         2           2",
    "       BW est. (h) |    17.754      17.754",
    "       BW bias (b) |    28.028      28.028",
    "         rho (h/b) |     0.633       0.633",
]


@needs_fixture
def test_rdplot_header_is_character_exact() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDPlot.from_variables(
        "vote", "margin", frame, cutoff=0.0, order=4, plot=False
    ).fit()
    lines = result._table().splitlines()
    start = next(i for i, line in enumerate(lines) if "Cutoff c = 0 |" in line)
    assert lines[start : start + len(RDPLOT_HEADER)] == RDPLOT_HEADER


@needs_fixture
def test_rdplot_names_the_variables_it_was_given() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDPlot.from_variables(
        "vote", "margin", frame, cutoff=0.0, order=4, plot=False
    ).fit()
    assert "Outcome: vote. Running variable: margin." in result._table()


@needs_fixture
def test_rdrobust_header_is_character_exact() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust.from_variables("vote", "margin", frame, cutoff=0.0, order=1).fit()
    lines = str(result).splitlines()
    start = next(i for i, line in enumerate(lines) if "Cutoff c = 0 |" in line)
    assert lines[start : start + len(RDROBUST_HEADER)] == RDROBUST_HEADER


@needs_fixture
def test_rdrobust_default_row_carries_both_panels() -> None:
    """The default row shows tau_cl on the left and the ROBUST inference on the right.

    So the interval printed there belongs to tau_bc/se_tau_rb (4.0937 to 10.9193), NOT to the
    conventional fit. There are no brackets around it.
    """

    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust.from_variables("vote", "margin", frame, cutoff=0.0, order=1).fit()
    row = next(line for line in str(result).splitlines() if "RD Effect" in line)
    assert "7.4141" in row and "4.3110" in row and "0.000" in row
    assert "4.0937" in row and "10.9193" in row
    assert "[" not in row.split("RD Effect")[1]


@needs_fixture
def test_rdrobust_shows_the_variable_names() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust.from_variables("vote", "margin", frame, cutoff=0.0, order=1).fit()
    assert "Outcome: vote. Running variable: margin." in str(result)
