"""The DEFAULT rdrobust table, all 19 lines compared literally against Stata's output.

Captured from `rdrobust vote margin` on rdrobust_senate.dta (no options at all). Two things had been
wrong: the title is the PLURAL sentence in every mode, not just under all/detail, and the two rules
are 80 characters wide rather than 72.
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
    "-------------------+----------------------            BW type       =      mserd",
    "     Number of obs |       595         702            Kernel        = Triangular",
    "Eff. Number of obs |       360         323            VCE method    =         NN",
    "    Order est. (p) |         1           1",
    "    Order bias (q) |         2           2",
    "       BW est. (h) |    17.754      17.754",
    "       BW bias (b) |    28.028      28.028",
    "         rho (h/b) |     0.633       0.633",
    "",
    "Outcome: vote. Running variable: margin.",
    RULE,
    "                   | Point         | Robust Inference",
    "                   | Estimate      | z-stat        P>|z|    [95% Conf. Interval]",
    PANEL_RULE,
    "         RD Effect |  7.4141       | 4.3110        0.000      4.0937     10.9193",
    RULE,
]


@needs_fixture
def test_the_default_table_matches_stata_line_for_line() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(frame["vote"], frame["margin"], cutoff=0.0, order=1).fit()
    assert str(result).splitlines() == EXPECTED


@needs_fixture
def test_the_title_is_plural_in_every_mode() -> None:
    """`rdrobust vote margin` with no options already prints the plural sentence."""

    frame = pd.read_stata(FIXTURE)
    for options in ({}, {"detail_output": True}, {"all_output": True}):
        result = ws.RDRobust(
            frame["vote"], frame["margin"], cutoff=0.0, order=1, **options
        ).fit()
        assert str(result).splitlines()[0] == (
            "Sharp RD estimates using local polynomial regression."
        ), options


@needs_fixture
def test_the_rules_are_eighty_characters() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(frame["vote"], frame["margin"], cutoff=0.0, order=1).fit()
    rules = [line for line in str(result).splitlines() if set(line) == {"-"}]
    assert rules, "no plain rules found"
    assert all(len(line) == 80 for line in rules)
