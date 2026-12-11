"""rdrobust's `all` option: the three-row table must match Stata character for character.

`all` adds the Bias-corrected row (point = tau_bc, SE = the CONVENTIONAL se_tau_cl, per ado 1229) and
switches the interval column to two right-aligned bounds instead of one bracketed pair.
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

# Captured from `rdrobust vote margin, c(0) all` on rdrobust_senate.dta.
ALL_ROWS = [
    "            Method |   Coef.    Std. Err.    z     P>|z|    [95% Conf. Interval]",
    "-------------------+------------------------------------------------------------",
    "      Conventional |  7.4141     1.4587   5.0826   0.000     4.5551      10.2732",
    "    Bias-corrected |  7.5065     1.4587   5.1460   0.000    4.64747      10.3655",
    "            Robust |  7.5065     1.7413   4.3110   0.000     4.0937      10.9193",
]


@needs_fixture
def test_all_mode_prints_three_rows_verbatim() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(frame["vote"], frame["margin"], cutoff=0.0, order=1, all_output=True).fit()
    lines = str(result).splitlines()
    start = next(i for i, line in enumerate(lines) if "Method |" in line)
    assert lines[start : start + len(ALL_ROWS)] == ALL_ROWS


@needs_fixture
def test_all_mode_uses_the_plural_title() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(frame["vote"], frame["margin"], cutoff=0.0, order=1, all_output=True).fit()
    assert str(result).splitlines()[0] == (
        "Sharp RD estimates using local polynomial regression."
    )


@needs_fixture
def test_bias_corrected_reuses_the_conventional_standard_error() -> None:
    """ado 1229: the Bias-corrected row's SE is se_tau_cl, NOT se_tau_rb.

    Using se_tau_rb there would print 1.7413 and z 4.3110, which are the ROBUST row's numbers.
    """

    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(frame["vote"], frame["margin"], cutoff=0.0, order=1, all_output=True).fit()
    assert result.tau_bc / result.se == pytest.approx(5.1460, abs=5e-5)
    # and the two SEs are genuinely different, so the row is not a relabelling of Robust
    assert result.se != pytest.approx(result.se_tau_rb, abs=1e-3)


# Stata's DEFAULT output is a SINGLE `RD Effect` row with two panels, not a Method table.
DEFAULT_ROWS = [
    "                   | Point         | Robust Inference",
    "                   | Estimate      | z-stat        P>|z|    [95% Conf. Interval]",
    "-------------------+------------------------------------------------------------",
    "         RD Effect |  7.4141       | 4.3110        0.000      4.0937     10.9193",
]


@needs_fixture
def test_default_mode_prints_the_single_rd_effect_row() -> None:
    """ado 1233-1236: no Method table at all -- one RD Effect row with Point and Robust panels."""

    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(frame["vote"], frame["margin"], cutoff=0.0, order=1).fit()
    text = str(result)
    # the title is the PLURAL sentence in every mode
    assert text.splitlines()[0] == "Sharp RD estimates using local polynomial regression."
    assert "Bias-corrected" not in text
    lines = text.splitlines()
    start = next(i for i, line in enumerate(lines) if "Point" in line and "|" in line)
    assert lines[start : start + len(DEFAULT_ROWS)] == DEFAULT_ROWS

# Captured from `rdrobust vote margin, c(0) detail`: `detail` uses `all`'s LAYOUT (split interval
# columns, plural title) but shows only the Conventional and Robust rows.
DETAIL_ROWS = [
    "            Method |   Coef.    Std. Err.    z     P>|z|    [95% Conf. Interval]",
    "-------------------+------------------------------------------------------------",
    "      Conventional |  7.4141     1.4587   5.0826   0.000     4.5551      10.2732",
    "            Robust |     -          -     4.3110   0.000     4.0937      10.9193",
]


@needs_fixture
def test_detail_uses_the_split_layout_without_the_bias_corrected_row() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, detail_output=True
    ).fit()
    text = str(result)
    assert text.splitlines()[0] == "Sharp RD estimates using local polynomial regression."
    assert "Bias-corrected" not in text
    lines = text.splitlines()
    start = next(i for i, line in enumerate(lines) if "Method |" in line)
    assert lines[start : start + len(DETAIL_ROWS)] == DETAIL_ROWS


@needs_fixture
def test_the_three_modes_differ_in_row_count() -> None:
    frame = pd.read_stata(FIXTURE)

    def row_labels(**options) -> list[str]:
        result = ws.RDRobust(
            frame["vote"], frame["margin"], cutoff=0.0, order=1, **options
        ).fit()
        return [
            label
            for label in (line.split("|")[0].strip() for line in str(result).splitlines())
            if label in {"Conventional", "Bias-corrected", "Robust"}
        ]

    # the default has NO Method rows at all; only detail and all do
    assert row_labels() == []
    assert row_labels(detail_output=True) == ["Conventional", "Robust"]
    assert row_labels(all_output=True) == ["Conventional", "Bias-corrected", "Robust"]
