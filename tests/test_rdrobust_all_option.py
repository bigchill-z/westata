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


@needs_fixture
def test_default_mode_still_prints_two_rows() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(frame["vote"], frame["margin"], cutoff=0.0, order=1).fit()
    text = str(result)
    assert "Bias-corrected" not in text
    assert text.splitlines()[0] == "Sharp RD estimate"
    assert "Conventional" in text and "Robust" in text
