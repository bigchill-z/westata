"""rdrobust_senate.dta must match Stata's printed rdplot and rdrobust tables.

This dataset has mass points (N=1390 but only M=1352 distinct margins), which the earlier three
continuous verification datasets did not. That is precisely why the default `masspoints(adjust)`
pilot bandwidth had gone unnoticed: when there are no ties M == N.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

FIXTURE = pathlib.Path(
    r"D:\DeskBox\文件夹\计量经济学\python实现\data\rdrobust_senate.dta"
)

needs_fixture = pytest.mark.skipif(not FIXTURE.exists(), reason="senate data not available")


def _data():
    frame = pd.read_stata(FIXTURE)
    return frame["vote"].to_numpy(float), frame["margin"].to_numpy(float)


@needs_fixture
def test_masspoint_adjust_gives_statas_pilot_bandwidth() -> None:
    """p1: Stata h=17.75439729605256, b=28.02808717861481.

    Without masspoints(adjust) the pilot uses N^(-1/5) and returns h=17.708, 0.26% off.
    """

    y, x = _data()
    result = ws.rdbwselect(y, x, cutoff=0.0, order=1, bwselect="mserd")
    assert result.h["mserd"][0] == pytest.approx(17.75439729605256, rel=1e-10)
    assert result.b["mserd"][0] == pytest.approx(28.02808717861481, rel=1e-10)


@needs_fixture
def test_rdrobust_matches_statas_printed_table() -> None:
    """The printed table: Conventional 7.4141/1.4587 z=5.0826, Robust z=4.3110."""

    y, x = _data()
    result = ws.RDRobust(y, x, cutoff=0.0, order=1).fit()
    assert result.tau == pytest.approx(7.41413082294910, rel=1e-10)
    assert result.se == pytest.approx(1.45871602167763, rel=1e-10)
    assert result.tau / result.se == pytest.approx(5.0826, abs=5e-5)
    assert result.tau_bc / result.se_tau_rb == pytest.approx(4.3110, abs=5e-5)
    assert result.ci_lower == pytest.approx(4.5551, abs=5e-5)
    assert result.ci_upper == pytest.approx(10.2732, abs=5e-5)
    assert result.ci_l_rb == pytest.approx(4.0937, abs=5e-5)
    assert result.ci_r_rb == pytest.approx(10.9193, abs=5e-5)


@needs_fixture
def test_rdplot_prints_statas_bin_diagnostics() -> None:
    """The first table's three diagnostic rows: 8/15, 9/35, scale 1.875/3.889."""

    y, x = _data()
    result = ws.rdplot(y, x, cutoff=0.0, order=4, binselect="esmv", plot=False)
    assert result.bins_left == 15 and result.bins_right == 35
    assert result.diagnostics_left["imse"] == 8
    assert result.diagnostics_left["mv"] == 15
    assert result.diagnostics_right["imse"] == 9
    assert result.diagnostics_right["mv"] == 35
    sl = result.diagnostics_left["mv"] / result.diagnostics_left["imse"]
    sr = result.diagnostics_right["mv"] / result.diagnostics_right["imse"]
    assert sl == pytest.approx(1.875)
    assert sr == pytest.approx(3.889, abs=1e-3)

    text = str(result)
    assert "IMSE-optimal bins" in text
    assert "Mimicking Var. bins" in text
    assert "WIMSE var. weight" in text
    assert "Outcome:" in text


@needs_fixture
def test_rdrobust_str_has_both_conventional_and_robust_rows() -> None:
    """Stata's printed table has two rows; a single 'RD Effect' row was the old behaviour."""

    y, x = _data()
    result = ws.RDRobust(y, x, cutoff=0.0, order=1).fit()
    text = str(result)
    assert "Conventional" in text and "Robust" in text
    assert "Std. Err." in text and "P>|z|" in text
    assert "RD Effect" not in text
