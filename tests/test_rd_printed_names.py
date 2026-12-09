"""Variable names come from the Series, so the printed tables can say vote/margin.

The earlier version only worked through `.from_variables()`. The function form receives whatever the
caller passes, so passing the Series (not `.to_numpy()`) is what lets it know the column names.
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


@needs_fixture
def test_rdplot_reads_the_series_names() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.rdplot(frame["vote"], frame["margin"], cutoff=0.0, order=4, plot=False)
    assert "Outcome: vote. Running variable: margin." in result._table()


@needs_fixture
def test_rdrobust_reads_the_series_names() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(frame["vote"], frame["margin"], cutoff=0.0, order=1).fit()
    assert "Outcome: vote. Running variable: margin." in str(result)


@needs_fixture
def test_an_ndarray_falls_back_to_the_generic_names() -> None:
    """A bare ndarray carries no name, so the table must not invent one."""

    frame = pd.read_stata(FIXTURE)
    result = ws.rdplot(
        frame["vote"].to_numpy(float), frame["margin"].to_numpy(float), cutoff=0.0, plot=False
    )
    assert "Outcome: y. Running variable: x." in result._table()


@needs_fixture
def test_explicit_names_win_over_the_series() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.rdplot(
        frame["vote"],
        frame["margin"],
        cutoff=0.0,
        plot=False,
        outcome_name="percent_vote",
        running_name="margin_percent",
    )
    assert "Outcome: percent_vote. Running variable: margin_percent." in result._table()


@needs_fixture
def test_the_class_form_still_works() -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDPlot.from_variables("vote", "margin", frame, cutoff=0.0, plot=False).fit()
    assert "Outcome: vote. Running variable: margin." in result._table()
