"""Every plotting entry point uses the same frame style.

Measured before this was unified, across `fcast_graph`, `irf_graph`, `ac_table`, `pac_table` and
`avplots_table`:

    entry          grid   zero-line colour
    fcast_graph    NO     (none drawn)
    irf_graph      yes    black
    ac_table       yes    black
    pac_table      yes    black

so a reader moving between two plots of the same package saw a different frame each time. The
house style now lives in `westata.plotting.apply_style`: grid on by default at alpha 0.3 /
linewidth 0.6, and reference lines in `0.7` rather than plain black -- black reads as data.

`varstable`'s black circle is deliberate and is NOT a reference line: it is the unit circle.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.plotting import apply_style

DATA = r"D:\myCodeProject\test_westata\data\macro_swatson.dta"
needs_data = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="macro_swatson.dta is not available"
)


@pytest.fixture(autouse=True)
def _clean():
    plt.close("all")
    yield
    plt.close("all")


def _grid_on(figure) -> bool:
    axis = figure.axes[0]
    return any(line.get_visible() for line in axis.get_xgridlines())


def test_apply_style_turns_the_grid_on() -> None:
    figure, axes = ws.plotting.make_axes(1, 1)
    apply_style(axes[0])
    assert _grid_on(figure)


def test_apply_style_can_turn_the_grid_off() -> None:
    figure, axes = ws.plotting.make_axes(1, 1)
    apply_style(axes[0], grid=False)
    assert not _grid_on(figure)


@needs_data
def test_fcast_graph_draws_the_same_grid_as_the_rest() -> None:
    """`fcast_graph` used to be the only entry point with no grid at all."""

    frame = pd.read_stata(DATA, convert_categoricals=False)
    frame["quarter"] = pd.to_datetime(frame["quarter"])
    basic = ws.varbasic(
        frame, ["dinf", "unem"], lags=(1, 2), time="quarter",
        subset=frame["quarter"] < pd.Timestamp("1999-01-01"),
    )
    result = ws.fcast_compute(basic, "f_", steps=10)
    figure = ws.fcast_graph(result, variables=["dinf", "unem"])
    assert _grid_on(figure)


@needs_data
def test_fcast_graph_accepts_the_style_arguments(forecast=None) -> None:
    frame = pd.read_stata(DATA, convert_categoricals=False)
    frame["quarter"] = pd.to_datetime(frame["quarter"])
    basic = ws.varbasic(
        frame, ["dinf", "unem"], lags=(1, 2), time="quarter",
        subset=frame["quarter"] < pd.Timestamp("1999-01-01"),
    )
    result = ws.fcast_compute(basic, "f_", steps=10)
    figure = ws.fcast_graph(result, variables=["dinf"], grid=False, figsize=(5.0, 3.0))
    assert not _grid_on(figure)
    assert tuple(round(v, 1) for v in figure.get_size_inches()) == (5.0, 3.0)


def test_correlogram_zero_line_matches_the_other_plots() -> None:
    figure = ws.ac_table(pd.Series(np.random.default_rng(0).normal(size=200))).plot()
    zero_lines = [
        line for line in figure.axes[0].get_lines()
        if line.get_ydata()[0] == 0.0 and len(set(line.get_ydata())) == 1
    ]
    assert zero_lines, "the correlogram should carry a zero reference line"
    assert zero_lines[0].get_color() == "0.7"


def test_every_plot_entry_point_accepts_grid(forecast=None) -> None:
    """A style knob is only consistent if every entry point takes it."""

    import inspect

    for name in ("fcast_graph", "irf_graph", "irf_ograph", "irf_cgraph"):
        function = getattr(ws, name, None)
        if not callable(function):
            continue
        assert "grid" in inspect.signature(function).parameters, name
