"""Three `fcast_graph` presentation defects, all reported from a real session screenshot.

1. EVERY PANEL SHARED NO Y AXIS. Each subgraph picked its own range, so on dinf/unem one read
   -0.04..0.04 and the other 0.00..0.08. Equal-sized movements then looked unequal and the
   panels could not be compared by eye. `same_y` (default True) now unifies them, matching Stata
   and this package's own `irf_graph`.

2. THE TITLE DESCRIBED THE REQUEST, NOT THE PLOT. It read
   "Dynamic forecasts, prefix 'f_', 10 step(s)" -- the internal prefix and the step count, which
   carry no information about what is drawn. It now names the forecasted variables.

3. TWO IMAGES IN JUPYTER. `plt.subplots` left the figure registered, so the inline backend drew
   it and the returned Figure was displayed as well. The figure now goes through
   `westata.plotting.make_axes`, the same helper every other plot entry point uses, so the
   pyplot registry is empty afterwards -- which is the observable symptom.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\myCodeProject\test_westata\data\macro_swatson.dta"
pytestmark = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="macro_swatson.dta is not available"
)


@pytest.fixture(scope="module")
def forecast():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    frame["quarter"] = pd.to_datetime(frame["quarter"])
    basic = ws.varbasic(
        frame, ["dinf", "unem"], lags=(1, 2), time="quarter",
        subset=frame["quarter"] < pd.Timestamp("1999-01-01"),
    )
    return frame, ws.fcast_compute(basic, "f_", steps=10)


@pytest.fixture(autouse=True)
def _close_all():
    plt.close("all")
    yield
    plt.close("all")


def _observed(frame):
    start = frame.index[frame["quarter"] == pd.Timestamp("1999-01-01")][0]
    return frame.loc[start:start + 19, ["dinf", "unem"]].to_numpy()


def test_every_panel_shares_one_y_range(forecast) -> None:
    frame, result = forecast
    figure = ws.fcast_graph(result, variables=["dinf", "unem"], observed=_observed(frame))
    ranges = {tuple(round(value, 6) for value in axis.get_ylim()) for axis in figure.axes}
    assert len(ranges) == 1, ranges


def test_same_y_false_keeps_independent_ranges(forecast) -> None:
    _, result = forecast
    figure = ws.fcast_graph(result, variables=["dinf", "unem"], same_y=False)
    ranges = {tuple(round(value, 6) for value in axis.get_ylim()) for axis in figure.axes}
    assert len(ranges) == 2, ranges


def test_the_title_names_the_forecasted_variables(forecast) -> None:
    _, result = forecast
    figure = ws.fcast_graph(result, variables=["dinf", "unem"])
    title = figure._suptitle.get_text()
    assert "dinf" in title and "unem" in title
    # The old text repeated the internal prefix and the step count.
    assert "prefix" not in title
    assert "step(s)" not in title


def test_an_explicit_title_wins(forecast) -> None:
    _, result = forecast
    figure = ws.fcast_graph(result, title="My forecasts")
    assert figure._suptitle.get_text() == "My forecasts"


def test_the_summary_header_matches_the_figure_title(forecast) -> None:
    """`summary()` is a second rendering path and carried the same meaningless wording."""

    _, result = forecast
    header = result.summary().splitlines()[0]
    assert "Forecasts of dinf, unem" in header
    assert "prefix" not in header
    # The horizon and the confidence level are still reported, after the variables.
    assert "10 step(s)" in header
    assert "95% bounds" in header


def test_the_figure_is_deregistered_from_pyplot(forecast) -> None:
    """The double-image symptom: a figure still in the registry is drawn a second time."""

    _, result = forecast
    plt.close("all")
    figure = ws.fcast_graph(result, variables=["dinf", "unem"])
    assert plt.get_fignums() == []
    assert figure is not None


def test_the_figure_keeps_a_usable_canvas(forecast) -> None:
    _, result = forecast
    figure = ws.fcast_graph(result, variables=["dinf", "unem"])
    figure.canvas.draw()
    assert figure.axes


def test_the_panels_have_equal_geometry(forecast) -> None:
    _, result = forecast
    figure = ws.fcast_graph(result, variables=["dinf", "unem"])
    figure.canvas.draw()
    boxes = [axis.get_position() for axis in figure.axes]
    assert len({round(box.height, 6) for box in boxes}) == 1
