"""Tests for ``fcast graph`` -- the plotting half of Stata's ``fcast``.

``fcast_graph.sthlp`` documents three options with observable consequences: ``noci`` (no bands),
``observed`` (overlay the real values) and ``differences`` (first differences, ``vec`` only, and
it IMPLIES ``noci``). Each of those is a separate assertion here rather than one smoke test,
because a plot that ignores an option still produces a figure.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")


@pytest.fixture(scope="module")
def outcome():
    rng = np.random.default_rng(4401)
    n = 80
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    for t in range(1, n):
        y1[t] = 0.6 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
        y2[t] = 0.3 * y1[t - 1] + 0.5 * y2[t - 1] + rng.normal()
    frame = pd.DataFrame({"y1": y1, "y2": y2})
    return ws.VAR(frame, lags=2).fit().fcast("f_", step=4)


def test_one_panel_per_forecasted_variable(outcome) -> None:
    figure = outcome.plot()
    assert len(figure.axes) == len(outcome.names)


def test_the_bands_are_drawn_by_default(outcome) -> None:
    """A filled band is a collection on the axes, so counting collections distinguishes them."""

    with_bands = outcome.plot()
    assert sum(len(axis.collections) for axis in with_bands.axes) > 0


def test_confidence_bands_false_drops_them(outcome) -> None:
    """Stata spells this ``noci``; this package names the positive side, as ``irf_graph`` does."""

    without = outcome.plot(confidence_bands=False)
    assert sum(len(axis.collections) for axis in without.axes) == 0


def test_variables_narrows_the_panels(outcome) -> None:
    figure = outcome.plot(variables=["y1"])
    assert len(figure.axes) == 1
    assert figure.axes[0].get_ylabel() == "y1"


def test_an_unknown_variable_is_refused(outcome) -> None:
    from westata.errors import ConsistencyError

    with pytest.raises(ConsistencyError, match="not a forecasted variable"):
        outcome.plot(variables=["nope"])


def test_observed_adds_a_second_line_per_panel(outcome) -> None:
    """``observed`` is off by default, so the line count is what proves it took effect."""

    plain = outcome.plot()
    baseline = [len(axis.lines) for axis in plain.axes]

    overlay = np.column_stack([
        np.linspace(0.1, 0.4, 4),
        np.linspace(-0.2, 0.2, 4),
    ])
    with_observed = outcome.plot(observed=overlay)
    assert [len(axis.lines) for axis in with_observed.axes] == [value + 1 for value in baseline]


def test_observed_with_the_wrong_width_is_refused(outcome) -> None:
    from westata.errors import ConsistencyError

    with pytest.raises(ConsistencyError, match="column"):
        outcome.plot(observed=np.zeros((4, 5)))


def test_differences_without_them_is_refused(outcome) -> None:
    """A ``var`` fit cannot produce first-differenced forecasts, and Stata agrees."""

    from westata.errors import ConsistencyError

    with pytest.raises(ConsistencyError, match="only a `vec` fit"):
        outcome.plot(differences=True)


def test_ax_requires_exactly_one_variable(outcome) -> None:
    import matplotlib.pyplot as plt

    from westata.errors import ConsistencyError

    figure, axis = plt.subplots(1, 1)
    try:
        returned = outcome.plot(ax=axis, variables=["y1"])
        assert returned is axis
        with pytest.raises(ConsistencyError, match="exactly one variable"):
            outcome.plot(ax=axis)
    finally:
        plt.close(figure)
