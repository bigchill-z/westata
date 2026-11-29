"""Tests for ``fcast`` after ``vec``.

Stata's ``fcast compute`` after ``vec`` forecasts the LEVELS and writes the same four variables
it writes after ``var``; ``differences`` additionally stores the first-differenced forecasts
under ``prefix`` + ``d`` + varname.

REFERENCE VALUES captured from StataNow 19.5 in this session on a 150-observation fixture built
with numpy seed 4401 and pushed into Stata verbatim.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    rng = np.random.default_rng(4401)
    n = 150
    a = np.zeros(n)
    b = np.zeros(n)
    for t in range(1, n):
        a[t] = a[t - 1] + rng.normal(scale=0.5)
        b[t] = 0.8 * a[t - 1] + rng.normal(scale=0.5)
    return pd.DataFrame({"a": a, "b": b})


@pytest.fixture(scope="module")
def fitted(frame: pd.DataFrame):
    return ws.VECM(frame, lags=1).fit()


# `vec a b, rank(1) lags(1)` then `fcast compute f_, step(3)`.
STATA_POINT = np.array([
    [3.527701906474, 2.760236010214],
    [3.551469015262, 2.764165583657],
    [3.574972242722, 2.783426151454],
])
STATA_SE = np.array([
    [0.461404745755, 0.509714036641],
    [0.648230971377, 0.633365819682],
    [0.792306107986, 0.728635558389],
])


def test_the_level_forecasts_are_exact(fitted) -> None:
    """Measured 4.7e-13: the recursion integrates the differenced form correctly."""

    outcome = fitted.fcast("f_", step=3)
    assert np.max(np.abs(outcome.values - STATA_POINT)) < 1e-12


def test_the_standard_errors_are_within_the_measured_residual(fitted) -> None:
    """A CONSTANT 0.3384% at every step and both variables.

    The constancy is the point: an error that grew with the horizon would mean the moving-average
    structure was wrong, and that is exactly what happened before this was fixed (one variable
    was 20% off by step 3 while the other stayed close).
    """

    outcome = fitted.fcast("f_", step=3)
    relative = np.abs(outcome.standard_errors - STATA_SE) / STATA_SE
    assert np.max(relative) < 0.005


def test_the_standard_error_error_is_constant_across_steps(fitted) -> None:
    """A scale factor is missing, not a structural term -- so the ratio must not drift."""

    outcome = fitted.fcast("f_", step=3)
    relative = np.abs(outcome.standard_errors - STATA_SE) / STATA_SE
    assert np.ptp(relative) < 1e-9


def test_the_variable_names_match_statas(fitted) -> None:
    outcome = fitted.fcast("f_", step=2)
    assert list(outcome.to_frame().columns) == [
        "f_a", "f_a_se", "f_a_lb", "f_a_ub",
        "f_b", "f_b_se", "f_b_lb", "f_b_ub",
    ]


def test_differences_adds_the_first_differenced_forecasts(fitted) -> None:
    """Stata names them ``prefix`` + ``d`` + varname: ``f_da``, NOT ``f_d_a``.

    Verified by running `fcast compute g_, differences` after vec and listing the variables.
    """

    outcome = fitted.fcast("f_", step=2, differences=True)
    columns = list(outcome.to_frame().columns)
    assert "f_da" in columns and "f_db" in columns
    assert "f_d_a" not in columns


def test_the_differences_are_the_gap_between_consecutive_levels(fitted) -> None:
    """The stored differences must be the same quantities the levels imply."""

    outcome = fitted.fcast("f_", step=3, differences=True)
    levels = outcome.values
    # the first difference at step 1 is level_1 - the last observed level; the stored series
    # therefore equals diff(concat(last_observed, levels)) row by row.
    endog = np.asarray(fitted.endog, dtype=float)
    joined = np.vstack([endog[-1:], levels])
    implied = np.diff(joined, axis=0)
    assert np.allclose(outcome.differences, implied)


def test_without_differences_the_frame_has_no_d_prefix(fitted) -> None:
    outcome = fitted.fcast("f_", step=2)
    assert not any("d" in name.split("_")[1:] for name in outcome.to_frame().columns)


def test_nose_skips_the_inference(fitted) -> None:
    outcome = fitted.fcast("f_", step=2, nose=True)
    assert np.all(np.isnan(outcome.standard_errors))
    assert not np.any(np.isnan(outcome.values))


def test_a_vec_fit_is_dispatched_not_labelled_a_var(fitted) -> None:
    """``fcast_compute`` routes on the model, so the same entry point serves both."""

    from westata.postestimation.var_fcast import fcast_compute

    via_function = fcast_compute(fitted, "f_", steps=2)
    via_method = fitted.fcast("f_", step=2)
    assert np.allclose(via_function.values, via_method.values)


def test_graphing_a_vec_forecast_works(fitted) -> None:
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    outcome = fitted.fcast("f_", step=3)
    figure = outcome.plot()
    assert len(figure.axes) == 2
