"""Tests for Stata's ``fcast`` -- dynamic forecasts after ``var``.

The reference values were captured from StataNow 19.5 in this session:

    set seed 20261129 is NOT used here; the series is built with numpy (seed 4401) and pushed
    into Stata verbatim, so both sides see identical numbers.

    quietly var y1 y2, lags(1/2)
    quietly fcast compute f_, step(4)

WHAT THE TESTS PIN DOWN, and why each one matters:

* the point forecasts to MACHINE PRECISION -- measured 5.6e-16, so a regression in the
  recursion would show immediately;
* the standard errors to 1% -- they carry a measured residual because Stata computes the
  parameter-uncertainty term in its compiled ``_varfstd``;
* the VARIABLE NAMES -- Stata writes ``_se``/``_lb``/``_ub``, and an earlier reading of the
  help file guessed ``_lo``/``_hi``; the test is what stops that error coming back.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    """The series both sides saw: numpy seed 4401, pushed into Stata verbatim."""

    rng = np.random.default_rng(4401)
    n = 120
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    for t in range(1, n):
        y1[t] = 0.6 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
        y2[t] = 0.3 * y1[t - 1] + 0.5 * y2[t - 1] + rng.normal()
    return pd.DataFrame({"y1": y1, "y2": y2})


@pytest.fixture(scope="module")
def fitted(frame: pd.DataFrame):
    return ws.VAR(frame, lags=2).fit()


# Captured from `fcast compute f_, step(4)` on the fixture above.
STATA_POINT = np.array([
    [0.817802454310, 0.304763820609],
    [0.677592823121, 0.418082566945],
    [0.576146352405, 0.355605174364],
    [0.504129906286, 0.274902896120],
])
STATA_SE = np.array([
    [0.931285914785, 1.045406941741],
    [1.054637744593, 1.225900691438],
    [1.138315193773, 1.286717175607],
    [1.188660787985, 1.317734499775],
])


def test_the_point_forecasts_are_exact(fitted) -> None:
    """The recursion is a short polynomial; anything above machine precision is a bug."""

    outcome = fitted.fcast("f_", step=4)
    assert np.max(np.abs(outcome.values - STATA_POINT)) < 1e-12


def test_the_standard_errors_are_within_the_measured_residual(fitted) -> None:
    """MEASURED 0.78% at the worst step.

    Stata's parameter-uncertainty term comes from `_varfstd`, which `which _varfstd` reports
    as a BUILT-IN: it is compiled into Stata, so this package substitutes the delta method
    over `stata_cov_params` and lands within 1%. The bound is deliberately loose enough to
    accommodate the residual and tight enough that dropping the parameter term (which makes
    the error ~2%) would fail.
    """

    outcome = fitted.fcast("f_", step=4)
    relative = np.abs(outcome.standard_errors - STATA_SE) / STATA_SE
    assert np.max(relative) < 0.01


def test_the_parameters_precision_buys_nothing_beyond_the_residual(fitted) -> None:
    """A guard against "close enough" drifting: the typical error is well under the bound."""

    outcome = fitted.fcast("f_", step=4)
    relative = np.abs(outcome.standard_errors - STATA_SE) / STATA_SE
    assert np.median(relative) < 0.005


def test_the_variable_names_are_statas_own(fitted) -> None:
    """``_se``/``_lb``/``_ub`` -- NOT ``_lo``/``_hi``.

    ``fcast compute`` writes four variables per endogenous variable; the help file states the
    suffixes, and running it confirms them. An earlier reading guessed ``_lo``/``_hi``.
    """

    outcome = fitted.fcast("f_", step=4)
    assert list(outcome.to_frame().columns) == [
        "f_y1", "f_y1_se", "f_y1_lb", "f_y1_ub",
        "f_y2", "f_y2_se", "f_y2_lb", "f_y2_ub",
    ]


def test_the_bounds_use_the_normal_quantile(fitted) -> None:
    """``lb/ub = forecast -/+ invnormal(0.975) * se``, from ``__varfcast_fcast.ado:966-969``."""

    from scipy.stats import norm

    outcome = fitted.fcast("f_", step=4)
    quantile = norm.ppf(0.975)
    assert np.allclose(outcome.lower, outcome.values - quantile * outcome.standard_errors)
    assert np.allclose(outcome.upper, outcome.values + quantile * outcome.standard_errors)


def test_a_level_changes_only_the_bounds(fitted) -> None:
    outcome_95 = fitted.fcast("f_", step=2, level=0.95)
    outcome_99 = fitted.fcast("f_", step=2, level=0.99)
    assert np.allclose(outcome_95.values, outcome_99.values)
    assert np.allclose(outcome_95.standard_errors, outcome_99.standard_errors)
    assert np.all(outcome_99.upper > outcome_95.upper)


def test_nose_skips_the_inference(fitted) -> None:
    """Stata's ``nose`` exists because the standard errors are the expensive part."""

    outcome = fitted.fcast("f_", step=3, nose=True)
    assert np.all(np.isnan(outcome.standard_errors))
    assert np.all(np.isnan(outcome.lower))
    assert not np.any(np.isnan(outcome.values))


def test_step_can_be_one_and_is_the_default(fitted) -> None:
    one = fitted.fcast("f_")
    assert one.values.shape == (1, 2)
    assert np.allclose(one.values[0], STATA_POINT[0])


def test_a_zero_step_is_refused(fitted) -> None:
    from westata.errors import ConsistencyError

    with pytest.raises(ConsistencyError, match="step must be positive"):
        fitted.fcast("f_", step=0)


def test_differences_is_refused_for_var(fitted) -> None:
    """``differences`` is a ``vec`` option; ``fcast compute`` refuses it after ``var``."""

    from westata.errors import UnsupportedError
    from westata.postestimation.var_fcast import fcast_compute

    with pytest.raises(UnsupportedError, match="only after `vec`"):
        fcast_compute(fitted, "f_", differences=True)


def test_the_companion_blocks_follow_statas_parameter_order(fitted) -> None:
    """Stata orders each equation ``L1.y1, L2.y1, L1.y2, L2.y2, _cons``.

    Using statsmodels' order instead scattered the standard-error error between 0.4 and 1.4,
    which is what identified this as the problem. The test asserts the decoded blocks
    reproduce the point forecasts, which they cannot do under the wrong order.
    """

    from westata.postestimation.var_fcast import _coefficient_blocks, _forecast_path, _history

    blocks, intercept = _coefficient_blocks(fitted, 2, 2)
    history = _history(fitted, 2, 2)
    path = _forecast_path(blocks, intercept, history, 2, 4)
    assert np.max(np.abs(path - STATA_POINT)) < 1e-12
