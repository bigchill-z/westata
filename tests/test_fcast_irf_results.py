"""Tests for _coefficient_blocks accepting a 1-D params vector (IrfResults's shape).

Two result types expose a fitted VAR with the SAME row order:

    VARResults.params   (k, neqs), rows = (const, L1.y1, L1.y2, ..., Lp.yk)   const FIRST
    IrfResults.params   FLAT, params[g*neqs + e], reshaped to (k, neqs)        const FIRST

Measured on `varbasic(frame, ['y1','y2'], lags=2)`: `coefficients` is (3, 2) with rows
(_cons, L2.y1, L2.y2), `params` is those 6 numbers, and `regressor_names` still ends with
'_cons' because that tuple follows the PRINTED table, not the coefficient rows.

The lag structure comes from IrfResults.lag_orders, not its `lags` attribute -- `lags` is 1 while
`lag_orders` is 2 on that fit, so the L2 row is the single lag block whose DISTANCE is 2.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.postestimation.var_fcast import _coefficient_blocks


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    rng = np.random.default_rng(4401)
    n = 120
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    for t in range(1, n):
        y1[t] = 0.6 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
        y2[t] = 0.3 * y1[t - 1] + 0.5 * y2[t - 1] + rng.normal()
    return pd.DataFrame({"y1": y1, "y2": y2})


class _Holder:
    """A minimal stand-in carrying just the attributes `_coefficient_blocks` reads."""

    def __init__(self, params, regressor_names):
        self.params = params
        self.regressor_names = regressor_names


def test_a_flat_params_vector_is_reshaped_regressor_major(frame) -> None:
    """IrfResults.params flattens C-order over (k, neqs), so reshaping recovers the design rows."""

    irf = ws.varbasic(frame, ["y1", "y2"], lags=2)
    assert np.asarray(irf.params).ndim == 1
    coefficients = np.asarray(irf.coefficients, dtype=float)
    assert np.allclose(np.asarray(irf.params).reshape(coefficients.shape), coefficients)


def test_the_irf_layout_places_the_constant_first_for_scalar_lags(frame) -> None:
    """The coefficient rows are (_cons, L2.y1, L2.y2), the same as VARResults.

    ``regressor_names`` ends with ``_cons`` because it follows the PRINTED
    table; the coefficient matrix puts the deterministic term FIRST.  An earlier
    version of this test asserted the constant LAST and then built its expected
    values from the same wrong row, which is how the reader and the test agreed
    with each other and neither agreed with Stata.
    """

    irf = ws.varbasic(frame, ["y1", "y2"], lags=2)
    coefficients = np.asarray(irf.coefficients, dtype=float)
    blocks, intercept = _coefficient_blocks(irf, 2, 1)
    assert np.allclose(intercept, coefficients[0, :])
    assert np.allclose(blocks[0], coefficients[1:, :].T)


def test_the_varresults_layout_keeps_the_constant_first(frame) -> None:
    fitted = ws.VAR(frame, lags=2).fit()
    params = np.asarray(fitted.params, dtype=float)
    blocks, intercept = _coefficient_blocks(fitted, 2, 2)
    assert np.allclose(intercept, params[0, :])
    assert np.allclose(blocks[0][0, 0], params[1, 0])
    assert np.allclose(blocks[1][0, 0], params[3, 0])


def test_both_shapes_agree_on_the_same_numbers(frame) -> None:
    """A flat vector of a known 2-D array must decode to the same blocks as the 2-D form."""

    fitted = ws.VAR(frame, lags=2).fit()
    params = np.asarray(fitted.params, dtype=float)
    names = ("L1.y1", "L1.y2", "L2.y1", "L2.y2", "_cons")

    two_d = _coefficient_blocks(_Holder(params, names), 2, 2)
    flat = _coefficient_blocks(_Holder(params.ravel(), names), 2, 2)

    assert np.allclose(two_d[0][0], flat[0][0])
    assert np.allclose(two_d[0][1], flat[0][1])
    assert np.allclose(two_d[1], flat[1])


def test_a_flat_vector_that_does_not_divide_by_neqs_is_refused() -> None:
    """Silently reshaping a mismatched length would mis-slice every coefficient after the gap."""

    from westata.errors import ConsistencyError

    with pytest.raises(ConsistencyError, match="not a multiple"):
        _coefficient_blocks(_Holder(np.zeros(7), ("a", "b", "_cons")), 2, 1)


def test_the_irf_result_carries_the_lag_count_in_lag_orders(frame) -> None:
    """`lags` and `lag_orders` disagree on a varbasic fit, so the lag block count must come from
    lag_orders -- reading `lags` would take one block where the coefficients have two."""

    irf = ws.varbasic(frame, ["y1", "y2"], lags=2)
    assert int(irf.lags) == 1
    assert int(irf.lag_orders) == 2

# ---------------------------------------------------------------- fcast on IrfResults


def test_irf_results_carry_the_full_series(frame) -> None:
    """fcast seeds from the observed values, so IrfResults must keep them, not just the design."""

    irf = ws.varbasic(frame, ["y1", "y2"], lags=2)
    assert np.asarray(irf.endog).shape == frame.shape


def test_irf_results_expose_sigma_under_both_names(frame) -> None:
    """`VARResults` calls the residual covariance `sigma_u`, `IrfResults` stores it as `sigma`."""

    irf = ws.varbasic(frame, ["y1", "y2"], lags=2)
    assert np.allclose(np.asarray(irf.sigma_u), np.asarray(irf.sigma))


def test_irf_results_provide_cov_params(frame) -> None:
    """fcast's parameter term needs the coefficient covariance; it is Sigma (x) (X'X)^-1 here."""

    irf = ws.varbasic(frame, ["y1", "y2"], lags=2)
    covariance = np.asarray(irf.cov_params())
    rows = np.asarray(irf.design).shape[1]
    neqs = len(irf.names)
    assert covariance.shape == (rows * neqs, rows * neqs)


def test_fcast_runs_to_completion_on_irf_results(frame) -> None:
    from westata.postestimation.var_fcast import fcast_compute

    irf = ws.varbasic(frame, ["y1", "y2"], lags=2)
    outcome = fcast_compute(irf, "f_", steps=3)
    assert outcome.values.shape == (3, 2)
    assert np.all(np.isfinite(outcome.values))
    assert np.all(np.isfinite(outcome.standard_errors))


def test_the_irf_seed_uses_the_lag_distance_not_consecutive_rows(frame) -> None:
    """THE BUG THIS FIXED: `varbasic(..., lags=2)` is `y_t = c + A y_{t-2}`, so the seed is y_{n-2}.

    Reading the last `lags` (= 1) consecutive rows gives y_{n-1} and a forecast that looks plausible while
    being wrong. Measured before the fix: the forecast matched the y_{n-1} formula ([.21905, .01894])
    instead of the y_{n-2} one ([.00219, -.08565]).
    """

    from westata.postestimation.var_fcast import fcast_compute

    irf = ws.varbasic(frame, ["y1", "y2"], lags=2)
    coefficients = np.asarray(irf.coefficients, dtype=float)
    series = np.asarray(irf.endog, dtype=float)
    # rows are (_cons, L2.y1, L2.y2): the lag block is rows 1: and its matrix
    # is (response, variable) = coefficients[1:, :].
    constant = coefficients[0, :]
    matrix = coefficients[1:, :].T
    hand_lag2 = constant + matrix @ series[-2, :]
    hand_lag1 = constant + matrix @ series[-1, :]

    ours = fcast_compute(irf, "f_", steps=1, nose=True).values[0]
    assert np.allclose(ours, hand_lag2), "must seed from y_(n-2) for a lag-2 block"
    assert not np.allclose(ours, hand_lag1), "y_(n-1) is the wrong seed here"


def test_an_ordinary_var_still_seeds_with_consecutive_lags(frame) -> None:
    """VAR(2) has blocks at 1 and 2, so the two readings coincide and nothing may change."""

    from westata.postestimation.var_fcast import fcast_compute

    fitted = ws.VAR(frame, lags=2).fit()
    outcome = fcast_compute(fitted, "f_", steps=1, nose=True)
    assert np.allclose(outcome.values[0], [0.817802, 0.30476473], atol=1e-5)
