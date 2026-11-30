"""Tests for _coefficient_blocks accepting a 1-D params vector (IrfResults's shape).

Two result types expose a fitted VAR and they disagree on the layout of `params`:

    VARResults.params   (k, neqs), rows = (const, L1.y1, L1.y2, ..., Lp.yk)   const FIRST
    IrfResults.params   FLAT, params[g*neqs + e], reshaped to (k, neqs)        const LAST

Measured on `varbasic(frame, ['y1','y2'], lags=2)`: `coefficients` is (3, 2) with rows
(L2.y1, L2.y2, _cons), `params` is those 6 numbers, and `regressor_names` ends with '_cons'.

The lag structure also comes from IrfResults.lag_orders, not its `lags` attribute -- `lags` is 1 while
`lag_orders` is 2 on that fit, so the L2 rows are the single lag block.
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


def test_the_irf_layout_places_the_constant_last(frame) -> None:
    irf = ws.varbasic(frame, ["y1", "y2"], lags=2)
    coefficients = np.asarray(irf.coefficients, dtype=float)
    blocks, intercept = _coefficient_blocks(irf, 2, 1)
    # rows are (L2.y1, L2.y2, _cons): the two lag rows feed A1, the last row is the constant
    assert np.allclose(blocks[0][0, 0], coefficients[0, 0])
    assert np.allclose(blocks[0][0, 1], coefficients[1, 0])
    assert np.allclose(blocks[0][1, 0], coefficients[0, 1])
    assert np.allclose(blocks[0][1, 1], coefficients[1, 1])
    assert np.allclose(intercept, coefficients[2, :])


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
