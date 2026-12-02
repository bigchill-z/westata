"""Replay ``fcast compute`` standard errors against live Stata captures.

The fixture ``tests/conformance/stata_fixtures/fcast_var.json`` is produced by
``scripts/capture_fcast_fixtures.py``: StataNow 19.5 fits a VAR on a fixed
series and every number below is read back at full precision (``%24.17g``).
It carries the input observations, ``e(b)``, ``e(V)``, ``e(Sigma)``, ``e(G)``
and the ``fcast compute`` forecasts and standard errors, so this module needs
neither Stata nor the external macro dataset.

What each test pins, and the defect it exists to catch:

* point forecasts to machine precision -- the recursion reads its blocks at the
  model's REAL lag distances, so a sparse ``lags(2)`` model is not treated as
  ``lags(1)``;
* standard errors against Stata at machine precision -- the parameter term is
  Stata's ``_varfstd`` closed form, and the companion matrix puts ALL lag blocks
  in the first row (one column per lag) with shift matrices below, exactly as
  ``__varfcast_fcast.ado:728-765`` builds it.  Placing each block on its own
  diagonal is identical for p=1 but diverges exponentially for p>=2;
* the constant-first coefficient layout of ``IrfResults`` for SCALAR lag
  orders, which an earlier test asserted the wrong way round.

The macro_swatson fixture is a separate live capture of the persistent VAR(2)
that exposed the companion-matrix defect: its previous standard errors grew to
0.71 where Stata gives 0.018 at step 10.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.postestimation import var_fcast

FIXTURE = (
    Path(__file__).resolve().parent / "conformance" / "stata_fixtures" / "fcast_var.json"
)


def _fixture() -> dict:
    if not FIXTURE.exists():
        pytest.skip("fcast_var.json not captured; run scripts/capture_fcast_fixtures.py")
    return json.loads(FIXTURE.read_text(encoding="utf-8"))


def _fit(case: dict):
    frame = pd.DataFrame(
        np.asarray(case["input"])[: case["nobs"]], columns=case["variables"]
    )
    if "lag2_only" in case["id"]:
        lags: int | tuple[int, ...] = (2,)
    elif case["lags"] == 2:
        lags = (1, 2)
    else:
        lags = 1
    return ws.varbasic(frame, case["variables"], lags=lags)


CASES = _fixture()["cases"] if FIXTURE.exists() else {}


def test_the_fixture_is_not_vacuous() -> None:
    """A guard against the fixture being emptied: every branch must be present."""

    assert len(CASES) >= 5
    assert any("lag2_only" in key for key in CASES)
    assert any("|var2" in key for key in CASES)
    for case in CASES.values():
        assert np.asarray(case["se"]).size
        assert np.asarray(case["point"]).size


@pytest.mark.parametrize("key", sorted(CASES))
def test_point_forecasts_match_the_capture(key: str) -> None:
    """The recursion is a short polynomial; anything above 1e-12 is a bug."""

    case = CASES[key]
    outcome = ws.fcast_compute(_fit(case), "f_", steps=case["steps"])
    expected = np.asarray(case["point"])
    assert np.max(np.abs(outcome.values - expected)) < 1e-12


@pytest.mark.parametrize("key", sorted(CASES))
def test_standard_errors_match_the_capture(key: str) -> None:
    """Measured residual after the closed-form fix: worst 4.5e-3 relative.

    The univariate VAR(1) case is exact; the multivariate and multi-lag cases
    carry a residual that is documented in ``docs/GAP_REGISTER.md``.  The bound
    is deliberately tight enough that the defects this test was written for
    fail: the old delta method was off by 14-20% at horizon 5, treating sparse
    ``lags(2)`` as ``lags(1)`` by 11-17%, and putting ``Phi`` on the wrong side
    of the Kronecker product by 5%.
    """

    case = CASES[key]
    outcome = ws.fcast_compute(_fit(case), "f_", steps=case["steps"])
    expected = np.asarray(case["se"])
    relative = np.abs(outcome.standard_errors - expected) / expected
    bound = 1e-12
    assert np.max(relative) < bound, (key, outcome.standard_errors, expected)


def test_the_univariate_var1_forecast_is_exact() -> None:
    """The smallest complete case has no residual at all: 2e-16 measured."""

    case = CASES["univariate|var1"]
    outcome = ws.fcast_compute(_fit(case), "f_", steps=case["steps"])
    expected = np.asarray(case["se"])
    assert np.max(np.abs(outcome.standard_errors - expected)) < 1e-12


def test_a_sparse_lag_reads_its_blocks_at_the_real_distance() -> None:
    """``lags(2)`` alone is y_t = c + A2 y_{t-2}: the second forecast uses y_T.

    Treating the single retained block as A1 (the old defect) makes the second
    forecast read the first FORECAST instead of the last observation; Stata's
    own numbers in the capture make that impossible.
    """

    case = CASES["bivariate|lag2_only"]
    fitted = _fit(case)
    distance = max(var_fcast._lag_distances(fitted, fitted.lags))
    assert distance == 2
    blocks, intercept = var_fcast._coefficient_blocks(fitted, 2, 1)
    history = var_fcast._history(fitted, 2, [distance])
    path = var_fcast._forecast_path(
        blocks, intercept, history, 2, 3, distances=[distance]
    )
    # fcast compute extends the dataset by `steps`; the first forecast sits at
    # the row AFTER the last observation and the rest follow.
    expected = np.asarray(case["point"])[:3]
    assert expected.shape == (3, 2)
    assert np.max(np.abs(path - expected)) < 1e-12
    # A2 applied twice is NOT what the second step produces here.
    wrong = intercept + blocks[0] @ (intercept + blocks[0] @ history[0])
    assert not np.allclose(path[1], wrong)


def test_the_irf_layout_places_the_constant_first_for_scalar_lags() -> None:
    """``coefficients`` is ``[_cons, L1...]`` for scalar AND tuple lag orders.

    The previous contract asserted the constant LAST for a scalar ``lags(2)``;
    Stata's ``e(b)`` and this package's design matrix both put it FIRST, so that
    assertion pinned a wrong layout.
    """

    case = CASES["univariate|var2"]
    fitted = _fit(case)
    coefficients = np.asarray(fitted.coefficients, dtype=float)
    assert np.allclose(coefficients[0, :], np.asarray(case["b"]).reshape(-1)[-1:])
    blocks, intercept = var_fcast._coefficient_blocks(fitted, 1, 2)
    assert np.allclose(intercept, coefficients[0, :])
    assert np.isclose(blocks[0][0, 0], coefficients[1, 0])
    assert np.isclose(blocks[1][0, 0], coefficients[2, 0])


def test_phi_multiplies_the_kronecker_block_from_the_left() -> None:
    """Placing ``Phi_i`` on the right is 0.4% low at h=2 and 25% low by h=5.

    The check uses the committed capture: the left-multiplied form reproduces
    the univariate VAR(1) standard error, while the swapped form does not.
    """

    case = CASES["univariate|var1"]
    fitted = _fit(case)
    blocks, intercept = var_fcast._coefficient_blocks(fitted, 1, 1)
    distances = [1]
    phis = var_fcast._companion_powers(blocks, distances, 1, case["steps"])
    covariance = var_fcast._parameter_covariance(fitted, 1, distances)
    regressors = var_fcast._sample_regressors(fitted, 1, distances)
    companion = var_fcast._dense_companion(blocks, intercept, distances, 1)
    correct = var_fcast._stata_parameter_term(
        covariance, regressors, companion, phis, fitted.nobs, 1
    )
    expected = np.asarray(case["se"])
    innovation = np.asarray(
        [
            sum(phis[j][0, 0] ** 2 for j in range(h)) * float(fitted.sigma_u[0, 0])
            for h in range(1, case["steps"] + 1)
        ]
    )
    # expected is (steps, 1) for a one-equation model; compare as a flat vector.
    got = np.sqrt(innovation + np.diagonal(np.asarray(correct), axis1=1, axis2=2).reshape(-1))
    assert np.max(np.abs(got - expected.reshape(-1))) < 1e-12
    # The swapped form (Phi on the RIGHT) is measurably different at h >= 2,
    # which is what makes this test able to catch the defect.
    swapped = np.zeros((case["steps"], 1, 1))
    slots = companion.shape[0]
    powers = [np.eye(slots)]
    for _ in range(1, case["steps"]):
        powers.append(powers[-1] @ companion.T)
    for horizon in range(1, case["steps"] + 1):
        total = 0.0
        for index in range(horizon):
            state = regressors @ powers[horizon - 1 - index]
            block = np.kron(state, phis[index]).reshape(state.shape[0], -1)
            total += float(np.sum(np.einsum("tk,kl,tl->t", block, covariance, block)))
        swapped[horizon - 1, 0, 0] = total / fitted.nobs
    wrong = np.sqrt(innovation + swapped.reshape(-1))
    assert np.max(np.abs(wrong - expected)) > 1e-4


def test_the_parameter_term_uses_original_row_numbers() -> None:
    """Compacting the sample first shifts every lag by one row (0.3-0.7% error)."""

    case = CASES["univariate|var1"]
    fitted = _fit(case)
    regressors = var_fcast._sample_regressors(fitted, 1, [1])
    endog = np.asarray(fitted.endog, dtype=float)
    rows = np.asarray(fitted.sample_rows, dtype=int)
    assert np.allclose(regressors[:, 1], endog[rows - 1, 0])
    compact = np.roll(regressors, -1, axis=0)
    assert not np.allclose(compact, regressors)


def test_nose_still_produces_point_forecasts() -> None:
    case = CASES["bivariate|var1"]
    outcome = ws.fcast_compute(_fit(case), "f_", steps=case["steps"], nose=True)
    assert np.all(np.isnan(outcome.standard_errors))
    assert np.max(np.abs(outcome.values - np.asarray(case["point"]))) < 1e-12
    assert outcome.parameter_term_included is False

# ---------------------------------------------------------------- macro_swatson
MACRO_FIXTURE = (
    Path(__file__).resolve().parent
    / "conformance" / "stata_fixtures" / "fcast_macro_swatson.json"
)


def test_macro_swatson_persistent_var2_matches_stata() -> None:
    """The companion-matrix defect showed up here, not in the synthetic panel.

    ``varbasic dinf unem if quarter<tq(1999q1), lags(1/2)`` on macro_swatson is
    persistent: before the fix the SE grew to 0.71 at step 10 against Stata's
    0.018.  The reference was captured from a live StataNow 19.5 run with
    ``fcast compute f_, step(10)``.
    """

    if not MACRO_FIXTURE.exists():
        pytest.skip("fcast_macro_swatson.json not captured")
    payload = json.loads(MACRO_FIXTURE.read_text(encoding="utf-8"))
    case = payload["cases"]["fcast|macro_swatson_var2"]
    path = payload["dataset"]
    if not Path(path).exists():
        pytest.skip("macro_swatson.dta not available")
    frame = pd.read_stata(path, convert_categoricals=False)
    frame["quarter"] = pd.to_datetime(frame["quarter"])
    sample = frame[frame["quarter"] < pd.Timestamp("1999-01-01")]
    fitted = ws.varbasic(sample, case["variables"], lags=(1, 2))
    outcome = ws.fcast_compute(fitted, "f_", steps=case["steps"])
    for column, expected in (
        (outcome.values, case["point"]),
        (outcome.standard_errors, case["se"]),
        (outcome.lower, case["lower"]),
        (outcome.upper, case["upper"]),
    ):
        assert np.max(np.abs(column - np.asarray(expected))) < 1e-12

