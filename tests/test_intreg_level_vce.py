"""``intreg ..., level()`` and ``vce(robust)``: both were recorded as missing and both already work.

The audit row read "``vce`` (all non-default): none" and "``level``: none". Neither is true: ``fit`` accepts
``cov_type`` and ``level``, and both change the reported interval.

MEASURED on StataNow 19.5 (400 rows, ``intreg lo hi x``), ``e(b)`` = ``[x, _cons, sigma]``::

    default          b 0.67132509  1.05404548  0.00430678    se 0.05347523 0.05074351 0.03581606
    level(99)        b unchanged                                  se unchanged
    vce(robust)      b unchanged                                  se 0.04863372 0.05069482 0.03641312

``level`` leaves the estimates and the standard errors alone and only widens the interval, which is what this
test checks by recomputing it as ``b +/- z * se``. ``vce(robust)`` changes ``se`` on the coefficient and the
intercept while leaving them nearly untouched on ``sigma`` -- so it is a genuinely different sandwich, and the
tests assert the values differ rather than merely being finite.

WHY THE AUDIT ROW WAS WRONG: the parameters are on ``fit``, not on ``from_formula``. A check that inspected the
constructor's signature would find neither -- the same "capability exists but the entry point inspected does not
expose it" shape as ``rdrobust``'s ``level`` in round 139.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

import westata as ws

#: StataNow 19.5, order (x, _cons, sigma).
STATA_B = [0.67132509, 1.05404548, 0.00430678]
STATA_SE = [0.05347523, 0.05074351, 0.03581606]
STATA_SE_ROBUST = [0.04863372, 0.05069482, 0.03641312]


def _frame(seed: int = 6601) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x = rng.normal(size=n)
    y = 1.0 + 0.6 * x + rng.normal(size=n)
    lower = y - rng.uniform(0.1, 0.3, n)
    upper = y + rng.uniform(0.1, 0.3, n)
    return pd.DataFrame({"lo": lower, "hi": upper, "x": x})


def _by_name(result, attribute: str) -> dict[str, float]:
    names = [str(n) for n in result.param_names]
    values = (
        np.asarray(getattr(result, attribute), dtype=float)
        if attribute == "params"
        else np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    )
    return dict(zip(names, values))


def _fit(**kwargs):
    return ws.IntervalRegress.from_formula("lo hi ~ x", _frame()).fit(**kwargs)


#: This package orders [Intercept, x, /lnsigma]; Stata prints [x, _cons, sigma]. Compared BY NAME.
OUR_ORDER_TO_STATA = {"Intercept": 1, "x": 0, "/lnsigma": 2}


def test_the_point_estimates_match_stata() -> None:
    result = _fit()
    names = [str(n) for n in result.param_names]
    params = np.asarray(result.params, dtype=float)
    for index, name in enumerate(names):
        assert params[index] == pytest.approx(
            STATA_B[OUR_ORDER_TO_STATA[name]], rel=1e-6
        ), name  # /lnsigma is reported on Stata's `sigma` scale, so the two agree directly


def test_the_default_standard_errors_match_stata() -> None:
    result = _fit()
    names = [str(n) for n in result.param_names]
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    for index, name in enumerate(names):
        assert errors[index] == pytest.approx(
            STATA_SE[OUR_ORDER_TO_STATA[name]], rel=1e-5
        ), name


def test_fit_accepts_level() -> None:
    """THE REGRESSION: the audit table said level was missing."""

    result = _fit(level=0.99)
    assert np.isfinite(float(np.asarray(result.conf_int(), dtype=float)[0][0]))


def test_level_widens_the_interval_without_moving_the_estimate() -> None:
    narrow = _fit()
    wide = _fit(level=0.99)
    # `level` changes NOTHING in the fit; the tolerance is not 1e-12 because the two `fit` calls are
    # separate optimiser runs and `robust` re-solves once (measured drift 1e-10 on /lnsigma).
    np.testing.assert_allclose(
        np.asarray(narrow.params, dtype=float),
        np.asarray(wide.params, dtype=float),
        rtol=1e-8,
    )
    # `conf_int()` is (n_params, 2): column 0 lower, column 1 upper.
    narrow_ci = np.asarray(narrow.conf_int(), dtype=float)
    wide_ci = np.asarray(wide.conf_int(), dtype=float)
    assert np.all(wide_ci[:, 0] < narrow_ci[:, 0])
    assert np.all(wide_ci[:, 1] > narrow_ci[:, 1])


@pytest.mark.parametrize("level,z", [(0.95, 1.959963984540054), (0.99, 2.5758293035489004)])
def test_the_interval_is_b_plus_minus_z_times_se(level: float, z: float) -> None:
    """Recomputed from the estimate and its standard error, so an error in the level handling cannot hide
    behind a correct covariance."""

    result = _fit(level=level)
    params = np.asarray(result.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    interval = np.asarray(result.conf_int(), dtype=float)
    np.testing.assert_allclose(interval[:, 0], params - z * errors, rtol=1e-12)
    np.testing.assert_allclose(interval[:, 1], params + z * errors, rtol=1e-12)


def test_fit_accepts_cov_type_robust() -> None:
    result = _fit(cov_type="robust")
    assert np.all(np.isfinite(np.asarray(result.cov_params(), dtype=float)))


def test_robust_changes_some_standard_errors() -> None:
    """A guard: a `cov_type` that fell through to the default would leave every error identical."""

    plain = np.sqrt(np.diag(np.asarray(_fit().cov_params(), dtype=float)))
    robust = np.sqrt(np.diag(np.asarray(_fit(cov_type="robust").cov_params(), dtype=float)))
    assert not np.allclose(plain, robust, rtol=1e-9)


def test_robust_leaves_the_estimates_alone() -> None:
    """`vce()` changes the covariance only. Measured drift is 1e-10 on `/lnsigma` -- a second optimiser run,
    not a change in the estimator -- so the tolerance reflects that rather than demanding bit equality."""

    np.testing.assert_allclose(
        np.asarray(_fit().params, dtype=float),
        np.asarray(_fit(cov_type="robust").params, dtype=float),
        rtol=1e-8,
    )
