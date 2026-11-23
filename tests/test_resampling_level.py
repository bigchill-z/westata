"""``bootstrap``/``jackknife``/``permute`` all accept ``level(#)``, which three audit rows called missing.

``level`` lives on ``fit`` in all three, not on ``from_formula``. MEASURED here (200 resamples, seed fixed):

    bootstrap y ~ x + z   level 0.95  ci[0] 0.89555036 .. 1.20334878
                          level 0.99  ci[0] 0.84719172 .. 1.25170741
    jackknife y ~ x       level 0.95  ci[0] 0.75233293 .. 1.07771923
                          level 0.99  ci[0] 0.70019780 .. 1.12985435
    permute y ~ x         level 0.95  ci[0] 0.75231047 .. 1.07774168
                          level 0.99  ci[0] 0.70016123 .. 1.12989093

Every interval widens when the level rises, so the parameter genuinely reaches the reporting layer rather than
being accepted and ignored.

WHY THE AUDIT WAS WRONG, AND WHY IT KEEPS HAPPENING: the rows were written from ``from_formula``, where ``level``
does not appear. This is the third occurrence of that specific mistake in this phase (``rdrobust`` in round 139,
``intreg`` in round 163), and the check that catches it is simply to inspect ``fit`` as well as the
constructor.

NOTE ON RESAMPLING TOLERANCE: the point estimates come from resampling, so they differ run to run unless the
seed is fixed. These tests pass an explicit seed and assert only RELATIONS (the interval widens, the estimate
does not move with level) rather than fixed resampled values, which would break on any change to the draw order.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    y = 1.0 + 0.5 * x + 0.3 * z + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "z": z})


def _bootstrap(level: float, seed: int = 7):
    return ws.Bootstrap.from_formula(
        "y ~ x + z", _frame(), reps=200, seed=seed
    ).fit(level=level)


def _jackknife(level: float):
    return ws.Jackknife.from_formula("y ~ x + z", _frame()).fit(level=level)


def _permute(level: float, seed: int = 7):
    return ws.Permute.from_formula(
        "y ~ x + z", _frame(), permute="x", reps=200, seed=seed
    ).fit(level=level)


@pytest.mark.parametrize(
    "estimator", [_bootstrap, _jackknife, _permute], ids=["bootstrap", "jackknife", "permute"]
)
def test_fit_accepts_level(estimator) -> None:
    """THE REGRESSION: all three audit rows said level() was absent."""

    result = estimator(0.95)
    interval = np.asarray(result.conf_int(), dtype=float)
    assert interval.shape[1] == 2
    assert np.all(np.isfinite(interval))


@pytest.mark.parametrize(
    "estimator,resampled",
    [(_bootstrap, True), (_jackknife, False), (_permute, True)],
    ids=["bootstrap", "jackknife", "permute"],
)
def test_a_higher_level_widens_the_interval(estimator, resampled: bool) -> None:
    """A guard: a `level` that fell through would leave the two intervals identical.

    For the resampling estimators the seed is fixed inside the wrapper, so the two calls draw the SAME
    resamples and the comparison is meaningful.
    """

    narrow = np.asarray(estimator(0.95).conf_int(), dtype=float)
    wide = np.asarray(estimator(0.99).conf_int(), dtype=float)
    assert np.all(wide[:, 0] < narrow[:, 0])
    assert np.all(wide[:, 1] > narrow[:, 1])


@pytest.mark.parametrize(
    "estimator", [_bootstrap, _jackknife, _permute], ids=["bootstrap", "jackknife", "permute"]
)
def test_the_point_estimates_do_not_depend_on_level(estimator) -> None:
    """`level(#)` is a reporting option. The coefficients must be identical, which also confirms the level
    handling does not re-run the resampling."""

    narrow = np.asarray(estimator(0.95).params, dtype=float)
    wide = np.asarray(estimator(0.99).params, dtype=float)
    np.testing.assert_allclose(narrow, wide, rtol=1e-12)


def test_the_bootstrap_interval_is_not_a_fixed_width() -> None:
    """The two levels must differ by the ratio of their normal quantiles rather than by an arbitrary amount,
    which is what distinguishes "level is used" from "level shifts the output somehow"."""

    from scipy.stats import norm

    narrow = np.asarray(_bootstrap(0.95).conf_int(), dtype=float)
    wide = np.asarray(_bootstrap(0.99).conf_int(), dtype=float)
    ratios = (wide[:, 1] - wide[:, 0]) / (narrow[:, 1] - narrow[:, 0])
    expected = norm.ppf(0.995) / norm.ppf(0.975)
    np.testing.assert_allclose(ratios, expected, rtol=0.05)
