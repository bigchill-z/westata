"""``level(#)`` for the system estimators (``sureg`` / ``mvreg``).

Stata's ``level(#)`` changes ONLY the reported confidence interval: the point estimates, the
standard errors and every ``e()`` scalar stay put. MEASURED on StataNow 19.5 -- ``sureg`` with and
without ``level(99)`` returns bit-identical ``e(b)`` (0.5258839646, 0.9349601161, -0.3835399797,
1.9707477859) and identical standard errors.

Both spellings are accepted, matching the rest of the package and Stata's own ambiguity:
``level(99)`` is a percentage while ``0.99`` is a fraction, and reading 99 as a fraction would give
an absurd ``0.5 + 0.99/2 = 0.995`` interval.

The ``logit`` family already honoured ``level`` before this change; it is covered here as a
cross-check that the two system estimators follow the same convention.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _system_frame() -> pd.DataFrame:
    rng = np.random.default_rng(401)
    n = 300
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    e1 = rng.normal(size=n)
    e2 = 0.6 * e1 + 0.8 * rng.normal(size=n)
    return pd.DataFrame(
        {
            "y1": 1.0 + 0.5 * x1 + e1,
            "y2": 2.0 - 0.3 * x2 + e2,
            "x1": x1,
            "x2": x2,
        }
    )


def _multivariate_frame() -> pd.DataFrame:
    rng = np.random.default_rng(401)
    n = 300
    x1 = rng.normal(size=n)
    return pd.DataFrame(
        {
            "y1": 1.0 + 0.5 * x1 + rng.normal(size=n),
            "y2": 2.0 - 0.3 * x1 + 0.6 * rng.normal(size=n),
            "x1": x1,
            "x2": rng.normal(size=n),
        }
    )


def _sureg(level=None):
    model = ws.SeeminglyUnrelatedRegress.from_formula(
        ["y1 ~ x1", "y2 ~ x2"], _system_frame()
    )
    return model.fit() if level is None else model.fit(level=level)


def _mvreg(level=None):
    model = ws.MultivariateRegress.from_formula("y1 y2 = x1", _multivariate_frame())
    return model.fit() if level is None else model.fit(level=level)


def test_sureg_default_interval_is_the_95_percent_one() -> None:
    plain = np.asarray(_sureg().conf_int(), dtype=float)
    explicit = np.asarray(_sureg(0.95).conf_int(), dtype=float)
    np.testing.assert_allclose(plain, explicit, rtol=1e-12)


def test_sureg_level_widens_the_interval() -> None:
    narrow = np.asarray(_sureg(0.95).conf_int(), dtype=float)
    wide = np.asarray(_sureg(0.99).conf_int(), dtype=float)
    assert np.all(wide[:, 0] < narrow[:, 0])
    assert np.all(wide[:, 1] > narrow[:, 1])


@pytest.mark.parametrize("spelling", [0.99, 99])
def test_sureg_accepts_both_spellings(spelling) -> None:
    """99 means 99 PERCENT; reading it as a fraction would give an absurd interval."""

    by_fraction = np.asarray(_sureg(0.99).conf_int(), dtype=float)
    by_percent = np.asarray(_sureg(spelling).conf_int(), dtype=float)
    np.testing.assert_allclose(by_fraction, by_percent, rtol=1e-12)


def test_sureg_level_does_not_move_the_estimates() -> None:
    """A guard on the contract: level() is a REPORTING option, nothing else."""

    plain = _sureg()
    wide = _sureg(0.99)
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(wide.params, dtype=float),
        rtol=1e-14,
    )
    np.testing.assert_allclose(
        np.asarray(plain.cov_params(), dtype=float),
        np.asarray(wide.cov_params(), dtype=float),
        rtol=1e-14,
    )


def test_sureg_estimates_match_stata() -> None:
    """StataNow 19.5, `sureg (y1 x1) (y2 x2)` -- level() must not disturb these."""

    result = _sureg(0.99)
    np.testing.assert_allclose(
        np.asarray(result.params, dtype=float),
        [0.5258839646, 0.9349601161, -0.3835399797, 1.9707477859],
        rtol=1e-8,
    )


def test_mvreg_default_interval_is_the_95_percent_one() -> None:
    plain = np.asarray(_mvreg().conf_int(), dtype=float)
    explicit = np.asarray(_mvreg(0.95).conf_int(), dtype=float)
    np.testing.assert_allclose(plain, explicit, rtol=1e-12)


def test_mvreg_level_widens_the_interval() -> None:
    narrow = np.asarray(_mvreg(0.95).conf_int(), dtype=float)
    wide = np.asarray(_mvreg(0.99).conf_int(), dtype=float)
    assert np.all(wide[:, 0] < narrow[:, 0])
    assert np.all(wide[:, 1] > narrow[:, 1])


@pytest.mark.parametrize("spelling", [0.99, 99])
def test_mvreg_accepts_both_spellings(spelling) -> None:
    by_fraction = np.asarray(_mvreg(0.99).conf_int(), dtype=float)
    by_percent = np.asarray(_mvreg(spelling).conf_int(), dtype=float)
    np.testing.assert_allclose(by_fraction, by_percent, rtol=1e-12)


def test_mvreg_level_does_not_move_the_estimates() -> None:
    plain = _mvreg()
    wide = _mvreg(0.99)
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(wide.params, dtype=float),
        rtol=1e-14,
    )
    np.testing.assert_allclose(
        np.asarray(plain.cov_params(), dtype=float),
        np.asarray(wide.cov_params(), dtype=float),
        rtol=1e-14,
    )


def test_the_interval_width_scales_with_the_critical_value() -> None:
    """The sharpest structural check: width / quantile must be a CONSTANT (= 2 * se).

    This rules out three failure modes at once -- a hard-coded critical value gives a constant
    WIDTH instead of a constant RATIO, a mis-read quantile gives a non-constant ratio, and an
    interval that ignores level entirely gives the same width twice.
    """

    result = _sureg()
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    for level in (0.90, 0.95, 0.99):
        interval = np.asarray(_sureg(level).conf_int(), dtype=float)
        width = interval[:, 1] - interval[:, 0]
        np.testing.assert_allclose(width, 2.0 * errors * _critical(level), rtol=1e-9)


def _critical(level: float) -> float:
    from scipy import stats

    # `sureg` is chi2-based, so its interval uses the normal quantile.
    return float(stats.norm.ppf(0.5 + level / 2.0))


def test_logit_level_still_works() -> None:
    """The discrete family already honoured level(); it must keep doing so."""

    rng = np.random.default_rng(401)
    n = 300
    x1 = rng.normal(size=n)
    y = (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x1)))).astype(float)
    frame = pd.DataFrame({"y": y, "x1": x1})
    narrow = np.asarray(
        ws.Logit.from_formula("y ~ x1", frame).fit(level=0.95).conf_int(), dtype=float
    )
    wide = np.asarray(
        ws.Logit.from_formula("y ~ x1", frame).fit(level=0.99).conf_int(), dtype=float
    )
    assert np.all(wide[:, 0] < narrow[:, 0])
    assert np.all(wide[:, 1] > narrow[:, 1])
