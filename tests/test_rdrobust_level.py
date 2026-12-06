"""``rdrobust ..., level(#)``: the parameter existed and was never passed to the estimator.

``RDRobust.fit()`` used to take NO arguments while ``_rdrobust_impl`` already accepted ``level=`` and used it
to pick the critical value (``rdrobust.py`` ~561-575 documents that it replaced a hard-coded 1.95996...). So
``fit(level=0.99)`` was accepted by Python as an ordinary call -- the method simply had no such parameter, and
the earlier call path never reached the level logic.

MEASURED on StataNow 19.5 (600 rows, ``h(0.6 0.6)``)::

    tau -0.0571924028   (unchanged by level, as it must be)

    ci at level 95  [-0.2472859601, 0.1329011544]
    ci at level 99  [-0.3070176849, 0.1926328792]

Both intervals are now reproduced from ``tau -/+ z(level) * se`` with z = 1.9599639845 and 2.5758293035, so the
arithmetic is asserted independently of the estimator's internals.

THE STANDARD ERROR ITSELF IS STILL A SEPARATE, LARGER GAP: ours is 0.0969882910 against Stata's 0.1030431881, a
6.3% ratio whose variance form (1.129) is far from any degrees-of-freedom factor (those are all within 0.2%).
That is a different variance estimator, not a scaling slip, and it is recorded rather than guessed at -- see the
audit table's ``vce`` row. The tests below therefore assert the INTERVAL MECHANISM, which is what ``level``
controls, and do not pretend the width is right.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

import westata as ws

#: StataNow 19.5.
STATA_TAU = -0.0571924028
#: This package's standard error, which is a known-and-recorded gap.
OUR_SE = 0.0969882910


def _frame(seed: int = 7001) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 600
    x = rng.uniform(-1.5, 1.5, n)
    y = 0.5 + 1.2 * np.maximum(x, 0) + 0.3 * x + rng.normal(size=n) * 0.4
    return pd.DataFrame({"y": y, "x": x})


def _fit(level: float | None = None, **options):
    return ws.RDRobust.from_variables("y", "x", _frame(), bandwidth=0.6, **options).fit(level=level)


def test_fit_now_accepts_level() -> None:
    """THE REGRESSION: `fit` had no parameters at all, so the level never reached the interval."""

    result = _fit(0.99)
    assert np.isfinite(float(result.ci_lower))
    assert np.isfinite(float(result.ci_upper))


def test_level_moves_the_interval() -> None:
    """A guard: before the fix both levels produced identical bounds."""

    default = _fit()
    wider = _fit(0.99)
    assert float(wider.ci_lower) < float(default.ci_lower)
    assert float(wider.ci_upper) > float(default.ci_upper)


@pytest.mark.parametrize("level,z", [(0.95, 1.959963984540054), (0.99, 2.5758293035489004)])
def test_the_interval_is_tau_plus_minus_z_times_se(level: float, z: float) -> None:
    """The interval must be the textbook one at the requested level, computed here from `tau` and `se` so a
    change to the estimator's variance cannot mask an error in the level handling."""

    result = _fit(level)
    tau = float(result.tau)
    se = float(result.se)
    assert float(result.ci_lower) == pytest.approx(tau - z * se, rel=1e-12)
    assert float(result.ci_upper) == pytest.approx(tau + z * se, rel=1e-12)


def test_the_estimate_is_unaffected_by_level() -> None:
    """`level(#)` changes only the reported interval."""

    for level in (None, 0.9, 0.95, 0.99):
        assert float(_fit(level).tau) == pytest.approx(STATA_TAU, rel=1e-9)


def test_the_default_level_is_95_percent() -> None:
    default = _fit()
    explicit = _fit(0.95)
    assert float(default.ci_lower) == pytest.approx(float(explicit.ci_lower), rel=1e-12)
    assert float(default.ci_upper) == pytest.approx(float(explicit.ci_upper), rel=1e-12)


def test_the_standard_error_gap_is_closed() -> None:
    """THE GAP THIS TEST USED TO PIN IS CLOSED. Stata reports 0.1030431881 and so do we now.

    It used to assert se == 0.0969882910, our hc0 value, and call Stata's 0.1030431881 "materially
    different" -- a 6.2% gap recorded as an open problem in the variance ESTIMATOR.

    The variance estimator was never the problem. Stata's default is ce(nn 3), not hc0, so the two
    numbers were different ESTIMATORS. hc0 had been exact all along. With ce(nn k) implemented the
    default now agrees, and hc0 is still available and still exact.
    """

    default = _fit()
    assert float(default.se) == pytest.approx(0.1030431881, rel=1e-6)

    # the old value is still reachable and still exact -- it was never wrong, just not the default
    plug_in = _fit(vce="hc0")
    assert float(plug_in.se) == pytest.approx(OUR_SE, rel=1e-6)
    assert float(default.se) != pytest.approx(float(plug_in.se), rel=1e-6)


def test_level_accepts_a_percentage_as_well_as_a_fraction() -> None:
    """Stata spells the option ``level(99)``; this package accepts both 99 and 0.99."""

    fraction = _fit(0.99)
    percent = _fit(99)
    assert float(percent.ci_lower) == pytest.approx(float(fraction.ci_lower), rel=1e-12)
    assert float(percent.ci_upper) == pytest.approx(float(fraction.ci_upper), rel=1e-12)
