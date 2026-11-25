"""Harris-Tzavalis panel unit-root test: the first of the four missing ``xtunitroot`` sub-tests.

Audit 6.11 recorded that FOUR of Stata's six panel unit-root tests are missing outright -- ``ht``, ``breitung``,
``fisher``, ``hadri`` -- with only ``ips`` and ``llc`` covered.

MEASURED on StataNow 19.5 (20 panels x 12 periods, a random-walk DGP), ``xtunitroot ht y``:

    rho   0.7716      z   0.0453      p-value   0.5181

Ours: rho .771611, z .045294, p .518064.

TWO DETAILS IN THE SOURCE THAT CHANGE THE ANSWER, both found by comparing numbers rather than reading:

1. ``_xturht.ado`` DEMEANS ``dv`` AND ``lagdv`` SEPARATELY (lines 114-121). Demeaning the level and then lagging
   the demeaned series makes the lag's own mean automatically zero -- a different estimator. It put rho at
   .750780, 2.7% from Stata's .7716.

2. ``useT`` IS THE PANEL LENGTH, NOT THE POST-LAG OBSERVATION COUNT. Solved from the measurement: rho .771611 with
   T = 12 gives z .045290 against Stata's .0453, while T = 11 and T = 13 give .380918 and -.288114. `altt` is what
   shortens the count, not the lag itself.

The second could not be inferred by reading -- the formulas are all functions of ``useT`` and the choice of what to
pass is a convention -- so it was solved by trying the candidates against a measured z. That is the pattern this
project has used before for parameterisations that look arbitrary in the source.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.xtunitroot_ht import harris_tzavalis

STATA = {"rho": 0.7716, "z": 0.0453, "p": 0.5181}


def _frame(seed: int = 4401, units: int = 20, periods: int = 12) -> pd.DataFrame:
    """A random-walk panel: the unit-root null the test is built to fail to reject."""

    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(units):
        level = rng.normal()
        for period in range(1, periods + 1):
            level = level + rng.normal()
            rows.append((unit + 1, period, level))
    return pd.DataFrame(rows, columns=["id", "t", "y"])


def test_the_module_is_exported() -> None:
    """The four missing sub-tests are unreachable if the function is not on the package."""

    assert hasattr(ws, "harris_tzavalis")


def test_the_pooled_coefficient_matches_stata() -> None:
    """THE CHECK THAT CAUGHT THE DEMEANING ERROR: demeaning the level and lagging it instead of demeaning both
    separately gave .750780 here."""

    assert harris_tzavalis(_frame(), "y", "id", "t").coefficient == pytest.approx(STATA["rho"], abs=5e-4)


def test_the_statistic_matches_stata() -> None:
    """THE CHECK THAT FIXED `useT`: the formulas are identical either way, only the period count differs, and
    passing T-1 moved z from .0453 to .3809."""

    assert harris_tzavalis(_frame(), "y", "id", "t").statistic == pytest.approx(STATA["z"], abs=5e-4)


def test_the_pvalue_matches_stata() -> None:
    assert harris_tzavalis(_frame(), "y", "id", "t").pvalue == pytest.approx(STATA["p"], abs=5e-4)


def test_the_result_reports_the_counts_stata_stores() -> None:
    """`e(N)` is panels x periods ("sic" in the source), not the number of rows regressed."""

    result = harris_tzavalis(_frame(), "y", "id", "t")
    payload = result.as_dict()
    assert payload["N_g"] == 20
    assert payload["N_t"] == 12
    assert payload["N"] == 240


def test_the_three_specifications_give_different_nulls() -> None:
    """`noconstant`, the default, and `trend` are three different null distributions. Returning the same
    statistic for all three would mean the specification is not reaching the formulas."""

    frame = _frame()
    plain = harris_tzavalis(frame, "y", "id", "t")
    no_constant = harris_tzavalis(frame, "y", "id", "t", constant=False)
    trend = harris_tzavalis(frame, "y", "id", "t", trend=True)
    assert plain.null_mean != pytest.approx(no_constant.null_mean)
    assert plain.null_mean != pytest.approx(trend.null_mean)
    assert {plain.model, no_constant.model, trend.model} == {1, 2, 3}


def test_the_null_mean_follows_the_closed_form() -> None:
    """Anchored to the source's own formula, so a future edit to the transcription is visible immediately."""

    result = harris_tzavalis(_frame(), "y", "id", "t")
    expected = 1.0 - 3.0 / (12.0 + 1.0)
    assert result.null_mean == pytest.approx(expected, abs=1e-12)


def test_altt_shortens_the_period_count() -> None:
    """MEASURED: `altt` loses an observation to the lag, so `useT` drops by one and the null shifts."""

    frame = _frame()
    plain = harris_tzavalis(frame, "y", "id", "t")
    shortened = harris_tzavalis(frame, "y", "id", "t", altt=True)
    assert shortened.periods == plain.periods - 1
    assert shortened.null_mean != pytest.approx(plain.null_mean)


def test_a_stationary_panel_rejects_while_a_random_walk_does_not() -> None:
    """THE TEST HAS TO DISCRIMINATE, or reproducing the null distribution proves nothing. A mean-reverting panel
    must give a p-value far below the random walk's .5181."""

    rng = np.random.default_rng(77)
    rows = []
    for unit in range(20):
        level = 0.0
        for period in range(1, 13):
            level = 0.2 * level + rng.normal()
            rows.append((unit + 1, period, level))
    stationary = pd.DataFrame(rows, columns=["id", "t", "y"])
    assert harris_tzavalis(stationary, "y", "id", "t").pvalue < 0.01


def test_a_too_short_panel_is_refused() -> None:
    """`trend` needs T > 2 for its variance formula; a refuse is better than a division by zero."""

    frame = _frame(units=3, periods=2)
    with pytest.raises(ValueError):
        harris_tzavalis(frame, "y", "id", "t", trend=True)
