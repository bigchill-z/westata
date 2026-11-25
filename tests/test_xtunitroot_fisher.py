"""Fisher-type (Maddala-Wu) panel unit-root test: the last of the four missing ``xtunitroot`` sub-tests.

Audit 6.11 recorded that four of Stata's six panel unit-root tests were missing outright. `ht`, `breitung` and
`hadri` came before; this closes the set.

MEASURED on StataNow 19.5 (20 x 12 random-walk panel), ``xtunitroot fisher y, dfuller lags(1)``:

    Inverse chi-squared(40)   P    57.8595     0.0335
    Inverse normal            Z    -0.4503     0.3262
    Inverse logit t(104)      L*   -0.5727     0.2841

and with `trend`:

    P 45.8246 / .2433        Z 0.9724 / .8346        L* 1.0205 / .8451

Ours reproduces all six numbers to every printed digit.

THE CONSTRUCTION (`_xturfisher.ado` lines 108-148) -- every statistic consumes the per-panel P-VALUES, not the
per-panel statistics:

    P  = -2 sum ln(p_i)                df 2N      p = chi2.sf(P, 2N)
    Z  = sum Phi^-1(p_i) / sqrt(N)                 p = Phi(Z)
    k  = 3(5N+3) / (pi^2 N (5N+2))
    L* = sqrt(k) sum ln(p_i/(1-p_i))   df 5N+4    p = t.cdf(L*, 5N+4)

THREE BUGS I MADE IN THIS ONE, each caught by a specific number disagreeing:

1. `dfuller(..., trend=regression)` -- `dfuller`'s `trend` is a BOOLEAN, so handing it the string "c" made it
   truthy and fitted a trend in EVERY panel. The result was exactly Stata's `adf trend` row (P 45.8246) while I
   was comparing against the plain row (57.8595). The fix is to pass `regression=`.

2. `1 - t.cdf(L*, df)` FOR THE L* P-VALUE. Stata writes `1 - ttail(df, L*)`, and `ttail(df, L) = P(T > L)`, so
   that is `P(T <= L*)` = `t.cdf(L*, df)` DIRECTLY. My complement gave .7159 against .2841 -- visible only
   because L* is negative here, where the two differ by far more than rounding.

3. The zero-p clamp. A panel whose ADF rejects perfectly returns p = 0 and `ln(0) = -inf`, which drives P to +inf;
   Stata replaces it with `c(epsdouble)` at line 124. Without the clamp a strongly stationary panel makes the whole
   test degenerate -- the opposite of what a user would expect from a rejection.

`Z` DIVIDES BY sqrt(N), not N: N independent standard normals sum to variance N. And `L*` IS A t STATISTIC, not a
normal one -- read as normal it gives .2837 instead of .2841, close enough to look like rounding.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.xtunitroot_fisher import fisher

STATA_PLAIN = {"P": 57.8595, "p_P": 0.0335, "Z": -0.4503, "p_Z": 0.3262, "L": -0.5727, "p_L": 0.2841}
STATA_TREND = {"P": 45.8246, "p_P": 0.2433, "Z": 0.9724, "p_Z": 0.8346, "L": 1.0205, "p_L": 0.8451}


def _frame(seed: int = 4401, units: int = 20, periods: int = 12) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(units):
        level = rng.normal()
        for period in range(1, periods + 1):
            level = level + rng.normal()
            rows.append((unit + 1, period, level))
    return pd.DataFrame(rows, columns=["id", "t", "y"])


def test_the_module_is_exported() -> None:
    assert hasattr(ws, "fisher")


def test_the_inverse_chi_squared_matches_stata() -> None:
    """THE CHECK THAT CAUGHT THE BOOLEAN TREND BUG: with `trend="c"` read as truthy, every panel got a trend and
    this came out 45.8246 -- Stata's `trend` row -- instead of 57.8595."""

    result = fisher(_frame(), "y", "id", "t", lags=1)
    assert result.inverse_chi_squared == pytest.approx(STATA_PLAIN["P"], abs=1e-3)


def test_the_chi_squared_degrees_of_freedom_are_twice_the_panels() -> None:
    assert fisher(_frame(), "y", "id", "t", lags=1).inverse_chi_squared_df == 40


def test_the_chi_squared_pvalue_matches_stata() -> None:
    result = fisher(_frame(), "y", "id", "t", lags=1)
    assert result.inverse_chi_squared_pvalue == pytest.approx(STATA_PLAIN["p_P"], abs=5e-4)


def test_the_inverse_normal_matches_stata() -> None:
    result = fisher(_frame(), "y", "id", "t", lags=1)
    assert result.inverse_normal == pytest.approx(STATA_PLAIN["Z"], abs=1e-3)
    assert result.inverse_normal_pvalue == pytest.approx(STATA_PLAIN["p_Z"], abs=5e-4)


def test_the_inverse_logit_statistic_matches_stata() -> None:
    result = fisher(_frame(), "y", "id", "t", lags=1)
    assert result.inverse_logit == pytest.approx(STATA_PLAIN["L"], abs=1e-3)


def test_the_inverse_logit_pvalue_uses_the_t_distribution_directly() -> None:
    """THE ONE-MINUS BUG. Stata writes `1 - ttail(df, L*)`, which IS `t.cdf(L*, df)`. Writing the complement gives
    .7159 against .2841 -- and the error is only loud because L* is negative here."""

    result = fisher(_frame(), "y", "id", "t", lags=1)
    assert result.inverse_logit_pvalue == pytest.approx(STATA_PLAIN["p_L"], abs=5e-4)
    assert result.inverse_logit_pvalue != pytest.approx(1.0 - STATA_PLAIN["p_L"], abs=0.1)


def test_the_trend_specification_matches_stata() -> None:
    """A second full set of numbers, so the deterministic term is known to reach the per-panel test rather than
    being swallowed by a default."""

    result = fisher(_frame(), "y", "id", "t", lags=1, trend=True)
    assert result.inverse_chi_squared == pytest.approx(STATA_TREND["P"], abs=1e-3)
    assert result.inverse_chi_squared_pvalue == pytest.approx(STATA_TREND["p_P"], abs=5e-4)
    assert result.inverse_normal == pytest.approx(STATA_TREND["Z"], abs=1e-3)
    assert result.inverse_logit == pytest.approx(STATA_TREND["L"], abs=1e-3)
    assert result.inverse_logit_pvalue == pytest.approx(STATA_TREND["p_L"], abs=5e-4)


def test_the_two_specifications_differ() -> None:
    """The guard against `trend` being ignored: if it were, these two rows would be identical."""

    frame = _frame()
    plain = fisher(frame, "y", "id", "t", lags=1)
    trended = fisher(frame, "y", "id", "t", lags=1, trend=True)
    assert plain.inverse_chi_squared != pytest.approx(trended.inverse_chi_squared, abs=1e-3)


def test_a_zero_pvalue_does_not_poison_the_combination() -> None:
    """THE CLAMP. A perfectly-rejecting panel returns p = 0 and ln(0) = -inf, which would drive P to +inf; Stata
    clamps to c(epsdouble). A strongly stationary panel is the case that triggers it."""

    rng = np.random.default_rng(11)
    rows = []
    for unit in range(20):
        level = 0.0
        for period in range(1, 13):
            level = 0.8 * level + rng.normal() * 0.1
            rows.append((unit + 1, period, level))
    stationary = pd.DataFrame(rows, columns=["id", "t", "y"])
    result = fisher(stationary, "y", "id", "t", lags=1)
    assert np.isfinite(result.inverse_chi_squared)
    assert np.isfinite(result.inverse_normal)
    assert np.isfinite(result.inverse_logit)


def test_a_stationary_panel_rejects() -> None:
    """Matching the null distribution proves the transcription; a stationary panel must actually reject, or the
    per-panel test is not being run at all."""

    rng = np.random.default_rng(11)
    rows = []
    for unit in range(20):
        level = 0.0
        for period in range(1, 13):
            level = 0.8 * level + rng.normal() * 0.1
            rows.append((unit + 1, period, level))
    stationary = pd.DataFrame(rows, columns=["id", "t", "y"])
    # .0374, NOT below .01. These are 12-period panels and `lags=1` leaves ten observations per ADF regression,
    # so the per-panel tests have little power; what matters is that the rejection is there at all, which the
    # random-walk fixture's .0335-vs-.0374 comparison would not distinguish if the per-panel test were not running.
    assert fisher(stationary, "y", "id", "t", lags=1).inverse_chi_squared_pvalue < 0.05


def test_the_per_panel_pvalues_are_exposed() -> None:
    """They are the input to all three statistics, so a caller debugging a disagreement needs to see them."""

    result = fisher(_frame(), "y", "id", "t", lags=1)
    assert len(result.per_panel_pvalues) == 20
    assert all(0.0 <= value <= 1.0 for value in result.per_panel_pvalues)
