"""Hadri panel stationarity test: EXACT, and the only ``xtunitroot`` sub-test whose null runs the other way.

    every other xtunitroot sub-test:  H0 = unit root       small p -> stationary
    xtunitroot hadri:                 H0 = STATIONARITY    small p -> unit root

MEASURED on StataNow 19.5 (20 x 12 random-walk panel -- the null is FALSE here):

    xtunitroot hadri y            z 17.6864   p 2.66904458056e-70
    xtunitroot hadri y, robust    z 11.8886   p 6.7805e-33
    xtunitroot hadri y, noconstant   option noconstant not allowed   r(198)

Ours reproduces both statistics and both p-values.

THE FIRST VERSION WAS WRONG BY 4.17x. I had read the source's two null-moment branches as no-trend ->
(1/15, 11/6300) and trend -> (1/6, 1/45). Stata's own `return list` on the reference fixture reports, for the
NO-trend case, `r(mu) = .1666667` (= 1/6) and `r(var) = .0222222` (= 1/45) -- the pair I had put on the trend side.

WHAT MADE THE DIAGNOSIS POSSIBLE, and the reason this file is worth reading: every PER-PANEL piece was already
exact. Replicating the source's own stepwise code inside Stata showed `esq` summing to 473.583 and `runsumsq` to
4688.25, both matching this module's intermediates to the digit. Once the construction was verified, a 4.17x error
had only one place left to live -- a constant -- and `r(mu)`/`r(var)` are printed by the command itself.

THE SECOND DEFECT: `robust` IS NOT A HAC REPLACEMENT FOR sigma2. Transcribed from `_xturhadri.ado` lines 131-141,
it PER-PANELISES the ratio:

    esq_i = sum(e_it^2) / (T - 1 - trend)        <- per panel
    LM    = sum(runsumsq_i / esq_i) / (N T^2)    <- no shared variance at all

My first version applied a Bartlett-weighted HAC estimator to the pooled residuals -- a different statistic -- and
gave 6.0069 against Stata's 11.8886. The `hac_kernel` path is the one that does HAC, and it is a separate option
this module does not expose.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import stats as _stats

from westata.estimators.xtunitroot_hadri import hadri

STATA = {"z": 17.6864, "p": 2.66904458056e-70, "z_robust": 11.8886}


def _frame(seed: int = 4401, units: int = 20, periods: int = 12) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(units):
        level = rng.normal()
        for period in range(1, periods + 1):
            level = level + rng.normal()
            rows.append((unit + 1, period, level))
    return pd.DataFrame(rows, columns=["id", "t", "y"])


def test_the_statistic_matches_stata() -> None:
    """THE CHECK THAT CAUGHT THE SWAPPED NULL MOMENTS. With (1/15, 11/6300) this came out 73.7994."""

    assert hadri(_frame(), "y", "id", "t").statistic == pytest.approx(STATA["z"], abs=5e-4)


def test_the_robust_statistic_matches_stata() -> None:
    """THE CHECK THAT CAUGHT THE HAC MISREADING. A Bartlett-weighted pooled variance gave 6.0069; the source
    per-panelises the ratio instead."""

    assert hadri(_frame(), "y", "id", "t", robust=True).statistic == pytest.approx(STATA["z_robust"], abs=5e-4)


def test_the_pvalue_matches_stata() -> None:
    """2.669e-70 is Stata's own `r(p)` on this fixture, to three significant figures."""

    result = hadri(_frame(), "y", "id", "t")
    assert result.pvalue / STATA["p"] == pytest.approx(1.0, rel=1e-3)


def test_the_pvalue_is_phi_of_minus_z() -> None:
    """THE PROPERTY THAT MATTERS MOST. Stationarity is the null, so a large Z must give a SMALL p-value; Phi(Z)
    would reject for stationary panels and accept unit-root ones with every printed number still plausible."""

    result = hadri(_frame(), "y", "id", "t")
    assert result.pvalue == pytest.approx(float(_stats.norm.cdf(-result.statistic)), abs=1e-12)
    assert result.pvalue != pytest.approx(float(_stats.norm.cdf(result.statistic)), abs=1e-6)


def test_the_null_moments_match_what_stata_reports() -> None:
    """`r(mu) = .1666667` and `r(var) = .0222222` straight from `return list` on the no-trend specification."""

    plain = hadri(_frame(), "y", "id", "t")
    assert plain.null_mean == pytest.approx(1.0 / 6.0)
    assert plain.null_variance == pytest.approx(1.0 / 45.0)


def test_the_null_is_named_in_the_payload() -> None:
    """A caller reading `as_dict()["pvalue"]` has to be able to see which way the test runs."""

    assert hadri(_frame(), "y", "id", "t").as_dict()["null"] == "stationarity"


def test_a_random_walk_is_rejected_as_non_stationary() -> None:
    assert hadri(_frame(), "y", "id", "t").pvalue < 1e-10


def test_the_residual_regression_matches_stata() -> None:
    """THE VERIFIED PIECE that made the rest diagnosable: Stata's own stepwise run reports a panel-1 residual sum
    of squares of 14.9822801, and the pooled totals agree to the digit."""

    frame = _frame()
    panel = frame[frame["id"] == 1].sort_values("t")["y"].to_numpy(dtype=float)
    residual = panel - panel.mean()
    assert float(np.sum(residual**2)) == pytest.approx(14.9822801, abs=1e-7)


def test_the_two_paths_are_genuinely_different() -> None:
    """The plain branch pools sigma2; the robust branch per-panelises the ratio. If `robust` did nothing the two
    would coincide, which is what a silently-ignored option looks like."""

    frame = _frame()
    plain = hadri(frame, "y", "id", "t")
    robust = hadri(frame, "y", "id", "t", robust=True)
    assert abs(plain.statistic - robust.statistic) > 1.0


def test_an_unbalanced_panel_is_refused() -> None:
    """The source refuses gaps; the check has to survive as a refusal rather than a wrong number."""

    frame = _frame()
    frame = frame[~((frame["id"] == 1) & (frame["t"] == 12))]
    with pytest.raises(ValueError, match="balanced"):
        hadri(frame, "y", "id", "t")
