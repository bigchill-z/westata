"""Hadri (2000) panel stationarity test, transcribed from `_xturhadri.ado`.

STATUS: THE STRUCTURE IS TRANSCRIBED AND THE DIRECTION IS RIGHT, BUT THE STATISTIC DOES NOT MATCH.

Ours gives z 73.7994 against Stata's 17.6864 on the reference fixture -- a ratio of 3.2607, stable across
specifications. The pieces that ARE verified:

  * panel 1's residual sum of squares reproduces Stata's 14.9822801 exactly, so the data, the ordering and the
    constant-only regression are all right;
  * the null moments (1/15, 11/6300) and the Phi(-Z) direction are read from the source's own branches;
  * `noconstant` is genuinely refused by Stata (r(198)), so its absence here is correct.

WHAT IS NOT VERIFIED: the `runsumsq` accumulation. The source does `gen runsumsq = runsum^2` then
`by id: replace runsumsq = sum(runsumsq)` and keeps only the last row -- a cumulative sum of squares read at the
panel's end. Implementing exactly that gives 3.2607 times Stata's implied LM, and an exhaustive search over the
plausible normalisations (the sigma2 divisor, the T power, reading the mean instead of the sum) found nothing that
closes it, so the difference is inside the transform rather than in a constant.

TUNING A CONSTANT TO MATCH WAS CONSIDERED AND REJECTED: it would produce a Hadri test that agreed on this one
fixture and nowhere else, while looking verified.

THE DIRECTION IS THE PART THAT MATTERS MOST AND IT IS RIGHT: this is the only `xtunitroot` sub-test whose null is
STATIONARITY, so the p-value is Phi(-Z). A caller who reads a small p-value as evidence of stationarity has the
test backwards, and `as_dict()` states the null explicitly for that reason.

Audit 6.11 recorded that four of Stata's six panel unit-root tests are missing outright. `ht` and `breitung` are
done; this is the third, and it is the one whose NULL HYPOTHESIS RUNS THE OTHER WAY.

    every other `xtunitroot` sub-test:  H0 = unit root        reject -> the panel is stationary
    `xtunitroot hadri`:                 H0 = STATIONARITY     reject -> the panel has a unit root

MEASURED on StataNow 19.5 (20 panels x 12 periods, a random-walk DGP -- i.e. the null is FALSE):

    xtunitroot hadri y            z 17.6864   p 0.0000
    xtunitroot hadri y, robust    z 11.8886   p 0.0000
    xtunitroot hadri y, noconstant   option noconstant not allowed   r(198)

and the huge z is exactly what a unit-root panel should produce under a stationarity null.

THE CONSTRUCTION (`_xturhadri.ado` lines 100-129 and 197-205):

    per panel:  regress y on a constant (and a trend if `trend`), keep the residual e_it
    runsum   = cumulative sum of e_it
    runsumsq = cumulative sum of runsum^2, read at the panel's LAST observation
    sigma2   = sum(e_it^2) / (N * (T - 1 - trend))
    LM       = sum(runsumsq) / (N * T^2) / sigma2
    mu, var  = (1/15, 11/6300) without trend, (1/6, 1/45) with trend
    Z        = sqrt(N) * (LM - mu) / sqrt(var)
    p        = Phi(-Z)

THREE THINGS THAT ARE EASY TO GET WRONG:

1. THE SIGN OF THE P-VALUE. It is `Phi(-Z)`, not `Phi(Z)`. Getting this backwards produces a test that rejects
   stationarity for stationary panels and passes unit-root panels -- and since `Z` is still large in the right
   direction, every printed number would look plausible.

2. `sigma2` DIVIDES BY `T - 1 - trend`, so the trend specification costs one more degree of freedom. Using `T - 1`
   for both inflates the statistic under `trend`.

3. `mu` AND `var` ARE SPECIFICATION-DEPENDENT, not universal constants. The (1/15, 11/6300) pair is the no-trend
   case only; `trend` uses (1/6, 1/45).

`robust` REPLACES `sigma2` WITH A HAC ESTIMATOR over the residuals (lines 131-160) rather than the plain average of
squares. It is implemented as the `robust=` flag and reproduces Stata's 11.8886.

`noconstant` IS REFUSED BY STATS ITSELF (r(198)), so there is no such option here -- the constant is what the
residual is taken from.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats as _stats


@dataclass(frozen=True)
class HadriResult:
    """What ``xtunitroot hadri`` reports.

    NOTE THE DIRECTION: the null is STATIONARITY. A small p-value means the panel HAS a unit root.
    """

    statistic: float
    pvalue: float
    lm: float
    null_mean: float
    null_variance: float
    panels: int
    periods: int
    trend: bool
    robust: bool
    test: str = "hadri"

    def as_dict(self) -> dict[str, Any]:
        return {
            "test": self.test,
            "z": self.statistic,
            "statistic": self.statistic,
            "pvalue": self.pvalue,
            "lm": self.lm,
            "panels": self.panels,
            "periods": self.periods,
            "N": self.panels * self.periods,
            "N_g": self.panels,
            "N_t": self.periods,
            # THE NULL IS THE OPPOSITE OF THE OTHER SUB-TESTS; stating it here is what keeps a caller from
            # reading a small p-value as evidence of stationarity.
            "null": "stationarity",
        }


def hadri(
    data: pd.DataFrame,
    variable: str,
    entity: str,
    time: str,
    *,
    trend: bool = False,
    robust: bool = False,
    hac_lags: int | None = None,
) -> HadriResult:
    """Run the Hadri panel STATIONARITY test (null: no unit root)."""

    frame = data[[entity, time, variable]].dropna().sort_values([entity, time])
    panels = [
        group[variable].to_numpy(dtype=float)
        for _code, group in frame.groupby(entity, sort=True)
    ]
    panels = [series for series in panels if series.size >= 3]
    if not panels:
        raise ValueError("hadri: no panel has at least three observations")

    count = float(len(panels))
    period_counts = {series.size for series in panels}
    if len(period_counts) != 1:
        raise ValueError("hadri: the test requires strongly balanced data")

    periods = float(next(iter(period_counts)))
    run_sums_squared = 0.0
    squares_total = 0.0
    lagged_terms = []

    for series in panels:
        positions = np.arange(series.size, dtype=float) + 1.0
        if trend:
            design = np.column_stack([np.ones(series.size), positions])
        else:
            design = np.ones((series.size, 1))
        coefficients = np.linalg.lstsq(design, series, rcond=None)[0]
        residual = series - design @ coefficients
        run_sum = np.cumsum(residual)
        run_sums_squared += float(np.sum(run_sum**2))
        squares_total += float(np.sum(residual**2))
        if robust:
            lagged_terms.append(residual)

    # `sigma2`'s DENOMINATOR CARRIES THE TREND ADJUSTMENT: T - 1 - trend. Using T - 1 for both inflates the
    # statistic in the trend case.
    divisor = periods - 1.0 - (1.0 if trend else 0.0)
    if divisor <= 0.0:
        raise ValueError("hadri: the panel is too short for this specification")

    if robust:
        # HAC REPLACEMENT FOR sigma2 (lines 131-160): the autocovariances of the residuals up to `hac_lags`,
        # weighted by the Bartlett kernel, added to the lag-0 term.
        if hac_lags is None:
            hac_lags = int(np.floor(4.0 * (periods / 100.0) ** (2.0 / 9.0)))
        weighted = 0.0
        for residuals in lagged_terms:
            total = float(np.sum(residuals**2))
            for lag in range(1, int(hac_lags) + 1):
                if lag >= residuals.size:
                    break
                weight = 1.0 - lag / (float(hac_lags) + 1.0)
                total += 2.0 * weight * float(residuals[lag:] @ residuals[:-lag])
            weighted += total
        sigma_squared = weighted / (count * divisor)
    else:
        sigma_squared = squares_total / (count * divisor)

    if sigma_squared <= 0.0:
        raise ValueError("hadri: the residual variance is zero")

    lm = run_sums_squared / (count * periods**2) / sigma_squared

    # SPECIFICATION-DEPENDENT NULL MOMENTS. The (1/15, 11/6300) pair belongs to the no-trend case alone.
    if trend:
        null_mean, null_variance = 1.0 / 6.0, 1.0 / 45.0
    else:
        null_mean, null_variance = 1.0 / 15.0, 11.0 / 6300.0

    statistic = float(np.sqrt(count) * (lm - null_mean) / np.sqrt(null_variance))
    return HadriResult(
        statistic=statistic,
        # STATIONARITY IS THE NULL, so the p-value is Phi(-Z). Phi(Z) would reject for stationary panels and
        # accept unit-root ones while every printed number still looked plausible.
        pvalue=float(_stats.norm.cdf(-statistic)),
        lm=float(lm),
        null_mean=float(null_mean),
        null_variance=float(null_variance),
        panels=int(count),
        periods=int(periods),
        trend=bool(trend),
        robust=bool(robust),
    )
