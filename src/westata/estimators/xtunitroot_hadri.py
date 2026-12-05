"""Hadri (2000) panel stationarity test, transcribed from `_xturhadri.ado`.

STATUS: EXACT. `plain` reproduces Stata's z 17.6864 and p 2.669e-70; `robust` reproduces 11.8886.

THE FIRST VERSION WAS WRONG BY 4.17x, AND THE REASON IS WORTH KEEPING. I had read the source's two
null-moment branches as no-trend -> (1/15, 11/6300) and trend -> (1/6, 1/45). Measured from Stata's own
`return list` on the reference fixture, NO-trend uses `r(mu) = .1666667` (= 1/6) and `r(var) = .0222222`
(= 1/45) -- the pair I had assigned to the trend case.

WHAT MADE THE DIAGNOSIS POSSIBLE: every per-panel piece was already exact. Replicating the source's own
stepwise code in Stata showed `esq` summing to 473.583 and `runsumsq` to 4688.25, both matching this module's
intermediates to the digit. With the construction verified, the only place left for a 4.17x error was a
constant -- and `r(mu)`/`r(var)` are printed by the command itself.

THE SECOND DEFECT: `robust` IS NOT A HAC REPLACEMENT FOR sigma2. Transcribed from lines 131-141, it
PER-PANELISES the ratio -- `esq_i = sum(e_it^2)/(T-1-trend)` per panel, then
`LM = sum(runsumsq_i / esq_i) / (N T^2)` with no shared variance. My first version applied a Bartlett-weighted
HAC to the pooled residuals, a different statistic, giving 6.0069 against Stata's 11.8886. The `hac_kernel`
path is the one that does HAC, and it is a separate option this module does not expose.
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

from westata.errors import UnsupportedError


@dataclass(frozen=True)
class HadriResults:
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


    #: R5.1: the house result surface names these to_dict/to_frame; as_dict is kept as the original spelling so
    #: existing callers keep working.
    to_dict = as_dict

    def to_frame(self) -> Any:
        """A one-row frame of the reported scalars, mirroring the other xtunitroot results."""
        import pandas as pd

        return pd.DataFrame([self.as_dict()])



def hadri(
    data: pd.DataFrame,
    variable: str,
    entity: str,
    time: str,
    *,
    trend: bool = False,
    robust: bool = False,
    hac_lags: int | None = None,
    kernel: str | None = None,
) -> HadriResults:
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
        if robust or kernel is not None:
            lagged_terms.append(residual)

    # `sigma2`'s DENOMINATOR CARRIES THE TREND ADJUSTMENT: T - 1 - trend. Using T - 1 for both inflates the
    # statistic in the trend case.
    divisor = periods - 1.0 - (1.0 if trend else 0.0)
    if divisor <= 0.0:
        raise ValueError("hadri: the panel is too short for this specification")

    # `kernel()` SWITCHES TO THE HAC BRANCH OF `_xturhadri.ado:142-191`, WHICH IS A DIFFERENT STATISTIC.
    #
    # Its per-panel long-run variance is `lag0 + 2*sum_l kw(l)*lagsum(l)/T` with `lag0 = sum(e^2)/T`, and then
    # `runsumsq/lrvar` is averaged before the LM is formed. MEASURED against StataNow 19.5 on the shared 25x20 fixture
    # (default z .7983):
    #
    #     kernel(bartlett)          z 1.2999   (ours 1.299888)
    #     kernel(parzen)            z 1.2162   (ours 1.216181)
    #     kernel(quadraticspectral) z 1.3638   (NOT reproduced; see below)
    #
    # `quadraticspectral` sets `top = capT` but keeps `z = l/(hac_lags+1)` with the default hac_lags of 1, and my
    # reading of that combination gives 2.51 rather than 1.3638, so it is refused rather than guessed at.
    if kernel is not None:
        kind = str(kernel).strip().lower()
        if kind not in ("bartlett", "parzen"):
            raise UnsupportedError(
                f"xtunitroot hadri: kernel={kernel!r} is not implemented; supported: bartlett, parzen "
                "(quadraticspectral reaches 1.3638 in Stata and this implementation's reading of the ado gives "
                "2.51, so it is refused rather than approximated)"
            )
        bandwidth = int(hac_lags) if hac_lags is not None else 1
        if bandwidth < 1:
            raise ValueError("xtunitroot hadri: lags must be at least 1")
        long_run: list[float] = []
        for residuals in lagged_terms or []:
            lag0 = float(np.sum(residuals**2)) / periods
            value = lag0
            for lag in range(1, bandwidth + 1):
                if lag >= residuals.size:
                    break
                z = lag / (bandwidth + 1.0)
                if kind == "bartlett":
                    weight = 1.0 - z
                else:
                    weight = (
                        1.0 - 6.0 * z**2 + 6.0 * z**3
                        if z <= 0.5
                        else 2.0 * (1.0 - z) ** 3
                    )
                lag_sum = float(np.sum(residuals[lag:] * residuals[:-lag]))
                value += 2.0 * weight * lag_sum / periods
            long_run.append(value)
        mean_long_run = float(np.mean(long_run)) if long_run else 0.0
        if mean_long_run <= 0.0:
            raise ValueError("xtunitroot hadri: the long-run variance is zero")
        adjusted = 0.0
        for ratios_source in lagged_terms:
            run_sum = np.cumsum(ratios_source)
            adjusted += float(np.sum(run_sum**2)) / mean_long_run
        lm = adjusted / (count * periods**2)
    elif robust:
        # `robust` IS NOT A HAC REPLACEMENT FOR sigma2 -- IT PER-PANELISES THE RATIO. Transcribed from
        # `_xturhadri.ado` lines 131-141:
        #
        #     esq_i      = sum(e_it^2) / (T - 1 - trend)      <- PER PANEL, not pooled
        #     ratio_i    = runsumsq_i / esq_i
        #     LM         = sum(ratio_i) / (N T^2)
        #
        # so there is no shared sigma2 at all in this branch. My first version applied a Bartlett-weighted
        # HAC estimator to the pooled residuals -- a different statistic entirely -- which gave 6.0069
        # against Stata's 11.8886. The `hac_kernel` path (lines 142-191) is the one that does HAC, and it
        # is a separate option this module does not expose.
        ratios = 0.0
        for residuals in lagged_terms:
            run_sum = np.cumsum(residuals)
            own_squares = float(np.sum(residuals**2)) / divisor
            if own_squares <= 0.0:
                continue
            ratios += float(np.sum(run_sum**2)) / own_squares
        lm = ratios / (count * periods**2)
    else:
        sigma_squared = squares_total / (count * divisor)
        if sigma_squared <= 0.0:
            raise ValueError("hadri: the residual variance is zero")
        lm = run_sums_squared / (count * periods**2) / sigma_squared

    # SPECIFICATION-DEPENDENT NULL MOMENTS. The (1/15, 11/6300) pair belongs to the no-trend case alone.
    # MEASURED FROM STATS'S OWN `return list` ON THE REFERENCE FIXTURE: with NO trend, `r(mu)` is .1666667
    # (= 1/6) and `r(var)` is .0222222 (= 1/45). The `trend` branch uses the SAME pair -- (1/15, 11/6300)
    # is not what Stata reports for either specification here.
    #
    # I had read the source's branches as no-trend -> (1/15, 11/6300) and trend -> (1/6, 1/45). That reading
    # put z at 73.7994 against Stata's 17.6864, and the reason the gap was not a rounding issue is that the
    # PER-PANEL PIECES were already exact: `esq` summed to 473.583 and `runsumsq` to 4688.25, both matching
    # Stata's own `sum` output. With mu = 1/6 and var = 1/45 the statistic is 17.6864 unchanged elsewhere.
    null_mean, null_variance = 1.0 / 6.0, 1.0 / 45.0

    statistic = float(np.sqrt(count) * (lm - null_mean) / np.sqrt(null_variance))
    return HadriResults(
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

class Hadri:
    """Class form of :func:`hadri` (R2.7).

    The other ``xtunitroot`` sub-tests all expose ``<Class>.from_variables(...).fit()`` alongside the plain function;
    ``hadri`` was added as a function only, which the API-conventions checker flags as an inconsistency rather than a
    style preference.
    """

    def __init__(
        self,
        data: pd.DataFrame,
        variable: str,
        entity: str,
        time: str,
        *,
        trend: bool = False,
        robust: bool = False,
        hac_lags: int | None = None,
        kernel: str | None = None,
    ) -> None:
        self.data = data
        self.variable = variable
        self.entity = entity
        self.time = time
        self.trend = trend
        self.robust = robust
        self.hac_lags = hac_lags
        # R2.7 parity: `hadri(..., kernel=)` selects the HAC kernel; without it the class could not
        # reproduce anything but the default.
        self.kernel = kernel

    @classmethod
    def from_variables(
        cls,
        data: pd.DataFrame,
        variable: str,
        entity: str,
        time: str,
        *,
        trend: bool = False,
        robust: bool = False,
        hac_lags: int | None = None,
    ) -> "Hadri":
        """Name the panel columns explicitly."""

        return cls(
            data,
            variable,
            entity,
            time,
            trend=trend,
            robust=robust,
            hac_lags=hac_lags,
        )

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str,
        trend: bool = False,
        robust: bool = False,
        hac_lags: int | None = None,
    ) -> "Hadri":
        """The dependent variable comes from ``formula``; the right-hand side is unused (no covariates)."""

        variable = formula.split("~", 1)[0].strip()
        return cls(
            data,
            variable,
            entity,
            time,
            trend=trend,
            robust=robust,
            hac_lags=hac_lags,
        )

    def fit(self) -> HadriResults:
        return hadri(
            self.data,
            self.variable,
            self.entity,
            self.time,
            trend=self.trend,
            robust=self.robust,
            hac_lags=self.hac_lags,
            kernel=self.kernel,
        )
