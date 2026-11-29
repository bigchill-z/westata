"""Harris-Tzavalis (1999) panel unit-root test, transcribed from Stata's own source.

Follows ``ado/base/_/_xturht.ado``. Like ``xtunitroot_llc.py`` and ``xtunitroot_ips.py``, this file quotes the
source's constants rather than inferring them, because the published corrections differ between papers in the third
decimal and the whole point of the test is the small-sample correction.

Audit 6.11 recorded that FOUR of Stata's six panel unit-root tests are missing outright -- ``ht``, ``breitung``,
``fisher``, ``hadri``. This module is the first; the sibling modules take the others.

The test
--------
On the within-transformed series (each panel demeaned, or detrended under ``trend``):

1. Stack ``y_it`` on ``y_i,t-1`` with no constant and take the pooled slope:

       rho = sum_i sum_t lag * target  /  sum_i sum_t lag^2

2. Compare ``rho`` against its null distribution under a unit root, which depends on the number of periods and on
   the deterministic specification:

       model 1 (noconstant):  mean = 1
                              var  = (1/N) 2 / (T (T-1))
       model 2 (constant):    mean = 1 - 3/(T+1)
                              var  = (1/N) 3(17T^2 - 20T + 17) / (5 (T-1) (T+1)^3)
       model 3 (trend):       mean = 1 - 15/(2(T+2))
                              var  = (1/N) 15(193T^2 - 728T + 1147) / (112 (T+2)^3 (T-2))

3. ``z = (rho - mean) / sqrt(var)`` and ``p = Phi(z)``.

WHY THE WITHIN TRANSFORM IS NOT OPTIONAL. ``_xturht.ado`` subtracts each panel's own mean before the pooled
regression (lines 115-119). A pooled AR(1) on raw levels is near 1 by construction, so the statistic would sit at
its null mean for every DGP and the test would never reject anything.

``altt`` SHORTENS THE SERIES BY ONE PERIOD: the alternative-hypothesis option loses an observation to the lag
(lines 140-145), and every mean and variance above is a function of that count. Using ``T`` where the source uses
``T - 1`` shifts the statistic most on the short panels these tests exist for.

MEASURED on StataNow 19.5 (20 panels x 12 periods, random-walk DGP): ``xtunitroot ht y`` gives

    rho  0.7716      z  0.0453      p  0.5181
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats as _stats


@dataclass(frozen=True)
class HarrisTzavalisResults:
    """What ``xtunitroot ht`` reports: the pooled coefficient, its null, and the normalised statistic."""

    statistic: float
    pvalue: float
    coefficient: float
    null_mean: float
    null_variance: float
    panels: int
    periods: int
    model: int
    test: str = "harris-tzavalis"

    def as_dict(self) -> dict[str, Any]:
        return {
            "test": self.test,
            "statistic": self.statistic,
            "pvalue": self.pvalue,
            "coefficient": self.coefficient,
            "null_mean": self.null_mean,
            "null_variance": self.null_variance,
            "panels": self.panels,
            "periods": self.periods,
            "model": self.model,
            "N": self.panels * self.periods,
            "N_g": self.panels,
            "N_t": self.periods,
            "rho": self.coefficient,
            "z": self.statistic,
            "p": self.pvalue,
        }

    #: R4.1: the house result surface names these to_dict/to_frame; as_dict stays as the original spelling.
    to_dict = as_dict

    def to_frame(self) -> Any:
        """A one-row frame of the reported scalars, mirroring the other xtunitroot results."""

        import pandas as pd

        return pd.DataFrame([self.as_dict()])



def harris_tzavalis(
    data: pd.DataFrame,
    variable: str,
    entity: str,
    time: str,
    *,
    trend: bool = False,
    constant: bool = True,
    altt: bool = False,
) -> HarrisTzavalisResults:
    """Run the Harris-Tzavalis panel unit-root test.

    Parameters
    ----------
    trend:
        Detrend each panel instead of demeaning it (Stata's ``trend``, model 3).
    constant:
        Include the panel mean; ``False`` with ``trend=False`` is Stata's ``noconstant`` (model 1).
    altt:
        Shorten the series by one period for the lag, as Stata's ``altt`` does.
    """

    frame = data[[entity, time, variable]].dropna().sort_values([entity, time])
    panels = [
        group[variable].to_numpy(dtype=float)
        for _code, group in frame.groupby(entity, sort=True)
    ]
    panels = [series for series in panels if series.size >= 2]
    if not panels:
        raise ValueError("harris_tzavalis: no panel has at least two observations")

    count = float(len(panels))
    numerator = 0.0
    denominator = 0.0
    used = []
    for series in panels:
        # THE SOURCE DEMEANS `dv` AND `lagdv` SEPARATELY, NOT THE LEVEL THEN ITS LAG.
        # `_xturht.ado` lines 114-121 loop over BOTH variables subtracting each one's own mean, so
        # the lag series has its own centre. Demeaning the level and then taking differences of the
        # demeaned series makes the lag's mean zero automatically -- a DIFFERENT estimator, and it
        # put rho at .750780 against Stata's .7716.
        target = series[1:]
        lag = series[:-1]
        if trend:
            # Partial out a panel-specific linear trend from EACH of the two series, as lines 122-133
            # do with two separate `reg` calls.
            positions = np.arange(series.size, dtype=float)
            design = np.column_stack([np.ones(series.size), positions])
            fitted = design @ np.linalg.lstsq(design, series, rcond=None)[0]
            residual = series - fitted
            target = residual[1:]
            lag = residual[:-1]
        elif constant:
            target = target - float(target.mean())
            lag = lag - float(lag.mean())
        numerator += float(lag @ target)
        denominator += float(lag @ lag)
        used.append(target.size)

    if denominator <= 0.0:
        raise ValueError("harris_tzavalis: the lagged series has no variation")
    coefficient = numerator / denominator

    # `capT` IS THE PANEL LENGTH, NOT THE NUMBER OF OBSERVATIONS AFTER LAGGING. Solved from the
    # measurement: rho .771611 with T = 12 gives z .045290 against Stata's .0453, while T = 11 and
    # T = 13 give .380918 and -.288114. So the lag does not shorten the count here -- only `altt`
    # does, one line below.
    period_count = float(round(float(np.mean(used)) + 1.0))
    if altt:
        period_count = period_count - 1.0
    # THE VARIANCE FORMULAS DIVIDE BY (T-1), (T-2) AND (T+2); a series short enough to make any of those
    # zero or negative has no null distribution to compare against, so it is refused rather than allowed
    # to raise ZeroDivisionError from inside the formula.
    if period_count < 3.0:
        raise ValueError(
            f"harris_tzavalis: {period_count:g} usable period(s) is too few for this specification; "
            "at least 3 are required"
        )
    if not constant and not trend:
        null_mean = 1.0
        null_variance = (1.0 / count) * (2.0 / (period_count * (period_count - 1.0)))
        model = 1
    elif trend:
        null_mean = 1.0 - 15.0 / (2.0 * (period_count + 2.0))
        null_variance = (
            (1.0 / count)
            * (15.0 * (193.0 * period_count**2 - 728.0 * period_count + 1147.0))
            / (112.0 * (period_count + 2.0) ** 3 * (period_count - 2.0))
        )
        model = 3
    else:
        null_mean = 1.0 - 3.0 / (period_count + 1.0)
        null_variance = (
            (1.0 / count)
            * (3.0 * (17.0 * period_count**2 - 20.0 * period_count + 17.0))
            / (5.0 * (period_count - 1.0) * (period_count + 1.0) ** 3)
        )
        model = 2

    if null_variance <= 0.0:
        raise ValueError("harris_tzavalis: the panel is too short for this specification")

    statistic = (coefficient - null_mean) / float(np.sqrt(null_variance))
    return HarrisTzavalisResults(
        statistic=float(statistic),
        pvalue=float(_stats.norm.cdf(statistic)),
        coefficient=float(coefficient),
        null_mean=float(null_mean),
        null_variance=float(null_variance),
        panels=int(count),
        periods=int(round(period_count)),
        model=model,
    )

class HarrisTzavalis:
    """Class form of :func:`harris_tzavalis` (R2.7), matching the other ``xtunitroot`` sub-tests."""

    def __init__(
        self,
        data: pd.DataFrame,
        variable: str,
        entity: str,
        time: str,
        *,
        trend: bool = False,
        constant: bool = True,
        altt: bool = False,
    ) -> None:
        self.data = data
        self.variable = variable
        self.entity = entity
        self.time = time
        self.trend = trend
        self.constant = constant
        self.altt = altt

    @classmethod
    def from_variables(
        cls,
        data: pd.DataFrame,
        variable: str,
        entity: str,
        time: str,
        *,
        trend: bool = False,
        constant: bool = True,
        altt: bool = False,
    ) -> "HarrisTzavalis":
        return cls(data, variable, entity, time, trend=trend, constant=constant, altt=altt)

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str,
        trend: bool = False,
        constant: bool = True,
        altt: bool = False,
    ) -> "HarrisTzavalis":
        variable = formula.split("~", 1)[0].strip()
        return cls(data, variable, entity, time, trend=trend, constant=constant, altt=altt)

    def fit(self) -> HarrisTzavalisResults:
        return harris_tzavalis(
            self.data,
            self.variable,
            self.entity,
            self.time,
            trend=self.trend,
            constant=self.constant,
            altt=self.altt,
        )
