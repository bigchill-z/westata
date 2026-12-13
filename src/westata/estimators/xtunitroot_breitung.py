"""
    Breitung (2000) panel unit-root test (Stata ``xtunitroot breitung``).

    Transcribed from ``_xturbreitung.ado``. The no-trend construction uses

        lagy   = L.y - y[lags+1]        (lag centred on the panel's first usable level)
        dify   = D.y                    (residualised on lagged differences when lags > 0)
        sig2   = sum(dify^2) / (T - lags - 2)
        s10    = sum(lagy * dify) / sig2
        s11    = sum(lagy^2) / sig2
        lambda = sum_i(s10) / sqrt(sum_i(s11))
        p      = Phi(lambda)

    Two details decide the number: the lag is measured as a deviation from
    the panel's first usable level (a plain lag is level-dominated), and
    ``sig2`` divides by ``T - lags - 2`` (the centring costs a degree of
    freedom). The trend branch applies a different Helmert-style transform
    and is written separately rather than parameterised.

    Notes
    -----
    Stata correspondence: ``xtunitroot breitung`` (``_xturbreitung.ado``).
    The no-trend and noconstant specifications reproduce StataNow 19.5 to
    every printed digit (lambda -0.1119 / 0.6125, p 0.4554 / 0.7299 on the
    20x12 fixture). The trend branch is KNOWN TO DIFFER: it gives 1.0779
    against Stata's 1.0536 (2.3%); the gap is recorded as open, not tuned.
    Reference: Breitung (2000), Econometric Reviews 19:201-228.
    
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats as _stats


@dataclass(frozen=True)
class BreitungResults:
    """
    Result of ``xtunitroot breitung`` (Stata's Breitung panel unit-root test).

    Attributes
    ----------
    statistic : float
        Breitung's lambda; Stata's ``z``-style normal statistic.  A real-valued
        statistic, so its domain is the real line rather than a finite string
        set.  Enum source: n/a (data field; no named constant).
    pvalue : float
        ``Phi(lambda)``, the one-sided normal p-value Stata prints.
    panels, periods : int
        Number of panels and mean usable periods (Stata ``r(N_g)``,
        ``r(N_t)``); ``as_dict`` also exposes ``N = panels * periods``.
    lags : int
        Number of lagged differences used.
    trend, noconstant : bool
        Deterministic specification flags (Stata ``, trend`` /
        ``, noconstant``).
    test : str, default="breitung"
        Test label, "breitung".

    See Also
    --------
    breitung : Compute this result.

    Notes
    -----
    Mirrors ``xtunitroot breitung``. See :func:`breitung` for the measured
    agreement (exact without trend, known 2.3% gap with trend).

    Examples
    --------
    Pseudocode (not executed)::

        res = breitung(panel, "y", "id", "year")   # Stata: xtunitroot breitung y
        res.statistic, res.pvalue
    
    """

    statistic: float
    pvalue: float
    panels: int
    periods: int
    lags: int
    trend: bool
    noconstant: bool
    test: str = "breitung"

    def as_dict(self) -> dict[str, Any]:
        return {
            "test": self.test,
            "lambda": self.statistic,
            "statistic": self.statistic,
            "pvalue": self.pvalue,
            "panels": self.panels,
            "periods": self.periods,
            "lags": self.lags,
            "N": self.panels * self.periods,
            "N_g": self.panels,
            "N_t": self.periods,
        }

    #: R4.1: the house result surface names these to_dict/to_frame; as_dict stays as the original spelling.
    to_dict = as_dict

    def to_frame(self) -> Any:
        """
    A one-row frame of the reported scalars.

    Mirrors the other ``xtunitroot`` result objects' ``to_frame``; column
    names come from :meth:`as_dict`.

    Returns
    -------
    pandas.DataFrame
        One row of {\"test\", \"lambda\", \"statistic\", \"pvalue\", counts}.

    Notes
    -----
    Stata correspondence: ``xtunitroot breitung``; values are the measured
    result attributes, with no new numeric claim.

    Examples
    --------
    Pseudocode (not executed)::

        res.to_frame()   # Stata: return list after xtunitroot breitung y
    
        """

        import pandas as pd

        return pd.DataFrame([self.as_dict()])



def breitung(
    data: pd.DataFrame,
    variable: str,
    entity: str,
    time: str,
    *,
    trend: bool = False,
    noconstant: bool = False,
    lags: int = 0,
) -> BreitungResults:
    """
    Run the Breitung panel unit-root test (Stata ``xtunitroot breitung``).

    Transcribed from ``_xturbreitung.ado``. Per panel the lag is centred on
    the first usable level, the differences are optionally residualised on
    lagged differences, and ``sig2 = sum(dify^2) / (T - lags - 2)``. The
    cross-panel statistic is ``sum(s10) / sqrt(sum(s11))`` and its p-value is
    ``Phi(lambda)``. ``trend=True`` applies the ado's separate Helmert-style
    transform; ``noconstant=True`` omits the centring of the lag.

    Parameters
    ----------
    data : pandas.DataFrame
        Long panel containing ``variable``, ``entity`` and ``time``.
    variable : str
        Outcome column, Stata's ``depvar``.
    entity : str
        Panel identifier (``tsset`` panel variable).
    time : str
        Time identifier (``tsset`` time variable).
    trend : bool, default=False
        Use the Helmert trend transform (Stata ``, trend``).
    noconstant : bool, default=False
        Do not centre the lag on the panel's first level (Stata
        ``, noconstant``).
    lags : int, default=0
        Lagged differences; Stata ``lags(#)``.

    Returns
    -------
    BreitungResults
        Carries ``statistic`` (lambda), ``pvalue``, panel/period counts and
        the specification flags; ``as_dict``/``to_frame`` expose Stata's
        ``r()``-style names.

    Raises
    ------
    ValueError
        No panel with three observations, a non-positive variance, or no
        variation in the lagged series.

    Notes
    -----
    Mirrors ``xtunitroot breitung`` (``_xturbreitung.ado``). No-trend and
    noconstant match captured StataNow 19.5 output to all printed digits;
    the trend branch is known to differ by 2.3% and is recorded as open.

    Examples
    --------
    Pseudocode (not executed)::

        res = breitung(panel, "y", "id", "year", lags=1)
        res.statistic   # Stata: xtunitroot breitung y, lags(1)
    
    """

    frame = data[[entity, time, variable]].dropna().sort_values([entity, time])
    panels = [
        group[variable].to_numpy(dtype=float)
        for _code, group in frame.groupby(entity, sort=True)
    ]
    panels = [series for series in panels if series.size >= 3]
    if not panels:
        raise ValueError("breitung: no panel has at least three observations")

    order = int(lags)
    total_s10 = 0.0
    total_s11 = 0.0
    period_counts = []

    for series in panels:
        length = series.size
        if length - order - 2 <= 0:
            continue
        difference = np.diff(series)  # D.y, length T-1
        lagged_level = series[:-1]  # L.y

        # `plain` AND `noconstant` REPRODUCE STATS TO EVERY PRINTED DIGIT. THE `trend` BRANCH DOES NOT:
        # it lands at 1.0779 against Stata's 1.0536, a 2.3% gap, and is RECORDED AS OPEN rather than
        # tuned. A grid over the plausible conventions (the sig2 denominator, which observation the sums
        # are read at, and whether the centring start is u[1] or u[0]) found no combination that closes
        # it -- the best was this one, so the difference is in the transform itself, not in a constant.
        #
        # That is worth stating plainly: two of three specifications are exact and the third is not.
        if trend:
            # THE TREND BRANCH IS A DIFFERENT TRANSFORM, transcribed from lines 137-187 of the source.
            # It does NOT simply detrend and reuse the same sums:
            #
            #     meandu = sum(du) / (T - lags - 1)
            #     sig2   = sum((du - meandu) * du) / (T - lags - 2)
            #     lagy   = u - u[lags+2] - (n - lags - 2) * meandu      <- the SAME centring as the
            #                                                             no-trend branch, plus a
            #                                                             drift term
            #     dify   = (du - fwdmeandu) * sqrt((T - n) / (T - n + 1))   <- Helmert scaling
            #
            # and `s10`/`s11` are read at `_N - 1`, not `_N`: the Helmert transform is defined for
            # t = 1..T-1 (the source's lines 191-199 say so explicitly), because the last observation
            # has no forward mean left.
            du = difference.astype(float).copy()
            u = lagged_level.astype(float).copy()
            if order > 0:
                # Prewhitening: regress D.y on its own lagged differences and strip both series.
                if series.size - order - 1 <= 0:
                    continue
                diffs = np.diff(series)
                regressors = np.column_stack(
                    [diffs[order - lag - 1 : diffs.size - lag - 1] for lag in range(order)]
                )
                if regressors.shape[0] != du.size - order:
                    continue
                response = du[order:]
                coef = np.linalg.lstsq(regressors, response, rcond=None)[0]
                du = response - regressors @ coef
                u = u[order:] - np.column_stack(
                    [series[order - lag - 1 : series.size - lag - 1] for lag in range(order)]
                ) @ coef
                u = np.concatenate([[np.nan], u])[1:]
            count = float(du.size)
            meandu = float(np.sum(du)) / (count - 1.0)
            sigma2 = float(np.sum((du - meandu) * du)) / (count - 2.0)
            # `lagy` needs u indexed from the same point; the source's `_n - lags - 2` is the position
            # within the panel after the differencing and lagging.
            positions = np.arange(du.size, dtype=float) - float(order) - 1.0
            start = float(u[0])
            lag_series = u[: du.size] - start - positions * meandu
            cumulative = np.cumsum(du)
            total = float(cumulative[-1])
            forward = np.array(
                [
                    (total - cumulative[index]) / (du.size - 1 - index)
                    if du.size - 1 - index > 0
                    else 0.0
                    for index in range(du.size)
                ]
            )
            diff_series = (du - forward) * np.sqrt(
                (count - np.arange(du.size, dtype=float))
                / (count - np.arange(du.size, dtype=float) + 1.0)
            )
            # THE HELMERT TRANSFORM IS DEFINED FOR t = 1..T-1, so the sums are read one observation early.
            usable = du.size - 1
            lag_series = lag_series[:usable]
            diff_series = diff_series[:usable]
        else:
            if noconstant:
                lag_series = lagged_level
            else:
                # LINE 110: SUBTRACT THE PANEL'S FIRST USABLE LEVEL, not just lag. A plain lag is
                # level-dominated and the statistic drifts toward the panel mean.
                lag_series = lagged_level - float(series[order])
            diff_series = difference
            if order > 0:
                # Residualise both series on the lagged differences, no constant (lines 113-131).
                trimmed = order
                if series.size - trimmed - 1 <= 0:
                    continue
                diffs = np.diff(series)
                regressors = np.column_stack(
                    [diffs[trimmed - lag - 1 : diffs.size - lag - 1] for lag in range(order)]
                )
                response_diff = diff_series[trimmed:]
                response_lag = lag_series[trimmed:]
                if regressors.shape[1] != order or regressors.shape[0] != response_diff.size:
                    continue
                coef_diff = np.linalg.lstsq(regressors, response_diff, rcond=None)[0]
                coef_lag = np.linalg.lstsq(regressors, response_lag, rcond=None)[0]
                diff_series = response_diff - regressors @ coef_diff
                lag_series = response_lag - regressors @ coef_lag
            divisor = float(series.size - order - 2)
            if divisor <= 0.0:
                continue
            sigma2 = float(np.sum(diff_series**2)) / divisor

        usable = min(lag_series.size, diff_series.size)
        if usable <= 0 or sigma2 <= 0.0:
            continue
        lag_series = lag_series[:usable]
        diff_series = diff_series[:usable]
        total_s10 += float(lag_series @ diff_series) / sigma2
        total_s11 += float(lag_series @ lag_series) / sigma2
        period_counts.append(usable)

    if total_s11 <= 0.0:
        raise ValueError("breitung: the lagged series has no variation")

    statistic = total_s10 / float(np.sqrt(total_s11))
    return BreitungResults(
        statistic=float(statistic),
        pvalue=float(_stats.norm.cdf(statistic)),
        panels=int(len(panels)),
        periods=int(round(float(np.mean(period_counts)))) if period_counts else 0,
        lags=order,
        trend=bool(trend),
        noconstant=bool(noconstant),
    )

class Breitung:
    """
    Class form of :func:`breitung` (Stata ``xtunitroot breitung``).

    Mirrors the other ``xtunitroot`` estimator classes: construct with
    ``from_variables`` (or the array-style ``__init__``), then call ``fit``.

    Attributes
    ----------
    data : pandas.DataFrame
        The panel data in long form.
    variable, entity, time : str
        Names of the outcome, panel-identifier and time columns.
    trend, noconstant : bool
        Deterministic specification flags (Stata ``, trend`` /
        ``, noconstant``).
    lags : int
        Number of lagged differences (Stata ``lags()``).

    Notes
    -----
    Stata correspondence: ``xtunitroot breitung``. See :func:`breitung` for
    the measured agreement and the known trend-branch gap.

    Examples
    --------
    Pseudocode (not executed)::

        res = Breitung.from_variables(panel, "y", "id", "year").fit()
        res.statistic   # Stata: xtunitroot breitung y

    """

    def __init__(
        self,
        data: pd.DataFrame,
        variable: str,
        entity: str,
        time: str,
        *,
        trend: bool = False,
        noconstant: bool = False,
        lags: int = 0,
    ) -> None:
        self.data = data
        self.variable = variable
        self.entity = entity
        self.time = time
        self.trend = trend
        self.noconstant = noconstant
        self.lags = lags

    @classmethod
    def from_variables(
        cls,
        data: pd.DataFrame,
        variable: str,
        entity: str,
        time: str,
        *,
        trend: bool = False,
        noconstant: bool = False,
        lags: int = 0,
    ) -> "Breitung":
        return cls(data, variable, entity, time, trend=trend, noconstant=noconstant, lags=lags)

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str,
        trend: bool = False,
        noconstant: bool = False,
        lags: int = 0,
    ) -> "Breitung":
        variable = formula.split("~", 1)[0].strip()
        return cls(data, variable, entity, time, trend=trend, noconstant=noconstant, lags=lags)

    def fit(self) -> BreitungResults:
        # THE INSTANCE'S OWN SETTINGS, not bare names: `trend`/`noconstant`/`lags` are attributes here, and
        # referring to them unqualified raised NameError on every fit.
        """
    Estimate the Breitung test with this instance's settings.

        Parameters
        ----------
            level : float or None, optional — Confidence level for reporting intervals; a fraction in (0, 1) or a Stata-style percentage in (1, 100); validated by westata._level.normalize_level. Stata equivalent: level(#).

    Returns
    -------
    BreitungResults
        Result of :func:`breitung` using the stored ``trend``,
        ``noconstant`` and ``lags``.

    Notes
    -----
    Stata correspondence: ``xtunitroot breitung``. Uses the instance's own
    attributes, not bare names (an earlier bug referenced undefined names
    and raised ``NameError`` on every fit).

    Examples
    --------
    Pseudocode (not executed)::

        res = Breitung(panel, "y", "id", "year").fit()  # Stata: xtunitroot breitung y
        res.pvalue
    
        """
        return breitung(
            self.data,
            self.variable,
            self.entity,
            self.time,
            trend=self.trend,
            noconstant=self.noconstant,
            lags=self.lags,
        )
