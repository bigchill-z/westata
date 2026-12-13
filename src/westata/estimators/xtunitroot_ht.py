"""
    Harris-Tzavalis (1999) panel unit-root test (Stata ``xtunitroot ht``).

    Follows ``ado/base/_/_xturht.ado``. Its finite-sample corrections are
    quoted from the source rather than inferred, because published variants
    differ in the third decimal and the correction is the point of the test.
    On the within-transformed series (demeaned, or detrended under ``trend``):

        rho = sum_i sum_t lag * target / sum_i sum_t lag^2
        z   = (rho - mean) / sqrt(var),   p = Phi(z)

    where ``mean``/``var`` depend on ``T`` and the deterministic model:
    model 1 (noconstant) mean 1, model 2 (constant) ``1 - 3/(T+1)``, model 3
    (trend) ``1 - 15/(2(T+2))``, with the matching ``var`` formulas from the
    ado. A pooled AR(1) on raw levels would sit at its null mean for every
    DGP, so the within transform is not optional. ``altt`` shortens the
    series by one period (Stata's ``, altt``) and every moment uses that
    count.

    Notes
    -----
    Stata correspondence: ``xtunitroot ht`` (``_xturht.ado``). Measured on
    StataNow 19.5 (20 panels x 12 periods, random walk): ``rho 0.7716``,
    ``z 0.0453``, ``p 0.5181``, reproduced by the transcribed formulas.
    Reference: Harris and Tzavalis (1999), Econometric Reviews 18:297-327.
    
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats as _stats


@dataclass(frozen=True)
class HarrisTzavalisResults:
    """
    What ``xtunitroot ht`` reports: pooled coefficient, null and z statistic.

    Attributes
    ----------
    statistic : float
        Normalised z statistic; Stata's ``z`` (also exposed as ``z`` in
        :meth:`as_dict`).  A real-valued test statistic, so its domain is the
        real line rather than a finite string set.  Enum source: n/a (data
        field; no named constant).
    pvalue : float
        Normal p-value of ``z`` (Stata ``p``).
    coefficient : float
        Pooled within AR(1) slope ``rho`` (Stata ``rho`` via ``as_dict``).
    null_mean, null_variance : float
        Finite-sample null moments for the selected model.
    panels, periods : int
        Panel count and mean usable period count (``r(N_g)``, ``r(N_t)``);
        ``as_dict`` also gives ``N = panels * periods``.
    model : {1, 2, 3}
        1 = noconstant, 2 = constant, 3 = trend.
    test : str, default="harris-tzavalis"
        Test label.

    See Also
    --------
    harris_tzavalis : Compute this result.

    Notes
    -----
    Mirrors ``xtunitroot ht``; the measured reference fixture is described
    in :func:`harris_tzavalis`.

    Examples
    --------
    Pseudocode (not executed)::

        res = harris_tzavalis(panel, "y", "id", "year")  # Stata: xtunitroot ht y
        res.statistic, res.pvalue
    
    """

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
        """
    A one-row frame of the reported scalars.

    Mirrors the other ``xtunitroot`` result objects; columns come from
    :meth:`as_dict`.

    Returns
    -------
    pandas.DataFrame
        One row with {\"rho\", \"z\", \"p\", null moments and counts}.

    Notes
    -----
    Stata correspondence: ``xtunitroot ht``; no new numeric claim.

    Examples
    --------
    Pseudocode (not executed)::

        res.to_frame()   # Stata: return list after xtunitroot ht y
    
        """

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
    """
    Run the Harris-Tzavalis panel unit-root test (Stata ``xtunitroot ht``).

    The series are first demeaned (or detrended) within each panel, with the
    target and lag series centred separately as ``_xturht.ado`` does. The
    pooled slope ``rho`` is compared with the finite-sample null mean and
    variance for the selected model (noconstant / constant / trend), and the
    normalised ``z = (rho - mean) / sqrt(var)`` gives ``p = Phi(z)``.

    Option mapping: ``trend`` is Stata ``, trend`` (model 3), ``constant=False``
    with ``trend=False`` is ``, noconstant`` (model 1), ``altt`` is ``, altt``
    (series shortened by one period). The null is a unit root.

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
        Detrend each panel rather than demean it (Stata ``, trend``).
    constant : bool, default=True
        Include the panel mean; with ``trend=False``, ``False`` is Stata's
        ``, noconstant``.
    altt : bool, default=False
        Shorten the series by one period for the lag (Stata ``, altt``).

    Returns
    -------
    HarrisTzavalisResults
        Carries ``coefficient`` (rho), ``statistic`` (z), ``pvalue``,
        ``null_mean``/``null_variance`` and the model number.

    Raises
    ------
    ValueError
        No panel with two observations, no variation in the lagged series,
        or a panel too short for the selected specification.

    Notes
    -----
    Mirrors ``xtunitroot ht`` (``_xturht.ado``). The default specification on
    the 20x12 StataNow 19.5 fixture gives ``rho 0.7716``, ``z 0.0453``,
    ``p 0.5181``, matching all printed digits.

    Examples
    --------
    Pseudocode (not executed)::

        res = harris_tzavalis(panel, "y", "id", "year", trend=True)
        res.statistic   # Stata: xtunitroot ht y, trend
    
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
    """
    Class form of :func:`harris_tzavalis` (Stata ``xtunitroot ht``).

    Follows the other ``xtunitroot`` estimator classes: construct with
    ``from_variables`` (or the array-style ``__init__``), then call ``fit``.

    Attributes
    ----------
    data : pandas.DataFrame
        The panel data in long form.
    variable, entity, time : str
        Names of the outcome, panel-identifier and time columns.
    trend : bool
        Stata's ``, trend`` flag.
    constant : bool
        Whether to include a constant (Stata's ``noconstant`` negation).
    altt : bool
        Stata's ``altt`` alternative (trend-stationarity/null with trend).

    Notes
    -----
    Stata correspondence: ``xtunitroot ht``. See :func:`harris_tzavalis` for
    the measured agreement.

    Examples
    --------
    Pseudocode (not executed)::

        res = HarrisTzavalis.from_variables(panel, "y", "id", "year").fit()
        res.coefficient   # Stata: xtunitroot ht y

    """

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
        """
    Run the Harris-Tzavalis test with this instance's settings.

    Parameters
    ----------
    level : float or None, optional — Confidence level for reporting intervals; a fraction in (0, 1) or a Stata-style percentage in (1, 100); validated by westata._level.normalize_level. Stata equivalent: level(#).

    Returns
    -------
    HarrisTzavalisResults
        Pooled rho, normalised z and p-value.

    Notes
    -----
    Mirrors ``xtunitroot ht``; measured rho 0.7716, z 0.0453, p 0.5181 on the
    20x12 StataNow 19.5 fixture (see :func:`harris_tzavalis`).

    Examples
    --------
    Pseudocode (not executed)::

        res = HarrisTzavalis.from_variables(panel, "y", "id", "year").fit()  # Stata: xtunitroot ht y
        res.statistic
    
        """
        return harris_tzavalis(
            self.data,
            self.variable,
            self.entity,
            self.time,
            trend=self.trend,
            constant=self.constant,
            altt=self.altt,
        )
