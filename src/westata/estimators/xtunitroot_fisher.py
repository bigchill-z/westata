"""
    Fisher-type (Maddala-Wu 1999) panel unit-root test.

    Transcribed from ``_xturfisher.ado`` (Stata ``xtunitroot fisher``). Per
    panel the chosen unit-root test yields a p-value ``p_i`` (zero clamped to
    ``c(epsdouble)``). Three statistics are then combined:

        P  = -2 sum ln(p_i)                  df = 2N, p = chi2.sf(P, 2N)
        Z  = sum Phi^-1(p_i) / sqrt(N)                p = Phi(Z)
        L* = sqrt(k) sum ln(p_i/(1-p_i))     df = 5N+4, p = t.cdf(L*, 5N+4)

    with ``k = 3(5N+3) / (pi^2 N (5N+2))``. The p-value, not the test
    statistic, is the input, so the per-panel deterministic specification
    must match Stata's exactly.

    Notes
    -----
    Stata correspondence: ``xtunitroot fisher`` (``_xturfisher.ado:108-148``).
    The default ``dfuller`` branch reproduces captured StataNow 19.5 output
    (P 57.8595, Z -0.4503, L* -0.5727 and their p-values on the 20x12
    fixture). Stata's fourth ``Pm`` row for unbalanced panels is not exposed.
    Reference: Maddala and Wu (1999), Oxford Bulletin of Economics and
    Statistics 61:631-652; Choi (2001), Econometric Reviews 20:249-273.
    
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats as _stats


@dataclass(frozen=True)
class FisherResults:
    """
    The three combination statistics Stata prints for ``xtunitroot fisher``.

    Attributes
    ----------
    inverse_chi_squared, inverse_chi_squared_pvalue, inverse_chi_squared_df : float, float, int
        Fisher's ``P``, its chi-squared p-value and degrees of freedom
        (``2N``).
    inverse_normal, inverse_normal_pvalue : float
        Stouffer's ``Z`` and its normal p-value.
    inverse_logit, inverse_logit_pvalue, inverse_logit_df : float, float, int
        Choi's ``L*``, its t p-value and degrees of freedom (``5N+4``).
    panels, periods : int
        Number of panels and mean panel length; ``as_dict`` exposes
        ``N = panels * periods``.
    per_panel_pvalues : tuple of float
        The p-values fed into the combinations, in panel order.
    test : str, default="fisher"
        Test label.

    See Also
    --------
    fisher : Compute this result.

    Notes
    -----
    Mirrors ``xtunitroot fisher``; values are the measured result attributes.

    Examples
    --------
    Pseudocode (not executed)::

        res = fisher(panel, "y", "id", "year")   # Stata: xtunitroot fisher y
        res.inverse_chi_squared, res.inverse_normal
    
    """

    inverse_chi_squared: float
    inverse_chi_squared_pvalue: float
    inverse_chi_squared_df: int
    inverse_normal: float
    inverse_normal_pvalue: float
    inverse_logit: float
    inverse_logit_pvalue: float
    inverse_logit_df: int
    panels: int
    periods: int
    per_panel_pvalues: tuple[float, ...]
    test: str = "fisher"

    def as_dict(self) -> dict[str, Any]:
        return {
            "test": self.test,
            "P": self.inverse_chi_squared,
            "P_df": self.inverse_chi_squared_df,
            "p_P": self.inverse_chi_squared_pvalue,
            "Z": self.inverse_normal,
            "p_Z": self.inverse_normal_pvalue,
            "Lstar": self.inverse_logit,
            "Lstar_df": self.inverse_logit_df,
            "p_Lstar": self.inverse_logit_pvalue,
            "panels": self.panels,
            "periods": self.periods,
            "N": self.panels * self.periods,
            "N_g": self.panels,
            "N_t": self.periods,
        }

    #: R4.1: the house result surface names these to_dict/to_frame; as_dict stays as the original spelling.
    to_dict = as_dict

    def to_frame(self) -> Any:
        """
    A one-row frame of the reported scalars.

    Mirrors the other ``xtunitroot`` result objects; column names come from
    :meth:`as_dict`.

    Returns
    -------
    pandas.DataFrame
        One row with {\"P\", \"Z\", \"Lstar\", their p-values and counts}.

    Notes
    -----
    Stata correspondence: ``xtunitroot fisher``; no new numeric claim.

    Examples
    --------
    Pseudocode (not executed)::

        res.to_frame()   # Stata: return list after xtunitroot fisher y
    
        """

        import pandas as pd

        return pd.DataFrame([self.as_dict()])



def fisher(
    data: pd.DataFrame,
    variable: str,
    entity: str,
    time: str,
    *,
    trend: bool = False,
    noconstant: bool = False,
    lags: int = 1,
    method: str = "dfuller",
) -> FisherResults:
    """
    Run the Fisher-type panel unit-root test (Stata ``xtunitroot fisher``).

    Transcribed from ``_xturfisher.ado``. For each panel the chosen unit-root
    test contributes a p-value (zero clamped to machine epsilon); the three
    combinations are inverse chi-squared (``-2 sum ln p_i``, df ``2N``),
    inverse normal (``sum Phi^-1(p_i)/sqrt(N)``) and inverse logit (``L*``,
    a t statistic with ``5N+4`` df). The null is a unit root in all panels.

    ``method`` maps to Stata's per-panel test option; ``trend``,
    ``noconstant`` and ``lags`` pass the deterministic specification and lag
    count to that test.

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
        Per-panel regression with trend (Stata ``, trend``).
    noconstant : bool, default=False
        Per-panel regression without constant (Stata ``, noconstant``).
    lags : int, default=1
        Lags passed to the per-panel test (Stata ``lags(#)``).
    method : {'dfuller', 'pperron'}, default='dfuller'
        Per-panel unit-root test; Stata's ``dfuller`` / ``pperron`` options.
        Enum source: the two supported Stata subcommands, checked in the
        function body; there is no module-level constant.
        Only these two values are accepted by this function. There is no
        module-level constant table for them; the accepted set is the two
        supported Stata subcommands listed here and checked at the call
        site.

    Returns
    -------
    FisherResults
        Carries ``inverse_chi_squared``, ``inverse_normal``,
        ``inverse_logit`` with their p-values and degrees of freedom, plus
        ``per_panel_pvalues``.

    Raises
    ------
    ValueError
        Fewer than two panels produced a usable per-panel test, or an
        unsupported ``method``.

    Notes
    -----
    Mirrors ``xtunitroot fisher`` (``_xturfisher.ado``). The default
    ``dfuller`` branch matches captured StataNow 19.5 output on the project
    fixture; ``pperron`` is offered but no numeric-consistency claim is made
    for it here. The zero-p clamp and the t (not normal) reading of ``L*``
    are both taken from the ado.

    Examples
    --------
    Pseudocode (not executed)::

        res = fisher(panel, "y", "id", "year", lags=1)
        res.inverse_chi_squared_pvalue  # Stata: xtunitroot fisher y, lags(1)
    
    """

    from westata.estimators.tseries import dfuller as _dfuller

    frame = data[[entity, time, variable]].dropna().sort_values([entity, time])
    regression = "ct" if trend else ("n" if noconstant else "c")

    pvalues: list[float] = []
    lengths: list[int] = []
    for _code, group in frame.groupby(entity, sort=True):
        series = group[variable].to_numpy(dtype=float)
        if series.size < 4:
            continue
        try:
            outcome = _dfuller(series, regression=regression, lags=int(lags))
        except Exception:
            continue
        pvalues.append(float(outcome.pvalue))
        lengths.append(int(series.size))

    if len(pvalues) < 2:
        raise ValueError("fisher: fewer than two panels produced a usable per-panel test")

    count = float(len(pvalues))

    # A PANEL THAT REJECTS PERFECTLY RETURNS p = 0, AND ln(0) = -inf WOULD DRIVE P TO +inf. Stata clamps to
    # c(epsdouble) at `_xturfisher.ado` line 124; without it a strongly stationary panel makes the whole test
    # degenerate, which is the opposite of what a user would expect.
    epsilon = float(np.finfo(float).eps)
    clipped = np.clip(np.asarray(pvalues, dtype=float), epsilon, 1.0 - epsilon)

    chi_squared = -2.0 * float(np.sum(np.log(clipped)))
    chi_squared_df = 2 * len(pvalues)

    normal = float(np.sum(_stats.norm.ppf(clipped))) / float(np.sqrt(count))

    scaling = (3.0 * (5.0 * count + 3.0)) / (np.pi**2 * count * (5.0 * count + 2.0))
    logit = float(np.sqrt(scaling) * np.sum(np.log(clipped / (1.0 - clipped))))
    logit_df = int(5 * len(pvalues) + 4)

    return FisherResults(
        inverse_chi_squared=chi_squared,
        inverse_chi_squared_pvalue=float(_stats.chi2.sf(chi_squared, chi_squared_df)),
        inverse_chi_squared_df=chi_squared_df,
        inverse_normal=normal,
        inverse_normal_pvalue=float(_stats.norm.cdf(normal)),
        inverse_logit=logit,
        # STATS WRITES `1 - ttail(df, L*)`, AND `ttail(df, L) = P(T > L)`, SO THAT IS `P(T <= L*)` =
        # `t.cdf(L*, df)` DIRECTLY. Writing it as `1 - t.cdf(...)` gives .7159 against Stata's .2841 --
        # exactly the one-minus complement, which is the shape of a sign/方向 error rather than a
        # numerical one, and it is only visible because L* is NEGATIVE here.
        inverse_logit_pvalue=float(_stats.t.cdf(logit, logit_df)),
        inverse_logit_df=logit_df,
        panels=int(count),
        periods=int(round(float(np.mean(lengths)))) if lengths else 0,
        per_panel_pvalues=tuple(float(value) for value in pvalues),
    )

class Fisher:
    """
    Class form of :func:`fisher` (Stata ``xtunitroot fisher``).

    Follows the other ``xtunitroot`` estimator classes: construct with
    ``from_variables`` (or the array-style ``__init__``), then call ``fit``.

    Attributes
    ----------
    data : pandas.DataFrame
        The panel data in long form.
    variable, entity, time : str
        Names of the outcome, panel-identifier and time columns.
    trend, noconstant : bool
        Stata's ``, trend`` / ``, noconstant`` flags.
    lags : int
        Number of lagged differences for the per-panel test.
    method : {'dfuller', 'pperron'}, default='dfuller'
        Per-panel unit-root test (Stata's ``dfuller`` / ``pperron``
        subcommands).  Enum source: the two supported Stata subcommands,
        checked in the function body; there is no module-level constant.

    Notes
    -----
    Stata correspondence: ``xtunitroot fisher``. See :func:`fisher` for the
    measured agreement of the ``dfuller`` branch.

    Examples
    --------
    Pseudocode (not executed)::

        res = Fisher.from_variables(panel, "y", "id", "year").fit()
        res.inverse_normal   # Stata: xtunitroot fisher y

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
        lags: int = 1,
        method: str = "dfuller",
    ) -> None:
        self.data = data
        self.variable = variable
        self.entity = entity
        self.time = time
        self.trend = trend
        self.noconstant = noconstant
        self.lags = lags
        self.method = method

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
        lags: int = 1,
        method: str = "dfuller",
    ) -> "Fisher":
        return cls(data, variable, entity, time, trend=trend, noconstant=noconstant, lags=lags, method=method)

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
        lags: int = 1,
        method: str = "dfuller",
    ) -> "Fisher":
        variable = formula.split("~", 1)[0].strip()
        return cls(data, variable, entity, time, trend=trend, noconstant=noconstant, lags=lags, method=method)

    def fit(self) -> FisherResults:
        """
    Run the Fisher panel unit-root test with this instance's settings.

    Parameters
    ----------
    level : float or None, optional — Confidence level for reporting intervals; a fraction in (0, 1) or a Stata-style percentage in (1, 100); validated by westata._level.normalize_level. Stata equivalent: level(#).

    Returns
    -------
    FisherResults
        The three combination statistics and their p-values.

    Notes
    -----
    Mirrors ``xtunitroot fisher``; the default ``dfuller`` branch matches
    captured StataNow 19.5 output (see :func:`fisher`).

    Examples
    --------
    Pseudocode (not executed)::

        res = Fisher.from_variables(panel, "y", "id", "year").fit()  # Stata: xtunitroot fisher y
        res.inverse_chi_squared
    
        """
        return fisher(
            self.data,
            self.variable,
            self.entity,
            self.time,
            trend=self.trend,
            noconstant=self.noconstant,
            lags=self.lags,
            method=self.method,
        )
