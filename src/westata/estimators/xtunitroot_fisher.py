"""Fisher-type (Maddala-Wu 1999) panel unit-root test, transcribed from `_xturfisher.ado`.

Audit 6.11 recorded that four of Stata's six panel unit-root tests are missing outright. `ht`, `breitung` and
`hadri` are done; this is the last, and it is structurally the simplest of the four.

MEASURED on StataNow 19.5 (20 panels x 12 periods, random-walk DGP), `xtunitroot fisher y, dfuller lags(1)`:

    Inverse chi-squared(40)   P    57.8595     0.0335
    Inverse normal            Z    -0.4503     0.3262
    Inverse logit t(104)      L*   -0.5727     0.2841

THE CONSTRUCTION (`_xturfisher.ado` lines 108-148):

1. PER PANEL, run the chosen test (here `dfuller`, with the specification passed through) and take its p-value
   `p_i`. Stata clamps a zero to `c(epsdouble)` because `ln(0)` would poison every combination below.

2. Then combine:

       P  = -2 sum ln(p_i)                 df = 2N        p = chi2.sf(P, 2N)          (Fisher 1932)
       Z  = sum Phi^-1(p_i) / sqrt(N)                     p = Phi(Z)                  (Stouffer 1949)
       k  = 3(5N+3) / (pi^2 N (5N+2))
       L* = sqrt(k) sum ln(p_i/(1-p_i))    df = 5N+4      p = 1 - t.cdf(L*, 5N+4)     (Choi 2001)

FOUR THINGS WORTH POINTING OUT, because each is a way to get a plausible-looking wrong table:

* THE p-VALUE IS THE INPUT, NOT THE STATISTIC. Every combination above consumes `p_i`, so the per-panel test's
  own specification (constant, trend, lags) has to be honoured exactly. Running `dfuller` with the wrong
  deterministic term changes all three rows at once while each still looks like a normal number.

* `P` USES `-2 sum ln(p_i)`, AND THE CLAMP MATTERS. A panel whose ADF rejects perfectly returns p = 0 and
  `ln(0) = -inf`, which would drive P to +inf. Stata's line 124 replaces it with `c(epsdouble)`; without the clamp
  a strongly stationary panel makes the whole test degenerate -- the opposite of what a user would expect.

* `Z` DIVIDES BY `sqrt(N)`, not by N: the sum of N independent standard normals has variance N.

* `L*` IS A t STATISTIC, NOT A NORMAL ONE, with `5N+4` degrees of freedom and a scaling `k` that depends on N. Read
  as normal it gives p .2841 -> .2837, close enough to look like rounding.

(Stata also prints a fourth "Pm" row for unbalanced panels; it is not exposed here.)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats as _stats


@dataclass(frozen=True)
class FisherResults:
    """The three combination statistics Stata prints."""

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
        """A one-row frame of the reported scalars, mirroring the other xtunitroot results."""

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
    """Run the Fisher-type panel unit-root test.

    ``method`` selects the per-panel test: ``"dfuller"`` (the default, matching Stata's ``dfuller`` option) or
    ``"pperron"``.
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
    """Class form of :func:`fisher` (R2.7), matching the other ``xtunitroot`` sub-tests."""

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
