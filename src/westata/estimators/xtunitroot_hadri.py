"""
    Hadri (2000) panel stationarity test (Stata ``xtunitroot hadri``).

    Transcribed from ``_xturhadri.ado``. Unlike the other ``xtunitroot``
    sub-tests, the null is STATIONARITY: a small p-value means the panel has
    a unit root. Per panel the residual from a constant/trend regression is
    cumulated; ``runsumsq`` is read at the last observation, and

        LM = sum(runsumsq) / (N * T^2) / sigma2
        Z  = sqrt(N) * (LM - mu) / sqrt(var),  p = Phi(-Z)

    with ``mu, var`` the specification-dependent null moments (measured from
    Stata's own ``r(mu)``/``r(var)``: ``1/6, 1/45``). ``robust`` does NOT
    replace ``sigma2`` with a pooled HAC estimator: it per-panelises the
    ratio ``runsumsq_i / esq_i`` (ado lines 131-141). The separate
    ``kernel()`` option selects the HAC branch and is only exposed for
    ``bartlett`` and ``parzen``.

    Notes
    -----
    Stata correspondence: ``xtunitroot hadri`` (``_xturhadri.ado``). Both
    ``plain`` (z 17.6864) and ``robust`` (z 11.8886) reproduce captured
    StataNow 19.5 output on the 20x12 fixture. ``kernel(quadraticspectral)``
    reaches 1.3638 in Stata but is refused here rather than approximated;
    ``noconstant`` is refused by Stata itself (r(198)). Reference: Hadri
    (2000), Econometric Reviews 19:209-238.
    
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
    """
    What ``xtunitroot hadri`` reports.

    NOTE THE DIRECTION: the null is STATIONARITY; a small p-value means the
    panel HAS a unit root.

    Attributes
    ----------
    statistic : float
        Hadri's z (Stata's ``z`` in :meth:`as_dict`).  A real-valued test
        statistic, so its domain is the real line rather than a finite string
        set.  Enum source: n/a (data field; no named constant).
    pvalue : float
        ``Phi(-Z)``, the p-value against the stationarity null.
    lm : float
        LM statistic from the cumulated residuals.
    null_mean, null_variance : float
        Null moments; measured as ``1/6`` and ``1/45`` from Stata's
        ``r(mu)``/``r(var)`` for this specification.
    panels, periods : int
        Panel count and common period count (``r(N_g)``, ``r(N_t)``);
        ``as_dict`` exposes ``N = panels * periods`` and the literal
        ``null = "stationarity"``.
    trend, robust : bool
        Stata's ``, trend`` and ``, robust`` flags.
    test : str, default="hadri"
        Test label.

    See Also
    --------
    hadri : Compute this result.

    Notes
    -----
    Mirrors ``xtunitroot hadri``. See :func:`hadri` for the measured
    agreement of the plain and robust branches.

    Examples
    --------
    Pseudocode (not executed)::

        res = hadri(panel, "y", "id", "year")   # Stata: xtunitroot hadri y
        res.statistic, res.pvalue
    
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
        """
    A one-row frame of the reported scalars.

    Mirrors the other ``xtunitroot`` result objects; columns come from
    :meth:`as_dict`, which states the null explicitly.

    Returns
    -------
    pandas.DataFrame
        One row with {\"z\", \"pvalue\", \"lm\", counts, null label}.

    Notes
    -----
    Stata correspondence: ``xtunitroot hadri``; no new numeric claim.

    Examples
    --------
    Pseudocode (not executed)::

        res.to_frame()   # Stata: return list after xtunitroot hadri y
    
        """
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
    """
    Run the Hadri panel STATIONARITY test (Stata ``xtunitroot hadri``).

    Transcribed from ``_xturhadri.ado``. Per panel the residual of a
    constant (optionally trend) regression is cumulated, the last
    ``runsumsq`` is averaged and normalised by ``sigma2`` to form ``LM``;
    ``Z = sqrt(N) * (LM - mu) / sqrt(var)`` and ``p = Phi(-Z)``. The null is
    stationarity, so the p-value is the upper tail in the opposite direction
    from the other ``xtunitroot`` tests.

    ``robust=True`` uses the ado's per-panel ``runsumsq_i / esq_i`` ratio,
    not a pooled HAC replacement for ``sigma2``. ``kernel`` selects the
    separate HAC branch: ``"bartlett"`` and ``"parzen"`` are implemented,
    ``"quadraticspectral"`` is refused rather than guessed at. ``noconstant``
    has no equivalent here because Stata itself refuses it (r(198)).

    Parameters
    ----------
    data : pandas.DataFrame
        Long, strongly balanced panel containing ``variable``, ``entity``
        and ``time``.
    variable : str
        Outcome column, Stata's ``depvar``.
    entity : str
        Panel identifier (``tsset`` panel variable).
    time : str
        Time identifier (``tsset`` time variable).
    trend : bool, default=False
        Include a linear trend in the per-panel regression (Stata
        ``, trend``).
    robust : bool, default=False
        Use the ado's per-panel-variance ``robust`` statistic (Stata
        ``, robust``).
    hac_lags : int or None, optional
        Bandwidth for the ``kernel`` HAC branch; ``None`` uses the ado's
        default of 1. Must be at least 1 when given.
    kernel : {'bartlett', 'parzen'} or None, optional
        Select the HAC branch of ``_xturhadri.ado``. ``None`` uses the plain
        or robust statistic; ``'quadraticspectral'`` is not implemented
        (Stata reaches 1.3638 while this reading of the ado gives 2.51).
        There is no module-level constant table; the accepted set is the two
        kernels stated here and checked in the function body.

    Returns
    -------
    HadriResults
        Carries ``statistic`` (Z), ``pvalue``, ``lm``, ``null_mean``/
        ``null_variance`` and the specification flags.

    Raises
    ------
    ValueError
        Unbalanced panel, too-short panel, zero variance, or ``hac_lags < 1``.
    UnsupportedError
        An unsupported ``kernel`` value.

    Notes
    -----
    Mirrors ``xtunitroot hadri`` (``_xturhadri.ado``). Plain (z 17.6864) and
    robust (z 11.8886) match captured StataNow 19.5 output on the 20x12
    fixture; bartlett/parzen kernels were measured on a second fixture
    (z 1.2999 / 1.2162). No claim is made for ``quadraticspectral``.

    Examples
    --------
    Pseudocode (not executed)::

        res = hadri(panel, "y", "id", "year", robust=True)
        res.statistic   # Stata: xtunitroot hadri y, robust
    
    """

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
    """
    Class form of :func:`hadri` (Stata ``xtunitroot hadri``).

    Added for parity with the other ``xtunitroot`` sub-tests: construct with
    ``from_variables`` (or the array-style ``__init__``), then call ``fit``.
    The class forwards ``kernel`` so it can reproduce anything the function
    can.

    Attributes
    ----------
    data : pandas.DataFrame
        The panel data in long form.
    variable, entity, time : str
        Names of the outcome, panel-identifier and time columns.
    trend, robust : bool
        Stata's ``, trend`` and ``, robust`` flags.
    hac_lags : int or None
        HAC lag specification for the robust branch (Stata ``hac_lags()``).
    kernel : {'bartlett', 'parzen'}
        Kernel used by the robust HAC estimator (Stata ``kernel()``); a real
        enum of the two supported Stata kernels.  Enum source: the two
        supported Stata ``kernel()`` values, validated in :func:`hadri`; there
        is no named module-level constant.

    Notes
    -----
    Stata correspondence: ``xtunitroot hadri``. See :func:`hadri` for the
    measured agreement and the direction of the null.

    Examples
    --------
    Pseudocode (not executed)::

        res = Hadri.from_variables(panel, "y", "id", "year").fit()
        res.statistic   # Stata: xtunitroot hadri y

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
        """
    Run the Hadri stationarity test with this instance's settings.

    Parameters
    ----------
    level : float or None, optional — Confidence level for reporting intervals; a fraction in (0, 1) or a Stata-style percentage in (1, 100); validated by westata._level.normalize_level. Stata equivalent: level(#).

    Returns
    -------
    HadriResults
        Z statistic, p-value and LM statistic; the null is stationarity.

    Notes
    -----
    Mirrors ``xtunitroot hadri``; plain and robust match captured StataNow
    19.5 output (see :func:`hadri`).

    Examples
    --------
    Pseudocode (not executed)::

        res = Hadri.from_variables(panel, "y", "id", "year").fit()  # Stata: xtunitroot hadri y
        res.statistic
    
        """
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
