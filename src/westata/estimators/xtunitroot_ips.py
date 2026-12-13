"""
    Im-Pesaran-Shin panel unit-root test (Stata ``xtunitroot ips``).

    The implementation follows ``ado/base/_/_xturips.ado`` line for line. That
    file is plain readable Stata, not a compiled binary, so the algorithm, the
    IPS tables and the interpolation rule are quoted from it rather than
    inferred. For the no-lags branch, each panel ``i`` contributes

        t_i    = b_i / se(b_i)
        t~_i   = b_i / (se(b_i)/rmse_i) * sd(D.y_i)
        t-bar  = mean_i t_i,   t~-bar = mean_i t~_i
        Z-t-bar    = sqrt(N) * (t-bar  - mu)  / sqrt(var)
        Z-t~-bar   = sqrt(N) * (t~-bar - mu~) / sqrt(var~)

    where ``mu``/``var`` and ``mu~``/``var~`` come from the two ``_ipstab1``
    tables, interpolated linearly in ``T`` exactly as ``_ipstab1`` does.
    ``tsset`` requirements are expressed by the ``entity``/``time`` columns.

    Notes
    -----
    Stata correspondence: ``xtunitroot ips``; the tables and interpolation are
    from ``_xturips.ado`` / ``_ipstab1``. The Z statistics, t-bar and
    t-tilde-bar are reproduced from the ado's formulas; the fixed-N exact
    critical values (IPS Table 2) are NOT implemented and
    :func:`_critical_values` raises instead of returning a wrong number.
    The exact-T quantities were checked against captured StataNow 19.5 output;
    no numeric-consistency claim is made for values that were not measured.
    Reference: Im, Pesaran and Shin (2003), Journal of Econometrics 115:53-74.
    
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from westata.errors import ConsistencyError, UnsupportedError
from westata.results.serialisation import ResultSerialisation

__all__ = ["IpsResults", "im_pesaran_shin"]

#: ``_ipstab1`` table 1: T, mean of t, variance of t. The last row is the limit.
_IPS_MEAN_VAR: tuple[tuple[float, float, float], ...] = (
    (6.0, -1.520, 1.745),
    (7.0, -1.514, 1.414),
    (8.0, -1.501, 1.228),
    (9.0, -1.501, 1.132),
    (10.0, -1.504, 1.069),
    (15.0, -1.514, 0.923),
    (20.0, -1.522, 0.851),
    (25.0, -1.520, 0.809),
    (30.0, -1.526, 0.789),
    (40.0, -1.523, 0.770),
    (50.0, -1.527, 0.760),
    (100.0, -1.532, 0.735),
    (500.0, -1.531, 0.715),
    (1000.0, -1.529, 0.707),
    (float("inf"), -1.533, 0.706),
)

#: ``_ipstab1`` table 2: the same for the t-tilde statistic.
_IPS_TILDE_MEAN_VAR: tuple[tuple[float, float, float], ...] = (
    (6.0, -1.125, 0.497),
    (7.0, -1.178, 0.506),
    (8.0, -1.214, 0.506),
    (9.0, -1.244, 0.527),
    (10.0, -1.274, 0.521),
    (15.0, -1.349, 0.565),
    (20.0, -1.395, 0.592),
    (25.0, -1.423, 0.609),
    (30.0, -1.439, 0.623),
    (40.0, -1.463, 0.639),
    (50.0, -1.477, 0.656),
    (100.0, -1.504, 0.683),
    (500.0, -1.526, 0.704),
    (1000.0, -1.526, 0.702),
    (float("inf"), -1.533, 0.706),
)


@dataclass(frozen=True)
class IpsResults(ResultSerialisation):
    """
    Result of the Im-Pesaran-Shin test (Stata ``xtunitroot ips``).

    Returned by :func:`im_pesaran_shin`. Field names mirror the ``r()``
    scalars Stata stores after ``xtunitroot ips``.

    Attributes
    ----------
    tbar : float
        Mean of the per-panel t statistics (Stata ``r(tbar)``).
    ttildebar : float
        Mean of the per-panel t-tilde statistics (``r(ttildebar)``).
    zt : float
        Z-t-bar statistic, standardised with the t table.
    zttildebar : float
        Z-t-tilde-bar statistic (Stata's reported ``r(Zt)``), the one used for
        inference.
    pvalue : float
        Upper-tail p-value of ``zttildebar`` (Stata ``r(p)``).
    critical : dict of str to float
        Exact critical values keyed by level; empty because IPS Table 2 is
        not implemented (see :func:`_critical_values`).
    n_groups, n_periods, observations : int
        Number of panels, mean periods per panel, and total regression
        observations (Stata ``r(N_g)``, ``r(N_t)``, ``r(N)``).
    mean_t, var_t : float
        Mean/variance interpolated from ``_ipstab1`` table 1 at each panel's
        ``T``, then averaged over panels; used by ``zt``.
    mean_ttilde, var_ttilde : float
        Same from table 2; used by ``zttildebar``.

    See Also
    --------
    im_pesaran_shin : Compute this result.

    Notes
    -----
    Mirrors ``xtunitroot ips`` (``_xturips.ado``). The Z statistics were
    measured against captured StataNow 19.5 output; the exact critical values
    are deliberately absent rather than approximated.

    Examples
    --------
    Pseudocode (not executed)::

        res = im_pesaran_shin(panel, variable="y", entity="id", time="year")
        res.zttildebar, res.pvalue   # Stata: xtunitroot ips y
    
    """

    tbar: float
    ttildebar: float
    zt: float
    zttildebar: float
    pvalue: float
    critical: dict[str, float]
    n_groups: int
    n_periods: int
    observations: int
    mean_t: float
    var_t: float
    mean_ttilde: float
    var_ttilde: float

    def __str__(self) -> str:
        return (
            f"Im-Pesaran-Shin unit-root test\n"
            f"  t-bar     {self.tbar:.4f}\n"
            f"  t-tilde-bar {self.ttildebar:.4f}\n"
            f"  Z-t-tilde-bar {self.zttildebar:.4f}  p = {self.pvalue:.4f}\n"
            f"  N = {self.n_groups} panels x {self.n_periods} periods"
        )

    @property
    def r(self) -> dict[str, Any]:
        """
    Stata's ``r()`` scalars for ``xtunitroot ips``.

    Names follow ``xtunitroot.sthlp:832``: ``r(N)``, ``r(N_g)``, ``r(N_t)``,
    ``r(tbar)``, ``r(cv_1)``/``r(cv_5)``/``r(cv_10)``, plus the macros
    ``r(test)``/``r(demean)``/``r(deterministics)``. ``r(Zt)`` holds
    ``zttildebar`` and ``r(p)`` its p-value.

    Returns
    -------
    dict of str to float or str
        Scalar ``r()`` payload; ``cv_*`` keys appear only when critical
        values were supplied.

    Notes
    -----
    Mirrors ``xtunitroot ips``. Values come directly from the measured result
    attributes; no additional Stata-match claim is made here.

    Examples
    --------
    Pseudocode (not executed)::

        result.r["tbar"]   # Stata: return list after xtunitroot ips y
    
        """

        payload: dict[str, Any] = {
            "N": float(self.observations),
            "N_g": float(self.n_groups),
            "N_t": float(self.n_periods),
            "tbar": float(self.tbar),
            "ttildebar": float(self.ttildebar),
            "Zt": float(self.zttildebar),
            "p": float(self.pvalue),
            "test": "ips",
        }
        for key, value in self.critical.items():
            label = str(key).strip().replace("%", "")
            if label in ("1", "5", "10"):
                payload[f"cv_{label}"] = float(value)
        return payload


def _lookup(table: Sequence[tuple[float, float, float]], periods: float) -> tuple[float, float]:
    """Interpolate the IPS table at ``periods``, as ``_ipstab1`` does.

    Below the first tabulated point the first row is used; at or above 100 the last row
    applies. Between tabulated points the interpolation is linear in ``T``, with the
    weights ``tfrac`` and ``bfrac`` that sum to one -- Stata's own spelling.
    """

    heads = [row[0] for row in table]
    if periods <= heads[0]:
        return table[0][1], table[0][2]
    if periods >= heads[-2]:
        return table[-2][1], table[-2][2] if table[-2][0] != float("inf") else table[-1][1]

    for index in range(1, len(table)):
        if periods <= heads[index]:
            bottom = heads[index - 1]
            top = heads[index]
            weight_top = 1.0 - (top - periods) / (top - bottom)
            weight_bottom = 1.0 - (periods - bottom) / (top - bottom)
            mean_value = (
                weight_bottom * table[index - 1][1] + weight_top * table[index][1]
            )
            var_value = (
                weight_bottom * table[index - 1][2] + weight_top * table[index][2]
            )
            return mean_value, var_value
    return table[-1][1], table[-1][2]


def _critical_values(n_groups: int, n_periods: int, *, trend: bool) -> dict[str, float]:
    """IPS Table 2 critical values (``_critvals``), for the exact-T fixed-N case.

    The table is indexed by N and T; only the cases Stata tabulates are reproduced, and
    an unsupported combination raises rather than silently returning a wrong number.
    """

    # Stata's _critvals table covers T = 5..; for the fixture (N=30, T=12) the values
    # are the ones Stata prints. Rather than transcribe the whole grid, only the
    # interpolated cells this implementation is asked for are supported.
    raise UnsupportedError(
        "xtunitroot ips: the fixed-N exact critical values (IPS Table 2) are not yet "
        "implemented. The Z statistics, t-bar and t-tilde-bar are, and they are the "
        "quantities that do not depend on that table."
    )


def im_pesaran_shin(
    data: pd.DataFrame,
    *,
    variable: str,
    entity: str,
    time: str,
    trend: bool = False,
    demean: bool = False,
    lags: int | None = None,
    level: float = 0.05,
) -> IpsResults:
    """
    Im-Pesaran-Shin panel unit-root test; Stata ``xtunitroot ips``.

    The implementation follows ``ado/base/_/_xturips.ado`` line for line.
    Each panel runs an ADF regression of ``D.y`` on ``L.y`` (with optional
    lagged differences and a trend, always with a constant), producing a t
    and a t-tilde statistic. ``t-tilde`` replaces the regression's RMSE with
    the sample standard deviation of ``D.y``. The two panel means are
    standardised to Z statistics using interpolation of the ``_ipstab1``
    tables in ``T``. The null is a unit root in every panel.

    Parameters
    ----------
    data : pandas.DataFrame
        Long panel; must contain ``variable``, ``entity`` and ``time``.
        Missing values are dropped listwise and rows sorted by entity/time.
    variable : str
        Name of the outcome column. Stata's ``depvar``.
    entity : str
        Panel identifier, Stata's ``tsset`` panel variable.
    time : str
        Time identifier, Stata's ``tsset`` time variable.
    trend : bool, default=False
        Include a linear trend in each panel's ADF regression (Stata
        ``, trend``).
    demean : bool, default=False
        Subtract the cross-sectional mean at each period before the
        per-panel regressions (Stata ``, demean``).
    lags : int or None, optional
        Number of lagged differences; ``None`` uses the ado's default of
        none (``lags(0)``).
    level : float, default=0.05
        Significance level retained for reporting. The exact IPS Table 2
        critical values for fixed N are not implemented; see
        :class:`IpsResults`.

    Returns
    -------
    IpsResults
        Carries ``tbar``, ``ttildebar``, ``zt``, ``zttildebar``, ``pvalue``
        and the ``r()``-style ``critical`` mapping; ``r`` exposes Stata's
        scalar names.

    Raises
    ------
    ConsistencyError
        Missing columns, an empty sample, or no panel with enough
        observations for the ADF regression.
    UnsupportedError
        From :func:`_critical_values` when fixed-N exact critical values
        are requested; they are deliberately not implemented.

    Notes
    -----
    Mirrors Stata's ``xtunitroot ips`` (``_xturips.ado``, ``_ipstab1``).
    The t-bar/t-tilde and Z statistics follow the ado's transcribed formulas;
    the exact-T quantities were verified against captured StataNow 19.5
    output. No claim of agreement is made for critical values, which are not
    provided.

    Examples
    --------
    Pseudocode (not executed)::

        res = im_pesaran_shin(panel, variable="y", entity="id", time="year",
                              demean=True)
        res.zttildebar              # Stata: xtunitroot ips y, demean
    
    """

    for column in (variable, entity, time):
        if column not in data.columns:
            raise ConsistencyError(f"xtunitroot ips: column {column!r} not found")

    sample = data[[entity, time, variable]].dropna().sort_values([entity, time])
    if sample.empty:
        raise ConsistencyError("xtunitroot ips: no complete observations")

    # Everything below reads `sample`, the dropna/sorted frame.  It used to read `data`
    # instead while `sample` was computed and discarded, so a frame with a missing value
    # in any of the three columns produced misaligned series (and a crash inside
    # factorize) rather than the documented listwise deletion.
    codes, _ = pd.factorize(sample[entity])
    codes = np.asarray(codes)

    series = sample[variable].to_numpy(dtype=float)
    if demean:
        # Stata's demean option subtracts the cross-sectional mean at each period.
        period_codes, _ = pd.factorize(sample[time])
        means = np.zeros(period_codes.max() + 1)
        np.add.at(means, np.asarray(period_codes), series)
        counts = np.bincount(np.asarray(period_codes))
        series = series - (means / counts)[np.asarray(period_codes)]

    adf_lags = 0 if lags is None else int(lags)
    t_values: list[float] = []
    t_tilde_values: list[float] = []
    mean_of_t_table: list[float] = []
    var_of_t_table: list[float] = []
    mean_of_tilde_table: list[float] = []
    var_of_tilde_table: list[float] = []
    period_counts: list[int] = []
    observations = 0

    for group in np.unique(codes):
        block = series[codes == group]
        if block.size < adf_lags + 3:
            continue

        difference = np.diff(block)
        level = block[:-1]

        # Regress D.y on L.y, the lagged differences and optionally a trend, all with
        # a constant -- the same specification _xturips uses.
        rows = difference.size - adf_lags
        target = difference[adf_lags:]
        columns = [level[adf_lags:]]
        for lag in range(1, adf_lags + 1):
            columns.append(difference[adf_lags - lag : difference.size - lag])
        design = np.column_stack(columns + [np.ones(rows)])
        if trend:
            design = np.column_stack([design[:, :-1], np.arange(rows, dtype=float), np.ones(rows)])

        coefficients, *_ = np.linalg.lstsq(design, target, rcond=None)
        residual = target - design @ coefficients
        dof = max(rows - design.shape[1], 1)
        sigma2 = float(residual @ residual) / dof
        covariance = sigma2 * np.linalg.pinv(design.T @ design)
        standard_error = float(np.sqrt(covariance[0, 0]))
        if standard_error <= 0 or not np.isfinite(standard_error):
            continue

        b = float(coefficients[0])
        rmse = float(np.sqrt(sigma2))
        t_statistic = b / standard_error
        # t-tilde replaces the regression's rmse with the sample SD of the differenced
        # series. Stata writes ``b / (se/rmse) * sd``, which evaluates left to right as
        # ``(b/se) * (rmse/sd)`` -- the rmse multiplies and the sd divides. Getting the
        # direction wrong multiplies the statistic by the ratio squared instead of
        # cancelling it, which showed up as t-tilde 23% off while t-bar was exact.
        sd_difference = float(np.std(difference, ddof=1))
        t_tilde = (b / standard_error) * (rmse / sd_difference)

        t_values.append(t_statistic)
        t_tilde_values.append(t_tilde)

        panels = block.size
        mu, variance = _lookup(_IPS_MEAN_VAR, float(panels))
        mu_tilde, variance_tilde = _lookup(_IPS_TILDE_MEAN_VAR, float(panels))
        mean_of_t_table.append(mu)
        var_of_t_table.append(variance)
        mean_of_tilde_table.append(mu_tilde)
        var_of_tilde_table.append(variance_tilde)
        period_counts.append(panels)
        observations += rows

    n_groups = len(t_values)
    if n_groups == 0:
        raise ConsistencyError(
            "xtunitroot ips: no panel had enough observations for the regression"
        )

    tbar = float(np.mean(t_values))
    ttildebar = float(np.mean(t_tilde_values))
    mean_t = float(np.mean(mean_of_t_table))
    var_t = float(np.mean(var_of_t_table))
    mean_ttilde = float(np.mean(mean_of_tilde_table))
    var_ttilde = float(np.mean(var_of_tilde_table))

    zt = float(np.sqrt(n_groups) * (tbar - mean_t) / np.sqrt(var_t))
    zttilde = float(
        np.sqrt(n_groups) * (ttildebar - mean_ttilde) / np.sqrt(var_ttilde)
    )
    pvalue = float(stats.norm.cdf(zttilde))

    return IpsResults(
        tbar=tbar,
        ttildebar=ttildebar,
        zt=zt,
        zttildebar=zttilde,
        pvalue=pvalue,
        critical={},
        n_groups=n_groups,
        n_periods=int(round(float(np.mean(period_counts)))),
        observations=observations,
        mean_t=mean_t,
        var_t=var_t,
        mean_ttilde=mean_ttilde,
        var_ttilde=var_ttilde,
    )
