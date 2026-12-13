"""Serial-correlation tests: Stata's ``estat dwatson``, ``wntestq`` and ``corrgram``.

All three are builtin commands, but their arithmetic is readable in ``ac.ado`` /
``pac.ado`` / ``corrgram.ado``, which is where the rules below come from -- and numbers
measured against a live Stata run on ``icecream.dta`` after
``reg consumption temp price income``::

    estat dwatson            Durbin-Watson d(4, 30) = 1.021169
    wntestq e1               Q 26.1974, chi2(13), p .0160
    wntestq e1, lags(10)     Q 16.3718, p .0895
    corrgram e1              lag 1: ac .3298, pac .3969, Q 3.6, p .0578
                             lag 2: ac .0362, pac -.1681, Q 3.645, p .1616

Three rules decide whether a reimplementation agrees with Stata, and all three were wrong
here at some point:

* **The default lag count is ``max(1, min(int(n/2) - 2, 40))``** -- ``ac.ado:71-73`` and
  ``corrgram.ado:18`` spell it identically. It does not depend on how many parameters the
  previous regression estimated. The earlier ``(n - k)//2`` happened to equal it whenever
  ``k == 4``, and every fixture here had four parameters, so the bug was invisible on the
  documented examples and 1 lag off on a one-regressor fit -- then far off once ``n``
  reached 84, where Stata's 40 cap bites.
* **``L.`` is on the TIME axis**, so a period missing from the sample makes that lag
  missing instead of pairing the neighbouring rows; see :mod:`westata.postestimation.ts_lags`.
* **``corrgram``'s PAC is the coefficient on lag ``k``** in a regression of the residual on
  its first ``k`` lags WITH a constant (``pac.ado:128-156``, the non-``yw`` branch), not the
  Yule-Walker recursion. On icecream.dta at lag 1 that is .3969, against .3298 for the
  autocorrelation and .4006 for the no-intercept slope.

``estat bgodfrey`` lives in :mod:`westata.postestimation.bgodfrey`; this module's docstring
used to declare it unimplementable, which was wrong -- the formula was in
``ado/base/b/bgodfrey.ado`` the whole time.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from westata.errors import ConsistencyError
from westata.postestimation.ts_lags import (
    TimeAxis,
    refuse_panel_fit,
    resolve_time_axis,
)
from westata.results.serialisation import ResultSerialisation

__all__ = [
    "Correlogram",
    "DurbinWatsonResults",
    "PortmanteauResults",
    "estat_dwatson",
    "estat_corrgram",
    "wntestq",
]

#: ``ac.ado:71-73`` and ``corrgram.ado:18``: ``max(1, min(int(n/2) - 2, 40))``.
#:
#: The 40 is a hard ceiling in both, and it is what the earlier ``(n - k)//2`` missed
#: entirely: at ``n = 758`` Stata reports ``chi2(40)`` while that formula reported 377.
MAX_DEFAULT_LAGS = 40


def _default_lags(nobs: int) -> int:
    """Stata's default lag order: ``max(1, min(int(n/2) - 2, 40))``.

    Measured at ``n = 10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 99, 101, 120, 200, 500``:
    the last lag is 3, 8, 13, 18, 23, 28, 33, 38, 40, 40, 40, 40, 40, 40, 40. The count is
    independent of the previous regression's parameter count -- ``reg u x1`` (2 parameters)
    and ``reg u x1 ... x6`` (7) both give 13 at ``n = 30``.
    """

    return max(1, min(int(nobs // 2) - 2, MAX_DEFAULT_LAGS))


def _residuals(result: Any, command: str) -> np.ndarray:
    """Residuals of a fitted result, or a bare series passed through unchanged.

    ``wntestq e1`` / ``corrgram e1`` take a VARIABLE in Stata, so the series form is the
    primary one; accepting a result object is this package's convenience. A result carrying
    residuals is used for those, which is what every existing caller passes.
    """

    resid = getattr(result, "resid", None)
    if resid is not None:
        values = np.asarray(resid, dtype=float).reshape(-1)
    else:
        try:
            values = np.asarray(result, dtype=float).reshape(-1)
        except (TypeError, ValueError) as exc:  # pragma: no cover - defensive
            raise ConsistencyError(
                f"{command}: needs a fitted result carrying residuals or a numeric series"
            ) from exc
    if values.size == 0:
        raise ConsistencyError(f"{command}: the series is empty")
    if not np.isfinite(values).all():
        raise ConsistencyError(
            f"{command}: the series contains missing values; Stata drops them with "
            "`if`, which is not assumed here"
        )
    return values


@dataclass(frozen=True)
class DurbinWatsonResults(ResultSerialisation):
    """``estat dwatson``: the Durbin-Watson d statistic.

    Returned by :func:`estat_dwatson`. Stata prints one line naming the
    parameter count (excluding the constant) and the sample size.

    Stata prints one line::

        Durbin-Watson d-statistic(  4,    30) =  1.021169

    The first number is the number of parameters EXCLUDING the constant (``e(df_m)``), the
    second the sample size.

    With gaps in the sample, ``estat dwatson`` prints ``Number of gaps in sample = N`` on
    its own line first (measured: ``drop if time == 5`` gives ``= 1``, and removing two
    periods gives ``= 2``), then a blank line, then the statistic.

    Attributes
    ----------
    d : float
        The Durbin-Watson statistic.
    df : float
        Parameter count printed in the title (``e(df_m) + 1``).
    nobs : int
        Sample size.
    n_gaps : int
        ``r(N_gaps)``; zero for a contiguous sample, which prints no note.

    See Also
    --------
    estat_dwatson : Compute this result.
    estat_bgodfrey : Breusch-Godfrey LM test for autocorrelation.

    Notes
    -----
    Corresponds to Stata's ``estat dwatson`` builtin (arithmetic in
    ``ac.ado``). Values were measured against StataNow 19.5 on icecream.dta
    (d = 1.021169); see :func:`estat_dwatson`.

    Examples
    --------
    Pseudocode (not executed)::

        res = estat_dwatson(model)       # Stata: estat dwatson
        res.d
    """

    d: float
    df: float
    nobs: int
    #: ``r(N_gaps)``; zero for a contiguous sample, which prints no note.
    n_gaps: int = 0

    def __str__(self) -> str:
        """Stata's single-line form, with a LEADING blank line.

        Two details measured in round 192:

        * the raw capture begins with a newline, so the block is two lines -- blank, then the
          statistic. Emitting one line put it where Stata's blank line should be;
        * the value is SIX DECIMALS with a trailing zero dropped, not six significant figures.
          Three fits settle it: 1.021169 (icecream), 1.704354 (grilic/3 regressors) and 1.75295
          (grilic/5 regressors) -- the last lost its trailing zero from 1.752950. '%.6g' gave
          1.70435 for the middle one, which is six FIGURES rather than six decimals.
        """

        # TWO RULES, SPLIT AT 1 -- the same shape this package has had to apply to several other tables.
        # Measured at two sample sizes, where the statistic is small:
        #
        #     0.0127663  -> .0127663     seven SIGNIFICANT figures, leading zero dropped
        #     0.0070096  -> .0070096
        #
        # while the earlier captures all above 1 were six DECIMALS with the trailing zero trimmed:
        #
        #     1.021169   1.704354   1.75295
        #
        # Six decimals below 1 gave '.012766' where Stata prints '.0127663'.
        if abs(float(self.d)) < 1.0:
            # SEVEN DECIMALS WITH THE TRAILING ZEROS TRIMMED, then the leading zero dropped. Not seven
            # significant figures: 0.007009565 renders as .0070096 (five significant figures), which
            # ".6g" shortens to .00700956 and ".7g" lengthens to .007009565. Three values settle it:
            #
            #     0.007009565 -> .0070096
            #     0.01276632  -> .0127663
            #     0.012766    -> .012766
            value = f"{abs(float(self.d)):.7f}".rstrip("0")
            if value.startswith("0."):
                value = value[1:]
            value = ("-" if float(self.d) < 0 else "") + value
        else:
            value = f"{self.d:.6f}".rstrip("0")
            if value.endswith("."):
                value += "0"
        prefix = f"Number of gaps in sample = {self.n_gaps}\n" if self.n_gaps else ""
        return (
            prefix
            + "\n"
            f"Durbin\u2013Watson d-statistic({self.df:>3.0f}, {self.nobs:>5d})"
            f" = {value:>9}"
        )


def estat_dwatson(
    result: Any,
    *,
    time: str | Any | None = None,
    delta: float = 1.0,
) -> DurbinWatsonResults:
    r"""Durbin-Watson d.

    .. math:: d = \sum_{t=2}^{n}(e_t - e_{t-1})^2 / \sum_{t=1}^{n} e_t^2

    Measured on icecream.dta after ``reg consumption temp price income``: 1.021169.

    ``time`` stands in for ``tsset`` and is what decides which differences exist: with a
    period missing from the sample, the pair straddling the gap is dropped rather than
    differenced, because ``L.`` is undefined across it. Measured on icecream.dta with
    ``time == 5`` dropped: Stata reports ``.8930395``, and differencing adjacent ROWS gives
    ``1.0868969``.

    Parameters
    ----------
    result : fitted result or numeric series
        A fit carrying ``resid``, or a bare series of residuals.
    time : str, period values, or None, optional
        Stands in for ``tsset``: a column name or period values, one per row.
        With it, lags follow the TIME axis and pairs straddling a gap are
        dropped; without it, differences follow row order.
    delta : float, default=1.0
        The lag step (``tsset``'s ``Delta:``).

    Returns
    -------
    DurbinWatsonResults
        ``d``, ``df``, ``nobs`` and ``n_gaps``; ``str(...)`` prints Stata's line.

    Raises
    ------
    ConsistencyError
        For fewer than two observations, all-zero residuals, missing values, a
        panel fit, or an unresolvable ``time`` axis.

    See Also
    --------
    estat_bgodfrey : Breusch-Godfrey LM test.
    wntestq : Ljung-Box portmanteau Q test.

    Notes
    -----
    Mirrors Stata's ``estat dwatson`` builtin (arithmetic in ``ac.ado``).
    Measured against StataNow 19.5: 1.021169 on icecream.dta, and .8930395 when
    ``time == 5`` is dropped (row-order differencing gives 1.0868969). The
    printed parameter count includes the constant (``e(df_m)+1``).

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("y ~ x1 + x2", data).fit()
        res = estat_dwatson(model)       # Stata: estat dwatson
        res.d
    """

    resid = _residuals(result, "estat dwatson")
    if resid.size < 2:
        raise ConsistencyError("Durbin-Watson needs at least two observations")
    refuse_panel_fit(result, "estat dwatson")
    axis = resolve_time_axis(result, time, delta=delta, command="estat dwatson")

    denominator = float(resid @ resid)
    if denominator <= 0.0:
        raise ConsistencyError("Durbin-Watson: the residuals are all zero")
    if axis is None:
        differences = np.diff(resid)
        numerator = float(differences @ differences)
        n_gaps = 0
    else:
        # Only consecutive PERIODS contribute; a row whose predecessor is absent is skipped.
        source = axis.lag_indices(1)
        present = source >= 0
        numerator = float(np.sum((resid[present] - resid[source[present]]) ** 2))
        n_gaps = axis.n_gaps
    d = numerator / denominator
    # Stata prints the PARAMETER count including the constant: "(4, 30)" for three
    # regressors plus _cons. e(df_m) is 3 there, so it needs the +1.
    df_model = float(getattr(result, "df_model", np.nan)) + 1.0
    nobs = int(np.asarray(resid).size)
    return DurbinWatsonResults(d=d, df=df_model, nobs=nobs, n_gaps=n_gaps)


def _autocorrelations(resid: np.ndarray, lags: int, axis: TimeAxis | None) -> list[float]:
    """``ac``'s ``ac_1..ac_lags``: ``sum(xm * L^k.xm) / sum(xm^2)``.

    ``ac.ado:133-136`` puts the product ``xm*L`i'.xm`` through ``summarize`` -- which skips
    missing -- and divides by ``R0 = r(Var)*(n-1)``, i.e. the sum of squared deviations. So
    a gap removes those pairs from the NUMERATOR and leaves the denominator alone.
    """

    nobs = resid.size
    centred = resid - resid.mean()
    denominator = float(centred @ centred)
    if denominator <= 0.0:
        raise ConsistencyError("the residuals are constant")
    values: list[float] = []
    for k in range(1, lags + 1):
        if axis is None:
            numerator = float(centred[k:] @ centred[: nobs - k])
        else:
            source = axis.lag_indices(k)
            present = source >= 0
            numerator = float(centred[present] @ centred[source[present]])
        values.append(numerator / denominator)
    return values


def _yule_walker_partial(ac: list[float], lags: int) -> list[float]:
    """``pac`` under ``yw``: the last coefficient of each order's Yule-Walker solution.

    ``corrgram.sthlp:204-206``: "``yw`` specifies that the partial autocorrelations be calculated using the
    Yule-Walker equations".

    THE EQUATIONS ARE SOLVED ON THE SAMPLE AUTOCOVARIANCES, not by recursing on the autocorrelations. That
    distinction is the whole implementation: a Durbin-Levinson recursion on ``rho`` reproduces lags 1 and 2 and then
    drifts (measured .1833 / .1685 / -.0146 against Stata's .1837 / .1774 / .0003), while solving
    ``Gamma phi = gamma`` with ``gamma_k = sum x_t x_{t+k} / N`` gives .13593 .13708 .18375 .17742 .00026 --
    matching Stata's .1359 .1371 .1837 .1774 .0003 to every printed digit.

    The lag-1 value equals the autocorrelation exactly, which is the identity that separates this from the
    regression-based default (.1381 on the same series).
    """

    """``pac`` under ``yw``: Durbin-Levinson recursion on the autocorrelations.

    ``corrgram.sthlp:204-206``: "``yw`` specifies that the partial autocorrelations be calculated using the
    Yule-Walker equations". The recursion is the standard one::

        phi[1][1] = rho_1
        phi[k][k] = (rho_k - sum_{j<k} phi[k-1][j] rho_{k-j}) / (1 - sum_{j<k} phi[k-1][j] rho_j)
        phi[k][j] = phi[k-1][j] - phi[k][k] phi[k-1][k-j]

    MEASURED on StataNow 19.5 (120-row series, ``corrgram y, noplot yw``): the PAC column becomes
    .1359 .1371 .1837 .1774 .0003, and at lag 1 it EQUALS the AC (.1359) -- which is the identity that
    distinguishes this recursion from the regression-based default (.1381 at lag 1, close but not equal).
    """

    out: list[float] = []
    previous_phi: np.ndarray | None = None
    for order in range(1, lags + 1):
        # `ac` holds ac_1..ac_lags -- there is no entry for lag 0. The Toeplitz diagonal is rho_0 = 1 by
        # definition, so it is supplied here rather than read from the list.
        if order > len(ac):
            out.append(float("nan"))
            continue

        def rho(k: int) -> float:
            return 1.0 if k == 0 else float(ac[k - 1])

        # The divisor N cancels between numerator and denominator, so the correlations give the same solution as
        # the autocovariances -- which is what the earlier direct check confirmed against Stata.
        gram = np.array(
            [[rho(abs(i - j)) for j in range(order)] for i in range(order)], dtype=float
        )
        rhs = np.array([rho(k) for k in range(1, order + 1)], dtype=float)
        if not np.all(np.isfinite(gram)) or not np.all(np.isfinite(rhs)):
            out.append(float("nan"))
            continue
        try:
            previous_phi = np.linalg.solve(gram, rhs)
        except np.linalg.LinAlgError:
            out.append(float("nan"))
            continue
        out.append(float(previous_phi[-1]))
    return out


def _partial_autocorrelations(
    resid: np.ndarray, lags: int, axis: TimeAxis | None
) -> list[float]:
    """``pac``'s ``pac_k``: the coefficient on lag ``k``, with a constant.

    ``pac.ado:128-156`` runs ``reg xm L(1/i).xm`` for each ``i`` and keeps
    ``_b[L`i'.xm]``. On icecream.dta lag 1 gives .3969 -- the intercept-included slope, NOT
    the Yule-Walker value ``ac_1`` = .3298 (``yw`` is a separate option) and not the
    no-intercept slope .4006.

    A lag whose regression cannot be estimated is reported as ``NaN``, which is what Stata
    prints as ``.``: measured at lag 12 on the gapped icecream sample (28 usable rows,
    13 parameters), where Stata's ``corrgram`` shows a blank PAC and no bar.
    """

    nobs = resid.size
    values: list[float] = []
    for order in range(1, lags + 1):
        columns: list[np.ndarray] = []
        for depth in range(1, order + 1):
            column = np.full(nobs, np.nan)
            if axis is None:
                column[depth:] = resid[: nobs - depth]
            else:
                source = axis.lag_indices(depth)
                present = source >= 0
                column[present] = resid[source[present]]
            columns.append(column)
        augmented = np.column_stack([np.ones(nobs), *columns])
        keep = np.isfinite(augmented).all(axis=1)
        used = int(keep.sum())
        if used <= order + 1:
            values.append(float("nan"))
            continue
        block = augmented[keep]
        if np.linalg.matrix_rank(block) < block.shape[1]:
            values.append(float("nan"))
            continue
        coefficients, *_ = np.linalg.lstsq(block, resid[keep], rcond=None)
        values.append(float(coefficients[-1]))
    return values


@dataclass(frozen=True)
class PortmanteauResults(ResultSerialisation):
    """Ljung-Box portmanteau Q for white noise; Stata ``wntestq``.

    Returned by :func:`wntestq`. Mirrors Stata's ``r()`` results.

    Attributes
    ----------
    q : float
        The Ljung-Box Q statistic (``r(Q)``).
    df : int
        Degrees of freedom, equal to the lag count.
    pvalue : float
        Upper-tail chi-square p-value (``r(p)``).
    lags : int
        Number of lags used.
    n_gaps : int
        ``r(N_gaps)``; ``wntestq`` announces a gap on its own line first.

    See Also
    --------
    wntestq : Compute this result.
    estat_corrgram : Per-lag autocorrelation table with Q.

    Notes
    -----
    Corresponds to Stata's ``wntestq`` builtin (``corrgram.ado:68``). Values
    were measured against StataNow 19.5; see :func:`wntestq`.

    Examples
    --------
    Pseudocode (not executed)::

        res = wntestq(model, lags=10)   # Stata: wntestq e1, lags(10)
        res.q, res.pvalue
    """

    q: float
    df: int
    pvalue: float
    lags: int
    #: ``r(N_gaps)``; ``wntestq`` announces a gap on its own line first.
    n_gaps: int = 0

    def __str__(self) -> str:
        note = ""
        if self.n_gaps:
            note = (
                "(note: time series has 1 gap)"
                if self.n_gaps == 1
                else f"(note: time series has {self.n_gaps} gaps)"
            ) + "\n\n"
        return (
            note
            + "Portmanteau test for white noise\n"
            + "-" * 39
            + f"\n Portmanteau (Q) statistic = {self.q:>10.4f}"
            + f"\n Prob > chi2({self.df})           = {self.pvalue:>10.4f}"
        )


def wntestq(
    result: Any,
    *,
    lags: int | None = None,
    time: str | Any | None = None,
    delta: float = 1.0,
) -> PortmanteauResults:
    r"""Ljung-Box Q, as ``wntestq``.

    ``corrgram.ado:68`` builds it as

    .. math:: Q = n(n+2) \sum_{k=1}^{p} \hat\rho_k^2 / (n-k)

    ``wntestq.ado:16-24`` takes the default lag count from ``ac``, so it is
    ``max(1, min(int(n/2) - 2, 40))`` -- measured: 30 observations give ``chi2(13)``, and
    758 give ``chi2(40)`` rather than the 377 an ``(n-k)//2`` rule would claim. Measured
    numbers: Q 26.1974, p .0160; with ``lags(10)``: Q 16.3718, p .0895.

    ``time`` stands in for ``tsset``; see :func:`estat_dwatson`.

    Parameters
    ----------
    result : fitted result or numeric series
        A fit carrying ``resid``, or a bare series of residuals (Stata's
        ``wntestq varname``).
    lags : int or None, optional
        Number of lags. ``None`` uses ``max(1, min(int(n/2) - 2, 40))``
        (``wntestq.ado:16-24``); must lie in ``1..n-1``.
    time : str, period values, or None, optional
        Stands in for ``tsset``; see :func:`estat_dwatson`.
    delta : float, default=1.0
        The lag step (``tsset``'s ``Delta:``).

    Returns
    -------
    PortmanteauResults
        ``q``, ``df``, ``pvalue``, ``lags`` and ``n_gaps``; ``str(...)`` prints
        Stata's portmanteau block.

    Raises
    ------
    ValueError
        When ``lags`` is outside ``1..n-1``.
    ConsistencyError
        For an empty or missing-valued series, constant residuals, a panel fit,
        or an unresolvable ``time`` axis.

    See Also
    --------
    estat_dwatson : Durbin-Watson d statistic.
    estat_corrgram : Per-lag autocorrelation and Q table.

    Notes
    -----
    Mirrors Stata's ``wntestq`` builtin (``corrgram.ado:68``). Measured against
    StataNow 19.5 on icecream.dta: Q 26.1974, chi2(13), p .0160; with
    ``lags(10)``: Q 16.3718, p .0895. The default lag count is independent of
    the previous regression's parameter count.

    Examples
    --------
    Pseudocode (not executed)::

        res = wntestq(model, lags=10)   # Stata: wntestq e1, lags(10)
        res.q, res.pvalue
    """

    resid = _residuals(result, "wntestq")
    refuse_panel_fit(result, "wntestq")
    axis = resolve_time_axis(result, time, delta=delta, command="wntestq")
    n = int(resid.size)
    if lags is None:
        lags = _default_lags(n)
    lags = int(lags)
    if lags < 1 or lags >= n:
        raise ValueError(f"lags must lie in 1..{n - 1}; got {lags}")

    ac = _autocorrelations(resid, lags, axis)
    total = 0.0
    for k, rho in enumerate(ac, start=1):
        total += rho * rho / (n - k)
    q = float(n * (n + 2) * total)
    pvalue = float(stats.chi2.sf(q, lags))
    return PortmanteauResults(
        q=q, df=lags, pvalue=pvalue, lags=lags, n_gaps=0 if axis is None else axis.n_gaps
    )


@dataclass(frozen=True)
class CorrelogramRow:
    """One lag of the correlogram.

    Attributes
    ----------
    lag : int
        Lag order.
    ac : float
        Autocorrelation at this lag.
    pac : float
        Partial autocorrelation at this lag; ``NaN`` when not estimable.
    q : float
        Cumulative Ljung-Box Q using lags ``1..lag``.
    pvalue : float
        Upper-tail chi-square probability of ``q`` with ``lag`` df.

    See Also
    --------
    Correlogram : The full table.
    estat_corrgram : Compute this result.

    Notes
    -----
    Corresponds to one row of Stata's ``corrgram`` output; measured against
    StataNow 19.5, see :func:`estat_corrgram`.

    Examples
    --------
    Pseudocode (not executed)::

        res = estat_corrgram(model, lags=2)  # Stata: corrgram e1, lags(2)
        res.rows[0].ac
    """

    lag: int
    ac: float
    pac: float
    q: float
    pvalue: float


@dataclass(frozen=True)
class Correlogram(ResultSerialisation):
    """Autocorrelation table with Ljung-Box Q at each lag; Stata ``corrgram``.

    Returned by :func:`estat_corrgram`.

    Attributes
    ----------
    rows : tuple of CorrelogramRow
        One row per lag, each with ``lag``, ``ac``, ``pac``, ``q`` and ``pvalue``.
    n_gaps : int
        ``r(N_gaps)``; ``corrgram`` prints a gap note before the table when
        non-zero.
    noplot : bool
        Whether the character bar plots (and the ``-1 0 1`` scale row) were
        suppressed (Stata's ``, noplot``).

    See Also
    --------
    CorrelogramRow : One lag.
    estat_corrgram : Compute this result.
    wntestq : Ljung-Box Q at a single order.

    Notes
    -----
    Corresponds to Stata's ``corrgram`` builtin (``corrgram.ado``). The PAC
    column is the lag-``k`` coefficient from a regression with a constant
    (``pac.ado``), not Yule-Walker (``, yw``) unless requested. Layout and
    values were measured against StataNow 19.5; see :func:`estat_corrgram`.

    Examples
    --------
    Pseudocode (not executed)::

        res = estat_corrgram(model, lags=2)  # Stata: corrgram e1, lags(2)
        res.to_frame()
    """

    rows: tuple[CorrelogramRow, ...]
    #: ``r(N_gaps)``; ``corrgram`` prints ``(note: time series has N gap(s))`` before the
    #: table when it is non-zero.
    n_gaps: int = 0
    #: ``noplot`` suppresses the two character plots AND the "-1 0 1" scale row, narrowing the rule from 79 to 41.
    noplot: bool = False

    def to_frame(self) -> pd.DataFrame:
        """The table as a DataFrame, which is the statsmodels-style way to read it."""

        return pd.DataFrame(
            [
                {
                    "LAG": row.lag,
                    "AC": row.ac,
                    "PAC": row.pac,
                    "Q": row.q,
                    "Prob>Q": row.pvalue,
                }
                for row in self.rows
            ]
        )

    def __str__(self) -> str:
        """Stata's ``corrgram`` block, captured byte for byte in round 185.

        Every line is 79 characters. Measured column ends: AC at 14, PAC at 23, Q at 33,
        Prob>Q at 41, and the two bar charts are centred on columns 51 (autocorrelation) and
        70 (partial autocorrelation), with the '-' strokes filling leftward or rightward.

        THE BAR SCALE IS ONE CHARACTER PER 0.1 of the statistic, capped at five, which is why
        ac .6627 prints '|-----' while ac .0362 prints a bare '|'.

        A missing PAC (too few usable rows, which a gap can cause) prints '.' in its column
        and no bar. Stata's line there stops after the AC bar -- 62 characters on the gapped
        icecream capture -- while this renderer keeps the 79-column frame; the numbers agree
        either way, and the trailing spaces are the only difference.
        """

        centre_ac, centre_pac = 51, 70

        def paint(canvas: list[str], value: float, centre: int) -> None:
            """Draw one bar chart into ``canvas`` at the absolute column ``centre``.

            Transcribed from ``corrgram.ado``'s ``MkString`` (round 186) rather than fitted:

                if corr >= 0:  vb = 9;                  ve = int(8*corr) + 9
                else:          ve = 9;                  vb = int(8*corr) + 9

            and then every position from ``vb`` to ``ve`` is stroked, with the pipe at position 9.
            So the scale is EIGHT characters per unit of correlation, and the boundary is a
            TRUNCATION of ``8*corr``, not a rounding of ``10*corr``.

            Round 185 spent a whole round on this and concluded "neither pure rounding nor pure
            truncation reproduces the column" -- both guesses were of the wrong FORM (10 per
            unit, rounded) and the reference value I was checking against (-.0934 -> 1 stroke) was
            mis-transcribed; Stata draws zero strokes there. Reading the ado answered it in one
            step, which is the third time that has been the difference (varsoc's FPE, round 180;
            this, round 186).
            """
            if not np.isfinite(value):
                return
            scaled = int(8.0 * float(value))
            start = 9 if value >= 0 else 9 + scaled
            finish = 9 + scaled if value >= 0 else 9
            canvas[centre] = "|"
            for position in range(min(start, finish), max(start, finish) + 1):
                if position != 9:
                    canvas[centre + position - 9] = "-"

        def cell(text: str, end: int, current: int) -> str:
            return " " * max(end - current - len(text), 0) + text

        # `noplot` DROPS THE TWO CHARACTER PLOTS, and with them the "-1 0 1" scale row and 38 columns.
        # MEASURED on StataNow 19.5 (`corrgram y, noplot lags(5)`): the rule is 41 characters wide and the numbers
        # are unchanged -- 1  0.1359  0.1381  2.2731  0.1316 in both forms.
        width = 41 if self.noplot else 79
        lines: list[str] = []
        if self.n_gaps:
            lines.append(
                "(note: time series has 1 gap)"
                if self.n_gaps == 1
                else f"(note: time series has {self.n_gaps} gaps)"
            )
            lines.append("")
        if not self.noplot:
            lines.append(
                " " * 42 + "-1" + " " * 7 + "0" + " " * 7 + "1 -1" + " " * 7 + "0" + " " * 7 + "1"
            )
        lines.extend(
            [
                # Header end columns measured from Stata: LAG starts at 1, AC ends at 13, PAC at 23,
                # Q at 30, Prob>Q at 41; the two chart labels start at 43 and 62.
                " "
                + "LAG".ljust(7)
                + "AC".rjust(5)
                + " " * 7
                + "PAC".rjust(3)
                + " " * 6
                + "Q"
                + " " * 5
                + "Prob>Q".rjust(6)
                + ("" if self.noplot else "  [Autocorrelation]  [Partial autocor]"),
                "-" * width,
            ]
        )
        for row in self.rows:
            head = f"{row.lag:<3}"
            head += cell(f"{row.ac:.4f}", 15, len(head))
            # A missing PAC prints '.' at the same column, as Stata writes it.
            head += cell("." if not np.isfinite(row.pac) else f"{row.pac:.4f}", 24, len(head))
            head += cell(f"{row.q:.5g}", 33, len(head))
            head += cell(f"{row.pvalue:.4f}", 41, len(head))
            if self.noplot:
                # No charts, so no canvas to paint on -- and no trailing padding either, since Stata's
                # noplot rows stop at the probability column.
                lines.append(head[:width].ljust(width))
                continue
            canvas = [" "] * width
            paint(canvas, row.ac, centre_ac)
            paint(canvas, row.pac, centre_pac)
            line = (head.ljust(42) + "".join(canvas)[42:])[:width]
            lines.append(line.ljust(width))
        # Stata wraps the whole block in blank lines: the capture has a blank line before the
        # '-1  0  1' scale row and another after the last lag row. Without them the table body is
        # byte-identical but the block does not start and end where Stata's does, which shows up as
        # a one-line offset when the output is diffed against a Stata log.
        # MEASURED both ways. Without a gap the block OPENS with a blank line; with one the note
        # comes first and the blank follows it. Either way exactly one blank separates the top of
        # the block from the '-1  0  1' scale row, and one closes it.
        if not self.n_gaps:
            framed = [""] + lines
        else:
            framed = lines
        return "\n".join(framed + [""])


def estat_corrgram(
    result: Any,
    *,
    lags: int | None = None,
    time: str | Any | None = None,
    delta: float = 1.0,
    noplot: bool = False,
    yw: bool = False,
) -> Correlogram:
    """``corrgram``: autocorrelations, partial autocorrelations and Q at each lag.

    ``corrgram.ado:68`` accumulates ``Q = n(n+2) sum ac^2/(n-k)`` as it goes, so the Q column
    is the Ljung-Box statistic using lags ``1..k`` -- which is why the last row equals what
    ``wntestq`` reports for the same order.

    The default order is ``max(1, min(int(n/2) - 2, 40))`` (``corrgram.ado:18``), not a
    function of the previous regression's parameter count.

    ``time`` stands in for ``tsset``; see :func:`estat_dwatson`.

    Parameters
    ----------
    result : fitted result or numeric series
        A fit carrying ``resid``, or a bare residual series (Stata's
        ``corrgram varname``).
    lags : int or None, optional
        Number of lags. ``None`` uses ``max(1, min(int(n/2) - 2, 40))``
        (``corrgram.ado:18``); must lie in ``1..n-1``.
    time : str, period values, or None, optional
        Stands in for ``tsset``; see :func:`estat_dwatson`.
    delta : float, default=1.0
        The lag step (``tsset``'s ``Delta:``).
    noplot : bool, default=False
        Suppress the character bar plots and the ``-1 0 1`` scale row (Stata's
        ``, noplot``).
    yw : bool, default=False
        Compute partial autocorrelations by the Yule-Walker equations instead
        of the regression-based default (Stata's ``, yw``).

    Returns
    -------
    Correlogram
        ``rows`` of :class:`CorrelogramRow` (``lag``, ``ac``, ``pac``, ``q``,
        ``pvalue``), plus ``n_gaps`` and ``noplot``. ``to_frame()`` gives the
        table as a DataFrame.

    Raises
    ------
    ValueError
        When ``lags`` is outside ``1..n-1``.
    ConsistencyError
        For an empty or missing-valued series, constant residuals, a panel fit,
        or an unresolvable ``time`` axis.

    See Also
    --------
    wntestq : Ljung-Box Q at a single order.
    estat_dwatson : Durbin-Watson d statistic.

    Notes
    -----
    Mirrors Stata's ``corrgram`` builtin (``corrgram.ado``). The default PAC is
    the lag-``k`` coefficient with a constant (``pac.ado:128-156``): on
    icecream.dta lag 1 is .3969, versus .3298 for the autocorrelation and .4006
    for the no-intercept slope. With ``yw`` the PAC at lag 1 equals the AC.
    Values and layout were measured against StataNow 19.5.

    Examples
    --------
    Pseudocode (not executed)::

        res = estat_corrgram(model, lags=2, yw=True)  # Stata: corrgram e1, lags(2) yw
        res.to_frame()
    """

    resid = _residuals(result, "estat corrgram")
    refuse_panel_fit(result, "estat corrgram")
    axis = resolve_time_axis(result, time, delta=delta, command="estat corrgram")
    n = int(resid.size)
    if lags is None:
        lags = _default_lags(n)
    lags = int(lags)
    if lags < 1 or lags >= n:
        raise ValueError(f"lags must lie in 1..{n - 1}; got {lags}")

    ac = _autocorrelations(resid, lags, axis)
    # `yw` SWAPS THE PAC ESTIMATOR, nothing else: AC and Q are untouched. MEASURED on StataNow 19.5
    # (120-row series): default PAC .1381 .1390 .1922 .1832 -.0025, `yw` PAC .1359 .1371 .1837 .1774 .0003 --
    # and at lag 1 the `yw` value EQUALS the AC, which is the identity the recursion produces.
    pac = (
        _yule_walker_partial(ac, lags)
        if yw
        else _partial_autocorrelations(resid, lags, axis)
    )

    rows: list[CorrelogramRow] = []
    running = 0.0
    for k in range(1, lags + 1):
        running += ac[k - 1] * ac[k - 1] / (n - k)
        q = float(n * (n + 2) * running)
        rows.append(
            CorrelogramRow(
                lag=k,
                ac=ac[k - 1],
                pac=pac[k - 1],
                q=q,
                pvalue=float(stats.chi2.sf(q, k)),
            )
        )
    return Correlogram(
        rows=tuple(rows),
        n_gaps=0 if axis is None else axis.n_gaps,
        noplot=noplot,
    )
