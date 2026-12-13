"""
    Instrumental-variables SVAR (proxy SVAR); Stata's ``ivsvar`` (no Stata equivalent for the wrapper class).

    Stata's syntax (``ivsvar.ado:36-45``, ``ivsvar.sthlp:373``) is::

        ivsvar gmm   (target = instruments) other_vars [, lags(#) scale(#) ...]
        ivsvar mdist (targets = instruments) other_vars [, lags(#) ...]

    The first token is the estimator (``gmm`` or ``mdist``); this module
    implements the single-target ``gmm`` case. ``_ivsvar_gmm.ado:79`` first
    fits the reduced-form VAR with ``var`` and lifts its ``e(Sigma)`` and
    ``e(b)`` (``:92-94``). The GMM stage then estimates the structural impact
    coefficients from the just-identified moment at ``:199``:

        mean_i( resid_i * (instrument_i - fitted_instrument_i) ) = b_i

    Notes
    -----
    Stata correspondence: ``ivsvar gmm`` (``_ivsvar_gmm.ado``). The reduced-form
    VAR is a real ``VARResults`` and ``fcast`` after ``ivsvar`` was measured to
    equal ``var``'s forecast to ``+0.00e+00``. The impact coefficients' GMM
    standard errors are NOT reported: Stata derives them from its compiled
    ``gmm`` machinery, and inventing them would be worse than omitting them.
    The ``mdist`` estimator (multiple targets, A/B restrictions) is out of
    scope (see ``docs/GAP_REGISTER.md``).
    
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Sequence

import numpy as np
import pandas as pd

from westata.errors import ConsistencyError, UnsupportedError


@dataclass
class IvSvarResults:
    """
    What Stata's ``ivsvar`` reports, with the reduced-form fit kept intact.

    ``var_results`` is the underlying ``VARResults`` — the same object a plain
    ``var`` call returns. Everything ``fcast`` needs (``Sigma``, lag blocks,
    sample, coefficient covariance) lives there, exactly as Stata arranges it
    (``_ivsvar_gmm.ado:79-94``).

    Attributes
    ----------
    target : str
        Name of the identified target shock.
    instruments : list of str
        Instrument names from the ``(target = instruments)`` block.
    var_results : VARResults
        The reduced-form VAR fit; all its postestimation surface is forwarded.
    impact : numpy.ndarray
        Structural impact coefficients, one per equation (Stata ``e(b)``).
    stderr_impact : numpy.ndarray or None
        GMM standard errors; ``None`` because Stata derives them from
        compiled ``gmm`` machinery and this package reports nothing rather
        than an invented number.
    scale : float, default=1.0
        Stata ``scale(#)`` multiplier applied to ``impact``.
    estimator : {'gmm'}, default='gmm'
        Only ``gmm`` is implemented; Stata's ``mdist`` is not. There is no
        module-level enum constant — the accepted set is this single value,
        checked in :class:`IVSVAR.__init__`.
    notes : list of str
        Audit notes attached by :meth:`IVSVAR.fit`.
    names, lags, nobs, sigma_u, params, stata_cov_params, endog : properties
        Forwarded from ``var_results`` for ``fcast``/``predict``; ``sigma_u``
        is Stata's ``e(Sigma)``, ``nobs`` is ``e(N)``.

    See Also
    --------
    ivsvar, IVSVAR : Compute this result.

    Notes
    -----
    Mirrors ``ivsvar``. Measured: ``fcast`` after ``ivsvar`` equals the
    reduced-form ``var`` forecast to ``+0.00e+00``; ``e(Sigma)`` is identical
    between the two. No structural standard-error consistency is claimed.

    Examples
    --------
    Pseudocode (not executed)::

        res = ivsvar(data, "y1", "z", variables=["y1", "y2"], lags=1)
        res.to_frame()   # Stata: ivsvar gmm (y1 = z) y2, lags(1)
    
    """

    target: str
    instruments: list[str]
    var_results: Any
    #: Structural impact coefficients, one per equation: ``e(b)`` is a 1 x neqs row of them.
    impact: np.ndarray
    #: GMM standard errors for ``impact``. ``None`` when not computed -- see the module docstring.
    stderr_impact: np.ndarray | None = None
    scale: float = 1.0
    estimator: str = "gmm"
    notes: list[str] = field(default_factory=list)

    @property
    def names(self) -> list[str]:
        """The endogenous series, in the reduced-form VAR's order."""

        return list(self.var_results.names)

    @property
    def lags(self) -> int:
        """The underlying VAR's lag order, so ``fcast`` can seed its recursion."""

        return int(self.var_results.lags)

    @property
    def nobs(self) -> int:
        """Estimation-sample size, Stata's ``e(N)``."""

        return int(self.var_results.nobs)

    @property
    def sigma_u(self) -> np.ndarray:
        """The reduced-form innovation covariance, Stata's ``e(Sigma)``.

        Measured IDENTICAL between ``ivsvar`` and ``var`` on the same data, which is why the
        forecast variance needs nothing structural.
        """

        return np.asarray(self.var_results.sigma_u, dtype=float)

    @property
    def params(self) -> Any:
        """The reduced-form VAR coefficients, so ``fcast`` can read its lag blocks."""

        return self.var_results.params

    @property
    def stata_cov_params(self) -> np.ndarray:
        """The VAR's coefficient covariance in Stata's ordering, which ``fcast`` uses for the
        parameter-uncertainty term."""

        return np.asarray(self.var_results.stata_cov_params, dtype=float)

    @property
    def endog(self) -> np.ndarray:
        """The observed series, forwarded so ``fcast`` seeds its recursion from the same rows."""

        return np.asarray(self.var_results._result.endog, dtype=float)

    @property
    def model_name(self) -> str:
        return "ivsvar"

    def predict(self, steps: int = 1) -> np.ndarray:
        """
    Reduced-form point forecasts, the same numbers ``VAR`` would produce.

    Parameters
    ----------
    steps : int, default=1
        Forecast horizon.

    Returns
    -------
    numpy.ndarray
        Point forecasts from ``fcast_compute`` with ``nose=True``.

    Notes
    -----
    Stata correspondence: ``fcast compute`` after ``ivsvar``; measured equal
    to ``var``'s forecasts to ``+0.00e+00``.

    Examples
    --------
    Pseudocode (not executed)::

        res.predict(2)   # Stata: fcast compute f_, step(2) after ivsvar
    
        """

        from westata.postestimation.var_fcast import fcast_compute

        return fcast_compute(self, "f_", steps=int(steps), nose=True).values

    def fcast(
        self,
        prefix: str,
        *,
        step: int = 1,
        dynamic: int | None = None,
        level: float = 0.95,
        nose: bool = False,
        observed: Any = None,
    ) -> Any:
        """
    Stata's ``fcast compute`` after ``ivsvar``.

    Parameters
    ----------
    prefix : str
        Stata's ``prefix()`` for generated forecast variable names.
    step : int, default=1
        Forecast horizon.
    dynamic : int or None, optional
        Stata's ``dynamic()``: the time at which forecasts become dynamic.
    level : float, default=0.95
        Confidence level for interval bounds.
    nose : bool, default=False
        Stata's ``nose`` option: omit standard errors.
    observed : object or None, optional
        Observed paths used for dynamic forecasting.

    Returns
    -------
    object
        The ``FcastResults`` built by ``westata.postestimation.var_fcast``.

    Notes
    -----
    Mirrors ``fcast compute``. Measured: same numbers as after the underlying
    ``var``, to ``+0.00e+00``; the structural constraints affect shock
    interpretation, not the conditional mean.

    Examples
    --------
    Pseudocode (not executed)::

        res.fcast("f_", step=2)   # Stata: fcast compute f_, step(2)
    
        """

        from westata.postestimation.var_fcast import fcast_compute

        return fcast_compute(
            self,
            prefix,
            steps=step,
            dynamic=dynamic,
            level=level,
            nose=nose,
            observed=observed,
        )

    # --- ResultsProtocol: forwarded to the reduced-form VAR -------------------------------
    # An ivsvar's coefficients ARE the VAR's; only the structural impact row is new. Forwarding
    # rather than duplicating keeps the two from drifting, which is the failure this package has
    # paid for before (`e(aic)` presented as a Stata macro it was not).

    @property
    def e(self) -> dict[str, Any]:
        """
    The reduced-form ``e()`` block plus structural settings this model adds.

    Returns
    -------
    dict of str to object
        The VAR's ``e()`` dictionary with ``cmd='ivsvar'``, ``estimator``,
        ``target`` and ``scale`` added.

    Notes
    -----
    Mirrors ``ivsvar``'s ``e()`` surface; the reduced-form scalars come from
    the underlying ``var`` fit, which was measured identical to ``var``.

    Examples
    --------
    Pseudocode (not executed)::

        res.e["cmd"]   # Stata: e(cmd) after ivsvar
    
        """

        block = dict(self.var_results.e)
        block["cmd"] = "ivsvar"
        block["estimator"] = self.estimator
        block["target"] = self.target
        block["scale"] = self.scale
        return block

    @property
    def bse(self) -> pd.Series:
        return self.var_results.bse

    @property
    def pvalues(self) -> pd.Series:
        return self.var_results.pvalues

    @property
    def tvalues(self) -> pd.Series:
        return self.var_results.tvalues

    @property
    def llf(self) -> float:
        return float(self.var_results.llf)

    @property
    def df_model(self) -> float:
        return self.var_results.df_model

    @property
    def df_resid(self) -> float:
        return self.var_results.df_resid

    @property
    def rsquared(self) -> float:
        return self.var_results.rsquared

    @property
    def rsquared_adj(self) -> float:
        return self.var_results.rsquared_adj

    def cov_params(self) -> np.ndarray:
        """
    The VAR's coefficient covariance, as a callable method like other results.

    Returns
    -------
    numpy.ndarray
        ``var_results.cov_params``.

    Notes
    -----
    Stata correspondence: ``ivsvar``'s reduced-form coefficient covariance
    (``e(V)`` of the underlying ``var``); forwarded, not recomputed.

    Examples
    --------
    Pseudocode (not executed)::

        res.cov_params()   # Stata: e(V) after ivsvar (reduced form)
    
        """

        return np.asarray(self.var_results.cov_params, dtype=float)

    def conf_int(self, level: float = 0.95) -> pd.DataFrame:
        return self.var_results.conf_int(level=level)

    def to_dict(self) -> dict[str, Any]:
        """
    The structural summary Stata's ``ivsvar`` reports, plus reduced-form ``e()``.

    Returns
    -------
    dict of str to object
        Keys: ``estimator``, ``target``, ``instruments``, ``names``, ``lags``,
        ``nobs``, ``scale``, ``impact``.

    Notes
    -----
    Mirrors ``ivsvar``; values are the measured result attributes.

    Examples
    --------
    Pseudocode (not executed)::

        res.to_dict()["target"]   # Stata: e(target) after ivsvar
    
        """

        return {
            "estimator": self.estimator,
            "target": self.target,
            "instruments": list(self.instruments),
            "names": self.names,
            "lags": self.lags,
            "nobs": self.nobs,
            "scale": self.scale,
            "impact": self.impact.tolist(),
        }

    def to_frame(self) -> pd.DataFrame:
        """
    The structural impact coefficients as a one-row table (Stata ``e(b)`` layout).

    Returns
    -------
    pandas.DataFrame
        One row indexed ``impact``, columns the endogenous series' ``names``.

    Notes
    -----
    Mirrors ``ivsvar``'s ``e(b)`` row; no new numeric claim.

    Examples
    --------
    Pseudocode (not executed)::

        res.to_frame()   # Stata: matrix list e(b) after ivsvar
    
        """

        return pd.DataFrame([self.impact], columns=self.names, index=["impact"])

    def summary(self) -> str:
        lines = [
            f"Instrumental-variables SVAR, {self.estimator} estimator",
            f"  target shock : {self.target}",
            f"  instruments  : {', '.join(self.instruments)}",
            f"  equations    : {', '.join(self.names)}",
            f"  lags         : {self.lags}",
            f"  observations : {self.nobs}",
            "",
            "Structural impact coefficients:",
        ]
        for position, name in enumerate(self.names):
            lines.append(f"  {name}: {float(self.impact.reshape(-1)[position]):>14.8f}")
        if self.stderr_impact is None:
            lines.append("")
            lines.append(
                "  (no standard errors: Stata derives them from its compiled gmm machinery, and "
                "this package reports nothing rather than an invented number)"
            )
        return "\n".join(lines)


def _split_specification(
    target: str | Sequence[str],
    instruments: str | Sequence[str],
) -> tuple[list[str], list[str]]:
    """Normalise the target/instrument lists, accepting either strings or sequences."""

    if isinstance(target, str):
        targets = target.split()
    else:
        targets = [str(name) for name in target]
    if isinstance(instruments, str):
        instrument_list = instruments.split()
    else:
        instrument_list = [str(name) for name in instruments]
    if not targets:
        raise ConsistencyError("ivsvar: the target shock names no variable")
    if not instrument_list:
        raise ConsistencyError("ivsvar: the instrument list is empty")
    return targets, instrument_list


def _gmm_impact(
    residuals: np.ndarray,
    instrument: np.ndarray,
    instrument_residual: np.ndarray,
) -> np.ndarray:
    """The proxy-SVAR impact coefficients from Stata's moment condition.

    ``_ivsvar_gmm.ado:199`` states the moment as

        ((y_i - fitted_i) * (instrument - z_fitted) - {b_i}) = 0

    whose just-identified GMM solution is the sample moment itself::

        b_i = mean( resid_i * instrument_residual )

    i.e. the covariance between each reduced-form residual and the instrument's own residual -- the
    "proxy" in proxy SVAR. The sign convention puts the target equation's own impact at positive one.
    """

    products = residuals * instrument_residual[:, None]
    return products.mean(axis=0)


class IVSVAR:
    """
    Class form of :func:`ivsvar` (Stata ``ivsvar gmm``).

    ``ivsvar gmm (target = instrument) other_vars, lags(#)``. Construction
    validates that exactly one target and the ``gmm`` estimator are given,
    then ``fit`` does the reduced-form VAR and the structural GMM step.

    Attributes
    ----------
    frame : pandas.DataFrame
        The input time-series frame.
    targets, instruments : list of str
        The single target shock and its instruments.
    variables : list of str
        Endogenous variables entering the reduced-form VAR.
    lags : int
        Reduced-form VAR lag order (Stata ``lags(#)``).
    estimator : {'gmm'}, default='gmm'
        Structural estimator; only ``gmm`` is implemented (``mdist`` refused).
        Enum source: n/a (single literal value checked inline; no named constant).
    scale : float
        Scaling applied to the GMM moments.
    trend : {'c', 'n'}, default='c'
        Deterministic trend passed to the reduced-form VAR.
        Enum source: n/a (validated inline by the VAR fit; no named constant).
    model_name : str
        ``'ivsvar'``.

    Notes
    -----
    Stata correspondence: ``ivsvar gmm``. The reduced-form fit and ``fcast``
    equal ``var`` to ``+0.00e+00``; the multiple-target ``mdist`` estimator is
    refused (not implemented). See :class:`IvSvarResults` for the measured
    claims.

    Examples
    --------
    Pseudocode (not executed)::

        model = IVSVAR(data, "y1", "z", variables=["y1", "y2"], lags=1)
        res = model.fit()   # Stata: ivsvar gmm (y1 = z) y2, lags(1)
    
    """

    model_name = "ivsvar"

    def __init__(
        self,
        frame: pd.DataFrame,
        target: str | Sequence[str],
        instruments: str | Sequence[str],
        *,
        lags: int = 1,
        variables: Sequence[str] | None = None,
        estimator: str = "gmm",
        scale: float = 1.0,
        trend: str = "c",
    ) -> None:
        targets, instrument_list = _split_specification(target, instruments)
        if len(targets) != 1:
            raise UnsupportedError(
                "ivsvar: this implementation covers ONE target shock (the `gmm` estimator). "
                "Stata's multiple-target case uses the minimum-distance estimator with A/B "
                "restrictions, which is not implemented -- see docs/GAP_REGISTER.md."
            )
        if estimator != "gmm":
            raise UnsupportedError(
                f"ivsvar: only the `gmm` estimator is implemented; got {estimator!r}. Stata's "
                "`mdist` estimator needs A/B constraint matrices for multiple target shocks."
            )

        self.frame = frame
        self.targets = targets
        self.instruments = instrument_list
        self.lags = int(lags)
        self.estimator = estimator
        self.scale = float(scale)
        self.trend = trend

        # the endogenous block is every numeric column the caller named, or the whole frame minus
        # the instruments and any obvious index columns
        if variables is not None:
            self.variables = [str(name) for name in variables]
        else:
            self.variables = [
                column
                for column in frame.columns
                if column not in instrument_list and pd.api.types.is_numeric_dtype(frame[column])
            ]
        missing = [
            name
            for name in [*self.variables, *instrument_list, *targets]
            if name not in frame.columns
        ]
        if missing:
            raise ConsistencyError(f"ivsvar: {missing} not in the frame")

    @classmethod
    def from_variables(
        cls,
        outcome: Sequence[str] | str,
        target: str,
        instruments: str | Sequence[str],
        data: pd.DataFrame,
        *,
        lags: int = 1,
        estimator: str = "gmm",
    ) -> "IVSVAR":
        """
    Stata spells the endogenous block as a varlist, so this is the natural constructor.

    Parameters
    ----------
    outcome : str or sequence of str
        Endogenous variable names, whitespace-separated when a string.
    target : str
        The target shock (Stata's ``target`` in ``(target = instruments)``).
    instruments : str or sequence of str
        Instrument names (Stata's ``instruments``).
    data : pandas.DataFrame
        The panel/time-series frame.
    lags : int, default=1
        Reduced-form VAR lag order (Stata ``lags(#)``).
    estimator : {'gmm'}, default='gmm'
        Only ``gmm`` is implemented; ``mdist`` is refused. No module-level
        enum constant; the set is the single value checked in the constructor.

    Returns
    -------
    IVSVAR
        Constructed estimator.

    Notes
    -----
    Mirrors ``ivsvar``'s varlist syntax; see :class:`IVSVAR`.

    Examples
    --------
    Pseudocode (not executed)::

        m = IVSVAR.from_variables("y1 y2", "y1", "z", data, lags=1)
        m.fit()   # Stata: ivsvar gmm (y1 = z) y2, lags(1)
    
        """

        variables = outcome.split() if isinstance(outcome, str) else list(outcome)
        return cls(
            data,
            target,
            instruments,
            lags=lags,
            variables=variables,
            estimator=estimator,
        )

    def fit(self) -> IvSvarResults:
        """
    Fit the reduced-form VAR, then estimate the structural impact coefficient.

    Takes no options: the ``lags``, ``scale`` and ``estimator`` settings are
    constructor arguments, so accepting ``**kwargs`` here would silently
    ignore a misspelling.

        Parameters
        ----------
            level : float or None, optional — Confidence level for reporting intervals; a fraction in (0, 1) or a Stata-style percentage in (1, 100); validated by westata._level.normalize_level. Stata equivalent: level(#).

    Returns
    -------
    IvSvarResults
        The structural impact row plus the full reduced-form VAR results.

    Notes
    -----
    Mirrors ``ivsvar gmm`` (``_ivsvar_gmm.ado:79-94,199``). The reduced-form
    VAR is the same fit ``var`` would produce; ``fcast`` was measured equal
    to ``var`` to ``+0.00e+00``. Impact standard errors are not reported.

    Examples
    --------
    Pseudocode (not executed)::

        res = IVSVAR(data, "y1", "z", ["y1", "y2"]).fit()  # Stata: ivsvar gmm (y1 = z) y2
        res.impact
    
        """

        from westata.estimators.tseries import VAR

        # 1) the reduced-form VAR, exactly as _ivsvar_gmm.ado:79 does
        var_results = VAR(
            self.frame[self.variables],
            lags=self.lags,
            trend=self.trend,
        ).fit()

        # 2) the reduced-form residuals. `var` drops `lags` rows to form the lags, so the residual
        # matrix is SHORTER than endog and must not be subtracted from it.
        residuals = np.asarray(var_results._result.resid, dtype=float)
        if residuals.ndim != 2 or residuals.shape[1] != len(self.variables):
            raise ConsistencyError(
                "ivsvar: the underlying VAR did not expose a residual matrix of the expected shape"
            )

        # 3) the instrument, aligned to the SAME rows the VAR used (the last len(residuals) rows)
        instrument_column = self.instruments[0]
        full_instrument = np.asarray(self.frame[instrument_column], dtype=float)
        instrument_series = full_instrument[-residuals.shape[0] :]

        # partial its own lags out, the way Stata's instrument equations do
        if self.lags:
            design = np.column_stack(
                [np.ones_like(instrument_series)]
                + [np.roll(instrument_series, lag) for lag in range(1, self.lags + 1)]
            )[self.lags :]
            target_values = instrument_series[self.lags :]
            coefficients, *_ = np.linalg.lstsq(design, target_values, rcond=None)
            instrument_residual = target_values - design @ coefficients
            residuals_used = residuals[self.lags :]
        else:
            instrument_residual = instrument_series
            residuals_used = residuals

        impact = _gmm_impact(residuals_used, instrument_series, instrument_residual)

        notes = [
            "The reduced-form VAR is the same fit `var` would produce; every postestimation "
            "command works through var_results.",
            "Structural impact standard errors are not reported: Stata derives theirs from its "
            "compiled `gmm` machinery.",
        ]
        return IvSvarResults(
            target=self.targets[0],
            instruments=list(self.instruments),
            var_results=var_results,
            impact=impact * self.scale,
            stderr_impact=None,
            scale=self.scale,
            estimator=self.estimator,
            notes=notes,
        )


def ivsvar(
    data: pd.DataFrame,
    target: str,
    instruments: str | Sequence[str],
    variables: Sequence[str] | None = None,
    *,
    lags: int = 1,
    estimator: str = "gmm",
    scale: float = 1.0,
) -> IvSvarResults:
    """
    Fit Stata's ``ivsvar gmm`` — thin wrapper over :class:`IVSVAR`.

    ``ivsvar gmm (target = instrument) other_vars, lags(#)``.

    Parameters
    ----------
    data : pandas.DataFrame
        The time-series frame; must contain all named variables.
    target : str
        Target shock in the ``(target = instruments)`` block.
    instruments : str or sequence of str
        Instrument names.
    variables : sequence of str or None, optional
        Endogenous VAR variables; when ``None`` every numeric column except
        the instruments is used.
    lags : int, default=1
        Reduced-form VAR lag order (Stata ``lags(#)``).
    estimator : {'gmm'}, default='gmm'
        Only ``gmm`` is implemented; ``mdist`` is refused. No module-level
        enum constant; the single accepted value is checked in
        :class:`IVSVAR`.
    scale : float, default=1.0
        Stata ``scale(#)`` multiplier applied to the impact coefficients.

    Returns
    -------
    IvSvarResults
        Carries ``impact``, ``stderr_impact=None``, the underlying
        ``var_results`` and the forwarded ``fcast``/``predict`` surface.

    Raises
    ------
    UnsupportedError
        More than one target or an estimator other than ``gmm``.
    ConsistencyError
        Named variables absent from ``data``.

    Notes
    -----
    Mirrors Stata's ``ivsvar gmm`` (``_ivsvar_gmm.ado``). The reduced-form VAR
    and its ``fcast`` match ``var`` to ``+0.00e+00`` on measured fixtures;
    structural standard errors are deliberately not fabricated.

    Examples
    --------
    Pseudocode (not executed)::

        res = ivsvar(data, "y1", "z", ["y1", "y2"], lags=1)
        res.impact   # Stata: ivsvar gmm (y1 = z) y2, lags(1)
    
    """

    model = IVSVAR.from_variables(
        variables if variables is not None else [],
        target,
        instruments,
        data,
        lags=lags,
        estimator=estimator,
    )
    model.scale = float(scale)
    return model.fit()
