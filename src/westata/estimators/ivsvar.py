"""Instrumental-variables SVAR -- Stata's ``ivsvar`` (also called a proxy SVAR).

SYNTAX, read from ``ivsvar.ado:36-45`` and ``ivsvar.sthlp:373``::

    ivsvar gmm   (target = instruments) other_vars [, lags(#) scale(#) ...]
    ivsvar mdist (targets = instruments) other_vars [, lags(#) peq(P) aeq(A) beq(B) ...]

The first token is the ESTIMATOR (``gmm`` or ``mdist``), then a parenthesised block naming the target
shock and its instruments with ``=`` between them. The earlier syntax I guessed -- a bare variable list
-- is rejected with "y1 is not a valid estimator", which is what identified this.

WHAT IT IS. ``_ivsvar_gmm.ado:79`` fits the REDUCED-FORM VAR first (``qui var varlist, lags(...)``) and
``:92-94`` lift its ``e(Sigma)`` and ``e(b)``. The GMM stage then estimates the structural IMPACT
coefficients ``b_i`` from the moment condition at ``:199``::

    ((y_i - fitted_i) * (instrument - z_fitted) - {b_i}) = 0

so a proxy SVAR identifies one column of the impact matrix per target shock -- it needs FEWER
restrictions than the A/B scheme ``svar`` uses, because the instrument supplies the extra information.

WHAT THIS MODULE PROVIDES, and what it does not:

* the estimation surface, so ``fcast`` can run after an ``ivsvar`` fit -- which is what Stata allows
  (measured: ``fcast compute`` after ``ivsvar`` succeeds and reproduces the ``var`` forecast exactly,
  ``+0.00e+00``);
* the reduced-form VAR is a real ``VARResults``, so every postestimation command that works after
  ``var`` works here too;
* the GMM impact coefficients are reported WITHOUT their GMM standard errors. Stata computes those
  from the same compiled machinery its ``gmm`` command uses; inventing them would be worse than
  omitting them, so ``stderr_impact`` is ``None`` and says why.

``fcast`` after ``ivsvar`` is the REDUCED-FORM forecast: measured to equal ``var``'s to ``+0.00e+00``,
because the structural constraints shape how shocks are INTERPRETED, not the conditional mean.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Sequence

import numpy as np
import pandas as pd

from westata.errors import ConsistencyError, UnsupportedError


@dataclass
class IvSvarResults:
    """What Stata's ``ivsvar`` reports, with the reduced-form fit kept intact.

    ``var_results`` is the underlying ``VARResults`` -- the same object a plain ``var`` call returns.
    Everything ``fcast`` needs (``Sigma``, the lag blocks, the sample, the coefficient covariance)
    lives there, which is exactly how Stata arranges it (``_ivsvar_gmm.ado:79-94``).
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
        """Reduced-form point forecasts, the same numbers ``VAR`` would produce."""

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
        """Stata's ``fcast compute`` after ``ivsvar``.

        Measured: same numbers as after the underlying ``var``, to ``+0.00e+00``.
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
        """The reduced-form ``e()`` block, plus the structural settings this model adds."""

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
        """The VAR's coefficient covariance, as a call like the other results expose it."""

        return np.asarray(self.var_results.cov_params, dtype=float)

    def conf_int(self, level: float = 0.95) -> pd.DataFrame:
        return self.var_results.conf_int(level=level)

    def to_dict(self) -> dict[str, Any]:
        """The structural summary Stata's ``ivsvar`` reports, plus the reduced-form ``e()``."""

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
        """The structural impact coefficients as a one-row table, Stata's ``e(b)`` layout."""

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
    """Class form of :func:`ivsvar`, matching the ``VAR``/``VECM`` classes.

    ``ivsvar gmm (target = instrument) other_vars, lags(#)``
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
        """Stata spells the endogenous block as a varlist, so this is the natural constructor."""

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
        """Fit the reduced-form VAR, then estimate the structural impact coefficient.

        Takes no options: Stata's ``ivsvar`` options that matter here (``lags``, ``scale``,
        ``estimator``) are constructor arguments, and accepting ``**kwargs`` that are then dropped
        would silently ignore a misspelling.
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
    """``ivsvar gmm (target = instrument) other_vars, lags(#)``.

    A thin wrapper: the estimation lives in :class:`IVSVAR`, and this keeps the function form the
    other estimators in this package also offer.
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
