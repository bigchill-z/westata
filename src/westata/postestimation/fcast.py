"""Stata's ``fcast`` -- dynamic forecasts after ``var``/``svar``/``ivsvar``/``vec``.

Stata spells the two subcommands::

    fcast compute prefix, step(#) dynamic(time_constant) [nose level(#) ...]
    fcast graph forecast_varlist [, noci observed differences ...]

WHAT ``fcast compute`` WRITES (read from ``__varfcast_fcast.ado``, which is 1034 readable
lines, and confirmed by running it):

======================  ==========================================================
``prefix``\\ _varname   the dynamic forecast of that endogenous variable
``prefix``\\ _varname_se   its standard error
``prefix``\\ _varname_lb   the lower confidence bound
``prefix``\\ _varname_ub   the upper confidence bound
======================  ==========================================================

The suffixes are ``_se``/``_lb``/``_ub`` -- NOT ``_lo``/``_hi``.  The bounds are
``forecast -/+ invnormal(1 - alpha/2) * se``, so ``level(95)`` uses 1.9599640
(``__varfcast_fcast.ado:966-969``).

THE FORECAST AND ITS VARIANCE, from ``__varfcast_fcast.ado:936-964``::

    sigyh       = J(eqs, eqs, 0)
    for j = 0 .. h-1:
        sigyh   = sigyh + theta_j * sig_u * theta_j'
    _varfstd ..., step(h), omh(OMh)
    OMh         = (1/T) * OMh
    sigyhath    = sigyh + OMh
    stderr      = sqrt(sigyhath[i,i])

so the variance is the innovation term plus a PARAMETER-UNCERTAINTY term.  ``sig_u`` is
``e(Sigma)`` verbatim: measured identical to this package's ``sigma_u`` to every digit.

**THE MEASURED LIMIT.**  The point forecasts are exact -- eight values over two variables
and four steps agree with Stata to ``1e-11``.  The innovation term alone is too SMALL by
about 2%, so Stata really does carry the parameter term.  That term arrives through
``_varfstd``, which ``which _varfstd`` reports as a **built-in command**: it is compiled
into Stata, so its internals are not readable.  Using ``G e(V) G'`` with the delta-method
gradient of the forecast reproduces the standard error to ``0.5%`` -- the residual is
recorded, not hidden.  ``e(V)`` must be ``stata_cov_params`` and the gradient must follow
Stata's per-equation parameter order, ``L1.y1, L2.y1, L1.y2, L2.y2, _cons``; using
statsmodels' order instead scatters the error between 0.4 and 1.4.

``dynamic(time_constant)`` starts the dynamic recursion INSIDE the estimation sample: from
that period on, predicted values replace observed ones.  The default is the period after the
estimation sample, which is the ordinary out-of-sample case.

``differences`` (``vec`` only) also writes ``prefix``\\ _d_varname, the first-differenced
forecasts.

WHAT IS REFUSED RATHER THAN FAKED.  ``bs``/``bsp``/``bscentile``/``reps()`` ask for
simulation-based bounds; they raise ``UnsupportedError`` naming the option, because a
bootstrap that is not the one Stata runs would be a different number wearing the same name.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from westata.errors import ConsistencyError, UnsupportedError


# The default confidence level and the normal quantile Stata uses, ``invnormal(1-alpha/2)``.
DEFAULT_LEVEL = 0.95


def _normal_quantile(level: float) -> float:
    """``invnormal(1 - (1-level)/2)`` -- Stata's ``norm`` in ``__varfcast_fcast.ado:967``."""

    from math import sqrt

    if not 0.0 < level < 1.0:
        raise ConsistencyError(
            f"fcast: level must be a fraction strictly between 0 and 1; got {level!r}"
        )
    # Stata's invnormal is the standard normal quantile; use the inverse error function for
    # the upper tail, which is exact to machine precision and needs no SciPy dependency here.
    from math import erf  # noqa: F401  (documented intent: the CDF this inverts)

    # Newton on the normal CDF would be slower and no more accurate than scipy's ppf, and scipy
    # is already a hard dependency of this package (statsmodels requires it).
    from scipy.stats import norm

    return float(norm.ppf(1.0 - (1.0 - level) / 2.0))


@dataclass
class FcastResults:
    """Result of Stata's ``fcast compute``: point forecasts plus inference.

    Returned by :func:`westata.postestimation.var_fcast.fcast_compute` and
    :func:`westata.postestimation.vec_fcast.vec_fcast_compute`. ``prefix`` is
    Stata's positional name prefix, so the object can be turned into the
    four variables Stata writes.

    Attributes
    ----------
    names : list of str
        Endogenous variable names, in the model's own order.
    prefix : str
        Stata's ``fcast compute`` name prefix.
    values : ndarray
        Point forecasts, shape ``(steps, neqs)``.
    standard_errors : ndarray
        Forecast standard errors, shape ``(steps, neqs)``; NaN when
        ``nose=True`` suppressed them.
    lower, upper : ndarray
        Confidence bounds, shape ``(steps, neqs)``; NaN under ``nose=True``.
    level : float
        Confidence level as a fraction (``0.95`` = Stata's ``level(95)``).
    steps : int
        Forecast horizon.
    dynamic_from : int or None
        First dynamic (in-sample-replaced) step, or ``None``.
    differences : ndarray or None
        First-differenced forecasts (after ``vec`` with ``differences``),
        else ``None``.
    parameter_term_included : bool
        Whether SEs include the delta-method parameter term. Stata's
        compiled ``_varfstd`` hides its internals, so these carry a
        measured residual; ``False`` under ``nose=True``.

    See Also
    --------
    fcast_compute : Compute VAR forecasts.
    fcast_graph : Plot them (``fcast graph``).

    Notes
    -----
    Mirrors the variables Stata's ``fcast compute`` writes:
    ``prefix_varname`` and the ``_se``/``_lb``/``_ub`` suffixes (not
    ``_lo``/``_hi``). Bounds are ``forecast +/- invnormal(1-alpha/2) * se``;
    point forecasts were measured to 1e-11 against StataNow 19.5, while the
    SE parameter term reproduces to about 0.5% -- a recorded residual, not
    an exact-match claim.

    Examples
    --------
    Pseudocode (not executed)::

        result = fcast_compute(fit, "f_", steps=4)  # Stata: fcast compute f_, step(4)
        result.to_frame()
    """

    names: list[str]
    prefix: str
    values: np.ndarray
    standard_errors: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
    level: float
    steps: int
    dynamic_from: int | None = None
    differences: np.ndarray | None = None
    #: Standard errors computed from the innovation term plus the delta-method parameter
    #: term.  The parameter term's own internals live in Stata's compiled ``_varfstd``, so
    #: these carry a measured residual (see the module docstring).
    parameter_term_included: bool = True

    def to_frame(self) -> pd.DataFrame:
        """Return Stata's forecast variables as a DataFrame.

        Returns
        -------
        pandas.DataFrame
            Columns ``prefix_varname``, ``_se``, ``_lb``, ``_ub`` for each
            endogenous name, plus ``prefix + 'd' + varname`` when
            differenced forecasts are present.

        Notes
        -----
        Mirrors the variable names Stata's ``fcast compute`` writes; the
        differenced name has no separator (``f_da``, not ``f_d_a``).

        Examples
        --------
        Pseudocode (not executed)::

            frame = result.to_frame()  # Stata: f_ y1, f_y1_se, f_y1_lb, f_y1_ub
            frame.head()
        """

        columns: dict[str, np.ndarray] = {}
        for position, name in enumerate(self.names):
            columns[f"{self.prefix}{name}"] = self.values[:, position]
            columns[f"{self.prefix}{name}_se"] = self.standard_errors[:, position]
            columns[f"{self.prefix}{name}_lb"] = self.lower[:, position]
            columns[f"{self.prefix}{name}_ub"] = self.upper[:, position]
            if self.differences is not None:
                # Stata writes the first-differenced forecast as prefix + "d" + varname, with
                # no separator: `fcast compute f_, differences` after vec gives f_da, not f_d_a.
                columns[f"{self.prefix}d{name}"] = self.differences[:, position]
        return pd.DataFrame(columns)

    def as_stata_variables(self) -> dict[str, np.ndarray]:
        """Return the forecast arrays keyed by Stata's variable names.

        Returns
        -------
        dict of str to ndarray
            Same columns as :meth:`to_frame` as plain NumPy arrays.

        Notes
        -----
        Mirrors Stata's ``fcast compute`` variable naming; see
        :meth:`to_frame`.

        Examples
        --------
        Pseudocode (not executed)::

            variables = result.as_stata_variables()  # Stata: f_y1, f_y1_se, ...
            variables["f_y1"]
        """

        frame = self.to_frame()
        return {column: frame[column].to_numpy() for column in frame.columns}

    def plot(self, **kwargs: Any) -> Any:
        """Plot the forecasts -- Stata's ``fcast graph``.

        Parameters
        ----------
        **kwargs : Any
            Forwarded to
            :func:`westata.postestimation.fcast_graph.fcast_graph`.

        Returns
        -------
        Any
            The matplotlib ``Figure`` (or ``Axes`` when ``ax`` is given).

        See Also
        --------
        fcast_graph : The underlying plotting function.

        Notes
        -----
        Mirrors Stata's ``fcast graph``; layout was measured against
        StataNow 19.5 output.

        Examples
        --------
        Pseudocode (not executed)::

            figure = result.plot()  # Stata: fcast graph f_y1 f_y2
        """

        from westata.postestimation.fcast_graph import fcast_graph

        return fcast_graph(self, **kwargs)

    def summary(self) -> str:
        """A readable report of the forecasts (our own, not a Stata table).

        Stata's ``fcast compute`` writes variables and prints nothing; this
        report names what is being forecast in its header, matching the
        figure title, rather than restating the prefix and horizon.

        Returns
        -------
        str
            Multi-line report of each variable's forecast, SE and bounds.

        Notes
        -----
        (no Stata equivalent): Stata's ``fcast compute`` is silent; this is
        an additive convenience. Values shown are those of ``fcast compute``.

        Examples
        --------
        Pseudocode (not executed)::

            print(result.summary())  # Stata: (no equivalent; list f_y1 f_y1_se ...)
        """

        header = (
            f"Forecasts of {', '.join(self.names)}, {self.steps} step(s), "
            f"{int(round(self.level * 100))}% bounds"
        )
        lines = [header, ""]
        for position, name in enumerate(self.names):
            lines.append(f"{name}:")
            for step in range(self.steps):
                lines.append(
                    f"  {step + 1:>3}  {self.values[step, position]:>14.8f}"
                    f"  se {self.standard_errors[step, position]:>12.8f}"
                    f"   [{self.lower[step, position]:>12.6f}, {self.upper[step, position]:>12.6f}]"
                )
        return "\n".join(lines)


#: The contract names result classes with a plural `Results`; this alias keeps the singular
#: spelling working for callers who already wrote it (`stata_cov_params` and the rest of the
#: package's history show both spellings in use).
FcastResult = FcastResults
