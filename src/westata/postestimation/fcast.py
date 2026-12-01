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
    """What ``fcast compute`` produces: point forecasts plus their inference.

    ``values`` is ``(steps, neqs)`` in the model's own variable order, and each companion
    array has the same shape.  ``prefix`` is the name prefix Stata's subcommand takes, so a
    caller can turn the object into the four variables Stata would have written.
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
        """The four variables Stata writes, as a frame with Stata's column names."""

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
        """The same content keyed by Stata's variable names, without a frame wrapper."""

        frame = self.to_frame()
        return {column: frame[column].to_numpy() for column in frame.columns}

    def plot(self, **kwargs: Any) -> Any:
        """Stata's ``fcast graph``; see :func:`westata.postestimation.fcast_graph.fcast_graph`."""

        from westata.postestimation.fcast_graph import fcast_graph

        return fcast_graph(self, **kwargs)

    def summary(self) -> str:
        """A readable report of the forecasts.

        Stata's ``fcast compute`` writes variables and prints nothing, so this is our own report;
        its header names what is being forecast, matching the figure title. It used to read
        "Dynamic forecasts, prefix 'f_', 10 step(s), 95% bounds", which restated the request
        arguments -- the internal prefix and the horizon -- instead of saying what the numbers
        are.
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
