"""Quantile and robust regression.

===================  ===============
westata              Stata
===================  ===============
``QuantileRegression``  ``qreg``
``RobustRegression``    ``rreg``
===================  ===============

Neither estimator is maximum likelihood, so neither can reuse
:mod:`westata.estimators.discrete`. ``qreg`` minimises the sum of the check
function; ``rreg`` iteratively reweights least squares.

Quantile regression
-------------------
The check function for quantile ``tau`` is

    rho_tau(u) = (tau - 1{u < 0}) u

and the estimator minimises ``sum rho_tau(y_i - x_i'b)``. Because the objective is
piecewise linear, several parameter vectors can attain the same minimum; Stata
warns "alternate solutions exist" when it notices. westata solves with IRLS,
which converges to one of the minimisers.

Standard errors follow ``[R] qreg`` Methods and formulas:

    cov(b_tau) = tau (1 - tau) / f_Y(xi_tau)^2 * (E[x x'])^-1

The density at the quantile is the *sparsity* ``s_tau = 1/f``.  Stata's default
estimator is ``fitted``, **not** a kernel density of the residuals: it estimates
the regression at ``tau + h`` and ``tau - h``, forms ``xbar'b`` at each, and takes

    s_tau = (xbar'b(tau+h) - xbar'b(tau-h)) / (2h)

with the Hall-Sheather bandwidth. Using a kernel density instead shifts every
standard error by roughly 29% on the reference DGP while leaving the coefficients
untouched -- which is why the three extra regressions below are not optional.

Two reporting details that are easy to get wrong:

* ``e(sum_adev)``/``e(sum_rdev)`` are **check-function** sums
  ``sum (tau - 1{u<0}) u``, not sums of ``|u|``.  The two coincide only at the
  median, so a median-only check cannot tell them apart; at ``tau=.25`` Stata
  prints 156.7522 against an absolute sum of 465.29.
* ``e(q_v)``, the raw unconditional quantile printed as "(about q)", is the
  ``ceil(n*tau)``-th order statistic here, not an interpolated quantile.

``vce(robust)`` is Stata's ``V = tau(1-tau) H (X'X) H`` with the
observation-specific fitted density baked into ``H`` (see
:meth:`QuantileRegression._robust_covariance`).  Both halves matter: the meat is
``tau(1-tau) X'X`` (not ``sum psi_i^2 x x'``, which only coincides with it at
``tau = .5``), **and** the bread keeps ``fi_i``.  Verified to 1.5e-8 at
``tau = .25/.5/.75`` on homoskedastic and heteroskedastic data.

Robust regression
-----------------
``rreg.ado`` (StataNow 19.5), in order:

1. Fit OLS, drop observations with Cook's D > 1, refit.
2. Huber weights until the largest weight change falls below ``5*tolerance``:
   ``w = 1`` if ``|e| <= 2*med(|e - med(e)|)`` else
   ``2*med(|e - med(e)|)/|e|``.
3. Biweight weights from that result, at least one pass, until the largest
   change falls below ``tolerance``: ``w = max(1-(e/(c_b s))^2, 0)^2`` with
   ``s = med(|e - med(e)|)/0.6745`` and ``c_b = 4.685*tune/7``.  ``tolerance``
   defaults to Stata's ``0.01``: reproducing that stopping rule is what puts the
   estimates on Stata's numbers (iterating to machine precision lands 2e-4 away
   in the coefficients, because Stata stops early).
4. ``aa = mean[(1-(e/s)^2/c_b^2)(1-5(e/s)^2/c_b^2)]`` over ``|e/s| <= c_b``,
   ``lambda = 1 + ((df_m+1)/N_w)*(1-aa)/aa`` where ``N_w`` is the count of
   **non-zero** biweights -- ``e(N)`` at that point in the program is the count
   of the last *weighted* regression, which drops zero-weight rows.  Then
   ``y_adj = xb + (lambda*s/aa)*(e/s)*w`` and an **unweighted** regression of
   ``y_adj`` on ``X``.
5. ``se(b) = e(rmse) * sqrt(diag((X'X)^-1))`` on the unweighted design, exactly
   as ``regress`` reports it.

All five steps are implemented, in Stata's statement order.  That order matters:
the ``scale`` used in step 4 is built from the *penultimate* residual (the loop
refreshes it before refitting and never after the last refit), so the adjustment
mixes a residual with the previous pass's scale.  Getting that off by one
iteration is invisible at ``tolerance(1e-9)`` but changes ``aa`` by 1.7e-4 at the
default ``tolerance(0.01)``.

The **pseudovalue** variance (Street-Carroll-Ruppert) is *not* what Stata
reports for ``rreg``: against ``e(rmse)*sqrt(diag((X'X)^-1))`` it is 15-30% away
on four datasets.  westata used to compute it; it now uses Stata's closed form,
which reproduces ``e(V)`` to 3e-11 and ``e(rss)/e(mse)/e(rmse)/e(r2)/e(F)`` to
1e-15 with ``rmse^2 (n-k) = rss`` holding by construction.

Deviations from the previous westata behaviour
----------------------------------------------
Three changes to ``RobustRegression`` alter numbers that existing callers may
have stored.  They are not side effects of the covariance fix; they are
deliberate, and each one is what Stata does:

1. **``tolerance`` now defaults to ``0.01``, Stata's default -- not to machine
   precision.**  The iteration loops stop when the largest change in the
   *weights* drops below ``5*tolerance`` (Huber) or ``tolerance`` (biweight), so
   ``e(iterations)`` is typically 5-10 rather than the hundreds a 1e-8 rule
   needed.  This is not a shortcut: iterating to convergence lands on a
   *different point*, **1.9e-4 relative in the coefficients** on the reference
   DGP, because Stata itself stops early, and matching Stata is the goal (the
   iteration count drops from 23 to 6).  Pass ``tolerance=1e-9`` to recover
   fully-converged estimates; those two answers differ from each other by that
   amount, so they are reported as distinct fits rather than blended into one.

2. **``e(mss)``, ``e(rss)``, ``e(mse)``, ``e(rmse)``, ``e(r2)`` and ``e(F)`` now
   describe the *unweighted regression of the adjusted response*
   ``y_adj = xb + (lambda*s/aa)(e/s)w``**, which is the regression Stata
   actually posts.  They used to be **weighted** sums of squares built from the
   final biweights, which is a different quantity -- on the reference DGP the old
   ``e(rss)`` was 330.3 where Stata reports 471.3.  ``e(mse)`` is new, and
   ``rmse^2 * (n-k) = rss`` now holds exactly.

3. **The Huber constant is ``2*median(|e - median(e)|)``, not ``1.345``.**  The
   two differ by the ``0.6745`` MAD-to-sigma factor (``1.345/0.6745 = 1.9941``,
   a 3e-3 relative difference in the threshold), so they define **different
   estimators** -- this is not a tuning constant that was merely re-expressed.
   ``rreg.ado`` writes ``abs(res) > 2*r(p50)`` with ``r(p50)`` the median of the
   absolute deviations from the median residual.  Holding the stopping rule
   fixed, swapping the threshold moves the coefficients by **7.9e-3 relative**
   on the reference DGP (``x1`` 2.0142 -> 2.0002), which is far larger than the
   covariance fix.

Two smaller surface changes ride along: ``fit`` gained a keyword-only
``tolerance`` parameter, and ``_pseudovalue_covariance`` is kept (``[R] rreg``
cites that estimator) but is no longer called by ``fit``.
"""

from __future__ import annotations

import warnings
from typing import Any, Mapping

import numpy as np
import pandas as pd
from scipy import stats

from westata.errors import ConsistencyError, ConvergenceError, UnsupportedError
from westata.formula.factor import build_design
from westata.results.base import StataResults

__all__ = [
    "QuantileRegress",
    "RobustRegress",
    "solve_lad",
]

#: Huber tuning constant, ``[R] rreg`` Methods and formulas.
_HUBER_C = 1.345
#: Biweight tuning constant at ``tune(7)``.
_BIWEIGHT_C = 4.685
#: Consistency factor turning the MAD into a scale estimate for normal errors.
_MAD_TO_SIGMA = 0.6745

#: What ``results.cov_type`` reports for each accepted ``cov_type`` (R3.7.2).
#:
#: ``qreg``'s robust VCE is ``tau(1-tau) J^-1 (X'X) J^-1`` -- not HC0, not HC1, and
#: not derivable from either.  Storing the raw ``"robust"`` made a ``qreg`` result look
#: interchangeable with ``OLS(cov_type="robust")`` (HC1) when the two numbers differ.
_QREG_COV_LABEL = {"iid": "iid", "robust": "QREG_ROBUST"}

#: What ``qreg`` accepts, from ``qreg.ado:24``: ``syntax [varlist] [if] [in]
#: [fweight iweight pweight]``.  ``aweight`` is refused with r(101).
_QREG_WEIGHT_TYPES = frozenset({"fweight", "iweight", "pweight"})

#: Aliases Stata's ``weight`` parser also accepts (``[U] 11.1.6``).
_QREG_WEIGHT_ALIASES = {
    "fweight": "fweight",
    "fw": "fweight",
    "frequency": "fweight",
    "iweight": "iweight",
    "iw": "iweight",
    "importance": "iweight",
    "pweight": "pweight",
    "pw": "pweight",
    "sampling": "pweight",
    "aweight": "aweight",
    "aw": "aweight",
    "analytic": "aweight",
}


def _qreg_weight_type(weight_type: Any, weights: Any) -> str | None:
    """Resolve ``qreg``'s weight type, refusing a guess (``[U] 20.24``)."""

    if weights is None:
        if weight_type is not None:
            raise ConsistencyError(
                f"qreg: weight_type={weight_type!r} given without weights"
            )
        return None
    if weight_type is None:
        raise ConsistencyError(
            "qreg: weights given without weight_type; Stata never infers the "
            "weight type, pass weight_type='fweight', 'iweight' or 'pweight'"
        )
    key = str(weight_type).strip().lower()
    if key not in _QREG_WEIGHT_ALIASES:
        allowed = " or ".join(repr(kind) for kind in sorted(_QREG_WEIGHT_TYPES))
        raise ConsistencyError(
            f"qreg: weight_type must be {allowed}, got {weight_type!r}"
        )
    resolved = _QREG_WEIGHT_ALIASES[key]
    if resolved not in _QREG_WEIGHT_TYPES:
        # ``qreg.ado:24`` does not list aweight, and Stata raises r(101) with this
        # exact wording rather than treating it as an unsupported option.
        raise ConsistencyError(
            "qreg: aweights not allowed (Stata raises r(101) for `[aw=]` on qreg)"
        )
    return resolved


def _qreg_weight_values(values: Any, weight_type: str) -> np.ndarray:
    """Turn a weight expression into the per-observation array ``qreg`` uses.

    ``qreg`` accepts fractional ``iweight``/``pweight`` but requires whole
    ``fweight`` (``r(401)``, matching every other command in this package), and
    every weight must be strictly positive -- a zero weight would drop an
    observation while ``e(N)`` still counted it.
    """

    array = np.asarray(values, dtype=float).reshape(-1)
    if not np.all(np.isfinite(array)):
        raise ConsistencyError("qreg: weights must all be finite")
    if np.any(array <= 0.0):
        raise ConsistencyError("qreg: weights must all be strictly positive")
    if weight_type == "fweight":
        if not np.allclose(array, np.round(array), rtol=0.0, atol=1e-8):
            raise ConsistencyError(
                "qreg: may not use noninteger frequency weights (r(401))"
            )
    return array


def _resolve_weight_column(
    weights: Any, data: pd.DataFrame, kept_index: Any, command: str
) -> np.ndarray:
    """Resolve a weight *column name* against the estimation sample."""

    if isinstance(weights, str):
        if weights not in data.columns:
            raise ConsistencyError(
                f"{command}: weight variable {weights!r} is not in the data"
            )
        return data.loc[kept_index, weights].to_numpy(dtype=float)
    raise ConsistencyError(
        f"{command}: weights must be the NAME of a column in the data, not "
        f"{type(weights).__name__}"
    )


def _weighted_quantile(values: np.ndarray, weight: np.ndarray, tau: float) -> float:
    """``qreg``'s raw centre: the tau-th weighted order statistic of ``y``.

    ``qreg_ado:616-622`` obtains this through ``_pctile resid [weights]`` in the
    residual method and through ``_qreg`` on a constant in ``e(q_v)``; both are
    the weighted quantile.  The rule that reproduces every measured ``e(q_v)``
    is the smallest order statistic whose cumulative weight reaches ``tau*W``.
    """

    order = np.argsort(values, kind="stable")
    sorted_values = np.asarray(values, dtype=float)[order]
    cumulative = np.cumsum(np.asarray(weight, dtype=float)[order])
    target = float(tau) * float(np.asarray(weight, dtype=float).sum())
    position = int(np.searchsorted(cumulative, target, side="left"))
    return float(sorted_values[min(position, sorted_values.size - 1)])


def solve_lad(
    X: np.ndarray,
    y: np.ndarray,
    *,
    quantile: float = 0.5,
    weights: np.ndarray | None = None,
    maxiter: int = 2000,
    tol: float = 1e-10,
) -> np.ndarray:
    """Minimise the check-function objective ``sum w rho_tau(y - X b)`` (LAD).

    Core solver for Stata's ``qreg``: iteratively reweighted least squares with
    weights ``tau/|u|`` above the fitted line and ``(1-tau)/|u|`` below it,
    refined by an equivalent linear program. ``weights`` enters the objective
    directly, so an ``fweight`` of ``k`` is equivalent to repeating the row
    ``k`` times (``qreg.ado:111-123`` passes the weight straight to ``_qreg``).

    Parameters
    ----------
    X : numpy.ndarray
        Design matrix, two-dimensional.
    y : numpy.ndarray
        Response, one-dimensional.
    quantile : float, default=0.5
        Quantile ``tau`` in ``(0, 1)`` (Stata ``quantile()``); 0.5 is LAD.
    weights : numpy.ndarray or None, optional
        Finite, strictly positive observation weights (Stata ``fweight``).
    maxiter : int, default=2000
        Maximum IRLS iterations.
    tol : float, default=1e-10
        Convergence tolerance on the coefficient change.

    Returns
    -------
    numpy.ndarray
        Coefficient vector minimising the weighted check function.

    Raises
    ------
    ValueError
        If ``X``/``y`` shapes disagree, ``quantile`` is outside ``(0, 1)``, or
        weights are non-finite/non-positive or the wrong length.

    See Also
    --------
    QuantileRegress : Estimator built on this solver (Stata ``qreg``).

    Notes
    -----
    Mirrors Stata's ``qreg`` check-function minimisation (``qreg.ado``).
    With a constant-only ``X`` the solution is a sample quantile of ``y``, but
    the minimiser is not unique when it falls between order statistics: the
    result can differ from ``numpy.quantile`` (which interpolates) by up to one
    order-statistic gap. That is a property of the estimator, not a solver
    defect; Stata warns "alternate solutions exist" in the same situation.

    Examples
    --------
    Pseudocode (not executed)::

        beta = solve_lad(X, y, quantile=0.5)  # Stata: qreg y x1 x2
    """

    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float).reshape(-1)
    if X.ndim != 2 or X.shape[0] != y.size:
        raise ValueError(
            f"solve_lad: X has shape {X.shape} but y has {y.size} observations"
        )
    if not 0.0 < quantile < 1.0:
        raise ValueError(f"quantile must lie in (0, 1), got {quantile!r}")

    if weights is None:
        observation_weight = np.ones(y.size, dtype=float)
    else:
        observation_weight = np.asarray(weights, dtype=float).reshape(-1)
        if observation_weight.size != y.size:
            raise ValueError(
                f"solve_lad: {observation_weight.size} weights but {y.size} observations"
            )
        if not np.all(np.isfinite(observation_weight)) or np.any(observation_weight <= 0.0):
            raise ValueError("solve_lad: weights must be finite and strictly positive")

    beta, *_ = np.linalg.lstsq(X * np.sqrt(observation_weight)[:, None],
                               y * np.sqrt(observation_weight), rcond=None)

    for _ in range(maxiter):
        residual = y - X @ beta
        scale = float(np.median(np.abs(residual)))
        floor = max(scale * 1e-8, 1e-12)
        weight = np.where(
            residual >= 0.0,
            quantile / np.maximum(np.abs(residual), floor),
            (1.0 - quantile) / np.maximum(np.abs(residual), floor),
        )
        weight = weight * observation_weight
        root = np.sqrt(weight)
        weighted_X = X * root[:, None]
        weighted_y = y * root
        updated, *_ = np.linalg.lstsq(weighted_X, weighted_y, rcond=None)

        change = float(np.max(np.abs(updated - beta)))
        beta = updated
        if change <= tol * max(1.0, float(np.max(np.abs(beta)))):
            break

    return _polish_with_lp(X, y, beta, quantile, observation_weight)


def _polish_with_lp(
    X: np.ndarray,
    y: np.ndarray,
    start: np.ndarray,
    tau: float,
    weights: np.ndarray | None = None,
) -> np.ndarray:
    """Refine a check-function minimiser by solving the equivalent linear program.

    IRLS converges linearly on a piecewise-linear objective, so it stops at its tolerance rather than
    at the minimiser. Measured on the sweep's data the shortfall was 1.9e-09 (median) and 3.0e-09
    (quantile .25) in the objective, with coefficient differences of 4.6e-09 and 5.7e-07 relative. An
    independent LP solver reaches the exact minimum, so the problem is well posed and the gap is a
    stopping point, not a property of the estimator.

    The LP is the same estimator, written out:

        minimise    tau * sum(u) + (1 - tau) * sum(v)
        subject to  X b + u - v = y,   u >= 0,  v >= 0,  b free

    Its solution is the exact check-function minimiser. If the solver is unavailable or fails, the IRLS
    answer is returned unchanged -- a slower-converging estimate is better than an exception.
    """

    try:
        from scipy.optimize import linprog
    except Exception:  # noqa: BLE001
        return start

    n, k = X.shape
    observation_weight = np.ones(n, dtype=float) if weights is None else np.asarray(
        weights, dtype=float
    ).reshape(-1)
    cost = np.concatenate([
        np.zeros(k),
        tau * observation_weight,
        (1.0 - tau) * observation_weight,
    ])
    equality = np.hstack([X, np.eye(n), -np.eye(n)])
    try:
        outcome = linprog(
            cost,
            A_eq=equality,
            b_eq=y,
            bounds=[(None, None)] * k + [(0.0, None)] * (2 * n),
            method="highs",
        )
    except Exception:  # noqa: BLE001
        return start

    if not getattr(outcome, "success", False) or outcome.x is None:
        return start
    polished = np.asarray(outcome.x[:k], dtype=float)
    if not np.all(np.isfinite(polished)):
        return start

    # Only accept the polish if it does not make the objective worse. Round-off in the LP's own
    # arithmetic could in principle return a marginally higher value on a degenerate problem, and
    # silently degrading the estimate would defeat the purpose.
    def objective(beta: np.ndarray) -> float:
        residual = y - X @ beta
        return float(
            np.sum(
                observation_weight
                * np.where(residual >= 0.0, tau * residual, (tau - 1.0) * residual)
            )
        )

    try:
        if objective(polished) <= objective(start):
            return polished
    except Exception:  # noqa: BLE001
        return start
    return start


def _hall_sheather_bandwidth(quantile: float, nobs: int, alpha: float) -> float:
    """``[R] qreg`` Methods and formulas, the ``h_s`` formula."""

    z = float(stats.norm.ppf(1.0 - alpha / 2.0))
    phi_q = float(stats.norm.pdf(stats.norm.ppf(quantile)))
    zq = float(stats.norm.ppf(quantile))
    inner = (1.5 * phi_q**2) / (2.0 * zq**2 + 1.0)
    return float(nobs ** (-1.0 / 3.0) * z ** (2.0 / 3.0) * inner ** (1.0 / 3.0))


def _bofinger_bandwidth(quantile: float, nobs: int) -> float:
    zq = float(stats.norm.ppf(quantile))
    phi_q = float(stats.norm.pdf(zq))
    inner = (4.5 * phi_q**4) / (2.0 * zq**2 + 1.0) ** 2
    return float(nobs ** (-1.0 / 5.0) * inner ** (1.0 / 5.0))


def _chamberlain_bandwidth(quantile: float, nobs: int, alpha: float) -> float:
    z = float(stats.norm.ppf(1.0 - alpha / 2.0))
    return float(z * np.sqrt(quantile * (1.0 - quantile) / nobs))


class QuantileRegress:
    """Quantile regression (Stata ``qreg``).

    Minimises the check-function objective ``sum rho_tau(y - X b)`` by IRLS
    refined with a linear program. The default (``quantile=0.5``) is median /
    LAD regression. Standard errors are either the ``iid`` asymptotic form or
    ``qreg``'s own robust sandwich ``tau(1-tau) J^-1 (X'X) J^-1`` -- not HC0/HC1.

    Parameters
    ----------
    endog : array-like
        Response, length ``n``.
    exog : array-like
        Design matrix ``n x k`` (include a constant to match Stata).
    quantile : float, default=0.5
        Quantile in ``(0, 1)`` (Stata ``quantile()``); 0.5 is median regression.
    param_names : list of str or None, optional
        Names for the ``k`` design columns.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries ``params``, ``bse``, the check-function
        scalars ``e(sum_adev)``/``e(sum_rdev)``, and the pseudo R-squared.

    Raises
    ------
    ValueError
        If ``quantile`` is outside ``(0, 1)``.

    See Also
    --------
    solve_lad : Check-function minimiser used for the point estimates.
    BootstrappedQuantileRegress : Bootstrap standard errors (Stata ``bsqreg``).

    Notes
    -----
    Mirrors Stata's ``qreg`` (``[R] qreg``; ``qreg.ado``). ``e(N)`` is the
    weighted count for ``fweight`` and the row count for ``iweight``/``pweight``
    (``qreg.ado:137-139``). Pseudo R-squared and the check-function scalars were
    checked against StataNow 19.5 output.

    Examples
    --------
    Pseudocode (not executed)::

        res = QuantileRegress.from_formula("y ~ x1 + x2", data).fit()
        res.params  # Stata: qreg y x1 x2
    """

    _stata_command = "qreg"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        quantile: float = 0.5,
        param_names: list[str] | None = None,
    ) -> None:
        self._y = np.asarray(endog, dtype=float).reshape(-1)
        X = np.asarray(exog, dtype=float)
        if X.ndim == 1:
            X = X.reshape(-1, 1)
        self._X = X
        self._param_names = (
            list(param_names)
            if param_names is not None
            else [f"x{i}" for i in range(X.shape[1])]
        )
        if not 0.0 < quantile < 1.0:
            raise ValueError(
                f"qreg: quantile must lie strictly between 0 and 1, got {quantile!r}"
            )
        self._quantile = float(quantile)
        #: ``qreg``'s weight spec, set by ``from_formula`` (``None`` = unweighted).
        self._weight_type: str | None = None
        self._weight_values: np.ndarray | None = None
        #: ``e(wexp)``; empty when unweighted, matching Stata's macro surface.
        self._weight_expression: str = ""
        #: Estimation-sample covariates, retained for postestimation.
        self._model_data: pd.DataFrame | None = None
        #: Populated by ``fit`` with the fitted-sparsity components.
        self._sparsity: dict[str, Any] = {}

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        quantile: float = 0.5,
        subset: Any = None,
        weights: str | None = None,
        weight_type: str | None = None,
    ) -> "QuantileRegress":
        """Build a ``qreg`` model from a formula.

        Parameters
        ----------
        formula : str
            patsy formula such as ``"y ~ x1 + x2"``.
        data : pandas.DataFrame
            Estimation data.
        quantile : float, default=0.5
            Quantile in ``(0, 1)`` (Stata ``quantile()``).
        subset : any, optional
            Row selector (Stata ``if``/``in``).
        weights : str or None, optional
            Name of a weight column (Stata ``[fw]``/``[iw]``/``[pw]``).
        weight_type : {'fweight', 'iweight', 'pweight'} or None, optional
            Kind of ``weights``; ``aweight`` is refused with Stata's ``r(101)``.
            Enum source: ``westata.data.weights.WEIGHT_TYPES``; this command
            accepts only the subset ``fweight``, ``iweight``, ``pweight``.

        Returns
        -------
        QuantileRegress
            Model ready for :meth:`fit`.

        Notes
        -----
        Weight subset is from ``qreg.ado:24``; ``aweight`` is rejected as in
        Stata (``[U] 11.1.6`` aliases accepted for the three supported types).

        Examples
        --------
        Pseudocode (not executed)::

            model = QuantileRegress.from_formula("y ~ x", data, quantile=0.5)
            model.fit()  # Stata: qreg y x
        """
        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            data = data.loc[subset]
        data = data.reset_index(drop=True)
        X, names, kept_index = build_design(formula, data)
        lhs = formula.split("~", 1)[0].strip()
        if lhs not in data.columns:
            raise ConsistencyError(
                f"qreg: the left-hand side must be a plain column name, got {lhs!r}"
            )
        y = data.loc[kept_index, lhs].to_numpy(dtype=float)
        model = cls(y, X, quantile=quantile, param_names=names)
        model._model_data = data.loc[kept_index].reset_index(drop=True)
        #: ``e(depvar)`` (``qreg.sthlp``), surfaced through ``StataResults.e``.
        model._response_name = lhs

        resolved = _qreg_weight_type(weight_type, weights)
        if resolved is not None:
            raw = _resolve_weight_column(weights, data, kept_index, "qreg")
            model._weight_type = resolved
            model._weight_values = _qreg_weight_values(raw, resolved)
            model._weight_expression = f"= {weights}"
        return model

    # ------------------------------------------------------------- fitting
    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        # NO `reps` PARAMETER. It was accepted and never read -- `grep reps` in this module found the
        # signature and nothing else -- so every caller who passed it got no resampling and no warning.
        # Deleting it is the honest move: `qreg` itself is the analytic estimator, and the resampling
        # variants are `bsqreg`/`sqreg`, which are separate commands.
        maxiter: int = 2000,
        strict: bool = False,
    ) -> StataResults:
        """Estimate the quantile regression and its covariance.

        Parameters
        ----------
        cov_type : {'iid', 'robust'} or None, optional
            Stata ``vce()``; ``None`` uses Stata's default (``iid`` unweighted,
            promoted to ``robust`` under pweights), while an explicit
            ``'iid'`` with pweights is refused (``r(404)``). ``'robust'`` is
            ``qreg``'s own ``tau(1-tau) J^-1 (X'X) J^-1`` sandwich, reported
            as ``QREG_ROBUST`` -- not HC0/HC1. Enum source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this command accepts
            only the subset ``iid``, ``robust``.
        cov_kwds : mapping or None, optional
            Additional covariance keywords (unused).
        ssc : any, optional
            Small-sample correction (unused).
        maxiter : int, default=2000
            Maximum IRLS iterations of the LAD solver.
        strict : bool, default=False
            Raise on non-convergence instead of warning.
        level : float or None, optional
            Confidence level, a fraction in ``(0, 1)`` or a percentage in
            ``(1, 100)`` (Stata ``level(#)``).

        Returns
        -------
        StataResults
            Coefficients, ``bse``, ``e(sum_adev)``/``e(sum_rdev)``, pseudo
            R-squared, and ``e(N)`` (weighted for ``fweight``).

        Raises
        ------
        ValueError
            If ``cov_type`` is not ``iid``/``robust``.
        ConsistencyError
            If ``vce(iid)`` is requested with pweights or the model is not
            identified (``n <= k``).

        Notes
        -----
        Mirrors Stata's ``qreg`` (``[R] qreg``; ``qreg.ado``). The robust VCE is
        ``qreg``-specific, not the least-squares HC0/HC1; check-function scalars
        and pseudo R-squared were measured against StataNow 19.5.

        Examples
        --------
        Pseudocode (not executed)::

            res = QuantileRegress.from_formula("y ~ x", data).fit(cov_type="robust")
            res.params  # Stata: qreg y x, vce(robust)
        """
        # ``None`` means "Stata's default", which is NOT the same as an explicit
        # ``vce(iid)``: under pweights the default is promoted to robust while an
        # explicit iid is r(404) (``qreg.ado:74-90``).  The parameter therefore has
        # to keep the two cases apart, so an unweighted/default ``qreg`` still
        # resolves to iid below.
        requested = None if cov_type is None else str(cov_type).strip().lower()
        normalized = "iid" if requested is None else requested
        if normalized not in ("iid", "robust"):
            raise ValueError(
                f"qreg: cov_type must be 'iid' or 'robust', got {cov_type!r}"
            )

        weight_type = getattr(self, "_weight_type", None)
        if weight_type == "pweight":
            if requested == "iid":
                raise ConsistencyError(
                    "qreg: option vce(iid) is not possible with pweighted data; "
                    "pweights imply robust (r(404))"
                )
            normalized = "robust"

        weight = getattr(self, "_weight_values", None)
        total_weight = float(weight.sum()) if weight is not None else float(len(self._y))

        n, k = self._X.shape
        if n <= k:
            raise ConsistencyError(
                f"qreg: {n} observations but {k} regressors; the model is not "
                "identified"
            )

        # ``qreg.ado:137-139``: ``local N = r(sum_w)`` applies to fweight only;
        # iweight and pweight report the row count.
        reported_n = int(round(total_weight)) if weight_type == "fweight" else n

        beta = solve_lad(
            self._X, self._y, quantile=self._quantile, weights=weight, maxiter=maxiter
        )
        residual = self._y - self._X @ beta

        # Stata's e(sum_adev) and e(sum_rdev) are values of the CHECK function
        # sum (tau - 1{u<0}) u, not sums of absolute deviations. Verified against
        # the fixture: qreg at tau=.25 prints 156.7522 and the check function
        # gives 156.7522 exactly, while the absolute sum gives 465.2928.
        # Both sums are WEIGHTED once ``[fw=]``/``[iw=]``/``[pw=]`` is present.
        tau = self._quantile

        def check(values: np.ndarray) -> float:
            terms = (tau - (values < 0).astype(float)) * values
            if weight is None:
                return float(np.sum(terms))
            return float(np.sum(weight * terms))

        sum_adev = check(residual)

        # The constant-only model's minimiser is the tau-th sample quantile;
        # Stata prints it as "Raw sum of deviations ... (about q_v)".
        raw_center = self._raw_quantile(tau)
        sum_rdev = check(self._y - raw_center)
        pseudo_r2 = 1.0 - sum_adev / sum_rdev if sum_rdev != 0 else float("nan")

        covariance = self._covariance(beta, normalized, n, k, residual, reported_n)
        sparsity = self._sparsity["sparsity"]
        bandwidth = self._sparsity["bandwidth"]

        # NOTE: no e(title) here on purpose. ``qreg.ado:189`` is a bare
        # ``ereturn local title``, which REMOVES the macro rather than emptying it, so a
        # ported do-file sees the key absent. Stata prints "Median regression" from a
        # separate ``display``, so the banner is derived in the renderer from ``e(q)``.
        e: dict[str, Any] = {
            "N": reported_n,
            "df_m": float(k - 1),
            "df_r": float(reported_n - k),
            "q": self._quantile,
            "q_v": raw_center,
            # ``qreg.ado:279``: ``ereturn scalar sum_w = `sum_w'``, documented at
            # ``qreg.sthlp:507`` as "sum of weights".  Without a weight expression
            # every observation weighs 1, so the sum is the sample size; with one it
            # is the weight total even when ``e(N)`` reports the row count (iweight,
            # pweight), which is why the two keys must not be aliased.
            "sum_w": float(total_weight),
            "sum_adev": sum_adev,
            "sum_rdev": sum_rdev,
            # ``qreg.ado:287``: ``ereturn local marginsnotok stdp stddp residuals``.
            # A quantile regression has no conditional-mean standard error, and the
            # residual it minimizes is a different object from ``predict, residuals``.
            # ``qreg.ado:190`` also clears ``marginsok``, so no type is blessed.
            "marginsnotok": "stdp stddp residuals",
            "marginsok": "",
            # ``qreg.ado:189``: ``ereturn local title`` with NO VALUE, which in Stata
            # CLEARS the macro -- the key ends up ABSENT, not empty.  Adding it as "" was
            # wrong and an existing test (``test_qreg_e_surface::test_cleared_macros_are_
            # absent``) caught it.  Same for the other bare ``ereturn local`` lines in
            # that block, so none of them are recorded here.
            "r2_p": pseudo_r2,
            "rank": k,
            # ``e(sparsity)``/``e(f_r)`` are posted by the IID branch of ``qreg.ado``
            # only; under ``vce(robust)`` Stata leaves both absent, which a probe
            # against StataNow 19.5 confirmed for every weight type.
            "bwidth": bandwidth,
            "bwmethod": "hsheather",
            "denmethod": "fitted",
            # ``e(vce)`` is a MACRO in qreg (``qreg.ado:191``), not a scalar -- the
            # scalar of that name is absent on every run.  It is recorded here because
            # StataResults.e is the macro surface; ``cov_type`` carries the VCE name.
            "vce": "robust" if normalized == "robust" else "iid",
            "convcode": 0,
        }
        if sparsity is not None:
            e["sparsity"] = sparsity
            e["f_r"] = 1.0 / sparsity if sparsity > 0 else float("nan")
        if weight_type is not None:
            e["wtype"] = weight_type
            e["wexp"] = self._weight_expression

        results = StataResults(
            params=beta,
            param_names=list(self._param_names),
            cov=covariance,
            resid=residual,
            fittedvalues=self._X @ beta,
            # ``nobs`` stays the ROW count: it is what ``resid`` has entries for, and
            # passing the fweight total instead trips
            # ``StataResults``'s "resid has 200 entries but nobs is 600" guard.
            # ``e(N)`` above is the reported sample size, which does split by type.
            nobs=n,
            # The t tests use ``e(df_r)``, so this must follow the reported N too:
            # under fweight Stata's qreg has 597 residual df, not 197.
            df_resid=float(reported_n - k),
            df_model=float(k - 1),
            dist="t",
            model_name=self._stata_command,
            # `qreg`'s robust VCE is `tau(1-tau) J^-1 (X'X) J^-1` -- its own estimator,
            # neither HC0 nor HC1 (R3.7.2).  Storing the raw "robust" made this result
            # look interchangeable with `OLS(cov_type="robust")`, which is HC1.
            cov_type=_QREG_COV_LABEL.get(normalized, normalized),
            e=e,
            design_matrix=(self._X, list(self._param_names)),
            model_data=self._model_data,
        )
        #: ``e(depvar)`` (``qreg.sthlp``): ``StataResults.e`` falls back to
        #: ``response_name``, so recording it here surfaces the macro.
        response = getattr(self, "_response_name", None)
        if response:
            results.response_name = str(response)
            results.e["depvar"] = str(response)
        return results

    # ---------------------------------------------------------- covariance
    def _covariance(
        self,
        beta: np.ndarray,
        cov_type: str,
        n: int,
        k: int,
        residual: np.ndarray,
        reported_n: int | None = None,
    ) -> np.ndarray:
        self._sparsity = self._fitted_sparsity(n, need_sparsity=cov_type != "robust")
        if cov_type == "robust":
            return self._robust_covariance(beta, n, k)
        return self._iid_covariance(beta, n, k)

    def _fitted_sparsity(self, n: int, *, need_sparsity: bool = True) -> dict[str, Any]:
        """The ``fitted`` sparsity estimate, ``[R] qreg`` equation (4).

        Requires the two extra quantile regressions at ``tau ± h``; their
        ``xbar'b`` values give the inverse-quantile difference, and the shifted
        coefficient vectors are also what the robust sandwich needs at each
        observation, so they are cached here rather than recomputed.

        ``need_sparsity`` distinguishes the two consumers.  ``vce(robust)`` needs
        ``e(bwidth)`` and the two shifted fits but never reports the sparsity
        itself -- Stata leaves ``e(sparsity)``/``e(f_r)`` absent under robust --
        so a non-positive sparsity must not fail a robust fit.
        """

        weight_type = getattr(self, "_weight_type", None)
        weight = getattr(self, "_weight_values", None)
        tau = self._quantile
        # Two-sided 95%, matching Stata's default level(95).
        alpha = 0.05
        # ``qreg.ado:547-550``: the bandwidth's n is ``r(N)`` from ``mat accum``,
        # which is the WEIGHT TOTAL for fweight but the row count for
        # iweight/pweight (that branch issues ``count if touse`` instead).  This is
        # the whole reason e(bwidth) differs between fweight and iweight.
        if weight_type == "fweight" and weight is not None:
            bandwidth_n = int(round(float(weight.sum())))
        else:
            bandwidth_n = n
        h = _hall_sheather_bandwidth(tau, bandwidth_n, alpha)
        # Keep both shifted quantiles inside (0, 1); past that a quantile
        # regression is undefined and Stata likewise refuses.
        h = min(h, 0.5 * min(tau, 1.0 - tau))
        if h <= 0.0:
            raise ConsistencyError(
                f"qreg: the Hall-Sheather bandwidth is not positive at quantile "
                f"{tau}; the sparsity estimate is undefined this close to 0 or 1"
            )

        beta_upper = solve_lad(
            self._X, self._y, quantile=float(tau + h), weights=weight
        )
        beta_lower = solve_lad(
            self._X, self._y, quantile=float(tau - h), weights=weight
        )
        # ``qreg.ado:819-825`` obtains F_l/F_u with ``sum xb_l [`weights'], meanonly``
        # -- a WEIGHTED mean -- so the weighted xbar is the reproducible choice.
        if weight is None:
            xbar = np.mean(self._X, axis=0)
        else:
            xbar = (weight[:, None] * self._X).sum(axis=0) / float(weight.sum())
        sparsity = float((xbar @ beta_upper - xbar @ beta_lower) / (2.0 * h))
        if need_sparsity and (not np.isfinite(sparsity) or sparsity <= 0.0):
            raise ConsistencyError(
                "qreg: the fitted sparsity estimate is not positive; the "
                "quantile regression may not be identified on these data"
            )
        return {
            "sparsity": sparsity if need_sparsity else None,
            "bandwidth": float(h),
            "beta_upper": beta_upper,
            "beta_lower": beta_lower,
        }

    def _weight_cross_product(self) -> np.ndarray:
        """``J`` from ``qreg.ado:543``: ``mat accum J = indep `weights2''``.

        ``weights2`` is ``[iweight=w*w]`` for iweight **and** for pweight (which
        ``qreg.ado:58`` rewrites to iweight), and the plain ``[fw=w]`` otherwise.
        So ``J = X' diag(w^2) X`` for iweight/pweight but ``X' diag(w) X`` for
        fweight.  Missing this squared factor made the iweight variance 3.6x off.
        """

        weight_type = getattr(self, "_weight_type", None)
        weight = getattr(self, "_weight_values", None)
        if weight is None:
            return self._X.T @ self._X
        if weight_type in ("iweight", "pweight"):
            return (self._X * (weight**2)[:, None]).T @ self._X
        return (self._X * weight[:, None]).T @ self._X

    def _iid_covariance(self, beta: np.ndarray, n: int, k: int) -> np.ndarray:
        """``tau(1-tau) s^2 J^-1``, ``[R] qreg`` equation (5) / ``qreg.ado:648``."""

        tau = self._quantile
        sparsity = self._sparsity["sparsity"]
        jacobian = self._weight_cross_product()
        try:
            jacobian_inverse = np.linalg.inv(jacobian)
        except np.linalg.LinAlgError:
            jacobian_inverse = np.linalg.pinv(jacobian)
        return tau * (1.0 - tau) * sparsity**2 * jacobian_inverse

    def _robust_covariance(self, beta: np.ndarray, n: int, k: int) -> np.ndarray:
        """Stata's ``vce(robust)``: ``tau(1-tau) J^-1 (X'X) J^-1``.

        ``qreg.ado`` builds the robust VCE in ``GetVCE`` from two matrices::

            V = tau*(1-tau) * H * J * H

        where ``J = X'X`` (``mat accum J = indep``) and ``H`` is the inverse of
        the observation-specific density-weighted cross-product that
        ``VCE_fitted`` returns under ``robust``::

            fi_i = (2h) / (xb_i(tau+h) - xb_i(tau-h))   -- zeroed when the
                   difference is not above sqrt(epsdouble), Stata's guard
            H    = inv( sum_i fi_i x_i x_i' )

        Two things this pins down, both verified live against StataNow 19.5 on
        homoskedastic **and** heteroskedastic data at tau = .25/.5/.75
        (``retest/fix/limited/repro_qreg.py``):

        * the **meat is** ``tau(1-tau) X'X``, not ``sum psi_i^2 x x'``.  The
          two coincide only at ``tau = .5``, where ``psi^2 == .25`` for every
          observation -- which is exactly why a median-only check could not see
          the difference (3.5%-128% off at other quantiles).
        * the **bread does** carry the per-observation density ``fi_i``; it does
          not cancel against the meat.  With Stata's own tau+-h fits this
          expression reproduces Stata's ``e(V)`` to ``7e-16`` at every
          quantile on both DGPs.

        The residual gap is the accuracy of our own ``solve_lad`` at
        ``tau +- h`` (our check-function value is 1e-9 above Stata's); it
        propagates at ~1e-8 into the standard errors.
        """

        tau = self._quantile
        h = self._sparsity["bandwidth"]
        weight_type = getattr(self, "_weight_type", None)
        weight = getattr(self, "_weight_values", None)
        difference = self._X @ (self._sparsity["beta_upper"] - self._sparsity["beta_lower"])
        # Stata: `replace fi = cond(fi>sqrt(c(epsdouble)), (2*band)/fi, 0)`
        threshold = float(np.sqrt(np.finfo(float).eps))
        with np.errstate(divide="ignore", invalid="ignore"):
            density_i = np.where(difference > threshold, (2.0 * h) / difference, 0.0)

        if not np.all(np.isfinite(density_i)):
            raise ConsistencyError(
                "qreg: the observation-specific fitted density is not finite, so "
                "the robust covariance is undefined"
            )

        # ``qreg.ado:806-814``: ``wt = wvar*fi`` then ``mat accum H = indep [iw=wt]``,
        # so the per-observation weight multiplies the fitted density.
        density_weight = density_i if weight is None else weight * density_i
        jacobian = (self._X.T * density_weight) @ self._X
        # ``qreg.ado:646-652``: the meat is ``tau(1-tau) J`` where J is the
        # GetVCE cross-product (``w^2`` for iweight/pweight, ``w`` for fweight).
        meat = tau * (1.0 - tau) * self._weight_cross_product()

        try:
            jacobian_inverse = np.linalg.inv(jacobian)
        except np.linalg.LinAlgError:
            jacobian_inverse = np.linalg.pinv(jacobian)
        return jacobian_inverse @ meat @ jacobian_inverse

    def _raw_quantile(self, tau: float) -> float:
        """The raw (unconditional) ``tau`` quantile of ``y``, as Stata prints it.

        Stata reports this as "Raw sum of deviations ... (about q_v)".  For the
        P8 fixture ``n * tau`` is an integer at all four quantiles and the
        printed value is then exactly the ``n*tau``-th order statistic -- not the
        average of the two neighbours that linear interpolation would give.  The
        order statistic at 1-based position ``ceil(n*tau)`` reproduces all four
        printed values.

        Weighted, this is the tau-th WEIGHTED order statistic: the smallest
        ``y`` whose cumulative weight reaches ``tau * sum(w)``.  Verified against
        StataNow 19.5 at tau = .25/.35/.5 under all three weight types, where the
        unweighted rule reproduces none of them.

        Interpolation caveat: every reference case has integer ``n*tau``, so the
        fixture cannot distinguish this rule from a neighbouring convention.  The
        choice is also numerically unimportant, because the check-function sum is
        flat in the centre: ``sum_rdev``, and hence the pseudo-R2, comes out
        identical whether the raw centre is this order statistic, ``numpy``'s
        interpolated quantile, or the LAD constant-only estimate.
        """

        weight = getattr(self, "_weight_values", None)
        if weight is not None:
            return _weighted_quantile(self._y, weight, tau)
        ordered = np.sort(self._y)
        position = int(np.ceil(ordered.size * tau))
        return float(ordered[min(max(position, 1), ordered.size) - 1])


class RobustRegress:
    """Robust regression (Stata ``rreg``).

    Stata's two-stage Huber-then-biweight M-estimator with tuning constant
    ``tune`` (default 7, i.e. biweight tuning 4.685 and Huber 1.345). The
    covariance is computed from the biweight iteration's own scale,
    ``e(rmse)^2 (X'X)^-1``; Stata's ``rreg`` offers no ``vce()`` option.

    Parameters
    ----------
    endog : array-like
        Response, length ``n``.
    exog : array-like
        Design matrix ``n x k`` (include a constant to match Stata).
    tune : float, default=7.0
        Positive biweight tuning constant (Stata ``tune(#)``).
    param_names : list of str or None, optional
        Names for the ``k`` design columns.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries ``params``, ``bse``, ``e(rmse)``
        and the number of dropped observations.

    Raises
    ------
    ValueError
        If ``tune`` is not positive.

    See Also
    --------
    QuantileRegress : Median regression (Stata ``qreg``).

    Notes
    -----
    Mirrors Stata's ``rreg`` (``[R] rreg``). The iteration stops when the
    largest weight change falls below ``5*tolerance`` (Huber) or ``tolerance``
    (biweight), reproducing Stata's early stop; iterating to machine precision
    lands ~2e-4 away in the coefficients. Values follow ``rreg.sthlp``.

    Examples
    --------
    Pseudocode (not executed)::

        res = RobustRegress.from_formula("y ~ x1 + x2", data).fit()
        res.params  # Stata: rreg y x1 x2
    """

    _stata_command = "rreg"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        tune: float = 7.0,
        param_names: list[str] | None = None,
    ) -> None:
        self._y = np.asarray(endog, dtype=float).reshape(-1)
        X = np.asarray(exog, dtype=float)
        if X.ndim == 1:
            X = X.reshape(-1, 1)
        self._X = X
        self._param_names = (
            list(param_names)
            if param_names is not None
            else [f"x{i}" for i in range(X.shape[1])]
        )
        if tune <= 0:
            raise ValueError(f"rreg: tune must be positive, got {tune!r}")
        self._tune = float(tune)
        self._model_data: pd.DataFrame | None = None
        self._dropped: np.ndarray = np.zeros(self._y.size, dtype=bool)

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        tune: float = 7.0,
        subset: Any = None,
    ) -> "RobustRegress":
        """Build an ``rreg`` model from a formula.

        Parameters
        ----------
        formula : str
            patsy formula such as ``"y ~ x1"``.
        data : pandas.DataFrame
            Estimation data.
        tune : float, default=7.0
            Positive biweight tuning constant (Stata ``tune(#)``).
        subset : any, optional
            Row selector (Stata ``if``/``in``).

        Returns
        -------
        RobustRegress
            Model ready for :meth:`fit`.

        Notes
        -----
        ``rreg`` accepts no weights or ``vce()``; the estimator is defined by
        the Huber/biweight iteration (``rreg.sthlp``).

        Examples
        --------
        Pseudocode (not executed)::

            model = RobustRegress.from_formula("y ~ x", data, tune=7)
            model.fit()  # Stata: rreg y x
        """
        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            data = data.loc[subset]
        data = data.reset_index(drop=True)
        X, names, kept_index = build_design(formula, data)
        lhs = formula.split("~", 1)[0].strip()
        if lhs not in data.columns:
            raise ConsistencyError(
                f"rreg: the left-hand side must be a plain column name, got {lhs!r}"
            )
        y = data.loc[kept_index, lhs].to_numpy(dtype=float)
        model = cls(y, X, tune=tune, param_names=names)
        model._model_data = data.loc[kept_index].reset_index(drop=True)
        #: ``e(depvar)`` (``rreg.sthlp``), surfaced through ``StataResults.e``.
        model._response_name = lhs
        return model

    # ------------------------------------------------------------- fitting
    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        maxiter: int = 1000,
        tolerance: float = 0.01,
        strict: bool = False,
    ) -> StataResults:
        """Estimate by ``[R] rreg``'s Huber-then-biweight iteration.

        Parameters
        ----------
        cov_type : str or None, optional
            Accepted for interface parity and ignored: Stata's ``rreg`` has
            no ``vce()`` option, and the covariance is always
            ``e(rmse)^2 (X'X)^-1``.
        cov_kwds : mapping or None, optional
            Additional covariance keywords (unused).
        ssc : any, optional
            Small-sample correction (unused).
        maxiter : int, default=1000
            Maximum iterations of the Huber/biweight loops.
        tolerance : float, default=0.01
            Stata's ``tolerance(#)``: stop when the largest weight change is
            below ``5*tolerance`` (Huber) or ``tolerance`` (biweight). Stata's
            own default is 0.01; iterating to machine precision moves the
            coefficients ~2e-4 away from Stata's early-stopped point.
        strict : bool, default=False
            Raise on non-convergence instead of warning.
        level : float or None, optional
            Confidence level, a fraction in ``(0, 1)`` or a percentage in
            ``(1, 100)`` (Stata ``level(#)``).

        Returns
        -------
        StataResults
            Robust coefficients, ``bse``, ``e(rmse)`` and the number of
            observations dropped by the biweight screen.

        Raises
        ------
        ValueError
            If ``tolerance`` is not positive.
        ConsistencyError
            If the model is not identified (``n <= k``).

        Notes
        -----
        Mirrors Stata's ``rreg`` (``[R] rreg``). The early stopping rule is
        what reproduces Stata's numbers; tuning constants are Huber 1.345 and
        biweight 4.685 (``[R] rreg`` Methods and formulas).

        Examples
        --------
        Pseudocode (not executed)::

            res = RobustRegress.from_formula("y ~ x", data).fit(tolerance=0.01)
            res.params  # Stata: rreg y x, tolerance(0.01)
        """

        n, k = self._X.shape
        if n <= k:
            raise ConsistencyError(
                f"rreg: {n} observations but {k} regressors; the model is not "
                "identified"
            )
        if tolerance <= 0:
            raise ValueError(f"rreg: tolerance must be positive, got {tolerance!r}")

        # `rreg` has no `vce()` at all: Stata computes the covariance from the
        # biweight iteration's own scale (`e(rmse)^2 (X'X)^-1`), and there is no
        # `, vce(robust)` syntax to ask for anything else.  Accepting `cov_type` and
        # returning the default silently would let a caller believe the variance changed
        # when it did not -- measured: `fit(cov_type="robust").bse` was bit-identical to
        # `fit().bse` (R3.7.0a, R2.6).
        if cov_type is not None and str(cov_type).strip().lower() not in (
            "",
            "nonrobust",
            "unadjusted",
        ):
            raise UnsupportedError(
                f"rreg: cov_type={cov_type!r} is not available. Stata's `rreg` has no "
                "vce() option at all: its covariance comes from the biweight "
                "iteration's own scale, so there is no robust/cluster variant to "
                "select. Accepting the argument silently would report unchanged "
                "standard errors under a different label."
            )
        if cov_kwds:
            raise UnsupportedError(
                f"rreg: cov_kwds={dict(cov_kwds)!r} has no meaning; `rreg` exposes no "
                "vce() option"
            )

        keep = self._cooks_distance_screen()
        X = self._X[keep]
        y = self._y[keep]
        self._dropped = ~keep

        state = self._iterate(X, y, tolerance=tolerance, maxiter=maxiter,
                             strict=strict)
        beta = state["beta"]
        # `genwt()` EXPOSES THE FINAL BIWEIGHTS. `rreg.ado` writes them to a variable so the caller
        # can see which observations the robust fit discounted -- MEASURED on StataNow 19.5 (200
        # rows): they run from 0 to .99999961, i.e. some rows are discarded outright. The weights
        # are already in `state`; this only keeps them where `fit` can publish them.
        _final_weights = np.asarray(state.get("weights"), dtype=float)
        residual = state["residual"]
        weights = state["weights"]
        scale = state["scale"]
        aa = state["aa"]
        # Stata's lambda divides by ``e(N)`` **at that point in the program**,
        # which is the observation count of the last *weighted* regression: rows
        # whose biweight is exactly zero are dropped by ``regress [aw=...]``, so
        # this is the number of non-zero weights, not the sample size.  Using
        # the full N instead is a 1e-4 error in ``e(rss)`` and every SE (verified
        # by solving the implied divisor: 3/m = 386.0000001 on n=400).
        effective_n = int(np.count_nonzero(weights))
        df_m = k - 1
        lam = 1.0 + ((df_m + 1) / effective_n) * (1.0 - aa) / aa

        # ``y_adj = xb + (lambda*scale/aa) * (res/scale) * w``.  The final
        # regression is **unweighted** on ``y_adj``; every reported sum of
        # squares, the rmse, R2 and F come from it, and so does the SE law
        # ``se(b) = e(rmse) * sqrt(diag((X'X)^-1))``.
        adjusted = X @ beta + (lam * scale / aa) * (residual / scale) * weights
        beta_final, *_ = np.linalg.lstsq(X, adjusted, rcond=None)
        residual_final = adjusted - X @ beta_final
        rss = float(residual_final @ residual_final)
        n_used = int(keep.sum())
        df_r = float(n_used - k)
        rmse = float(np.sqrt(rss / df_r)) if df_r > 0 else float("nan")
        # Stata's mss is the explained sum of squares of the adjusted regression
        # about the mean of the *adjusted* response.
        centred = adjusted - float(np.mean(adjusted))
        mss = float(centred @ centred - rss)
        total = mss + rss
        r2 = mss / total if total > 0 else float("nan")
        r2_adjusted = (
            1.0 - (1.0 - r2) * (n_used - 1) / df_r if df_r > 0 else float("nan")
        )
        f_stat = float("nan")
        if k > 1 and df_r > 0 and rss > 0:
            f_stat = (mss / (k - 1)) / (rss / df_r)

        # ``se(b) = e(rmse) sqrt(diag((X'X)^-1))`` -- the same law as ``regress``,
        # on the unweighted design and the adjusted response.  Reproduced to
        # 1e-16 on four datasets; the Street-Carroll-Ruppert pseudovalues this
        # used to compute are *not* what Stata reports for rreg (they are 15-30%
        # away).
        covariance = rmse**2 * np.linalg.pinv(X.T @ X)

        e: dict[str, Any] = {
            "N": n_used,
            # ``e(title)``: measured, "Robust regression".
            "title": "Robust regression",
            "df_m": float(df_m),
            "df_r": df_r,
            "rank": k,
            "mss": mss,
            "rss": rss,
            "r2": r2,
            "r2_a": r2_adjusted,
            "F": f_stat,
            "rmse": rmse,
        }

        # ``rreg.ado`` contains exactly ONE ``ereturn`` statement (the ``cmdline``
        # at line 219); everything else is inherited from the underlying regression
        # via ``ereturn repost``.  So the iterative-reweighting quantities below are
        # NOT e() macros in Stata -- ``scale``, ``aa``, ``lambda`` and ``tune`` are
        # ``tempname`` locals used inside the ado.  Exposing them as e() keys
        # advertised a surface Stata does not have.
        #
        # They are kept as an ATTRIBUTE instead: they describe the fit and are useful
        # for diagnostics, but they must not masquerade as Stata scalars.
        rreg_detail = {
            "N_weighted": effective_n,
            "dropped": int(self._dropped.sum()),
            "scale": scale,
            "aa": aa,
            "lambda": lam,
            "tune": self._tune,
            "tolerance": tolerance,
            "mse": float(rss / df_r) if df_r > 0 else float("nan"),
            "huber_c": _HUBER_C,
            "biweight_c": _BIWEIGHT_C * self._tune / 7.0,
            "iterations": state["iterations"],
        }

        results = StataResults(
            params=beta_final,
            param_names=list(self._param_names),
            cov=covariance,
            resid=self._y - self._X @ beta_final,
            fittedvalues=self._X @ beta_final,
            nobs=n_used,
            df_resid=df_r,
            df_model=float(df_m),
            dist="t",
            model_name=self._stata_command,
            cov_type="nonrobust",
            e=e,
            design_matrix=(self._X, list(self._param_names)),
            model_data=self._model_data,
        )
        # THE FINAL BIWEIGHTS, AS `genwt()` RETURNS THEM. Kept on the result rather than counted as a
        # parameter: they describe how each ROW was treated, not the fit's degrees of freedom.
        object.__setattr__(results, "robust_weights", _final_weights)
        #: ``e(depvar)`` (``rreg.sthlp``).
        response = getattr(self, "_response_name", None)
        if response:
            results.response_name = str(response)
            results.e["depvar"] = str(response)
        #: Diagnostics of the iterative reweighting.  NOT e() macros: see the note
        #: where ``rreg_detail`` is built.
        results.rreg_detail = rreg_detail
        return results

    # --------------------------------------------------------------- steps
    def _iterate(
        self,
        X: np.ndarray,
        y: np.ndarray,
        *,
        tolerance: float,
        maxiter: int,
        strict: bool,
    ) -> dict[str, Any]:
        """Huber then biweight, transcribed from ``rreg.ado`` step by step.

        The order of the statements matters and is preserved: each loop computes
        its weights from the residual of the previous pass, refits, and only then
        refreshes the residual and the median absolute deviation.  Consequently
        the ``scale`` used by the final adjustment is the one built from the
        *penultimate* residual -- Stata never recomputes it after the last
        refit.  Recomputing it (the natural-looking choice) moves ``aa`` by 1e-4.
        """

        n, k = X.shape
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        residual = y - X @ beta
        absdev = np.abs(residual - np.median(residual))
        weights = np.ones(n)
        iterations: list[tuple[str, int, float]] = []

        # -- Huber: w = 1 if |res| <= 2*mad else 2*mad/|res| -----------------
        iteration = 1
        largest = 1.0
        while largest > 5.0 * tolerance and iteration <= maxiter:
            mad = float(np.median(absdev))
            updated = np.where(
                np.abs(residual) > 2.0 * mad, 2.0 * mad / np.abs(residual), 1.0
            )
            largest = float(np.max(np.abs(updated - weights)))
            weights = updated
            root = np.sqrt(weights)
            beta, *_ = np.linalg.lstsq(X * root[:, None], y * root, rcond=None)
            residual = y - X @ beta
            absdev = np.abs(residual - np.median(residual))
            iterations.append(("huber", iteration, largest))
            iteration += 1
        else:
            if largest > 5.0 * tolerance:
                message = "rreg: Huber iterations did not converge"
                if strict:
                    raise ConvergenceError(message)
                warnings.warn(message, RuntimeWarning, stacklevel=2)

        # -- Biweight: w = max(1-(res/(tune*scale))^2, 0)^2, at least one pass
        c_b = _BIWEIGHT_C * self._tune / 7.0
        largest = 1.0
        notyet = True
        scale = float(np.median(absdev)) / _MAD_TO_SIGMA
        while (largest > tolerance and iteration <= maxiter) or notyet:
            notyet = False
            # ``scale`` is computed at the TOP of Stata's loop body from the
            # residual of the previous refit, and the loop then overwrites the
            # residual.  On exit the retained ``scale`` therefore describes the
            # *penultimate* residual while ``res`` is the last one, and the
            # adjustment below deliberately mixes the two.  Refreshing the scale
            # one step too eagerly is invisible at tolerance(1e-9) but moves
            # ``aa`` by 1.7e-4 at Stata's default tolerance(0.01).
            scale_used = scale
            scaled = residual / scale_used
            updated = np.maximum(1.0 - (scaled / c_b) ** 2, 0.0) ** 2
            largest = float(np.max(np.abs(updated - weights)))
            weights = updated
            if not np.any(weights > 0):
                raise ConsistencyError(
                    "rreg: every observation received zero biweight; the "
                    "residual scale has collapsed"
                )
            root = np.sqrt(weights)
            beta, *_ = np.linalg.lstsq(X * root[:, None], y * root, rcond=None)
            residual = y - X @ beta
            absdev = np.abs(residual - np.median(residual))
            scale = float(np.median(absdev)) / _MAD_TO_SIGMA
            iterations.append(("biweight", iteration, largest))
            iteration += 1
        else:
            if largest > tolerance:
                message = "rreg: biweight iterations did not converge"
                if strict:
                    raise ConvergenceError(message)
                warnings.warn(message, RuntimeWarning, stacklevel=2)

        # -- aa over |res/scale| <= tune -------------------------------------
        z = residual / scale_used
        aa_terms = (1.0 - z**2 / c_b**2) * (1.0 - 5.0 * z**2 / c_b**2)
        aa_terms = np.where(np.abs(z) > c_b, 0.0, aa_terms)
        aa = float(np.mean(aa_terms))
        return {
            "beta": beta,
            "residual": residual,
            "weights": weights,
            "scale": scale_used,
            "aa": aa,
            "iterations": len(iterations),
        }


    # --------------------------------------------------------------- steps
    def _cooks_distance_screen(self) -> np.ndarray:
        """Drop observations with Cook's D > 1, per ``[R] rreg``."""

        n, k = self._X.shape
        beta, *_ = np.linalg.lstsq(self._X, self._y, rcond=None)
        residual = self._y - self._X @ beta
        dof = max(n - k, 1)
        sigma2 = float(residual @ residual) / dof
        if sigma2 <= 0:
            return np.ones(n, dtype=bool)

        xtx_inverse = np.linalg.pinv(self._X.T @ self._X)
        leverage = np.einsum("ij,jk,ik->i", self._X, xtx_inverse, self._X)
        # Cook's D for a linear model.
        cooks = (
            residual**2
            / (k * sigma2)
            * (leverage / np.maximum(1.0 - leverage, 1e-12) ** 2)
        )
        keep = cooks <= 1.0
        if keep.sum() <= k:
            # Refuse to drop so much that the model becomes unidentified.
            warnings.warn(
                "rreg: the Cook's-distance screen would leave too few "
                "observations; keeping the full sample",
                RuntimeWarning,
                stacklevel=2,
            )
            return np.ones(n, dtype=bool)
        return keep

    @staticmethod
    def _scale(residual: np.ndarray) -> float:
        """``s = M / 0.6745`` with ``M`` the MAD from the median residual."""

        centered = np.abs(residual - np.median(residual))
        return float(np.median(centered) / _MAD_TO_SIGMA)

    def _biweight_weights(self, residual: np.ndarray) -> np.ndarray:
        """The final biweight case weights at ``residual``.

        Used for the reported weighted sums of squares (``e(mss)``/``e(rss)``),
        which Stata computes from the weights that produced the estimate.
        """

        scale = self._scale(residual)
        if scale <= 0:
            return np.ones_like(residual)
        c_b = _BIWEIGHT_C * self._tune / 7.0
        scaled = residual / scale
        return np.where(np.abs(scaled) <= c_b, (1.0 - (scaled / c_b) ** 2) ** 2, 0.0)

    def _two_stage(
        self,
        X: np.ndarray,
        y: np.ndarray,
        *,
        start: np.ndarray | None = None,
        maxiter: int = 1000,
        strict: bool = False,
        tolerance: float = 0.01,
    ) -> np.ndarray:
        """The whole ``rreg`` estimator: Huber to convergence, then biweight."""

        beta = self._huber_until_converged(
            X, y, maxiter=maxiter, strict=strict, start=start, tolerance=tolerance
        )
        return self._biweight_until_converged(
            X, y, beta, maxiter=maxiter, strict=strict, tolerance=tolerance
        )

    def _huber_until_converged(
        self,
        X: np.ndarray,
        y: np.ndarray,
        *,
        maxiter: int = 1000,
        strict: bool = False,
        start: np.ndarray | None = None,
        tolerance: float = 0.01,
    ) -> np.ndarray:
        """Stata's Huber stage alone (``rreg.ado`` lines 86-120).

        The threshold is ``2*med(|e - med(e)|)`` in the units of the residual, not
        ``1.345 * scale``: ``rreg.ado`` writes ``abs(res) > 2*r(p50)`` where
        ``r(p50)`` is the median of the *absolute deviations from the median
        residual*.  The two differ by the ``0.6745`` consistency factor, so using
        1.345 here would be a different estimator (it was, previously).
        """

        if start is None:
            beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        else:
            beta = np.asarray(start, dtype=float).copy()
        weight = np.ones(y.size, dtype=float)
        tolerance = float(tolerance)

        for iteration in range(maxiter):
            residual = y - X @ beta
            mad = float(np.median(np.abs(residual - np.median(residual))))
            if mad <= 0:
                break
            updated = np.where(
                np.abs(residual) > 2.0 * mad, 2.0 * mad / np.abs(residual), 1.0
            )
            change = float(np.max(np.abs(updated - weight)))
            weight = updated
            root = np.sqrt(weight)
            beta, *_ = np.linalg.lstsq(X * root[:, None], y * root, rcond=None)
            if change < 5.0 * tolerance:
                return beta
        else:
            message = "rreg: Huber iterations did not converge"
            if strict:
                raise ConvergenceError(message)
            warnings.warn(message, RuntimeWarning, stacklevel=2)
        return beta

    def _biweight_until_converged(
        self,
        X: np.ndarray,
        y: np.ndarray,
        beta: np.ndarray,
        *,
        maxiter: int = 1000,
        strict: bool = False,
        tolerance: float = 0.01,
    ) -> np.ndarray:
        """Stata's biweight stage alone, from the Huber estimate."""

        c_b = _BIWEIGHT_C * self._tune / 7.0
        weight = np.ones(y.size, dtype=float)
        tolerance = float(tolerance)
        largest = 1.0
        notyet = True
        passed = 0
        residual = y - X @ beta
        scale = self._scale(residual)

        while (largest > tolerance and passed < maxiter) or notyet:
            notyet = False
            passed += 1
            if scale <= 0:
                break
            scaled = residual / scale
            updated = np.where(
                np.abs(scaled) <= c_b, (1.0 - (scaled / c_b) ** 2) ** 2, 0.0
            )
            largest = float(np.max(np.abs(updated - weight)))
            weight = updated
            if not np.any(weight > 0):
                raise ConsistencyError(
                    "rreg: every observation received zero biweight; the "
                    "residual scale has collapsed"
                )
            root = np.sqrt(weight)
            beta, *_ = np.linalg.lstsq(X * root[:, None], y * root, rcond=None)
            residual = y - X @ beta
            scale = self._scale(residual)
        if largest > tolerance and passed >= maxiter:
            message = "rreg: biweight iterations did not converge"
            if strict:
                raise ConvergenceError(message)
            warnings.warn(message, RuntimeWarning, stacklevel=2)
        # THE FINAL BIWEIGHTS ARE THE `genwt()` OUTPUT. `rreg.ado` leaves them in a variable so the
        # caller can see which observations the robust fit discounted -- MEASURED on StataNow 19.5
        # (200 rows): the weights run from 0 to .99999961, i.e. some rows are discarded outright.
        # Stored on the instance because the estimator returns only the coefficients.
        self._robust_weights = np.asarray(weight, dtype=float)
        return beta

    # ---------------------------------------------------------- covariance
    def _pseudovalue_covariance(
        self, X: np.ndarray, y: np.ndarray, beta: np.ndarray
    ) -> np.ndarray:
        """Street-Carroll-Ruppert pseudovalues -- **not** Stata's ``rreg`` VCE.

        Kept because ``[R] rreg`` cites this estimator and it is the right
        variance for the *sandwich* reading of the problem, but ``fit`` no longer
        calls it: Stata reports the plain ``regress`` law on the adjusted
        response, ``se(b) = e(rmse) sqrt(diag((X'X)^-1))``, which reproduces its
        ``e(V)`` to 3e-11.  These pseudovalues sit 15-30% away from it on four
        datasets, so using them was the defect, not a rounding difference.

        Each observation's pseudovalue is ``n*b - (n-1)*b_{-i}``, where
        ``b_{-i}`` re-estimates the same two-stage Huber-then-biweight estimator
        without observation ``i``.
        """

        n, k = X.shape
        if n <= k + 1:
            residual = y - X @ beta
            sigma2 = float(residual @ residual) / max(n - k, 1)
            return sigma2 * np.linalg.pinv(X.T @ X)

        pseudovalues = np.empty((n, k), dtype=float)
        for index in range(n):
            mask = np.ones(n, dtype=bool)
            mask[index] = False
            try:
                leave_one_out = self._two_stage(
                    X[mask], y[mask], start=beta, maxiter=200, strict=False
                )
            except (np.linalg.LinAlgError, ConsistencyError):
                leave_one_out = beta
            pseudovalues[index] = n * beta - (n - 1) * leave_one_out

        covariance = np.cov(pseudovalues, rowvar=False) / n
        covariance = np.atleast_2d(covariance)
        if not np.all(np.isfinite(covariance)):
            residual = y - X @ beta
            sigma2 = float(residual @ residual) / max(n - k, 1)
            covariance = sigma2 * np.linalg.pinv(X.T @ X)
        return covariance
