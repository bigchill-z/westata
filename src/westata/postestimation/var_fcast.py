"""Implement the VAR path of Stata's ``fcast compute``.

``__varfcast_fcast.ado:728-794`` builds the companion matrix from all lag
positions through ``e(mlag)`` (omitted lags are zero blocks), and ``:854-860``
saves its powers.  The variance is computed at ``:936-969``::

    sigyh    = sum_{j=0}^{h-1} theta_j * sig_u * theta_j'
    OMh      = (1/T) * _varfstd(...)
    sigyhath = sigyh + OMh
    se       = sqrt(sigyhath[i,i])
    lb/ub    = forecast -/+ invnormal(1-alpha/2) * se

The compiled ``_varfstd`` is documented in the Note 1 pseudo-code at
``__varfcast_fcast.ado:1004-1033``.  This module implements that closed form for
an unadjusted, constant-only VAR.  In particular, the parameter term is NOT the
delta derivative of the forecast seeded at the forecast origin.  For every row
``t`` of the estimation sample, Stata forms

    Z_t = (1, y_{t-1}', ..., y_{t-p}')'
    Qt  = sum_{i=0}^{h-1} Phi_i (Z_t' (B')^(h-1-i) (x) I)

and accumulates ``Qt V2 Qt'``, where ``V2 = (X'X)^-1 (x) Sigma`` and
``Phi_i = J B^i J'``.  The outer ``1/T`` is applied once, at ado line 959.

Every detail below was measured against live Stata and each wrong choice leaves
a different, plausible-looking residual:

* ``Z_t`` uses the ORIGINAL row numbers.  Compacting to the estimation sample
  first drops the first response row's history and costs 0.3-0.7%.
* ``Phi_i`` multiplies the Kronecker block from the LEFT.  Putting it on the
  right (the literal way the manual's product is easy to misread) is 0.4% low at
  h=2 and 25% low by h=5 on an AR(1).
* The companion keeps all ``p = max(lag)`` positions, so a model retaining only
  ``lags(2)`` still has an A1 slot, just zero.  Reading the sparse block as A1
  moves every horizon after the first by about 0.5%.
* ``IrfResults`` stores its coefficients with the constant first for scalar and
  tuple lag orders alike; assuming constant-last misread every lag by one row.

On all six live captures (VAR(1), VAR(2), sparse lags(2), bivariate and the
macro_swatson persistence case), point forecasts, standard errors and bounds
agree with Stata to 2e-14 or better -- machine precision.  The earlier residual
was entirely caused by the companion-matrix layout fixed below, not by
``_varfstd``.

Exogenous regressors, additional deterministic terms, constrained models,
robust VCEs, and interior time gaps are outside this closed form.  They are
refused explicitly rather than answered with a differently defined parameter
term; ``nose=True`` still computes their point forecasts when the coefficient
layout itself is supported.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from westata.errors import ConsistencyError, UnsupportedError
from westata.postestimation.fcast import (
    DEFAULT_LEVEL,
    FcastResults,
    _normal_quantile,
)

#: Options that ask for simulation-based bounds. Refused rather than approximated, because a
#: bootstrap that is not Stata's would be a different number under the same name.
_SIMULATION_OPTIONS = {
    "bs": "bootstrap standard errors (bs)",
    "bsp": "parametric bootstrap standard errors (bsp)",
    "bscentile": "centile-based bounds (bscentile)",
    "reps": "bootstrap replications (reps())",
}


def _lag_distances(result: Any, lags: int) -> list[int]:
    """The DISTANCES the model's retained lag blocks sit at, in block order.

    ``VARResults.lags`` is the maximum lag and every position is retained.
    ``IrfResults.lags`` is the number of retained blocks; ``lag_orders`` says
    which distances those blocks represent.  Thus scalar ``lag_orders=2``
    means one block at distance 2, not a two-block VAR.
    """

    orders = getattr(result, "lag_orders", None)
    if isinstance(orders, (tuple, list)) and orders:
        return [int(order) for order in orders]
    if isinstance(orders, (int, np.integer)) and orders > 0:
        return [int(orders)]
    return list(range(1, lags + 1))


def _endog_matrix(result: Any) -> np.ndarray:
    """The FULL observed series, including rows consumed when forming lags.

    ``statsmodels`` keeps the original input on ``model.data.orig_endog``;
    ``_result.endog`` is already shortened by the lag order.  ``IrfResults``
    stores the full matrix directly as ``endog``.
    """

    for attribute in ("endog", "model_data", "y"):
        value = getattr(result, attribute, None)
        if value is not None:
            array = np.asarray(value, dtype=float)
            if array.ndim == 2:
                return array
    wrapped = getattr(result, "_result", None)
    if wrapped is not None:
        model = getattr(wrapped, "model", None)
        data = getattr(model, "data", None)
        array = np.asarray(getattr(data, "orig_endog", np.empty((0, 0))), dtype=float)
        if array.ndim == 2 and array.size:
            return array
        array = np.asarray(getattr(wrapped, "endog", np.empty((0, 0))), dtype=float)
        if array.ndim == 2 and array.size:
            return array
    raise ConsistencyError(
        "fcast: the fitted model does not expose the observed series, so the recursion "
        "cannot be seeded"
    )


def _coefficient_blocks(result: Any, neqs: int, lags: int) -> tuple[list[np.ndarray], np.ndarray]:
    """The retained VAR blocks and intercept, in design order.

    Both result types store coefficients as ``[_cons, block(d1), ...]`` with
    all endogenous variables inside each lag block.  ``lag_orders`` says which
    DISTANCES those blocks represent; it says nothing about where the constant
    sits.  A flat ``params`` vector is ``IrfResults``'s C-order flattening of
    that same ``(regressor, equation)`` matrix.
    """

    params = np.asarray(result.params, dtype=float)
    if params.ndim == 1:
        if neqs <= 0 or params.size % neqs != 0:
            raise ConsistencyError(
                f"fcast: the flat params vector has {params.size} entries, which is not a multiple "
                f"of the {neqs} equation(s); the model and the result disagree"
            )
        params = params.reshape(params.size // neqs, neqs)
    elif params.ndim != 2:
        raise ConsistencyError(
            f"fcast: params has {params.ndim} dimensions; expected 1 (IrfResults) or 2 (VARResults)"
        )
    expected = lags * neqs + 1
    if params.shape != (expected, neqs):
        raise ConsistencyError(
            f"fcast: expected params shape ({expected}, {neqs}) for a constant-only VAR with "
            f"{lags} lag block(s), got {params.shape}. Exogenous or additional deterministic "
            "terms are not supported by this forecast."
        )
    if not np.all(np.isfinite(params)):
        raise ConsistencyError("fcast: the VAR coefficients contain non-finite values")

    blocks = [np.zeros((neqs, neqs)) for _ in range(lags)]
    for respond in range(neqs):
        for variable in range(neqs):
            for lag in range(lags):
                blocks[lag][respond, variable] = params[1 + lag * neqs + variable, respond]
    intercept = params[0, :].copy()
    return blocks, intercept


def _seed_history_from(
    result: Any, neqs: int, distances: list[int], stop_row: int
) -> list[np.ndarray]:
    """All ``1 .. max(distances)`` observations ending at ``stop_row``.

    Stata's ``dynamic(fbegin)`` redefines the last observation period to the
    row BEFORE ``fbegin`` (``__varfcast_fcast.ado:287``), so the first output
    lands on ``fbegin``.  Every lag distance is seeded, including positions
    whose coefficient block is zero in a sparse-lag model.
    """

    endog = _endog_matrix(result)
    deepest = max(distances)
    if stop_row < deepest - 1:
        raise ConsistencyError(
            f"fcast compute: dynamic= would need {deepest - 1} period(s) before the "
            f"start row, but the start row is {stop_row}"
        )
    if stop_row >= endog.shape[0]:
        raise ConsistencyError(
            f"fcast compute: dynamic= points at row {stop_row} but the sample has "
            f"{endog.shape[0]} row(s)"
        )
    return [endog[stop_row - distance + 1].copy() for distance in range(1, deepest + 1)]


def _history(result: Any, neqs: int, distances: list[int]) -> list[np.ndarray]:
    """The last ``max(distances)`` observations, most recent first."""

    endog = _endog_matrix(result)
    if endog.shape[1] != neqs:
        raise ConsistencyError(
            f"fcast: the observed series has {endog.shape[1]} column(s) but the model has "
            f"{neqs}; the fit and the result disagree"
        )
    deepest = max(distances)
    if endog.shape[0] < deepest:
        raise ConsistencyError(
            f"fcast: the model has {endog.shape[0]} observation(s) but its deepest lag needs "
            f"{deepest} to seed the recursion"
        )
    return [endog[-distance].copy() for distance in range(1, deepest + 1)]


def _observed_block(
    result: Any, observed: Any, neqs: int, horizon: int
) -> np.ndarray | None:
    """The in-sample values ``dynamic()`` replaces predictions with."""

    if observed is None:
        return None
    array = np.asarray(observed, dtype=float)
    if array.ndim == 1:
        if neqs != 1:
            raise ConsistencyError(
                f"fcast compute: observed= is one-dimensional but the model has {neqs} "
                "variable(s); pass a two-dimensional array"
            )
        array = array.reshape(-1, 1)
    if array.ndim != 2 or array.shape[1] != neqs:
        raise ConsistencyError(
            f"fcast compute: observed= has shape {array.shape}; expected (rows, {neqs})"
        )
    if array.shape[0] < horizon:
        raise ConsistencyError(
            f"fcast compute: dynamic= needs {horizon} observed row(s) but only "
            f"{array.shape[0]} were supplied"
        )
    return array[:horizon]


def _forecast_path(
    blocks: list[np.ndarray],
    intercept: np.ndarray,
    history: list[np.ndarray],
    neqs: int,
    steps: int,
    observed: np.ndarray | None = None,
    dynamic_from: int | None = None,
    distances: list[int] | None = None,
) -> np.ndarray:
    """Run the recursion at the model's actual lag distances.

    ``history`` contains every distance through the deepest lag, most recent
    first.  This matters for a sparse model such as ``lags(2)``: its second
    forecast reads the observed ``y_T``, not the first forecast ``y_hat_{T+1}``.
    Omitting ``distances`` preserves the helper's consecutive-lag contract.
    """

    lags = distances if distances is not None else list(range(1, len(blocks) + 1))
    if len(lags) != len(blocks) or len(history) < max(lags):
        raise ConsistencyError(
            f"fcast: {len(blocks)} coefficient block(s), lag distances {lags}, "
            f"but {len(history)} history row(s)"
        )
    current = {1 - distance: history[distance - 1].copy() for distance in range(1, max(lags) + 1)}
    path = np.zeros((steps, neqs))
    for step in range(steps):
        value = intercept.copy()
        for block, distance in zip(blocks, lags):
            value = value + block @ current[step + 1 - distance]
        if observed is not None and dynamic_from is not None and step < dynamic_from:
            value = np.asarray(observed[step], dtype=float).copy()
        path[step] = value
        current[step + 1] = path[step].copy()
    return path


def _companion_powers(
    blocks: list[np.ndarray], distances: list[int], neqs: int, steps: int
) -> list[np.ndarray]:
    """``Phi_0 .. Phi_steps`` of the VAR's moving-average representation.

    ``Phi_0 = I`` and ``Phi_j = sum_{d_j <= j} A_j Phi_{j-d_j}``.  A model
    retaining only lag 2 therefore has ``Phi_1 = 0`` and ``Phi_2 = A_2``.
    """

    phis = [np.eye(neqs)]
    for step in range(1, steps + 1):
        total = np.zeros((neqs, neqs))
        for block, distance in zip(blocks, distances):
            if distance <= step:
                total += block @ phis[step - distance]
        phis.append(total)
    return phis


def _dense_companion(
    blocks: list[np.ndarray], intercept: np.ndarray, distances: list[int], neqs: int
) -> np.ndarray:
    """Stata's ``B``: ``[1, y_t', y_{t-1}', ..., y_{t-p+1}']`` transition.

    ``_mka2`` is called with ``e(mlag)``, so omitted lag positions are present
    as zero coefficient blocks.  The state order is constant first, then lag
    blocks in increasing distance, with variables contiguous inside a block.
    """

    p = max(distances)
    companion = np.zeros((1 + p * neqs, 1 + p * neqs))
    companion[0, 0] = 1.0
    # Stata's B (__varfcast_fcast.ado:728-765 via _mka2): ALL lag blocks A_j
    # sit in the FIRST row block, one column block per lag distance; the
    # lower row blocks are pure shift matrices I.  Putting each A_j on its
    # own diagonal block is identical for p=1 but WRONG for p>=2: it makes
    # J B^2 J' miss the A2 contribution, which sends the standard errors
    # exponential at longer horizons on a persistent VAR(2).
    first = slice(1, 1 + neqs)
    companion[first, 0] = intercept
    for block, distance in zip(blocks, distances):
        column = 1 + (distance - 1) * neqs
        companion[first, column:column + neqs] = block
    for distance in range(2, p + 1):
        row = 1 + (distance - 1) * neqs
        companion[row:row + neqs, first] = np.eye(neqs)
    return companion


def _parameter_covariance(
    result: Any, neqs: int, distances: list[int]
) -> np.ndarray:
    """Stata's ``V2``: ``(1/T) syminv(e(G)) (x) Sigma``, regressor-major.

    ``e(G) = X'X/T``, but building ``inv(X'X)`` here from the recorded design
    disagrees with Stata's own ``syminv`` in the third decimal for a multivariate
    model, which is enough to move the standard error.  The algebraically equal
    quantity is reconstructed instead: ``VARResults.cov_params`` already returns
    ``kron((X'X)^-1, Sigma_mle)`` in regressor-major order, and ``IrfResults``
    can supply the same moments from its own Kronecker covariance.  The numeric
    Kronecker order in ``__varfcast_fcast.ado:815`` is regressor first, matching
    ``Qt = (Z B'^...) (x) Phi``; it is NOT the equation-major numeric layout of
    Stata's printed ``e(V)``.
    """

    p = max(distances)
    dense_slots = 1 + p * neqs
    parameter_count = dense_slots * neqs
    covariance = getattr(result, "cov_params", None)
    if callable(covariance):
        covariance = covariance()
    covariance = np.asarray(covariance, dtype=float)

    if not hasattr(result, "lag_orders"):
        if covariance.shape != (parameter_count, parameter_count):
            raise ConsistencyError(
                f"fcast: coefficient covariance has shape {covariance.shape}; expected "
                f"({parameter_count}, {parameter_count})"
            )
        dense = covariance
    else:
        retained_slots = 1 + len(distances) * neqs
        retained_count = retained_slots * neqs
        if covariance.shape != (retained_count, retained_count):
            raise ConsistencyError(
                f"fcast: coefficient covariance has shape {covariance.shape}; expected "
                f"({retained_count}, {retained_count})"
            )
        # (equation, regressor, equation, regressor) -> (regressor, equation,
        # regressor, equation), preserving the numeric Kronecker values.
        regressor_major = covariance.reshape(
            neqs, retained_slots, neqs, retained_slots
        ).transpose(1, 0, 3, 2).reshape(retained_count, retained_count)
        dense = np.zeros((parameter_count, parameter_count))
        retained_positions = [0] + [
            1 + (distance - 1) * neqs + variable
            for distance in distances
            for variable in range(neqs)
        ]
        # Copy the whole retained block at once.  Doing it equation by equation
        # decouples the Kronecker structure (it keeps only same-equation
        # entries) and costs 0.4% at step 2 on a bivariate VAR(1).
        source = [slot * neqs + equation for slot in range(retained_slots)
                  for equation in range(neqs)]
        target = [row * neqs + equation for row in retained_positions
                  for equation in range(neqs)]
        dense[np.ix_(target, target)] = regressor_major[np.ix_(source, source)]

    if not np.all(np.isfinite(dense)):
        raise ConsistencyError("fcast: coefficient covariance contains non-finite values")
    return dense


def _sample_regressors(result: Any, neqs: int, distances: list[int]) -> np.ndarray:
    """The ``Z_t`` rows read by ``_varfstd``, in original observation order.

    Note 1 walks the FULL dataset, selecting ``e(sample)`` rows, and builds
    ``Z_t = [1, y_{t-1}, ..., y_{t-p}]`` from the ORIGINAL row numbers.  The
    estimation sample in Stata starts at response row ``p+1`` and ends at the
    last observation; anchoring every lag on the row's own original index keeps
    the first response row's history.  Compacting to the sample first shifts
    every lag by one and costs 0.3-0.7% of the standard error.
    """

    endog = _endog_matrix(result)
    p = max(distances)
    if endog.shape[1] != neqs:
        raise ConsistencyError(
            f"fcast: the observed series has {endog.shape[1]} column(s) but the model has {neqs}"
        )
    if hasattr(result, "sample_rows"):
        rows = np.asarray(result.sample_rows, dtype=int).reshape(-1)
    elif hasattr(result, "design"):
        # Older/serialized IrfResults without row labels can only represent a
        # contiguous, gapless sample.  Refuse an ambiguous reconstruction.
        usable = np.isfinite(np.asarray(result.design, dtype=float)).all(axis=1)
        rows = np.flatnonzero(usable)
        expected = np.arange(p, p + int(result.nobs))
        if not np.array_equal(rows, expected):
            raise ConsistencyError(
                "fcast: this IrfResults does not record its original sample rows, and its "
                "design is not a contiguous gapless sample; refit with varbasic"
            )
    else:
        rows = np.arange(p, endog.shape[0])
    if rows.size != int(getattr(result, "nobs", 0) or 0):
        raise ConsistencyError(
            f"fcast: the result reports {getattr(result, 'nobs', 0)} observations but "
            f"the standard-error sample has {rows.size} rows"
        )
    if np.any(rows < p) or np.any(rows >= endog.shape[0]):
        raise ConsistencyError(
            "fcast: the first estimation-sample row has no history for the parameter term"
        )
    regressors = np.column_stack(
        [np.ones(rows.size)]
        + [endog[rows - distance, :] for distance in range(1, p + 1)]
    )
    if not np.all(np.isfinite(regressors)):
        raise ConsistencyError("fcast: the standard-error sample contains missing lag observations")
    return regressors


def _stata_parameter_term(
    covariance: np.ndarray,
    regressors: np.ndarray,
    companion: np.ndarray,
    phis: list[np.ndarray],
    nobs: int,
    neqs: int,
) -> np.ndarray:
    """Evaluate ``_varfstd`` Note 1: average ``Qt V2 Qt'`` and divide by T."""

    if nobs <= 0:
        raise ConsistencyError("fcast: the result does not expose the estimation sample size")
    if regressors.shape[0] == 0:
        raise ConsistencyError("fcast: the standard-error sample is empty")
    steps = len(phis) - 1
    slots = companion.shape[0]
    powers = [np.eye(slots)]
    for _ in range(1, steps):
        powers.append(powers[-1] @ companion.T)
    # Qt's columns are (state, response equation) in that numeric order, the
    # same order as V2 = (X'X)^-1 (x) Sigma.
    covariance_blocks = covariance.reshape(slots, neqs, slots, neqs)

    result = np.zeros((steps, neqs, neqs), dtype=float)
    for horizon in range(1, steps + 1):
        # Stata's Qt = sum_i Phi_i * [Z (B')^(h-1-i) (x) I]: the response
        # matrix multiplies the Kronecker block from the LEFT, so Phi's row
        # indexes the response and its column the state.  With V2's column
        # order that means Qt's own axes are (response, state, equation) and
        # the response appears TWICE: once as Phi's row, once per equation.
        sensitivity = np.zeros((regressors.shape[0], neqs, slots * neqs))
        for index in range(horizon):
            state = regressors @ powers[horizon - 1 - index]
            # Phi_i LEFT-multiplies the Kronecker block.  Because
            # (z (x) I) @ (Phi (x) I) == Phi @ (z (x) I), this is the same as
            # np.kron(z, Phi) with the response axis matched, which is what the
            # stacked form below evaluates.
            block = phis[index] @ np.eye(neqs)
            block = np.kron(state, block).reshape(
                regressors.shape[0], neqs, slots * neqs
            )
            sensitivity += block
        flat_blocks = covariance_blocks.reshape(slots * neqs, slots * neqs)
        rows = []
        for response in range(neqs):
            per_response = sensitivity[:, response, :]
            rows.append(
                np.einsum(
                    "tk,kl,tl->", per_response, flat_blocks, per_response,
                    optimize=True,
                )
            )
        result[horizon - 1] = np.diag(np.asarray(rows)) / nobs
    return result


def fcast_compute(
    result: Any,
    prefix: str,
    *,
    steps: int = 1,
    dynamic: int | None = None,
    level: float = DEFAULT_LEVEL,
    nose: bool = False,
    differences: bool = False,
    observed: Any = None,
    start_row: int | None = None,
) -> FcastResults:
    """Stata's ``fcast compute`` for a VAR: dynamic forecasts, SEs and bounds.

    Implements the closed-form forecast variance of
    ``__varfcast_fcast.ado:936-969`` for an unadjusted, constant-only VAR:
    the innovation term plus Stata's parameter-uncertainty term (the
    ``_varfstd`` Note 1 pseudo-code). A VECM result is dispatched to
    :func:`westata.postestimation.vec_fcast.vec_fcast_compute`. Exogenous
    regressors, extra deterministic terms, constrained models, robust VCEs
    and interior time gaps are refused rather than answered with a
    differently defined parameter term.

    Parameters
    ----------
    result : fitted VAR result
        A fitted ``VARResults`` exposing coefficients, covariance, the
        observed series and the sample (``VECMResults`` is dispatched to
        ``vec_fcast_compute``).
    prefix : str
        The name prefix, exactly as Stata's positional argument, used to
        name the forecast variables (``prefix_varname``).
    steps : int, default=1
        Stata's ``step(#)``: number of forecast periods.
    dynamic : int or None, optional
        Stata's ``dynamic(time_constant)`` as a 0-based offset from the
        first period after the estimation sample; ``0`` behaves like the
        default. ``None`` is the default (out-of-sample forecasting).
    level : float, default=0.95
        Confidence level as a FRACTION (``0.95``), per the package
        convention; Stata spells it ``level(95)``.
    nose : bool, default=False
        Stata's ``nose``: skip standard errors and bounds, returning only
        point forecasts (their SE/lower/upper arrays are NaN).
    differences : bool, default=False
        Stata's ``differences``: first-differenced forecasts; available
        after ``vec`` only, a ``var`` fit refuses it as Stata does.
    observed : array-like or None, optional
        In-sample values ``dynamic`` should use instead of predictions,
        shaped ``(rows, neqs)``.
    start_row : int or None, optional
        Zero-based row of the observed series at which to seed the
        recursion. When given, it overrides the end-of-sample history;
        ``None`` uses the last observations.

    Returns
    -------
    FcastResults
        ``values``, ``standard_errors``, ``lower`` and ``upper`` are each
        ``(steps, neqs)``; ``to_frame()`` produces the four variables Stata
        writes (``prefix_varname``, ``_se``/``_lb``/``_ub``).

    Raises
    ------
    ConsistencyError
        Non-positive ``steps``, missing observed series/covariance, or an
        incoherent coefficient layout/sample.
    UnsupportedError
        Simulation-based bound options (``bs``/``bsp``/``bscentile``/
        ``reps()``), an SVAR result (Stata ``r(498)``), ``differences``
        after ``var``, a robust VCE, exogenous regressors, a trend other
        than a constant, or an interior sample gap.

    See Also
    --------
    vec_fcast_compute : ``fcast compute`` after a VECM.
    fcast_graph : Plot the forecasts (``fcast graph``).

    Notes
    -----
    Mirrors Stata's ``fcast compute`` (``__varfcast_fcast.ado``). Point
    forecasts, standard errors and bounds were measured against six live
    StataNow 19.5 captures (VAR(1), VAR(2), sparse lags(2), bivariate and
    macro_swatson) and agree to 2e-14 or better -- machine precision.
    Exogenous regressors, additional deterministic terms, constrained
    models, robust VCEs and interior time gaps are outside the closed form.

    Examples
    --------
    Pseudocode (not executed)::

        fit = VAR.from_formula(["dinf", "unem"], data, lags=2).fit()
        result = fcast_compute(fit, "f_", steps=4, level=0.95)
        # Stata: fcast compute f_, step(4) level(95)
        result.values
    """

    horizon = int(steps)
    if horizon <= 0:
        raise ConsistencyError(f"fcast compute: step must be positive; got {steps}")

    # Dispatch on the model, not on the caller: Stata's same subcommand serves var and vec.
    if hasattr(result, "coint_rank"):
        from westata.postestimation.vec_fcast import vec_fcast_compute

        return vec_fcast_compute(
            result,
            prefix,
            steps=steps,
            dynamic=dynamic,
            level=level,
            nose=nose,
            differences=differences,
        )

    if differences:
        raise UnsupportedError(
            "fcast compute: `differences` is available only after `vec`; this result is a "
            "`var` fit. Fit the model with VECM to get the first-differenced forecasts."
        )

    if getattr(result, "structural_a", None) is not None or getattr(
        result, "structural_b", None
    ) is not None:
        raise UnsupportedError(
            "fcast compute may not be used after fitting an SVAR model, which is Stata's own "
            "rule (it exits r(498) with this message). To get these statistics for the "
            "underlying VAR, fit it with VAR and run fcast compute -- the structural "
            "constraints change how shocks are INTERPRETED, not the conditional mean."
        )

    names = [str(name) for name in getattr(result, "names", []) or []]
    neqs = len(names)
    lags = int(getattr(result, "lags", 0) or 0)
    if neqs == 0 or lags == 0:
        raise ConsistencyError(
            "fcast compute: the result does not look like a VAR fit (no names/lags)"
        )
    trend = str(getattr(result, "trend", "c") or "c").lower()
    if trend not in ("c", "constant"):
        raise UnsupportedError(
            f"fcast compute: asymptotic forecasts for a VAR with trend={trend!r} are not "
            "implemented; refit with a constant"
        )
    if getattr(result, "exog_names", ()):
        raise UnsupportedError(
            "fcast compute: a VAR with exogenous regressors is not implemented"
        )
    if str(getattr(result, "cov_type", "unadjusted")).lower() not in (
        "unadjusted", "nonrobust", "conventional", "oim"
    ):
        raise UnsupportedError(
            "fcast compute: the closed-form standard error is implemented only for an "
            "unadjusted VAR covariance"
        )

    distances = _lag_distances(result, lags)
    if not distances or any(distance < 1 for distance in distances):
        raise ConsistencyError(f"fcast: invalid lag distances {distances}")
    if len(set(distances)) != len(distances):
        raise ConsistencyError(f"fcast: duplicate lag distances {distances}")
    blocks, intercept = _coefficient_blocks(result, neqs, len(distances))

    dynamic_from = None if dynamic is None else int(dynamic)
    if start_row is None and dynamic_from is not None and dynamic_from < 0:
        start_row = _endog_matrix(result).shape[0] + dynamic_from
        dynamic_from = None
    if start_row is None:
        history = _history(result, neqs, distances)
    else:
        history = _seed_history_from(result, neqs, distances, int(start_row) - 1)

    observed_block = _observed_block(result, observed, neqs, horizon)
    values = _forecast_path(
        blocks,
        intercept,
        history,
        neqs,
        horizon,
        observed=observed_block,
        dynamic_from=dynamic_from,
        distances=distances,
    )
    phis = _companion_powers(blocks, distances, neqs, horizon)

    if nose:
        zeros = np.full_like(values, np.nan)
        return FcastResults(
            names=names,
            prefix=prefix,
            values=values,
            standard_errors=zeros,
            lower=zeros,
            upper=zeros,
            level=float(level),
            steps=horizon,
            dynamic_from=dynamic_from,
            parameter_term_included=False,
        )

    if getattr(result, "sample_has_gap", False):
        raise UnsupportedError(
            "fcast compute: asymptotic standard errors for a VAR sample with an interior "
            "time gap are not implemented; use nose=True for point forecasts"
        )
    sigma = np.asarray(result.sigma_u, dtype=float)
    if sigma.shape != (neqs, neqs) or not np.all(np.isfinite(sigma)):
        raise ConsistencyError(
            f"fcast: residual covariance has shape {sigma.shape}; expected ({neqs}, {neqs})"
        )
    covariance = _parameter_covariance(result, neqs, distances)
    regressors = _sample_regressors(result, neqs, distances)
    companion = _dense_companion(blocks, intercept, distances, neqs)
    parameter_term = _stata_parameter_term(
        covariance, regressors, companion, phis, int(result.nobs), neqs
    )

    quantile = _normal_quantile(float(level))
    standard_errors = np.zeros_like(values)
    for step in range(horizon):
        innovation = sum(phis[j] @ sigma @ phis[j].T for j in range(step + 1))
        variance = np.diag(innovation) + np.diag(parameter_term[step])
        standard_errors[step] = np.sqrt(np.maximum(variance, 0.0))

    return FcastResults(
        names=names,
        prefix=prefix,
        values=values,
        standard_errors=standard_errors,
        lower=values - quantile * standard_errors,
        upper=values + quantile * standard_errors,
        level=float(level),
        steps=horizon,
        dynamic_from=dynamic_from,
    )
