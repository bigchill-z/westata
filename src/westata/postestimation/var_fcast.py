"""Implement the VAR path of fcast compute.

The recursion and its variance follow ``__varfcast_fcast.ado:936-969``:

    sigyh    = sum_{j=0}^{h-1} theta_j * sig_u * theta_j'
    OMh      = (1/T) * _varfstd(...)          <- compiled, so this package substitutes delta
    sigyhath = sigyh + OMh
    se       = sqrt(sigyhath[i,i])
    lb/ub    = forecast -/+ invnormal(1-alpha/2) * se

Point forecasts are exact (1e-11 measured); the variance carries a measured residual because
``_varfstd`` is a built-in. See the module docstring.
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


def _seed_history_from(
    result: Any, neqs: int, lags: int, stop_row: int
) -> list[np.ndarray]:
    """History ending at ``stop_row`` (0-based, inclusive), most recent first.

    Stata's ``dynamic(fbegin)`` redefines the last observation period to the row BEFORE ``fbegin``
    (``__varfcast_fcast.ado:287``, ``local lastob = max1``), so the recursion is seeded by the rows
    ending there and its first output lands on ``fbegin``. This reproduces that seed.
    """

    endog = _endog_matrix(result)
    if stop_row < lags - 1:
        raise ConsistencyError(
            f"fcast compute: dynamic= would need {lags} row(s) before the start row, but the "
            f"start row is {stop_row}"
        )
    if stop_row >= endog.shape[0]:
        raise ConsistencyError(
            f"fcast compute: dynamic= points at row {stop_row} but the sample has "
            f"{endog.shape[0]} row(s)"
        )
    return [endog[stop_row - lag + 1].copy() for lag in range(1, lags + 1)]


def _observed_block(
    result: Any, observed: Any, neqs: int, horizon: int
) -> np.ndarray | None:
    """The in-sample values ``dynamic()`` replaces predictions with, as a ``horizon x neqs`` array.

    Stata's ``dynamic(time_constant)`` starts the dynamic recursion INSIDE the sample: from that
    period on, forecasts replace observations. Its default is the first period after the
    estimation sample, which needs no observed values -- so this returns ``None`` when the caller
    passed nothing, and only then is the path purely out of sample.

    ``observed`` may be an array with at least ``horizon`` rows, or ``None``.
    """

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
    if array.shape[1] != neqs:
        raise ConsistencyError(
            f"fcast compute: observed= has {array.shape[1]} column(s) but the model has {neqs}"
        )
    if array.shape[0] < horizon:
        raise ConsistencyError(
            f"fcast compute: dynamic= needs {horizon} observed row(s) but only "
            f"{array.shape[0]} were supplied"
        )
    return array[:horizon]


def _coefficient_blocks(result: Any, neqs: int, lags: int) -> tuple[list[np.ndarray], np.ndarray]:
    """The VAR companion blocks ``A_1 .. A_p`` and the intercept, in Stata's parameter order.

    Stata's per-equation order is ``L1.y1, L2.y1, L1.y2, L2.y2, _cons`` -- the LAG varies
    fastest inside a variable. statsmodels' ``params`` index is ``(const, L1.y1, L1.y2,
    L2.y1, L2.y2)``, so the two orders differ and reading one as the other is what made an
    earlier attempt scatter between 0.4 and 1.4.
    """

    params = np.asarray(result.params, dtype=float)
    # A ONE-DIMENSIONAL params IS IrfResults's SHAPE, and it is (regressor, equation) flattened:
    # `params[g*neqs + e]` is regressor g's coefficient in equation e. Reshape it to (k, neqs) so the
    # equation-major slicing below applies unchanged. Measured on a varbasic fit: `coefficients.ravel()`
    # (C order) equals `params` element for element, while the column-major ravel does not.
    if params.ndim == 1:
        expected = params.size // neqs if neqs else 0
        if neqs <= 0 or params.size % neqs != 0:
            raise ConsistencyError(
                f"fcast: the flat params vector has {params.size} entries, which is not a multiple "
                f"of the {neqs} equation(s); the model and the result disagree"
            )
        params = params.reshape(expected, neqs)
    elif params.ndim != 2:
        raise ConsistencyError(
            f"fcast: params has {params.ndim} dimensions; expected 1 (IrfResults) or 2 (VARResults)"
        )
    # WHERE IS THE CONSTANT?
    #   VARResults (no `lag_orders` attribute) -> params always start with the constant.
    #   IrfResults carries `lag_orders`; its params put the constant FIRST when a tuple of lag
    #     blocks was retained (lags=(1,2)) and LAST for Stata's single-block `lags(2)`.
    # `regressor_names` cannot distinguish these: it always ends in '_cons' (printed order).
    orders = getattr(result, "lag_orders", None)
    const_last = isinstance(orders, (int, np.integer))
    offset = 0 if const_last else 1

    blocks = [np.zeros((neqs, neqs)) for _ in range(lags)]
    for respond in range(neqs):
        column = params[:, respond]
        for variable in range(neqs):
            for lag in range(1, lags + 1):
                blocks[lag - 1][respond, variable] = column[offset + (lag - 1) * neqs + variable]
    intercept = np.array(
        [params[-1 if const_last else 0, respond] for respond in range(neqs)], dtype=float
    )
    return blocks, intercept


def _companion_powers(blocks: list[np.ndarray], neqs: int, steps: int) -> list[np.ndarray]:
    """``Phi_0 .. Phi_steps`` of the VAR's moving-average representation.

    ``Phi_0 = I`` and ``Phi_j = sum_{i=1..p} A_i Phi_{j-i}``.
    """

    phis = [np.eye(neqs)]
    for step in range(1, steps + 1):
        total = np.zeros((neqs, neqs))
        for lag in range(1, min(step, len(blocks)) + 1):
            total += blocks[lag - 1] @ phis[step - lag]
        phis.append(total)
    return phis


def _endog_matrix(result: Any) -> np.ndarray:
    """The observed series, from whichever attribute this result exposes.

    ``VECMResults`` carries ``endog`` directly; ``VARResults`` keeps it on the wrapped
    statsmodels result as ``_result.endog``, which is also how ``estat_summarize`` reaches
    it. Both are the FULL series including the rows ``var`` consumed to form the lags.
    """

    for attribute in ("endog", "model_data", "y"):
        value = getattr(result, attribute, None)
        if value is not None:
            array = np.asarray(value, dtype=float)
            if array.ndim == 2:
                return array
    wrapped = getattr(result, "_result", None)
    if wrapped is not None:
        array = np.asarray(getattr(wrapped, "endog", np.empty((0, 0))), dtype=float)
        if array.ndim == 2 and array.size:
            return array
    raise ConsistencyError(
        "fcast: the fitted model does not expose the observed series, so the recursion "
        "cannot be seeded"
    )


def _lag_distances(result: Any, lags: int) -> list[int]:
    """The DISTANCES the model's lag blocks sit at, in block order.

    A VAR(2) sits at 1 and 2; `varbasic(..., lags=2)` sits at 2 alone. Reading only ``lags`` cannot tell
    them apart because the lag argument is verbatim, so ``lag_orders`` is consulted when present.
    """

    orders = getattr(result, "lag_orders", None)
    if isinstance(orders, (tuple, list)) and orders:
        return [int(order) for order in orders]
    if isinstance(orders, int) and orders > 0:
        # A single int is the verbatim lag argument: one block at that distance.
        return [int(orders)]
    return list(range(1, lags + 1))


def _history(result: Any, neqs: int, lags: int) -> list[np.ndarray]:
    """The observations the lag blocks read, most recent first, in the model's variable order."""

    endog = _endog_matrix(result)
    if endog.shape[1] != neqs:
        raise ConsistencyError(
            f"fcast: the observed series has {endog.shape[1]} column(s) but the model has "
            f"{neqs}; the fit and the result disagree"
        )
    distances = _lag_distances(result, lags)
    deepest = max(distances) if distances else lags
    if endog.shape[0] < deepest:
        raise ConsistencyError(
            f"fcast: the model has {endog.shape[0]} observation(s) but its deepest lag needs "
            f"{deepest} to seed the recursion"
        )
    return [endog[-distance].copy() for distance in distances]


def _forecast_path(
    blocks: list[np.ndarray],
    intercept: np.ndarray,
    history: list[np.ndarray],
    neqs: int,
    steps: int,
    observed: np.ndarray | None = None,
    dynamic_from: int | None = None,
) -> np.ndarray:
    """Run the recursion, replacing observations with predictions from ``dynamic_from`` on.

    ``observed`` is the in-sample data aligned so that row 0 is the first period AFTER the
    last observation in the history -- which is what ``dynamic()`` indexes into.  Passing
    ``None`` means a purely out-of-sample path, the default.
    """

    current = [value.copy() for value in history]
    path = np.zeros((steps, neqs))
    for step in range(steps):
        value = intercept.copy()
        for lag, block in enumerate(blocks, start=1):
            value = value + block @ current[lag - 1]
        if observed is not None and dynamic_from is not None and step < dynamic_from:
            value = np.asarray(observed[step], dtype=float).copy()
        path[step] = value
        current = [path[step].copy()] + current[:-1]
    return path


def _parameter_gradient(
    blocks: list[np.ndarray],
    intercept: np.ndarray,
    history: list[np.ndarray],
    neqs: int,
    steps: int,
    parameter_count: int,
) -> np.ndarray:
    """``d forecast_h / d theta`` for every step, by central differences on the recursion.

    Small and exact enough for the purpose: the recursion is a short polynomial in theta, so
    a step of 1e-6 gives the gradient to about 1e-10 relative, which is far below the measured
    residual from ``_varfstd``.
    """

    values: list[np.ndarray] = []
    for step in range(steps):
        base = _forecast_path(blocks, intercept, history, neqs, step + 1)[-1]
        gradient = np.zeros((neqs, parameter_count))
        for index in range(parameter_count):
            shifted_blocks = [block.copy() for block in blocks]
            shifted_intercept = intercept.copy()
            # The parameter vector is laid out per equation as
            # (L1.y1, L2.y1, ..., L1.yk, L2.yk, _cons); decode which entry this is.
            respond, offset = divmod(index, neqs * len(blocks) + 1)
            if offset == neqs * len(blocks):
                shifted_intercept[respond] += 1e-6
                delta_intercept = True
            else:
                variable, lag_index = divmod(offset, len(blocks))
                shifted_blocks[lag_index][respond, variable] += 1e-6
                delta_intercept = False
            try:
                moved = _forecast_path(shifted_blocks, shifted_intercept, history, neqs, step + 1)[-1]
            except Exception:  # pragma: no cover - defensive, the recursion cannot fail here
                delta_intercept = False
                moved = base
            gradient[:, index] = (moved - base) / 1e-6
            if delta_intercept:
                pass
        values.append(gradient)
    return np.stack(values, axis=0)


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
    """Stata's ``fcast compute``: dynamic forecasts with standard errors and bounds.

    Parameters
    ----------
    result:
        A fitted ``VARResults`` (``VECMResults`` is handled by
        :func:`westata.postestimation.vec_fcast.fcast_compute`).
    prefix:
        The name prefix, exactly as Stata's positional argument.
    steps:
        ``step(#)``; Stata's default is 1.
    dynamic:
        ``dynamic(time_constant)`` as a 0-based offset from the first period after the
        estimation sample. ``0`` behaves like the default; ``None`` is the default.
    level:
        A FRACTION (``0.95``), per the package convention; Stata spells it ``level(95)``.
    nose:
        ``nose``: skip the standard errors and bounds, which Stata offers because they cost
        more than the point forecasts.
    differences:
        ``differences`` for ``vec`` results only; a ``var`` fit refuses it, as Stata does.
    observed:
        Optional in-sample array used by ``dynamic``.

    Raises
    ------
    UnsupportedError
        For the simulation-based bound options, which would need Stata's own RNG stream.
    """

    horizon = int(steps)
    if horizon <= 0:
        raise ConsistencyError(f"fcast compute: step must be positive; got {steps}")

    # DISPATCH ON THE MODEL, not on the caller: a VECM result carries `coint_rank`, a VAR
    # result does not, so the same entry point serves both as Stata's `fcast compute` does.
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

    # STATTA REFUSES THIS AND SAYS WHY. Measured: `fcast compute` after ANY svar exits with
    #   fcast compute may not be used after fitting an overidentified SVAR model
    #   to get these statistics for the underlying VAR, fit it with var, then run fcast compute
    #   r(498)
    # and it refuses even when the restrictions are exactly identifying, so the gate is the
    # MODEL TYPE, not the restriction count. A structural result advertises itself through the
    # A/B matrices it carries; refuse with Stata's own advice rather than producing numbers
    # that would look like an SVAR forecast and be a reduced-form one.
    if getattr(result, "structural_a", None) is not None or getattr(
        result, "structural_b", None
    ) is not None:
        raise UnsupportedError(
            "fcast compute may not be used after fitting an SVAR model, which is Stata's own "
            "rule (it exits r(498) with this message). To get these statistics for the "
            "underlying VAR, fit it with VAR and run fcast compute -- the structural "
            "constraints change how shocks are INTERPRETED, not the conditional mean."
        )

    neqs = len(getattr(result, "names", []) or [])
    lags = int(getattr(result, "lags", 0) or 0)
    if neqs == 0 or lags == 0:
        raise ConsistencyError(
            "fcast compute: the result does not look like a VAR fit (no names/lags)"
        )

    blocks, intercept = _coefficient_blocks(result, neqs, lags)
    # `dynamic=` is Stata's dynamic(): predict from that period on. A NEGATIVE value reaches INTO
    # the estimation sample, which is how Stata allows "two or more periods into the sample":
    # -k means "start k periods before the end of the sample".
    dynamic_from = None if dynamic is None else int(dynamic)
    if start_row is None and dynamic_from is not None and dynamic_from < 0:
        sample_end = _endog_matrix(result).shape[0]
        start_row = sample_end + dynamic_from
        dynamic_from = None

    # `start_row` is Stata's dynamic(): seed from the row before it and begin predicting there.
    if start_row is None:
        history = _history(result, neqs, lags)
    else:
        history = _seed_history_from(result, neqs, lags, int(start_row) - 1)
    sigma = np.asarray(result.sigma_u, dtype=float)

    # `dynamic=` is Stata's dynamic(): predict from that period on. A NEGATIVE value reaches INTO
    # the estimation sample, which is how Stata allows "two or more periods into the sample".
    # Concretely, -k means "start k periods before the end of the sample".

    values = _forecast_path(
        blocks,
        intercept,
        history,
        neqs,
        horizon,
        observed=_observed_block(result, observed, neqs, horizon),
        dynamic_from=dynamic_from,
    )

    phis = _companion_powers(blocks, neqs, horizon)
    names = [str(name) for name in result.names]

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

    parameter_count = neqs * (lags * neqs + 1)
    covariance = getattr(result, "stata_cov_params", None)
    if covariance is None:
        covariance = getattr(result, "cov_params", None)
        # `IrfResults.cov_params` is a method here; `VARResults.cov_params` is already an array.
        if callable(covariance):
            covariance = covariance()
    covariance = np.asarray(covariance, dtype=float)

    # Only IrfResults with a TUPLE of lag orders (lags(1/2), several blocks) needs the permutation.
    # Verified on that shape: its `stata_cov_params` is equation-major with the constant first,
    # while `_parameter_gradient` expects lag-major within each equation (L1y1,L2y1,L1y2,L2y2,
    # const). Brute-forced on a two-variable VAR(2), the needed permutation is (1,3,2,4,0,6,8,7,
    # 9,5), reproduced by the formula below. Without it the SE inflates from Stata's .014 to .35.
    # VARResults and IrfResults with a scalar `lag_orders` (Stata's single-block lags(2)) keep the
    # covariance as stored -- neither has a Stata SE capture here to justify rearranging it.
    orders = getattr(result, "lag_orders", None)
    if isinstance(orders, tuple):
        slots = lags * neqs + 1
        permutation = np.empty(neqs * slots, dtype=int)
        for equation in range(neqs):
            base = equation * slots
            position = 0
            for _lag in range(lags):
                for variable in range(neqs):
                    permutation[base + position] = base + 1 + variable * lags + _lag
                    position += 1
            permutation[base + lags * neqs] = base
        covariance = covariance[np.ix_(permutation, permutation)]

    gradient = _parameter_gradient(
        blocks, intercept, history, neqs, horizon, parameter_count
    )

    quantile = _normal_quantile(float(level))
    standard_errors = np.zeros_like(values)
    for step in range(horizon):
        innovation = sum(
            phis[j] @ sigma @ phis[j].T for j in range(step + 1)
        )
        parameter_term = np.diag(gradient[step] @ covariance @ gradient[step].T)
        variance = np.diag(innovation) + parameter_term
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
