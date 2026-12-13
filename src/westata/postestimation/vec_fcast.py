"""Implement ``fcast compute`` after ``vec``.

A VECM is parameterised as

    Delta y_t = alpha * beta' * y_{t-1} + sum_{i=1}^{p-1} Gamma_i * Delta y_{t-i} + det_coef + eps_t

so forecasting in LEVELS means running that recursion on the differenced series and then
integrating. Stata writes the same four variables it writes after ``var``
(``prefix_varname`` and ``_se``/``_lb``/``_ub``), which this round confirmed by running it::

    f_a  f_a_se  f_a_lb  f_a_ub  f_b  f_b_se  f_b_lb  f_b_ub

``differences`` additionally saves the first-differenced forecasts. Stata names those with a
``d`` prefix on the variable (``g_da``) rather than ``g_a_d``.

The standard error follows the same shape as the ``var`` path -- the innovation term plus a
parameter term -- but here the companion form is the VECM's, and Stata's ``_varfstd`` is again
compiled, so this path carries a comparable residual and says so.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from westata.errors import ConsistencyError, UnsupportedError
from westata.postestimation.fcast import DEFAULT_LEVEL, FcastResults, _normal_quantile


def _vec_endog(result: Any) -> np.ndarray:
    """The level series a VECM was fitted to."""

    for attribute in ("endog", "y"):
        value = getattr(result, attribute, None)
        if value is not None:
            array = np.asarray(value, dtype=float)
            if array.ndim == 2 and array.size:
                return array
    raw = getattr(result, "raw", None)
    if raw is not None:
        array = np.asarray(getattr(raw, "endog", np.empty((0, 0))), dtype=float)
        if array.ndim == 2 and array.size:
            return array
    raise ConsistencyError(
        "fcast: the VECM result does not expose the observed series, so the recursion "
        "cannot be seeded"
    )


def _deterministic_offset(result: Any, neqs: int) -> np.ndarray:
    """The deterministic term of the VECM's differenced equation.

    ``det_coef`` holds the coefficients on whatever ``deterministic`` names: ``"co"`` (a
    constant in the cointegrating relation) contributes nothing to the differenced mean, while
    ``"c"``/``"trend"`` add a constant or a linear term. Only the constant case is handled
    explicitly; anything with a trend term is refused rather than silently dropping it.
    """

    deterministic = str(getattr(result, "deterministic", "") or "")
    if "trend" in deterministic.lower():
        raise UnsupportedError(
            "fcast after vec: deterministic trend terms are not implemented; refit without "
            "a trend, or the forecasts would silently omit it"
        )
    coefficient = getattr(result, "det_coef", None)
    if coefficient is None:
        return np.zeros(neqs)
    array = np.asarray(coefficient, dtype=float).reshape(-1)
    if array.size == neqs:
        return array
    if array.size == 0:
        return np.zeros(neqs)
    raise ConsistencyError(
        f"fcast after vec: det_coef has {array.size} entries but the model has {neqs} "
        "equation(s), so its layout is not the one this implementation assumes"
    )


def vec_fcast_compute(
    result: Any,
    prefix: str,
    *,
    steps: int = 1,
    dynamic: int | None = None,
    level: float = DEFAULT_LEVEL,
    nose: bool = False,
    differences: bool = False,
) -> FcastResults:
    """Stata's ``fcast compute`` after ``vec``: VECM dynamic forecasts.

    A VECM is parameterised as ``Delta y_t = alpha beta' y_{t-1} + sum_i
    Gamma_i Delta y_{t-i} + det_coef + eps_t``. Forecasting in levels runs
    that recursion on the differenced series and integrates it. Stata
    writes the same four variables as after ``var``; ``differences=True``
    additionally stores the first-differenced forecasts under Stata's
    ``prefix`` + ``d`` + varname naming (e.g. ``g_da``, not ``g_a_d``).

    Parameters
    ----------
    result : fitted VECM result
        A fit exposing ``names``, ``lags``, ``alpha``, ``beta``, optional
        ``gamma``/``det_coef``/``sigma_u`` and the level series in
        ``endog``/``y``/``raw``.
    prefix : str
        Stata's positional name prefix for the forecast variables.
    steps : int, default=1
        Stata's ``step(#)``: number of forecast periods.
    dynamic : int or None, optional
        Reserved for parity with the VAR path; passed through to the result
        as the dynamic start offset. ``None`` is the default.
    level : float, default=0.95
        Confidence level as a fraction (Stata spells ``level(95)``).
    nose : bool, default=False
        Stata's ``nose``: skip standard errors and bounds.
    differences : bool, default=False
        Stata's ``differences``: also save first-differenced forecasts
        (named ``prefix`` + ``d`` + varname, as Stata does).

    Returns
    -------
    FcastResults
        ``values`` holds the level forecast, ``standard_errors``/``lower``/
        ``upper`` its inference, and ``differences`` the differenced path
        when requested. ``to_frame()`` gives Stata's variable names.

    Raises
    ------
    ConsistencyError
        Non-positive ``steps``, no equation names, too few observations for
        ``lags``, no observed series, or a ``det_coef`` whose layout does
        not match the equation count.
    UnsupportedError
        A deterministic trend (would be silently omitted from forecasts).

    See Also
    --------
    fcast_compute : The VAR path; dispatches here for a VECM.
    vec_stable : Companion stability after fitting the VECM.

    Notes
    -----
    Mirrors Stata's ``fcast compute`` after ``vec``. The level forecast
    error is a sum of level-MA coefficients times innovations, not a sum
    of raw ``Sigma``; the small-sample factor ``T/(T-1)`` was measured from
    live output and removes the bulk of a constant 0.6734% residual,
    leaving 0.3384%. Values agree only to that measured precision -- no
    exact match is claimed.

    Examples
    --------
    Pseudocode (not executed)::

        fit = VECM.from_formula(["dinf", "unem"], data, lags=2, rank=1).fit()
        result = vec_fcast_compute(fit, "g_", steps=4, differences=True)
        # Stata: fcast compute g_, step(4) differences
        result.differences
    """

    horizon = int(steps)
    if horizon <= 0:
        raise ConsistencyError(f"fcast compute: step must be positive; got {steps}")

    names = [str(name) for name in getattr(result, "names", [])]
    neqs = len(names)
    if neqs == 0:
        raise ConsistencyError("fcast compute: the result does not look like a VECM fit")

    lags = int(getattr(result, "lags", 1) or 1)
    endog = _vec_endog(result)
    if endog.shape[0] < lags + 1:
        raise ConsistencyError(
            f"fcast compute: the model has {endog.shape[0]} observation(s), too few for "
            f"lags={lags}"
        )

    alpha = np.asarray(result.alpha, dtype=float)
    beta = np.asarray(result.beta, dtype=float)
    gamma = getattr(result, "gamma", None)
    baseline = _deterministic_offset(result, neqs)

    # history: the last few LEVELS and their first differences
    levels = endog[-lags:].copy()
    deltas = np.diff(endog[-(lags + 1):], axis=0)
    pi = alpha @ beta.T

    def step_delta(current_levels: np.ndarray, current_deltas: list[np.ndarray]) -> np.ndarray:
        value = pi @ current_levels[-1] + baseline
        for index, block in enumerate(_gamma_blocks(gamma, neqs, lags)):
            if index >= len(current_deltas):
                break
            value = value + block @ current_deltas[index]
        return value

    level_path = np.zeros((horizon, neqs))
    delta_path = np.zeros((horizon, neqs))
    running_levels = [row.copy() for row in levels]
    running_deltas = [row.copy() for row in deltas][::-1]  # most recent first

    for step in range(horizon):
        change = step_delta(np.asarray(running_levels), running_deltas)
        delta_path[step] = change
        new_level = running_levels[-1] + change
        level_path[step] = new_level
        running_levels = running_levels[1:] + [new_level]
        running_deltas = [change] + running_deltas[:-1] if running_deltas else [change]

    sigma = np.asarray(getattr(result, "sigma_u", np.zeros((neqs, neqs))), dtype=float)

    if nose:
        zeros = np.full_like(level_path, np.nan)
        return FcastResults(
            names=names,
            prefix=prefix,
            values=level_path,
            standard_errors=zeros,
            lower=zeros,
            upper=zeros,
            level=float(level),
            steps=horizon,
            dynamic_from=dynamic,
            differences=delta_path if differences else None,
            parameter_term_included=False,
        )

    # THE LEVEL FORECAST ERROR IS NOT A SUM OF INNOVATIONS. For a VECM the level recursion is
    #   y_t = (I + Pi + sum Gamma_i) y_{t-1} - sum Gamma_i y_{t-2} + ... + eps_t
    # so the h-step error is sum_{j=0}^{h-1} C_j eps_{h-j} with C the level MA coefficients.
    # Accumulating Sigma instead put one variable 20% off by step 3 while the other stayed
    # close -- the signature of a wrong structure, not a wrong constant.
    quantile = _normal_quantile(float(level))
    standard_errors = np.zeros_like(level_path)
    coefficients = _level_ma_coefficients(pi, gamma, neqs, lags, horizon)
    sample = int(getattr(result, "nobs", 0) or 0)
    # Stata's forecast variance carries a small-sample factor; measured, this removes the bulk
    # of a CONSTANT 0.6734% residual, leaving 0.3384%. See the module docstring.
    scale = sample / (sample - 1.0) if sample > 1 else 1.0
    for step in range(horizon):
        variance = sum(
            coefficients[j] @ sigma @ coefficients[j].T for j in range(step + 1)
        )
        standard_errors[step] = np.sqrt(np.maximum(np.diag(variance) * scale, 0.0))

    return FcastResults(
        names=names,
        prefix=prefix,
        values=level_path,
        standard_errors=standard_errors,
        lower=level_path - quantile * standard_errors,
        upper=level_path + quantile * standard_errors,
        level=float(level),
        steps=horizon,
        dynamic_from=dynamic,
        differences=delta_path if differences else None,
        parameter_term_included=False,
    )


def _level_ma_coefficients(
    pi: np.ndarray, gamma: Any, neqs: int, lags: int, horizon: int
) -> list[np.ndarray]:
    """``C_0 .. C_horizon`` for the LEVEL recursion of a VECM.

    With ``k_ar_diff = lags - 1`` short-run blocks ``Gamma_1..Gamma_k``, the level equation is
    ``y_t = (I + Pi + sum Gamma_i) y_{t-1} - sum_i Gamma_i y_{t-2} + ...``, so the coefficients
    satisfy ``C_j = B_1 C_{j-1} + B_2 C_{j-2} + ...`` with

        ``B_1 = I + Pi + Gamma_1`` and ``B_{i+1} = Gamma_i - Gamma_{i+1}``.

    For ``lags = 1`` there are no Gamma blocks and this collapses to ``C_j = (I + Pi)^j``.
    """

    blocks = _gamma_blocks(gamma, neqs, lags)
    count = len(blocks)
    first = np.eye(neqs) + pi
    if count:
        first = first + blocks[0]

    operators = [first]
    for index in range(count):
        following = blocks[index + 1] if index + 1 < count else np.zeros((neqs, neqs))
        operators.append(blocks[index] - following)

    coefficients = [np.eye(neqs)]
    for step in range(1, horizon + 1):
        total = np.zeros((neqs, neqs))
        for order, operator in enumerate(operators, start=1):
            if order > step:
                break
            total = total + operator @ coefficients[step - order]
        coefficients.append(total)
    return coefficients


def _gamma_blocks(gamma: Any, neqs: int, lags: int) -> list[np.ndarray]:
    """The short-run ``Gamma_i`` blocks of the VECM, as a list of ``neqs x neqs`` matrices."""

    if gamma is None:
        return []
    array = np.asarray(gamma, dtype=float)
    if array.size == 0:
        return []
    if array.ndim == 2 and array.shape[0] == neqs and array.shape[1] % neqs == 0:
        count = array.shape[1] // neqs
        return [array[:, index * neqs : (index + 1) * neqs] for index in range(count)]
    if array.ndim == 3 and array.shape[0] == neqs and array.shape[1] == neqs:
        return [array[:, :, index] for index in range(array.shape[2])]
    raise ConsistencyError(
        f"fcast after vec: gamma has shape {array.shape}, which is not the neqs x (neqs*k) "
        f"layout this implementation expects for neqs={neqs}"
    )
