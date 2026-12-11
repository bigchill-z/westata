"""Rewrite the selector core so each family runs its own full chain.

The ado runs THREE independent chains:

    msetwo  per-side pilot  -> per-side b -> per-side h
    msesum  pooled pilot (+) -> pooled b    -> pooled h
    mserd   pooled pilot (-) -> pooled b    -> pooled h

then combines. My earlier version shared one chain across all three, which is why mserd was off.
"""

from __future__ import annotations

import math

import numpy as np

from westata.estimators.rdbwselect import (
    ALL_SELECTORS,
    KERNEL_SCALE,
    RDBWSelectResults,
    _normalise_kernel,
    _pilot_fit,
)


def _quantile_type7(values: np.ndarray, q: float) -> float:
    """Stata's percentile rule, matching ``x_iq`` in the ado."""

    ordered = np.sort(np.asarray(values, dtype=float))
    n = ordered.size
    if n == 0:
        return float("nan")
    index = q * n
    if abs(index - round(index)) < 1e-12 and 1 <= round(index) <= n - 1:
        position = int(round(index))
        return float((ordered[position - 1] + ordered[position]) / 2.0)
    return float(ordered[min(max(int(math.ceil(index)), 1), n) - 1])


def rdbwselect(
    response,
    running,
    *,
    cutoff: float = 0.0,
    order: int = 1,
    bias_order: int = 0,
    deriv: int = 0,
    kernel: str = "triangular",
    bwselect: str = "mserd",
    scaleregul: float = 1.0,
    matches: int = 3,
    stdvars: bool = True,
    covs=None,
    covs_drop: str = "pinv",
    precision: str = "double",
    fuzzy=None,
    weights=None,
    all_selectors: bool = False,
    bwrestrict: bool = True,
    masspoints: str = "adjust",
) -> RDBWSelectResults:
    """Stata's ``rdbwselect``: CCT bandwidth selectors for RD local-polynomial estimation.

    Three chains run independently (see the module docstring), then the ten selectors are read off.
    """

    y = np.asarray(response, dtype=float).reshape(-1)
    x = np.asarray(running, dtype=float).reshape(-1)
    keep = np.isfinite(y) & np.isfinite(x)
    y, x = y[keep], x[keep]

    p = int(order)
    q = int(bias_order) if int(bias_order) > 0 else p + 1
    kernel_name = _normalise_kernel(kernel)
    selector = str(bwselect).lower()
    if selector not in ALL_SELECTORS and not all_selectors:
        raise ValueError(
            f"unknown bwselect {bwselect!r}; expected one of {', '.join(ALL_SELECTORS)}"
        )

    if stdvars:
        x_sd = float(np.std(x, ddof=1))
        y_sd = float(np.std(y, ddof=1))
        x_scaled = x / x_sd
        y_scaled = y / y_sd
        c = float(cutoff) / x_sd
        spread = min(
            1.0,
            (_quantile_type7(x, 0.75) - _quantile_type7(x, 0.25)) / x_sd / 1.349,
        )
    else:
        x_sd = y_sd = 1.0
        x_scaled = x.copy()
        y_scaled = y.copy()
        c = float(cutoff)
        spread = min(
            float(np.std(x, ddof=1)),
            (_quantile_type7(x, 0.75) - _quantile_type7(x, 0.25)) / 1.349,
        )

    order_index = np.argsort(x_scaled, kind="stable")
    x_scaled, y_scaled = x_scaled[order_index], y_scaled[order_index]
    # THE COVARIATES MUST FOLLOW THE SAME PERMUTATION. Leaving them unsorted aligns each row's
    # covariate with another row's running variable, which scrambles the nearest-neighbour
    # residuals and moves h by several percent.
    covs = None if covs is None else np.asarray(covs, dtype=float)[order_index]

    right = x_scaled >= c
    left = ~right
    x_left, y_left = x_scaled[left], y_scaled[left]
    x_right, y_right = x_scaled[right], y_scaled[right]

    n = x_scaled.size
    range_left = float(np.max(np.abs(x_left - c))) if x_left.size else 0.0
    range_right = float(np.max(np.abs(x_right - c))) if x_right.size else 0.0

    # ado 511: the pooled selectors are clamped against the WIDER side, not against each side.
    bw_max = max(range_left, range_right)

    def clamp_side(value: float, side: int) -> float:
        """ado 545/559/571: `min(bw_side, range_side)` when `bwrestrict` is on (the default)."""
        if not bwrestrict:
            return value
        limit = range_left if side == 0 else range_right
        if not np.isfinite(value):
            return value
        return min(value, limit)

    def clamp_pooled(value: float) -> float:
        """ado 512/580/587/593/599: pooled selectors clamp against `bw_max`."""
        if not bwrestrict:
            return value
        if not np.isfinite(value):
            return value
        return min(value, bw_max)
    eps = math.sqrt(np.finfo(float).eps)

    # ado 507-508: the pilot uses mN = N, EXCEPT under `masspoints(adjust)` (the default, ado 10)
    # where it uses M = M_l + M_r, the number of DISTINCT values of the running variable. On data
    # with no ties M == N, which is why the three continuous verification datasets could not expose
    # this: on rdrobust_senate.dta N = 1390 but M = 1352, moving c_bw from 0.45765 to 0.460323.
    n_unique = int(np.unique(x_scaled).size)
    effective_n = n_unique if masspoints == "adjust" else n
    pilot = KERNEL_SCALE[kernel_name] * spread * effective_n ** (-0.2)
    # covariates follow the same left/right split; when absent every pilot call gets None
    if covs is not None:
        covariate_matrix = np.asarray(covs, dtype=float)
        if covariate_matrix.ndim == 1:
            covariate_matrix = covariate_matrix.reshape(-1, 1)
        z_left, z_right = covariate_matrix[left], covariate_matrix[right]
    else:
        z_left = z_right = None
    sides = [(x_left, y_left, z_left), (x_right, y_right, z_right)]

    def pilot_stage() -> list[tuple[float, float, float, float]]:
        """Step 1: the d_bw inputs, fitted at the pilot with EACH SIDE'S OWN full range.

        The bias window here is `range_side`, not the pooled `max(range_l, range_r)`. Using the pooled
        width gives the same `d_bw` whenever the result is clamped to `bw_max` (which is why
        bw_n1000 looked exact with either), but it changes the UNCLAMPED value, and every stage after
        that inherits the difference. MEASURED on bw_n4000 p1: range_side gives d_bw 1.554232763316,
        which is Stata's value, while the pooled width gives 1.555473742792.
        """

        return [
            _pilot_fit(
                yv, xv, c, q + 1, q + 1, q + 2,
                pilot, range_left if index == 0 else range_right,
                kernel_name, matches, 0.0, covariates=zv,
            )
            for index, (xv, yv, zv) in enumerate(sides)
        ]

    c_d = pilot_stage()
    rate_d = c_d[0][3]

    def to_bandwidth(value: float, bias: float, regul: float, rate: float) -> float:
        if not (np.isfinite(value) and np.isfinite(bias)):
            return float("nan")
        denominator = bias**2 + scaleregul * regul
        if denominator <= 0.0:
            return float("nan")
        return (value / denominator) ** rate

    # ---- the three pilots
    d_bw_two = [
        clamp_side(
            (result[0] / result[1] ** 2) ** result[3]
            if np.isfinite(result[0]) and np.isfinite(result[1]) and result[1] != 0.0
            else float("nan"),
            side_index,
        )
        for side_index, result in enumerate(c_d)
    ]
    d_bw_sum = clamp_pooled(((c_d[0][0] + c_d[1][0]) / (c_d[1][1] + c_d[0][1]) ** 2) ** rate_d)
    d_bw_rd = clamp_pooled(((c_d[0][0] + c_d[1][0]) / (c_d[1][1] - c_d[0][1]) ** 2) ** rate_d)

    # ---- the three bias bandwidths
    def bias_stage(h_bias: float | list[float]) -> list[tuple[float, float, float, float]]:
        windows = h_bias if isinstance(h_bias, list) else [h_bias, h_bias]
        return [
            _pilot_fit(
                yv, xv, c, q, p + 1, q + 1,
                pilot, windows[index], kernel_name, matches, scaleregul,
                covariates=zv,
            )
            for index, (xv, yv, zv) in enumerate(sides)
        ]

    c_b_two = bias_stage(d_bw_two)
    c_b_sum = bias_stage(d_bw_sum)
    c_b_rd = bias_stage(d_bw_rd)

    b_two = [
        clamp_side(to_bandwidth(*result), side_index)
        for side_index, result in enumerate(c_b_two)
    ]
    b_sum = clamp_pooled(
        to_bandwidth(
            c_b_sum[0][0] + c_b_sum[1][0],
            c_b_sum[1][1] + c_b_sum[0][1],
            c_b_sum[1][2] + c_b_sum[0][2],
            c_b_sum[0][3],
        )
    )
    b_rd = clamp_pooled(
        to_bandwidth(
            c_b_rd[0][0] + c_b_rd[1][0],
            c_b_rd[1][1] - c_b_rd[0][1],
            c_b_rd[1][2] + c_b_rd[0][2],
            c_b_rd[0][3],
        )
    )

    # ---- the final bandwidths
    def final_stage(h_bias: float | list[float]) -> list[tuple[float, float, float, float]]:
        windows = h_bias if isinstance(h_bias, list) else [h_bias, h_bias]
        return [
            _pilot_fit(
                yv, xv, c, p, deriv, q,
                pilot, windows[index], kernel_name, matches, scaleregul,
                covariates=zv,
            )
            for index, (xv, yv, zv) in enumerate(sides)
        ]

    c_h_two = final_stage(b_two)
    c_h_sum = final_stage(b_sum)
    c_h_rd = final_stage(b_rd)

    h_two = [
        clamp_side(to_bandwidth(*result), side_index)
        for side_index, result in enumerate(c_h_two)
    ]
    h_sum = clamp_pooled(
        to_bandwidth(
            c_h_sum[0][0] + c_h_sum[1][0],
            c_h_sum[1][1] + c_h_sum[0][1],
            c_h_sum[1][2] + c_h_sum[0][2],
            c_h_sum[0][3],
        )
    )
    h_rd = clamp_pooled(
        to_bandwidth(
            c_h_rd[0][0] + c_h_rd[1][0],
            c_h_rd[1][1] - c_h_rd[0][1],
            c_h_rd[1][2] + c_h_rd[0][2],
            c_h_rd[0][3],
        )
    )

    h_values: dict[str, tuple[float, float]] = {}
    b_values: dict[str, tuple[float, float]] = {}

    wanted = set(ALL_SELECTORS) if all_selectors else {selector}
    if wanted & {"mserd", "cerrd", "msecomb1", "msecomb2", "cercomb1", "cercomb2"}:
        h_values["mserd"] = (h_rd, h_rd)
        b_values["mserd"] = (b_rd, b_rd)
    if wanted & {"msetwo", "certwo", "msecomb2", "cercomb2"}:
        h_values["msetwo"] = (h_two[0], h_two[1])
        b_values["msetwo"] = (b_two[0], b_two[1])
    if wanted & {"msesum", "cersum", "msecomb1", "msecomb2", "cercomb1", "cercomb2"}:
        h_values["msesum"] = (h_sum, h_sum)
        b_values["msesum"] = (b_sum, b_sum)

    if {"mserd", "msesum"} <= set(h_values):
        h_values["msecomb1"] = (
            min(h_values["mserd"][0], h_values["msesum"][0]),
            min(h_values["mserd"][1], h_values["msesum"][1]),
        )
        # ado 669: _msecomb1 = min((b_mserd, b_msesum)) -- the bias bandwidth takes the MINIMUM too,
        # not mserd's. MEASURED: Stata returns b_msecomb1 = 0.60720989899935 = b_msesum, while
        # b_mserd = 0.60805901905054; taking mserd's value here is off by 0.14%.
        b_values["msecomb1"] = (
            min(b_values["mserd"][0], b_values["msesum"][0]),
            min(b_values["mserd"][1], b_values["msesum"][1]),
        )
    if {"mserd", "msesum", "msetwo"} <= set(h_values):
        h_values["msecomb2"] = (
            float(np.median([h_values["mserd"][0], h_values["msesum"][0], h_values["msetwo"][0]])),
            float(np.median([h_values["mserd"][1], h_values["msesum"][1], h_values["msetwo"][1]])),
        )
        b_values["msecomb2"] = (
            float(np.median([b_values["mserd"][0], b_values["msesum"][0], b_values["msetwo"][0]])),
            float(np.median([b_values["mserd"][1], b_values["msesum"][1], b_values["msetwo"][1]])),
        )

    cer_factor = n ** (-1.0 / (4.0 * (2.0 * p + 3.0)))
    for name in list(h_values):
        if not name.startswith("mse"):
            continue
        cer_name = "cer" + name[3:]
        h_values[cer_name] = tuple(value * cer_factor for value in h_values[name])
        b_values[cer_name] = b_values[name]

    h_values = {name: (left_v * x_sd, right_v * x_sd) for name, (left_v, right_v) in h_values.items()}
    b_values = {name: (left_v * x_sd, right_v * x_sd) for name, (left_v, right_v) in b_values.items()}

    return RDBWSelectResults(
        selector="mserd" if all_selectors else selector,
        h=h_values,
        b=b_values,
        cutoff=float(cutoff),
        nobs=int(n),
        nobs_left=int(x_left.size),
        nobs_right=int(x_right.size),
        order=p,
        bias_order=q,
        kernel=kernel_name,
        fuzzy=fuzzy is not None,
        covariate_adjusted=covs is not None,
    )

class RDBWSelect:
    """Class form of :func:`rdbwselect`, for the e()-returning estimation commands (R2.7).

    ``from_variables`` takes COLUMN NAMES plus a frame, matching the rest of the package (R3.2); the
    module-level :func:`rdbwselect` stays as a thin wrapper over ``fit()``.
    """

    def __init__(
        self,
        response=None,
        running=None,
        *,
        data=None,
        cutoff: float = 0.0,
        order: int = 1,
        bias_order: int = 0,
        deriv: int = 0,
        kernel: str = "triangular",
        bwselect: str = "mserd",
        scaleregul: float = 1.0,
        matches: int = 3,
        stdvars: bool = True,
        covs=None,
        fuzzy=None,
        weights=None,
        all_selectors: bool = False,
    ) -> None:
        self._data = data
        self._response = response
        self._running = running
        self._options = {
            "cutoff": cutoff,
            "order": order,
            "bias_order": bias_order,
            "deriv": deriv,
            "kernel": kernel,
            "bwselect": bwselect,
            "scaleregul": scaleregul,
            "matches": matches,
            "stdvars": stdvars,
            "covs": covs,
            "fuzzy": fuzzy,
            "weights": weights,
            "all_selectors": all_selectors,
        }

    @classmethod
    def from_variables(
        cls, outcome: str, running: str, data, **options
    ) -> "RDBWSelect":
        """Build from a frame and two column names."""

        return cls(
            response=data[outcome].to_numpy(dtype=float),
            running=data[running].to_numpy(dtype=float),
            data=data,
            **options,
        )

    @classmethod
    def from_formula(cls, formula: str, data, **options) -> "RDBWSelect":
        """Build from ``"y ~ x"``, the package's formula convention (R3.2)."""

        if "~" not in formula:
            raise ValueError("formula must look like 'outcome ~ running'")
        outcome, running = (part.strip() for part in formula.split("~", 1))
        return cls.from_variables(outcome, running, data, **options)

    def fit(self) -> RDBWSelectResults:
        """Run the selector and return the results."""

        return rdbwselect(
            self._response,
            self._running,
            **self._options,
        )


