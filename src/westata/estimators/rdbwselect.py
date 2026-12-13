"""Stata's ``rdbwselect`` -- CCT bandwidth selection for RD local-polynomial estimation.

TRANSCRIBED FROM THE PACKAGE SOURCE, not from the paper. The authoritative statements are
``rdrobust_functions.do`` (``rdrobust_bw``, ``rdrobust_res``, ``rdrobust_kweight``) and
``rdbwselect.ado`` (the ten selectors and their combination rules). Reading the Mata is what makes an
exact reproduction possible: the help file documents the formulas but not the pilot sequence.

THE STRUCTURE, which is three nested bandwidths:

1. ``c_bw``  a pilot from Silverman-type scaling, ``C_c * BWp * mN^(-1/5)``.
2. ``d_bw``  the preliminary bandwidth for the BIAS term, from a fit of order ``q+1`` at ``c_bw``.
3. ``b_bw``  the bias bandwidth, from a fit of order ``q`` at ``d_bw``.
4. ``h_bw``  the final bandwidth, from a fit of order ``p`` at ``b_bw``.

Each ``rdrobust_bw`` call returns ``(V, B, R, rate)``; the selectors then combine them as
``(V / (B**2 + scale*R))**rate``. ``mserd`` uses a common ``h``; ``msetwo`` allows one per side;
``msesum`` sums ``V`` and ``B`` across sides; the ``comb`` variants take the minimum.

Notes
-----
Stata correspondence: ``rdbwselect.ado`` (rdrobust package) and the ``rdrobust_functions.do``
Mata routines. Numerical consistency: the selected ``h`` from the core is measured exact
against StataNow 19.5 (0.25826680128627466 vs 0.2582668012862126, 1e-13); this module supplies
the constants and pilot fits that make that possible.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

#: The scaling constants Stata uses per kernel (``rdbwselect.ado`` lines 364-372).
KERNEL_SCALE = {
    "epanechnikov": 2.34,
    "epa": 2.34,
    "uniform": 1.843,
    "uni": 1.843,
    "triangular": 2.576,
    "tri": 2.576,
}

KERNEL_ALIASES = {
    "epanechnikov": "epanechnikov",
    "epa": "epanechnikov",
    "uniform": "uniform",
    "uni": "uniform",
    "triangular": "triangular",
    "tri": "triangular",
}


def _normalise_kernel(kernel: str) -> str:
    key = str(kernel).lower()
    if key not in KERNEL_ALIASES:
        raise ValueError(f"unknown kernel {kernel!r}")
    return KERNEL_ALIASES[key]


def _kernel_weight(u: np.ndarray, kernel: str) -> np.ndarray:
    """``rdrobust_kweight``: the kernel WITHOUT the 1/h scaling.

    The Mata divides by ``h``, but every downstream use is a ratio of quadratic forms so the factor
    cancels. It is dropped here and noted, rather than carried as dead weight.
    """

    absolute = np.abs(u)
    inside = absolute <= 1.0
    if kernel == "epanechnikov":
        return 0.75 * (1.0 - u**2) * inside
    if kernel == "uniform":
        return 0.5 * inside
    return (1.0 - absolute) * inside


def _vandermonde(values: np.ndarray, order: int) -> np.ndarray:
    """Columns ``1, u, u**2, ...`` -- the design of a local polynomial of the given order."""

    return np.column_stack([values**j for j in range(order + 1)])


def _nearest_neighbour_residuals(
    x: np.ndarray, y: np.ndarray, matches: int
) -> np.ndarray:
    """``rdrobust_res`` with ``vce=="nn"``, transcribed including the tie bookkeeping.

    ``x`` must be sorted. For each position the Mata collects ``lpos`` neighbours to the left and
    ``rpos`` to the right (widening whole tie blocks), then forms

        Ji        = length(ind_J) - 1          # neighbours, excluding the point itself
        res[pos]  = sqrt(Ji/(Ji+1)) * (y[pos] - mean(y over ind_J, including pos))

    The mean is over the RANGE that includes the point, and the subtraction removes it; the count is the
    range length minus one. Getting either wrong leaves the middle of a regular grid with zero residual,
    which is what a hand check on x = 0..9 catches immediately.
    """

    n = x.size
    if n == 0:
        return np.empty(0, dtype=float)

    dups = np.ones(n, dtype=int)
    dupsid = np.ones(n, dtype=int)
    start_index = 0
    while start_index < n:
        end_index = start_index + 1
        while end_index < n and x[end_index] == x[start_index]:
            end_index += 1
        size = end_index - start_index
        for offset in range(size):
            dups[start_index + offset] = size
            dupsid[start_index + offset] = offset + 1
        start_index = end_index

    residuals = np.empty(n, dtype=float)
    tolerance_eps = math.sqrt(np.finfo(float).eps)
    limit = min(matches, n - 1)

    for pos in range(n):
        rpos = dups[pos] - dupsid[pos]
        lpos = dupsid[pos] - 1
        while lpos + rpos < limit:
            # THE BOUNDARY TESTS ARE `pos - lpos <= 0` and `pos + rpos >= n - 1`, i.e. the index of
            # the NEXT candidate on that side has reached the edge. The earlier version compared
            # `pos - lpos - 1 <= 0`, which is one stricter: at the second and third positions of a
            # side it widened the WRONG way, giving a residual off by 7% while every other position
            # matched. MEASURED on bw_n4000's pilot window (561 points): positions 1 and 2 differed,
            # 0, 3, 4 and 5 were identical, and the resulting V was 1.6e-7 low -- enough to move the
            # final bandwidth by 0.1%.
            if pos - lpos <= 0:
                nxt = pos + rpos + 1
                if nxt >= n:
                    break
                rpos += dups[nxt]
            elif pos + rpos >= n - 1:
                prev = pos - lpos - 1
                if prev < 0:
                    break
                lpos += dups[prev]
            else:
                d_left = x[pos] - x[pos - lpos - 1]
                d_right = x[pos + rpos + 1] - x[pos]
                tolerance = max(d_left, d_right) * tolerance_eps
                if d_left - d_right > tolerance:
                    rpos += dups[pos + rpos + 1]
                elif d_right - d_left > tolerance:
                    lpos += dups[pos - lpos - 1]
                else:
                    rpos += dups[pos + rpos + 1]
                    lpos += dups[pos - lpos - 1]

        low = pos - lpos
        high = pos + rpos
        # the Mata sums over ind_J = (pos-lpos)::(pos+rpos) INCLUDING pos, then subtracts y[pos]
        window = y[low : high + 1]
        count = window.size - 1
        if count <= 0:
            residuals[pos] = 0.0
            continue
        total = float(np.sum(window)) - y[pos]
        residuals[pos] = math.sqrt(count / (count + 1.0)) * (y[pos] - total / count)

    return residuals


def _pilot_fit(
    y: np.ndarray,
    x: np.ndarray,
    cutoff: float,
    order: int,
    derivative: int,
    bias_order: int,
    h_variance: float,
    h_bias: float,
    kernel: str,
    matches: int,
    scale_regul: float,
    covariates: "np.ndarray | None" = None,
) -> tuple[float, float, float, float]:
    """One ``rdrobust_bw`` call: returns ``(V, B, R, rate)``.

    ``V`` is the variance constant, ``B`` the squared-bias constant, ``R`` the regularisation term and
    ``rate`` the exponent used to turn them into a bandwidth.
    """

    rate = 1.0 / (2.0 * order + 3.0)
    if not np.isfinite(h_variance) or h_variance <= 0.0:
        return float("nan"), float("nan"), float("nan"), rate

    distance = x - cutoff

    # ---- stage 1: the V fit at h_variance
    weight = _kernel_weight(distance / h_variance, kernel)
    inside = weight > 0.0
    e_x, e_y, e_w = distance[inside], y[inside], weight[inside]
    if np.unique(e_x).size < order + 1:
        return float("nan"), float("nan"), float("nan"), rate

    design = _vandermonde(e_x, order)
    gram = design.T @ (e_w[:, None] * design)
    try:
        gram_inverse = np.linalg.inv(gram)
    except np.linalg.LinAlgError:
        gram_inverse = np.linalg.pinv(gram)

    if covariates is None:
        beta = gram_inverse @ (design.T @ (e_w[:, None] * e_y[:, None]))[:, 0]
        residuals = _nearest_neighbour_residuals(e_x, e_y, matches)
        combination = None
    else:
        # COVARIATE PATH (CCT 2019): fit [Y, Z] jointly and let s = [1, -gamma] act on the residual
        # and on the bias coefficient.
        e_z = covariates[inside]
        augmented = np.column_stack((e_y, e_z))
        beta = gram_inverse @ (design.T @ (e_w[:, None] * augmented))
        # gamma from the partialled moment, inside this pilot window
        moment = design.T @ (e_w[:, None] * augmented)          # (o+1, 1+dZ)
        z_moment = e_z.T @ (e_w[:, None] * augmented)           # (dZ, 1+dZ)
        partial = moment[:, 1:].T @ gram_inverse @ moment       # (dZ, 1+dZ)
        z_w_z = z_moment[:, 1:] - partial[:, 1:]
        z_w_y = z_moment[:, 0] - partial[:, 0]
        gamma = np.linalg.pinv(z_w_z) @ z_w_y
        combination = np.concatenate(([1.0], -np.ravel(gamma)))
        residual_matrix = np.column_stack(
            [_nearest_neighbour_residuals(e_x, augmented[:, column], matches)
             for column in range(augmented.shape[1])]
        )
        residuals = residual_matrix @ combination

    # V = (G^-1 * meat * G^-1)[nu, nu]. The meat uses the WEIGHTED design RX = R*w, so it is
    # sum_i (w_i R_i)(w_i R_i)' res_i^2 -- w SQUARED, not w. MEASURED: using w^1 instead makes every
    # bandwidth come out ~1.66x too large, because the meat is understated by the mean weight.
    weighted_design = design * e_w[:, None]
    meat = weighted_design.T @ ((residuals**2)[:, None] * weighted_design)
    v_full = gram_inverse @ meat @ gram_inverse
    v_value = float(v_full[derivative, derivative])

    # BConst, transcribed from the Mata:
    #     v      = sum_i w_i R_i * ((x-c)/h_V)^(o+1)
    #     Hp[j]  = h_V^(j-1)
    #     BConst = (diag(Hp) * (G^-1 v))[nu+1]
    # The distance is divided by h_V before being raised, and the h^(j-1) scaling is applied after --
    # both are part of the constant. Using (x-c)^(o+1) without them makes BConst the wrong magnitude.
    normalised = (e_x / h_variance) ** (order + 1)
    moment = design.T @ (e_w * normalised)
    scaled = gram_inverse @ moment
    powers = h_variance ** np.arange(order + 1)
    b_const = float((powers * scaled)[derivative])

    if not np.isfinite(h_bias) or h_bias <= 0.0:
        return float("nan"), float("nan"), float("nan"), rate

    # ---- stage 2: the B fit at h_bias
    weight_b = _kernel_weight(distance / h_bias, kernel)
    inside_b = weight_b > 0.0
    f_x, f_y, f_w = distance[inside_b], y[inside_b], weight_b[inside_b]
    if np.unique(f_x).size < bias_order + 1:
        return float("nan"), float("nan"), float("nan"), rate

    design_b = _vandermonde(f_x, bias_order)
    gram_b = design_b.T @ (f_w[:, None] * design_b)
    try:
        gram_b_inverse = np.linalg.inv(gram_b)
    except np.linalg.LinAlgError:
        gram_b_inverse = np.linalg.pinv(gram_b)
    if covariates is None:
        beta_b = gram_b_inverse @ (design_b.T @ (f_w[:, None] * f_y[:, None]))[:, 0]
        residuals_b = _nearest_neighbour_residuals(f_x, f_y, matches)
        b_curvature = float(beta_b[min(order + 1, bias_order)])
    else:
        # the same s = [1, -gamma] combination used in the V stage
        f_z = covariates[inside_b]
        augmented_b = np.column_stack((f_y, f_z))
        beta_b_matrix = gram_b_inverse @ (design_b.T @ (f_w[:, None] * augmented_b))
        b_curvature = float(
            np.asarray(beta_b_matrix[min(order + 1, bias_order), :]) @ combination
        )
        residual_matrix_b = np.column_stack(
            [_nearest_neighbour_residuals(f_x, augmented_b[:, column], matches)
             for column in range(augmented_b.shape[1])]
        )
        residuals_b = residual_matrix_b @ combination

    regularization = 0.0
    if scale_regul > 0.0:
        weighted_design_b = design_b * f_w[:, None]
        meat_b = weighted_design_b.T @ ((residuals_b**2)[:, None] * weighted_design_b)
        # `[o+2, o+2]` in the Mata, matching the B coefficient's position above.
        position = min(order + 1, bias_order)
        v_b = (gram_b_inverse @ meat_b @ gram_b_inverse)[position, position]
        regularization = 3.0 * b_const**2 * float(v_b)

    # `beta_B[o+2,]` in the Mata: the B-fit coefficient one degree ABOVE the V-fit order, because the
    # bias of an order-o estimator involves the (o+1)-th derivative.
    b_value = (
        math.sqrt(2.0 * (order + 1 - derivative))
        * b_const
        * b_curvature
    )
    v_scaled = (2.0 * derivative + 1.0) * h_variance ** (2.0 * derivative + 1.0) * v_value
    r_value = scale_regul * (2.0 * (order + 1 - derivative)) * regularization
    return v_scaled, b_value, r_value, rate


class RDBWSelectResults:
    """Outcome of ``rdbwselect``: the ten selectors, each with an ``h`` and a ``b`` (Stata ``rdbwselect``).

    Attributes
    ----------
    selector : str
        The selector selected for ``bandwidth``/``bias_bandwidth``. One of {'mserd', 'msetwo', 'msesum', 'msecomb1', 'msecomb2', 'cerrd', 'certwo', 'cersum', 'cercomb1', 'cercomb2'}. Enum source: ``westata.estimators.rdbwselect.ALL_SELECTORS`` (the same ten values as ``rdrobust``).
    h : dict of str to (float, float)
        Estimated bandwidth ``(left, right)`` per selector.
    b : dict of str to (float, float)
        Bias bandwidth ``(left, right)`` per selector.
    cutoff : float
        The cutoff value ``c()``.
    nobs, nobs_left, nobs_right : int
        Total observation count and per-side counts.
    order, bias_order : int
        Estimation order ``p`` and bias order ``q``.
    kernel : str
        Kernel name. Enum source: ``westata.estimators.rdbwselect.KERNEL_ALIASES``.
    fuzzy : bool
        Whether a fuzzy bandwidth was computed.
    covariate_adjusted : bool
        Whether covariates were included in the selector.

    See Also
    --------
    rdbwselect : The selector function producing this result.

    Notes
    -----
    Stata correspondence: ``rdbwselect.ado``; fields mirror its ``e()`` results. Numerical
    consistency: the core selector's ``h`` is measured to 1e-13 against StataNow 19.5 on the
    reference fixture; see :func:`westata.rdbwselect`.

    Examples
    --------
    Pseudocode (not executed)::

        res = rdbwselect(y, x, bwselect="mserd")   # Stata: rdbwselect y x, bwselect(mserd)
        res.bandwidth, res.bias_bandwidth
    """

    def __init__(
        self,
        *,
        selector: str,
        h: dict[str, tuple[float, float]],
        b: dict[str, tuple[float, float]],
        cutoff: float,
        nobs: int,
        nobs_left: int,
        nobs_right: int,
        order: int,
        bias_order: int,
        kernel: str,
        fuzzy: bool,
        covariate_adjusted: bool,
    ) -> None:
        self.selector = selector
        self.h = h
        self.b = b
        self.cutoff = cutoff
        self.nobs = nobs
        self.nobs_left = nobs_left
        self.nobs_right = nobs_right
        self.order = order
        self.bias_order = bias_order
        self.kernel = kernel
        self.fuzzy = fuzzy
        self.covariate_adjusted = covariate_adjusted

    # ---------------------------------------------------------------- the chosen bandwidth
    @property
    def bandwidth(self) -> tuple[float, float]:
        """The ``(left, right)`` bandwidth of the selected method (Stata ``e(h_l)``/``e(h_r)``)."""

        return self.h[self.selector]

    @property
    def bias_bandwidth(self) -> tuple[float, float]:
        """The ``(left, right)`` bias bandwidth of the selected method (Stata ``e(b_l)``/``e(b_r)``)."""

        return self.b[self.selector]

    def __str__(self) -> str:
        design = "covariate-adjusted " if self.covariate_adjusted else ""
        kind = "fuzzy" if self.fuzzy else "sharp"
        lines = [
            f"Bandwidth estimators for {design}{kind} RD local polynomial regression.",
            "",
            f"{'Cutoff c =':>18s}  | {'Left of c':>10s}  {'Right of c':>10s}"
            f"            Number of obs = {self.nobs:>11d}",
            f"{'-'*19}+{'-'*22}            {'Kernel':<14s}= {self.kernel.capitalize()}",
            f"{'Number of obs':>18s}  | {self.nobs_left:>10d}  {self.nobs_right:>10d}",
            f"{'Order est. (p)':>18s}  | {self.order:>10d}  {self.order:>10d}",
            f"{'Order bias (q)':>18s}  | {self.bias_order:>10d}  {self.bias_order:>10d}",
            "",
            "-" * 78,
            f"{'':>19s} | {'BW est. (h)':^28s} | {'BW bias (b)':^28s}",
            f"{'Method':>19s} | {'Left of c':>10s}  {'Right of c':>10s} | "
            f"{'Left of c':>10s}  {'Right of c':>10s}",
            "-" * 19 + "+" + "-" * 30 + "+" + "-" * 29,
        ]
        for name in self.h:
            h_left, h_right = self.h[name]
            b_left, b_right = self.b[name]
            lines.append(
                f"{name:>19s} | {h_left:>10.3f}  {h_right:>10.3f} | "
                f"{b_left:>10.3f}  {b_right:>10.3f}"
            )
        lines.append("-" * 19 + "+" + "-" * 30 + "+" + "-" * 29)
        if self.covariate_adjusted:
            lines.append("Covariate-adjusted estimates.")
        return "\n".join(lines)

    def to_dict(self) -> dict:
        """Every selector's ``h`` and ``b``, keyed ``h_<method>_l`` / ``h_<method>_r`` etc. (Stata ``rdbwselect``)."""

        out: dict[str, float] = {
            "selector": self.selector,
            "cutoff": self.cutoff,
            "nobs": self.nobs,
            "order": self.order,
            "bias_order": self.bias_order,
        }
        for name, (left, right) in self.h.items():
            out[f"h_{name}_l"] = left
            out[f"h_{name}_r"] = right
        for name, (left, right) in self.b.items():
            out[f"b_{name}_l"] = left
            out[f"b_{name}_r"] = right
        return out

    def to_frame(self) -> "pd.DataFrame":
        """One row per selector, with the ``h`` and ``b`` for each side (Stata ``rdbwselect``)."""

        rows = []
        for name in self.h:
            h_left, h_right = self.h[name]
            b_left, b_right = self.b[name]
            rows.append(
                {
                    "method": name,
                    "h_left": h_left,
                    "h_right": h_right,
                    "b_left": b_left,
                    "b_right": b_right,
                }
            )
        return pd.DataFrame(rows)


ALL_SELECTORS = (
    "mserd", "msetwo", "msesum", "msecomb1", "msecomb2",
    "cerrd", "certwo", "cersum", "cercomb1", "cercomb2",
)
