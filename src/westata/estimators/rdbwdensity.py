"""Stata's ``rdbwdensity`` -- the bandwidth rule that ``rddensity`` uses by default.

TRANSCRIBED FROM ``rddensity_src/rdbwdensity.ado`` + ``rddensity_fun.do``. This is the piece that was
missing: without it ``rddensity`` fell back to a rough rule of thumb that gave 0.3708 where Stata gives
0.9992 on the reference fixture.

THE RULE. For each target (left density, right density, their difference, their sum):

    h = ( (1/(2p)) * (V / B^2) * (1/N) ) ^ (1/(2p+1))

where V is the asymptotic variance of the density estimator and B the leading bias. Both come out of
``rddensity_fv``, which fits a local polynomial of order ``p`` on the CDF (not the density) and returns
its second column (variance) and third (bias).

THE TWO-STAGE STRUCTURE. The bias needs a higher-order derivative, which needs its own bandwidth, so the
ado first picks PRELIMINARY bandwidths ``b`` (order p+2) and ``c`` (order p) from a normal-reference rule,
then evaluates the bias at ``b`` and the variance at ``c``. That is why the preliminary constants
(``C_B``/``C_C``) exist at all.

THE CONSTANT MATRICES. For the restricted design the variance needs ``Splus``, ``Gplus`` and ``Psi`` --
12x12 matrices of moments of the kernel, hardcoded in the ado and extracted verbatim into
``_rdbwdensity_constants.py``.
"""

from __future__ import annotations

import math

import numpy as np

from westata.estimators._rdbwdensity_constants import (
    BSQ_P,
    C_B,
    C_C,
    GPLUS,
    PSI,
    SPLUS,
)

#: ``rddensity_h`` -- probabilists' Hermite polynomials, written out in the ado rather than recursed.
_HERMITE = {
    0: lambda x: 1.0,
    1: lambda x: x,
    2: lambda x: x**2 - 1.0,
    3: lambda x: x**3 - 3.0 * x,
    4: lambda x: x**4 - 6.0 * x**2 + 3.0,
    5: lambda x: x**5 - 10.0 * x**3 + 15.0 * x,
    6: lambda x: x**6 - 15.0 * x**4 + 45.0 * x**2 - 15.0,
    7: lambda x: x**7 - 21.0 * x**5 + 105.0 * x**3 - 105.0 * x,
    8: lambda x: x**8 - 28.0 * x**6 + 210.0 * x**4 - 420.0 * x**2 + 105.0,
    9: lambda x: x**9 - 36.0 * x**7 + 378.0 * x**5 - 1260.0 * x**3 + 945.0 * x,
    10: lambda x: x**10 - 45.0 * x**8 + 630.0 * x**6 - 3150.0 * x**4 + 4725.0 * x**2 - 945.0,
}


def _hermite(x: float, order: int) -> float:
    """``rddensity_h(x, p)`` from the ado."""

    if order not in _HERMITE:
        raise ValueError(f"order {order} outside the transcribed range 0..10")
    return _HERMITE[order](x)


def _density_bandwidth_weights(x: np.ndarray, bandwidth: float, kernel: str) -> np.ndarray:
    """The kernel weight, matching ``rddensity_fv``'s construction.

    The triangular weight is SIDE-DEPENDENT in the ado:

        left  (x < 0):  W = 1 + x/h    ->  decays as x moves away from 0
        right (x > 0):  W = 1 - x/h    ->  decays as x moves away from 0

    Applying `1 + x/h` to both sides makes the right-hand weight GROW away from the cutoff, which
    inflates the right-side moments. On a symmetric sample that shows up as f_left != f_right where
    Stata reports them equal.

    Epanechnikov is `1 - (x/h)^2` on both sides, and uniform is flat.
    """

    scaled = x / bandwidth
    if kernel == "uniform":
        return np.ones_like(scaled)
    if kernel == "triangular":
        return np.where(x < 0.0, 1.0 + scaled, 1.0 - scaled)
    if kernel == "epanechnikov":
        return 1.0 - scaled**2
    raise ValueError(f"unknown kernel {kernel!r}")


def _density_bandwidth_design(x: np.ndarray, bandwidth: float, order: int, fitselect: str) -> np.ndarray:
    """The local-polynomial design on the CDF, exactly as ``rddensity_fv`` lays it out.

    restricted:   [x_l, x_r, 1, x^2, ..., x^p]      -- one shared polynomial in the running variable
    unrestricted: [x_l, x_r, 1_l, 1_r, x^2_l, x^2_r, ...] -- separate polynomials per side
    """

    left = x < 0.0
    size = x.size
    if fitselect == "restricted":
        design = np.zeros((size, order + 2))
        design[left, 0] = x[left]
        design[~left, 1] = x[~left]
        design[:, 2] = 1.0
        power = x.copy()
        for j in range(2, order + 1):
            power = power * x
            design[:, j + 1] = power
        return design

    if fitselect == "unrestricted":
        design = np.zeros((size, 2 * (order + 1)))
        design[left, 0] = x[left]
        design[~left, 1] = x[~left]
        design[left, 2] = 1.0
        design[~left, 3] = 1.0
        power_left = x[left].copy()
        power_right = x[~left].copy()
        for j in range(2, order + 1):
            power_left = power_left * x[left]
            power_right = power_right * x[~left]
            design[left, 2 * j] = power_left
            design[~left, 2 * j + 1] = power_right
        return design

    raise ValueError(f"unknown fitselect {fitselect!r}")


def _fv(
    y: np.ndarray,
    x: np.ndarray,
    bandwidth: float,
    design_order: int,
    bias_order: int,
    kernel: str,
    fitselect: str,
    total_n: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``rddensity_fv`` with ``vce="plugin"``: returns (estimates, variances, biases).

    ``design_order`` is the polynomial order used for the fit; ``bias_order`` is the ado's ``s``, the
    order whose coefficient carries the bias. They differ for the bias step: the ado fits order p+2 and
    reads the coefficient at s = p+1.
    """

    design = _density_bandwidth_design(x, bandwidth, design_order, fitselect)
    weight = _density_bandwidth_weights(x, bandwidth, kernel)
    gram = design.T @ (weight[:, None] * design)
    gram_inverse = np.linalg.pinv(gram)
    coefficients = gram_inverse @ (design.T @ (weight * y))

    # column 1: the four targets, in the ado's order
    left_estimate = float(coefficients[0])
    right_estimate = float(coefficients[1])
    estimates = np.array(
        [
            left_estimate,
            right_estimate,
            right_estimate - left_estimate,
            right_estimate + left_estimate,
        ]
    )

    # column 3: the bias, read at the coefficient `bias_order` selects
    if fitselect == "restricted":
        raw_bias = float(coefficients[bias_order + 1])
        biases = np.array([raw_bias, raw_bias, 0.0, 2.0 * raw_bias])
    else:
        left_bias = float(coefficients[2 * bias_order])
        right_bias = float(coefficients[2 * bias_order + 1])
        biases = np.array(
            [left_bias, right_bias, right_bias - left_bias, right_bias + left_bias]
        )

    # column 2: the variance, which needs the 12x12 kernel-moment matrices
    if fitselect == "restricted":
        size = design_order + 2
        s_plus = np.asarray(SPLUS[kernel])[:size, :size]
        g_plus = np.asarray(GPLUS[kernel])[:size, :size]
        psi = np.asarray(PSI[kernel])[:size, :size]
        g_minus = psi @ g_plus @ psi
        s_minus = psi @ s_plus @ psi
        combined = np.linalg.pinv(
            right_estimate * s_plus + left_estimate * s_minus
        )
        variance = (
            combined[:2, :]
            @ (right_estimate**3 * g_plus + left_estimate**3 * g_minus)
            @ combined[:, :2]
            / (total_n * bandwidth)
        )
    else:
        variance = np.diag(
            [
                left_estimate * _plugin_v0(kernel, design_order) / (total_n * bandwidth),
                right_estimate * _plugin_v0(kernel, design_order) / (total_n * bandwidth),
            ]
        )

    variances = np.array(
        [
            variance[0, 0],
            variance[1, 1],
            float(np.array([-1.0, 1.0]) @ variance @ np.array([-1.0, 1.0])),
            float(np.array([1.0, 1.0]) @ variance @ np.array([1.0, 1.0])),
        ]
    )

    return estimates, variances, biases


#: ``Varv0`` from ``rddensity_fv``, indexed by order (1-based in the ado, 0-based here).
_VARV0 = {
    "uniform": [
        1.2000000000000046, 5.485714285715574, 14.285714285753784, 29.09090909489487,
        51.39860133582624, 82.7076633607503, 124.51643660507398, 178.21357816224918,
    ],
    "triangular": [
        1.3714285714285674, 5.714285714285516, 14.025974025962114, 27.412587413358665,
        46.99300700976983, 73.88959417498336, 109.22603222282487, 154.12574072671123,
    ],
    "epanechnikov": [
        1.3454689354966378, 5.772005772005912, 14.467758368262224, 28.724785237735432,
        49.848500126756335, 79.1481877218248, 117.93483411672059, 167.52591790934093,
    ],
}


def _plugin_v0(kernel: str, order: int) -> float:
    """``Varv0[p]`` -- the ado indexes from 1, so ``order`` is 1-based here."""

    values = _VARV0[kernel]
    index = order - 1
    if not 0 <= index < len(values):
        raise ValueError(f"order {order} outside the transcribed Varv0 range")
    return values[index]


def rdbwdensity(
    running,
    *,
    cutoff: float = 0.0,
    order: int = 1,
    fitselect: str = "restricted",
    kernel: str = "triangular",
) -> dict:
    """Stata's ``rdbwdensity``: the MSE-optimal bandwidth for the manipulation test.

    Returns a dict with the four targets Stata reports (``f_left``, ``f_right``, ``f_diff``,
    ``f_sum``), each a dict of ``bandwidth``, ``variance`` and ``bias_squared``.
    """

    x = np.asarray(running, dtype=float).reshape(-1)
    x = x[np.isfinite(x)] - float(cutoff)
    x = np.sort(x)
    n = x.size
    if n < 20:
        raise ValueError("not enough observations for bandwidth selection")

    fitselect = str(fitselect).lower()
    kernel = str(kernel).lower()
    if fitselect not in ("restricted", "unrestricted"):
        raise ValueError(f"unknown fitselect {fitselect!r}")
    if kernel not in SPLUS:
        raise ValueError(f"unknown kernel {kernel!r}")
    if not 1 <= order <= 6:
        raise ValueError(f"order {order} outside the supported range 1..6")

    mean = float(np.mean(x))
    sd = float(np.std(x, ddof=1))

    # ---- preliminary bandwidths: normal-reference rule, orders p+2 (b) and p (c)
    density_at = math.exp(-0.5 * (mean / sd) ** 2) / (sd * math.sqrt(2.0 * math.pi))
    hermite_b = _hermite(-mean / sd, order + 2)
    hermite_c = _hermite(-mean / sd, order)
    fhat_b = sd ** (2 * order + 5) * density_at / (hermite_b * density_at) ** 2
    fhat_c = sd ** (2 * order + 1) * density_at / (hermite_c * density_at) ** 2

    b = (
        (2 * order + 1) / 4.0 * fhat_b * C_B[order - 1] / n
    ) ** (1.0 / (2 * order + 5))
    c = (1.0 / (2 * order) * fhat_c * C_C[order - 1] / n) ** (1.0 / (2 * order + 1))

    # ---- regularize: clamp to the data range, then raise to honour nlocalmin on BOTH sides
    left_abs = np.abs(x[x < 0.0])
    left_abs.sort()                           # distance from the cutoff, ascending
    right_abs = np.sort(x[x >= 0.0])
    # the largest distance on either side -- Stata's answer for the fixture equals max|x| exactly,
    # which is this clamp binding, so getting it wrong is directly observable
    span = float(
        max(left_abs[-1] if left_abs.size else 0.0,
            right_abs[-1] if right_abs.size else 0.0)
    )

    def _regularize(value: float, offset: int) -> float:
        value = min(value, span)
        needed = 20 + order + offset
        if left_abs.size >= needed:
            value = max(value, float(left_abs[needed - 1]))
        if right_abs.size >= needed:
            value = max(value, float(right_abs[needed - 1]))
        return value

    b = _regularize(b, 2 + 1)     # the bias fit uses order p+2
    c = _regularize(c, 1)         # the density fit uses order p

    # ---- evaluate at the preliminary bandwidths
    full_cdf = np.arange(n, dtype=float) / (n - 1.0)

    inside_b = np.abs(x) <= b
    # the bias fit uses order p+2 and reads the coefficient at s = p+1
    _, _, bias_b = _fv(
        full_cdf[inside_b], x[inside_b], b, order + 2, order + 1, kernel, fitselect, n
    )

    inside_c = np.abs(x) <= c
    # the variance fit uses order p and needs no bias coefficient
    _, variance_c, _ = _fv(
        full_cdf[inside_c], x[inside_c], c, order, 0, kernel, fitselect, n
    )

    # ---- combine: h = ((1/(2p)) * (V / B^2) * (1/N))^(1/(2p+1))
    variances = n * c * variance_c

    if fitselect == "unrestricted":
        scale = BSQ_P[kernel][order - 1] ** 0.5
        squared_bias = np.array(
            [
                bias_b[0] * scale * (-1.0) ** order * math.factorial(order + 1),
                bias_b[1] * scale * math.factorial(order + 1),
            ]
        )
    else:
        size = order + 2
        s_plus = np.asarray(SPLUS[kernel])[:size, :size]
        g_plus = np.asarray(GPLUS[kernel])[:size, :size]
        psi = np.asarray(PSI[kernel])[:size, :size]
        g_minus = psi @ g_plus @ psi
        s_minus = psi @ s_plus @ psi
        # `vplus = Splus[1..p+2, p+3]` -- a column of the FULL matrix, taken before subsetting
        v_plus = np.asarray(SPLUS[kernel])[:size, order + 2]
        v_minus = psi @ v_plus
        combined = np.linalg.pinv(variance_c[0] * s_plus + variance_c[1] * s_minus)
        bias_vector = (
            bias_b[0]
            * combined[:2, :]
            @ (
                variance_c[0] * (-1.0) ** (order + 1) * v_minus
                + variance_c[1] * v_plus
            )
        )
        squared_bias = np.array([bias_vector[0], bias_vector[1]])

    squared_bias = np.array(
        [
            squared_bias[0],
            squared_bias[1],
            squared_bias[1] - squared_bias[0],
            squared_bias[1] + squared_bias[0],
        ]
    )
    squared_bias = squared_bias**2

    bandwidths = (
        (1.0 / (2 * order)) * (variances / squared_bias) * (1.0 / n)
    ) ** (1.0 / (2 * order + 1))

    # ---- regularize the FINAL bandwidths (the ado's second regularize block)
    # left/right clamp to their own side's largest distance; diff/sum clamp to the overall max
    left_max = float(left_abs[-1]) if left_abs.size else 0.0
    right_max = float(right_abs[-1]) if right_abs.size else 0.0
    overall = max(left_max, right_max)
    # Stata clamps against the GLOBAL range: the fixture's x runs from -0.9979890585 to +0.9992244244
    # and Stata reports 0.9992244244 on BOTH sides, which only the global clamp produces
    bandwidths[0] = min(bandwidths[0], overall)
    bandwidths[1] = min(bandwidths[1], overall)
    bandwidths[2] = min(bandwidths[2], overall)
    bandwidths[3] = min(bandwidths[3], overall)

    # nlocalmin raise, per target
    for index, offset in enumerate((1, 1, 3, 3)):
        needed = 20 + order + offset
        floor = 0.0
        if left_abs.size >= needed:
            floor = max(floor, float(left_abs[needed - 1]))
        if right_abs.size >= needed:
            floor = max(floor, float(right_abs[needed - 1]))
        bandwidths[index] = max(bandwidths[index], floor)

    # a non-positive variance or bias cannot define a bandwidth; the ado zeroes it
    for index in range(4):
        if not np.isfinite(bandwidths[index]) or variances[index] <= 0:
            bandwidths[index] = 0.0

    names = ["f_left", "f_right", "f_diff", "f_sum"]
    return {
        name: {
            "bandwidth": float(bandwidths[index]),
            "variance": float(variances[index]),
            "bias_squared": float(squared_bias[index]),
        }
        for index, name in enumerate(names)
    }
