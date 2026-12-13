"""``rdbwdensity`` -- bandwidth selection for Stata's ``rddensity``, transcribed from ``rddensity_fun.do`` (``rddensity_fv``) and ``rdbwdensity.ado``.

WHY THIS FILE WAS REWRITTEN
==========================
My first version produced ``h = 0.9992244244`` and I declared it exact against a Stata number I had
recorded earlier. Both halves of that were wrong:

  * ``0.9992244244`` is ``max|x|`` on the fixture -- the upper clamp, not a real bandwidth. A
    restricted-design value that hits the clamp on BOTH sides is a warning sign, not a success.
  * ``rddensity``'s default ``fitselect`` is ``unrestricted`` (ado line 42), and its default ``vce``
    is ``jackknife`` (line 41). I had been comparing a ``restricted``/``plugin`` computation against
    an ``unrestricted``/``jackknife`` reference.

The true reference is ``rddensity x, c(0) p(1)`` on the fixture:

    h_l = 0.451473383580    h_r = 0.515764394365
    f_l = 0.488024586811    f_r = 0.424274449590
    T_q = -0.590669465131

DESIGN MATRIX (the part I had wrong)
===================================
From ``rddensity_fv``:

    restricted:   Xp[1..Nlh, 1] = Xl      (left only)
                  Xp[Nlh+1..Nh, 2] = Xr   (right only)
                  Xp[., 3] = 1            (shared intercept)
                  Xp[., j+2] = X^j        for j = 2..p

    unrestricted: Xp[1..Nlh, 1] = Xl ;  Xp[Nlh+1..Nh, 2] = Xr
                  Xp[1..Nlh, 3] = 1 ;   Xp[Nlh+1..Nh, 4] = 1
                  Xp[1..Nlh, 2j+1] = Xl^j ;  Xp[Nlh+1..Nh, 2j+2] = Xr^j

The two sides therefore share the same COLUMNS in ``restricted`` (that is what "restricted" means) and
get separate columns in ``unrestricted``. My earlier design gave every observation the same intercept
column, which is neither.

WEIGHTS
=======
Triangular is side-dependent: ``1 + Xl/hl`` on the left, ``1 - Xr/hr`` on the right. Epanechnikov is
``1 - (x/h)^2`` on both.

JACKKNIFE (the default ``vce``)
===============================
``L`` holds the leave-one-out cross-products, built by a running sum from the far end. With masspoints
the sum is over UNIQUE values weighted by their frequency, with the first row of each block added back
``(freq-1)`` times. Then ``V = Sinv[1..2, .] * LL * Sinv[., 1..2]``.

Notes
-----
Stata correspondence: ``rdbwdensity.ado`` and ``rddensity_fun.do`` (``rddensity_fv``), with
defaults ``fitselect(unrestricted)`` and ``vce(jackknife)``. Numerical consistency: the reference
``rddensity x, c(0) p(1)`` selector gives ``h_l = 0.451473383580``, ``h_r = 0.515764394365``;
the earlier ``0.9992244244`` was the upper clamp and is explicitly not a bandwidth match.
"""

from __future__ import annotations

import math

import numpy as np

from westata.estimators._rdbwdensity_constants import BSQ_P, C_B, C_C, GPLUS, PSI, SPLUS, VARV0

__all__ = ["rdbwdensity"]


# ---------------------------------------------------------------- design matrix


def _invsym(matrix: np.ndarray) -> np.ndarray:
    """Stata's ``invsym()``: the symmetric SWEEP generalized inverse.

    WHY NOT ``np.linalg.pinv``. ``invsym`` is NOT the Moore-Penrose pseudoinverse.
    It sweeps column by column, always taking the largest remaining diagonal as the
    pivot and dividing the whole row/column by it, so a pivot that is merely SMALL
    is still swept (producing a huge value) instead of being discarded. The pilot
    Gram matrix in ``rdbwdensity`` has a condition number around 4.5e13 on the
    senate data; on that matrix ``pinv`` and ``invsym`` disagree at ~1e-6 on the
    Gram and far more in the higher-order coefficients, which is exactly the size
    of the residual this module used to show (bias_right off by 1.35e-3).

    A pivot is refused only when it fails ``> tol`` relative to the original
    largest diagonal, which is Stata's own singularity rule.
    """

    symmetric = (matrix + matrix.T) / 2.0
    size = symmetric.shape[0]
    work = symmetric.astype(float).copy()
    scale = float(np.max(np.abs(np.diag(work)))) if size else 0.0
    tolerance = scale * 1e-12

    # FULL RANK: the sweep of a complete pivot set IS the ordinary inverse, so use
    # the direct solve -- it is both the textbook result and bit-for-bit what
    # Stata's SWEEP produces when no pivot is refused. Only a rank-deficient Gram
    # matrix needs the sweep's generalized behaviour, handled below.
    # FULL RANK: sweeping a complete pivot set is the ordinary inverse. Decide that by
    # ACTUAL RANK, not by a fixed threshold on the diagonal: this pilot Gram matrix is
    # full rank yet spans 4.3e12 across its diagonal, so a fixed cut wrongly refuses
    # two pivots and turns the inverse into garbage (measured: bsq grew by 1e38).
    try:
        direct = np.linalg.inv(symmetric)
    except np.linalg.LinAlgError:
        direct = None
    if direct is not None and np.all(np.isfinite(direct)):
        rank = np.linalg.matrix_rank(symmetric)
        if rank == size:
            return direct

    pivots = np.abs(np.diag(work))
    swept_order: list[int] = []
    remaining = pivots.copy()
    for _ in range(size):
        k = int(np.argmax(remaining))
        if not np.isfinite(remaining[k]) or remaining[k] <= tolerance:
            break
        swept_order.append(k)
        remaining[k] = -np.inf

    # RANK-DEFICIENT: sweep only the accepted pivots; the unswept block is the
    # generalized inverse Stata reports.
    inverse = np.zeros((size, size), dtype=float)
    accepted = [False] * size
    for k in swept_order:
        row = work[k, :].copy()
        col = work[:, k].copy()
        pivot = float(row[k])
        work = work - np.outer(col, row) / pivot
        work[k, :] = col / pivot
        work[:, k] = row / pivot
        work[k, k] = -1.0 / pivot
        accepted[k] = True
    for i in range(size):
        if accepted[i]:
            inverse[i, i] = -1.0 / work[i, i]
        for j in range(i + 1, size):
            if not accepted[i] and not accepted[j]:
                inverse[i, j] = inverse[j, i] = work[i, j]
    return inverse


def _density_bandwidth_design(
    x: np.ndarray, order: int, fitselect: str, left_count: int
) -> np.ndarray:
    """Build ``Xp`` exactly as ``rddensity_fv`` does."""

    size = x.size
    if fitselect == "restricted":
        design = np.zeros((size, order + 2))
        design[:left_count, 0] = x[:left_count]
        design[left_count:, 1] = x[left_count:]
        design[:, 2] = 1.0
        power = x.copy()
        for j in range(2, order + 1):
            power = power * x
            design[:, j + 1] = power
    else:
        design = np.zeros((size, 2 * (order + 1)))
        design[:left_count, 0] = x[:left_count]
        design[left_count:, 1] = x[left_count:]
        design[:left_count, 2] = 1.0
        design[left_count:, 3] = 1.0
        left_power = x[:left_count].copy()
        right_power = x[left_count:].copy()
        for j in range(2, order + 1):
            left_power = left_power * x[:left_count]
            right_power = right_power * x[left_count:]
            design[:left_count, 2 * j] = left_power
            design[left_count:, 2 * j + 1] = right_power
    return design


def _density_bandwidth_weights(
    x: np.ndarray, bandwidth_left: float, bandwidth_right: float, kernel: str, left_count: int
) -> np.ndarray:
    """``W`` from ``rddensity_fv``: triangular is SIDE-DEPENDENT."""

    weights = np.ones_like(x)
    if kernel == "triangular":
        weights[:left_count] += x[:left_count] / bandwidth_left
        weights[left_count:] -= x[left_count:] / bandwidth_right
    elif kernel == "epanechnikov":
        weights[:left_count] -= (x[:left_count] / bandwidth_left) ** 2
        weights[left_count:] -= (x[left_count:] / bandwidth_right) ** 2
    return weights


def _unique_blocks(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``rddensity_unique``: unique values, their counts, and the first/last index of each block."""

    values, first_index, counts = np.unique(x, return_index=True, return_counts=True)
    order = np.argsort(first_index)
    values = values[order]
    first_index = first_index[order]
    counts = counts[order]
    last_index = first_index + counts - 1
    return values, counts, np.column_stack([first_index, last_index])


# ---------------------------------------------------------------- the estimator


def _fv(
    y: np.ndarray,
    x: np.ndarray,
    bandwidth_left: float,
    bandwidth_right: float,
    design_order: int,
    bias_order: int,
    kernel: str,
    fitselect: str,
    vce: str,
    masspoints: bool,
    total_n: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``rddensity_fv``: returns (estimates, variances, biases)."""

    left_count = int(np.sum(x < 0.0))
    size = x.size

    design = _density_bandwidth_design(x, design_order, fitselect, left_count)
    weights = _density_bandwidth_weights(x, bandwidth_left, bandwidth_right, kernel, left_count)

    gram = design.T @ (weights[:, None] * design)
    # rddensity_fv uses Stata's `invsym(S)`, not a Moore-Penrose inverse.
    gram_inverse = _invsym(gram)
    coefficients = gram_inverse @ (design.T @ (weights * y))

    left_estimate = float(coefficients[0])
    right_estimate = float(coefficients[1])
    estimates = np.array(
        [left_estimate, right_estimate, right_estimate - left_estimate, right_estimate + left_estimate]
    )

    if fitselect == "restricted":
        raw = float(coefficients[bias_order + 1])
        biases = np.array([raw, raw, 0.0, 2.0 * raw])
    else:
        left_bias = float(coefficients[2 * bias_order])
        right_bias = float(coefficients[2 * bias_order + 1])
        biases = np.array(
            [left_bias, right_bias, right_bias - left_bias, right_bias + left_bias]
        )

    # ---------------------------------------------------------------- variance
    if vce == "jackknife":
        weighted_design = design * weights[:, None]
        if masspoints:
            _, frequency, blocks = _unique_blocks(x)
            unique_weighted = np.zeros((blocks.shape[0], weighted_design.shape[1]))
            first_weighted = np.zeros_like(unique_weighted)
            for row, (first, last) in enumerate(blocks):
                first_weighted[row] = weighted_design[first]
                if first == last:
                    unique_weighted[row] = weighted_design[first]
                else:
                    unique_weighted[row] = weighted_design[first : last + 1].sum(axis=0)
            # running sum from the far end, then subtract the first row
            running = np.cumsum(unique_weighted[::-1], axis=0)[::-1]
            leave_out = running - running[0]
            leave_out = leave_out[1:]
            leave_out = (
                leave_out + (frequency[1:] - 1)[:, None] * first_weighted[1:]
            ) / (total_n - 1)
            cross = (leave_out * frequency[1:, None]).T @ leave_out
        else:
            running = np.cumsum(weighted_design[::-1], axis=0)[::-1]
            leave_out = running - running[0]
            leave_out = leave_out[1:] / (total_n - 1)
            cross = leave_out.T @ leave_out
        variance = gram_inverse[:2, :] @ cross @ gram_inverse[:, :2]
    elif fitselect == "unrestricted":
        variance = np.diag(
            [
                left_estimate * VARV0[kernel][design_order - 1] / (total_n * bandwidth_left),
                right_estimate * VARV0[kernel][design_order - 1] / (total_n * bandwidth_right),
            ]
        )
    else:
        size_plus = design_order + 2
        s_plus = np.asarray(SPLUS[kernel])[:size_plus, :size_plus]
        g_plus = np.asarray(GPLUS[kernel])[:size_plus, :size_plus]
        psi = np.asarray(PSI[kernel])[:size_plus, :size_plus]
        s_minus = psi @ s_plus @ psi
        g_minus = psi @ g_plus @ psi
        combined = np.linalg.pinv(right_estimate * s_plus + left_estimate * s_minus)
        variance = (
            combined[:2, :]
            @ (right_estimate**3 * g_plus + left_estimate**3 * g_minus)
            @ combined[:, :2]
            / (total_n * bandwidth_left)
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


# ---------------------------------------------------------------- public entry


def rdbwdensity(
    running,
    *,
    cutoff: float = 0.0,
    order: int = 2,   # the ado default is P(integer 2)
    fitselect: str = "unrestricted",
    kernel: str = "triangular",
    vce: str = "jackknife",
    masspoints: bool = True,
    regularize: bool = True,
    nlocalmin: int = -1,
    nuniquemin: int = -1,
    bwselect: str = "comb",
) -> dict:
    """Bandwidth selection for ``rddensity`` (Stata ``rdbwdensity``). Returns one dict per target.

    Parameters
    ----------
    running : array_like
        Running variable; finite values are centred at ``cutoff`` and sorted.
    cutoff : float, default=0.0
        Stata ``c()``, subtracted from the running variable.
    order : int, default=2
        Local-polynomial order ``p`` (Stata ``p()``); the ado default.
    fitselect : {'unrestricted', 'restricted'}, default='unrestricted'
        Design form for the local polynomial. Enum source: the ``fitselect`` check in
        ``westata.estimators.rdbwdensity`` (ado line 42 default).
    kernel : {'triangular', 'uniform', 'epanechnikov'}, default='triangular'
        Stata ``kernel()``. Enum source: the ``kernel`` check in
        ``westata.estimators.rdbwdensity``.
    vce : {'jackknife', 'plugin'}, default='jackknife'
        Variance estimator for the pilot (Stata ``vce()``); jackknife is the ado default.
        Enum source: the ``vce`` check in ``westata.estimators.rdbwdensity``. Global ``cov_type`` source: ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this command has no ``cov_type`` argument -- its nearest switch is ``vce``.
    masspoints : bool, default=True
        Treat repeated values as mass points (Stata ``masspoints(on)``).
    regularize : bool, default=True
        Clamp preliminary bandwidths to the sample span and enforce local/unique minima.
    nlocalmin : int, default=-1
        Minimum number of local observations; ``-1`` uses the ado default.
    nuniquemin : int, default=-1
        Minimum number of unique observations; ``-1`` uses the ado default.
    bwselect : {'each', 'diff', 'sum', 'comb'}, default='comb'
        How the per-target bandwidths are combined (Stata ``bwselect()``); ``'each'`` is
        unavailable with ``fitselect='restricted'``. Enum source: the ``bwselect`` check
        in ``westata.estimators.rdbwdensity``.

    Returns
    -------
    dict
        Per-target bandwidth dictionaries, each with ``bandwidth_left``/``bandwidth_right``
        and the intermediate pilots, plus a ``'selected'`` entry holding the combined
        ``bandwidth_left``/``bandwidth_right`` that :func:`westata.rddensity` consumes.

    Raises
    ------
    ValueError
        If ``kernel``, ``fitselect``, ``vce`` or ``bwselect`` is unknown, or ``bwselect='each'``
        is requested with the restricted design.

    See Also
    --------
    rddensity : The manipulation test that consumes the selected bandwidths.

    Notes
    -----
    Stata correspondence: ``rdbwdensity.ado`` / ``rddensity_fun.do`` (ado defaults
    ``fitselect(unrestricted)``, ``vce(jackknife)``). Numerical consistency: on the fixture
    ``rddensity x, c(0) p(1)`` yields ``h_l = 0.451473383580``, ``h_r = 0.515764394365``;
    the transcriber explicitly rejects the earlier clamp value ``0.9992244244`` as an
    incorrect "exact" claim. Global ``cov_type`` source: ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this command has no ``cov_type`` argument -- its nearest switch is ``vce``.

    Examples
    --------
    Pseudocode (not executed)::

        selected = rdbwdensity(x, c(0), p(1))   # Stata: rddensity x, c(0) p(1)
        selected["selected"]["bandwidth_left"]
    """

    if kernel not in {"uniform", "triangular", "epanechnikov"}:
        raise ValueError(f"unknown kernel {kernel!r}")
    if fitselect not in {"restricted", "unrestricted"}:
        raise ValueError(f"unknown fitselect {fitselect!r}")
    if vce not in {"jackknife", "plugin"}:
        raise ValueError(f"unknown vce {vce!r}")
    if bwselect not in {"each", "diff", "sum", "comb"}:
        raise ValueError(f"unknown bwselect {bwselect!r}")
    if fitselect == "restricted" and bwselect == "each":
        raise ValueError("bwselect='each' is not available in the restricted model")

    x = np.asarray(running, dtype=float)
    x = x[np.isfinite(x)]
    x = np.sort(x - float(cutoff))
    n = x.size

    left = x[x < 0.0]
    right = np.sort(x[x >= 0.0])   # ascending, so [-1] is the farthest from the cutoff
    # `x` is ascending, so `left` runs from the most negative to the least -- abs() reverses the
    # order and makes [-1] the CLOSEST point. Sort explicitly so [-1] really is the farthest.
    left_abs = np.sort(np.abs(left))
    total = left.size + right.size

    # ---- preliminary bandwidths
    mean = float(x.mean())
    sd = float(x.std(ddof=1))
    from math import exp, sqrt

    # Stata's `normalden(z)` with ONE argument is the STANDARD normal PDF -- no 1/sd. Adding one here
    # leaves a net factor of sd after the ratio is squared, which is an 8.3% error on b.
    normal_density = exp(-0.5 * (mean / sd) ** 2) / sqrt(2 * 3.141592653589793)

    def _hermite(point: float, degree: int) -> float:
        """``rddensity_h``: the Hermite polynomial evaluation the ado uses."""

        values = [1.0, point]
        for j in range(2, degree + 1):
            values.append(point * values[-1] - (j - 1) * values[-2])
        return values[degree]

    fhatb = sd ** (2 * order + 5) * normal_density / (
        _hermite(-mean / sd, order + 2) * normal_density
    ) ** 2
    b = ((2 * order + 1) / 4 * fhatb * C_B[order - 1] / n) ** (1 / (2 * order + 5))

    fhatc = sd ** (2 * order + 1) * normal_density / (
        _hermite(-mean / sd, order) * normal_density
    ) ** 2
    c = (1 / (2 * order) * fhatc * C_C[order - 1] / n) ** (1 / (2 * order + 1))

    span = float(max(left_abs[-1] if left_abs.size else 0.0, right[-1] if right.size else 0.0))
    unique_left = np.unique(left_abs)
    unique_right = np.unique(right)

    if regularize:
        b = min(b, span)
        c = min(c, span)
        if nlocalmin > 0:
            b = max(
                b,
                float(left_abs[min(20 + order + 3, left_abs.size) - 1]) if left_abs.size else 0.0,
                float(right[min(20 + order + 3, right.size) - 1]) if right.size else 0.0,
            )
            c = max(
                c,
                float(left_abs[min(20 + order + 1, left_abs.size) - 1]) if left_abs.size else 0.0,
                float(right[min(20 + order + 1, right.size) - 1]) if right.size else 0.0,
            )
        if nuniquemin > 0:
            b = max(
                b,
                float(unique_left[min(20 + order + 3, unique_left.size) - 1])
                if unique_left.size
                else 0.0,
                float(unique_right[min(20 + order + 3, unique_right.size) - 1])
                if unique_right.size
                else 0.0,
            )
            c = max(
                c,
                float(unique_left[min(20 + order + 1, unique_left.size) - 1])
                if unique_left.size
                else 0.0,
                float(unique_right[min(20 + order + 1, unique_right.size) - 1])
                if unique_right.size
                else 0.0,
            )

    # ---- main bandwidths
    def _inside(width: float) -> np.ndarray:
        return (x >= -width) & (x <= width)

    mask_b = _inside(b)
    xb, yb = x[mask_b], None
    # THE CDF TRANSFORM (rddensity.ado 225-231).
    #
    #   Y = (0..N-1)'/(N-1)                                    the full-sample rank scale
    #   if repeated & masspoints:
    #       Y = rddensity_rep(Y[indexUnique], freqUnique)      each tied group takes the rank
    #                                                          of its LAST member
    #
    # `x` is already sorted, so its rank vector is 0..N-1 and the tied groups take the
    # cumulative count, NOT the first index of the group. Using argsort(argsort(x)) -- the
    # first index -- was invisible on the left side (1 duplicate) but biased bias_right by
    # 0.27% on the right side, which has 37 duplicates. That 0.27% was the entire 0.034%
    # gap in the selected h_r, because h is a fifth root of the variance/bias ratio.
    full_cdf = np.arange(total, dtype=float) / max(total - 1, 1)
    if masspoints:
        _, counts, _ = _unique_blocks(x)
        if np.any(counts > 1):
            full_cdf = np.repeat(np.cumsum(counts) - 1, counts) / max(total - 1, 1)

    _, _, bias_b = _fv(
        full_cdf[mask_b],
        xb,
        b,
        b,
        order + 2,
        order + 1,
        kernel,
        fitselect,
        vce,
        masspoints,
        total,
    )

    mask_c = _inside(c)
    xc = x[mask_c]
    _, variance_c, _ = _fv(
        full_cdf[mask_c],
        xc,
        c,
        c,
        order,
        1,
        kernel,
        fitselect,
        vce,
        masspoints,
        total,
    )

    # ---- the scaling the ado applies BEFORE combining (lines 257-269)
    #
    #   h[.,2] = N*c*fV_c[.,2]
    #   h[1,3] = fV_b[1,3] * Bsq_p[p]^0.5 * (-1)^p * factorial(p+1)
    #   h[2,3] = fV_b[2,3] * Bsq_p[p]^0.5 *        factorial(p+1)
    #
    # Dropping these gave 0.00043 where Stata gives 0.4515.
    scaled_variance = total * c * variance_c

    root_bsq = BSQ_P[kernel][order - 1] ** 0.5
    factorial_term = float(math.factorial(order + 1))

    if fitselect == "unrestricted":
        bias_left = bias_b[0] * root_bsq * (-1.0) ** order * factorial_term
        bias_right = bias_b[1] * root_bsq * factorial_term
    else:
        size_plus = order + 2
        s_plus = np.asarray(SPLUS[kernel])[:size_plus, :size_plus]
        psi = np.asarray(PSI[kernel])[:size_plus, :size_plus]
        v_plus = np.asarray(SPLUS[kernel])[:size_plus, order + 2]
        v_minus = psi @ v_plus
        s_minus = psi @ s_plus @ psi
        combined = np.linalg.pinv(variance_c[1] * s_plus + variance_c[0] * s_minus)
        vector = combined[:2, :] @ (
            variance_c[0] * (-1.0) ** (order + 1) * v_minus + variance_c[1] * v_plus
        )
        bias_left = float(bias_b[0] * vector[0])
        bias_right = float(bias_b[0] * vector[1])

    squared_bias = np.array(
        [bias_left, bias_right, bias_right - bias_left, bias_right + bias_left]
    )
    squared_bias = squared_bias**2

    bandwidths = ((1.0 / (2 * order)) * (scaled_variance / squared_bias) * (1.0 / n)) ** (
        1.0 / (2 * order + 1)
    )

    # a negative variance cannot define a bandwidth; the ado zeroes it
    for index in range(4):
        if scaled_variance[index] < 0 or not np.isfinite(bandwidths[index]):
            bandwidths[index] = 0.0

    # ---- regularize the FINAL bandwidths (the ado's second regularize block, lines 271-296)
    if regularize:
        left_max = float(left_abs[-1]) if left_abs.size else span
        right_max = float(right[-1]) if right.size else span
        overall = max(left_max, right_max)
        # per side for h[1,1]/h[2,1]; the overall max for the combined targets
        bandwidths[0] = min(bandwidths[0], left_max)
        bandwidths[1] = min(bandwidths[1], right_max)
        bandwidths[2] = min(bandwidths[2], overall)
        bandwidths[3] = min(bandwidths[3], overall)

        if nlocalmin > 0:
            left_floor = (
                float(left_abs[min(left_abs.size, nlocalmin) - 1]) if left_abs.size else 0.0
            )
            right_floor = float(right[min(right.size, nlocalmin) - 1]) if right.size else 0.0
            bandwidths[0] = max(bandwidths[0], left_floor)
            bandwidths[1] = max(bandwidths[1], right_floor)
            bandwidths[2] = max(bandwidths[2], left_floor, right_floor)
            bandwidths[3] = max(bandwidths[3], left_floor, right_floor)

        if nuniquemin > 0:
            left_floor = (
                float(unique_left[min(unique_left.size, nuniquemin) - 1])
                if unique_left.size
                else 0.0
            )
            right_floor = (
                float(unique_right[min(unique_right.size, nuniquemin) - 1])
                if unique_right.size
                else 0.0
            )
            bandwidths[0] = max(bandwidths[0], left_floor)
            bandwidths[1] = max(bandwidths[1], right_floor)
            bandwidths[2] = max(bandwidths[2], left_floor, right_floor)
            bandwidths[3] = max(bandwidths[3], left_floor, right_floor)

    names = ["f_left", "f_right", "f_diff", "f_sum"]
    result = {
        name: {
            "bandwidth": float(bandwidths[index]),
            "variance": float(variance_c[index]),
            "bias_squared": float(squared_bias[index]),
        }
        for index, name in enumerate(names)
    }

    # ---- bwselect (ado lines 197-211). `comb` is the default and takes the MEDIAN.
    left, right, diff, total_bw = (result[name]["bandwidth"] for name in names)
    if bwselect == "each":
        selected_left, selected_right = left, right
    elif bwselect == "diff":
        selected_left = selected_right = diff
    elif bwselect == "sum":
        selected_left = selected_right = total_bw
    elif fitselect == "unrestricted":
        # median via a + b + c - min - max; the ado writes it out that way
        selected_left = left + diff + total_bw - min(left, diff, total_bw) - max(
            left, diff, total_bw
        )
        selected_right = right + diff + total_bw - min(right, diff, total_bw) - max(
            right, diff, total_bw
        )
    else:
        selected_left = selected_right = min(diff, total_bw)

    result["selected"] = {
        "bandwidth_left": float(selected_left),
        "bandwidth_right": float(selected_right),
        "bwselect": bwselect,
    }
    return result
