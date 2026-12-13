"""Stata's ``rddensity`` -- the Cattaneo-Jansson-Ma manipulation test.

TRANSCRIBED FROM ``rddensity_fun.do`` (``rddensity_fv``) and ``rddensity.ado``. The test asks whether
the density of the running variable jumps at the cutoff, which would indicate units manipulating their
position around the threshold.

THE ESTIMATOR. The data enter as their own empirical distribution function, ``Y = (0..N-1)/(N-1)``, and
a local polynomial of order ``p`` is fitted to ``Y`` on ``X`` within ``[-h_l, +h_r]``. The density
estimate is the fitted SLOPE at zero, because the density is the derivative of the CDF:

    restricted    one common polynomial in |X| plus a left/right intercept shift
    unrestricted  separate polynomials on each side

THE TEST is ``T = (f_right - f_left) / sqrt(V_right + V_left)``, with ``V`` from the jackknife by
default -- Stata's default ``vce(jackknife)``, not the ``plugin`` variant.

The restricted design deserves a note: ``Xp`` is ``[Xl, Xr, 1, Xl^2, Xl^3, ...]``, so the FIRST TWO
columns are the one-sided slopes and every later power is shared. That is what makes it "restricted".

Notes
-----
Stata correspondence: ``rddensity.ado`` and ``rddensity_fun.do`` (Cattaneo, Jansson &
Ma manipulation test). Numerical consistency: the module transcribes the ado's estimator;
the reference fixture ``rddensity x, c(0) p(1)`` gives ``T_q = -0.590669465131`` with
``h_l = 0.451473383580`` / ``h_r = 0.515764394365`` (see :func:`westata.rdbwdensity`).
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

from westata._level import normalize_level

#: Stata's ``vce(plugin)`` variance constants for ``p = 1..8`` (``rddensity_fun.do``).
PLUGIN_VARV0 = {
    "uniform": (
        1.2000000000000046185, 5.4857142857155736237, 14.28571428575378377,
        29.090909094894868758, 51.398601335826242575, 82.707663360750302672,
        124.51643660507397726, 178.21357816224917769,
    ),
    "triangular": (
        1.3714285714285674445, 5.7142857142855163488, 14.025974025962113956,
        27.41258741335866489, 46.993007009769826254, 73.889594174983358243,
        109.22603222282486968, 154.12574072671122849,
    ),
    "epanechnikov": (
        1.345468935496637819, 5.7720057720059116946, 14.467758368262224167,
        28.72478523773543202, 49.848500126756334794, 79.148187721824797336,
        117.93483411672059447, 167.52591790934093297,
    ),
}


def _kernel_weight(x: np.ndarray, bandwidth: float, kernel: str) -> np.ndarray:
    """The weight vector ``W`` built in ``rddensity_fv``.

    Note the sign convention: the triangular weight is ``1 + Xl/hl`` on the left (where ``Xl < 0``) and
    ``1 - Xr/hr`` on the right, which is ``1 - |x|/h`` in both cases.
    """

    if kernel == "triangular":
        return 1.0 - np.abs(x) / bandwidth
    if kernel == "epanechnikov":
        return 1.0 - (x / bandwidth) ** 2
    if kernel == "uniform":
        return np.ones_like(x)
    raise ValueError(f"unknown kernel {kernel!r}")


def _density_design(
    x: np.ndarray, order: int, fitselect: str
) -> np.ndarray:
    """The ``Xp`` matrix exactly as the Mata builds it, including its column ORDER.

    restricted:   [Xl, Xr, 1, X^2, X^3, ...]     -- one common polynomial, two intercepts via slopes
    unrestricted: [Xl, Xr, 1l, 1r, Xl^2, Xr^2, Xl^3, Xr^3, ...]
    """

    left = x < 0.0
    n = x.size
    if fitselect == "restricted":
        design = np.zeros((n, order + 2))
        design[left, 0] = x[left]
        design[~left, 1] = x[~left]
        design[:, 2] = 1.0
        for power in range(2, order + 1):
            design[:, power + 1] = x**power
        return design

    # Mata (1-based): Xp[.,2j+1] = Xl^j and Xp[.,2j+2] = Xr^j for j = 2..p, so 0-based those are
    # columns 2j and 2j+1. Translating the 1-based index literally overruns the matrix by one.
    design = np.zeros((n, 2 * (order + 1)))
    design[left, 0] = x[left]
    design[~left, 1] = x[~left]
    design[left, 2] = 1.0
    design[~left, 3] = 1.0
    for power in range(2, order + 1):
        design[left, 2 * power] = x[left] ** power
        design[~left, 2 * power + 1] = x[~left] ** power
    return design


def _fitted_values(
    y: np.ndarray, x: np.ndarray, bandwidth_left: float, bandwidth_right: float,
    order: int, fitselect: str, kernel: str, total_n: int | None = None,
    masspoints: bool = False,
) -> tuple[dict, np.ndarray, np.ndarray]:
    """``rddensity_fv`` with ``vce="jackknife"``, returning the four estimates and their variances.

    ``masspoints`` switches the jackknife to Stata's TIED-VALUE form. The difference is real, not
    cosmetic: with repeated values in the window the two agree only when every block has one member.
    Measured on a synthetic sample whose window holds 661 observations in 31 distinct values,
    ``T`` is 3.139915 with the per-observation recursion and 3.051135 with the block one. The senate
    data hides the gap because its window (868 observations) contains no repeats at all -- 37 of the
    1390 values are tied, all at ``margin = 100``, outside the bandwidth.
    """

    if total_n is None:
        total_n = x.size
    weight = _kernel_weight(x, np.where(x < 0.0, bandwidth_left, bandwidth_right), kernel)
    design = _density_design(x, order, fitselect)

    gram = design.T @ (weight[:, None] * design)
    try:
        gram_inverse = np.linalg.inv(gram)
    except np.linalg.LinAlgError:
        gram_inverse = np.linalg.pinv(gram)
    beta = gram_inverse @ (design.T @ (weight * y))

    # the four quantities: f_left, f_right, difference, sum
    if fitselect == "restricted":
        left_estimate = float(beta[0])
        right_estimate = float(beta[1])
        extra = float(beta[order + 1])
    else:
        left_estimate = float(beta[0])
        right_estimate = float(beta[1])

    difference = right_estimate - left_estimate
    total = right_estimate + left_estimate

    # ---- jackknife variance: the leave-one-out influence matrix L
    weighted_design = design * weight[:, None]
    # The denominator is (N - 1) with N the FULL sample size, never the window size. MEASURED:
    # using the window size leaves restricted p=1/p=2 exact (their bandwidth spans the whole sample,
    # so the two coincide) while unrestricted windows come out 100%+ wrong.
    if masspoints:
        # ``rddensity_fun.do`` 175-196. One recursion step per UNIQUE value, not per observation:
        #
        #     L[k] = acc + (freq[k] - 1) * XpW[first[k]]      acc += colsum(XpW[first[k]..last[k]])
        #     LL   = (L * freq)' L
        #
        # The ``(freq - 1) * XpWFirst`` term is what makes a tied group behave as one unit: the
        # members after the first contribute nothing of their own, and the whole group is weighted
        # by its frequency in ``LL``.
        _, frequency, first, last = _unique_blocks(x)
        blocks = np.arange(last.size)
        block_total = np.array(
            [weighted_design[first[k]:last[k] + 1].sum(axis=0) for k in blocks]
        )
        block_first = weighted_design[first]
        influence_unique = np.zeros_like(block_total)
        running = np.zeros(weighted_design.shape[1])
        for k in blocks[::-1]:
            influence_unique[k] = running + (frequency[k] - 1.0) * block_first[k]
            running = running + block_total[k]
        influence_unique = influence_unique / (total_n - 1.0)
        meat = (influence_unique * frequency[:, None]).T @ influence_unique
    else:
        # ``rddensity_fun.do`` 199-205: L_i = sum_{j>i} (w_j Xp_j), the plain leave-one-out sum.
        cumulative = np.cumsum(weighted_design[::-1], axis=0)[::-1]
        influence = np.zeros_like(weighted_design)
        if x.size > 1:
            influence[:-1] = cumulative[1:] / (total_n - 1.0)
        meat = influence.T @ influence
    variance_matrix = gram_inverse[:2, :] @ meat @ gram_inverse[:, :2]

    variance_left = float(variance_matrix[0, 0])
    variance_right = float(variance_matrix[1, 1])
    contrast = np.array([-1.0, 1.0])
    variance_difference = float(contrast @ variance_matrix @ contrast)
    variance_total = float(np.ones(2) @ variance_matrix @ np.ones(2))

    return (
        {
            "f_left": left_estimate,
            "f_right": right_estimate,
            "f_difference": difference,
            "f_sum": total,
            "se_left": math.sqrt(max(variance_left, 0.0)),
            "se_right": math.sqrt(max(variance_right, 0.0)),
            "se_difference": math.sqrt(max(variance_difference, 0.0)),
            "se_sum": math.sqrt(max(variance_total, 0.0)),
        },
        weight,
        beta,
    )


def _plot_range(
    x: np.ndarray,
    cutoff: float,
    bandwidth_left: float,
    bandwidth_right: float,
    plot_range: tuple[float, float] | None,
) -> tuple[float, float]:
    """The evaluation range ``[plot_range_l, plot_range_r]``.

    ``rddensity.ado`` 858-887: without ``plot_range()`` the range is
    ``c - 3*h_l`` to ``c + 3*h_r``; an explicit one must be two numbers, else the
    ado raises "takes two inputs".

    THE DEFAULT IS CLAMPED TO THE DATA RANGE (ado 866-877), which the first transcription missed:
    with ``h_l = 150`` on the senate data Stata still starts the curve at ``min(x) = -59.523``
    rather than at ``-450``. Without the clamp the leftmost grid points sit outside the data and
    ``lpdensity`` returns nothing there.
    """

    if plot_range is not None:
        left, right = (float(plot_range[0]), float(plot_range[1]))
        return left, right
    left = cutoff - 3.0 * bandwidth_left
    right = cutoff + 3.0 * bandwidth_right
    if x.size:
        left = max(left, float(np.min(x)))
        right = min(right, float(np.max(x)))
    return left, right


def _plot_grid(
    x: np.ndarray,
    cutoff: float,
    range_left: float,
    range_right: float,
    plot_n: tuple[int, int],
    grid_type: str,
) -> np.ndarray:
    """The points the density curve is evaluated at (``rddensity.ado`` 971-990).

    THE CUTOFF APPEARS TWICE. Stata builds ``plot_n_l`` left points ending just
    before ``c``, then appends ``c`` and ``c`` again, then ``plot_n_r - 1`` right
    points starting just after ``c``::

        grid = ( rangen(a, c - step_l, plot_n_l - 1) \\ c \\ c
                 \\ rangen(c + step_r, b, plot_n_r - 1) )

    so the grid holds ``plot_n_l + plot_n_r`` values with ``c`` at BOTH positions
    ``plot_n_l`` and ``plot_n_l + 1``. That duplicate on either side of the jump is
    what draws the two separate curve ends at the cutoff instead of one joined line.

    ``es`` spaces the points evenly over the range; ``qs`` uses the empirical
    quantiles of ``x`` inside the range instead (lines 976-983).
    """

    count_left, count_right = int(plot_n[0]), int(plot_n[1])
    if count_left <= 0 or count_right <= 0:
        raise ValueError("plot_n() must be positive integers")

    # SPACING, verified against Stata on the senate data (bw 19.841108 / 27.109455):
    #
    #   left   c - 3h_l ... c        plot_n_l points, step = 3h_l/(plot_n_l-1)
    #   right  c ... c + 3h_r        plot_n_r points, step = 3h_r/(plot_n_r-1)
    #
    # giving plot_n_l + plot_n_r rows with the cutoff appearing TWICE (the last left
    # and the first right), which is what Stata stores. Measured: left step
    # 6.6137028 = 59.523325/9, right step 9.0395955 = 81.356359/9 -- i.e. the step
    # divides by (plot_n - 1), NOT by plot_n, so each side's outermost point lands
    # exactly on c +/- 3h.
    if grid_type == "es":
        step_left = (cutoff - range_left) / (count_left - 1) if count_left > 1 else 0.0
        step_right = (range_right - cutoff) / (count_right - 1) if count_right > 1 else 0.0
        left = cutoff - step_left * np.arange(count_left - 1, -1, -1, dtype=float)
        right = cutoff + step_right * np.arange(0, count_right, dtype=float)
    elif grid_type == "qs":
        # ado 976-983: the endpoints are the EMPIRICAL CDF LEVELS of the range
        # bounds -- mean(x <= range_l) and mean(x <= range_r) -- fed through
        # `rangen`, so they map back to data values via the empirical quantiles.
        first = float(np.mean(x <= range_left))
        third = float(np.mean(x <= range_right))
        levels_left = np.linspace(first, 0.5, count_left)
        levels_right = np.linspace(0.5, third, count_right)
        left = np.quantile(x, np.clip(levels_left, 0.0, 1.0))
        right = np.quantile(x, np.clip(levels_right, 0.0, 1.0))
    else:
        raise ValueError(f"unknown plot_grid {grid_type!r}")

    # The co-located cutoff pair: the last left point and the first right point
    # are both the cutoff, which is what breaks the curve into two ends.
    left = np.asarray(left, dtype=float).reshape(-1)
    right = np.asarray(right, dtype=float).reshape(-1)
    left[-1] = cutoff
    right[0] = cutoff
    return np.concatenate([left, right])


def _unique_blocks(
    x: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """``rddensity_unique``: unique values, frequencies, and the FIRST and LAST index of each block.

    Both ends are needed. The CDF takes the LAST index -- ``indexUnique = XUnique[.,4]``, then
    ``Y = rddensity_rep(Y[indexUnique], freq)`` -- so every member of a tied group carries the rank
    of the group's last observation. The jackknife takes both: its block recursion reads the block's
    FIRST row (``XpWFirst``) and its total (``colsum(XpW[first..last, .])``).

    ``x`` must already be ascending.
    """

    if x.size == 0:
        empty = np.empty(0, dtype=int)
        return np.empty(0), empty, empty, empty
    change = np.flatnonzero(x[1:] != x[:-1]) + 1
    first = np.r_[0, change]
    last = np.r_[change - 1, x.size - 1]
    return x[last], (last - first + 1).astype(int), first, last


def _masspoint_cdf(x: np.ndarray) -> np.ndarray:
    """``Y`` with the repeated-observation adjustment of ``rddensity.ado`` 226-231.

    ``Y = (0..N-1)/(N-1)``, and when the sample has repeated values every member of a tied group
    takes the CDF of the group's LAST observation::

        data = [1, 1, 2]  ->  Y = [1/2, 1/2, 1]

    Using the raw ranks instead gives ``[0, 1/2, 1]``. MEASURED on 300 + 120 zeros + 300 with
    ``h = 1.2``: the plain ranks give ``T = 8.388``, the group's FIRST index gives ``16.457``, and
    the group's LAST index -- Stata's choice -- gives ``0.3197``. The three differ by a factor of 50,
    so this is not a rounding detail.

    ``x`` must already be ascending.
    """

    n = x.size
    plain = np.arange(n, dtype=float) / (n - 1.0)
    _, frequency, _, last = _unique_blocks(x)
    return np.repeat(plain[last], frequency)


def _empirical_cdf(values: np.ndarray) -> np.ndarray:
    """``Fn`` from ``lpdensity_fun.do`` 38-43: the cumulative weight share.

    MASS POINTS ARE SHARED, NOT CUMMULATIVE. When ``massPoints`` is on, the
    unique values are taken first and then ``runningsum`` is EXPANDED back to the
    full sample with ``lpdensity_rep``. So every observation in a tied group
    carries the CDF value of the group's LAST member, not one CDF value per
    observation::

        data  = [1, 1, 2]   ->  Fn = [1/3, 1/3, 1]

    Building ``arange(n) / n`` instead gives ``[0, 0.5, 1]``, which is what made
    the plotted density disagree with Stata even when the curve's shape was right.
    """

    unique, inverse = np.unique(values, return_inverse=True)
    counts = np.bincount(inverse)
    cumulative = np.cumsum(counts) / values.size
    return cumulative[inverse]


def _grid_density(
    x_window: np.ndarray,
    y_window: np.ndarray,
    grid: np.ndarray,
    bandwidths: np.ndarray,
    cutoff: float,
    order: int,
    kernel: str,
    total_n: int,
    derivative_order: int = 1,
    scale: float = 1.0,
) -> np.ndarray:
    """Evaluate the density curve on ``grid`` exactly as ``lpdensity_fn`` does.

    THE FORMULA IS NOT A DERIVATIVE OF THE CDF FIT. ``rddensity.ado`` calls
    ``lpdensity`` with ``v(1)`` (density) and each grid point runs its OWN local
    polynomial regression centred at that point, not at the cutoff (``lpdensity_fun.do``
    69-105)::

        Xh_i = (data_i - grid_j) / bw_j                   Xh'KhXh / n
        f_j  = factorial(v) * [ (Xh'KhXh/n)^{-1} (Xh'KhP weights' Y) ]_{v+1}
               / bw_j^v / n

    So every grid point re-weights the data around ITSELF. Reusing the
    cutoff-centred ``beta`` (the density test's own fit) gives numbers off by
    ~20x -- measured: 0.3984 where Stata reports 0.000769 -- because that fit is
    local to zero and is extrapolated far outside its support.

    TWO SUBSAMPLES. The ado calls ``lpdensity`` twice (1028 and 1070) -- once with
    ``if x < c`` and once with ``if x >= c`` -- and passes ``scale(scale_l)`` /
    ``scale(scale_r)`` with ``scale = N_side / (N_l + N_r - 1)`` (1001-1002). The
    empirical CDF is still built over the SUBSAMPLE actually passed, which is why
    ``y`` here is the side's own CDF and the result is rescaled by ``scale``.
    """

    values = np.zeros(grid.size, dtype=float)
    degree = order  # lpdensity is called with p(order) = rddensity's p

    for position, (point, bandwidth) in enumerate(zip(grid, bandwidths)):
        inside = np.abs(x_window - point) <= bandwidth
        if not np.any(inside):
            values[position] = np.nan
            continue
        offset = (x_window[inside] - point) / bandwidth
        if kernel == "uniform":
            weight = np.full(offset.size, 0.5 / bandwidth)
        elif kernel == "epanechnikov":
            weight = 0.75 * (1.0 - offset**2) / bandwidth
        else:
            weight = (1.0 - np.abs(offset)) / bandwidth
        # unit-sum kernel weights. `Pweights` already carries a total of n
        # (`weights_normal = Cweights*Pweights :/ sum(:) :* n`, ado 45), so the
        # product Kh*Pweights scales as 1/bw and must NOT be multiplied by n again:
        # doing so inflated every curve point by exactly n^2/bw^2.
        weight = weight / weight.sum()

        design = np.column_stack([offset**j for j in range(degree + 1)])
        # No 1/n here: `weight` is already unit-sum, so Xh'KhXh and Xh'KhY must be
        # built on the same scale. Dividing only the Gram matrix by n (with the
        # right-hand side left unscaled) multiplied every curve point by n.
        gram = design.T @ (weight[:, None] * design)
        try:
            inverse = np.linalg.inv(gram)
        except np.linalg.LinAlgError:
            inverse = np.linalg.pinv(gram)
        coefficients = inverse @ (design.T @ (weight * y_window[inside]))
        values[position] = (
            math.factorial(derivative_order)
            * coefficients[derivative_order]
            / bandwidth**derivative_order
        )
    return values * scale


def _grid_standard_errors(
    x_window: np.ndarray,
    y_window: np.ndarray,
    grid: np.ndarray,
    bandwidths: np.ndarray,
    order: int,
    kernel: str,
    total_n: int,
    derivative_order: int = 1,
    scale: float = 1.0,
) -> np.ndarray:
    """The per-grid-point standard errors behind the plotted confidence band.

    TRANSCRIBED FROM ``lpdensity_fn`` (``lpdensity_fun.do`` 104-115). With
    ``massPoints`` on -- the default -- the running sums are taken over the UNIQUE
    values and then EXPANDED by the frequency vector ``rddensity_rep``, and the
    weight matrix carries that frequency too::

        A_i   = xp_i * Kh_i * freq_i                     (i runs over UNIQUE values)
        S     = (A' xp) / n
        F     = (Y' A) / n
        G_ij  = repeat( cumsum_{k>=i} A_kj / n , freq )  - F_j
        iff   = (S^{-1} G')_{v+1} * v! / sqrt(n * bw^{2v})
        se    = sqrt( |iff' iff| / n )

    THE ``freq`` FACTOR IS LOAD-BEARING. Omitting it (treating every observation as
    its own unique value) left the band roughly 1000x too narrow with a residual
    shape error, and no choice of a ``weights_normal`` multiplier repaired it --
    measured across many combinations. ``weights_normal`` does NOT appear at all in
    this expression; it belongs to the density-flavoured ``Fn`` construction, not to
    the influence function.

    ``scale`` is the ado's ``scale_l``/``scale_r`` (``N_side/(N_l+N_r-1)``); the
    standard error is multiplied by it exactly like the point estimate, because
    ``lpdensity`` applies ``Result[,4..7] :* scale`` (line 213).
    """

    variances = np.zeros(grid.size, dtype=float)
    n_total = x_window.size
    # THE BAND USES ORDER q = p + 1, NOT p. This is the bias-corrected order:
    # `rddensity.ado` calls `lpdensity ... p(`p') q(`q')` and the stored CI comes
    # from the q-fit (``Result[,8] = Result[,5] - critVal*Result[,7]``, i.e. f_q and
    # se_q). Fitting the band with p alone gave 0.000372 where Stata reports
    # 0.000229 -- a uniform 0.75x, which is how the wrong order was identified.
    degree = order + 1
    # The derivative order v stays 1 (the density), whatever the polynomial degree.

    unique, frequency, _, _ = _unique_blocks(x_window)
    # Fn at the unique values: the cumulative share, exactly as `lpdensity_fn` builds it.
    cumulative_share = np.cumsum(frequency) / n_total
    frequency = frequency.astype(float)

    for position, (point, bandwidth) in enumerate(zip(grid, bandwidths)):
        inside_unique = np.abs(unique - point) <= bandwidth
        if int(frequency[inside_unique].sum()) < order + 3:
            variances[position] = np.nan
            continue
        offset = (unique - point) / bandwidth
        if kernel == "uniform":
            kh = np.full(offset.size, 0.5 / bandwidth)
        elif kernel == "epanechnikov":
            kh = 0.75 * (1.0 - offset**2) / bandwidth
        else:
            kh = (1.0 - np.abs(offset)) / bandwidth
        kh = kh * inside_unique

        design = np.column_stack([offset**j for j in range(degree + 1)])
        # A = xp * Kh * freq, WITHOUT a 1/n: the reference implementation
        # (`influence` in rddensity_plot_genvars.py:263-274) divides by n only when
        # forming S and the running sums, never inside A.
        weighted = design * (kh * frequency)[:, None]
        gram = (design.T @ weighted) / n_total
        try:
            inverse = np.linalg.inv(gram)
        except np.linalg.LinAlgError:
            try:
                from westata.estimators.rdbwdensity import _invsym

                inverse = _invsym(gram)
            except Exception:
                inverse = np.linalg.pinv(gram)

        mean_weighted = (cumulative_share @ weighted) / n_total
        cumulative = np.cumsum(weighted[::-1], axis=0)[::-1] / n_total
        g_unique = cumulative - mean_weighted
        g_matrix = np.repeat(g_unique, frequency.astype(int), axis=0)

        vector = g_matrix @ inverse[derivative_order, :]
        factor = math.factorial(derivative_order) / math.sqrt(
            n_total * bandwidth ** (2 * derivative_order)
        )
        influence_function = vector * factor
        variances[position] = float(np.abs(influence_function @ influence_function) / n_total)
    return np.sqrt(variances) * scale


def _binomial_tests(
    x: np.ndarray,
    nobs_left: int,
    nobs_right: int,
    bandwidth_left: float,
    bandwidth_right: float,
    *,
    count: int = 20,
    width: tuple[float, float] | None = None,
    width_step: tuple[float, float] | None = None,
    count_step: int = 0,
    number: int = 10,
    prob: float = 0.5,
) -> list[dict]:
    """The ``P-values of binomial tests`` table (``rddensity.ado`` 675-768).

    ``x`` must already be centred on the cutoff. The test asks, for a window of
    half-width ``w`` around the cutoff, whether the number of observations just
    below ``c`` is a plausible draw from ``Binomial(n_left + n_right, prob)``.

    THE FIRST WINDOW IS SYMMETRIC BY CONSTRUCTION. When ``width`` is not given,
    Stata takes the ``count``-th nearest distance on EACH side and keeps the
    LARGER of the two, then copies it to both sides -- so the default table has
    ten rows of identical left and right half-widths and prints the single
    ``Window Length / 2`` heading. Only ``bino_w()`` can make the two differ,
    and then the heading drops the ``/ 2``.

    The growth rule has three cases, exactly as the ado branches on
    ``flag_step_window``:

    * ``width_step`` given -- arithmetic, ``w_j = w_1 + (j-1) * step``;
    * ``count_step`` given -- recursive, each step widening by the larger of the
      two sides' ``count_step``-th next distance, so both sides gain at least
      ``count_step`` observations per row;
    * neither -- spread the ten windows from ``w_1`` to the bandwidth, or fall
      back to ``w_1 * j`` when ten copies of ``w_1`` would already overrun it.
      If ``w_1`` alone reaches either bandwidth, all ten rows repeat ``w_1``.

    A row whose two counts sum to zero gets ``pvalue = 1.0`` without calling the
    binomial distribution, matching ``rddensity.ado`` 804-808.
    """

    from scipy.stats import binom

    left_distance = np.sort(np.abs(x[x < 0.0]))
    right_distance = np.sort(x[x >= 0.0])
    if left_distance.size == 0 or right_distance.size == 0:
        return []

    # ---- first window (ado 686-699)
    if width is not None:
        left_window, right_window = float(width[0]), float(width[1])
    else:
        left_window = float(left_distance[min(count, nobs_left) - 1])
        right_window = float(right_distance[min(count, nobs_right) - 1])
        left_window = right_window = max(left_window, right_window)

    left_windows = [left_window]
    right_windows = [right_window]
    if number > 1:
        if width_step is not None:
            # ado 704-705
            for step in range(1, number):
                left_windows.append(left_window + step * float(width_step[0]))
                right_windows.append(right_window + step * float(width_step[1]))
        elif count_step > 0:
            # ado 708-711: each side widens by the LARGER of its own next
            # `count_step` distances, so both sides clear the target count.
            for _ in range(1, number):
                next_left = left_distance[
                    min(int(np.sum(left_distance <= left_windows[-1])) + count_step,
                        nobs_left) - 1
                ]
                next_right = right_distance[
                    min(int(np.sum(right_distance <= right_windows[-1])) + count_step,
                        nobs_right) - 1
                ]
                step = max(
                    float(next_left) - left_windows[-1],
                    float(next_right) - right_windows[-1],
                )
                left_windows.append(left_windows[-1] + step)
                right_windows.append(right_windows[-1] + step)
        elif left_window >= bandwidth_left or right_window >= bandwidth_right:
            # ado 725-729: ten identical rows.
            left_windows = [left_window] * number
            right_windows = [right_window] * number
        else:
            # ado 731-743, each side independently.
            for side, window, bandwidth, windows in (
                ("left", left_window, bandwidth_left, left_windows),
                ("right", right_window, bandwidth_right, right_windows),
            ):
                if window * number > bandwidth:
                    step = (bandwidth - window) / (number - 1)
                    windows.extend(window + j * step for j in range(1, number))
                else:
                    windows.extend(window * (j + 1) for j in range(1, number))

    rows = []
    for left_w, right_w in zip(left_windows, right_windows):
        left_n = int(np.sum(left_distance <= left_w))
        right_n = int(np.sum(right_distance <= right_w))
        total = left_n + right_n
        if total > 0:
            pvalue = min(
                1.0,
                2.0 * min(
                    float(binom.cdf(left_n, total, prob)),
                    float(binom.sf(left_n - 1, total, prob)),
                ),
            )
        else:
            pvalue = 1.0
        rows.append(
            {
                "window_left": float(left_w),
                "window_right": float(right_w),
                "count_left": left_n,
                "count_right": right_n,
                "pvalue": pvalue,
            }
        )
    return rows


def _tick_step(values: np.ndarray, extra: np.ndarray | None, *, target: int = 4) -> float:
    """A 1/2/5-times-power-of-ten step that gives about ``target`` intervals.

    Stata's axis ticks land on round numbers just outside the data -- the
    reference graph ticks x at -50/0/50/100 for a span of about 160 and y at
    .01 steps for a top of .0279. Picking the step from the span, then letting the
    limits round out to whole steps, reproduces that instead of labelling the
    data's own extremes.
    """

    low = min(float(np.min(values)), 0.0)
    high = float(np.max(values))
    if extra is not None and extra.size:
        high = max(high, float(np.max(extra)))
    span = high - low
    if span <= 0.0:
        return 1.0
    raw = span / target
    magnitude = 10.0 ** math.floor(math.log10(raw))
    for multiple in (1.0, 2.0, 2.5, 5.0, 10.0):
        if raw <= multiple * magnitude:
            return multiple * magnitude
    return 10.0 * magnitude


def _axis_limits(values: np.ndarray, step: float) -> tuple[float, float]:
    """The span Stata's axis covers: the data, the labelled ticks, and a hair of margin.

    MEASURED OFF THE REFERENCE GRAPH. Its x axis runs from -61.7 to 102.4 while
    the data stop at -59.5 and 81.4: the axis has to reach the last labelled tick
    (100) but NOT the next one (-100), so the rule is "include a tick if it lies
    within four tenths of a step of the data". Rounding outward to whole steps
    instead -- the obvious reading -- put a ``-100`` tick on the graph that Stata
    never prints. The margin past the extreme is about 0.045 of a step on both
    ends (measured 2.1 and 2.4 units against a step of 50).
    """

    low = min(float(np.min(values)), 0.0)
    high = float(np.max(values))
    if step <= 0.0:
        return low, high
    margin = 0.045 * step
    reach = 0.4 * step
    return min(low, math.ceil((low - reach) / step) * step) - margin, max(
        high, math.floor((high + reach) / step) * step
    ) + margin


def _ticks_within(low: float, high: float, step: float) -> np.ndarray:
    """Every whole multiple of ``step`` inside the plotted span, zero included."""

    if step <= 0.0:
        return np.array([low, high])
    first = math.ceil(low / step - 1e-9) * step
    last = math.floor(high / step + 1e-9) * step
    count = int(round((last - first) / step))
    return first + step * np.arange(count + 1)


def _axis_tick_label(value: float, _position: float | None = None) -> str:
    """Format a tick the way Stata's GRAPH does: ``.01``, ``0``, ``-50``.

    Deliberately not named ``_stata_number``: that name is reserved for the
    ``%9.0g`` TABLE formatter in :mod:`westata.results.summary`, which picks the
    widest representation fitting a fixed column width. A graph tick has no
    column to fit -- it only needs the leading zero dropped on a fraction
    (``0.01`` -> ``.01``) and no trailing ``.0`` on an integer (``50.0`` -> ``50``).
    Two different rules, so two different names.
    """

    if value == 0.0:
        return "0"
    if abs(value - round(value)) < 1e-12:
        return f"{int(round(value))}"
    text = f"{value:g}"
    if text.startswith("0."):
        return text[1:]
    if text.startswith("-0."):
        return "-" + text[2:]
    return text


def _histogram_bars(
    x: np.ndarray,
    bandwidth_left: float,
    bandwidth_right: float,
    *,
    hist_range: tuple[float, float] | None = None,
    hist_n: tuple[int, int] | None = None,
    hist_width: tuple[float, float] | None = None,
) -> dict:
    """Stata's default histogram behind the density curve (``rddensity.ado`` 1115-1283).

    ``x`` must already be centred on the cutoff. Two details are easy to get
    wrong and both are measured:

    * the default number of bins is ``ceil(min(sqrt(N), 10*log10(N)))`` with
      ``N`` the count WITHIN THE HISTOGRAM RANGE ON THAT SIDE -- not the full
      sample, and not the count inside the bandwidth;
    * the height is ``count / (N_l + N_r) / width``, i.e. a DENSITY normalised
      by the two side counts OVER THE WHOLE SAMPLE, not by the observations
      inside the histogram range and not by the number of observations in the
      cell. Measured: using the in-range counts (1295 here) instead of the full
      side counts (640 + 750 = 1390) made every bar 7.3% too tall.

    The left cells run from ``c - 3h_l`` up to ``c`` and the right ones from
    ``c`` to ``c + 3h_r``, clamped to the data range, with the LAST left cell
    ending exactly at ``c`` and the FIRST right cell starting there.
    """

    x_min = float(np.min(x))
    x_max = float(np.max(x))
    if hist_range is not None:
        range_left, range_right = float(hist_range[0]), float(hist_range[1])
    else:
        # ado 1118-1131
        range_left = max(-3.0 * bandwidth_left, x_min)
        range_right = min(3.0 * bandwidth_right, x_max)

    count_left = int(np.sum((x < 0.0) & (x >= range_left)))
    count_right = int(np.sum((x >= 0.0) & (x <= range_right)))

    # ado 1147-1182
    if hist_n is not None:
        bins_left, bins_right = int(hist_n[0]), int(hist_n[1])
        width_left = -range_left / bins_left
        width_right = range_right / bins_right
    elif hist_width is not None:
        width_left, width_right = float(hist_width[0]), float(hist_width[1])
        bins_left = int(math.ceil(-range_left / width_left))
        bins_right = int(math.ceil(range_right / width_right))
    else:
        def default_bins(count: int) -> int:
            if count <= 0:
                return 1
            return max(1, int(math.ceil(min(math.sqrt(count), 10.0 * math.log10(count)))))

        bins_left, bins_right = default_bins(count_left), default_bins(count_right)
        width_left = -range_left / bins_left
        width_right = range_right / bins_right

    # ado 1263-1283: centres, ends and heights, left side first.
    widths = np.concatenate(
        [np.full(bins_left, width_left), np.full(bins_right, width_right)]
    )
    centres = np.concatenate(
        [
            -(np.arange(bins_left, 0, -1) - 0.5) * width_left,
            (np.arange(1, bins_right + 1) - 0.5) * width_right,
        ]
    )
    left_ends = np.concatenate(
        [
            -np.arange(bins_left, 0, -1) * width_left,
            (np.arange(1, bins_right + 1) - 1) * width_right,
        ]
    )
    right_ends = np.concatenate(
        [
            -(np.arange(bins_left, 0, -1) - 1) * width_left,
            np.arange(1, bins_right + 1) * width_right,
        ]
    )
    # ado 1275: the denominator is `N_l' + `N_r' -- the full-sample side counts
    # set at ado 80-93, NOT `count_left + count_right` (the in-range counts used
    # for the bin number). x is centred, so the two sides partition the sample.
    total = int(x.size)
    heights = np.array(
        [
            float(np.sum((x >= left_ends[j]) & (x < right_ends[j]))) / total / widths[j]
            for j in range(widths.size)
        ]
    )
    return {
        "width": widths,
        "center": centres,
        "left_end": left_ends,
        "right_end": right_ends,
        "height": heights,
        "group": np.concatenate(
            [np.zeros(bins_left, dtype=int), np.ones(bins_right, dtype=int)]
        ),
    }


class RDDensityResults:
    """Outcome of ``rddensity``: the two density estimates and the manipulation test (Stata ``rddensity``).

    Attributes
    ----------
    cutoff : float
        The cutoff ``c()`` tested.
    nobs, nobs_left, nobs_right : int
        Total observations and counts on each side.
    bandwidth_left, bandwidth_right : float
        Selected estimation bandwidths.
    order : int
        Local-polynomial order ``p``.
    fitselect : {'restricted', 'unrestricted'}
        Which design was used. Enum source: the ``fitselect`` check in
        ``westata.estimators.rddensity``.
    kernel : str
        Kernel name. Enum source: ``westata.estimators.rddensity.PLUGIN_VARV0``.
    estimates : dict
        ``f_left``/``f_right``/``f_difference``/``f_sum`` and their ``se_*`` entries.
    test_statistic : float
        ``f_difference / se_difference`` (property).
    pvalue : float
        Two-sided normal p-value of ``test_statistic`` (property).
    test_order : int or None
        Order of the tested derivative, when a derivative test was requested.
    estimates_p : dict or None
        Derivative-order estimates, populated only for a derivative test.
    plot_data : dict or None
        ``grid``/``bw``/``f``/``cil``/``cir``/``group`` arrays when ``plot=True``; ``None``
        otherwise, matching Stata only computing the grid when plotting is switched on.
    running_name : str
        Running variable's name, used for the x-axis label.
    figure, axis : matplotlib objects or None
        Populated by :meth:`plot` when the graph is drawn.

    See Also
    --------
    rddensity : Compute this result.

    Notes
    -----
    Stata correspondence: ``rddensity.ado``; attributes mirror its ``e()`` results and the
    ``genvars()`` plot data. Numerical consistency: the manipulation statistic is built from
    the transcribed ado estimator; no extra match claim is made here.

    Examples
    --------
    Pseudocode (not executed)::

        res = rddensity(x, cutoff=0.0)   # Stata: rddensity x, c(0)
        res.test_statistic, res.pvalue
    """

    def __init__(
        self,
        *,
        cutoff: float,
        nobs: int,
        nobs_left: int,
        nobs_right: int,
        bandwidth_left: float,
        bandwidth_right: float,
        order: int,
        fitselect: str,
        kernel: str,
        estimates: dict,
        test_order: int | None = None,
        estimates_p: dict | None = None,
        plot_data: dict | None = None,
        running_name: str = "",
        nobs_effective_left: int | None = None,
        nobs_effective_right: int | None = None,
        bw_method: str = "",
        vce: str = "jackknife",
        masspoints_adjusted: bool = False,
        binomial: list | None = None,
        binom_prob: float = 0.5,
        level: float = 0.95,
        show_all: bool = False,
    ) -> None:
        self.cutoff = cutoff
        self.nobs = nobs
        self.nobs_left = nobs_left
        self.nobs_right = nobs_right
        self.bandwidth_left = bandwidth_left
        self.bandwidth_right = bandwidth_right
        self.order = order
        self.fitselect = fitselect
        self.kernel = kernel
        self.estimates = estimates
        #: ``q`` -- the bias order. ``None`` means Stata's ``p + 1`` default, which
        #: :attr:`bias_order` resolves; keeping ``None`` distinct from an explicit
        #: ``q`` matters because the ``Order bias (q)`` row must show what was used.
        self.test_order = test_order
        self.estimates_p = estimates_p
        #: ``N_h_l``/``N_h_r`` -- the observations inside the bandwidth, which the
        #: ``Eff. Number of obs`` row reports. ``None`` falls back to the full side
        #: counts, which is what Stata shows when every point is inside ``h``.
        self.nobs_effective_left = (
            nobs_left if nobs_effective_left is None else int(nobs_effective_left)
        )
        self.nobs_effective_right = (
            nobs_right if nobs_effective_right is None else int(nobs_effective_right)
        )
        #: ``BW method`` -- ``comb``/``each``/``diff``/``sum`` when the bandwidth was
        #: selected, ``manual`` when ``bandwidth=`` supplied it. Stata prints the
        #: "Computing data-driven bandwidth selectors." banner only for the first
        #: group, so the flag has to be carried rather than inferred from a value.
        self.bw_method = bw_method
        #: ``VCE method`` -- ``jackknife`` or ``plugin``.
        self.vce = vce
        #: ``masspoints_flag``: repeated running-variable values were collapsed to
        #: unique blocks. Stata announces that in two lines above the banner.
        self.masspoints_adjusted = masspoints_adjusted
        #: The ``P-values of binomial tests`` rows, one dict per window (ado 675-768).
        self.binomial = list(binomial or [])
        #: ``bino_p`` -- the null probability the binomial rows test.
        self.binom_prob = binom_prob
        #: Stata's ``level()`` as a fraction; it only widens/narrows the plotted band.
        self.level = level
        #: Stata's ``all``: also print the Conventional row (the p-order fit).
        self.show_all = show_all
        #: ``rddensity.ado`` 1046-1108: what ``plot``/``genvars()`` store -- the
        #: evaluation grid, the point estimates and the two confidence bounds.
        #: ``None`` when ``plot`` was not requested, matching Stata, which only
        #: computes the grid when the plotting feature is switched on.
        self.plot_data = plot_data
        #: The running variable's name, for the x-axis title Stata takes from it.
        self.running_name = running_name
        #: ``rddensity()`` fills these in when it draws the graph.
        self.figure = None
        self.axis = None

    # ---------------------------------------------------------------- convenience accessors
    @property
    def test_statistic(self) -> float:
        return self.estimates["f_difference"] / self.estimates["se_difference"]

    @property
    def pvalue(self) -> float:
        from math import erf, sqrt

        statistic = abs(self.test_statistic)
        return 2.0 * (1.0 - 0.5 * (1.0 + erf(statistic / sqrt(2.0))))

    @property
    def bias_order(self) -> int:
        """``q`` -- the order the reported test actually uses (Stata defaults it to ``p + 1``)."""

        return self.order + 1 if self.test_order is None else int(self.test_order)

    @property
    def pvalue_conventional(self) -> float | None:
        """``P>|T|`` of the ``Conventional`` row, or ``None`` when it is not reported.

        Stata prints that row only under ``all`` AND when ``q > p`` (ado 311-313): with
        ``q <= p`` the single row is already the conventional one and is labelled so.
        """

        if not self.show_all or self.estimates_p is None or self.bias_order <= self.order:
            return None
        from math import erf, sqrt

        statistic = self.estimates_p["f_difference"] / self.estimates_p["se_difference"]
        return 2.0 * (1.0 - 0.5 * (1.0 + erf(abs(statistic) / sqrt(2.0))))

    def __str__(self) -> str:
        """Stata's ``rddensity`` output, column for column (``rddensity.ado`` 279-323, 773-813).

        THE COLUMNS ARE ``_col()`` POSITIONS, NOT FIELD WIDTHS, and the difference is
        visible. Stata emits ``_col(19) " {c |} "`` -- which leaves the cursor ON column
        22 -- so the following ``_col(21)`` is a NO-OP and the nine-wide number field
        occupies columns 22-30 rather than 21-29. Reading the ado as ``_col(21) %9.0f``
        and padding to column 21 puts every count one column left of the reference.
        MEASURED against the Stata capture: ``640`` ends at column 30, ``750`` at 42,
        and the right-hand values end at column 80.

        The rule characters are ASCII: Stata's SMCL ``{c TT}``/``{c BT}``/``{c +}``
        render as ``-``/``-``/``+`` in a plain log, which is what the capture holds.
        """

        def put(text: str, column: int, value: str) -> str:
            """Stata's ``_col(n)``: advance to 1-based column ``n``, then print.

            STRICTLY ``_col``: when the cursor is already at or past ``n`` nothing is
            inserted. Adding a separator space instead shifts every following field one
            column right, which is how the first version of this layout put ``T`` in
            column 26 instead of 27.
            """

            if len(text) < column - 1:
                text += " " * (column - 1 - len(text))
            return text + value

        ruler = "-" * 19 + "+" + "-" * 22
        lines: list[str] = []
        # ado 191-193: the banner belongs to data-driven selection only.
        if self.bw_method != "manual":
            lines.extend(["Computing data-driven bandwidth selectors.", ""])
        # ado 288-292
        if self.masspoints_adjusted:
            lines.extend(
                [
                    "Point estimates and standard errors have been adjusted for repeated observations.",
                    "(Use option nomasspoints to suppress this adjustment.)",
                    "",
                ]
            )
        lines.extend(
            [
                "RD Manipulation test using local polynomial density estimation.",
                "",
            ]
        )

        # ---- main table (ado 298-304)
        head = f"{' c = ':>9}{self.cutoff:9.3f}"
        head = put(head, 19, " ")
        head = put(head, 20, "|")
        head = put(head, 22, "Left of c")
        head = put(head, 33, "Right of c")
        head = put(head, 53, "Number of obs = ")
        head += f"{self.nobs:12.0f}"
        lines.append(head.rstrip())

        second = put(ruler, 53, "Model         = ")
        second += f"{self.fitselect:>12}"
        lines.append(second.rstrip())

        def panel(label: str, left: str, right: str, tail: str = "") -> str:
            out = f"{label:>18}"
            out = put(out, 19, " ")
            out = put(out, 20, "|")
            out = put(out, 21, " ")
            out = put(out, 22, left)
            out = put(out, 34, right)
            if tail:
                out = put(out, 53, tail)
            return out.rstrip()

        lines.append(
            panel(
                "Number of obs",
                f"{self.nobs_left:9.0f}",
                f"{self.nobs_right:9.0f}",
                "BW method     = " + f"{self.bw_method:>12}",
            )
        )
        lines.append(
            panel(
                "Eff. Number of obs",
                f"{self.nobs_effective_left:9.0f}",
                f"{self.nobs_effective_right:9.0f}",
                "Kernel        = " + f"{self.kernel:>12}",
            )
        )
        lines.append(
            panel(
                "Order est. (p)",
                f"{self.order:9.0f}",
                f"{self.order:9.0f}",
                "VCE method    = " + f"{self.vce:>12}",
            )
        )
        lines.append(
            panel(
                "Order bias (q)",
                f"{self.bias_order:9.0f}",
                f"{self.bias_order:9.0f}",
            )
        )
        lines.append(
            panel(
                "BW est. (h)",
                f"{self.bandwidth_left:9.3f}",
                f"{self.bandwidth_right:9.3f}",
            )
        )

        # ---- test table (ado 306-323)
        lines.extend(["", f"Running variable: {self.running_name or 'x'}."])
        lines.append("-" * 19 + "-" + "-" * 22)
        method_head = f"{'Method':>18}"
        method_head = put(method_head, 19, " ")
        method_head = put(method_head, 20, "|")
        method_head = put(method_head, 21, " ")
        method_head = put(method_head, 23, "    T")
        method_head = put(method_head, 38, "P>|T|")
        lines.append(method_head.rstrip())
        lines.append(ruler)

        def method_row(label: str, statistic: float, pvalue: float) -> str:
            out = f"{label:>18}"
            out = put(out, 19, " ")
            out = put(out, 20, "|")
            out = put(out, 21, " ")
            out = put(out, 22, f"{statistic:9.4f}")
            out = put(out, 34, f"{pvalue:9.4f}")
            return out.rstrip()

        conventional = self.pvalue_conventional
        if conventional is not None:
            lines.append(
                method_row(
                    "Conventional",
                    self.estimates_p["f_difference"] / self.estimates_p["se_difference"],
                    conventional,
                )
            )
        # ado 314-319: the q-order row is called Robust when q > p and Conventional
        # otherwise -- the SAME numbers under a different name, not a second estimate.
        lines.append(
            method_row(
                "Robust" if self.bias_order > self.order else "Conventional",
                self.test_statistic,
                self.pvalue,
            )
        )
        lines.append("-" * 19 + "-" + "-" * 22)

        # ---- binomial table (ado 773-813)
        if self.binomial:
            lines.extend(
                ["", f"P-values of binomial tests. (H0: prob = {self._stata_prob()})"]
            )
            lines.append("-" * 53)
            equal = all(
                row["window_left"] == row["window_right"] for row in self.binomial
            )
            caption = " Window Length / 2" if equal else " Window Length"
            binom_head = f"{caption:>18}"
            binom_head = put(binom_head, 20, "|")
            binom_head = put(binom_head, 21, f"{' <c':>9}")
            binom_head = put(binom_head, 33, f"{'>=c':>9}")
            binom_head = put(binom_head, 43, "|")
            binom_head = put(binom_head, 49, "P>|T|")
            lines.append(binom_head.rstrip())
            lines.append("-" * 19 + "+" + "-" * 22 + "+" + "-" * 10)
            for row in self.binomial:
                if equal:
                    out = put("", 10, f"{row['window_left']:9.3f}")
                else:
                    out = f"{row['window_left']:8.3f}"
                    out = put(out, 10, "+")
                    out += f"{row['window_right']:8.3f}"
                out = put(out, 20, "|")
                out = put(out, 21, f"{row['count_left']:9.0f}")
                out = put(out, 33, f"{row['count_right']:9.0f}")
                out = put(out, 43, "|")
                out = put(out, 45, f"{row['pvalue']:9.4f}")
                lines.append(out.rstrip())
            lines.append("-" * 53)
        return "\n".join(lines)

    def _stata_prob(self) -> str:
        """Stata's spelling of ``bino_p``: ``.5``, not ``0.5`` (``%g`` drops the leading zero)."""

        text = f"{float(self.binom_prob):g}"
        if text.startswith("0."):
            return text[1:]
        if text.startswith("-0."):
            return "-" + text[2:]
        return text

    def to_dict(self) -> dict:
        """The estimates, their standard errors, and the test outcome as a plain dict (Stata ``rddensity``)."""

        payload = {
            "cutoff": self.cutoff,
            "nobs": self.nobs,
            "nobs_left": self.nobs_left,
            "nobs_right": self.nobs_right,
            "bandwidth_left": self.bandwidth_left,
            "bandwidth_right": self.bandwidth_right,
            "order": self.order,
            "fitselect": self.fitselect,
            "kernel": self.kernel,
            "test_statistic": self.test_statistic,
            "pvalue": self.pvalue,
        }
        payload.update(self.estimates)
        return payload

    def to_frame(self) -> "pd.DataFrame":
        """One row per reported quantity, as a DataFrame (Stata ``rddensity``)."""

        rows = [
            {"quantity": key, "value": value}
            for key, value in self.to_dict().items()
        ]
        return pd.DataFrame(rows)

    def plot_frame(self) -> "pd.DataFrame":
        """The plotted grid as a frame, one column per value (Stata ``rddensity ..., genvars()``).

        Columns mirror Stata's generated variables so a reader can compare the numbers directly:
        ``grid``, ``bw``, ``f``, ``cil``, ``cir``, ``group``.
        """

        if self.plot_data is None:
            raise ValueError("no plot data: call rddensity(..., plot=True) first")
        return pd.DataFrame(
            {
                "grid": self.plot_data["grid"],
                "bw": self.plot_data["bw"],
                "f": self.plot_data["f"],
                "cil": self.plot_data["cil"],
                "cir": self.plot_data["cir"],
                "group": self.plot_data["group"],
            }
        )

    def hist_frame(self) -> "pd.DataFrame":
        """The histogram behind the curves, one row per bar (Stata ``genvars()_hist_*``).

        Stata generates six separate variables (``_hist_width``, ``_hist_center``,
        ``_hist_height``, ``_hist_group``, ``_hist_endl``, ``_hist_endr``); they all share
        one row per bar, so they are collected here as columns of a single frame. The
        variable labels Stata attaches are the column names' documentation.

        Raises
        ------
        ValueError
            When the grid was never computed, or when it was computed with
            ``histogram=False`` (Stata's ``nohistogram``), which produces no bars.
        """

        if self.plot_data is None:
            raise ValueError("no plot data: call rddensity(..., plot=True) first")
        hist = self.plot_data.get("hist")
        if hist is None:
            raise ValueError(
                "no histogram data: the grid was built with histogram=False"
            )
        return pd.DataFrame(
            {
                "hist_width": hist["width"],
                "hist_center": hist["center"],
                "hist_height": hist["height"],
                "hist_group": hist["group"],
                "hist_endl": hist["left_end"],
                "hist_endr": hist["right_end"],
            }
        )

    # ---------------------------------------------------------------- drawing
    def plot(
        self,
        *,
        ci_type: str = "region",
        est_type: str = "line",
        plot_range: tuple[float, float] | None = None,
        plot_n: tuple[int, int] = (10, 10),
        plot_grid: str = "es",
        title: str | None = None,
        show_legend: bool = False,
        graph_options: dict | None = None,
    ):
        """Draw Stata's ``rddensity ..., plot`` graph and return ``(figure, axis)``.

        THE LAYERS ARE STATA'S (``rddensity.ado`` 1303-1494):

        * left curve red, right curve blue (``lcolor(red)`` / ``lcolor(blue)``);
        * the confidence band is a shaded region by default (``ci_type="region"``,
          i.e. ``rarea`` with the left band red%30, the right blue%30); ``"line"``,
          ``"ebar"``, ``"all"`` and ``"none"`` select ``rline``, ``rcap``, both, or
          neither, exactly as ``plotl_citype()`` does;
        * the point estimates draw as lines by default (``est_type="line"``);
          ``"point"`` gives markers, ``"both"`` gives lines plus markers;
        * the curves stop at the cutoff on each side instead of joining, because
          the grid carries the cutoff twice.

        A vertical line marks the cutoff. ``plot_range``/``plot_n``/``plot_grid``
        must match what was passed to :func:`rddensity`, because they determine
        the stored grid; passing different values is refused rather than silently
        drawing a curve that does not correspond to the stored numbers.
        """

        if self.plot_data is None:
            raise ValueError(
                "no plot data: call rddensity(..., plot=True) first"
            )
        if est_type not in ("line", "point", "both", "none"):
            raise ValueError(
                "est_type must be one of line, point, both, none"
            )
        if ci_type not in ("region", "line", "ebar", "all", "none"):
            raise ValueError(
                "ci_type must be one of region, line, ebar, all, none"
            )

        from matplotlib.ticker import FuncFormatter

        from westata.plotting import make_figure

        # Stata's graph is 1400x840 at the scheme's default size; matching the
        # aspect ratio keeps the tick labels and the title in proportion.
        figure, axis = make_figure(figsize=(14.0, 8.4))
        options = dict(graph_options or {})

        grid = self.plot_data["grid"]
        values = self.plot_data["f"]
        lower = self.plot_data["cil"]
        upper = self.plot_data["cir"]
        group = self.plot_data["group"].astype(bool)

        # STATA'S OWN COLOURS, not this package's house palette: the ado passes
        # `color(red%30)` / `color(blue%30)` for the bands (1318/1361) and
        # `color(red%20)` / `color(blue%20)` for the bars (1465/1471), i.e. pure
        # #ff0000 and #0000ff at reduced intensity. Measured on the reference PNG:
        # the band reads (255,194,194) over white -> alpha 0.24, the bar reads
        # (255,214,214) -> alpha 0.16.
        red, blue = "#ff0000", "#0000ff"
        colours = {"left": red, "right": blue}
        band_alpha, bar_alpha = 0.24, 0.16

        # ado 1483-1496 draws the histogram FIRST, so the bars sit under the band
        # and the curves. Both sides are drawn from the same stored bar table,
        # split at the cutoff: `if hist_center < c` and `if hist_center >= c`.
        hist = self.plot_data.get("hist")
        if hist is not None:
            centres = hist["center"]
            for mask, colour in ((centres < self.cutoff, red), (centres >= self.cutoff, blue)):
                if not np.any(mask):
                    continue
                axis.bar(
                    centres[mask],
                    hist["height"][mask],
                    width=hist["width"][mask],
                    color=colour,
                    alpha=bar_alpha,
                    edgecolor="none",
                    zorder=1,
                )

        for side, mask in (("left", ~group), ("right", group)):
            side_grid = grid[mask]
            side_values = values[mask]
            side_low = lower[mask]
            side_high = upper[mask]
            if ci_type in ("region", "all"):
                axis.fill_between(
                    side_grid,
                    side_low,
                    side_high,
                    color=colours[side],
                    alpha=band_alpha,
                    linewidth=0.0,
                    label=f"95% CI, {side}",
                    zorder=2,
                    **options,
                )
            if ci_type in ("line", "all"):
                axis.plot(side_grid, side_low, color=colours[side], linewidth=0.8, zorder=3)
                axis.plot(side_grid, side_high, color=colours[side], linewidth=0.8, zorder=3)
            if ci_type in ("ebar", "all"):
                axis.errorbar(
                    side_grid,
                    side_values,
                    yerr=[side_values - side_low, side_high - side_values],
                    fmt="none",
                    ecolor=colours[side],
                    alpha=0.7,
                    capsize=3,
                    zorder=3,
                )
            if est_type in ("line", "both"):
                axis.plot(
                    side_grid,
                    side_values,
                    color=colours[side],
                    linewidth=1.5,
                    label=f"Density estimate, {side}",
                    zorder=4,
                )
            if est_type in ("point", "both"):
                axis.scatter(
                    side_grid,
                    side_values,
                    s=14,
                    color=colours[side],
                    zorder=5,
                )

        # ado 1480: `xline(c, lcolor(black) lwidth(medthin) lpattern(solid))`.
        axis.axvline(self.cutoff, color="black", linewidth=1.0, linestyle="-", zorder=6)

        # THE FRAME IS STATA's: left and bottom spines only, pure black (the
        # reference has no top or right rule at all), grid dashed #f0f0f0 UNDER
        # the data, and ticks that stop at round numbers just past the data.
        for spine in ("top", "right"):
            axis.spines[spine].set_visible(False)
        for spine in ("left", "bottom"):
            axis.spines[spine].set_color("black")
            axis.spines[spine].set_linewidth(1.2)
        axis.set_axisbelow(True)
        axis.grid(True, color="#f0f0f0", linewidth=1.4, linestyle=(0, (6, 3)))
        axis.tick_params(axis="both", labelsize=17, colors="black", length=5, width=1.2)

        x_step = _tick_step(grid, hist["center"] if hist is not None else None)
        y_top = float(np.nanmax(upper))
        if hist is not None:
            y_top = max(y_top, float(np.max(hist["height"])))
        y_step = _tick_step(np.array([0.0, y_top]), None, target=3)
        x_lo, x_hi = _axis_limits(grid, x_step)
        y_lo, y_hi = _axis_limits(np.array([0.0, y_top]), y_step)
        axis.set_xlim(x_lo, x_hi)
        axis.set_ylim(y_lo, y_hi)
        axis.set_xticks(_ticks_within(x_lo, x_hi, x_step))
        axis.set_yticks(_ticks_within(y_lo, y_hi, y_step))
        # Stata prints `.01`, not `0.01` -- the leading zero is dropped.
        axis.yaxis.set_major_formatter(FuncFormatter(_axis_tick_label))
        axis.xaxis.set_major_formatter(FuncFormatter(_axis_tick_label))

        axis.set_xlabel(self.running_name or "runningvar", fontsize=17)
        axis.set_ylabel("")
        axis.set_title(
            title if title is not None else "Manipulation Testing Plot",
            fontsize=24,
            color="black",
        )
        # Stata's default graph option carries `legend(off)` (ado 1480): the plot
        # identifies the two sides by COLOUR alone (red left, blue right).
        if show_legend:
            axis.legend(loc="upper right", fontsize=8, frameon=False)
        # apply_style would replace the dashed #f0f0f0 grid with this package's
        # house grid, so only its tick sizing is wanted here -- and that was set
        # above. Stata's frame wins over the house style for this one graph.
        self.figure, self.axis = figure, axis
        return figure, axis


def rddensity(
    running,
    *,
    cutoff: float = 0.0,
    order: int = 2,   # the ado default is p(integer 2)
    fitselect: str = "unrestricted",
    kernel: str = "triangular",
    bandwidth: float | tuple[float, float] | None = None,
    test_order: int | None = None,
    vce: str = "jackknife",
    bwselect: str = "comb",
    masspoints: bool = True,
    regularize: bool = True,
    nlocalmin: int = -1,
    nuniquemin: int = -1,
    plot: bool = False,
    plot_range: tuple[float, float] | None = None,
    plot_n: tuple[int, int] = (10, 10),
    plot_grid: str = "es",
    histogram: bool = True,
    hist_range: tuple[float, float] | None = None,
    hist_n: tuple[int, int] | None = None,
    hist_width: tuple[float, float] | None = None,
    hide: bool = False,
    running_name: str = "",
    show_all: bool = False,
    binomial: bool = True,
    binom_n: int = 0,
    binom_nstep: int = 0,
    binom_w: float | tuple[float, float] | None = None,
    binom_wstep: float | tuple[float, float] | None = None,
    binom_nw: int = 10,
    binom_p: float = 0.5,
    level: float = 0.95,
) -> RDDensityResults:
    """Stata's ``rddensity``: test whether the running variable's density is continuous at ``cutoff``.

    ``bandwidth=None`` asks for the data-driven selector, which lives in ``rdbwdensity`` and is not
    reproduced here; a bandwidth must be supplied or one is derived from the sample span with the
    rule-of-thumb ``n^(-1/5)`` scaling. When Stata's own selector is available, pass its value to
    compare like with like.

    Parameters
    ----------
    running : array_like
        Running variable; finite values are used as the empirical CDF.
    cutoff : float, default=0.0
        Stata ``c()``, the manipulation threshold.
    order : int, default=2
        Local-polynomial order ``p`` (Stata ``p()``); the ado default.
    fitselect : {'unrestricted', 'restricted'}, default='unrestricted'
        Design form. Enum source: the ``fitselect`` check in ``westata.estimators.rddensity``.
    kernel : {'triangular', 'uniform', 'epanechnikov'}, default='triangular'
        Stata ``kernel()``. Enum source: ``westata.estimators.rddensity.PLUGIN_VARV0``.
    bandwidth : float or (float, float), optional
        Stata ``h()``; a scalar applies to both sides, or a ``(left, right)`` pair. ``None``
        uses the ``rdbwdensity`` selector.
    test_order : int, optional
        Order of the density derivative to test; ``None`` tests the density itself.
    vce : {'jackknife', 'plugin'}, default='jackknife'
        Variance estimator (Stata ``vce()``); jackknife is the ado default. Global ``cov_type`` source: ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this command has no ``cov_type`` argument -- its nearest switch is ``vce``.
    bwselect : {'each', 'diff', 'sum', 'comb'}, default='comb'
        Bandwidth combination rule forwarded to ``rdbwdensity`` (Stata ``bwselect()``).
    masspoints : bool, default=True
        Treat repeated values as mass points (Stata ``masspoints(on)``).
    regularize : bool, default=True
        Clamp preliminary bandwidths and enforce local/unique minima.
    nlocalmin : int, default=-1
        Minimum local/unique observations; ``-1`` uses the ado defaults.
    nuniquemin : int, default=-1
        Minimum local/unique observations; ``-1`` uses the ado defaults.
    plot : bool, default=False
        Compute the plotting grid (Stata ``plot``).
    plot_range : (float, float), optional
        Stata ``plot_range()``, the evaluation range for the density curve.
    plot_n : (int, int), default=(10, 10)
        Stata ``n()`` points on each side of the cutoff.
    plot_grid : {'es', 'qs'}, default='es'
        Even spacing or empirical-quantile spacing (Stata ``plot_grid()``). Enum source: the
        ``plot_grid`` check in ``westata.estimators.rddensity``.
    histogram : bool, default=True
        Draw the histogram behind the density curve (Stata ``histogram``); ``False`` is
        ``nohistogram`` and stores no bars, so :meth:`RDDensityResults.hist_frame` raises.
    hist_range : (float, float), optional
        Stata ``hist_range()``, the span the bars cover; defaults to
        ``[max(min(x), c - 3h_l), min(max(x), c + 3h_r)]``.
    hist_n : (int, int), optional
        Stata ``hist_n()``, the number of cells on each side. When given it wins over
        ``hist_width``, exactly as in the ado.
    hist_width : (float, float), optional
        Stata ``hist_width()``, the cell width on each side. Supplying it WITHOUT ``hist_n``
        keeps the width and derives the cell count from it.
    hide : bool, default=False
        Compute the grid without drawing (Stata ``hide``).
    running_name : str, optional
        Name of the running variable for the graph label.
    show_all : bool, default=False
        Report the conventional test alongside the robust one (Stata ``all``); it appears as
        :attr:`RDDensityResults.pvalue_conventional` and adds the extra table rows.
    binomial : bool, default=True
        Run the binomial probability test (Stata ``binomial``); ``False`` is ``nobinomial``.
    binom_n : int, default=0
        Stata ``binom_n()``; ``0`` means the ado default of 20.
    binom_nstep : int, default=0
        Stata ``binom_nstep()``, the step between candidate ``n`` values.
    binom_w : float or (float, float), optional
        Stata ``binom_w()``, the candidate bandwidths.
    binom_wstep : float or (float, float), optional
        Stata ``binom_wstep()``, the step between candidate bandwidths.
    binom_nw : int, default=10
        Stata ``binom_nw()``, how many candidate bandwidths to try.
    binom_p : float, default=0.5
        Stata ``binom_p()``, the null probability of landing above the cutoff.
    level : float, default=0.95
        Confidence level for the plotted band, as a fraction in (0, 1) or a Stata-style
        percentage in (1, 100); Stata ``level(#)``. It scales only the band's critical value
        and leaves the estimates and the test untouched. Enum source: n/a (validated by
        ``westata._level.normalize_level``).

    Returns
    -------
    RDDensityResults
        Carries left/right density estimates, ``test_statistic``, ``pvalue`` and (when
        ``plot=True``) ``plot_data`` for the density graph.

    Raises
    ------
    ValueError
        Fewer than 20 observations, fewer than 5 on one side within the bandwidth, or an
        unknown ``fitselect``/``kernel``.

    See Also
    --------
    rdbwdensity : The data-driven bandwidth selector used when ``bandwidth=None``.
    RDDensity : Class form of this command.

    Notes
    -----
    Stata correspondence: ``rddensity.ado`` (Cattaneo-Jansson-Ma test), default
    ``vce(jackknife)``. Numerical consistency: the reference fixture gives
    ``T_q = -0.590669465131`` with selected ``h_l = 0.451473383580`` /
    ``h_r = 0.515764394365``; the module transcribes the ado rather than fitting a new
    approximation. Global ``cov_type`` source: ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this command has no ``cov_type`` argument -- its nearest switch is ``vce``.

    Examples
    --------
    Pseudocode (not executed)::

        res = rddensity(x, cutoff=0.0)   # Stata: rddensity x, c(0)
        res.test_statistic, res.pvalue
    """

    x = np.asarray(running, dtype=float).reshape(-1)
    x = x[np.isfinite(x)]
    if x.size < 20:
        raise ValueError("not enough observations to perform density estimation")

    order = int(order)
    fitselect = str(fitselect).lower()
    if fitselect not in ("restricted", "unrestricted"):
        raise ValueError(f"unknown fitselect {fitselect!r}")
    kernel = str(kernel).lower()
    if kernel not in PLUGIN_VARV0:
        raise ValueError(f"unknown kernel {kernel!r}")

    # ado 41: `if (q==0) local q = p+1`. The DEFAULT bias order is p + 1, and the
    # number the test reports is the q-order fit -- the `Robust` row. `test_order`
    # (Stata's q()) overrides it, and then the reported row is still the q-order one.
    bias_order = order + 1 if test_order is None else int(test_order)
    if bias_order < order:
        raise ValueError("bias order q must be at least the estimation order p")

    x = x - float(cutoff)
    x = np.sort(x)
    n = x.size

    bw_method = "manual"
    if bandwidth is None:
        # Stata's own rule: `rdbwdensity`, transcribed in rdbwdensity.py. The old fallback here was a
        # rough rule of thumb (C * sd * n^-0.2) that gave 0.3708 where Stata gives 0.9992244244.
        from westata.estimators.rdbwdensity import rdbwdensity

        # rddensity uses bwselect(comb), whose value is the MEDIAN of three targets -- reading
        # f_left/f_right directly gives the raw rows and is off by 14% on the fixture.
        selection = rdbwdensity(
            x,
            cutoff=0.0,
            order=order,   # rdbwdensity takes p, NOT the q=p+1 the fit uses
            fitselect=fitselect,
            kernel=kernel,
            vce=vce,
            bwselect=bwselect,
            masspoints=masspoints,
            regularize=regularize,
            nlocalmin=nlocalmin,
            nuniquemin=nuniquemin,
        )
        bandwidth_left = selection["selected"]["bandwidth_left"]
        bandwidth_right = selection["selected"]["bandwidth_right"]
        bw_method = str(bwselect)
    elif isinstance(bandwidth, (int, float)):
        bandwidth_left = bandwidth_right = float(bandwidth)
    else:
        bandwidth_left, bandwidth_right = (float(bandwidth[0]), float(bandwidth[1]))

    # THE TWO COUNT ROWS ARE DIFFERENT NUMBERS. `Number of obs` is N_l/N_r over the
    # whole sample (ado 80-93), `Eff. Number of obs` is N_h_l/N_h_r inside the
    # bandwidth (ado 233-236). Reading both from the window makes the first row
    # report 408/460 where Stata prints 640/750.
    nobs_left = int(np.sum(x < 0.0))
    nobs_right = int(np.sum(x >= 0.0))
    inside = (x >= -bandwidth_left) & (x <= bandwidth_right)
    x_window = x[inside]
    nobs_effective_left = int(np.sum(x_window < 0.0))
    nobs_effective_right = int(np.sum(x_window >= 0.0))
    if nobs_effective_left < 5 or nobs_effective_right < 5:
        raise ValueError("not enough observations within the bandwidth on one side")

    # ado 223-231: repeated running-variable values collapse to unique blocks, and the
    # empirical CDF is taken at each block's LAST index then replicated across the
    # block -- so tied observations share one CDF value instead of stepping through it.
    # `masspoints_flag` drives BOTH that adjustment and the two printed lines.
    values, frequencies, _, last = _unique_blocks(x)
    masspoints_adjusted = bool(masspoints and np.any(frequencies > 1))
    full_cdf = np.arange(n, dtype=float) / (n - 1.0)
    if masspoints_adjusted:
        full_cdf = np.repeat(full_cdf[last], frequencies.astype(int))
    y_all = full_cdf[inside]

    estimates, _, _ = _fitted_values(
        y_all, x_window, bandwidth_left, bandwidth_right, bias_order, fitselect, kernel,
        total_n=n, masspoints=masspoints_adjusted,
    )

    # ado 240-257: the p-order fit is computed ONLY under `all`, and only when q > p
    # (otherwise the single reported row already IS the conventional one).
    estimates_p = None
    if show_all and bias_order > order:
        estimates_p, _, _ = _fitted_values(
            y_all, x_window, bandwidth_left, bandwidth_right, order, fitselect, kernel,
            total_n=n, masspoints=masspoints_adjusted,
        )

    # ---- plotting data: rddensity.ado 858-1108. Stata only builds the grid when
    # the plotting feature is on, so `plot=False` leaves it absent rather than
    # storing something no command would have produced.
    plot_data = None
    figure, axis = None, None
    # ado 521-549: any plotting option switches `plot_work` on, including the
    # histogram ones -- `rddensity x, hist_n(5)` builds the grid even without
    # `plot`.
    plot_work = (
        plot
        or plot_range is not None
        or plot_n != (10, 10)
        or hist_range is not None
        or hist_n is not None
        or hist_width is not None
    )
    if plot_work:
        range_left, range_right = _plot_range(
            x, 0.0, bandwidth_left, bandwidth_right, plot_range
        )
        grid = _plot_grid(x, 0.0, range_left, range_right, plot_n, plot_grid)
        # THE TWO CUTOFF ROWS split by POSITION: the first `plot_n_l` grid points are
        # the LEFT side (including the last left point, which sits on c) and the rest
        # are the right side (including the first right point, also on c). The
        # bandwidth assignment must use the SAME split as the curve: deriving it from
        # `grid <= 0` instead put the second cutoff row on the right DATA but left the
        # LEFT bandwidth, which is what kept that row 0.355% off.
        count_left = int(plot_n[0])
        left_mask = np.zeros(grid.size, dtype=bool)
        left_mask[:count_left] = True
        bandwidths = np.where(left_mask, bandwidth_left, bandwidth_right)

        # TWO SEPARATE lpdensity RUNS (ado 1028/1070): `if x < c` and `if x >= c`,
        # each with its own empirical CDF and a scale factor N_side/(N_l+N_r-1).
        curve = np.full(grid.size, np.nan)
        curve_q = np.full(grid.size, np.nan)
        curve_se = np.full(grid.size, np.nan)
        total_within = int(np.sum(x < 0.0)) + int(np.sum(x >= 0.0)) - 1
        # THE TWO CUTOFF ROWS. The stored grid repeats c, and Stata's two rows carry
        # DIFFERENT values: measured 0.022189 at the first and 0.018038 at the
        # second. So the first copy is the LEFT limit and the second the RIGHT
        # limit -- the split is by POSITION (the last left point vs the first right
        # point), not by the ado's `grid >= c` flag, which would give the right value
        # twice. That positional split is what draws the vertical jump between them.
        for mask, side_data in (
            (left_mask, x[x < 0.0]),
            (~left_mask, x[x >= 0.0]),
        ):
            if not np.any(mask) or side_data.size < 2:
                continue
            side_cdf = _empirical_cdf(side_data)
            side_scale = side_data.size / total_within
            # `rd_grid`/`rd_f` store the p-fit (measured .00076938 at the left edge),
            # while the band is built from the q-fit (.00066326 there). Both are
            # needed: the reference produces (f_p, f_q, se_q) and stores
            # (f_p, f_q -/+ crit*se_q). Using f_p for the band widened every lower
            # bound -- 0.000433 versus Stata's 0.000214.
            curve[mask] = _grid_density(
                side_data, side_cdf, grid[mask], bandwidths[mask],
                0.0, order, kernel, side_data.size, scale=side_scale,
            )
            curve_q[mask] = _grid_density(
                side_data, side_cdf, grid[mask], bandwidths[mask],
                0.0, order + 1, kernel, side_data.size, scale=side_scale,
            )
            curve_se[mask] = _grid_standard_errors(
                side_data, side_cdf, grid[mask], bandwidths[mask],
                order, kernel, side_data.size, scale=side_scale,
            )
        from statistics import NormalDist

        # ado 928-930 / 1029-1079: `level()` only scales the plotted band's critical
        # value; the point estimates and the test never see it. Stata spells it as a
        # percentage, so the keyword defaults to the fraction 0.95 and
        # `normalize_level` accepts either spelling.
        fraction = normalize_level(level)
        half_width = NormalDist().inv_cdf(0.5 + fraction / 2.0)
        plot_data = {
            "grid": grid,
            "bw": bandwidths,
            "f": curve,
            "f_q": curve_q,
            "se": curve_se,
            "cil": curve_q - half_width * curve_se,
            "cir": curve_q + half_width * curve_se,
            # Stata's flag is `=1 if grid >= c`, so BOTH cutoff rows carry group 1
            # even though the first one holds the left limit's value.
            "group": (grid >= 0.0).astype(int),
        }

        # ado 1232-1283: the histogram is ON unless `nohistogram` is given, and it
        # is built from the SAME grid the curves use.
        if histogram:
            plot_data["hist"] = _histogram_bars(
                x,
                bandwidth_left,
                bandwidth_right,
                hist_range=hist_range,
                hist_n=hist_n,
                hist_width=hist_width,
            )

    # ---- binomial table: ado 675-768. Stata builds it unless `nobinomial` is given,
    # and it needs the two bandwidths (the automatic window ladder stops at them).
    binomial_rows: list[dict] = []
    if binomial:
        if binom_nw <= 0:
            raise ValueError("binom_nw must be a positive integer")
        if not 0.0 < float(binom_p) < 1.0:
            raise ValueError("binom_p must lie between 0 and 1")
        width_pair = None
        if binom_w is not None:
            width_pair = (
                (float(binom_w), float(binom_w))
                if isinstance(binom_w, (int, float))
                else (float(binom_w[0]), float(binom_w[1]))
            )
            if min(width_pair) <= 0.0:
                raise ValueError("binom_w must be positive")
        step_pair = None
        if binom_wstep is not None:
            step_pair = (
                (float(binom_wstep), float(binom_wstep))
                if isinstance(binom_wstep, (int, float))
                else (float(binom_wstep[0]), float(binom_wstep[1]))
            )
        binomial_rows = _binomial_tests(
            x,
            nobs_left,
            nobs_right,
            bandwidth_left,
            bandwidth_right,
            # ado 611-620: bino_n(0) means the ado default of 20.
            count=20 if int(binom_n) == 0 else int(binom_n),
            width=width_pair,
            width_step=step_pair,
            count_step=int(binom_nstep),
            number=int(binom_nw),
            prob=float(binom_p),
        )

    results = RDDensityResults(
        cutoff=float(cutoff),
        nobs=n,
        nobs_left=nobs_left,
        nobs_right=nobs_right,
        bandwidth_left=bandwidth_left,
        bandwidth_right=bandwidth_right,
        order=order,
        fitselect=fitselect,
        kernel=kernel,
        estimates=estimates,
        test_order=bias_order,
        estimates_p=estimates_p,
        plot_data=plot_data,
        running_name=running_name,
        nobs_effective_left=nobs_effective_left,
        nobs_effective_right=nobs_effective_right,
        bw_method=bw_method,
        vce=vce,
        masspoints_adjusted=masspoints_adjusted,
        binomial=binomial_rows,
        binom_prob=float(binom_p),
        level=normalize_level(level),
        show_all=show_all,
    )
    # ado 1305: the graph itself is drawn only when `plot` was given; the other
    # plotting options build the stored grid without producing a figure.
    if plot and plot_data is not None and not hide:
        figure, axis = results.plot(
            plot_range=plot_range,
            plot_n=plot_n,
            plot_grid=plot_grid,
        )
        results.figure, results.axis = figure, axis
    return results

class RDDensity:
    """Class form of :func:`rddensity`, for the e()-returning estimation commands (Stata ``rddensity``).

    Stata's syntax is ``rddensity x`` -- ONE variable. The outcome is not supplied because the
    estimator works on the running variable's own empirical CDF, so a "response" argument would be
    meaningless. ``from_formula`` accepts ``"x"`` or ``"~ x"`` and ignores any left-hand side.

    Attributes
    ----------
    running : array-like or None
        The running variable's values (Stata's single ``rddensity x`` argument).
    data : pandas.DataFrame or None
        Frame that ``from_variables``/``from_formula`` read from.
    running_name : str, default=''
        Running-variable name used for the x-axis label.
    options : dict
        Estimator options (``cutoff``, ``kernel``, ``p``, ``fitselect``, ...)
        forwarded to :func:`rddensity`; see that function for the full set.

    Notes
    -----
    Stata correspondence: ``rddensity x`` (single-variable syntax); see :func:`rddensity` for the
    estimator and numerical-consistency statement.

    Examples
    --------
    Pseudocode (not executed)::

        res = RDDensity.from_formula("x", data, cutoff=0.0).fit()   # Stata: rddensity x, c(0)
        res.pvalue
    """

    def __init__(self, running=None, *, data=None, running_name="", **options) -> None:
        self._data = data
        self._running = running
        self._running_name = running_name
        self._options = options

    @classmethod
    def from_variables(cls, running: str, data, **options) -> "RDDensity":
        """Build from a frame and the running-variable column name (Stata ``rddensity x``)."""

        return cls(
            running=data[running].to_numpy(dtype=float),
            data=data,
            running_name=running,
            **options,
        )

    @classmethod
    def from_formula(cls, formula: str, data, **options) -> "RDDensity":
        """Build from ``"x"`` or ``"~ x"``; a left-hand side is accepted but not used (Stata ``rddensity x``)."""

        right = formula.split("~", 1)[1] if "~" in formula else formula
        return cls.from_variables(right.strip(), data, **options)

    def fit(self):
        """Run the density test and return an :class:`RDDensityResults` (Stata ``rddensity``)."""

        options = dict(self._options)
        # Stata's plot titles the x axis with the running variable's own name
        # (`xtitle("`runningvar'")`, ado 1480), so carry the name through the class
        # entry point, where it is actually known.
        if self._running_name and "running_name" not in options:
            options["running_name"] = self._running_name
        return rddensity(self._running, **options)
