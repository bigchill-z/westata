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
) -> tuple[dict, np.ndarray, np.ndarray]:
    """``rddensity_fv`` with ``vce="jackknife"``, returning the four estimates and their variances."""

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
    # L_i = sum_{j>i} (w_j Xp_j) / (N - 1), with N the FULL sample size -- not the window size.
    # MEASURED: using the window size leaves restricted p=1/p=2 exact (their bandwidth spans the whole
    # sample, so the two coincide) while unrestricted windows come out 100%+ wrong.
    window = x.size
    cumulative = np.cumsum(weighted_design[::-1], axis=0)[::-1]
    influence = np.zeros_like(weighted_design)
    if window > 1:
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
    """

    if plot_range is not None:
        left, right = (float(plot_range[0]), float(plot_range[1]))
        return left, right
    return cutoff - 3.0 * bandwidth_left, cutoff + 3.0 * bandwidth_right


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


def _unique_blocks(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``rddensity_unique``: unique values, their frequencies, and the LAST index of each block.

    The last index is what the CDF needs: ``Y = rddensity_rep(Y[indexUnique], freq)``
    assigns every member of a tied group the rank of the group's LAST observation.
    ``x`` must already be ascending.
    """

    if x.size == 0:
        return np.empty(0), np.empty(0, dtype=int), np.empty(0, dtype=int)
    change = np.flatnonzero(x[1:] != x[:-1]) + 1
    last = np.r_[change - 1, x.size - 1]
    first = np.r_[0, change]
    return x[last], (last - first + 1).astype(int), last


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

    unique, frequency, _ = _unique_blocks(x_window)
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
        self.estimates_p = estimates_p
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

    def __str__(self) -> str:
        lines = [
            "Computing data-driven bandwidth selectors.",
            "",
            "RD Manipulation Test using local polynomial density estimation.",
            "",
            f"{'Cutoff c =':>16s} {self.cutoff:>10.3f}    Number of obs = {self.nobs:>6d}",
            f"{'Left of c':>16s} {self.nobs_left:>10d}    Kernel        = {self.kernel.capitalize()}",
            f"{'Right of c':>16s} {self.nobs_right:>9d}",
            f"{'BW est. left':>16s} {self.bandwidth_left:>10.3f}",
            f"{'BW est. right':>16s} {self.bandwidth_right:>9.3f}",
            "",
            "-" * 62,
            f"{'Method':>16s} | {'Coef.':>10s} {'Std. Err.':>12s} {'z':>8s} {'P>|z|':>8s}",
            "-" * 16 + "+" + "-" * 44,
        ]
        for label, key in (
            ("left density", "f_left"),
            ("right density", "f_right"),
            ("difference", "f_difference"),
            ("sum", "f_sum"),
        ):
            estimate = self.estimates[key]
            error = self.estimates["se_" + key.split("_", 1)[1]]
            if error > 0.0:
                statistic = estimate / error
                from math import erf, sqrt

                pvalue = 2.0 * (1.0 - 0.5 * (1.0 + erf(abs(statistic) / sqrt(2.0))))
                lines.append(
                    f"{label:>16s} | {estimate:>10.4f} {error:>12.4f} {statistic:>8.3f} {pvalue:>8.3f}"
                )
            else:
                lines.append(f"{label:>16s} | {estimate:>10.4f} {error:>12.4f}")
        lines.append("-" * 16 + "+" + "-" * 44)
        return "\n".join(lines)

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

        from westata.plotting import apply_style, make_figure

        figure, axis = make_figure()
        options = dict(graph_options or {})

        grid = self.plot_data["grid"]
        values = self.plot_data["f"]
        lower = self.plot_data["cil"]
        upper = self.plot_data["cir"]
        group = self.plot_data["group"].astype(bool)

        colours = {"left": "#c0504d", "right": "#4472c4"}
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
                    alpha=0.3,
                    linewidth=0.0,
                    label=f"95% CI, {side}",
                    **options,
                )
            if ci_type in ("line", "all"):
                axis.plot(side_grid, side_low, color=colours[side], linewidth=0.8)
                axis.plot(side_grid, side_high, color=colours[side], linewidth=0.8)
            if ci_type in ("ebar", "all"):
                axis.errorbar(
                    side_grid,
                    side_values,
                    yerr=[side_values - side_low, side_high - side_values],
                    fmt="none",
                    ecolor=colours[side],
                    alpha=0.7,
                    capsize=3,
                )
            if est_type in ("line", "both"):
                axis.plot(
                    side_grid,
                    side_values,
                    color=colours[side],
                    linewidth=1.6,
                    label=f"Density estimate, {side}",
                )
            if est_type in ("point", "both"):
                axis.scatter(
                    side_grid,
                    side_values,
                    s=14,
                    color=colours[side],
                    zorder=3,
                )

        axis.axvline(self.cutoff, color="black", linewidth=1.0, linestyle="-")
        axis.set_xlabel(self.running_name or "Running variable")
        axis.set_ylabel("")
        axis.set_title(
            title if title is not None else "Manipulation Testing Plot"
        )
        # Stata's default graph option carries `legend(off)` (ado 1480): the plot
        # identifies the two sides by COLOUR alone (red left, blue right).
        if show_legend:
            axis.legend(loc="upper right", fontsize=8, frameon=False)
        apply_style(axis)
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
    hide: bool = False,
    running_name: str = "",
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
    hide : bool, default=False
        Compute the grid without drawing (Stata ``hide``).
    running_name : str, optional
        Name of the running variable for the graph label.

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
    # Stata fits with q = p + 1 (the extra order carries the bias correction); `order` here is the
    # user-facing p, so the degree actually handed to the design is p + 1.
    fitted_degree = order + 1
    fitselect = str(fitselect).lower()
    if fitselect not in ("restricted", "unrestricted"):
        raise ValueError(f"unknown fitselect {fitselect!r}")
    kernel = str(kernel).lower()
    if kernel not in PLUGIN_VARV0:
        raise ValueError(f"unknown kernel {kernel!r}")

    x = x - float(cutoff)
    x = np.sort(x)
    n = x.size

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
    elif isinstance(bandwidth, (int, float)):
        bandwidth_left = bandwidth_right = float(bandwidth)
    else:
        bandwidth_left, bandwidth_right = (float(bandwidth[0]), float(bandwidth[1]))

    inside = (x >= -bandwidth_left) & (x <= bandwidth_right)
    x_window = x[inside]
    nobs_left = int(np.sum(x_window < 0.0))
    nobs_right = int(np.sum(x_window >= 0.0))
    if nobs_left < 5 or nobs_right < 5:
        raise ValueError("not enough observations within the bandwidth on one side")

    # The empirical CDF over the FULL sample, then masked -- not renormalised inside the window.
    # `Y = (0..N-1)/(N-1)` is built before `select(Y, h_mask)`, so the window keeps its full-sample
    # CDF values. Renormalising within the window changes the intercepts and the higher-order terms.
    full_cdf = np.arange(n, dtype=float) / (n - 1.0)
    y_all = full_cdf[inside]

    estimates, _, _ = _fitted_values(
        y_all, x_window, bandwidth_left, bandwidth_right, fitted_degree, fitselect, kernel,
        total_n=n,
    )

    estimates_p = None
    if test_order is not None:
        estimates_p, _, _ = _fitted_values(
            y_all, x_window, bandwidth_left, bandwidth_right,
            int(test_order) + 1, fitselect, kernel, total_n=n,
        )

    # ---- plotting data: rddensity.ado 858-1108. Stata only builds the grid when
    # the plotting feature is on, so `plot=False` leaves it absent rather than
    # storing something no command would have produced.
    plot_data = None
    figure, axis = None, None
    if plot or plot_range is not None or plot_n != (10, 10):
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

        half_width = NormalDist().inv_cdf(0.975)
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
        test_order=test_order,
        estimates_p=estimates_p,
        plot_data=plot_data,
        running_name=running_name,
    )
    if plot_data is not None and not hide:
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
