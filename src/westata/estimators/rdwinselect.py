"""Stata's ``rdwinselect`` -- choose the local-randomization window.

TRANSCRIBED FROM ``rdlocrand/rdwinselect.ado``. The procedure walks a sequence of nested windows
outward from the cutoff and, for each, tests whether the covariates are balanced. The recommended
window is the last one before the first failed balance test (default level 0.15).

THE WINDOW SEQUENCE. Stata builds it by observation count, not by a fixed grid: starting from a minimum
number of observations per side, each step adds ``obsstep`` observations, so the windows are defined by
ORDER STATISTICS of the running variable. That is why the reported bounds are odd-looking numbers like
-0.4183 rather than round values.

TWO CRITERIA, both reported per window:
    balance p-value    the covariate balance test (this is the one that selects the window)
    binomial p-value   whether the treated share inside the window matches its global share

Notes
-----
Stata correspondence: ``rdlocrand/rdwinselect.ado``. Numerical consistency: the window
sequence is defined by order statistics as in the ado; the module transcribes the ado's walk
and balance tests and makes no separate digit-match claim against Stata output.
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pandas as pd


def _binomial_pvalue(count_treated: int, count_total: int) -> float:
    """Stata's ``bitest treated = 1/2``: two-sided p-value against a probability of ONE HALF.

    Two things have to be right.

    The null is NOT the sample-wide treated share. Stata tests whether the window holds equal numbers
    above and below the cutoff, so the hypothesised probability is 0.5 however lopsided the whole
    sample is. Using the sample share collapsed every p-value to zero on a sample that is 97.6%
    treated.

    The two-sided p-value doubles the SMALLER tail, ``2 * min(P(X<=k), P(X>=k))``, and is not
    ``2 * P(X>=k)``. Those agree only while ``k <= n/2``. On the rd_fixture the window with 36 below
    and 34 above (n = 70) has ``2 * P(X>=34) = 0.95 x 2``, which saturates at 1.0, while Stata reports
    ``r(p) = 0.90497452645946`` -- that is the smaller (upper) tail doubled. MEASURED: Stata's own
    ``bitest t = 1/2`` on 34 of 70 returns 0.90497452645946, matching this function.
    """

    if count_total == 0:
        return float("nan")
    from scipy.special import bdtr

    # Avoid building binomial coefficients and overflowing 2**n on wide windows.
    tail = min(count_treated, count_total - count_treated)
    return min(1.0, 2.0 * float(bdtr(tail, count_total, 0.5)))


def _approximate_balance(
    x: np.ndarray, values: np.ndarray, treated: np.ndarray, order: int, statistic: str
) -> float:
    """Return the smallest covariate p-value (rdwinselect.ado 510-530, 604)."""
    from scipy import stats

    if statistic == "ranksum":
        return float(min(
            stats.mannwhitneyu(v[treated], v[~treated], method="asymptotic",
                               use_continuity=False).pvalue for v in values.T
        ))
    if statistic == "ksmirnov":
        n1 = treated.sum()
        scale = math.sqrt(n1 * (len(x) - n1) / len(x))
        return float(min(
            stats.kstwobign.sf(scale * stats.ks_2samp(
                v[treated], v[~treated], method="asymp"
            ).statistic) for v in values.T
        ))

    # Stata includes the constant. The two-group HC2 variance reduces to
    # the sum of the two sample variances divided by their group counts.
    if order == 0:
        left, right = values[~treated], values[treated]
        if min(len(left), len(right)) < 2:
            return float("nan")
        effect = right.mean(axis=0) - left.mean(axis=0)
        variance = left.var(axis=0, ddof=1) / len(left) + right.var(axis=0, ddof=1) / len(right)
    else:
        # rdlocrand_hc.ado 17-24,39-62: interacted polynomial, HC3 by default.
        if len(x) <= 2 * (order + 1):
            raise ValueError("rdwinselect: too few observations for polynomial adjustment")
        powers = np.polynomial.polynomial.polyvander(x / np.max(np.abs(x)), order)
        design = np.column_stack((powers, powers * treated[:, None]))
        if np.linalg.matrix_rank(design) < design.shape[1]:
            raise ValueError("rdwinselect: too few distinct scores for polynomial adjustment")
        q, r = np.linalg.qr(design)
        leverage = np.einsum("ij,ij->i", q, q)
        if np.any(leverage >= 1 - 1e-10):
            raise ValueError("rdwinselect: polynomial adjustment has unit leverage")
        contrast = np.linalg.solve(r, q.T)[order + 1]
        effect = contrast @ values
        residual = values - q @ (q.T @ values)
        variance = np.sum((residual * (contrast / (1 - leverage))[:, None]) ** 2, axis=0)
    valid = variance > 0
    if not valid.any():
        return float("nan")
    return float(2 * stats.norm.sf(np.max(np.abs(effect[valid]) / np.sqrt(variance[valid]))))


def _balance_pvalue(
    values: np.ndarray, treated: np.ndarray, rng: np.random.Generator, reps: int, statistic: str
) -> float:
    """Use the same assignments for all covariates (rdwinselect.ado 536-578)."""
    from scipy.stats import rankdata

    count = int(treated.sum())
    total = treated.size
    if statistic == "ksmirnov":
        order = np.argsort(values, axis=0)
        ordered = np.take_along_axis(values, order, axis=0)
        ends = np.vstack((ordered[1:] != ordered[:-1], np.ones(values.shape[1], dtype=bool)))
        positions = np.arange(1, total + 1)[:, None]

        def magnitude(group):
            # The two empirical CDFs can only differ after a complete tie block.
            cumulative = np.cumsum(group[order], axis=0)
            gap = np.abs(total * cumulative - positions * count)
            return np.max(np.where(ends, gap, 0), axis=0)
    else:
        if statistic == "ranksum":
            values = rankdata(values, axis=0)

        def magnitude(group):
            return np.abs(values[group].mean(axis=0) - values[~group].mean(axis=0))

    observed = magnitude(treated)
    exceed = np.zeros(values.shape[1], dtype=int)
    permuted = np.empty(total, dtype=bool)
    for _ in range(reps):
        permuted.fill(False)
        permuted[rng.choice(total, size=count, replace=False)] = True
        exceed += magnitude(permuted) >= observed
    return float((exceed.min() + 1) / (reps + 1))


class RDWinSelectResults:
    """Outcome of ``rdwinselect``: the per-window table and the recommended window (Stata ``rdwinselect``).

    Attributes
    ----------
    cutoff : float
        The cutoff ``c()``.
    windows : list of (float, float)
        Candidate ``(left, right)`` windows, defined by order statistics.
    balance_pvalues, binomial_pvalues : list of float
        Per-window balance-test and binomial-test p-values.
    counts_left, counts_right : list of int
        Observation counts per side at each window.
    recommended : int or None
        Index into ``windows`` of the selected window; ``None`` when the first window fails or covariates are absent.
    window_left, window_right : float
        Bounds of the recommended window (properties); ``nan`` when ``recommended`` is ``None``.
    level : float
        Balance p-value threshold (default 0.15) used for selection.
    reps : int
        Number of permutations for the balance test.
    statistic : str
        Balance-test statistic. Enum source: the ``statistic`` check in
        ``westata.estimators.rdwinselect`` (``'diffmeans'``).

    See Also
    --------
    rdwinselect : Compute this result.

    Notes
    -----
    Stata correspondence: ``rdwinselect.ado``; fields mirror its per-window ``r()`` table.
    Numerical consistency: the window sequence is built from order statistics as in the ado;
    no separate digit-match claim is made here.

    Examples
    --------
    Pseudocode (not executed)::

        res = rdwinselect(x, seed=1)   # Stata: rdwinselect x, seed(1)
        res.window_left, res.window_right
    """

    def __init__(
        self,
        *,
        cutoff: float,
        windows: list[tuple[float, float]],
        balance_pvalues: list[float],
        binomial_pvalues: list[float],
        counts_left: list[int],
        counts_right: list[int],
        recommended: int | None,
        level: float,
        reps: int,
        statistic: str,
    ) -> None:
        self.cutoff = cutoff
        self.windows = windows
        self.balance_pvalues = balance_pvalues
        self.binomial_pvalues = binomial_pvalues
        self.counts_left = counts_left
        self.counts_right = counts_right
        self.recommended = recommended
        self.level = level
        self.reps = reps
        self.statistic = statistic

    @property
    def window_left(self) -> float:
        return self.windows[self.recommended][0] if self.recommended is not None else float("nan")

    @property
    def window_right(self) -> float:
        return self.windows[self.recommended][1] if self.recommended is not None else float("nan")

    def to_dict(self) -> dict:
        """The recommended window plus the whole per-window table (Stata ``rdwinselect``)."""

        return {
            "cutoff": self.cutoff,
            "recommended_index": self.recommended,
            "window_left": self.window_left,
            "window_right": self.window_right,
            "level": self.level,
            "reps": self.reps,
            "statistic": self.statistic,
            "windows": [list(window) for window in self.windows],
            "balance_pvalues": self.balance_pvalues,
            "binomial_pvalues": self.binomial_pvalues,
            "counts_left": self.counts_left,
            "counts_right": self.counts_right,
        }

    def to_frame(self) -> "pd.DataFrame":
        """One row per candidate window, as a DataFrame (Stata ``rdwinselect``)."""

        return pd.DataFrame(
            {
                "window_left": [window[0] for window in self.windows],
                "window_right": [window[1] for window in self.windows],
                "count_left": self.counts_left,
                "count_right": self.counts_right,
                "balance_pvalue": self.balance_pvalues,
                "binomial_pvalue": self.binomial_pvalues,
                "recommended": [
                    self.recommended is not None and index == self.recommended
                    for index in range(len(self.windows))
                ],
            }
        )

    def __str__(self) -> str:
        lines = [
            "",
            "Window selection for RD under local randomization",
            "",
            f"Cutoff c = {self.cutoff:4.2f}",
            "",
            f"{'Window':>18s} | {'Bal. test':>10s} {'Bin. test':>10s} {'Obs<c':>7s} {'Obs>=c':>7s}",
            "-" * 18 + "+" + "-" * 39,
        ]
        for index, (left, right) in enumerate(self.windows):
            marker = " *" if index == self.recommended else ""
            lines.append(
                f"[{left:8.4f}, {right:7.4f}] | "
                f"{self.balance_pvalues[index]:>10.3f} "
                f"{self.binomial_pvalues[index]:>10.3f} "
                f"{self.counts_left[index]:>7d} {self.counts_right[index]:>7d}{marker}"
            )
        lines.append("-" * 18 + "+" + "-" * 39)
        if self.recommended is None:
            lines.append(f"No window recommended at the {self.level:.2f} level.")
        else:
            lines.append(
                f"Recommended window = [{self.window_left:.4f}, {self.window_right:.4f}]"
            )
        return "\n".join(lines)


def rdwinselect(
    running,
    *,
    covariates=None,
    cutoff: float = 0.0,
    obsmin: int = 10,
    obsstep: int = 5,
    windows: int = 10,
    level: float = 0.15,
    reps: int = 1000,
    statistic: str = "diffmeans",
    wasymmetric: bool = False,
    wmasspoints: bool = False,
    nwindows: int = 10,
    dropmissing: bool = False,
    order: int = 0,
    approximate: bool = False,
    seed: int | None = None,
) -> RDWinSelectResults:
    """Stata's ``rdwinselect``: find the last balanced window before the first rejection.

    ``obsmin`` and ``obsstep`` control the sequence of windows by observation count, mirroring
    Stata's ``obsmin()`` and ``obsstep()``. ``covariates=None`` only constructs the windows,
    without computing a balance p-value or recommendation.

    Parameters
    ----------
    running : array_like
        Running variable.
    covariates : array_like, optional
        Covariates to balance-test; ``None`` omits the balance test.
    cutoff : float, default=0.0
        Stata ``c()``.
    obsmin : int, default=10
        Minimum observations per side (Stata ``obsmin()``).
    obsstep : int, default=5
        Observations added per step (Stata ``obsstep()``).
    windows : int, default=10
        Number of windows (Stata ``windows()``).
    level : float, default=0.15
        Balance p-value threshold for selecting the window (Stata ``level()``).
    reps : int, default=1000
        Permutations per balance test (Stata ``reps()``).
    statistic : {'diffmeans', 'ksmirnov', 'ranksum'}, default='diffmeans'
        Balance-test statistic (Stata ``statistic()``). Enum source: the ``statistic``
        check in ``westata.estimators.rdwinselect``.
    wasymmetric : bool, default=False
        Allow asymmetric windows (Stata ``wasymmetric``).
    wmasspoints : bool, default=False
        Walk by mass points instead of observation counts (Stata ``wmasspoints``).
    nwindows : int, default=10
        Stata ``nwindows()`` alias for ``windows``.
    dropmissing : bool, default=False
        Warn about dropped missing covariate values (Stata ``dropmissing``).
    order : int, default=0
        Polynomial order; ``> 0`` automatically selects the approximate p-value.
    approximate : bool, default=False
        Use the large-sample approximate p-value (Stata ``approximate``).
    seed : int, optional
        Seed for the permutation generator.

    Returns
    -------
    RDWinSelectResults
        Carries the per-window ``balance_pvalues``/``binomial_pvalues`` table and the
        ``recommended`` index (``window_left``/``window_right`` properties give its bounds).

    Raises
    ------
    ValueError
        If ``order`` is negative, or ``obsmin``/``obsstep`` are combined with ``wmasspoints``.

    See Also
    --------
    rdrandinf : The randomization test whose window this selects.

    Notes
    -----
    Stata correspondence: ``rdlocrand/rdwinselect.ado``; windows are built by observation-count
    order statistics, so bounds are odd-looking numbers rather than round grid values.
    Numerical consistency: the module transcribes the ado's balance walk; the ``dropmissing``
    option is measured to make no numeric difference (ado lines 54-59 are display-only). Global ``cov_type`` source: ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; these commands expose no ``cov_type`` argument.

    Examples
    --------
    Pseudocode (not executed)::

        res = rdwinselect(x, covariates=W, reps=1000, seed=1)   # Stata: rdwinselect x, reps(1000)
        res.window_left, res.window_right
    """

    # `nwindows` is Stata's spelling of the same quantity as `windows` (rdwinselect.ado line 19); accept
    # it as an alias rather than forcing the caller to translate their do-file.
    if nwindows != 10:
        windows = nwindows

    # Options must be honoured or refused -- never quietly accepted.
    if dropmissing:
        # Stata's own message (rdwinselect.ado line 55). MEASURED on StataNow 19.5 with a covariate
        # holding 20 missing values: the recommended window and every r() value are IDENTICAL with and
        # without the option. The ado explains why -- lines 54-59 are both inside a branch that only
        # calls `di`, and `marksample touse, novarlist` (line 47) already keeps the covariate's missing
        # values out of the covariate test either way. The other branch merely suggests considering the
        # option (line 58). So there is no numeric difference to reproduce, only this sentence.
        warnings.warn(
            "rdwinselect: Missing values in covariates will be dropped",
            stacklevel=2,
        )
    # `p()` IS NOT AN INDEPENDENT SWITCH. rdwinselect.ado 40:
    #
    #     if `p'>0 local approximate "approximate"
    #
    # so asking for a polynomial order automatically selects the large-sample p-value, and there is no way
    # to request p>0 without it. Reproduce the linkage rather than leaving two knobs where Stata has one.
    polynomial_order = int(order)
    if polynomial_order < 0:
        raise ValueError(f"rdwinselect: order must be non-negative; got {order!r}")
    if polynomial_order > 0:
        approximate = True

    if not approximate and reps < 1 and covariates is not None:
        raise ValueError("rdwinselect: reps must be positive")
    if statistic not in ("diffmeans", "ttest", "ksmirnov", "ranksum"):
        raise ValueError("rdwinselect: unknown statistic")
    if polynomial_order and statistic not in ("diffmeans", "ttest"):
        raise ValueError("rdwinselect: polynomial adjustment requires diffmeans")

    x = np.asarray(running, dtype=float).reshape(-1)
    keep = np.isfinite(x)
    if covariates is not None:
        matrix = np.asarray(covariates, dtype=float)
        if matrix.ndim == 1:
            matrix = matrix[:, None]
        if matrix.ndim != 2 or len(matrix) != len(x) or not matrix.shape[1]:
            raise ValueError("rdwinselect: covariates must have one row per running value")
        keep &= np.isfinite(matrix).all(axis=1)
    x = x[keep] - float(cutoff)
    if not x.size or not (x.min() < 0 <= x.max()):
        raise ValueError("rdwinselect: need complete observations on both sides of the cutoff")
    design = None if covariates is None else matrix[keep]
    if np.any(x[1:] < x[:-1]):
        indices = np.argsort(x, kind="stable")
        x = x[indices]
        if design is not None:
            design = design[indices]
    del keep

    if wmasspoints:
        # ado 136: the observation-count controls contradict a mass-point walk
        if int(obsmin) != 10 or int(obsstep) != 5:
            raise ValueError(
                "obsmin and obsstep are not allowed with wmasspoints: the walk advances one mass "
                "point at a time (ado line 136)"
            )
        # ado 141-145: the option is meaningless without ties in the running variable
        unique_values, multiplicities = np.unique(x, return_counts=True)
        if int(multiplicities.max()) == 1:
            raise ValueError(
                "No mass points detected, cannot set wmasspoints (ado line 145)"
            )
        # ado 171-173 and 249-251: one observation minimum, per-side search, one mass point per step
        obsmin = 1
        obsstep = 1
        wasymmetric = True

    rng = np.random.default_rng(seed) if not approximate else None
    n_total = len(x)
    n_control = int(x.searchsorted(0.0))

    windows_list: list[tuple[float, float]] = []
    balance: list[float] = []
    binomial: list[float] = []
    counts_left: list[int] = []
    counts_right: list[int] = []

    # ---- the window sequence: an exact port of rdlocrand_findwobs_sym
    #
    # This used to be a "position walk plus a snap to order statistics" reconstruction, and it was
    # wrong in two ways that a snap cannot repair: the Mata advances by whole MASS-POINT BLOCKS
    # (`dups`), and it stops one step early when the block it would cross is already large enough.
    # The port below is transcribed from the Mata and reproduces Stata's own output exactly, including
    # the case where fewer than `windows` windows exist: on bw_n1000 with `rdwinselect y x` Stata emits
    # only THREE windows and warns "not enough observations to calculate 10 windows", because the left
    # side has just 24 controls.
    # Keep Mata's 1-based positions, but only inspect ties at visited scores.
    r = np.empty(n_total + 1)
    r[0], r[1:] = 0.0, x

    def block_size(position: int) -> int:
        value = r[position]
        return int(x.searchsorted(value, "right") - x.searchsorted(value))

    def count_ge(threshold: float, low: int, high: int) -> int:
        return max(0, high - max(low - 1, int(x.searchsorted(threshold))))

    def count_le(threshold: float, low: int, high: int) -> int:
        return max(0, min(high, int(x.searchsorted(threshold, "right"))) - low + 1)

    def findwobs_sym(wobs: int, nwin: int, posl: int, posr: int) -> list[float]:
        """Transcription of ``rdlocrand_findwobs_sym``: returns the symmetric half-widths."""

        widths_out: list[float] = []
        n_treated = n_total - n_control
        win = 1
        # the loop guard is the Mata's own: stop as soon as `wobs` observations can no longer be
        # placed on BOTH sides, which is what produces the short window list
        while win <= nwin and wobs < min(posl, n_treated - (posr - n_control - 1)):
            posl_old, posr_old = posl, posr

            # advance the left by whole blocks until it has moved at least `wobs` observations
            while block_size(posl) < wobs and count_ge(r[posl], posl, posl_old) < wobs:
                posl = max(posl - block_size(posl), 1)

            # likewise on the right
            while block_size(posr) < wobs and count_le(r[posr], posr_old, posr) < wobs:
                posr = min(posr + block_size(posr), n_total)

            # force symmetry: whichever side is closer to the cutoff gets pushed out to match
            if abs(r[posl]) < r[posr]:
                posl = n_control + 1 - count_ge(-r[posr], 1, n_control)
            if abs(r[posl]) > r[posr]:
                posr = count_le(abs(r[posl]), n_control + 1, n_total) + n_control

            widths_out.append(max(-r[posl], r[posr]))

            # the Mata's end-of-loop step, which the NEXT window inherits
            posl = max(posl - block_size(posl), 1)
            posr = min(posr + block_size(posr), n_total)
            win += 1

        return widths_out

    # ---- stage 1: the minimum window, `obsmin` observations per side
    spacing = int(obsstep) if int(obsstep) > 0 else 5
    pairs = []
    if wmasspoints:
        # ado 136: wmasspoints is mutually exclusive with obsmin/wobs, and ado 250 sets wobs=1, so BOTH
        # the initial window and every later step advance by one whole block of equal values.
        # MEASURED against Stata on 300 observations tied at 0.1 intervals: `r(wlist_right)` is
        # 0 .1 .2 .3 .4 .5 .6 .7 .8 .9 and the first window is [-0.1, 0], NOT the symmetric [-0.1, 0.1].
        # The asymmetry is intrinsic: the mass point AT the cutoff belongs to the treated side (x >= 0),
        # so a one-block window reaches -0.1 on the left and only 0 on the right.
        spacing = 1
        obsmin_effective = 1
        initial = findwobs_sym(obsmin_effective, 1, n_control, n_control + 1)
        if not initial:
            widths = []
            minimum_width = float("nan")
        else:
            minimum_width = float(initial[0])
            # walk one block at a time, recording each side's own reach
            widths = [minimum_width]
            # Stata's first window on tied data is [-0.1, 0], not the symmetric [-0.1, 0.1]: the mass
            # point AT the cutoff sits on the treated side (x >= 0), so a one-block window reaches one
            # block to the left but only the cutoff itself on the right.
            # NOTE the sign: the downstream code stores POSITIVE half-widths and negates the left one
            # when it appends, so a negative value here would be double-negated.
            pairs = [(abs(float(r[n_control])), 0.0)]
            posl, posr = n_control, n_control + 1
            while len(widths) < int(windows):
                posl_next = max(posl - block_size(posl), 1)
                posr_next = min(posr + block_size(posr), n_total)
                if posl_next == posl and posr_next == posr:
                    break
                posl, posr = posl_next, posr_next
                left_width = abs(float(r[posl]))
                right_width = max(float(r[posr]), 0.0)
                widths.append(max(left_width, right_width))
                pairs.append((left_width, right_width))
        # the symmetric/obsmin path below does not run in this branch
        initial = None

    if not wmasspoints:
        initial = findwobs_sym(int(obsmin), 1, n_control, n_control + 1)
        if not initial:
            # fewer than obsmin observations on one side: Stata cannot build even the first window
            widths = []
        else:
            minimum_width = float(initial[0])
            inside_left = int(np.sum(x[:n_control] >= -minimum_width))
            inside_right = int(np.sum(x[n_control:] <= minimum_width))
            start_left = max(n_control - inside_left, 1)
            start_right = min(n_control + 1 + inside_right, n_total)
            if wasymmetric:
                # rdlocrand_findwobs: the same block walk WITHOUT the equalising move, so each side
                # keeps its own distance and the two half-widths diverge. Recording (left, right)
                # directly is what keeps them apart -- deriving them from a shared symmetric width
                # would force them back together.
                widths = [minimum_width]
                pairs = [(minimum_width, minimum_width)]
                posl, posr = start_left, start_right
                n_treated_side = n_total - n_control
                for _ in range(int(windows) - 1):
                    if spacing >= min(posl, n_treated_side - (posr - n_control - 1)):
                        break
                    posl = max(posl - spacing, 1)
                    posr = min(posr + spacing, n_total)
                    left_width = abs(float(r[posl])) if posl <= n_control else minimum_width
                    right_width = float(r[posr]) if posr > n_control else minimum_width
                    pairs.append((left_width, right_width))
                    widths.append(max(left_width, right_width))
                    posl = max(posl - 1, 1)
                    posr = min(posr + 1, n_total)
            else:
                tail = findwobs_sym(spacing, int(windows) - 1, start_left, start_right)
                widths = [minimum_width] + tail
                pairs = [(width, width) for width in widths]


    for width, (width_left, width_right) in zip(widths, pairs):
        # the width IS an order statistic of |x|, so the boundary point must be included; a strict
        # comparison can drop it by one ULP after the arithmetic that produced `width`
        tolerance = 1e-12 * max(1.0, abs(width))
        start = int(x.searchsorted(-width_left - tolerance))
        stop = int(x.searchsorted(width_right + tolerance, "right"))
        n_left, n_right = n_control - start, stop - n_control
        if min(n_left, n_right) <= 0:
            continue
        windows_list.append((-width_left, width_right))
        counts_left.append(n_left)
        counts_right.append(n_right)
        binomial.append(_binomial_pvalue(n_right, stop - start))
        scores = x[start:stop]
        treated = scores >= 0
        if design is None:
            balance.append(float("nan"))
        elif approximate:
            balance.append(_approximate_balance(
                scores, design[start:stop], treated, polynomial_order, statistic
            ))
        else:
            balance.append(_balance_pvalue(design[start:stop], treated, rng, reps, statistic))

    # rdwinselect.ado 640: stop at the first crossing, even if later windows pass.
    recommended = None
    for index, pvalue in enumerate(balance):
        if not np.isfinite(pvalue) or pvalue <= float(level):
            break
        recommended = index

    return RDWinSelectResults(
        cutoff=float(cutoff),
        windows=windows_list,
        balance_pvalues=balance,
        binomial_pvalues=binomial,
        counts_left=counts_left,
        counts_right=counts_right,
        recommended=recommended,
        level=float(level),
        reps=int(reps),
        statistic=statistic,
    )
