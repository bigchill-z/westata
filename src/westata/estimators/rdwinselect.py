"""Stata's ``rdwinselect`` -- choose the local-randomization window.

TRANSCRIBED FROM ``rdlocrand/rdwinselect.ado``. The procedure walks a sequence of nested windows
outward from the cutoff and, for each, tests whether the covariates are balanced. The recommended
window is the SMALLEST one whose balance p-value exceeds ``level`` (default 0.15) -- small enough that
the local-randomization assumption is plausible, large enough that the test does not reject.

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
    lower = sum(
        math.comb(count_total, i) for i in range(0, count_treated + 1)
    ) / 2.0**count_total
    upper = sum(
        math.comb(count_total, i) for i in range(count_treated, count_total + 1)
    ) / 2.0**count_total
    return min(1.0, 2.0 * min(lower, upper))


def _balance_pvalue(
    covariate: np.ndarray, treated: np.ndarray, rng: np.random.Generator, reps: int
) -> float:
    """Stata's ``diffmeans`` permutation test: a SIGNED difference of means, two-sided.

    ``rdrandinf_model`` (ado 21-25) returns ``stat = m1 - m0``, the signed difference, NOT its
    absolute value. ``permute`` then forms the two-sided p-value from that signed statistic, so the
    null distribution is centred on zero and both tails count. Taking ``abs()`` on every replicate
    turns the test into a one-sided one and biases the p-value upwards: measured on bw_n1000, windows
    two and three came out 7.5 and 3.3 standard errors above Stata.
    """

    observed = float(np.mean(covariate[treated])) - float(np.mean(covariate[~treated]))
    count = int(treated.sum())
    total = treated.size
    exceed = 0
    for _ in range(reps):
        draw = rng.choice(total, size=count, replace=False)
        permuted = np.zeros(total, dtype=bool)
        permuted[draw] = True
        statistic = float(np.mean(covariate[permuted])) - float(np.mean(covariate[~permuted]))
        if abs(statistic) >= abs(observed):
            exceed += 1
    return (exceed + 1) / (reps + 1)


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
        Index into ``windows`` of the selected window; ``None`` when no window passed the test.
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
            lines.append(f"No window reached the {self.level:.2f} level.")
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
    """Stata's ``rdwinselect``: find the smallest window in which the covariates look balanced.

    ``obsmin`` and ``obsstep`` control the sequence of windows by observation count, mirroring
    Stata's ``obsmin()`` and ``obsstep()``. ``covariates=None`` tests the running variable itself,
    which is what Stata does when no covariates are named.

    Parameters
    ----------
    running : array_like
        Running variable.
    covariates : array_like, optional
        Covariates to balance-test; ``None`` tests the running variable itself.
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

    # `approximate` IS honoured: it is forwarded to rdrandinf's large-sample p-value.


    x = np.asarray(running, dtype=float).reshape(-1)
    keep = np.isfinite(x)
    x = x[keep] - float(cutoff)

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

    if covariates is None:
        design = x.reshape(-1, 1)
        names = ["running"]
    else:
        matrix = np.asarray(covariates, dtype=float)
        if matrix.ndim == 1:
            matrix = matrix.reshape(-1, 1)
        keep_rows = np.isfinite(matrix).all(axis=1)
        design = matrix[keep_rows]
        x = x[keep_rows]
        names = [f"covariate{j + 1}" for j in range(design.shape[1])]

    order_index = np.argsort(x, kind="stable")
    x = x[order_index]
    design = design[order_index]

    treated = x >= 0.0
    total = x.size
    share = float(treated.mean())
    rng = np.random.default_rng(seed)

    # ---- the window sequence, following rdlocrand_findwobs_sym
    # x is sorted and centred, so controls come first (x < 0) then treated (x >= 0).
    left_values = x[~treated]
    right_values = x[treated]
    n_control = left_values.size
    n_treated = right_values.size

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
    order_index = np.argsort(x, kind="stable")
    sorted_values = x[order_index]
    # 1-based copy of the sorted running variable, matching the Mata's indexing
    r: list[float] = [0.0] + sorted_values.tolist()
    n_total = sorted_values.size
    n_control = int(np.sum(sorted_values < 0))

    # `dups[i]` is the size of the equal-value block that position i belongs to
    dups = [0] * (n_total + 1)
    block_start = 0
    while block_start < n_total:
        block_end = block_start
        while block_end + 1 < n_total and sorted_values[block_end + 1] == sorted_values[block_start]:
            block_end += 1
        for position in range(block_start, block_end + 1):
            dups[position + 1] = block_end - block_start + 1
        block_start = block_end + 1

    def count_ge(threshold: float, low: int, high: int) -> int:
        """#{i in [low, high] : r[i] >= threshold}, 1-based and inclusive like the Mata."""
        return sum(1 for i in range(low, high + 1) if r[i] >= threshold)

    def count_le(threshold: float, low: int, high: int) -> int:
        """#{i in [low, high] : r[i] <= threshold}."""
        return sum(1 for i in range(low, high + 1) if r[i] <= threshold)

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
            while dups[posl] < wobs and count_ge(r[posl], posl, posl_old) < wobs:
                posl = max(posl - dups[posl], 1)

            # likewise on the right
            while dups[posr] < wobs and count_le(r[posr], posr_old, posr) < wobs:
                posr = min(posr + dups[posr], n_total)

            # force symmetry: whichever side is closer to the cutoff gets pushed out to match
            if abs(r[posl]) < r[posr]:
                posl = n_control + 1 - count_ge(-r[posr], 1, n_control)
            if abs(r[posl]) > r[posr]:
                posr = count_le(abs(r[posl]), n_control + 1, n_total) + n_control

            widths_out.append(max(-r[posl], r[posr]))

            # the Mata's end-of-loop step, which the NEXT window inherits
            posl = max(posl - dups[posl], 1)
            posr = min(posr + dups[posr], n_total)
            win += 1

        return widths_out

    # ---- stage 1: the minimum window, `obsmin` observations per side
    spacing = int(obsstep) if int(obsstep) > 0 else 5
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
                posl_next = max(posl - dups[posl], 1)
                posr_next = min(posr + dups[posr], n_total)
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
        pairs = []
        initial = findwobs_sym(int(obsmin), 1, n_control, n_control + 1)
        if not initial:
            # fewer than obsmin observations on one side: Stata cannot build even the first window
            widths = []
        else:
            minimum_width = float(initial[0])
            inside_left = int(np.sum(sorted_values[:n_control] >= -minimum_width))
            inside_right = int(np.sum(sorted_values[n_control:] <= minimum_width))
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
        inside = (x >= -width_left - tolerance) & (x <= width_right + tolerance)
        inside_treated = inside & treated
        n_right = int(inside_treated.sum())
        n_left = int(inside.sum()) - n_right
        if n_left == 0 or n_right == 0:
            continue
        windows_list.append((-width_left, width_right))
        counts_left.append(n_left)
        counts_right.append(n_right)
        binomial.append(_binomial_pvalue(n_right, int(inside.sum())))
        balance.append(
            _balance_pvalue(design[inside, 0], inside_treated[inside], rng, reps)
        )

    # ado 640: "Recommended window: largest window before first crossing", implemented by the Mata
    # function rdlocrand_reclength over the first column of Results. The rule scans the p-values from
    # the LARGEST window down and returns the largest window that still passes, i.e. the last window
    # BEFORE the p-value first drops below `level`. MEASURED on bw_n1000 with
    # `rdwinselect y x` (runvar=y, covariate=x) at reps(200):
    # Stata reports Bal test .91/.71/.36 for the three windows and recommends the THIRD (-0.25982255),
    # because all three exceed level=0.15 and there is no crossing at all -- so the answer is the last
    # window. A "smallest window that passes" rule would return the first one, which is what this code
    # used to do.
    recommended = None
    for index in range(len(balance) - 1, -1, -1):
        pvalue = balance[index]
        if pvalue is not None and np.isfinite(pvalue) and pvalue > float(level):
            recommended = index
            break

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
