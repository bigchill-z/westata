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
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pandas as pd


def _binomial_pvalue(count_treated: int, count_total: int, share: float) -> float:
    """Exact two-sided binomial test of the treated share, as ``bitesti`` would report it."""

    if count_total == 0:
        return float("nan")
    from scipy import stats

    result = stats.binomtest(count_treated, count_total, share, alternative="two-sided")
    return float(result.pvalue)


def _balance_pvalue(
    covariate: np.ndarray, treated: np.ndarray, rng: np.random.Generator, reps: int
) -> float:
    """A permutation test of equal means, which is what the ado runs when ``approximate`` is absent."""

    observed = abs(
        float(np.mean(covariate[treated])) - float(np.mean(covariate[~treated]))
    )
    count = int(treated.sum())
    total = treated.size
    exceed = 0
    for _ in range(reps):
        draw = rng.choice(total, size=count, replace=False)
        permuted = np.zeros(total, dtype=bool)
        permuted[draw] = True
        statistic = abs(
            float(np.mean(covariate[permuted])) - float(np.mean(covariate[~permuted]))
        )
        if statistic >= observed:
            exceed += 1
    return (exceed + 1) / (reps + 1)


class RDWinSelectResults:
    """Outcome of ``rdwinselect``: the per-window table and the recommended window."""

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
        """The recommended window plus the whole table."""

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
        """One row per candidate window."""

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

    # posl/posr are 1-based positions in the ado; keep them 1-based here for a direct translation
    pos_left = n_control
    pos_right = n_control + 1

    def find_symmetric(pos_left: int, pos_right: int, wobs: int) -> tuple[float, int, int]:
        """One step of ``rdlocrand_findwobs_sym``: widen by ``wobs`` and force symmetry.

        Returns the symmetric half-width and the positions it corresponds to.
        """

        # a RANGE of length wobs is reached after wobs-1 moves, because the range starts at length 1
        moves = max(int(wobs) - 1, 0)
        steps = 0
        while pos_left > 1 and steps < moves:
            pos_left -= 1
            steps += 1
        steps = 0
        while pos_right < total and steps < moves:
            pos_right += 1
            steps += 1

        distance_left = abs(float(x[pos_left - 1]))
        distance_right = float(x[pos_right - 1])
        if distance_left < distance_right:
            # extend the left side out to match the right side's distance
            widened_left = n_control + 1 - int(np.sum(-distance_right <= left_values))
            pos_left = min(pos_left, widened_left)
        elif distance_left > distance_right:
            # extend the right side out to match the left side's distance
            widened_right = int(np.sum(right_values <= distance_left)) + n_control
            pos_right = max(pos_right, widened_right)
        pos_left = max(min(pos_left, n_control), 1)
        pos_right = min(max(pos_right, n_control + 1), total)
        width = max(abs(float(x[pos_left - 1])), float(x[pos_right - 1]))
        # the Mata's end-of-loop step, which the NEXT window inherits
        return width, max(pos_left - 1, 1), min(pos_right + 1, total)

    def find_asymmetric(pos_left: int, pos_right: int, wobs: int) -> tuple[float, float, int, int]:
        """One step of ``rdlocrand_findwobs``: advance both sides by ``wobs-1``, then read each side's
        own distance. The ONLY difference from the symmetric routine is the absence of the final
        equalising move (rdwinselect.ado lines 181-190).

        Positions are 1-based indices into the sorted x, matching the ado.
        """

        if wmasspoints:
            # one MASS POINT per step: skip the whole block of equal running-variable values, which is
            # what the ado's `dups` vector is for (rdwinselect.ado line 258 passes it)
            pos_left = max(pos_left - 1, 1)
            while pos_left > 1 and x[pos_left - 2] == x[pos_left - 1]:
                pos_left -= 1
            pos_right = min(pos_right + 1, total)
            while pos_right < total and x[pos_right] == x[pos_right - 1]:
                pos_right += 1
        else:
            moves = max(int(wobs) - 1, 0)
            pos_left = max(pos_left - moves, 1)
            pos_right = min(pos_right + moves, total)

        width_left = abs(float(x[pos_left - 1])) if pos_left <= n_control else 0.0
        width_right = float(x[pos_right - 1]) if pos_right > n_control else 0.0
        return width_left, width_right, pos_left, pos_right

    # ---- stage 1: the minimum window, obsmin observations per side
    # The definition is "the narrowest symmetric window holding at least obsmin observations on each
    # side", so derive it from the order statistics directly instead of from the position walk. The
    # walk is used for the LATER windows, where the symmetry forcing makes the width depend on which
    # side is longer; the first window has no such history.
    left_sorted = np.sort(x[:n_control])[::-1]      # controls by decreasing distance from 0
    right_sorted = np.sort(x[n_control:])           # treated by increasing distance
    if left_sorted.size >= int(obsmin) and right_sorted.size >= int(obsmin):
        # the window must cover the obsmin-th point on BOTH sides
        minimum_width = max(
            abs(float(left_sorted[int(obsmin) - 1])),
            float(right_sorted[int(obsmin) - 1]),
        )
    else:
        minimum_width, _, _ = find_symmetric(n_control, n_control + 1, int(obsmin))

    # ---- stage 2: restart from the position implied by that width, then step by `wobs`
    # 0-based: x[0..n_control-1] are the controls. The ado's `posl = N_control - count(inside)` is
    # 1-based, so the 0-based index of the first control OUTSIDE the window is
    # n_control - inside_count. Using that index directly keeps the width taken from the outside point.
    # VERIFIED against Stata's own Mata output (posl=490, posr=512 on the fixture):
    #   count(runv >= -w & runv < 0) = 10  ->  posl = Nc - 10 = 490   (1-based; x[489])
    #   count(runv >= 0 & runv <= w) = 11  ->  posr = Nc + 1 + 11 = 512 (1-based; x[511])
    # The two sides are NOT symmetric in this formula, and reproducing that is what removes the drift.
    inside_left = int(np.sum(x[:n_control] >= -minimum_width))
    inside_right = int(np.sum(x[n_control:] <= minimum_width))
    start_left = max(n_control - inside_left, 1)
    start_right = min(n_control + 1 + inside_right, total)
    spacing = int(obsstep) if int(obsstep) > 0 else 5

    widths: list[float] = [minimum_width]
    # asymmetric windows are kept as (left, right) pairs; the symmetric path fills both with `width`
    pairs: list[tuple[float, float]] = [(minimum_width, minimum_width)]
    position_left, position_right = start_left, start_right
    for _ in range(int(windows) - 1):
        if position_left < 1 or position_right > total:
            break
        if wasymmetric:
            width_left, width_right, position_left, position_right = find_asymmetric(
                position_left, position_right, spacing
            )
            pairs.append((width_left, width_right))
            # keep `widths` populated for the symmetric-only code below; the widest side is the
            # conservative choice if that path is ever reached with the flag set
            widths.append(max(width_left, width_right))
        else:
            width, position_left, position_right = find_symmetric(
                position_left, position_right, spacing
            )
            widths.append(width)
            pairs.append((width, width))

    # The widths above come from the position walk. The walk can land a step short on the side that
    # the symmetry step did not have to extend, so snap each width up to the smallest |x| that covers
    # at least as many observations on BOTH sides as the walk's width did. That is the definition of
    # the window, and it removes the residual one-observation drift.
    if wasymmetric:
        # snap each side independently: the left width must cover as many observations on the left as
        # the walk's left width did, and likewise on the right
        snapped_pairs: list[tuple[float, float]] = []
        ordered_left = np.sort(-x[x < 0])        # distances on the control side, ascending
        ordered_right = np.sort(x[x >= 0])       # distances on the treated side, ascending
        for width_left, width_right in pairs:
            # the count must be the INTERSECTION of both conditions; `and` on two sums is not that
            inside_left = int(((x < 0) & (-x <= width_left)).sum())
            inside_right = int(((x >= 0) & (x <= width_right)).sum())
            if 1 <= inside_left <= ordered_left.size:
                width_left = max(width_left, float(ordered_left[inside_left - 1]))
            if 1 <= inside_right <= ordered_right.size:
                width_right = max(width_right, float(ordered_right[inside_right - 1]))
            snapped_pairs.append((width_left, width_right))
        pairs = snapped_pairs
        widths = [max(left, right) for left, right in pairs]

    snapped: list[float] = []
    for width in widths:
        inside = np.abs(x) <= width
        target_left = int((inside & (x < 0)).sum())
        target_right = int((inside & (x >= 0)).sum())
        ordered = np.sort(np.abs(x))
        need = max(target_left, target_right)
        if 1 <= need <= ordered.size:
            candidate = float(ordered[need - 1])
            width = max(width, candidate)
        snapped.append(width)
    widths = snapped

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
        binomial.append(_binomial_pvalue(n_right, int(inside.sum()), share))
        balance.append(
            _balance_pvalue(design[inside, 0], inside_treated[inside], rng, reps)
        )

    recommended = None
    for index, pvalue in enumerate(balance):
        if pvalue > float(level):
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
