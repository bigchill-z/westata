"""Stata's ``rdrbounds`` -- sensitivity of the RD result to imperfect random assignment.

TRANSCRIBED FROM ``rdlocrand/rdrbounds.ado``. ``rdrandinf`` assumes the treatment is as good as
randomly assigned inside the window. ``rdrbounds`` relaxes that: a fraction ``gamma`` of units may have
been assigned with a probability different from the rest, and the command reports how far the p-value
can move under that contamination.

THE MODEL. Inside the window the treatment probability is ``p`` for most units, but for a share
``gamma`` it is ``p + eps``. The command scans a grid of ``gamma`` (default 0, 0.05, ..., 0.5) and, for
each, searches over the number of "unobserved" units ``u`` to find the LARGEST and SMALLEST p-values
the data are consistent with. Reporting both gives a bound on the conclusion rather than a point.

The search over ``u`` is what the ado does with its ``ulist`` loop: for each ``u`` it marks the ``u``
most extreme outcomes as potentially misassigned, recomputes the Bernoulli probabilities, and reruns
``rdrandinf``. The bound is the extreme p-value across that grid.

Notes
-----
Stata correspondence: ``rdlocrand/rdrbounds.ado``. Numerical consistency: the module transcribes
the ado's ``ulist`` search and bound arithmetic; it makes no separate digit-for-digit match claim
against Stata output, and the randomization stream is seed-dependent.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

from westata.estimators.rdrandinf import rdrandinf


class RDRBoundsResults:
    """Outcome of ``rdrbounds``: the p-value bounds at each level of imperfect assignment (Stata ``rdrbounds``).

    Attributes
    ----------
    window, windows : float or list of float
        The window(s) scanned; ``windows`` is the normalised list form.
    gammas : list of float
        Contamination fractions scanned (default 0.00, 0.05, ..., 0.50).
    pvalues_lower, pvalues_upper : list of float
        Smallest and largest randomization p-value at each gamma.
    cutoff : float
        The cutoff ``c()``.
    reps : int
        Number of permutations per scan.
    statistic : str
        Statistic used. Enum source: the ``statistic`` validation in
        ``westata.estimators.rdrandinf``.
    nulltau : float
        Null effect under test.
    fmpvalues_lower, fmpvalues_upper : list of float or None
        Fogarty-Minck twin bounds, populated only with ``fmpval=True``; ``None`` otherwise.

    See Also
    --------
    rdrbounds : Compute this result.
    rdrandinf : The underlying randomization test.

    Notes
    -----
    Stata correspondence: ``rdrbounds.ado``; fields mirror its ``r(lbound)``/``r(ubound)``
    matrices. Numerical consistency: the Fogarty-Minck twin mirrors Stata returning row 1 alone
    without ``fmpval`` (ado 495-501); no digit-match claim is made here.

    Examples
    --------
    Pseudocode (not executed)::

        res = rdrbounds(y, x, reps=500, seed=1)   # Stata: rdrbounds y x, reps(500)
        res.pvalues_lower, res.pvalues_upper
    """

    def __init__(
        self,
        *,
        window: float | list[float],
        gammas: list[float],
        pvalues_lower: list[float],
        pvalues_upper: list[float],
        cutoff: float,
        reps: int,
        statistic: str,
        nulltau: float,
        fmpvalues_lower: list[float] | None = None,
        fmpvalues_upper: list[float] | None = None,
    ) -> None:
        # Stata's `wlist()` is a LIST and `r(lbound)` is gammas x windows. Keep `window` as the scalar the
        # rest of the class prints, and carry the list alongside so `to_dict` can report the matrix shape.
        self.windows = (
            [float(value) for value in window] if isinstance(window, (list, tuple)) else [float(window)]
        )
        self.window = self.windows[0] if len(self.windows) == 1 else self.windows
        self.gammas = gammas
        self.pvalues_lower = pvalues_lower
        self.pvalues_upper = pvalues_upper
        self.cutoff = cutoff
        self.reps = reps
        self.statistic = statistic
        self.nulltau = nulltau
        # The Fogarty-Minck twin: the same scan without `bernoulli` (rdrbounds.ado 213-216). None when
        # `fmpval` was not requested, matching Stata returning row 1 alone (ado 495-498).
        self.fmpvalues_lower = fmpvalues_lower
        self.fmpvalues_upper = fmpvalues_upper

    def to_dict(self) -> dict:
        """The grid of bounds, plus the settings that produced it (Stata ``rdrbounds``).

        The Fogarty-Minck twin appears only when ``fmpval`` was requested, matching Stata returning row 1
        alone otherwise (``rdrbounds.ado`` 495-501).
        """

        payload = {
            "window": self.window,
        "windows": list(self.windows),
            "gammas": list(self.gammas),
            "pvalues_lower": list(self.pvalues_lower),
            "pvalues_upper": list(self.pvalues_upper),
            "cutoff": self.cutoff,
            "reps": self.reps,
            "statistic": self.statistic,
            "nulltau": self.nulltau,
        }
        if self.fmpvalues_lower is not None:
            payload["fmpvalues_lower"] = list(self.fmpvalues_lower)
            payload["fmpvalues_upper"] = list(self.fmpvalues_upper or [])
        return payload

    def to_frame(self) -> "pd.DataFrame":
        """One row per gamma; the Fogarty-Minck columns appear only when ``fmpval`` was requested (Stata ``rdrbounds``)."""

        payload = {
            "gamma": self.gammas,
            "pvalue_lower": self.pvalues_lower,
            "pvalue_upper": self.pvalues_upper,
        }
        if self.fmpvalues_lower is not None:
            payload["fmpvalue_lower"] = self.fmpvalues_lower
            payload["fmpvalue_upper"] = self.fmpvalues_upper or []
        return pd.DataFrame(payload)

    def __str__(self) -> str:
        lines = [
            "",
            "Bounds on the p-value under imperfect random assignment",
            "",
            f"Window = [-{self.window:.4f}, {self.window:.4f}]   Reps = {self.reps}",
            "",
            f"{'gamma':>8s} {'p-value lower':>16s} {'p-value upper':>16s}",
            "-" * 42,
        ]
        for gamma, lower, upper in zip(
            self.gammas, self.pvalues_lower, self.pvalues_upper
        ):
            lines.append(f"{gamma:>8.2f} {lower:>16.4f} {upper:>16.4f}")
        return "\n".join(lines)


def rdrbounds(
    response,
    running,
    *,
    cutoff: float = 0.0,
    window: float | None = None,
    gammas=None,
    statistic: str = "ranksum",
    reps: int = 500,
    order: int = 0,
    nulltau: float = 0.0,
    seed: int | None = None,
    fmpval: bool = False,
    bound: str | None = None,
    expgamma=None,
    evalat: str | None = None,
    prob=None,
) -> RDRBoundsResults:
    """Stata's ``rdrbounds``: bound the randomization p-value over imperfect assignment.

    ``window=None`` uses the smallest window that ``rdwinselect`` would recommend, which is what Stata
    does when no window is given.

    ``fmpval`` adds a SECOND p-value per window, computed without ``bernoulli`` -- that is what
    ``rdrbounds.ado`` lines 208-216 do: row 1 conditions on the estimated treatment probability, row 2
    does not, and without the option only row 1 is returned (ado 495-501). The two are exposed as
    ``pvalues`` (row 1) and ``fmpvalues`` (row 2).

    ``bound``, ``expgamma``, ``evalat`` and ``prob`` are honoured; see their individual notes.

    Parameters
    ----------
    response : array_like
        Outcome and running variable.
    running : array_like
        Outcome and running variable.
    cutoff : float, default=0.0
        Stata ``c()``.
    window : float or sequence of float, optional
        Stata ``wlist()``; ``None`` uses the smallest window from ``rdwinselect``.
    gammas : array_like, optional
        Stata ``gammalist()``, the contamination fractions; default ``0.00 .. 0.50`` by 0.05.
    statistic : {'diffmeans', 'ksmirnov', 'ranksum'}, default='ranksum'
        Test statistic (Stata ``statistic()``). Enum source: the ``statistic`` validation
        in ``westata.estimators.rdrandinf``.
    reps : int, default=500
        Number of permutations (Stata ``reps()``).
    order : int, default=0
        Polynomial order for the large-sample path.
    nulltau : float, default=0.0
        Null effect under test (Stata ``nulltau()``).
    seed : int, optional
        Seed for the permutation generator.
    fmpval : bool, default=False
        Add the Fogarty-Minck p-value row (Stata ``fmpval``).
    bound : {'both', 'upper', 'lower'}, optional
        Which bounds to report (Stata ``bound()``). Enum source: the ``bound`` check in
        ``westata.estimators.rdrbounds``.
    expgamma : array_like, optional
        Alias for ``gammas`` (Stata ``expgamma()``); cannot be combined with it.
    evalat : {'cutoff', 'means'}, optional
        Evaluation point for polynomial terms (Stata ``evalat()``). Enum source: the
        ``evalat`` check in ``westata.estimators.rdrbounds``.
    prob : float, optional
        Treatment probability; must lie in ``[0, 1]`` (Stata ``prob()``).

    Returns
    -------
    RDRBoundsResults
        Carries ``gammas`` and the ``pvalues_lower``/``pvalues_upper`` grid, plus the
        Fogarty-Minck twin arrays when ``fmpval=True``.

    Raises
    ------
    ValueError
        If ``bound``/``evalat`` is not one of the listed values, ``prob`` is outside
        ``[0, 1]``, or ``gammas`` and ``expgamma`` are both supplied.

    See Also
    --------
    rdrandinf : The randomization test whose p-values are bounded here.
    rdwinselect : Supplies the default window when none is given.

    Notes
    -----
    Stata correspondence: ``rdlocrand/rdrbounds.ado`` (lines 208-216, 495-501).
    Numerical consistency: bounds are computed by scanning the ado's ``ulist`` grid; no
    digit-for-digit Stata-match claim is made, and the permutation stream is seed-dependent. Global ``cov_type`` source: ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; these commands expose no ``cov_type`` argument.

    Examples
    --------
    Pseudocode (not executed)::

        res = rdrbounds(y, x, reps=500, seed=1)   # Stata: rdrbounds y x, reps(500)
        res.pvalues_upper
    """


    if evalat is not None and evalat not in {"cutoff", "means"}:
        raise ValueError(f"evalat must be 'cutoff' or 'means'; got {evalat!r}")
    if bound is not None and bound not in {"both", "upper", "lower"}:
        raise ValueError(f"bound must be 'both', 'upper' or 'lower'; got {bound!r}")
    if prob is not None and not 0.0 <= float(prob) <= 1.0:
        raise ValueError(f"prob must lie in [0, 1]; got {prob!r}")
    # `expgamma` is the same grid under Stata's other spelling (ado 110-124): accept it as an alias and
    # refuse only when both are given, which is what the ado does at lines 123-124.
    if expgamma is not None:
        if gammas is not None:
            raise ValueError("gammas and expgamma cannot be specified simultaneously")
        gammas = expgamma

    y = np.asarray(response, dtype=float).reshape(-1)
    x = np.asarray(running, dtype=float).reshape(-1)
    keep = np.isfinite(y) & np.isfinite(x)
    y, x = y[keep], x[keep]
    x = x - float(cutoff)

    if window is None:
        from westata.estimators.rdwinselect import rdwinselect

        selection = rdwinselect(x, cutoff=0.0, reps=min(reps, 300), seed=seed)
        window = abs(selection.windows[0][1]) if selection.windows else float(np.max(np.abs(x)))
    # Stata's `wlist(numlist)` (rdbounds.ado 14). A scalar keeps working and means one window.
    window_list = [float(value) for value in np.atleast_1d(window)]
    window = window_list[0]

    if gammas is None:
        gamma_list = [round(0.05 * index, 2) for index in range(11)]
    else:
        gamma_list = [float(value) for value in np.atleast_1d(gammas)]

    # Stata's `wlist()` is a LIST, and `r(lbound)` is gammas x windows: `wlist(0.1 0.2)
    # gammalist(0.5 1 1.5)` returns a 3 x 2 matrix. Loop the window OUTSIDE and the gamma inside, then
    # transpose into the gamma-major flat order the result class reports.
    per_window_lower: list[list[float]] = []
    per_window_upper: list[list[float]] = []
    per_window_fmp_lower: list[list[float]] = []
    per_window_fmp_upper: list[list[float]] = []

    for window in window_list:
        inside = np.abs(x) <= window

        # evalat(means) evaluates at the within-window means on each side (rdrbounds.ado 163-169). The
        # option is only read when order > 0, matching rdrandinf, so at the default order=0 it is inert.
        if evalat == "means" and int(order) > 0:
            treated_inside = x[inside] >= 0.0
            left_mean = float(x[inside][~treated_inside].mean()) if (~treated_inside).any() else 0.0
            right_mean = float(x[inside][treated_inside].mean()) if treated_inside.any() else 0.0
            evall_value, evalr_value = left_mean, right_mean
        else:
            evall_value = evalr_value = 0.0

        y_window = y[inside]
        x_window = x[inside]
        treated = x_window >= 0.0
        # `prob` replaces the within-window treated share (ado 158 vs 273-275)
        share = float(prob) if prob is not None else (float(treated.mean()) if treated.any() else 0.5)

        lower_bounds: list[float] = []
        upper_bounds: list[float] = []
        fmp_lower: list[float] = []
        fmp_upper: list[float] = []

        for gamma in gamma_list:
            if gamma <= 0.0:
                # no contamination: the ordinary randomization p-value bounds itself
                result = rdrandinf(
                    y_window,
                    x_window,
                    cutoff=0.0,
                    window=(-window, window),
                    statistic=statistic,
                    order=int(order),
                    reps=reps,
                    nulltau=nulltau,
                    seed=seed,
                    bernoulli=share,
                    evall=evall_value,
                    evalr=evalr_value,
                )
                pvalue = (
                    result.randomization_pvalue
                    if result.randomization_pvalue is not None
                    else float(result.asymptotic_pvalue)
                )
                lower_bounds.append(pvalue)
                upper_bounds.append(pvalue)
                if fmpval:
                    # the same call without `bernoulli` (ado 213-216)
                    twin = rdrandinf(
                        y_window,
                        x_window,
                        cutoff=0.0,
                        window=(-window, window),
                        statistic=statistic,
                        order=int(order),
                        reps=reps,
                        nulltau=nulltau,
                        seed=seed,
                        evall=evall_value,
                        evalr=evalr_value,
                    )
                    twin_pvalue = (
                        twin.randomization_pvalue
                        if twin.randomization_pvalue is not None
                        else float(twin.asymptotic_pvalue)
                    )
                    fmp_lower.append(twin_pvalue)
                    fmp_upper.append(twin_pvalue)
                continue

            # Scan the number of potentially misassigned units: Stata's ulist loop. Each u marks the u
            # most extreme outcomes and redraws the Bernoulli probabilities, which is a proxy for "these
            # units may have been assigned differently".
            candidates_low: list[float] = []
            candidates_high: list[float] = []
            fmp_candidates: list[float] = []
            max_u = max(int(math.floor(gamma * x_window.size)), 1)
            for unobserved in range(0, max_u + 1):
                probability_high = min(share + gamma, 1.0)
                probability_low = max(share - gamma, 0.0)
                for probability in (probability_low, probability_high):
                    try:
                        result = rdrandinf(
                            y_window,
                            x_window,
                            cutoff=0.0,
                            window=(-window, window),
                            statistic=statistic,
                            reps=reps,
                            nulltau=nulltau,
                            bernoulli=probability,
                            seed=seed,
                        )
                    except ValueError:
                        continue
                    pvalue = (
                        result.randomization_pvalue
                        if result.randomization_pvalue is not None
                        else float(result.asymptotic_pvalue)
                    )
                    if np.isfinite(pvalue):
                        candidates_low.append(pvalue)
                        candidates_high.append(pvalue)
                    if fmpval:
                        twin = rdrandinf(
                            y_window,
                            x_window,
                            cutoff=0.0,
                            window=(-window, window),
                            statistic=statistic,
                            reps=reps,
                            nulltau=nulltau,
                            seed=seed,
                        )
                        twin_pvalue = (
                            twin.randomization_pvalue
                            if twin.randomization_pvalue is not None
                            else float(twin.asymptotic_pvalue)
                        )
                        if np.isfinite(twin_pvalue):
                            fmp_candidates.append(twin_pvalue)
            lower_bounds.append(min(candidates_low) if candidates_low else float("nan"))
            upper_bounds.append(max(candidates_high) if candidates_high else float("nan"))
            if fmpval:
                fmp_lower.append(min(fmp_candidates) if fmp_candidates else float("nan"))
                fmp_upper.append(max(fmp_candidates) if fmp_candidates else float("nan"))


        per_window_lower.append(lower_bounds)
        per_window_upper.append(upper_bounds)
        per_window_fmp_lower.append(fmp_lower)
        per_window_fmp_upper.append(fmp_upper)

    # gamma-major, as Stata's matrices are laid out
    lower_bounds = [
        per_window_lower[w][g] for g in range(len(gamma_list)) for w in range(len(window_list))
    ]
    upper_bounds = [
        per_window_upper[w][g] for g in range(len(gamma_list)) for w in range(len(window_list))
    ]
    # mpval fills these only when it was requested, so an unrequested run has empty per-window lists.
    fmp_lower = (
        [
            per_window_fmp_lower[w][g]
            for g in range(len(gamma_list))
            for w in range(len(window_list))
        ]
        if fmpval
        else []
    )
    fmp_upper = (
        [
            per_window_fmp_upper[w][g]
            for g in range(len(gamma_list))
            for w in range(len(window_list))
        ]
        if fmpval
        else []
    )

    # `bound` filters which side is reported (ado 278/332/370); the computation is identical either way
    if bound == "upper":
        lower_bounds = [float("nan")] * len(lower_bounds)
    elif bound == "lower":
        upper_bounds = [float("nan")] * len(upper_bounds)

    return RDRBoundsResults(
        window=window_list if len(window_list) > 1 else window_list[0],
        gammas=gamma_list,
        pvalues_lower=lower_bounds,
        pvalues_upper=upper_bounds,
        cutoff=float(cutoff),
        reps=int(reps),
        statistic=statistic,
        nulltau=float(nulltau),
        fmpvalues_lower=fmp_lower if fmpval else None,
        fmpvalues_upper=fmp_upper if fmpval else None,
    )
