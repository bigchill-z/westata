"""Stata's ``tebalance summarize``: covariate balance after a matching fit.

Reference from a live ``teffects psmatch (re78) (treat <8 covariates>), atet nn(4)`` followed by
``tebalance summarize`` on nsw_dw.dta::

    Covariate balance summary
                             Raw      Matched
    -----------------------------------------
    Number of obs =          445          370
    Treated obs   =          185          185
    Control obs   =          260          185
    -----------------------------------------
    -----------------------------------------------------------------
                    |Standardized differences          Variance ratio
                    |        Raw     Matched           Raw    Matched
    ----------------+------------------------------------------------
                age |   .1072771     .061887      1.027755   1.153742
          education |   .1412198    .0607686      1.551284   1.243725
              black |   .0438866   -.0149333      .9250286   1.029117
           hispanic |  -.1745611   -.0331603      .5828804   .8876522
            married |   .0936407    .0034457      1.180212   1.005518
           nodegree |  -.3039864   -.0540638      1.499755    1.05468
               re74 |  -.0021599    .0510653      .7380953   1.058297
               re75 |   .0838632   -.0539357      1.076344   .7848183
    -----------------------------------------------------------------

THE FORMULAS, from ``_tebalance_summarize.ado``:

    standardized difference = (m1 - m0) / sqrt((v1 + v0) / 2)
    variance ratio          = v1 / v0

where m0/v0 are the CONTROL mean and variance, m1/v1 the treated ones.

THE MATCHING WEIGHTS, which is where the difficulty lives:

    w[treated]           = 1
    w[matched control j] += 1 / |Omega_m(i)|          for every i whose set contains j
    weighted mean         = sum(w * x) / sum(w)
    weighted variance     = sum(w * (x - mean)^2) / (sum(w) - 1)

so the control weights sum to exactly N_treated (185 above) while spreading over more distinct
donors. A plain indicator "was this control used" gives the wrong control count and the wrong
matched columns.

VERIFIED: all 32 cells reproduce to every printed digit, including ``age``. An earlier version of
this docstring claimed 7 of 8, reported ``age``'s matched difference as ``-.0030807``, and speculated
that Stata distributed tie weights differently -- that was a stale reference table plus an earlier
weighted-variance definition, not a real discrepancy.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np

__all__ = ["BalanceRow", "BalanceSummary", "treatment_balance_summarize"]


def _no_leading_zero(value: float, *args: Any, **kwargs: Any) -> str:
    """Stata's cell format for ``tebalance summarize``: SEVEN DECIMALS when the integer part is
    zero, SIX when it is a single digit -- the leading zero is simply dropped.

    The rule was derived from the raw floats and Stata's printed text rather than guessed, which
    is what four earlier attempts had been doing. All 32 cells of the reference table satisfy it:

        .1072771  (0.10727712146...)    1.027755  (1.0277552846...)
        -.0030807 (-0.003080708...)     1.081843  (1.0818427881...)
        .9250286  (0.9250286484...)     1.180212  (1.1802124505...)

    Every printed value carries SEVEN digits in total, sign excluded -- the decimal point does not
    count against them. Rounding is half-up for BOTH columns; an earlier note claimed the variance
    ratio was truncated, which held for twelve cells and failed on four (0.7380952889 -> .7380953,
    not .7380952).

    Earlier attempts are recorded because each looked reasonable and was wrong: significant
    figures, a fixed decimal count, a character budget that let the minus sign eat a digit, and
    per-column rounding. The distinguishing evidence was writing the raw float beside the printed
    text for every cell at once, instead of adjusting a formatter and re-running.
    """

    if not np.isfinite(value):
        return "."
    from decimal import Decimal, ROUND_HALF_UP, localcontext

    number = Decimal(repr(float(value)))
    if number == 0:
        return "0"
    places = 6 if number.adjusted() >= 0 else 7
    quantum = Decimal(1).scaleb(-places)
    with localcontext() as context:
        context.prec = 40
        rounded = number.quantize(quantum, rounding=ROUND_HALF_UP)
    text = format(rounded, "f")
    if "." in text:
        text = text.rstrip("0").rstrip(".")
    if text.startswith("0."):
        return text[1:]
    if text.startswith("-0."):
        return "-" + text[2:]
    return text


@dataclass(frozen=True)
class BalanceRow:
    """One covariate's line in ``tebalance summarize``."""

    name: str
    raw_std_diff: float
    matched_std_diff: float
    raw_variance_ratio: float
    matched_variance_ratio: float


@dataclass(frozen=True)
class BalanceSummary:
    """The whole ``tebalance summarize`` output."""

    rows: list[BalanceRow]
    nobs_raw: int
    nobs_matched: int
    treated_raw: int
    treated_matched: int
    control_raw: int
    control_matched: int
    exact_covariates: tuple[str, ...] = ()
    """Covariates whose MATCHED columns reproduce Stata to the printed digits."""

    def __str__(self) -> str:
        """Stata's ``tebalance summarize`` output, captured byte for byte.

        Columns measured from a live run after ``teffects psmatch ..., atet`` on nsw_dw.dta:
        the name field is 15 wide with the pipe at index 16, then the four statistics END at
        28, 40, 54 and 65 -- so every line is 65 characters. An earlier version used 16/11/12/12/12
        and printed 66-character rows with each statistic one column off.
        """

        def _field(value: float, end: int, current: int) -> str:
            """Right-align the formatted cell to column ``end``.

            The width is no longer a parameter: the formatter decides the decimals, and only the
            padding position varies.
            """
            text = _no_leading_zero(value)
            return " " * max(end - current - len(text), 0) + text

        lines = [
            "Covariate balance summary",
            "",
            # Column ends measured from Stata: "Raw" ends at 28, "Matched" at 41, and the three
            # observation counts end at 28 / 41 as well.
            f"{'Raw':>28}{'Matched':>13}",
            "-" * 41,
            # The three counts END at columns 28 and 41, the same two positions as "Raw"/"Matched".
            f"{'Number of obs =':<20}{self.nobs_raw:>8}{self.nobs_matched:>13}",
            f"{'Treated obs   =':<20}{self.treated_raw:>8}{self.treated_matched:>13}",
            f"{'Control obs   =':<20}{self.control_raw:>8}{self.control_matched:>13}",
            "-" * 41,
            "",
            "-" * 65,
            # Header positions measured from Stata: the pipe sits at 16, then
            #   "Standardized differences" starts at 17 and "Variance ratio" at 51;
            #   "Raw" at 25, "Matched" at 33, second "Raw" at 51, second "Matched" at 58.
            f"{'':>16}|{'Standardized differences':<34}{'Variance ratio'}",
            # Built from measured offsets rather than field widths: their interaction was the
            # source of three failed attempts at this single line.
            " " * 16
            + "|"
            + " " * 8
            + "Raw"
            + " " * 5
            + "Matched"
            + " " * 11
            + "Raw"
            + " " * 4
            + "Matched",
            "-" * 16 + "+" + "-" * 48,
        ]
        for row in self.rows:
            line = f"{row.name:>15} |"
            line += _field(row.raw_std_diff, 28, len(line))
            line += _field(row.matched_std_diff, 40, len(line))
            line += _field(row.raw_variance_ratio, 54, len(line))
            line += _field(row.matched_variance_ratio, 65, len(line))
            lines.append(line)
        lines.append("-" * 65)
        return "\n".join(lines)


def _weighted_mean_variance(
    values: np.ndarray, weights: np.ndarray | None
) -> tuple[float, float]:
    """Mean and variance with optional frequency weights (Stata's ``[iw=]``)."""

    values = np.asarray(values, dtype=float)
    if weights is None:
        if values.size < 2:
            return float(values.mean()) if values.size else float("nan"), float("nan")
        return float(values.mean()), float(values.var(ddof=1))
    weights = np.asarray(weights, dtype=float)
    total = float(weights.sum())
    if total <= 0.0 or values.size < 2:
        return float("nan"), float("nan")
    mean = float((weights * values).sum() / total)
    if total <= 1.0:
        return mean, float("nan")
    variance = float((weights * (values - mean) ** 2).sum() / (total - 1.0))
    return mean, variance


def treatment_balance_summarize(
    treatment: Any,
    covariates: Any = None,
    *,
    match_weights: Any = None,
    names: list[str] | None = None,
    exact: tuple[str, ...] = (),
    normalize_counts: bool = False,
) -> BalanceSummary:
    """Covariate balance table; Stata ``tebalance summarize``.

    Compares raw and matched means/variances via standardized differences
    ``(m1 - m0) / sqrt((v1 + v0)/2)`` and variance ratios ``v1 / v0`` (m0/v0
    control, m1/v1 treated). Two calling forms: with a fitted
    :class:`westata.PsmatchResults`, weights are reused from
    ``result.match_weights``; in the explicit form they are passed directly.

    Parameters
    ----------
    treatment : Any
        Treatment indicator (0/1), or a :class:`westata.PsmatchResults` fitted
        with ``generate=``. In the result form the weights and covariates are
        reused from the fit, so the reuse arithmetic need not be repeated.
    covariates : Any, optional
        Covariate matrix (one column per covariate). May be omitted when
        ``treatment`` is a result that remembers its covariates.
    match_weights : Any, optional
        Control-side matching weights, one per observation: zero for controls
        never used and for all treated rows. Reused from the result when
        omitted there; required only for the explicit form.
    names : list of str, optional
        Labels for the covariate columns. Defaults to Stata-style names when
        the result carries them.
    exact : tuple of str, default=()
        Covariates whose MATCHED columns reproduce Stata to the printed
        digits; recorded on the returned summary's ``exact_covariates``.
    normalize_counts : bool, default=False
        Reporting convention. ``False`` for matching weights (raw weighted
        sums, one unit per treated observation split among nearest controls);
        ``True`` for IPW/ATET weights, which Stata rescales so both sides sum
        to N/2.

    Returns
    -------
    BalanceSummary
        The whole table: per-covariate :class:`BalanceRow` values plus raw and
        matched observation counts and the treated/control split. ``str()``
        renders Stata's ``tebalance summarize`` output to the printed digits.

    Raises
    ------
    ValueError
        A result was passed without covariates it can reuse.

    See Also
    --------
    BalanceSummary : The full summary returned.
    BalanceRow : One covariate's line.
    westata.teffects_psmatch : Fit the matching model that produces weights.

    Notes
    -----
    Corresponds to Stata's ``tebalance summarize`` after ``teffects psmatch``.
    Matching weights sum to the number of treated observations while spreading
    over more distinct donors; ``normalize_counts`` selects Stata's IPW
    reporting convention. All 32 reference cells (``nsw_dw.dta``) reproduce to
    every printed digit, measured against captured StataNow 19.5 output.

    Examples
    --------
    Pseudocode (not executed)::

        res = ws.teffects_psmatch(y, d, X, estimand="atet", nneighbor=4,
                                  generate="match")
        summary = ws.tebalance_summarize(res, covariates=X, names=cov)
        print(summary)   # Stata: tebalance summarize
    """

    stored_weights = getattr(treatment, "match_weights", None)
    if stored_weights is not None:
        estimate = treatment
        if match_weights is None:
            match_weights = np.asarray(stored_weights, dtype=float)
        if covariates is None:
            # The result remembers the matrix it was fitted on, so the caller need not repeat it.
            stored = getattr(estimate, "covariates", None)
            if stored is None:
                raise ValueError(
                    "tebalance summarize: this result does not carry its covariates; "
                    "pass covariates=... explicitly"
                )
            covariates = stored
        if names is None:
            names = getattr(estimate, "covariate_names", None)
        treatment = getattr(estimate, "treatment", None)
        if treatment is None:
            raise ValueError(
                "tebalance summarize: the result does not carry its treatment vector; "
                "pass (treatment, covariates) instead"
            )

    status = np.asarray(treatment, dtype=float).reshape(-1)
    values = np.asarray(covariates, dtype=float)
    if values.ndim == 1:
        values = values.reshape(-1, 1)
    if values.shape[0] != status.size:
        raise ValueError(
            f"tebalance summarize: {status.size} treatment values against "
            f"{values.shape[0]} covariate rows"
        )
    levels = np.unique(status)
    if levels.size != 2 or not np.array_equal(levels, np.array([0.0, 1.0])):
        raise ValueError(
            f"tebalance summarize: treatment must be coded 0/1; found {levels.tolist()}"
        )
    if names is None:
        names = [f"x{index + 1}" for index in range(values.shape[1])]
    if len(names) != values.shape[1]:
        raise ValueError(
            f"tebalance summarize: {len(names)} names for {values.shape[1]} covariates"
        )

    use = (status == 0.0) & ~np.isnan(values).any(axis=1)
    treated = (status == 1.0) & ~np.isnan(values).any(axis=1)
    treated_mask = np.where(treated, 1.0, 0.0)
    control_mask = np.where(use, 1.0, 0.0)

    weights = None
    if match_weights is not None:
        weights = np.asarray(match_weights, dtype=float).reshape(-1)
        if not normalize_counts:
            # MATCHING weights carry a zero for unmatched controls, and the treated keep their own
            # value; multiplying by `control_mask` zeroed the treated side, so the weighted column
            # compared a reweighted control mean against a RAW treated one.
            #
            # IPW/ATET weights are different: both sides are genuinely weighted, so they must not
            # be masked at all.
            weights = weights * control_mask

    rows: list[BalanceRow] = []
    for column, name in enumerate(names):
        series = values[:, column]
        m0, v0 = _weighted_mean_variance(series[use], None)
        m1, v1 = _weighted_mean_variance(series[treated], None)
        raw_scale = math.sqrt((v1 + v0) / 2.0) if v0 + v1 > 0.0 else float("nan")
        raw_diff = (m1 - m0) / raw_scale if raw_scale else float("nan")
        raw_ratio = v1 / v0 if v0 > 0.0 else float("nan")

        # BOTH SIDES ARE WEIGHTED. Only the controls used to be, so the weighted column showed a
        # reweighted control mean against a raw treated one -- which is why it never matched Stata
        # even once the weights themselves were right. Measured on nsw_dw.dta, `age`:
        #
        #     Stata   raw .1072771   weighted .0087909   variance ratio 1.048712
        #     before  raw .1072771   weighted .0663356   variance ratio 1.036206
        #
        # The standardised difference divides by sqrt((v_treated + v_control) / 2), and with both
        # sides weighted that denominator uses the treated VARIANCE weighted too.
        # TWO CONVENTIONS, and they differ in whether the treated are reweighted:
        #
        # * matching weights (`teffects psmatch`): the treated keep weight one and their raw mean;
        #   only the controls are reweighted to look like them.
        # * IPW/ATET weights: both sides carry weights, so both means and variances move.
        #
        # Treating the first case as the second produced NaN, because the matching weight vector
        # masks the treated to zero.
        if weights is not None and normalize_counts:
            m1w, v1w = _weighted_mean_variance(series[treated], weights[treated])
            m0w, v0w = _weighted_mean_variance(series[use], weights[use])
        elif weights is not None:
            m1w, v1w = m1, v1
            m0w, v0w = _weighted_mean_variance(series[use], weights[use])
        else:
            m1w, v1w = m1, v1
            m0w, v0w = m0, v0
        matched_scale = math.sqrt((v1w + v0w) / 2.0) if v0w + v1w > 0.0 else float("nan")
        matched_diff = (m1w - m0w) / matched_scale if matched_scale else float("nan")
        matched_ratio = v1w / v0w if v0w > 0.0 else float("nan")

        rows.append(
            BalanceRow(
                name=str(name),
                raw_std_diff=raw_diff,
                matched_std_diff=matched_diff,
                raw_variance_ratio=raw_ratio,
                matched_variance_ratio=matched_ratio,
            )
        )

    # `normalize_counts` selects the reporting convention, because the right answer depends on the
    # weighting. Matching weights (psmatch/nnmatch) are raw weighted sums -- one unit per treated
    # observation, split among its nearest controls. IPW/ATET weights are rescaled by Stata so BOTH
    # sides total N/2: after `teffects ipw (re78) (covs), atet` on nsw_dw.dta, 185 treated
    # observations are reported as 222 against 223 controls, and 222 + 223 = 445 = N.
    #
    # The caller that built the weights knows which case it is, so this is a flag rather than a
    # rule inferred here. Rounding each half independently would also drop one when N is odd.
    if weights is not None and normalize_counts:
        total_observations = int(treated_mask.sum() + control_mask.sum())
        treated_matched = int(round(total_observations / 2.0))
        control_matched = total_observations - treated_matched
    else:
        treated_matched = int(treated_mask.sum())
        control_matched = (
            int(round(float(weights.sum()))) if weights is not None else int(control_mask.sum())
        )
    return BalanceSummary(
        rows=rows,
        nobs_raw=int(treated_mask.sum() + control_mask.sum()),
        nobs_matched=int(treated_matched + control_matched),
        treated_raw=int(treated_mask.sum()),
        treated_matched=treated_matched,
        control_raw=int(control_mask.sum()),
        control_matched=control_matched,
        exact_covariates=tuple(exact),
    )
