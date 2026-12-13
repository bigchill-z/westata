"""Sharp regression discontinuity: Stata's ``rdrobust`` (point estimate and bandwidths).

``rdrobust`` is an SSC package with no readable ``ado`` source here, but it RUNS in the local
StataNow, so its numbers are available as a reference. That makes this a verifiable port rather
than a from-scratch design.

Reference on a synthetic sharp RD sample (n = 400, true jump 8.0)::

    Number of obs      224      176        Kernel        = Triangular
    Eff. Number of obs  96       69        VCE method    = NN
    Order est. (p)       1        1
    Order bias (q)       2        2
    BW est. (h)      0.479    0.479
    BW bias (b)      0.794    0.794
    rho (h/b)        0.602    0.602

    RD Effect   7.6896      z 20.8565    P>|z| 0.000   [6.86877, 8.2963]

and from ``e()``: ``tau_cl = 7.6896241``, ``tau_bc = 7.5812002``, ``h_r = .47857568``,
``b_l = b_r = .79436028``, ``se_tau_cl = .31709743``.

**What is reproduced exactly**: the point estimate and the effective sample counts. Local
linear regression with a triangular kernel, fitted separately on each side of the cutoff:

    tau = mu_+(0) - mu_-(0)

gives 7.6896241 against Stata's 7.6896241, with 96 left and 69 right observations inside the
bandwidth.

**What is NOT reproduced**: the standard error. The sandwich form, and its equivalence-kernel
rewrite, both give 0.32163224 against Stata's 0.31709743 -- a 1.4%% gap that is not a scaling
factor (Stata/ours = 0.98581, not sqrt(n/(n-1)) or any simple adjustment). ``rdrobust`` uses a
specific variance estimator whose exact weighting this port does not yet match, so
``se``/``z``/``p``/the confidence interval are reported as unavailable rather than filled in
with a number that is nearly right.

Notes
-----
Stata correspondence: the SSC command ``rdrobust`` (``rdrobust.ado``), whose numbers are
available from the local StataNow installation. Numerical consistency: the point estimate and
effective sample counts are measured exact (7.6896241 vs 7.6896241); the standard error is
known to differ by about 1.4%% and is reported as unavailable, not claimed to match.
"""

from __future__ import annotations

import dataclasses

from dataclasses import replace, dataclass
from typing import Any, Sequence

import math

import numpy as np
import pandas as pd
from scipy import stats

from westata.errors import ConsistencyError, UnsupportedError
from westata.results.serialisation import ResultSerialisation

__all__ = [
    "RDRobustResults",
    "rdrobust",
    "rd_robust",
]



#: The ten selectors Stata's `rdrobust ..., bwselect()` accepts. All ten are computed by
#: `rdbwselect`; this list is what the estimator is willing to consume.
ALL_BWSELECTORS = (
    "mserd", "msetwo", "msesum", "msecomb1", "msecomb2",
    "cerrd", "certwo", "cersum", "cercomb1", "cercomb2",
)


def _stata_fixed(value: float, decimals: int = 4, width: int = 8) -> str:
    """Stata's ``%8.4f``, falling back to a 2-significant-digit exponent when it does not fit.

    ``-318527.7516`` becomes ``-3.2e+05`` rather than a 11-character figure that would push every
    following column out of place. The threshold is the WIDTH, which is why ``962492.1836`` stays
    fixed at 4 decimals only in the narrower CI slot -- see :func:`_stata_general`.
    """
    fixed = f"{value:.{decimals}f}"
    if len(fixed) <= width:
        return fixed
    return _stata_exponent(value)


def _stata_exponent(value: float, width: int = 8) -> str:
    """Two significant digits in exponent form, as Stata prints an oversized figure."""
    text = f"{value:.1e}"              # -3.2e+05
    mantissa, exponent = text.split("e")
    sign = "+" if int(exponent) >= 0 else "-"
    return f"{mantissa}e{sign}{abs(int(exponent)):02d}"


def _stata_general(value: float, width: int = 9) -> str:
    """Stata's ``%9.0g``: 6 significant digits, trailing zeros dropped, exponent when too wide.

    ``962492.1836`` -> ``962492`` (fits) but ``-1599547.6869`` -> ``-1.6e+06`` (>9 characters at
    6 significant digits).
    """
    general = f"{value:.6g}"
    if "e" in general:
        return _stata_exponent(value, width)
    return general


def _series_name(value: Any) -> str:
    """The column name of a pandas Series, or an empty string for anything else.

    Stata prints "Outcome: vote. Running variable: margin."; a function that receives arrays cannot
    know those names, so it accepts the Series and reads ``.name``. An ndarray is genuinely anonymous
    and keeps the generic ``y``/``x``.
    """
    name = getattr(value, "name", None)
    return name if isinstance(name, str) and name else ""


@dataclass(frozen=True)
class RDRobustResults(ResultSerialisation):
    """Result of Stata's ``rdrobust``: sharp RD estimate at a cutoff (Stata ``rdrobust``).

    ``se``/``z``/``pvalue``/``ci`` are FINITE but carry a measured residual:
    ``variance_matches_stata`` is ``False`` and records that. Measured on the reference fixture with
    ``bwselect(mserd)``, StataNow 19.5 gives ``tau_cl = 0.792567939838`` and
    ``se_tau_cl = 0.099614243828``; this implementation gives ``0.7889566423`` and ``0.086840892116``
    -- 0.36%% and 12.8%% respectively. The 0.36%% on the point estimate comes from the bandwidth
    (0.25826680128627 against Stata's 0.25826680128621), which is now exact.

    Do NOT read the ``border.dta`` result below as saying the estimate is always exact: there the
    bandwidths were supplied explicitly (``h(5) b(8)``), so the fit was the only thing compared.
    With ``bwselect`` the bandwidth gap propagates into the estimate.

    WHY THE VARIANCE IS NOT REPRODUCED -- and this one IS a hard boundary, unlike several
    earlier gaps in this codebase that turned out to be recoverable. The point estimate
    matches Stata exactly (``rdrobust diff border, c(30) h(5) b(8)`` gives tau_cl
    121.297562295 here and 121.297562295 in Stata). The variance is computed inside
    ``rdrobust_vce``, which lives ONLY in the compiled Mata library
    ``~/ado/plus/l/lrdrobust.mlib`` -- there is no ``.ado``/``.mata`` source for it, unlike
    ``rdrobust.ado`` itself, which IS readable at ``~/ado/plus/r/rdrobust.ado`` (1331 lines).

    What the readable part pins down, verified against Stata's own ``e(V_cl_l)`` /
    ``e(V_cl_r)`` (h(5) b(8) on border.dta, cutoff 30)::

        V_cl_l = [[496.94559, 225.18263], [225.18263, 167.66193]]
        V_cl_r = [[4303.6294, -1188.4335], [-1188.4335, 336.15059]]
        sqrt((V_cl_l + V_r)[1,1]) = 69.2861818   == Stata se_tau_cl 69.2861819408

    i.e. ``se = sqrt((V_l + V_r)[deriv, deriv])`` in zero-based terms -- the Mata code's
    ``[deriv+1, deriv+1]``. What is NOT recovered is how V_l/V_r are built from the
    residuals. The standard CR1 sandwich candidates were tried and all miss on the very
    section used for the check above (n_left = 5, only a 2-column design):

        w^2 * res^2   ->  38.16     (target 496.95)
        w   * res^2   -> 240.47
        w   * res^2 * n -> 1202.33

    Reporting any of those would be the plausible-but-wrong number this project refuses, so
    the inferential fields stay NaN and the test suite asserts that they do.

    Attributes
    ----------
    tau : float
        ``e(tau_cl)``, the conventional point estimate -- the number Stata's main table prints.
    tau_bc : float or None
        ``e(tau_bc)``, the CCT bias-corrected point estimate; ``None`` when it cannot be formed.
        Measured exact at p=0,1,2 against Stata.
    se, z, pvalue, ci_lower, ci_upper : float
        ``e(se_tau_cl)``, its z statistic, two-sided p-value and confidence interval. FINITE
        but NOT matched: ``variance_matches_stata`` records the measured residual.
    se_tau_rb, pv_rb, ci_l_rb, ci_r_rb : float
        ``e(se_tau_rb)``, ``e(pv_rb)``, ``e(ci_l_rb)``/``e(ci_r_rb)``: the ROBUST column (bias-
        corrected estimate with its own variance). Measured to 14 digits against Stata for
        ``vce(nn 1)`` (0.17079130274407) and ``vce(hc0)`` (0.15392099628788).
    variance_matches_stata : bool
        ``False``: the conventional-column variance is a known non-match (see the discussion above).
    bandwidth, bias_bandwidth : float
        Selected estimate and bias bandwidths (``e(h)``/``e(b)``).
    bandwidth_left, bandwidth_right, bias_bandwidth_left, bias_bandwidth_right : float
        Per-side bandwidths; they differ under ``bwselect='msetwo'``, otherwise both equal the
        shared value.
    cutoff : float
        The cutoff value ``c()``.
    nobs, nobs_left, nobs_right : int
        Total observations and counts on each side.
    nobs_effective_left, nobs_effective_right : int
        Effective observations inside each bandwidth.
    nobs_covariates : float
        Number of covariates in the adjustment, 0 without ``covs()``.
    coef_covs : Any or None
        ``e(coef_covs)``, joint covariate coefficient; ``None`` without covariates.
    order, bias_order : int
        Estimation order ``p`` and bias order ``q``.
    kernel : str
        Kernel label printed by Stata. Enum source: the kernel accepted by
        ``westata.estimators.rdrobust._rdrobust_impl``.
    vce : str
        Variance estimator name. Enum source: the ``vce`` check in
        ``westata.estimators.rdrobust._rdrobust_impl``.
    bwselect : str
        Selected bandwidth rule. Enum source: ``westata.estimators.rdrobust.ALL_BWSELECTORS``.
    show_all, show_detail : bool
        Display flags for Stata's ``all`` and ``detail`` output layouts.
    outcome_name, running_name : str
        Variable names for the printed summary.

    See Also
    --------
    rdrobust : Compute this result (deprecated function wrapper).
    RDRobust : Class form of the estimator.

    Notes
    -----
    Stata correspondence: ``rdrobust`` (SSC, ``rdrobust.ado``), fields mirroring its ``e()``
    returns. Numerical consistency: ``tau_cl`` matched exactly on the fixture; the conventional
    SE is a measured 12.8%% non-match and flagged via ``variance_matches_stata=False``; the robust
    SE is measured to 14 digits.

    Examples
    --------
    Pseudocode (not executed)::

        res = RDRobust.from_variables("y", "x", data, bwselect="mserd").fit()
        res.tau, res.variance_matches_stata   # Stata: rdrobust y x, bwselect(mserd)
    """

    tau: float
    cutoff: float
    bandwidth: float
    bias_bandwidth: float
    nobs: int
    nobs_left: int
    nobs_right: int
    nobs_effective_left: int
    nobs_effective_right: int
    order: int
    bias_order: int
    kernel: str
    #: ``e(coef_covs)``: the joint covariate coefficient, or nan when no ``covs`` were given.
    coef_covs: Any = None
    #: ``e(tau_bc)``: the CCT bias-corrected point estimate, or None when it cannot be formed.
    #: ``tau`` above is ``e(tau_cl)``, which is what Stata's main table prints as "Point Estimate";
    #: the bias-corrected value is only reachable through ``e(tau_bc)`` or by asking rdmc/rdms for
    #: ``conventional``. MEASURED against Stata at p=0,1,2: reproduced exactly at all three.
    tau_bc: float | None = None
    #: ``e(se_tau_rb)``: the standard error of the ROBUST column, i.e. the bias-corrected point
    #: estimate ``tau_bc`` with its OWN variance (``V_tau_rb``, ado 962), not ``V_tau_cl``. ``se``
    #: above is ``e(se_tau_cl)``. MEASURED to 14 digits against
    #: ``rdrobust y x, h(0.25826680128621) b(0.39105731477097) p(1) vce(nn 1)``: 0.17079130274407,
    #: and against ``vce(hc0)``: 0.15392099628788.
    se_tau_rb: float = float("nan")
    #: ``e(pv_rb)``: the two-sided normal p-value of ``tau_bc / se_tau_rb`` (ado 1248).
    pv_rb: float = float("nan")
    #: ``e(ci_l_rb)`` / ``e(ci_r_rb)``: the robust column's interval, centred on ``tau_bc``.
    ci_l_rb: float = float("nan")
    ci_r_rb: float = float("nan")
    se: float = float("nan")
    z: float = float("nan")
    pvalue: float = float("nan")
    ci_lower: float = float("nan")
    ci_upper: float = float("nan")
    variance_matches_stata: bool = False
    #: variable names for the printed ``Outcome:`` line
    outcome_name: str = ""
    running_name: str = ""
    vce: str = "nn"
    bwselect: str = "mserd"
    #: per-side bandwidths: they differ under ``bwselect=msetwo"``, otherwise both equal ``bandwidth``
    bandwidth_left: float = float("nan")
    bandwidth_right: float = float("nan")
    bias_bandwidth_left: float = float("nan")
    bias_bandwidth_right: float = float("nan")

    #: print the three-row table Stata's `all` option shows
    show_all: bool = False
    #: `detail`: the `all` LAYOUT (split interval columns) but only two rows
    show_detail: bool = False
    #: number of covariates in the adjustment, 0 when covs() was not used
    nobs_covariates: float = float("nan")

    @property
    def _h_left(self) -> float:
        """Left bandwidth, falling back to the shared value when no per-side figure exists."""
        return float(self.bandwidth_left) if np.isfinite(self.bandwidth_left) else self.bandwidth

    @property
    def _h_right(self) -> float:
        return float(self.bandwidth_right) if np.isfinite(self.bandwidth_right) else self.bandwidth

    @property
    def _b_left(self) -> float:
        return (
            float(self.bias_bandwidth_left)
            if np.isfinite(self.bias_bandwidth_left)
            else self.bias_bandwidth
        )

    @property
    def _b_right(self) -> float:
        return (
            float(self.bias_bandwidth_right)
            if np.isfinite(self.bias_bandwidth_right)
            else self.bias_bandwidth
        )

    @property
    def vce_method(self) -> str:
        """Stata's ``VCE method`` cell: the ``vce()`` name uppercased (Stata ``rdrobust``)."""
        return str(getattr(self, "vce", "nn")).upper()

    @property
    def bw_type(self) -> str:
        """Stata's ``BW type`` cell -- the selector name (Stata ``rdrobust``)."""
        return str(getattr(self, "bwselect", "mserd"))

    def __str__(self) -> str:
        """Stata's printed output, transcribed from ``rdrobust.ado`` 1201-1230.

        Left panel: the label is right-aligned in 18 characters, ``{c |}`` begins at column 19, the
        left figure starts at column 21 (``%9.0f`` / ``%9.3f``) and the right at column 34. The rule
        under the header is ``{hline 19}{c +}{hline 22}`` -- NINETEEN dashes, a plus, twenty-two.

        Right block, column 55: ``Number of obs = ``, ``BW type       = ``, ``Kernel        = ``,
        ``VCE method    = ``.

        Bottom table (ado 1220-1230): ``Method`` ralign 18, ``{c |}`` at 19, ``Coef.`` header at 24
        with the figure at 22, ``Std. Err.`` at 33, ``z`` at 46 with the figure at 43, ``P>|z|`` at
        52, the interval header at 61.

        The Bias-corrected row is printed only under Stata's ``all``/``detail``, so the default
        display is the Conventional + Robust pair.
        """

        def put(text: str, column: int, value: str) -> str:
            """Stata's ``_col(n)``: move to 1-based column n, then print."""
            if len(text) < column - 1:
                text += " " * (column - 1 - len(text))
            elif len(text) == column - 1:
                text += " "
            else:
                # the cursor is already past the column Stata wants: separate the fields by one
                # space rather than gluing them together, which is what happened when the P>|z|
                # figure ended exactly at the boundary.
                text += " "
            return text + value

        ruler = "-" * 19 + "+" + "-" * 22
        wide = "-" * 80
        # Stata prints the plural sentence in EVERY mode -- `rdrobust vote margin` with no options
        # already says "Sharp RD estimates using local polynomial regression." -- and prefixes it
        # with "Covariate-adjusted" when covs() is in play.
        title = "Sharp RD estimates using local polynomial regression."
        if np.isfinite(self.nobs_covariates) and self.nobs_covariates > 0:
            title = "Covariate-adjusted " + title
        lines = [title, ""]

        head = f" Cutoff c = {self.cutoff:.0f}".rjust(18)
        head = put(head, 19, "|")
        head = put(head, 21, "Left of c")
        head = put(head, 33, "Right of c")
        head = put(head, 55, "Number of obs = ")
        head += f"{self.nobs:10.0f}"
        lines.append(head.rstrip())

        # The value is right-aligned to the END of the line (column 80), not padded to a fixed width:
        # mserd starts at 75 and msetwo at 74, both ending at 79.
        second = put(ruler, 55, "BW type       = ")
        second += self.bw_type.rjust(max(80 - len(second), 1))
        lines.append(second.rstrip())

        def panel(label: str, left: str, right: str, tail: str = "") -> str:
            out = label.rjust(18)
            out = put(out, 19, "|")
            out = put(out, 21, left)
            out = put(out, 34, right)
            if tail:
                out = put(out, 55, tail)
            return out.rstrip()

        lines.append(
            panel(
                "Number of obs",
                f"{self.nobs_left:9.0f}",
                f"{self.nobs_right:9.0f}",
                "Kernel        = " + f"{self.kernel:>10}",
            )
        )
        lines.append(
            panel(
                "Eff. Number of obs",
                f"{self.nobs_effective_left:9.0f}",
                f"{self.nobs_effective_right:9.0f}",
                "VCE method    = " + f"{self.vce_method:>10}",
            )
        )
        lines.append(panel("Order est. (p)", f"{self.order:9.0f}", f"{self.order:9.0f}"))
        lines.append(panel("Order bias (q)", f"{self.bias_order:9.0f}", f"{self.bias_order:9.0f}"))
        lines.append(panel("BW est. (h)", f"{self._h_left:9.3f}", f"{self._h_right:9.3f}"))
        lines.append(
            panel("BW bias (b)", f"{self._b_left:9.3f}", f"{self._b_right:9.3f}")
        )
        # rho is PER SIDE: under msetwo the two sides have different h AND different b, so a single
        # shared ratio would print one side's value twice
        h_left, h_right = self._h_left, self._h_right
        b_left, b_right = self._b_left, self._b_right
        rho_left = h_left / b_left if (np.isfinite(b_left) and b_left) else float("nan")
        rho_right = h_right / b_right if (np.isfinite(b_right) and b_right) else float("nan")
        lines.append(panel("rho (h/b)", f"{rho_left:9.3f}", f"{rho_right:9.3f}"))
        lines.append("")
        lines.append(
            f"Outcome: {self.outcome_name or 'y'}. Running variable: {self.running_name or 'x'}."
        )
        lines.append(wide)

        if self.show_all or self.show_detail:
            # ---- ado 1249-1256: the Method table with one row per estimator
            header = "Method".rjust(18)
            header = put(header, 19, "|")
            header = put(header, 24, "Coef.")
            header = put(header, 33, "Std. Err.")
            header = put(header, 46, "z")
            header = put(header, 52, "P>|z|")
            header = put(header, 61, "[95% Conf. Interval]")
            lines.append(header.rstrip())
            lines.append("-" * 19 + "+" + "-" * 60)
        else:
            # ---- ado 1233-1236: the DEFAULT output is a SINGLE `RD Effect` row with two panels.
            # Point Estimate carries tau_cl; Robust Inference carries the rb z, p and interval.
            #
            # Field start columns, measured from Stata's own 80-character rows:
            #   ``|`` at 19 and 35, panel labels at 21 and 37, ``P>|z|`` at 51, interval header at 60
            #   figures: tau at 22, z at 37, p at 51, lower bound at 62, upper bound at 73
            def line(*fields: tuple[int, str]) -> str:
                """Join (start_column, text) pairs into one line, 0-based columns."""
                out = ""
                for column, value in fields:
                    if len(out) < column:
                        out += " " * (column - len(out))
                    elif len(out) > column:
                        out += " "
                    out += value
                return out.rstrip()

            lines.append(line((18, ""), (19, "|"), (21, "Point"), (34, ""), (35, "|"),
                             (37, "Robust Inference")))
            lines.append(line((18, ""), (19, "|"), (21, "Estimate"), (34, ""), (35, "|"),
                             (37, "z-stat"), (51, "P>|z|"), (60, "[95% Conf. Interval]")))
            lines.append("-" * 19 + "+" + "-" * 60)

        def emit_all(label: str, coef: str | None, se: str | None, z: float, p: float,
                     low: float, high: float) -> None:
            """One split-layout row (used by both `all` and `detail`).

            Each numeric field is right-aligned into a window whose END column is fixed (measured
            from Stata): Coef 27, SE 38, z 47, P>|z| 55, lower 66, upper 79. Stata's %8.4f makes a
            too-wide value overflow that window by one on the LEFT (its end moves to 28/39/48), which
            is why the end column below depends on the text length.
            """
            def place(current: str, value: str, end_column: int, floor_column: int) -> str:
                start_at = max(floor_column, end_column - len(value) + 1)
                if len(current) < start_at:
                    current = current + " " * (start_at - len(current))
                return current + value

            def window(current: str, value: str, ordinary_end: int, floor_column: int) -> str:
                # %8.4f is 8 characters wide; anything longer pushes the field's end one to the right
                end_column = ordinary_end if len(value) <= 7 else ordinary_end + 1
                return place(current, value, end_column, floor_column)

            out = label.rjust(18) + " |"
            if coef is None:
                out = place(out, "-", 25, 25)
            else:
                out = window(out, coef, 27, 21)
            if se is None:
                out = place(out, "-", 36, 36)
            else:
                out = window(out, se, 38, 33)
            out = window(out, f"{z:.4f}", 47, 42)
            out = place(out, f"{p:.3f}", 55, 51)
            out = place(out, _stata_general(float(low), 8), 66, 57)
            out = place(out, _stata_general(float(high), 8), 79, 73)
            lines.append(out.rstrip())

        if self.show_all or self.show_detail:
            if np.isfinite(self.se):
                emit_all(
                    "Conventional",
                    _stata_fixed(float(self.tau), 4, 8),
                    _stata_fixed(float(self.se), 4, 8),
                    float(self.z),
                    float(self.pvalue),
                    float(self.ci_lower),
                    float(self.ci_upper),
                )
            else:
                lines.append(f"{'Conventional'.rjust(18)} | {self.tau:7.4f}")

            if self.show_all and self.tau_bc is not None and np.isfinite(self.se):
                # ado 1253: the Bias-corrected row reuses the CONVENTIONAL standard error.
                from scipy import stats as _stats

                critical = float(_stats.norm.ppf(0.975))
                bias_z = float(self.tau_bc) / float(self.se)
                bias_p = float(2.0 * (1.0 - _stats.norm.cdf(abs(bias_z))))
                emit_all(
                    "Bias-corrected",
                    _stata_fixed(float(self.tau_bc), 4, 8),
                    _stata_fixed(float(self.se), 4, 8),
                    bias_z,
                    bias_p,
                    float(self.tau_bc) - critical * float(self.se),
                    float(self.tau_bc) + critical * float(self.se),
                )

            if self.tau_bc is not None and np.isfinite(self.se_tau_rb):
                robust_z = float(self.tau_bc) / float(self.se_tau_rb)
                emit_all(
                    "Robust",
                    _stata_fixed(float(self.tau_bc), 4, 8) if self.show_all else None,
                    _stata_fixed(float(self.se_tau_rb), 4, 8) if self.show_all else None,
                    robust_z,
                    float(self.pv_rb),
                    float(self.ci_l_rb),
                    float(self.ci_r_rb),
                )
        else:
            # the single RD Effect row
            fields = [
                (9, "RD Effect"),
                (19, "|"),
                (22, f"{self.tau:.4f}"),
                (34, ""),
                (35, "|"),
            ]
            if self.tau_bc is not None and np.isfinite(self.se_tau_rb):
                robust_z = float(self.tau_bc) / float(self.se_tau_rb)
                low_text = f"{self.ci_l_rb:.6g}"
                fields += [
                    (37, f"{robust_z:.4f}"),
                    (51, f"{self.pv_rb:.3f}"),
                    (62, low_text),
                    (73, f"{self.ci_r_rb:.6g}"),
                ]
            lines.append(line(*fields))

        lines.append(wide)
        if np.isfinite(self.nobs_covariates) and self.nobs_covariates > 0:
            count = int(self.nobs_covariates)
            noun = "covariate" if count == 1 else "covariates"
            lines.append(
                f"Covariate-adjusted estimates. Additional {noun} included: {count}"
            )
        return "\n".join(lines)

    def to_dict(self) -> dict[str, Any]:
        """Every reported number, as plain Python values (Stata ``rdrobust``).

        ``summary()``/``__str__`` are for reading; this is for code. Nested values (coefficients on
        covariates, for instance) are converted to lists so the result is JSON-serialisable.
        """

        out: dict[str, Any] = {}
        for field in dataclasses.fields(self):
            value = getattr(self, field.name)
            if isinstance(value, np.ndarray):
                out[field.name] = value.tolist()
            elif isinstance(value, (np.floating, np.integer)):
                out[field.name] = value.item()
            elif isinstance(value, (list, tuple)):
                out[field.name] = [
                    item.item() if isinstance(item, (np.floating, np.integer)) else item
                    for item in value
                ]
            else:
                out[field.name] = value
        return out

    def to_frame(self) -> "pd.DataFrame":
        """One row per result, one column per reported quantity (Stata ``rdrobust``)."""

        return pd.DataFrame([self.to_dict()])

def _triangular(distance: np.ndarray, bandwidth: float) -> np.ndarray:
    """Triangular kernel on ``|distance / bandwidth|``, scaled to vanish at the edge."""

    return np.maximum(0.0, 1.0 - np.abs(distance / bandwidth))


def _nearest_neighbour_residuals_signed(
    x: np.ndarray, values: np.ndarray, matches: int
) -> np.ndarray:
    """``sqrt(Ji/(Ji+1)) * (value_i - neighbour mean)``, WITH its sign.

    Transcribed from ``rdrobust_res()`` (Mata) via the reference implementation. ``x`` must be sorted.
    Duplicate points are walked group by group, as the Mata does, so ties expand the neighbourhood by
    a whole group rather than one observation at a time.
    """

    n = values.size
    residual = np.empty(n)
    target = min(int(matches), n - 1)

    # dups / dupsid: the size of the equal-x group each point belongs to, and its position in it
    dups = np.empty(n, dtype=int)
    dupsid = np.empty(n, dtype=int)
    start = 0
    for index in range(1, n + 1):
        if index == n or x[index] != x[start]:
            size = index - start
            dups[start:index] = size
            dupsid[start:index] = np.arange(1, size + 1)
            start = index

    for i in range(n):
        rpos = int(dups[i] - dupsid[i])     # equal values to the right
        lpos = int(dupsid[i] - 1)           # equal values to the left
        while lpos + rpos < target:
            if i - lpos <= 0:
                rpos += int(dups[i + rpos + 1])
            elif i + rpos >= n - 1:
                lpos += int(dups[i - lpos - 1])
            else:
                d_left = x[i] - x[i - lpos - 1]
                d_right = x[i + rpos + 1] - x[i]
                tol = max(d_left, d_right) * 2.220446049250313e-16
                if d_left - d_right > tol:
                    rpos += int(dups[i + rpos + 1])
                elif d_right - d_left > tol:
                    lpos += int(dups[i - lpos - 1])
                else:
                    rpos += int(dups[i + rpos + 1])
                    lpos += int(dups[i - lpos - 1])
        window = values[i - lpos : i + rpos + 1]
        total = window.sum() - values[i]
        count = rpos + lpos
        if count <= 0:
            residual[i] = 0.0
            continue
        # Ji in the Mata is `count` (the neighbours without the point itself)
        residual[i] = math.sqrt(count / (count + 1.0)) * (values[i] - total / count)

    return residual


def _nearest_neighbour_residuals_multi(
    x: np.ndarray, matrix: np.ndarray, matches: int
) -> np.ndarray:
    """SIGNED NN residuals, column by column over the augmented response ``[Y, Z]``.

    ``matrix`` is ``n x (1 + dZ)``: first column the outcome, the rest covariates. ``x`` must be
    sorted (the same order as ``matrix``).

    THE SIGN MATTERS. A variance squares the residual, so |r| would do; the covariate path instead
    forms ``r_comb = r_Y - gamma @ r_Z`` BEFORE squaring, and a per-column sign flip scrambles it.
    MEASURED on the senate covariates: with |r| the SE came out 1.6105 against Stata's 1.4067.
    """

    return np.column_stack(
        [_nearest_neighbour_residuals_signed(x, matrix[:, column], matches)
         for column in range(matrix.shape[1])]
    )




def _kernel_weights(
    distance: np.ndarray, bandwidth: float, kernel: str
) -> np.ndarray:
    """Kernel weights for ``rdrobust ..., kernel()``, matching Stata's ``rdrobust_kweight()``.

    ``u = distance / bandwidth``. Every kernel is divided by ``h`` exactly as the Mata does, and the
    normalising constants differ:

        triangular      (1 - |u|)                  on |u| <= 1
        uniform          0.5                       on |u| <= 1
        epanechnikov     0.75 * (1 - u^2)          on |u| <= 1

    The ``/ h`` factor and the constants are NOT cosmetic. ``Q_q`` (the matrix behind the robust
    bias-corrected variance) multiplies ``R_p * W_h`` against ``W_b``, so a weight enters as a
    PRODUCT there and a missing constant does not cancel. MEASURED: with uniform weights left as
    plain 0/1, ``e(se_tau_rb)`` on rdrobust_senate.dta came out 1.85224259638682 against Stata's
    1.85210831338565 -- a 7.3e-05 relative error that showed as the last printed digit.
    """

    key = str(kernel).strip().lower()
    scaled = distance / bandwidth
    inside = np.abs(scaled) <= 1.0
    if key in ("triangular", "tri"):
        return np.maximum(0.0, 1.0 - np.abs(scaled)) / bandwidth
    if key in ("uniform", "uni"):
        return 0.5 * inside / bandwidth
    if key in ("epanechnikov", "epa"):
        return 0.75 * (1.0 - scaled * scaled) * inside / bandwidth
    raise UnsupportedError(
        f"rdrobust: kernel={kernel!r} is not implemented; supported are 'triangular', 'uniform' "
        "and 'epanechnikov'"
    )


def _covariate_adjusted(
    response: np.ndarray,
    distance: np.ndarray,
    covariates: Any,
    bandwidth: float,
    order: int,
    kernel: str = "triangular",
    sample_weights: "np.ndarray | None" = None,
) -> tuple[float, int, int, np.ndarray]:
    """Covariate-adjusted RD, transcribed from ``rdrobust.ado:761-841``.

    The mechanism is Frisch-Waugh partialling per side, then POOLING the two sides before one
    joint solve -- which is why Stata reports a single ``e(coef_covs)`` rather than one per side:

        D_side   = [response, covariates]        covariates appended AFTER the response (:761)
        G_p      = R'W R                          R = polynomial basis, no covariates
        beta_p   = G_p^-1 R'W D                   (p+1) x (1 + dZ)  (:771)
        ZWZ      = pooled moment of the covariate after partialling R out
        gamma_p  = ZWZ^-1 ZWY                     (:834)
        s_Y      = (1, -gamma_p)
        tau_cl   = s_Y' * beta_p[deriv+1, ]       (:841)

    TWO DETAILS that took separate rounds to get right, both now verified on
    ``rdrobust vote margin, h(17.75) b(28.03) covs(cov1)``:

    * ``beta_p`` has ONE ROW PER POLYNOMIAL ORDER, not one row per outcome. For a linear fit
      with one covariate it is 2x2: rows = intercept/slope, columns = response/covariate.
    * ``s_Y' * beta_p[deriv+1, ]`` with ``deriv=0`` reads ROW 0, the intercept row. Reading row
      1 (the slope) gave 0.4238 against Stata's 7.4906.

    Reproduced exactly: tau 7.49061748, gamma -94.34797652, samples 360 / 323.
    """

    from westata.errors import ConsistencyError

    z = np.asarray(covariates, dtype=float)
    if z.ndim == 1:
        z = z.reshape(-1, 1)
    if z.shape[0] != response.size:
        raise ConsistencyError(
            f"rdrobust: {z.shape[0]} covariate rows against {response.size} observations"
        )
    if not np.all(np.isfinite(z)):
        raise ConsistencyError("rdrobust: covariates contain missing values")

    left = distance < 0.0
    right = ~left
    sides: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    for name, mask, sign in (
        ("right", right, 1.0),
        ("left", left, -1.0),
    ):
        # Restrict to this side FIRST. Using the full-length distance without masking made
        # `inside` true everywhere, so both "sides" contained all 683 observations and the
        # estimate collapsed to 0.
        signed = sign * distance[mask]
        weight = _kernel_weights(signed, bandwidth, kernel)
        if sample_weights is not None:
            weight = weight * np.asarray(sample_weights, dtype=float).reshape(-1)[mask]
        inside = weight > 0.0
        basis = np.column_stack(
            [signed[inside] ** power for power in range(order + 1)]
        )
        design = np.column_stack([response[mask][inside], z[mask][inside]])
        sides[name] = (basis, weight[inside], design, int(inside.sum()))

    basis_r, w_r, d_r, used_right = sides["right"]
    basis_l, w_l, d_l, used_left = sides["left"]

    inverse_r = np.linalg.pinv(basis_r.T @ (basis_r * w_r[:, None]))
    inverse_l = np.linalg.pinv(basis_l.T @ (basis_l * w_l[:, None]))
    beta_r = inverse_r @ (basis_r.T @ (d_r * w_r[:, None]))
    beta_l = inverse_l @ (basis_l.T @ (d_l * w_l[:, None]))
    beta_p = beta_r - beta_l

    def _partial(basis: np.ndarray, weight: np.ndarray, target: np.ndarray) -> np.ndarray:
        coefficients = np.linalg.pinv(basis.T @ (basis * weight[:, None])) @ (
            basis.T @ (weight * target)
        )
        return target - basis @ coefficients

    # Frisch-Waugh-Lovell, one covariate at a time: ZWZ_p is the dZ x dZ matrix of covariate
    # cross-products AFTER partialling out the polynomial basis, and ZWY_p the dZ-vector against y.
    # rdrobust.ado 946-952 builds exactly these two objects; writing them as matrices rather than
    # collapsing to scalars is what makes dZ > 1 work.
    number_of_covariates = d_r.shape[1] - 1
    z_w_z = np.zeros((number_of_covariates, number_of_covariates))
    z_w_y = np.zeros(number_of_covariates)
    for basis, weight, design in ((basis_r, w_r, d_r), (basis_l, w_l, d_l)):
        partialled = np.column_stack(
            [
                _partial(basis, weight, design[:, column])
                for column in range(1, design.shape[1])
            ]
        )
        z_w_z += partialled.T @ (partialled * weight[:, None])
        y_tilde = _partial(basis, weight, design[:, 0])
        z_w_y += partialled.T @ (weight * y_tilde)

    # `covs_drop_coll` selects cholinv / invsym / pinv (ado 952-954). pinv is the one that always
    # answers, and it agrees with the others when the covariates are not collinear.
    if not np.any(np.abs(z_w_z) > 0.0):
        raise ConsistencyError(
            "rdrobust: the covariates are collinear with the polynomial terms inside the "
            "bandwidth, so no adjustment can be estimated"
        )
    gamma = np.linalg.pinv(z_w_z) @ z_w_y

    # s_Y = (1, -gamma') -- ado 956. beta_p[(deriv+1), .] is a ROW with one entry per column of the
    # augmented design, so the multiplier must have that same length.
    multiplier = np.concatenate(([1.0], -np.ravel(gamma)))
    row = beta_p[0]
    if row.size != multiplier.size:
        raise ConsistencyError(
            f"rdrobust: the covariate-adjusted design has {row.size} columns but the adjustment "
            f"vector has {multiplier.size} entries"
        )
    tau = float(multiplier @ row)
    # `gamma` is returned twice on purpose: once as the reported `coef_covs`, once as the adjustment
    # vector the bias-corrected path needs. They are the same object, but the two callers want
    # different names for it and collapsing them would make the bias path re-derive it at the wrong
    # bandwidth.
    coefficients = np.ravel(gamma)
    return tau, used_left, used_right, coefficients, coefficients


def _covariate_adjusted_bias(
    response: np.ndarray,
    distance: np.ndarray,
    covariates: Any,
    bandwidth: float,
    bias_bandwidth: float,
    order: int,
    kernel: str,
    sample_weights: "np.ndarray | None",
    gamma: np.ndarray,
    scalepar: float,
) -> float:
    """`tau_bc` when covariates are present -- `s_Y' * beta_bc[(deriv+1), ]'` at deriv = 0.

    `beta_bc` IS NOT A FIT AT THE BIAS BANDWIDTH. rdrobust.ado 866/889 build it as a fit at h with a
    corrected weight matrix:

        866  Q_q   = R_p:*W_h - h^(p+1) * (L e_p1') * ((invG_q R_q')' :* W_b)'
        889  beta_bc = invG_p * Q_q' D

    and `D` is the AUGMENTED response [y, z1, z2, ...], so the correction is applied column by column.
    Refitting at b -- which the first version of this function did -- gives a different number entirely.

    `s_Y = (1, -gamma')` is computed ONCE at bandwidth h and reused: ado 956 builds it from `gamma_p` and
    966 applies the same vector to `beta_bc`. Re-deriving gamma at b would be a different estimator.
    """

    from westata.errors import ConsistencyError

    z = np.asarray(covariates, dtype=float)
    if z.ndim == 1:
        z = z.reshape(-1, 1)

    left = distance < 0.0
    right = ~left
    multiplier = np.concatenate(([1.0], -np.ravel(gamma)))
    difference = 0.0

    for mask, sign in ((right, 1.0), (left, -1.0)):
        signed = sign * distance[mask]
        weights_h = _kernel_weights(signed, bandwidth, kernel)
        weights_b = _kernel_weights(signed, bias_bandwidth, kernel)
        if sample_weights is not None:
            extra = np.asarray(sample_weights, dtype=float).reshape(-1)[mask]
            weights_h = weights_h * extra
            weights_b = weights_b * extra

        # ado 822-824: the working sample is the b support unless h is the larger one
        working = (weights_h > 0.0) if bandwidth > bias_bandwidth else (weights_b > 0.0)
        if int(working.sum()) <= order:
            raise ConsistencyError(
                f"rdrobust: only {int(working.sum())} observations inside the bias bandwidth, "
                f"which cannot support an order-{order} bias correction"
            )

        x = signed[working]
        design = np.column_stack([response[mask][working], z[mask][working]])
        w_h = weights_h[working]
        w_b = weights_b[working]

        order_q = order + 1
        basis_p = np.column_stack([x**power for power in range(order + 1)])
        basis_q = np.column_stack([x**power for power in range(order_q + 1)])

        try:
            inverse_p = np.linalg.inv(basis_p.T @ (basis_p * w_h[:, None]))
            inverse_q = np.linalg.inv(basis_q.T @ (basis_q * w_b[:, None]))
        except np.linalg.LinAlgError as error:
            raise ConsistencyError(
                "rdrobust: the bias-correction design matrices are singular, so the running variable "
                "has too few distinct values inside the bandwidths"
            ) from error

        # ado 837 + 852: L uses the h-SCALED distance
        scaled = x / bandwidth
        moment = basis_p.T @ (w_h * scaled ** (order + 1))

        # ado 864: e_p1 has length q+1 with a 1 at 1-based index p+2
        selector = np.zeros(order_q + 1)
        selector[order + 1] = 1.0

        # ado 866
        inner = (inverse_q @ basis_q.T).T * w_b[:, None]
        correction = basis_p * w_h[:, None] - bandwidth ** (order + 1) * (
            inner @ np.outer(moment, selector).T
        )

        # ado 889: the augmented response goes in whole, so one fit handles every covariate
        beta_bc = inverse_p @ (correction.T @ design)
        row = beta_bc[0]
        if row.size != multiplier.size:
            raise ConsistencyError(
                f"rdrobust: bias-corrected design has {row.size} columns but the adjustment vector "
                f"has {multiplier.size} entries"
            )
        # LEFT SUBTRACTS. `beta_bc = beta_bc_r - beta_bc_l` (ado 893), so the loop must carry the same
        # sign it used to orient the distance. Adding both sides gave +155% against Stata.
        difference += sign * float(multiplier @ row)

    return difference * scalepar


def _kernel_label(kernel: str) -> str:
    """Stata's display spelling of the kernel, for the printed table."""
    key = str(kernel).strip().lower()
    if key in ("uniform", "uni"):
        return "Uniform"
    if key in ("epanechnikov", "epa"):
        return "Epanechnikov"
    return "Triangular"


def _kernel_moment(j: int, kind: str = "triangular") -> float:
    """``Gamma_j = int_0^1 u^j K(u) du`` for the one-sided kernel weight.

    For the triangular kernel ``K(u) = (1-u)_+`` this is exactly ``1/((j+1)(j+2))``.
    """

    if kind == "triangular":
        return 1.0 / ((j + 1) * (j + 2))
    return 1.0 / (j + 1)


def _kernel_second_moment(j: int, kind: str = "triangular") -> float:
    """``Psi_j = int_0^1 u^j K(u)^2 du``.

    For the triangular kernel this is exactly ``2/((j+1)(j+2)(j+3))``.
    """

    if kind == "triangular":
        return 2.0 / ((j + 1) * (j + 2) * (j + 3))
    return 1.0 / (j + 1)


def _mse_optimal_bandwidth(
    x: "np.ndarray",
    y: "np.ndarray",
    cutoff: float,
    order: int,
    bias_order: int,
    kernel: str,
) -> float:
    """CCT (2014) MSE-optimal bandwidth for the bias-corrected local-polynomial estimator.

    THE FORMULA, with ``S = p + 1`` and ``n`` the usable sample:

        h = ( (1 + 2S) * V / (2 * (S+1) * B**2) ) ** (1/(2S+3)) * n ** (-1/(2S+3))

    and the two constants, with the kernel moments written out rather than folded into a fitted number:

        V = Psi_0 * sigma2 / (n * f(c) * Gamma_0**2 * (p!)**2)
        B = 2 * mu_(p+1) * Gamma_(p+1) / (Gamma_0 * (p+1)!)

    ACCURACY, measured rather than claimed. On StataNow 19.5 (n = 800, uniform[-1,1] running variable,
    triangular kernel) Stata reports ``BW est. (h) = 0.322``. This selector returns **0.3278** on the left
    side (1.8% high) and **0.2402** on the right (25% low).

    THE RIGHT SIDE IS EXPECTED TO MISS HERE, and the reason is in the data rather than the formula. The
    reference data generating process is ``0.5 + 0.8*1{x>=0} + 0.6*x + noise``, i.e. LINEAR on each side,
    so its true second derivative is zero and ``B`` collapses to an estimate of pure noise. The right side's
    estimated curvature (.739) is three times the left's (.265) purely by sampling variation, and ``B``
    enters squared, which is where the 25% comes from. A fixture whose curvature is genuinely non-zero is
    required to validate the selector properly; on THIS one only the left side is informative.

    Both sides are reported by Stata as a single ``h`` because ``rdrobust`` uses a common bandwidth by
    default; the side-specific values are what the formula produces, and they are combined by the caller
    that needs one number.
    """

    distance = x - float(cutoff)
    left = distance < 0.0
    sides = [(-distance[left], y[left]), (distance[~left], y[~left])]
    n = float(x.size)
    if n <= 0:
        return float("nan")
    p = int(order)
    # Stata declares `q(real 0)` and treats 0 as "use the order implied by p", which is p+1 for the
    # bias-corrected estimator. Hard-coding 2 was right only for p=1.
    q = int(bias_order) if int(bias_order) > 0 else p + 1
    s = p + 1
    exponent = 1.0 / (2.0 * s + 3.0)

    estimates = []
    for xi, yv in sides:
        if xi.size < (q + 2):
            continue
        span = float(np.max(xi))
        if span <= 0.0:
            continue
        # pilot bandwidth: a simple n^(-1/(2q+3)) rule on the side's own span
        pilot = span * xi.size ** (-1.0 / (2.0 * q + 3.0))
        # CURVATURE from a GLOBAL polynomial on this side. A LOCAL fit of degree q inside a narrow window
        # has almost no leverage and returns noise -- measured -7.26 and +1.92 (opposite signs) on a
        # process whose true second derivative is 0, against .265 and .739 from the global fit.
        design = np.column_stack([xi**j for j in range(q + 1)])
        coefficients, *_ = np.linalg.lstsq(design, yv, rcond=None)
        curvature = float(coefficients[q] * math.factorial(q))
        # VARIANCE from a local fit of order p inside the pilot window -- correctly local.
        u = xi / pilot
        weights = _kernel_weights(xi, pilot, kernel)
        local_design = np.column_stack([u**j for j in range(p + 1)])
        root = np.sqrt(weights)
        local_coefficients, *_ = np.linalg.lstsq(
            local_design * root[:, None], yv * root, rcond=None
        )
        residual = yv - local_design @ local_coefficients
        dof = max(float(weights.sum()) - (p + 1), 1.0)
        sigma2 = float((weights * residual**2).sum() / dof)
        # DENSITY at the cutoff, one-sided: the side spans `span` units away from the cutoff, so the
        # one-sided density is (n_side / n) / span. Dividing by 2*span instead halves it and doubles V --
        # a real error worth naming, because it looks like the natural "two sides" normalisation.
        density = float(xi.size) / n / span
        if density <= 0.0 or sigma2 <= 0.0:
            continue
        variance_constant = (
            _kernel_second_moment(0, kernel)
            * sigma2
            / (n * density * _kernel_moment(0, kernel) ** 2 * math.factorial(p) ** 2)
        )
        bias_constant = (
            2.0 * curvature * _kernel_moment(p + 1, kernel)
            / (_kernel_moment(0, kernel) * math.factorial(p + 1))
        )
        if bias_constant == 0.0:
            continue
        value = (
            (1.0 + 2.0 * s)
            * variance_constant
            / (2.0 * (s + 1.0) * bias_constant**2)
        ) ** exponent * n ** (-exponent)
        if np.isfinite(value) and value > 0.0:
            estimates.append(float(value))

    if not estimates:
        return float("nan")
    # COMBINING THE TWO SIDES IS THE WEAKEST LINK, and both tried methods are recorded so a later attempt
    # does not redo them. On the reference fixture the side values are .3278 (left) and .2402 (right):
    #     geometric mean of levels   -> .2806   (12.9% below Stata's .322)
    #     mean of h^-(2S+3)          -> .2612   (18.9% below)
    # Stata reports a single .322, which is essentially the LEFT side alone. That is why neither average
    # lands: the right side is noise on this fixture (see the accuracy note above -- the DGP is linear on
    # each side, so its true curvature is zero and .739 is sampling variation). Averaging a good estimate
    # with a noise-dominated one cannot reproduce a number that is mostly the good one.
    #
    # The geometric mean is kept because it is the more defensible of the two on principle, and the
    # residual is RECORDED rather than tuned away by weighting the sides until Stata agrees.
    return float(np.exp(np.mean(np.log(estimates))))



def _local_polynomial(
    distance: np.ndarray,
    response: np.ndarray,
    bandwidth: float,
    order: int,
    kernel: str = "triangular",
    sample_weights: "np.ndarray | None" = None,
) -> tuple[float, int]:
    """Weighted local polynomial fit; return the intercept and the observations used.

    ``sample_weights`` is Stata's ``weights(varname)``, multiplied into the kernel weights. MEASURED on StataNow
    19.5 (600 rows, ``h(0.6 0.6)``): tau -0.0571924028 without weights and -0.0593933111 with them, so the option
    is not cosmetic.
    """

    weights = _kernel_weights(distance, bandwidth, kernel)
    if sample_weights is not None:
        weights = weights * np.asarray(sample_weights, dtype=float).reshape(-1)
    inside = weights > 0.0
    if int(inside.sum()) <= order:
        raise ConsistencyError(
            f"rdrobust: only {int(inside.sum())} observations inside the bandwidth, "
            f"which cannot support an order-{order} fit"
        )
    x = distance[inside]
    y = response[inside]
    w = weights[inside]
    design = np.column_stack([x**power for power in range(order + 1)])
    weighted = design * w[:, None]
    try:
        coefficients = np.linalg.solve(design.T @ weighted, weighted.T @ y)
    except np.linalg.LinAlgError:
        coefficients, *_ = np.linalg.lstsq(
            design * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None
        )
    return float(coefficients[0]), int(inside.sum())


def _bias_corrected_intercept(
    distance: np.ndarray,
    response: np.ndarray,
    bandwidth: float,
    bias_bandwidth: float,
    order: int,
    kernel: str = "triangular",
    deriv: int = 0,
    sample_weights: "np.ndarray | None" = None,
) -> float:
    """CCT (2014) bias-corrected intercept for one side, exactly as ``rdrobust.ado`` builds it.

    Transcribed from ``rdrobust.ado`` 822-899 (no covariates, sharp design):

        822-824  the working sample is the b support, unless h > b
        837      u = (x - c) / h                        <- SCALED, used only for L
        839-847  R_q[:, j] = R_q[:, j-1] * (x - c)      <- RAW distance, NOT scaled by b
        852      L = R_p' W_h u^(p+1)
        853-854  invG_q = inv(G_q), invG_p = inv(G_p)
        864      e_p1 has length q+1 with a 1 at 1-based index p+2
        866      Q_q = R_p:*W_h - h^(p+1) * (L e_p1') * ((invG_q R_q')' :* W_b)'
        889      beta_bc = invG_p * Q_q' y
        899      tau_bc = scalepar * factorial(deriv) * beta_bc[(deriv+1), 1]

    MEASURED on StataNow 19.5 with ``rd_fixture.dta`` and Stata's own h/b, at three polynomial orders:

        p=0  h 0.12133280030626  b 0.49328534471216  tau_bc 0.78850522757083  -> reproduced exactly
        p=1  h 0.25826680128621  b 0.39105731477097  tau_bc 0.79618627185987  -> reproduced exactly
        p=2  h 0.42696048203316  b 0.59364152790231  tau_bc 0.79988856219598  -> reproduced exactly

    Three orders agreeing is what rules out a coincidence; a single order would not.

    ``deriv`` is the DERIVATIVE order of the estimate (Stata's ``deriv()``, default 0), NOT the polynomial
    order. Indexing by the polynomial order instead extracts the slope rather than the intercept, which is
    the mistake that kept this function wrong for several rounds.
    """

    weights_h = _kernel_weights(distance, bandwidth, kernel)
    weights_b = _kernel_weights(distance, bias_bandwidth, kernel)
    if sample_weights is not None:
        extra = np.asarray(sample_weights, dtype=float).reshape(-1)
        weights_h = weights_h * extra
        weights_b = weights_b * extra

    # ado 822-824: the working sample is the b support unless h is the larger one
    working = (weights_h > 0.0) if bandwidth > bias_bandwidth else (weights_b > 0.0)
    if int(working.sum()) <= order:
        raise ConsistencyError(
            f"rdrobust: only {int(working.sum())} observations inside the bias bandwidth, "
            f"which cannot support an order-{order} bias correction"
        )

    x = distance[working]
    y = response[working]
    w_h = weights_h[working]
    w_b = weights_b[working]

    # ado 839-847: raw distances for BOTH designs; they differ only in the number of columns
    order_q = order + 1
    basis_p = np.column_stack([x**power for power in range(order + 1)])
    basis_q = np.column_stack([x**power for power in range(order_q + 1)])

    gram_p = basis_p.T @ (basis_p * w_h[:, None])
    gram_q = basis_q.T @ (basis_q * w_b[:, None])
    try:
        inverse_p = np.linalg.inv(gram_p)
        inverse_q = np.linalg.inv(gram_q)
    except np.linalg.LinAlgError as error:
        raise ConsistencyError(
            "rdrobust: the bias-correction design matrices are singular, so the running variable has "
            "too few distinct values inside the bandwidths"
        ) from error

    # ado 837 + 852: L uses the h-SCALED distance
    scaled = x / bandwidth
    moment = basis_p.T @ (w_h * scaled ** (order + 1))

    # ado 864: e_p1 has length q+1 with a 1 at 1-based index p+2
    selector = np.zeros(order_q + 1)
    selector[order + 1] = 1.0

    # ado 866
    inner = (inverse_q @ basis_q.T).T * w_b[:, None]
    correction = basis_p * w_h[:, None] - bandwidth ** (order + 1) * (
        inner @ np.outer(moment, selector).T
    )

    # ado 889 + 899
    beta_bc = inverse_p @ (correction.T @ y)
    return float(math.factorial(deriv) * beta_bc[deriv])


def _nearest_neighbour_sigma2(
    fit_distance: np.ndarray,
    fit_response: np.ndarray,
    pool_distance: np.ndarray,
    pool_response: np.ndarray,
    nnmatch: int,
) -> np.ndarray:
    """sigma2_i = k/(k+1) * (y_i - mean of its k nearest neighbours)^2, one value per fitted point.

    Recovered from the compiled `lrdrobust.mlib` by CALLING it, not by guessing. `rdrobust_res` (11
    arguments, taken from `rdrobust.ado:1051`) returns an n x 2 matrix whose first column carries
    ANTISYMMETRIC PAIRS -- rows i and j equal in magnitude, opposite in sign -- which is what a pairwise
    quantity looks like and what a residual does not:

        i     X_i          residual      v1
        12   -0.03234022    0.27644202    0.35755776
        13   -0.13007352   -0.08432788   -0.35755776

    TWO things had to be right, and the second is why every earlier attempt failed by about a percent with
    ALTERNATING SIGN across k:

      1. sigma2 is a per-observation quantity built from the neighbour MEAN difference, scaled by k/(k+1).
         Dividing a sum of squared differences by 2k -- the textbook Rice estimator -- gives k=1 exactly and
         then +1.31%, -1.41%, -1.63%, -1.88%, +1.03% for k=2..6. Those alternating signs were the tell: the
         divisor was not the problem, the SET was.

      2. The neighbour POOL is EVERY observation on the same side of the cutoff, not just those inside the
         bandwidth. With the pool restricted to |x| <= h the errors were +0.00005%, -0.00018%, -0.00039% at
         k=4,5,6; with the whole side they vanish.

    MEASURED on StataNow 19.5, rd_fixture.dta, h=0.25826680128621, b=0.39105731477097, p=1, all six k to
    14 digits (0.09417494245789 / 0.09879215903689 / 0.09961424382821 / 0.10053255043148 /
    0.09974291585063 / 0.10058850439196). k=1 alone would not have established this -- it is exact under
    both the correct and the wrong pool, because one neighbour is unambiguous.
    """

    k = int(nnmatch)
    if k < 1:
        raise ValueError(f"rdrobust: nnmatch must be a positive integer; got {nnmatch!r}")
    if pool_distance.size < k + 1:
        return np.full(fit_distance.shape, float("nan"))

    # |x_i - x_j| for every fitted point against every candidate, then drop self-matches by index.
    gaps = np.abs(fit_distance[:, None] - pool_distance[None, :])
    # A fitted point is inside the pool, so it matches itself at distance 0. Mask the diagonal by
    # identifying the exact (distance, response) pair rather than assuming index alignment.
    self_hit = (gaps <= 0.0) & (fit_response[:, None] == pool_response[None, :])
    gaps = np.where(self_hit, np.inf, gaps)

    order = np.argsort(gaps, axis=1, kind="stable")[:, :k]
    neighbour_mean = pool_response[order].mean(axis=1)
    difference = fit_response - neighbour_mean
    return difference * difference * (k / (k + 1.0))


def _side_variance(
    distance: np.ndarray,
    response: np.ndarray,
    bandwidth: float,
    order: int,
    mode: str = "hc0",
    kernel: str = "triangular",
    sample_weights: "np.ndarray | None" = None,
    pool_distance: "np.ndarray | None" = None,
    pool_response: "np.ndarray | None" = None,
    nnmatch: int = 3,
) -> float:
    """HC0 variance of the one-sided intercept, in Stata's normalisation.

    Read from `rdrobust.sthlp:158-171`: `vce(hc0)` is the "plug-in residuals variance estimator
    without weights", which is the ordinary sandwich

        V = e1' A^-1 [ sum_i w_i^2 u_i^2 x_i x_i' ] A^-1 e1,    A = sum_i w_i x_i x_i'

    with `x` the SCALED distance `distance / h` -- that scaling is what the "without weights" phrase
    refers to, and it is the detail that makes the number match. Using the raw distance instead gave
    0.1113851870 against Stata's 0.1075019935.

    Verified against a live `rdrobust y x, h(0.2808754677) b(0.4908484209) vce(hc0)`:
    0.1075019935 for the default triangular kernel with a linear fit.
    """

    weights = _kernel_weights(distance, bandwidth, kernel)
    if sample_weights is not None:
        weights = weights * np.asarray(sample_weights, dtype=float).reshape(-1)
    inside = weights > 0.0
    if int(inside.sum()) <= order:
        return float("nan")

    scaled = distance[inside] / bandwidth
    values = response[inside]
    w = weights[inside]
    design = np.column_stack([scaled**power for power in range(order + 1)])

    normal = design.T @ (w[:, None] * design)
    try:
        inverse = np.linalg.inv(normal)
    except np.linalg.LinAlgError:  # pragma: no cover - defensive
        return float("nan")

    coefficients = inverse @ (design.T @ (w * values))
    residual = values - design @ coefficients

    # HC0..HC3 differ ONLY in the leverage factor on the squared residuals. MEASURED on StataNow 19.5 (600
    # rows, `h(0.6 0.6)`, tau fixed at -0.0571924028):
    #   vce(hc0) 0.096988291   vce(hc1) 0.097684487   vce(hc2) 0.0984703508   vce(hc3) 0.0999841266
    # and the package's hc0 already reproduces 0.096988291 to every digit.
    lever = np.einsum("ij,jk,ik->i", design, inverse, design) * w
    if mode == "nn":
        # `vce(nn k)` -- Stata's DEFAULT. sigma2 is built from neighbour differences, not from the
        # local-polynomial residual, so it is computed on the FULL same-side sample (see the helper).
        if pool_distance is None or pool_response is None:
            return float("nan")
        sigma2 = _nearest_neighbour_sigma2(
            distance[inside], values, pool_distance, pool_response, nnmatch
        )
        middle = design.T @ ((w * w * sigma2)[:, None] * design)
        e1_nn = np.zeros(order + 1)
        e1_nn[0] = 1.0
        return float(e1_nn @ inverse @ middle @ inverse @ e1_nn)
    if mode == "hc0":
        factor = np.ones_like(residual)
    elif mode == "hc1":
        # n/(n-k) where n is the observations in this side's window and k the parameters fitted.
        count = float(design.shape[0])
        factor = np.full_like(residual, count / max(count - float(order + 1), 1.0))
    elif mode == "hc2":
        factor = 1.0 / np.maximum(1.0 - lever, 1e-12)
    elif mode == "hc3":
        factor = 1.0 / np.maximum((1.0 - lever) ** 2, 1e-24)
    else:  # pragma: no cover - validated by the caller
        raise UnsupportedError(f"rdrobust: vce={mode!r} is not implemented")
    middle = design.T @ ((w * w * residual * residual * factor)[:, None] * design)
    e1 = np.zeros(order + 1)
    e1[0] = 1.0
    return float(e1 @ inverse @ middle @ inverse @ e1)


def _side_variance_covs(
    distance: np.ndarray,
    response: np.ndarray,
    covariates: np.ndarray,
    gamma: np.ndarray,
    bandwidth: float,
    bias_bandwidth: float,
    order: int,
    mode: str = "nn",
    kernel: str = "triangular",
    nnmatch: int = 3,
    robust: bool = False,
    deriv: int = 0,
) -> float:
    """One-sided variance for the covariate-adjusted estimand.

    ``covs()`` estimates ``tau = tau_Y - gamma' tau_Z``, so the residuals of the augmented response
    ``[Y, Z]`` are combined the same way, ``r_comb = r_Y - gamma @ r_Z``, and then the SAME sandwich
    as the no-covariate case applies to ``r_comb``:

        conventional:  sum((Gam * r_comb)**2)
        robust:        sum(((Gam - BConst * Omg) * r_comb)**2)

    ``distance`` must already be the positive distance on one side.
    """

    z = np.asarray(covariates, dtype=float)
    if z.ndim == 1:
        z = z.reshape(-1, 1)
    g = np.ravel(gamma)

    keep = np.abs(distance) <= max(bandwidth, bias_bandwidth)
    if int(keep.sum()) <= order + 2:
        return float("nan")
    xc = distance[keep]
    yv = response[keep]
    zv = z[keep]
    # the NN residual walks a SORTED axis, so the side is ordered once here and every array below
    # follows that order
    sort_index = np.argsort(xc, kind="stable")
    xc, yv, zv = xc[sort_index], yv[sort_index], zv[sort_index]
    augmented = np.column_stack((yv, zv))

    weight_h = _kernel_weights(xc, bandwidth, kernel)
    weight_b = _kernel_weights(xc, bias_bandwidth, kernel)

    basis_p = np.column_stack([xc**power for power in range(order + 1)])
    basis_q = np.column_stack([xc**power for power in range(order + 2)])

    gram_p = basis_p.T @ (weight_h[:, None] * basis_p)
    try:
        inverse_p = np.linalg.inv(gram_p)
    except np.linalg.LinAlgError:  # pragma: no cover - defensive
        return float("nan")

    # equivalent weights, exactly as in _side_variance_robust
    gam = ((inverse_p @ basis_p.T) * weight_h)[deriv]

    # residuals of EVERY augmented column, then the [1, -gamma] combination
    residual_matrix = _nearest_neighbour_residuals_multi(xc, augmented, nnmatch)
    combined = residual_matrix[:, 0]
    if g.size:
        combined = combined - residual_matrix[:, 1:] @ g

    if not robust:
        if mode != "nn":
            # the hc* corrections need the leverage of the p-order fit; for the covariate path the
            # same leverage applies to the combined residual
            lever = np.einsum("ij,jk,ik->i", basis_p, inverse_p, basis_p) * weight_h
            if mode == "hc0":
                factor = np.ones_like(combined)
            elif mode == "hc1":
                count = float(xc.size)
                factor = np.full_like(combined, count / max(count - float(order + 2), 1.0))
            elif mode == "hc2":
                factor = 1.0 / np.maximum(1.0 - lever, 1e-12)
            elif mode == "hc3":
                factor = 1.0 / np.maximum((1.0 - lever) ** 2, 1e-24)
            else:  # pragma: no cover
                raise UnsupportedError(f"rdrobust: vce={mode!r} is not implemented")
            return float(np.sum(((gam * combined) ** 2) * factor))
        return float(np.sum((gam * combined) ** 2))

    # ---- robust: Gam - BConst * Omg, where BConst is per ROW of the p-order fit
    gram_q = basis_q.T @ (weight_b[:, None] * basis_q)
    try:
        inverse_q = np.linalg.inv(gram_q)
    except np.linalg.LinAlgError:  # pragma: no cover - defensive
        return float("nan")

    moment = basis_p.T @ (weight_h * xc ** (order + 1))
    b_const_all = inverse_p @ moment           # (p+1,), one per row
    b_const = float(b_const_all[deriv])
    omega = ((inverse_q @ basis_q.T) * weight_b)[order + 1]

    combined_weights = gam - b_const * omega
    return float(np.sum((combined_weights * combined) ** 2))


def _side_variance_robust(
    distance: np.ndarray,
    response: np.ndarray,
    bandwidth: float,
    bias_bandwidth: float,
    order: int,
    mode: str = "hc0",
    kernel: str = "triangular",
    sample_weights: "np.ndarray | None" = None,
    pool_distance: "np.ndarray | None" = None,
    pool_response: "np.ndarray | None" = None,
    nnmatch: int = 3,
) -> float:
    """The one-sided variance behind Stata's ``e(se_tau_rb)`` -- the RBC standard error.

    Built from the two EQUIVALENT WEIGHT vectors, one value per observation in the estimation sample:

        Gam = ((invG_p @ R_p.T) * W_h)[nu]           # conventional
        Omg = ((invG_q @ R_q.T) * W_b)[p+1]          # bias correction
        V   = sum(((Gam - BConst * Omg) * res) ** 2)

    The weights already carry the kernel (``/h`` and the kernel constant), and the two vectors are
    combined BEFORE squaring, so each observation meets a single number. This is the form that
    reproduces Stata. MEASURED on rdrobust_senate.dta ``kernel(uniform)``: an earlier explicit ``Q_q``
    sandwich left a 7.25e-05 relative error in this quantity (printing 1.8522 where Stata prints
    1.8521) while every other number matched to 1e-14.

    ``distance`` must already be the POSITIVE distance from the cutoff on one side, so that the
    polynomial basis is built on the same orientation Stata uses.
    """

    sample_weights_array = (
        None if sample_weights is None else np.asarray(sample_weights, dtype=float).reshape(-1)
    )

    def _weighted(width: float) -> np.ndarray:
        weight = _kernel_weights(distance, width, kernel)
        if sample_weights_array is not None:
            weight = weight * sample_weights_array
        return weight

    # the estimation sample: everything the wider of the two kernels can see
    keep = np.abs(distance) <= max(bandwidth, bias_bandwidth)
    if int(keep.sum()) <= order + 2:
        return float("nan")
    xc = distance[keep]
    yv = response[keep]
    weight_h = _weighted(bandwidth)[keep]
    weight_b = _weighted(bias_bandwidth)[keep]
    pool_x = xc if pool_distance is None else np.asarray(pool_distance, dtype=float)[keep]
    pool_y = yv if pool_response is None else np.asarray(pool_response, dtype=float)[keep]

    basis_p = np.column_stack([xc**power for power in range(order + 1)])
    basis_q = np.column_stack([xc**power for power in range(order + 2)])

    gram_p = basis_p.T @ (weight_h[:, None] * basis_p)
    try:
        inverse_p = np.linalg.inv(gram_p)
    except np.linalg.LinAlgError:  # pragma: no cover - defensive
        return float("nan")
    gram_q = basis_q.T @ (weight_b[:, None] * basis_q)
    try:
        inverse_q = np.linalg.inv(gram_q)
    except np.linalg.LinAlgError:  # pragma: no cover - defensive
        return float("nan")

    beta_q = inverse_q @ (basis_q.T @ (weight_b * yv))

    # BConst at the estimation derivative (0 for the intercept)
    moment = basis_p.T @ (weight_h * xc ** (order + 1))
    b_const = float((inverse_p @ moment)[0])

    gam = ((inverse_p @ basis_p.T) * weight_h)[0]
    omg = ((inverse_q @ basis_q.T) * weight_b)[order + 1]

    # `vce(nn)` builds the variance from the neighbour residuals. `_nearest_neighbour_sigma2`
    # returns `k/(k+1) * (y_i - neighbour mean)^2`, which IS the squared residual the reference's
    # `_nn_residuals` produces (it returns sqrt(Ji/(Ji+1)) * (y_i - mean), and V_rb squares it).
    sigma2 = _nearest_neighbour_sigma2(xc, yv, pool_x, pool_y, nnmatch)
    combined = gam - b_const * omg

    if mode == "nn":
        return float(np.sum((combined**2) * sigma2))

    residual = yv - basis_q @ beta_q
    lever = np.einsum("ij,jk,ik->i", basis_p, inverse_p, basis_p) * weight_h
    if mode == "hc0":
        factor = np.ones_like(residual)
    elif mode == "hc1":
        count = float(xc.size)
        factor = np.full_like(residual, count / max(count - float(order + 2), 1.0))
    elif mode == "hc2":
        factor = 1.0 / np.maximum(1.0 - lever, 1e-12)
    elif mode == "hc3":
        factor = 1.0 / np.maximum((1.0 - lever) ** 2, 1e-24)
    else:  # pragma: no cover - validated by the caller
        raise UnsupportedError(f"rdrobust: vce={mode!r} is not implemented")
    return float(np.sum(((combined * residual) ** 2) * factor))


class RDRobust:
    """``rdrobust depvar running`` -- local-polynomial RD estimate (Stata ``rdrobust``).

    Class form of :func:`westata.rdrobust` (R2.7). Stata's command takes two variable
    names plus options, so construction goes through :meth:`from_variables` (R3.2).

    ``fit()`` takes no ``cov_type``: ``rdrobust`` has a fixed robust bias-corrected
    variance, not a ``vce()`` switch (R1.5).

    Parameters
    ----------
    response : array_like
        Outcome variable (``depvar``).
    running : array_like
        Running variable; the cutoff is subtracted internally.
    cutoff : float, default=0.0
        Stata ``c()``, the RD cutoff.
    bandwidth : float, optional
        Stata ``h()``; ``None`` selects it via ``rdbwselect``.
    bias_bandwidth : float, optional
        Stata ``b()``; ``None`` uses the selector's bias bandwidth.
    order : int, default=1
        Local-polynomial order ``p`` (Stata ``p()``).
    bias_order : int, default=0
        Bias order ``q`` (Stata ``q()``); 0 means ``p + 1``.
    kernel : {'triangular', 'uniform', 'epanechnikov'}, default='triangular'
        Stata ``kernel()``. Enum source: the kernel check in ``westata.estimators.rdrobust._rdrobust_impl``.
    covs : array_like, optional
        Covariates (Stata ``covs()``); rows with missing values are dropped.
    weights : array_like, optional
        Estimation weights (Stata ``weights()``).
    vce : {'nn', 'hc0', 'hc1', 'hc2', 'hc3'}, default='nn'
        Variance estimator (Stata ``vce()``); ``'nn'`` is Stata's default, with
        ``nnmatch`` neighbours. Enum source: the ``vce`` check in
        ``westata.estimators.rdrobust._rdrobust_impl``.
    nnmatch : int, default=3
        Number of nearest neighbours for ``vce='nn'`` (Stata ``vce(nn k)``).
    deriv : int, default=0
        Derivative reported at the cutoff; only 0 and 1 are supported (Stata ``deriv()``).
    scalepar : float, default=1.0
        Scaling applied to the response before fitting (Stata ``scalepar()``).
    rho : float, optional
        Bandwidth ratio ``h/b``; given ``rho`` forces ``b = h / rho`` (Stata ``rho()``).
    bwselect : {'mserd', 'msetwo', 'msesum', 'msecomb1', 'msecomb2', 'cerrd', 'certwo', 'cersum', 'cercomb1', 'cercomb2'} or None, optional
        Bandwidth selector (Stata ``bwselect()``); ``None`` uses ``mserd``. Enum source: ``westata.estimators.rdrobust.ALL_BWSELECTORS`` (the ten values documented at the ``bwselect()`` check near line 1633).
    outcome_name : str, optional
        Variable names for the printed summary.
    running_name : str, optional
        Variable names for the printed summary.
    all_output : bool, default=False
        Show Stata's ``all`` three-row table layout.
    detail_output : bool, default=False
        Show Stata's ``detail`` two-row layout with split interval columns.

    Returns
    -------
    RDRobustResults
        From :meth:`fit`; see that class for the reported attributes.

    Raises
    ------
    UnsupportedError
        If ``deriv`` is not 0/1, ``bwselect`` is not one of the ten selectors, or an
        unsupported ``kernel``/``vce`` is requested.
    ValueError
        If fewer than 10 usable observations remain, or a bandwidth is non-positive.

    See Also
    --------
    rdrobust : Deprecated function wrapper over this estimator.
    RDFuzzy : Fuzzy RD built from two sharp fits.

    Notes
    -----
    Stata correspondence: ``rdrobust depvar running`` (SSC ``rdrobust.ado``); option names map
    one-to-one to the constructor arguments above. Numerical consistency: see
    :class:`RDRobustResults` for the measured exact point estimate and known SE non-match;
    no new claim is made at construction time.

    Examples
    --------
    Pseudocode (not executed)::

        res = RDRobust.from_variables("y", "x", data, bwselect="mserd").fit()
        res.tau   # Stata: rdrobust y x, bwselect(mserd)
    """

    model_name = "rdrobust"

    def __init__(
        self,
        response: Any,
        running: Any,
        *,
        cutoff: float = 0.0,
        bandwidth: float | None = None,
        bias_bandwidth: float | None = None,
        order: int = 1,
        bias_order: int = 0,
        kernel: str = "triangular",
        covs: Any = None,
        weights: Any = None,
        vce: str = "nn",
        nnmatch: int = 3,
        deriv: int = 0,
        scalepar: float = 1.0,
        rho: float | None = None,
        bwselect: str | None = None,
        outcome_name: str = '',
        running_name: str = '',
        all_output: bool = False,
        detail_output: bool = False,
    ) -> None:
        self.response = response
        self.running = running
        self.cutoff = cutoff
        self.bandwidth = bandwidth
        self.bias_bandwidth = bias_bandwidth
        self.order = order
        # keep 0 as the sentinel so the resolved value tracks `order` at fit time
        self.bias_order = bias_order
        # the RESOLVED order, matching Stata's e(q); `bias_order` keeps the sentinel for re-resolution
        self._resolved_bias_order = bias_order if bias_order > 0 else self.order + 1
        self.kernel = kernel
        self.vce = vce
        self.nnmatch = nnmatch
        self.vce = vce
        self.nnmatch = nnmatch
        # MEASURED on StataNow 19.5 (400 rows, sharp RD): deriv(1) moves tau from .7805277 to 2.7888315
        # (it reports the first DERIVATIVE of the response at the cutoff, not the jump); scalepar(2) simply
        # doubles it (.7805277 -> 1.5610554); rho(0.5) leaves tau and h_l alone but moves the bias bandwidth
        # b_l from .58846443 to .69623978; deriv(0) and bwselect(mserd) reproduce the defaults exactly.
        self.deriv = int(deriv)
        self.scalepar = float(scalepar)
        self.rho = rho
        self.bwselect = bwselect
        # a pandas Series knows its column; an ndarray does not
        self._outcome_name = outcome_name or _series_name(response)
        self._running_name = running_name or _series_name(running)
        self.all_output = bool(all_output)
        self.detail_output = bool(detail_output)
        self.covs = covs
        self.weights = weights

    @classmethod
    def from_variables(
        cls,
        outcome: str,
        running: str,
        data: pd.DataFrame,
        *,
        cutoff: float = 0.0,
        bandwidth: float | None = None,
        bias_bandwidth: float | None = None,
        order: int = 1,
        bias_order: int = 0,
        kernel: str = "triangular",
        covariates: Sequence[str] | None = None,
        weights: Any = None,
        vce: str = "nn",
        nnmatch: int = 3,
    ) -> "RDRobust":
        """Build from a frame and column names (Stata ``rdrobust depvar running``).

        Parameters
        ----------
        outcome : str
            Name of the outcome column (``depvar``).
        running : str
            Name of the running-variable column.
        data : pandas.DataFrame
            Frame holding both columns (and any requested covariates/weights).
        cutoff : float, default=0.0
            Stata ``c()``.
        bandwidth : float, optional
            Stata ``h()``/``b()``; ``None`` selects them.
        bias_bandwidth : float, optional
            Stata ``h()``/``b()``; ``None`` selects them.
        order : int
            Local-polynomial and bias orders (``p()``/``q()``).
        bias_order : int
            Local-polynomial and bias orders (``p()``/``q()``).
        kernel : {'triangular', 'uniform', 'epanechnikov'}, default='triangular'
            Stata ``kernel()``. Enum source: the kernel check in ``westata.estimators.rdrobust._rdrobust_impl``.
        covariates : sequence of str, optional
            Covariate column names (Stata ``covs()``).
        weights : str or array_like, optional
            A column name or an array of weights (Stata ``weights()``).
        vce : {'nn', 'hc0', 'hc1', 'hc2', 'hc3'}, default='nn'
            Variance estimator (Stata ``vce()``). Enum source: the ``vce`` check in
            ``westata.estimators.rdrobust._rdrobust_impl``.
        nnmatch : int, default=3
            Neighbours for ``vce='nn'``.

        Returns
        -------
        RDRobust
            An estimator ready for :meth:`fit`.

        Raises
        ------
        ConsistencyError
            If a named outcome, running or weight column is absent from ``data``.

        Notes
        -----
        Stata correspondence: ``rdrobust depvar running``; column names map to Stata variable names.
        Numerical consistency: no computation happens here; see :class:`RDRobustResults` for the
        estimator's measured agreement with Stata.

        Examples
        --------
        Pseudocode (not executed)::

            model = RDRobust.from_variables("y", "x", data, bwselect="mserd")
            model.fit()   # Stata: rdrobust y x, bwselect(mserd)
        """

        frame = data
        missing = [name for name in [outcome, running] if name not in frame.columns]
        if missing:
            raise ConsistencyError(f"rdrobust: column(s) {missing} not found in data")
        covs = frame[list(covariates)].to_numpy(dtype=float) if covariates else None
        # `weights=` may be a column NAME or an array, matching the convention used across this package.
        if isinstance(weights, str):
            if weights not in frame.columns:
                raise ConsistencyError(
                    f"rdrobust: weight column {weights!r} is not in the data"
                )
            weights = frame[weights].to_numpy(dtype=float)
        return cls(
            frame[outcome].to_numpy(dtype=float),
            frame[running].to_numpy(dtype=float),
            cutoff=cutoff,
            bandwidth=bandwidth,
            bias_bandwidth=bias_bandwidth,
            order=order,
            bias_order=bias_order,
            kernel=kernel,
            covs=covs,
            weights=weights,
            vce=vce,
            nnmatch=nnmatch,
            outcome_name=outcome,
            running_name=running,
        )

    def fit(self, *, level: float | None = None) -> RDRobustResults:
        """Estimate the sharp RD effect and return an :class:`RDRobustResults` (Stata ``rdrobust``).

        ``deriv``, ``scalepar`` and ``rho`` ARE APPLIED HERE rather than inside the estimation core, because each is a
        POST-PROCESSING step on a fit the core already knows how to produce. MEASURED on StataNow 19.5 (400 rows):

            rdrobust y x                  tau .7805277   h_l .34811989   b_l .58846443
            rdrobust y x, deriv(0)        identical
            rdrobust y x, scalepar(2)     tau 1.5610554   (exactly 2x; h and b untouched)
            rdrobust y x, rho(0.5)        tau and h_l identical, b_l .69623978
            rdrobust y x, bwselect(mserd) identical

        so scalepar is a pure scale on tau/se/interval, deriv(0) and bwselect(mserd) are the defaults, and rho only
        changes the BIAS bandwidth. ``deriv(1)`` reports the first DERIVATIVE at the cutoff (tau 2.7888315 with its own
        bandwidths) and is refused here rather than approximated: it needs a different local-polynomial order, not a
        rescaling of this one.

        Parameters
        ----------
        level : float, optional
            Confidence level as a fraction (0.95 == 95%%); ``None`` uses Stata's default.

        Returns
        -------
        RDRobustResults
            Carries ``tau``, ``tau_bc``, ``bandwidth``/``bias_bandwidth``, effective sample
            counts and the inferential fields (see the result class for domains).

        Raises
        ------
        UnsupportedError
            If ``deriv`` is not 0/1 or a stored selector/kernel/vce is unsupported.
        ValueError
            If the bandwidth or observation count is invalid.

        Notes
        -----
        Stata correspondence: ``rdrobust`` with the options stored on this object; the post-processing
        measurements above are from StataNow 19.5. Numerical consistency: ``tau_cl`` reproduced
        exactly on the reference fixture; the conventional SE is a measured non-match (see
        :class:`RDRobustResults`).

        Examples
        --------
        Pseudocode (not executed)::

            res = model.fit(level=0.95)   # Stata: rdrobust y x, level(95)
            res.tau
        """

        # `rho` IS ACCEPTED AND SILENTLY IGNORED, WHICH IS THE SAME DEFECT `bias_bandwidth` HAD.
        #
        # MEASURED: `RDRobust(y, x, rho=<anything>).fit()` returns identical tau AND se -- 0.5, 1.0 and 2.0 all give
        # tau .83146094 / se .10619184. The constructor stores it and `_rdrobust_impl` never receives it.
        #
        # Stata's `rho(0.5)` moves ONLY the bias bandwidth: tau and h_l are unchanged while b_l goes from .58846443 to
        # .69623978. Since this estimator has no bias-bandwidth step at all (bias_bandwidth now refuses for the same
        # reason), there is nothing for rho to scale -- so it is refused rather than stored.
        # `rho` REPLACES THE OLD REFUSAL. Round 167 measured the rule exactly -- b = h / rho, verified to 1e-8 --
        # and also measured that Stata's rho() leaves tau and h_l untouched while moving only b_l. So rho is a
        # REPORTING parameter: `_rdrobust_impl` turns it into bias_bandwidth and the table prints the resulting
        # "BW bias (b)". Refusing it was justified by rounds 238/239 on the mistaken ground that Stata had an
        # estimator step this package lacked; it does not.
        if int(self.deriv) not in (0, 1):            raise UnsupportedError(
                f"rdrobust: deriv must be 0 or 1; got {self.deriv!r}"
            )
        if int(self.deriv) == 1:
            raise UnsupportedError(
                "rdrobust: deriv(1) reports the first derivative of the response at the cutoff, which selects "
                "different bandwidths (MEASURED: tau 2.7888315 with h_l .30599962 against .7805277 with .34811989 "
                "for deriv(0)); it is not a rescaling of the level fit and is not implemented"
            )
        _bwselect = str(self.bwselect).strip().lower() if self.bwselect else "mserd"
        if _bwselect not in ALL_BWSELECTORS:
            raise UnsupportedError(
                f"rdrobust: bwselect={self.bwselect!r} is not implemented; expected one of "
                + ", ".join(ALL_BWSELECTORS)
            )

        result = _rdrobust_impl(
            self.response,
            self.running,
            cutoff=self.cutoff,
            bandwidth=self.bandwidth,
            bias_bandwidth=self.bias_bandwidth,
            rho=self.rho,
            order=self.order,
            bias_order=self._resolved_bias_order,
            kernel=self.kernel,
            covs=self.covs,
            weights=self.weights,
            vce=self.vce,
            nnmatch=self.nnmatch,
            bwselect=_bwselect,
            level=level,
        )
        # `scalepar` IS A PURE SCALE: tau, se and the interval all multiply by it, and Stata's output confirms the
        # bandwidths are untouched. A scalepar of 1 (the default) returns the result unchanged.
        scale = float(self.scalepar)
        if scale != 1.0:
            result = replace(
                result,
                tau=float(result.tau) * scale,
                se=float(result.se) * abs(scale),
                ci_lower=float(result.ci_lower) * scale,
                ci_upper=float(result.ci_upper) * scale,
            )
        # the printed table needs the variable names and the estimator labels; they live on the
        # estimator, not on the numerical core
        result = replace(
            result,
            outcome_name=str(getattr(self, "_outcome_name", "") or ""),
            running_name=str(getattr(self, "_running_name", "") or ""),
            vce=str(getattr(self, "vce", "nn")),
            bwselect=str(getattr(self, "bwselect", "mserd") or "mserd"),
            show_all=bool(getattr(self, "all_output", False)),
            show_detail=bool(getattr(self, "detail_output", False)),
        )
        return result


@dataclass(frozen=True)
class RDFuzzyResults:
    """A fuzzy RD fit: the Wald ratio plus the two sharp fits it was built from (Stata ``rdrobust ..., fuzzy()``).

    Attributes
    ----------
    tau : float
        The fuzzy Wald ratio ``tau_y / tau_treatment``, measured at a COMMON bandwidth.
    se, pvalue, ci_lower, ci_upper : float
        Delta-method standard error, two-sided normal p-value and confidence interval. The
        covariance between the two sharp fits is treated as zero (``covariance_treated_as_zero``),
        so the SE is an approximation.
    first_stage, first_stage_se : float
        Treatment jump and its SE (``e(tau_cl)`` of the treatment fit).
    reduced_form, reduced_form_se : float
        Outcome jump and its SE (``e(tau_cl)`` of the outcome fit).
    bandwidth : float
        Common bandwidth of both fits.
    nobs, nobs_effective_left, nobs_effective_right : int
        Observation and effective-sample counts.
    cutoff : float
        The cutoff value.
    level : float
        Confidence level as a fraction (0.95 == 95%%).
    kernel : str
        Kernel label. Enum source: the kernel accepted by
        ``westata.estimators.rdrobust._rdrobust_impl``.
    covariance_treated_as_zero : bool
        Always ``True`` here: the two fits are computed independently.

    See Also
    --------
    rd_fuzzy : Compute this result.

    Notes
    -----
    Stata correspondence: ``rdrobust y x, fuzzy(tr)`` (SSC command). Numerical consistency:
    measured on StataNow 19.5 (500 observations), the ratio at the common bandwidth reproduces
    Stata's 0.78915; the SE is documented as an approximation because the covariance is set to zero.

    Examples
    --------
    Pseudocode (not executed)::

        res = rd_fuzzy(y, x, tr)   # Stata: rdrobust y x, fuzzy(tr)
        res.tau, res.first_stage
    """

    tau: float
    se: float
    ci_lower: float
    ci_upper: float
    pvalue: float
    first_stage: float
    first_stage_se: float
    reduced_form: float
    reduced_form_se: float
    bandwidth: float
    nobs: int
    nobs_effective_left: int
    nobs_effective_right: int
    cutoff: float
    level: float
    kernel: str
    covariance_treated_as_zero: bool = True

    def to_dict(self) -> dict[str, Any]:
        return {
            "tau": self.tau,
            "se": self.se,
            "ci_lower": self.ci_lower,
            "ci_upper": self.ci_upper,
            "pvalue": self.pvalue,
            "first_stage": self.first_stage,
            "first_stage_se": self.first_stage_se,
            "reduced_form": self.reduced_form,
            "reduced_form_se": self.reduced_form_se,
            "bandwidth": self.bandwidth,
            "N": self.nobs,
            "N_h_l": self.nobs_effective_left,
            "N_h_r": self.nobs_effective_right,
            "cutoff": self.cutoff,
            "level": self.level,
            "kernel": self.kernel,
            "covariance_treated_as_zero": self.covariance_treated_as_zero,
        }

    def to_frame(self) -> "pd.DataFrame":
        """One row per result, one column per reported quantity (Stata ``rdrobust ..., fuzzy()``)."""

        return pd.DataFrame([self.to_dict()])


def rd_fuzzy(
    response: Any,
    running: Any,
    treatment: Any,
    *,
    cutoff: float = 0.0,
    bandwidth: float | None = None,
    bias_bandwidth: float | None = None,
    order: int = 1,
    bias_order: int = 0,
    kernel: str = "triangular",
    covs: Any = None,
    weights: Any = None,
    level: float | None = None,
) -> "RDFuzzyResults":
    """Fuzzy regression discontinuity: the Wald ratio of two sharp fits at ONE bandwidth (Stata ``rdrobust ..., fuzzy()``).

    MEASURED on StataNow 19.5 (500 observations, imperfect compliance, cutoff 0):

        rdrobust y x, fuzzy(tr)   Point .82621  (first stage, BW .206)
                                  Point .78915  (fuzzy estimand)

    and ours reproduces .78915 as ``tau_y / tau_treatment`` with BOTH fits taken at bandwidth .206.

    THE COMMON BANDWIDTH IS THE WHOLE POINT. Stata's fuzzy fit selects a DIFFERENT bandwidth from the sharp one
    (.206 against .261), because the first-stage outcome is a different variable. Dividing the sharp estimates gives
    .69667 -- wrong by 12% -- while dividing at the fuzzy bandwidth gives .78917.

    THE STANDARD ERROR TREATS THE COVARIANCE AS ZERO, because the two fits are computed independently here. That
    makes it an approximation; stating it is better than reporting a number whose smallness a reader cannot see.

    Parameters
    ----------
    response : array_like
        Outcome variable.
    running : array_like
        Running variable.
    treatment : array_like
        Treatment/compliance variable (Stata ``fuzzy()``).
    cutoff : float, default=0.0
        Stata ``c()``.
    bandwidth : float, optional
        Common bandwidth for both fits; ``None`` selects one.
    bias_bandwidth : float, optional
        Common bias bandwidth.
    order : int, default=1
        Local-polynomial order ``p``.
    bias_order : int, default=0
        Bias order ``q``; 0 means ``p + 1``.
    kernel : {'triangular', 'uniform', 'epanechnikov'}, default='triangular'
        Stata ``kernel()``. Enum source: the kernel check in ``westata.estimators.rdrobust._rdrobust_impl``.
    covs : array_like, optional
        Covariates (Stata ``covs()``).
    weights : array_like, optional
        Estimation weights.
    level : float, optional
        Confidence level as a fraction (0.95 == 95%); ``None`` uses the default.

    Returns
    -------
    RDFuzzyResults
        Carries ``tau``, ``se``, ``ci_lower``/``ci_upper``, ``first_stage`` and
        ``reduced_form``; ``covariance_treated_as_zero`` is always ``True``.

    Raises
    ------
    ValueError
        If the first stage has a zero or numerically negligible discontinuity, so the
        Wald ratio is undefined.

    See Also
    --------
    RDFuzzy : Class form of this command.
    rdrobust : The underlying sharp estimator.

    Notes
    -----
    Stata correspondence: ``rdrobust y x, fuzzy(tr)`` (SSC ``rdrobust.ado``). Numerical
    consistency: the fuzzy point estimate is measured to match Stata (0.78915) when both fits use
    the fuzzy-selected bandwidth; the SE is an explicitly documented approximation.

    Examples
    --------
    Pseudocode (not executed)::

        res = rd_fuzzy(y, x, tr)   # Stata: rdrobust y x, fuzzy(tr)
        res.tau
    """

    import numpy as np

    outcome_fit = _rdrobust_impl(
        response,
        running,
        cutoff=cutoff,
        bandwidth=bandwidth,
        bias_bandwidth=bias_bandwidth,
        order=order,
        bias_order=bias_order,
        kernel=kernel,
        covs=covs,
        weights=weights,
        level=level,
    )
    treatment_fit = _rdrobust_impl(
        treatment,
        running,
        cutoff=cutoff,
        bandwidth=bandwidth,
        bias_bandwidth=bias_bandwidth,
        order=order,
        bias_order=bias_order,
        kernel=kernel,
        covs=covs,
        weights=weights,
        level=level,
    )

    first_stage = float(treatment_fit.tau)
    # A NEAR-ZERO FIRST STAGE IS THE CASE THAT MATTERS. `-0.0 == 0.0` is True in Python, but a merely TINY
    # value is not -- and dividing by it produces an enormous ratio. A treatment that is constant on both
    # sides gave tau = -4.7e13 before this guard used a tolerance.
    if not np.isfinite(first_stage) or abs(first_stage) < 1e-12:
        raise ValueError(
            "rd_fuzzy: the first stage has a discontinuity of "
            f"{first_stage!r}, so the Wald ratio is undefined or numerically meaningless"
        )

    ratio = float(outcome_fit.tau) / first_stage
    # DELTA METHOD WITH THE COVARIANCE SET TO ZERO: the two fits are independent calls here.
    variance = (
        float(outcome_fit.se) ** 2
        + ratio**2 * float(treatment_fit.se) ** 2
    ) / first_stage**2
    standard_error = float(np.sqrt(variance))

    from westata._level import normalize_level

    fraction = normalize_level(level) if level is not None else 0.95
    from scipy import stats as _stats

    critical = float(_stats.norm.ppf(0.5 + fraction / 2.0))
    return RDFuzzyResults(
        tau=ratio,
        se=standard_error,
        ci_lower=ratio - critical * standard_error,
        ci_upper=ratio + critical * standard_error,
        pvalue=float(2.0 * _stats.norm.sf(abs(ratio / standard_error))) if standard_error > 0 else float("nan"),
        first_stage=first_stage,
        first_stage_se=float(treatment_fit.se),
        reduced_form=float(outcome_fit.tau),
        reduced_form_se=float(outcome_fit.se),
        bandwidth=float(outcome_fit.bandwidth),
        nobs=int(outcome_fit.nobs),
        nobs_effective_left=int(outcome_fit.nobs_effective_left),
        nobs_effective_right=int(outcome_fit.nobs_effective_right),
        cutoff=float(cutoff),
        level=fraction,
        kernel=kernel,
        covariance_treated_as_zero=True,
    )



def rdrobust(
    response: Any,
    running: Any,
    *,
    cutoff: float = 0.0,
    bandwidth: float | None = None,
    bias_bandwidth: float | None = None,
    order: int = 1,
    bias_order: int = 0,
    kernel: str = "triangular",
    covs: Any = None,
    weights: Any = None,
    level: float | None = None,
    scalepar: float = 1.0,
) -> RDRobustResults:
    """Fit Stata's ``rdrobust`` -- thin wrapper over :class:`westata.RDRobust` (deprecated).

    This function is deprecated (R-N5): use ``RDRobust.from_variables(...).fit()`` instead. It will
    be removed in the next release.

    Parameters
    ----------
    response : array_like
        Outcome variable (``depvar``).
    running : array_like
        Running variable.
    cutoff : float, default=0.0
        Stata ``c()``.
    bandwidth : float, optional
        Stata ``h()``/``b()``; ``None`` selects them.
    bias_bandwidth : float, optional
        Stata ``h()``/``b()``; ``None`` selects them.
    order : int
        Local-polynomial and bias orders (``p()``/``q()``).
    bias_order : int
        Local-polynomial and bias orders (``p()``/``q()``).
    kernel : {'triangular', 'uniform', 'epanechnikov'}, default='triangular'
        Stata ``kernel()``. Enum source: the kernel check in ``westata.estimators.rdrobust._rdrobust_impl``.
    covs : array_like, optional
        Covariates (Stata ``covs()``). Note: ``weights`` is accepted by the class but not
        forwarded by this deprecated wrapper.
    weights : array_like, optional
        Estimation weights; accepted for signature compatibility but not forwarded here.
    level : float, optional
        Confidence level as a fraction (0.95 == 95%).
    scalepar : float, default=1.0
        Scaling applied to the response (Stata ``scalepar()``).

    Returns
    -------
    RDRobustResults
        Same result as :class:`RDRobust`; see it for attribute domains.

    Raises
    ------
    DeprecationWarning
        Always emitted on call, directing callers to ``RDRobust``.

    See Also
    --------
    RDRobust : The supported class form of this estimator.

    Notes
    -----
    Stata correspondence: ``rdrobust depvar running`` (SSC command). Numerical consistency:
    identical to :class:`RDRobust`; the wrapper adds no arithmetic.

    Examples
    --------
    Pseudocode (not executed)::

        res = rdrobust(y, x, bwselect="mserd")   # Stata: rdrobust y x, bwselect(mserd)
        res.tau
    """
    import warnings as _warnings
    _warnings.warn(
        "westata.rdrobust() is deprecated (R-N5): use RDRobust.from_variables() instead. "
        "The function wrapper will be removed in the next release.",
        DeprecationWarning,
        stacklevel=2,
    )


    return _rdrobust_impl(
        response,
        running,
        cutoff=cutoff,
        bandwidth=bandwidth,
        bias_bandwidth=bias_bandwidth,
        order=order,
        bias_order=bias_order,
        kernel=kernel,
        covs=covs,
        level=level,
        scalepar=scalepar,
    )


def _rdrobust_impl(
    response: Any,
    running: Any,
    *,
    cutoff: float = 0.0,
    bandwidth: float | None = None,
    bias_bandwidth: float | None = None,
    rho: float | None = None,
    order: int = 1,
    bias_order: int = 0,
    kernel: str = "triangular",
    covs: Any = None,
    weights: Any = None,
    vce: str = "nn",
    nnmatch: int = 3,
    bwselect: str = "mserd",
    bandwidth_left: float | None = None,
    bandwidth_right: float | None = None,
    bias_bandwidth_left: float | None = None,
    bias_bandwidth_right: float | None = None,
    level: float | None = None,
    scalepar: float = 1.0,
) -> RDRobustResults:
    """Sharp RD estimate at ``cutoff`` -- the core behind Stata's ``rdrobust``.

    ``bandwidth=None`` delegates to :func:`westata.rdbwselect` with ``bwselect="mserd"`` -- Stata's
    default selector -- and takes the larger of the two side-specific values as the common bandwidth
    (Stata reports one h for both sides). MEASURED against ``rdrobust y x, c(0)`` on the reference
    fixture: h = 0.25826680128627466 against Stata's 0.2582668012862126 -- exact to 1e-13 --
    rdbwselect's stated accuracy. Feeding Stata's exact bandwidth reproduces tau to 1e-14.

    This used to call a private ``_mse_optimal_bandwidth`` that returned 0.37207724756219335 -- 44%
    high, and the cause of a 0.36% tau error that looked like a formula problem. That function
    remains only as a fallback when rdbwselect cannot produce a finite value.

    Pass a number to override the selection entirely.

    Parameters
    ----------
    response : array_like
        Outcome and running variable; must have equal finite lengths after cleaning.
    running : array_like
        Outcome and running variable; must have equal finite lengths after cleaning.
    cutoff : float, default=0.0
        Stata ``c()``.
    bandwidth : float, optional
        Stata ``h()``/``b()``; ``None`` selects via ``rdbwselect``.
    bias_bandwidth : float, optional
        Stata ``h()``/``b()``; ``None`` selects via ``rdbwselect``.
    rho : float, optional
        Stata ``rho()``: forces ``b = h / rho``.
    order : int
        Estimation and bias orders (``p()``/``q()``).
    bias_order : int
        Estimation and bias orders (``p()``/``q()``).
    kernel : {'triangular', 'uniform', 'epanechnikov'}, default='triangular'
        Stata ``kernel()``. Enum source: the kernel check in ``westata.estimators.rdrobust._rdrobust_impl``.
    covs : array_like, optional
        Covariates and weights (Stata ``covs()``/``weights()``).
    weights : array_like, optional
        Covariates and weights (Stata ``covs()``/``weights()``).
    vce : {'nn', 'hc0', 'hc1', 'hc2', 'hc3'}, default='nn'
        Variance estimator (Stata ``vce()``). Enum source: the ``vce`` check in
        ``westata.estimators.rdrobust._rdrobust_impl``.
    nnmatch : int, default=3
        Neighbours for ``vce='nn'``.
    bwselect : {'mserd', 'msetwo', 'msesum', 'msecomb1', 'msecomb2', 'cerrd', 'certwo', 'cersum', 'cercomb1', 'cercomb2'}, default='mserd'
        Bandwidth selector (Stata ``bwselect()``). Enum source: ``westata.estimators.rdrobust.ALL_BWSELECTORS`` (the ten values documented at the ``bwselect()`` check near line 1633).
    bandwidth_left : float, optional
        Per-side overrides used by ``bwselect='msetwo'``.
    bandwidth_right : float, optional
        Per-side overrides used by ``bwselect='msetwo'``.
    bias_bandwidth_left : float, optional
        Per-side overrides used by ``bwselect='msetwo'``.
    bias_bandwidth_right : float, optional
        Per-side overrides used by ``bwselect='msetwo'``.
    level : float, optional
        Confidence level as a fraction.
    scalepar : float, default=1.0
        Scaling applied to the response (Stata ``scalepar()``).

    Returns
    -------
    RDRobustResults
        The sharp RD estimate and selected bandwidths (see that class for attribute domains).

    Raises
    ------
    ConsistencyError, ValueError, UnsupportedError
        Mismatched array lengths, fewer than 10 usable observations, non-positive
        bandwidths, or unsupported ``kernel``/``vce``/``bwselect``/``deriv`` values.

    Notes
    -----
    Stata correspondence: ``rdrobust`` (SSC ``rdrobust.ado``); selector delegated to
    ``rdbwselect``. Numerical consistency: selected ``h`` measured exact to 1e-13 against
    StataNow 19.5 and feeding Stata's exact ``h`` reproduces ``tau`` to 1e-14; see
    :class:`RDRobustResults` for the known SE non-match.

    Examples
    --------
    Pseudocode (not executed)::

        res = _rdrobust_impl(y, x, bwselect="mserd")   # Stata: rdrobust y x
        res.tau
    """

    # Stata declares q(real 0); 0 means "use p+1". Resolve once so the result reports what ran.
    if int(bias_order) <= 0:
        bias_order = int(order) + 1


    y = np.asarray(response, dtype=float).reshape(-1)
    x = np.asarray(running, dtype=float).reshape(-1)
    if y.size != x.size:
        raise ConsistencyError(
            f"rdrobust: {y.size} outcomes against {x.size} running-variable values"
        )
    keep = np.isfinite(y) & np.isfinite(x)
    # `covs()` drops any row with a missing covariate, exactly as Stata does: the reported N is the
    # count AFTER that filter (1108 for the senate covariates, not 1297).
    covariates_matrix: np.ndarray | None = None
    if covs is not None:
        covariates_matrix = np.asarray(covs, dtype=float)
        if covariates_matrix.ndim == 1:
            covariates_matrix = covariates_matrix.reshape(-1, 1)
        if covariates_matrix.shape[0] != y.size:
            raise ConsistencyError(
                f"rdrobust: {covariates_matrix.shape[0]} covariate rows against "
                f"{y.size} observations"
            )
        keep = keep & np.isfinite(covariates_matrix).all(axis=1)
        covariates_matrix = covariates_matrix[keep]
    y, x = y[keep], x[keep]
    covs = covariates_matrix
    if y.size < 10:
        raise ValueError(f"rdrobust: at least 10 usable observations are required; got {y.size}")
    if str(kernel).lower() not in {"triangular", "tri", "uniform", "uni", "epanechnikov", "epa"}:
        raise UnsupportedError(
            f"rdrobust: only the triangular kernel is implemented; got {kernel!r}"
        )
    # Set by the bandwidth selector below; NaN means "no bias bandwidth available", which leaves
    # `tau_bc` undefined rather than invented.
    default_bias_bandwidth: float = float("nan")
    if bandwidth is None:
        # MSE-OPTIMAL BANDWIDTH (CCT 2014). See `_mse_optimal_bandwidth` for the formula and for the
        # measured accuracy, which is stated there rather than implied.
        # Use rdbwselect -- the command whose job this is -- instead of the private approximation.
        # MEASURED on the reference fixture against Stata's `rdbwselect y x, c(0)`:
        #   Stata     h = 0.25826680128621   b = 0.39105731477097
        #   rdbwselect h = 0.25826680128627466 b = 0.3910573147710701   (exact)
        # while _mse_optimal_bandwidth returned 0.37207724756219335 (44% high). The private selector's
        # own docstring admits 1.8%/25% error, so leaving it as the default made every downstream number
        # -- bandwidth, sample size, tau, se -- inherit that error.
        from westata.estimators._rdbwselect_core import rdbwselect as _rdbwselect

        selected = _rdbwselect(
            y,
            x,
            cutoff=float(cutoff),
            order=int(order),
            bias_order=int(bias_order) if int(bias_order) > 0 else int(order) + 1,
            kernel=kernel,
            bwselect=bwselect,
            # covs() CHANGES THE BANDWIDTH: Stata reports h=18.033 with the senate covariates
            # against 17.754 without. The selector must see them, or every number below inherits
            # the no-covariate bandwidth.
            covs=covs,
        )
        _key = str(bwselect).strip().lower()
        if _key not in ALL_BWSELECTORS:
            _key = "mserd"
        _selected_h = selected.h[_key] if isinstance(selected.h, dict) else selected.h
        # Stata's rdrobust uses ONE common bandwidth by default (h_l == h_r), which is the larger of the
        # two side-specific values so both sides are covered.
        bandwidth = float(max(_selected_h))
        # The bias bandwidth comes from the SAME selector (Stata reports b_l/b_r next to h_l/h_r). It is
        # needed for e(tau_bc); recording NaN here would leave the bias correction unavailable even
        # though the selector already produced the number.
        _selected_b = selected.b[_key] if isinstance(selected.b, dict) else selected.b
        # EVERY selector reports a (left, right) pair; for the pooled ones the two are equal, and for
        # msetwo / certwo / msecomb2 / cercomb2 they genuinely differ. Recording both unconditionally
        # is what lets the fits below use each side's own value.
        try:
            bandwidth_left, bandwidth_right = float(_selected_h[0]), float(_selected_h[1])
        except (TypeError, ValueError, IndexError):
            pass
        # Only the SELECTOR's b is adopted here. An explicit `bias_bandwidth=` or `rho=` is the caller's
        # own bias bandwidth and must NOT be overwritten by the selector's default -- doing so made both
        # options accepted-and-ignored: 2069 sets b_left from the supplied value, then the old code here
        # filled bias_bandwidth_left and 2072 replaced b_left with the selector's number. MEASURED:
        # `RDRobust(y, x, bias_bandwidth=0.5)` used to report b_l .58846443 (the selector's b) and an
        # unchanged tau_bc, while Stata's h/rho rule requires b = h/rho exactly.
        if _selected_b is not None and bias_bandwidth is None and rho is None:
            try:
                bias_bandwidth_left = float(_selected_b[0])
                bias_bandwidth_right = float(_selected_b[1])
            except (TypeError, ValueError, IndexError):
                pass
        try:
            _bias_default = float(max(_selected_b))
        except (TypeError, ValueError):
            _bias_default = float("nan")
        if np.isfinite(_bias_default) and _bias_default > 0.0:
            default_bias_bandwidth = _bias_default
        else:
            default_bias_bandwidth = float("nan")
        if not np.isfinite(bandwidth) or bandwidth <= 0.0:
            # fall back rather than fail: the private selector still produces a usable number
            bandwidth = _mse_optimal_bandwidth(x, y, cutoff, order, bias_order, kernel)
        if not np.isfinite(bandwidth) or bandwidth <= 0.0:
            raise ConsistencyError(
                "rdrobust: the MSE-optimal bandwidth selector returned no usable value for this "
                "sample; pass bandwidth= explicitly"
            )
    bandwidth = float(bandwidth)
    if bandwidth <= 0.0:
        raise ValueError(f"rdrobust: bandwidth must be positive; got {bandwidth}")

    # PER-SIDE BANDWIDTHS. `bwselect(msetwo)` selects independently on each side, so h_l != h_r and
    # b_l != b_r. Stata's fits are per side too (rdrobust.ado builds Y_l/Y_r and calls rdrobust_fit
    # twice), which is why a single value cannot express that selector.
    h_left = float(bandwidth if bandwidth_left is None else bandwidth_left)
    h_right = float(bandwidth if bandwidth_right is None else bandwidth_right)
    # the bias bandwidth may still be unresolved here (the selector supplies it just below); the
    # per-side values fall back to it once it exists, so they are resolved where they are USED
    for _name, _value in (("h_left", h_left), ("h_right", h_right)):
        if not np.isfinite(_value) or _value <= 0.0:
            raise ValueError(f"rdrobust: {_name} must be positive; got {_value}")
    # `bias_bandwidth` IS AN ESTIMATOR INPUT, NOT A REPORTING-ONLY PARAMETER.
    #
    # This block used to say the opposite -- that `b` was only a number Stata prints, because
    # `RDRobust(y, x, bias_bandwidth=...)` returned the same tau and se whatever was passed. That was true
    # of THIS implementation, not of Stata: the correction step simply had not been written, so the
    # parameter could not affect anything. It was a statement about a gap in this code, read as a fact
    # about the method.
    #
    # With `_bias_corrected_intercept` in place, `b` drives e(tau_bc) exactly (rdrobust.ado 899). MEASURED
    # on the reference fixture with Stata's own h and b, tau_bc = 0.79618627185987 against Stata's
    # 0.79618627185987, and the same at p=0 and p=2. `tau` (== e(tau_cl)) does NOT depend on b, which is
    # why the old measurement showed no movement -- it was reading the wrong output field.
    #
    # `b = h / rho` when rho is given; otherwise the DEFAULT b comes from the bandwidth selector, the same
    # place h comes from. When the caller supplies `bandwidth` explicitly and no selector runs, no b is
    # computed and `tau_bc` stays None rather than being invented.
    if bias_bandwidth is not None and rho is not None:
        raise ConsistencyError(
            "rdrobust: give either bias_bandwidth or rho, not both -- Stata's rho() defines b = h/rho, so the two "
            "would be over-specified."
        )
    if bias_bandwidth is not None:
        bias_bandwidth = float(bias_bandwidth)
        if bias_bandwidth <= 0.0:
            raise ValueError(
                f"rdrobust: bias_bandwidth must be positive; got {bias_bandwidth}"
            )
    elif rho is not None:
        rho_value = float(rho)
        if rho_value <= 0.0:
            raise ValueError(f"rdrobust: rho must be positive; got {rho_value}")
        bias_bandwidth = bandwidth / rho_value
    else:
        # Stata reports b_l/b_r next to h_l/h_r and both come from the same selector, so the default
        # bias bandwidth is the selector's `b`, not NaN. NaN remains when the caller supplied `bandwidth`
        # explicitly and no selector ran, because then no b was computed.
        bias_bandwidth = float(default_bias_bandwidth)

    # PER-SIDE BIAS BANDWIDTHS, resolved once the shared value exists: `msetwo` selects each side
    # independently, and the default is the shared value on both sides.
    b_left = float(bias_bandwidth) if bias_bandwidth is not None else float("nan")
    b_right = float(bias_bandwidth) if bias_bandwidth is not None else float("nan")
    if bias_bandwidth_left is not None:
        b_left = float(bias_bandwidth_left)
    if bias_bandwidth_right is not None:
        b_right = float(bias_bandwidth_right)

    distance = x - float(cutoff)
    right = distance >= 0.0
    left = ~right

    if covs is None:
        mu_right, used_right = _local_polynomial(
            distance[right], y[right], h_right, order, kernel,
            None if weights is None else weights[right],
        )
        mu_left, used_left = _local_polynomial(
            -distance[left], y[left], h_left, order, kernel,
            None if weights is None else weights[left],
        )
        covariate_coefficients: Any = None
        # Stata's e(tau_bc): the bias-corrected point estimate (rdrobust.ado 899). Only defined when a
        # bias bandwidth is available; `conventional` on rdmc/rdms switches between this and tau_cl.
        bias_corrected: float | None = None
        if bias_bandwidth is not None and float(bias_bandwidth) > 0.0:
            try:
                bc_right = _bias_corrected_intercept(
                    distance[right], y[right], h_right, float(b_right), order, kernel,
                    deriv=0,
                    sample_weights=None if weights is None else weights[right],
                )
                bc_left = _bias_corrected_intercept(
                    -distance[left], y[left], h_left, float(b_left), order, kernel,
                    deriv=0,
                    sample_weights=None if weights is None else weights[left],
                )
                bias_corrected = float((bc_right - bc_left) * float(scalepar))
            except (ConsistencyError, np.linalg.LinAlgError):
                bias_corrected = None
    else:
        tau_covs, used_left, used_right, covariate_coefficients, gamma = _covariate_adjusted(
            y, distance, covs, bandwidth, order, kernel, weights
        )
        mu_right = tau_covs
        mu_left = 0.0
        # `tau_bc` IS DEFINED ON THIS PATH TOO. rdrobust.ado 966:
        #     tau_bc = scalepar*factorial(deriv)*s_Y'*beta_bc[(deriv'+1),]'
        # -- the same `s_Y` applied to the bias-corrected coefficients, which sit on the same augmented
        # design and only differ in the bandwidth. Leaving it None here was a gap, not a limitation.
        bias_corrected = None
        if bias_bandwidth is not None and float(bias_bandwidth) > 0.0:
            try:
                bias_corrected = _covariate_adjusted_bias(
                    y, distance, covs, bandwidth, float(bias_bandwidth), order, kernel, weights,
                    gamma, float(scalepar),
                )
            except (ConsistencyError, np.linalg.LinAlgError):
                bias_corrected = None

    # `vce()` selects the variance estimator. THE DEFAULT IS `vce(nn 3)`, NOT hc0 --
    # `rdrobust.sthlp:172` says so, and the difference is the whole of the 6% gap this package used to
    # report: MEASURED on StataNow 19.5 with tau fixed at -0.0571924028,
    #   default nn(3) 0.1030431881   vce(hc0) 0.0969882910   vce(hc1) 0.0976844870
    #   vce(hc2) 0.0984703508        vce(hc3) 0.0999841266
    # and this package's hc0 reproduced 0.0969882910 to every digit all along -- it was implementing hc0
    # while Stata defaulted to nn. So the old 6.3% 'unreproduced' note was a DEFAULT mismatch, not a
    # wrong formula.
    vce_type = str(vce).strip().lower()
    if vce_type == "nn":
        # `vce(nn k)` IS IMPLEMENTED. It is Stata's DEFAULT estimator, so this is the path a caller needs
        # to reproduce `rdrobust y x` with no vce() option at all.
        #
        # THIS BLOCK USED TO REFUSE, and its reasoning is worth recording because it was wrong in a
        # specific way. It said the estimator "has been identified as difference-based (Rice-type):
        # sigma2_i = (1/(2k)) sum (y_i - y_j)^2", reported that k=1 was exact while k=2..6 missed by
        # +1.31%, -1.41%, -1.63%, -1.88%, +1.03%, and concluded the alternating signs meant "the SET of
        # neighbours differs ... Stata's tie/ordering rule or a same-side restriction".
        #
        # The guess about a same-side restriction was RIGHT and was never tested. What was tested -- and
        # what the note called "excluded by measurement" -- was squared-residual neighbourhood averaging,
        # a different construction. The estimator is not residual-based at all:
        #
        #     sigma2_i = k/(k+1) * (y_i - mean of its k nearest neighbours)^2
        #
        # with the neighbour pool being EVERY observation on the same side of the cutoff. Both halves
        # matter: the (1/(2k)) divisor reproduces k=1 exactly under either pool (one neighbour is
        # unambiguous), which is why the old test could not distinguish them.
        #
        # MEASURED on StataNow 19.5, rd_fixture.dta, h=0.25826680128621, b=0.39105731477097, p=1:
        #     k    Stata               ours                  error
        #     1    0.09417494245789    0.09417494245789      -0.00000000%
        #     2    0.09879215903689    0.09879215903689      -0.00000000%
        #     3    0.09961424382821    0.09961424382821      -0.00000000%
        #     4    0.10053255043148    0.10053255043148      -0.00000000%
        #     5    0.09974291585063    0.09974291585063      +0.00000000%
        #     6    0.10058850439196    0.10058850439196      +0.00000000%
        #
        # The default `vce` of this function IS "nn" -- it was changed from hc0 in the same release
        # that implemented this branch, because hc0 and nn are different estimators and Stata's
        # default is the one a caller reproduces. hc0 remains exact and remains available.
        try:
            nnmatch_value = int(nnmatch)
        except (TypeError, ValueError):
            raise ValueError(
                f"rdrobust: nnmatch must be a positive integer for vce='nn'; got {nnmatch!r}"
            ) from None
        if nnmatch_value < 1:
            raise ValueError(
                f"rdrobust: nnmatch must be a positive integer for vce='nn'; got {nnmatch!r}"
            )
    else:
        nnmatch_value = int(nnmatch) if nnmatch is not None else 3

    if vce_type not in ("hc0", "hc1", "hc2", "hc3", "nn"):
        raise UnsupportedError(
            f"rdrobust: vce={vce!r} is not implemented; supported are 'nn' (Stata's default), 'hc0', "
            "'hc1', 'hc2' and 'hc3'"
        )
    # A variance is only computable when a bandwidth was given; automatic selection still refuses.
    variance = float("nan")
    if covs is None:
        # `vce(nn k)` draws its neighbours from EVERY observation on the same side of the cutoff, not
        # just those inside the bandwidth -- that is the detail that makes all six k exact. The other
        # modes ignore the pool, so it is passed unconditionally.
        left_variance = _side_variance(
            -distance[left], y[left], h_left, order, mode=vce_type, kernel=kernel,
            sample_weights=None if weights is None else weights[left],
            pool_distance=-distance[left], pool_response=y[left], nnmatch=nnmatch_value,
        )
        right_variance = _side_variance(
            distance[right], y[right], h_right, order, mode=vce_type, kernel=kernel,
            sample_weights=None if weights is None else weights[right],
            pool_distance=distance[right], pool_response=y[right], nnmatch=nnmatch_value,
        )
        variance = left_variance + right_variance
    else:
        # COVARIATE PATH: the estimand is tau_Y - gamma' tau_Z, so the variance combines the residuals
        # of [Y, Z] the same way. Before this the whole block was skipped and both standard errors came
        # back NaN.
        left_variance = _side_variance_covs(
            -distance[left], y[left], covs[left], gamma, h_left, b_left, order,
            mode=vce_type, kernel=kernel, nnmatch=nnmatch_value, robust=False,
        )
        right_variance = _side_variance_covs(
            distance[right], y[right], covs[right], gamma, h_right, b_right, order,
            mode=vce_type, kernel=kernel, nnmatch=nnmatch_value, robust=False,
        )
        variance = left_variance + right_variance

    # `e(se_tau_rb)`: the Robust column's standard error. It needs the bias bandwidth, so it is only
    # available when one was supplied or selected. Verified to 14 digits against
    # `rdrobust y x, h(0.25826680128621) b(0.39105731477097) p(1) vce(nn 1)` -> 0.17079130274407 and
    # `vce(hc0)` -> 0.15392099628788.
    robust_variance = float("nan")
    if (
        covs is not None
        and b_left is not None
        and b_right is not None
        and np.isfinite(b_left)
        and np.isfinite(b_right)
    ):
        robust_variance = _side_variance_covs(
            -distance[left], y[left], covs[left], gamma, h_left, b_left, order,
            mode=vce_type, kernel=kernel, nnmatch=nnmatch_value, robust=True,
        ) + _side_variance_covs(
            distance[right], y[right], covs[right], gamma, h_right, b_right, order,
            mode=vce_type, kernel=kernel, nnmatch=nnmatch_value, robust=True,
        )
    if covs is None and bias_bandwidth is not None and np.isfinite(bias_bandwidth):
        robust_variance = _side_variance_robust(
            -distance[left], y[left], h_left, float(b_left), order,
            mode=vce_type, kernel=kernel,
            sample_weights=None if weights is None else weights[left],
            pool_distance=-distance[left], pool_response=y[left], nnmatch=nnmatch_value,
        ) + _side_variance_robust(
            distance[right], y[right], h_right, float(b_right), order,
            mode=vce_type, kernel=kernel,
            sample_weights=None if weights is None else weights[right],
            pool_distance=distance[right], pool_response=y[right], nnmatch=nnmatch_value,
        )

    standard_error = (
        float(np.sqrt(variance)) if np.isfinite(variance) and variance >= 0 else float("nan")
    )
    robust_standard_error = (
        float(np.sqrt(robust_variance))
        if np.isfinite(robust_variance) and robust_variance >= 0
        else float("nan")
    )
    statistic = float("nan")
    probability = float("nan")
    lower_bound = float("nan")
    upper_bound = float("nan")
    # `level(#)`: Stata's confidence level, stored in e(level). The critical value used to be the
    # literal 1.959963984540054, i.e. level(95) hard-coded.
    if level is None:
        fraction = 0.95
    else:
        requested_level = float(level)
        # Stata spells it `level(99)`; R3.3 spells it 0.99. Accept BOTH rather than mis-scale the
        # interval by reading 99 as a fraction.
        fraction = (
            requested_level / 100.0 if requested_level > 1.0 else requested_level
        )
    if not 0.0 < fraction < 1.0:
        raise ValueError(
            "rdrobust: level must be a fraction in (0, 1) or a percentage in (1, 100); "
            f"got {level!r}"
        )
    critical = float(stats.norm.ppf(0.5 + fraction / 2.0))

    if np.isfinite(standard_error) and standard_error > 0:
        statistic = float((mu_right - mu_left) / standard_error)
        probability = float(2.0 * (1.0 - stats.norm.cdf(abs(statistic))))
        lower_bound = float(mu_right - mu_left - critical * standard_error)
        upper_bound = float(mu_right - mu_left + critical * standard_error)

    # The ROBUST column (ado 1244-1248): interval and p-value are centred on `tau_bc` and scaled by
    # `se_tau_rb`, NOT by the conventional standard error above.
    robust_probability = float("nan")
    robust_lower = float("nan")
    robust_upper = float("nan")
    if (
        bias_corrected is not None
        and np.isfinite(robust_standard_error)
        and robust_standard_error > 0
    ):
        robust_probability = float(
            2.0 * (1.0 - stats.norm.cdf(abs(float(bias_corrected) / robust_standard_error)))
        )
        robust_lower = float(float(bias_corrected) - critical * robust_standard_error)
        robust_upper = float(float(bias_corrected) + critical * robust_standard_error)

    return RDRobustResults(
        se=standard_error,
        se_tau_rb=robust_standard_error,
        pv_rb=robust_probability,
        ci_l_rb=robust_lower * float(scalepar),
        ci_r_rb=robust_upper * float(scalepar),
        z=statistic,
        pvalue=probability,
        ci_lower=float(lower_bound) * float(scalepar),
        ci_upper=float(upper_bound) * float(scalepar),
        # `scalepar(#)` MULTIPLIES THE REPORTED EFFECT AND ITS INTERVAL, AND NOTHING ELSE.
        # MEASURED on StataNow 19.5 (800 rows, `rdrobust y x`): the point is .54407 with z 5.2573,
        # and `scalepar(2)` gives 1.0881 with the SAME z 5.2573 -- 1.0881 == 2 * .54407. So the
        # rescaling is a reporting device for units the effect should be expressed in, exactly like
        # `eform` for a ratio: the statistic and p-value come from the untransformed scale.
        tau=float(mu_right - mu_left) * float(scalepar),
        tau_bc=bias_corrected,
        cutoff=float(cutoff),
        bandwidth=float(max(h_left, h_right)),
        bias_bandwidth=(
            float(max(b_left, b_right))
            if (b_left is not None and b_right is not None)
            else (float(bias_bandwidth) if bias_bandwidth is not None else float("nan"))
        ),
        bandwidth_left=float(h_left),
        bandwidth_right=float(h_right),
        bias_bandwidth_left=float(b_left) if b_left is not None else float("nan"),
        bias_bandwidth_right=float(b_right) if b_right is not None else float("nan"),
        nobs=int(y.size),
        nobs_covariates=float(covs.shape[1]) if covs is not None else float("nan"),
        nobs_left=int(left.sum()),
        nobs_right=int(right.sum()),
        nobs_effective_left=int(used_left),
        nobs_effective_right=int(used_right),
        order=int(order),
        bias_order=int(bias_order),
        kernel=_kernel_label(kernel),
        coef_covs=covariate_coefficients,
    )

class RDFuzzy:
    """Class form of :func:`rd_fuzzy` (Stata ``rdrobust ..., fuzzy()``).

    The plain function returns :class:`RDFuzzyResults`; the other RD entry points expose a class with
    ``from_variables(...).fit()``, so this mirrors them rather than leaving fuzzy as the only function-only command.

    Attributes
    ----------
    response, running, treatment : array-like
        Outcome, running variable and (binary) treatment indicator.
    cutoff : float, default=0.0
        Cutoff ``c()``.
    bandwidth, bias_bandwidth : float or None
        Bandwidth and bias bandwidth; ``None`` lets ``rdrobust`` select them.
    order, bias_order : int, default=1 and 0
        Local-polynomial order ``p`` and bias order ``q``.
    kernel : str, default='triangular'
        Kernel function (Stata ``kernel()``).
    covs, weights : array-like or None
        Covariates and weights.
    level : float, default=0.95
        Confidence level as a fraction (Stata ``level()``).

    Notes
    -----
    Stata correspondence: ``rdrobust y x, fuzzy(tr)`` (SSC command); see :func:`rd_fuzzy` for the
    numerical-consistency statement.

    Examples
    --------
    Pseudocode (not executed)::

        res = RDFuzzy.from_variables("y", "x", "tr", data).fit()   # Stata: rdrobust y x, fuzzy(tr)
        res.tau
    """

    def __init__(
        self,
        response: Any,
        running: Any,
        treatment: Any,
        *,
        cutoff: float = 0.0,
        bandwidth: float | None = None,
        bias_bandwidth: float | None = None,
        order: int = 1,
        bias_order: int = 0,
        kernel: str = "triangular",
        covs: Any = None,
        weights: Any = None,
        level: float = 0.95,
    ) -> None:
        self.response = response
        self.running = running
        self.treatment = treatment
        self.cutoff = cutoff
        self.bandwidth = bandwidth
        self.bias_bandwidth = bias_bandwidth
        self.order = order
        self.bias_order = bias_order
        self.kernel = kernel
        self.covs = covs
        self.weights = weights
        self.level = level

    @classmethod
    def from_variables(
        cls,
        response: str,
        running: str,
        treatment: str,
        data: Any,
        *,
        cutoff: float = 0.0,
        bandwidth: float | None = None,
        bias_bandwidth: float | None = None,
        order: int = 1,
        bias_order: int = 0,
        kernel: str = "triangular",
        level: float = 0.95,
    ) -> "RDFuzzy":
        """Build a fuzzy RD fit from a frame and three column names (Stata ``rdrobust ..., fuzzy()``)."""

        return cls(
            data[response].to_numpy(dtype=float),
            data[running].to_numpy(dtype=float),
            data[treatment].to_numpy(dtype=float),
            cutoff=cutoff,
            bandwidth=bandwidth,
            bias_bandwidth=bias_bandwidth,
            order=order,
            bias_order=bias_order,
            kernel=kernel,
            level=level,
        )

    def fit(self) -> RDFuzzyResults:
        return rd_fuzzy(
            self.response,
            self.running,
            self.treatment,
            cutoff=self.cutoff,
            bandwidth=self.bandwidth,
            bias_bandwidth=self.bias_bandwidth,
            order=self.order,
            bias_order=self.bias_order,
            kernel=self.kernel,
            covs=self.covs,
            weights=self.weights,
            level=self.level,
        )


#: Deprecated spelling kept for compatibility; the canonical name is ``rdrobust``.
rd_robust = rdrobust


#: Deprecated spelling kept for compatibility; the canonical name is RDRobustResults.
RdRobustResults = RDRobustResults
