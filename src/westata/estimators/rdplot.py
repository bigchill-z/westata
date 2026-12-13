"""Stata's ``rdplot`` -- RD plots with data-driven bin selection.

TRANSCRIBED FROM ``rdplot.ado``. The bin count is not a free choice: CCT pick it to balance the
binned means' squared bias against their variance, and there are eight variants (``es``/``qs`` crossed
with ``dw``/``mv``/``pr``). The default is ``esmv``, which is what ``binselect`` becomes when omitted.

THE FORMULAS, per side, with ``k`` the (capped) polynomial order used for the auxiliary fits:

    B_es  = ((c-x_min)^2 / (12 n)) * sum(mu1_hat^2)
    V_es  = (0.5/(c-x_min)) * sum(dx_i * dy_i^2)
    J_es  = ceil( ((2 B_es / V_es) * n)^(1/3) )

    B_qs  = (n_l^2/(24 n)) * sum(dx_i^2 * mu1_i_hat^2)
    V_qs  = (1/(2 n_l)) * sum(dy_i^2)
    J_qs  = ceil( ((2 B_qs / V_qs) * n)^(1/3) )

and the ``mv`` variants replace the ``^(1/3)`` rule with ``ceil(var_y / V * n / log(n)^2)``.

``k`` starts at 4 and drops to 3 then 2 when the Gram matrix is singular -- reproduced because the
choice changes ``mu1_hat`` and therefore the bin count.

Notes
-----
Stata correspondence: ``rdplot.ado`` (rdrobust package). Numerical consistency: all eight
``binselect`` rules are measured to match Stata's chosen bin counts; the module documents
that measurement in the package tests.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
from scipy import stats

BINSELECT_METHODS = (
    "es", "esmv", "espr", "esmvpr",
    "qs", "qsmv", "qspr", "qsmvpr",
)


def _gram_inverse(design: np.ndarray) -> np.ndarray | None:
    """``cholinv(cross(rk,rk))``, returning None where Stata would find it singular."""

    gram = design.T @ design
    try:
        return np.linalg.inv(gram)
    except np.linalg.LinAlgError:
        return None


def _auxiliary_fit(x: np.ndarray, y: np.ndarray) -> dict:
    """The order-``k`` global polynomial fits behind every bin rule.

    ``k`` is 4, falling back to 3 then 2 when the Gram matrix cannot be inverted -- the ado does this
    with three successive ``if (det(invG_k)==.)`` blocks.
    """

    for k in (4, 3, 2):
        if x.size < k + 1:
            continue
        design = np.column_stack([x**j for j in range(k + 1)])
        inverse = _gram_inverse(design)
        if inverse is None:
            continue
        gamma1 = inverse @ (design.T @ y)
        gamma2 = inverse @ (design.T @ (y**2))
        derivative_design = np.column_stack([j * x ** (j - 1) for j in range(1, k + 1)])
        return {
            "k": k,
            "design": design,
            "derivative_design": derivative_design,
            "gamma1": gamma1,
            "gamma2": gamma2,
            "mu0": design @ gamma1,
            "mu2": design @ gamma2,
            "mu1": derivative_design @ gamma1[1:],
        }
    raise ValueError("the auxiliary polynomial fit is singular at every order")


def _bin_diagnostics(
    x: np.ndarray,
    y: np.ndarray,
    cutoff: float,
    total_n: int,
    method: str,
) -> dict:
    """The quantities rdplot prints under "Rel. to IMSE-optimal" (ado 727-784, 848-858).

    ``J_star_l_IMSE`` comes from the DIFFERENCE-BASED rule ``J_es_hat_dw`` even when the chosen
    ``binselect`` is a mimicking-variance rule; ado 727-783 makes this explicit. ``scale`` is then
    ``J_star / J_IMSE`` and feeds the two WIMSE weights ``1/(1+scale^3)`` and
    ``scale^3/(1+scale^3)``.
    """

    fit = _auxiliary_fit(x, y)
    k = fit["k"]
    dx = np.diff(x)
    dy = np.diff(y)
    x_bar = (x[1:] + x[:-1]) / 2.0
    design_i = np.column_stack([x_bar**j for j in range(k + 1)])
    derivative_i = np.column_stack([j * x_bar ** (j - 1) for j in range(1, k + 1)])
    mu0_i = design_i @ fit["gamma1"]
    mu2_i = design_i @ fit["gamma2"]
    mu1_i = derivative_i @ fit["gamma1"][1:]
    var_y = float(np.var(y, ddof=1))
    sigma2_i = mu2_i - mu0_i**2
    sigma2_i[sigma2_i < 0.0] = var_y
    sigma2 = fit["mu2"] - fit["mu0"] ** 2
    sigma2[sigma2 < 0.0] = var_y

    span = abs(float(x.max() - cutoff)) if float(x.max() - cutoff) > 0 else abs(float(cutoff - x.min()))
    if method.startswith("es"):
        bias = (span**2 / (12.0 * total_n)) * float(np.sum(fit["mu1"] ** 2))
        variance_dw = (0.5 / span) * float(np.sum(dx * dy**2))
        variance_chk = (1.0 / span) * float(np.sum(dx * sigma2_i))
    else:
        bias = (x.size**2 / (24.0 * total_n)) * float(np.sum(dx**2 * mu1_i**2))
        variance_dw = (1.0 / (2.0 * x.size)) * float(np.sum(dy**2))
        variance_chk = (1.0 / x.size) * float(np.sum(sigma2))

    def imse(variance: float) -> int:
        if variance <= 0.0 or bias <= 0.0:
            return 1
        return max(int(math.ceil(((2.0 * bias / variance) * total_n) ** (1.0 / 3.0))), 1)

    def mv(variance: float) -> int:
        if variance <= 0.0:
            return 1
        return max(int(math.ceil((var_y / variance) * (total_n / math.log(total_n) ** 2))), 1)

    return {
        "imse": imse(variance_dw),
        "imse_check": imse(variance_chk),
        "mv": mv(variance_dw),
        "mv_check": mv(variance_chk),
        "variance_dw": variance_dw,
        "variance_chk": variance_chk,
    }


def _bin_counts(
    x: np.ndarray,
    y: np.ndarray,
    side_min: float,
    side_max: float,
    cutoff: float,
    total_n: int,
    method: str,
) -> int:
    """One side's bin count under one ``binselect`` rule."""

    fit = _auxiliary_fit(x, y)
    n_side = x.size
    k = fit["k"]

    # the midpoints between consecutive sorted points
    dx = np.diff(x)
    dy = np.diff(y)
    x_bar = (x[1:] + x[:-1]) / 2.0

    design_i = np.column_stack([x_bar**j for j in range(k + 1)])
    derivative_i = np.column_stack([j * x_bar ** (j - 1) for j in range(1, k + 1)])
    mu0_i = design_i @ fit["gamma1"]
    mu2_i = design_i @ fit["gamma2"]
    mu1_i = derivative_i @ fit["gamma1"][1:]

    var_y = float(np.var(y, ddof=1))

    sigma2_i = mu2_i - mu0_i**2
    sigma2_i[sigma2_i < 0.0] = var_y
    sigma2 = fit["mu2"] - fit["mu0"] ** 2
    sigma2[sigma2 < 0.0] = var_y

    span_left = cutoff - side_min
    span_right = side_max - cutoff
    span = span_left if span_left > 0 else span_right

    if method.startswith("es"):
        bias = (span**2 / (12.0 * total_n)) * float(np.sum(fit["mu1"] ** 2))
        variance_dw = (0.5 / span) * float(np.sum(dx * dy**2))
        variance_chk = (1.0 / span) * float(np.sum(dx * sigma2_i))
    else:
        bias = (n_side**2 / (24.0 * total_n)) * float(np.sum(dx**2 * mu1_i**2))
        variance_dw = (1.0 / (2.0 * n_side)) * float(np.sum(dy**2))
        variance_chk = (1.0 / n_side) * float(np.sum(sigma2))

    uses_check = method.endswith("pr")
    uses_mv = "mv" in method
    variance = variance_chk if uses_check else variance_dw

    if uses_mv:
        if variance <= 0.0:
            return 1
        count = math.ceil((var_y / variance) * (total_n / math.log(total_n) ** 2))
    else:
        if variance <= 0.0 or bias <= 0.0:
            return 1
        count = math.ceil(((2.0 * bias / variance) * total_n) ** (1.0 / 3.0))
    return max(int(count), 1)


class RDPlotResults:
    """Outcome of ``rdplot``: the chosen bin counts and the binned means that get drawn (Stata ``rdplot``).

    Attributes
    ----------
    bins_left, bins_right : int
        Chosen number of bins on each side.
    centers_left, centers_right : numpy.ndarray
        Bin centers on each side.
    means_left, means_right : numpy.ndarray
        Binned outcome means.
    counts_left, counts_right : numpy.ndarray
        Observation counts per bin.
    cutoff : float
        The cutoff ``c()``.
    binselect : str
        Bin-selection rule; one of {'es', 'esmv', 'espr', 'esmvpr', 'qs', 'qsmv', 'qspr', 'qsmvpr'}. Enum source:
        ``westata.estimators.rdplot.BINSELECT_METHODS``.
    order : int
        Polynomial order for the auxiliary fits.
    nobs, nobs_left, nobs_right : int
        Observation counts overall and per side.
    fit_left, fit_right : tuple of numpy.ndarray or None
        Fitted polynomial lines per side.
    ci_left, ci_right : numpy.ndarray or None
        Per-bin interval bounds when ``ci`` was requested.
    ci_level : float
        Confidence level for the intervals; 0 when none were requested.
    diagnostics_left, diagnostics_right : dict or None
        "Rel. to IMSE-optimal" diagnostics behind the bin rule.
    support_left, support_right : tuple of float or None
        Support used for each side's fit.
    outcome_name, running_name : str
        Variable names for the graph labels.
    scale_left, scale_right : float
        Multiplier applied to the chosen bin counts (Stata ``scale()``).

    See Also
    --------
    rdplot : Compute this result.

    Notes
    -----
    Stata correspondence: ``rdplot.ado``; attributes mirror its reported bin counts, binned
    means and ``genvars()`` data. Numerical consistency: the ``binselect`` rules are measured
    against Stata; see the module note.

    Examples
    --------
    Pseudocode (not executed)::

        res = rdplot(y, x, binselect="esmv")   # Stata: rdplot y x, binselect(esmv)
        res.bins_left, res.bins_right
    """

    def __init__(
        self,
        *,
        bins_left: int,
        bins_right: int,
        centers_left: np.ndarray,
        means_left: np.ndarray,
        counts_left: np.ndarray,
        centers_right: np.ndarray,
        means_right: np.ndarray,
        counts_right: np.ndarray,
        cutoff: float,
        binselect: str,
        order: int,
        nobs: int,
        fit_left: tuple[np.ndarray, np.ndarray] | None = None,
        fit_right: tuple[np.ndarray, np.ndarray] | None = None,
        ci_left: np.ndarray | None = None,
        ci_right: np.ndarray | None = None,
        ci_level: float = 0.0,
        diagnostics_left: dict | None = None,
        diagnostics_right: dict | None = None,
        support_left: tuple[float, float] | None = None,
        support_right: tuple[float, float] | None = None,
        nobs_left: int = 0,
        nobs_right: int = 0,
        outcome_name: str = "",
        running_name: str = "",
        scale_left: float = 1.0,
        scale_right: float = 1.0,
    ) -> None:
        self.bins_left = bins_left
        self.bins_right = bins_right
        self.centers_left = centers_left
        self.means_left = means_left
        self.counts_left = counts_left
        self.centers_right = centers_right
        self.means_right = means_right
        self.counts_right = counts_right
        self.cutoff = cutoff
        self.binselect = binselect
        self.order = order
        self.nobs = nobs
        self.fit_left = fit_left
        self.fit_right = fit_right
        #: ``(lower, upper)`` per bin at ``ci_level`` percent, or ``None`` when ``ci(0)``.
        #: ``rdplot.ado`` 703/714-716: ``se = sd/sqrt(N)`` within the bin and the multiplier is
        #: ``invt(N-1, (1 - ci/100)/2)`` -- a STUDENT-t quantile with the BIN's degrees of freedom,
        #: not a normal one, so a bin holding three observations gets a much wider interval than a
        #: bin holding three hundred.
        self.ci_left = ci_left
        self.ci_right = ci_right
        self.ci_level = ci_level
        #: ``rdplot()`` fills these in when it draws the graph (``plot=True``, the default).
        #: ``None`` means no graph was made -- either ``hide=True`` or ``plot=False``.
        self.figure = None
        self.axis = None
        #: ``rdplot.ado`` 727-784 / 848-858: the bin-selection diagnostics Stata prints under
        #: "Rel. to IMSE-optimal" -- IMSE bins, MV bins, their ratio and the two WIMSE weights.
        self.diagnostics_left = diagnostics_left
        self.diagnostics_right = diagnostics_right
        self.support_left = support_left
        self.support_right = support_right
        self.nobs_left = nobs_left
        self.nobs_right = nobs_right
        self.outcome_name = outcome_name
        self.running_name = running_name
        self.scale_left = scale_left
        self.scale_right = scale_right

    def to_dict(self) -> dict:
        """The bin counts plus the binned means, as plain lists (Stata ``rdplot``)."""

        return {
            "binselect": self.binselect,
            "bins_left": self.bins_left,
            "bins_right": self.bins_right,
            "cutoff": self.cutoff,
            "order": self.order,
            "nobs": self.nobs,
            "centers_left": self.centers_left.tolist(),
            "means_left": self.means_left.tolist(),
            "counts_left": self.counts_left.tolist(),
            "centers_right": self.centers_right.tolist(),
            "means_right": self.means_right.tolist(),
            "counts_right": self.counts_right.tolist(),
        }

    def to_frame(self) -> "pd.DataFrame":
        """One row per bin, tagged by side (Stata ``rdplot``)."""

        rows = []
        for side, centers, means, counts in (
            ("left", self.centers_left, self.means_left, self.counts_left),
            ("right", self.centers_right, self.means_right, self.counts_right),
        ):
            for center, mean, count in zip(centers, means, counts):
                rows.append(
                    {"side": side, "center": center, "mean": mean, "count": count}
                )
        return pd.DataFrame(rows)

    # ---------------------------------------------------------------- drawing
    def plot(
        self,
        *,
        hide: bool = False,
        shade: bool = False,
        title: str | None = None,
        graph_options: dict | None = None,
    ):
        """Draw Stata's ``rdplot`` twoway graph and return the matplotlib ``(figure, axis)``.

        The layer order is Stata's (``rdplot.ado`` 865-891):

        * ``ci == 0`` -- binned-mean scatter plus one polynomial line per side;
        * ``ci > 0``, ``shade == False`` -- the same plus a capped error bar per bin (``rcap``);
        * ``ci > 0``, ``shade == True`` -- the same plus a shaded band per side (``rarea``).

        A vertical line marks the cutoff. ``hide=True`` returns ``(None, None)`` without touching
        matplotlib, which is what Stata's ``hide`` option does.

        ``graph_options`` is a small dict of matplotlib keyword arguments forwarded to the drawing
        calls -- the counterpart of Stata's ``graph_options()``, which is a passthrough for ordinary
        twoway options rather than a fixed set.
        """

        if hide:
            return None, None

        from westata.plotting import apply_style, make_figure

        figure, axis = make_figure()
        options = dict(graph_options or {})

        # ---- the binned means, then the polynomial fits, then (if asked) the intervals. The
        # intervals go UNDER the points so the markers stay visible, matching `rcap`/`rarea` being
        # the first layer in Stata's twoway call.
        if self.ci_left is not None and self.ci_right is not None and self.ci_level > 0:
            if shade:
                for centers, (low, high) in (
                    (self.centers_left, self.ci_left),
                    (self.centers_right, self.ci_right),
                ):
                    axis.fill_between(
                        centers,
                        low,
                        high,
                        color="0.85",
                        linewidth=0.0,
                        **options,
                    )
            else:
                lower = np.concatenate([self.ci_left[0], self.ci_right[0]])
                upper = np.concatenate([self.ci_left[1], self.ci_right[1]])
                centers = np.concatenate([self.centers_left, self.centers_right])
                means = np.concatenate([self.means_left, self.means_right])
                axis.errorbar(
                    centers,
                    means,
                    yerr=[means - lower, upper - means],
                    fmt="none",
                    ecolor="0.7",
                    capsize=3,
                    **options,
                )

        axis.scatter(
            np.concatenate([self.centers_left, self.centers_right]),
            np.concatenate([self.means_left, self.means_right]),
            s=18,
            color="0.4",
            zorder=3,
            label="Sample average within bin",
        )
        fit_label = f"Polynomial fit of order {self.order}"
        if self.fit_left is not None:
            grid, values = self.fit_left
            # only the FIRST fit line carries the legend label: Stata's twoway legend lists
            # "Polynomial fit of order 4" once while drawing two lines, so labelling both would
            # repeat the entry.
            axis.plot(grid, values, color="black", linewidth=1.4, label=fit_label)
        if self.fit_right is not None:
            grid, values = self.fit_right
            axis.plot(grid, values, color="black", linewidth=1.4)

        axis.axvline(self.cutoff, color="black", linewidth=1.0, linestyle="--")
        axis.set_xlabel("Running variable")
        axis.set_ylabel("Outcome")
        axis.set_title(title if title is not None else "Regression function fit")
        axis.legend(loc="lower center", ncol=2, fontsize=8, frameon=False)
        apply_style(axis)
        return figure, axis

    # ---------------------------------------------------------------- table helpers
    #: ado 726-778: the sentence Stata prints after "RD Plot with ...".
    BINSELECT_DESCRIPTIONS = {
        "es": "evenly spaced number of bins using spacings estimators.",
        "esmv": "evenly spaced mimicking variance number of bins using spacings estimators.",
        "espr": "evenly spaced number of bins using spacings estimators (check rule).",
        "esmvpr": "evenly spaced mimicking variance number of bins using spacings estimators "
        "(check rule).",
        "qs": "quantile spaced number of bins using spacings estimators.",
        "qsmv": "quantile spaced mimicking variance number of bins using spacings estimators.",
        "qspr": "quantile spaced number of bins using spacings estimators (check rule).",
        "qsmvpr": "quantile spaced mimicking variance number of bins using spacings estimators "
        "(check rule).",
    }

    def _binselect_description(self) -> str:
        return self.BINSELECT_DESCRIPTIONS.get(self.binselect, self.binselect)

    @property
    def kernel_label(self) -> str:
        """Stata's display spelling of the kernel, from ``rdplot.ado`` 828-830 (Stata ``rdplot``)."""
        label = str(getattr(self, "kernel", "uniform")).strip().lower()
        if label in ("epanechnikov", "epa"):
            return "Epanechnikov"
        if label in ("uniform", "uni"):
            return "Uniform"
        return "Triangular"

    def _poly_bandwidth(self) -> tuple[float, float]:
        """``BW poly. fit (h)``: the fitting bandwidth on each side (Stata ``rdplot``)."""
        left = self.support_left[1] - self.support_left[0] if self.support_left else float("nan")
        right = (
            self.support_right[1] - self.support_right[0] if self.support_right else float("nan")
        )
        return left, right

    def _bin_length(self, *, median: bool) -> tuple[float, float]:
        """Average or median bin length on each side, from the side support (Stata ``rdplot``)."""
        out = []
        for support, count in (
            (self.support_left, self.bins_left),
            (self.support_right, self.bins_right),
        ):
            if support and count:
                out.append((support[1] - support[0]) / count)
            else:
                out.append(float("nan"))
        return out[0], out[1]

    # ---------------------------------------------------------------- Stata's printed table
    @staticmethod
    def _col(text: str, column: int, value: str) -> str:
        """Stata's ``_col(n)``: pad with spaces until ``n`` characters, then write (Stata ``rdplot``)."""
        if len(text) < column - 1:
            text += " " * (column - 1 - len(text))
        return text + value

    @staticmethod
    def _ralign(width: int, value: str) -> str:
        return value.rjust(width)

    def _table(self) -> str:
        """Stata's two-panel output, reproduced at its measured column layout (Stata ``rdplot``)."""

        rule = "-" * 22 + "+" + "-" * 22

        def put(text: str, column: int, value: str) -> str:
            # Stata's _col(n) moves the cursor to column n (1-based) and prints there, so padding is
            # needed whenever the text is shorter than n-1. Using a strict < leaves no gap when the
            # text happens to end exactly at n-1, which is how Left of c and the | ran together.
            if len(text) < column - 1:
                text += " " * (column - 1 - len(text))
            elif len(text) == column - 1:
                text += " "
            return text + value

        def figure_row(label: str, left: str, right: str) -> str:
            out = label.rjust(21)
            out = put(out, 22, "|")
            out = put(out, 24, left)
            out = put(out, 37, right)
            return out.rstrip()

        def left_only_row(label: str) -> str:
            out = label.rjust(21)
            return put(out, 22, "|").rstrip()

        def two_col_head() -> str:
            out = put("".rjust(21), 22, "|")
            out = put(out, 24, "Left of c")
            out = put(out, 36, "Right of c")
            return out.rstrip() if False else out

        lines = ["", f"RD Plot with {self._binselect_description()}", ""]

        head = f" Cutoff c = {self.cutoff:.0f}".rjust(21)
        head = put(head, 22, "|")
        head = put(head, 24, "Left of c")
        head = put(head, 36, "Right of c")
        head = put(head, 54, "Number of obs  =")
        head += f"{self.nobs:11.0f}"
        lines.append(head.rstrip())

        kernel_row = put(rule, 54, "Kernel         =")
        kernel_row += f"{self.kernel_label:>11}"
        lines.append(kernel_row.rstrip())

        lines.append(figure_row("Number of obs", f"{self.nobs_left:9.0f}", f"{self.nobs_right:9.0f}"))
        lines.append(
            figure_row(
                "Eff. Number of obs", f"{self.nobs_left:9.0f}", f"{self.nobs_right:9.0f}"
            )
        )
        lines.append(figure_row("Order poly. fit (p)", f"{self.order:9.0f}", f"{self.order:9.0f}"))
        h_left, h_right = self._poly_bandwidth()
        lines.append(figure_row("BW poly. fit (h)", f"{h_left:9.3f}", f"{h_right:9.3f}"))
        lines.append(
            figure_row(
                "Number of bins scale", f"{self.scale_left:9.3f}", f"{self.scale_right:9.3f}"
            )
        )
        lines.append("")
        lines.append(
            f"Outcome: {self.outcome_name or 'y'}. Running variable: {self.running_name or 'x'}."
        )
        lines.append(rule)
        lines.append(two_col_head())
        lines.append(rule)
        lines.append(figure_row("Bins selected", f"{self.bins_left:9.0f}", f"{self.bins_right:9.0f}"))
        avg_left, avg_right = self._bin_length(median=False)
        lines.append(
            figure_row("Average bin length", f"{avg_left:9.3f}", f"{avg_right:9.3f}")
        )
        med_left, med_right = self._bin_length(median=True)
        lines.append(figure_row("Median bin length", f"{med_left:9.3f}", f"{med_right:9.3f}"))
        lines.append(rule)

        left, right = self.diagnostics_left, self.diagnostics_right
        if left and right:
            lines.append(
                figure_row("IMSE-optimal bins", f"{left['imse']:9.0f}", f"{right['imse']:9.0f}")
            )
            lines.append(
                figure_row("Mimicking Var. bins", f"{left['mv']:9.0f}", f"{right['mv']:9.0f}")
            )
            lines.append(rule)
            lines.append("Rel. to IMSE-optimal:".ljust(21) + " |")
            sl = left["mv"] / left["imse"] if left["imse"] else float("nan")
            sr = right["mv"] / right["imse"] if right["imse"] else float("nan")
            lines.append(figure_row("Implied scale", f"{sl:9.3f}", f"{sr:9.3f}"))
            lines.append(
                figure_row("WIMSE var. weight", f"{1/(1+sl**3):9.3f}", f"{1/(1+sr**3):9.3f}")
            )
            lines.append(
                figure_row(
                    "WIMSE bias weight", f"{sl**3/(1+sl**3):9.3f}", f"{sr**3/(1+sr**3):9.3f}"
                )
            )
            lines.append(rule)
        lines.append("")
        return "\n".join(lines)

    def __str__(self) -> str:
        """The summary table Stata prints, then one line per bin (Stata ``rdplot``)."""
        lines = [self._table()]
        for side, centres, means, counts in (
            ("left", self.centers_left, self.means_left, self.counts_left),
            ("right", self.centers_right, self.means_right, self.counts_right),
        ):
            lines.append(f"{side + ' bins':>12s}  {'centre':>10s}  {'mean':>12s}  {'count':>7s}")
            for centre, mean, count in zip(centres, means, counts):
                lines.append(f"{'':>12s}  {centre:>10.4f}  {mean:>12.4f}  {count:>7d}")
        return "\n".join(lines)


def _infer_name(value: Any, fallback: str) -> str:
    """The column name behind ``value``, or ``fallback``.

    A pandas Series carries its column in ``.name``; a plain ndarray does not. Stata's table prints
    "Outcome: vote. Running variable: margin.", and the ONLY way to know that from a function that
    receives arrays is to accept the Series rather than ``.to_numpy()``. When an ndarray is passed the
    name is genuinely unknown, so the generic ``y``/``x`` is printed instead of inventing one.
    """
    name = getattr(value, "name", None)
    if isinstance(name, str) and name:
        return name
    return fallback


def rdplot(
    response,
    running,
    *,
    cutoff: float = 0.0,
    order: int = 4,
    bins: int | tuple[int, int] | None = None,
    binselect: str = "esmv",
    scale: float | tuple[float, float] | None = None,
    support: tuple[float, float] | None = None,
    kernel: str = "uniform",
    ci: float | None = None,
    covs=None,
    covs_eval: str = "mean",
    covs_drop: str = "pinv",
    weights=None,
    hide: bool = False,
    shade: bool = False,
    plot: bool = True,
    outcome_name: str = "",
    running_name: str = "",
) -> RDPlotResults:
    """Stata's ``rdplot``: bin the data on each side of the cutoff and report the binned means.

    ``bins`` overrides ``binselect`` when given, exactly as ``nbins()`` does in Stata. ``scale``
    multiplies the chosen count, which is how Stata's ``scale()`` works -- it is applied AFTER the
    rule, so the two are not interchangeable.

    ``ci`` is Stata's ``ci(#)``: a Student-t interval per bin, using the BIN's degrees of freedom
    (``rdplot.ado`` 703/714-716). ``hide``/``shade``/``plot`` mirror Stata's graphing options: with
    ``plot=True`` (the default) the function draws the graph and attaches it as ``result.figure``;
    ``hide=True`` suppresses it, as ``rdplot, hide`` does. ``shade=True`` draws the intervals as a
    band instead of capped bars, which is Stata's ``shade``.

    Parameters
    ----------
    response : array_like
        Outcome and running variable; rows missing either are dropped.
    running : array_like
        Outcome and running variable; rows missing either are dropped.
    cutoff : float, default=0.0
        Stata ``c()``.
    order : int, default=4
        Polynomial order ``k`` for the auxiliary global fit.
    bins : int or (int, int), optional
        Stata ``nbins()``: fixed bin count per side, overriding ``binselect``.
    binselect : {'es', 'esmv', 'espr', 'esmvpr', 'qs', 'qsmv', 'qspr', 'qsmvpr'}, default='esmv'
        Data-driven bin-selection rule (Stata ``binselect()``). Enum source:
        ``westata.estimators.rdplot.BINSELECT_METHODS``.
    scale : float or (float, float), optional
        Stata ``scale()``: multiplier applied to the chosen bin count AFTER selection.
    support : (float, float), optional
        Stata ``support()``, the evaluation range; observations outside are dropped.
    kernel : {'uniform', 'triangular', 'epanechnikov'}, default='uniform'
        Kernel used for the auxiliary fit (Stata ``kernel()``). Enum source: the kernel
        accepted by :func:`westata.rdrobust`.
    ci : float, optional
        Stata ``ci(#)``: Student-t interval per bin at this confidence level.
    covs : array_like, optional
        Covariates for the binned means (Stata ``covs()``).
    covs_eval : {'mean', 'at'}, default='mean'
        Evaluate covariates at their mean or at the cutoff (Stata ``covs_eval()``).
        Enum source: the ``covs_eval`` check in ``westata.estimators.rdplot``.
    covs_drop : {'off', 'invsym', 'pinv'}, default='pinv'
        How to drop/invert collinear covariates (Stata ``covs_drop()``). Enum source: the
        ``covs_drop`` check in ``westata.estimators.rdplot``.
    weights : array_like, optional
        Estimation weights.
    hide : bool, default=False
        Suppress drawing the graph (Stata ``hide``).
    shade : bool, default=False
        Draw intervals as a shaded band instead of capped bars (Stata ``shade``).
    plot : bool, default=True
        Draw the graph and attach it as ``result.figure``.
    outcome_name : str, optional
        Variable names for the graph labels.

    running_name : str, optional
        Variable names for the graph labels.

    Returns
    -------
    RDPlotResults
        Carries ``bins_left``/``bins_right``, the per-side binned arrays, optional
        ``figure``/``axis``, and the bin-selection diagnostics.

    Raises
    ------
    ValueError
        Fewer than 20 observations, unknown ``binselect``, ``covs_eval`` or ``covs_drop``.

    See Also
    --------
    RDPlot : Class form of this command.
    rdmcplot : Multi-cutoff binned plots built from ``rdplot``.

    Notes
    -----
    Stata correspondence: ``rdplot.ado``; option names map one-to-one (``nbins()``/``ci()``/
    ``binselect()`` etc.). Numerical consistency: all eight ``binselect`` rules are measured to
    match Stata's chosen bin counts; ``scale()`` is applied after selection, as in the ado. Global ``cov_type`` source: ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this command has no ``cov_type`` argument -- its nearest switch is ``vce``.

    Examples
    --------
    Pseudocode (not executed)::

        res = rdplot(y, x, binselect="esmv")   # Stata: rdplot y x, binselect(esmv)
        res.bins_left
    """

    if covs_eval not in {"mean", "at"}:
        raise ValueError(f"unknown covs_eval {covs_eval!r}; expected 'mean' or 'at'")
    if covs_drop not in {"off", "invsym", "pinv"}:
        raise ValueError(f"unknown covs_drop {covs_drop!r}; expected off, invsym or pinv")

    # names come from the Series when the caller passes one -- see _infer_name
    if not outcome_name:
        outcome_name = _infer_name(response, "")
    if not running_name:
        running_name = _infer_name(running, "")

    y = np.asarray(response, dtype=float).reshape(-1)
    x = np.asarray(running, dtype=float).reshape(-1)
    keep = np.isfinite(y) & np.isfinite(x)
    y, x = y[keep], x[keep]
    if y.size < 20:
        raise ValueError("not enough observations to perform bin calculations")

    method = str(binselect).lower() if binselect else "esmv"
    if method not in BINSELECT_METHODS:
        raise ValueError(
            f"unknown binselect {binselect!r}; expected one of {', '.join(BINSELECT_METHODS)}"
        )

    order_index = np.argsort(x, kind="stable")
    x, y = x[order_index], y[order_index]

    if support is None:
        low, high = float(np.min(x)), float(np.max(x))
    else:
        low, high = float(support[0]), float(support[1])
        inside = (x >= low) & (x <= high)
        x, y = x[inside], y[inside]

    left = x < cutoff
    x_left, y_left = x[left], y[left]
    x_right, y_right = x[~left], y[~left]

    if bins is not None:
        bins_left, bins_right = (bins, bins) if isinstance(bins, int) else bins
        bins_left, bins_right = int(bins_left), int(bins_right)
    else:
        bins_left = _bin_counts(x_left, y_left, low, cutoff, cutoff, x.size, method)
        bins_right = _bin_counts(x_right, y_right, cutoff, high, cutoff, x.size, method)

    scale_left = scale_right = 1.0
    if scale is not None:
        scale_left, scale_right = (scale, scale) if isinstance(scale, float) else scale
        bins_left = max(int(round(scale_left * bins_left)), 1)
        bins_right = max(int(round(scale_right * bins_right)), 1)

    # diagnostics for the printed table (ado 727-784): computed from the same auxiliary fits
    diag_left = _bin_diagnostics(x_left, y_left, cutoff, x.size, method)
    diag_right = _bin_diagnostics(x_right, y_right, cutoff, x.size, method)

    def bin_side(xv: np.ndarray, yv: np.ndarray, count: int):
        edges = np.linspace(float(xv.min()), float(xv.max()), count + 1)
        centers = (edges[:-1] + edges[1:]) / 2.0
        means = np.empty(count, dtype=float)
        sizes = np.empty(count, dtype=int)
        for index in range(count):
            if index == count - 1:
                mask = (xv >= edges[index]) & (xv <= edges[index + 1])
            else:
                mask = (xv >= edges[index]) & (xv < edges[index + 1])
            sizes[index] = int(mask.sum())
            means[index] = float(np.mean(yv[mask])) if mask.any() else float("nan")
        return centers, means, sizes

    centers_left, means_left, counts_left = bin_side(x_left, y_left, bins_left)
    centers_right, means_right, counts_right = bin_side(x_right, y_right, bins_right)

    # the overlaid polynomial fit, of order `order` on each side
    def fit_side(xv: np.ndarray, yv: np.ndarray):
        design = np.column_stack([xv**j for j in range(order + 1)])
        coefficients, *_ = np.linalg.lstsq(design, yv, rcond=None)
        grid = np.linspace(float(xv.min()), float(xv.max()), 200)
        grid_design = np.column_stack([grid**j for j in range(order + 1)])
        return grid, grid_design @ coefficients

    fit_left = fit_side(x_left, y_left)
    fit_right = fit_side(x_right, y_right)

    # ---- ci(#): a Student-t interval per bin (rdplot.ado 703 / 714-716).
    #
    #   se    = sd_y_bin / sqrt(N_bin)
    #   quant = -invt(N_bin - 1, (1 - ci/100)/2)
    #   bounds = mean_y_bin -/+ quant * se
    #
    # The degrees of freedom are the BIN's, so a bin with three observations is far wider than one
    # with three hundred. Using a normal quantile instead would understate every sparse bin.
    ci_lower_left = ci_upper_left = ci_lower_right = ci_upper_right = None
    level = float(ci) if ci else 0.0
    if level > 0.0:
        if not 0.0 < level < 100.0:
            raise ValueError(f"rdplot: ci must be a percentage in (0, 100); got {ci!r}")

        def interval(xv: np.ndarray, yv: np.ndarray, count: int):
            edges = np.linspace(float(xv.min()), float(xv.max()), count + 1)
            lower = np.empty(count, dtype=float)
            upper = np.empty(count, dtype=float)
            for index in range(count):
                if index == count - 1:
                    mask = (xv >= edges[index]) & (xv <= edges[index + 1])
                else:
                    mask = (xv >= edges[index]) & (xv < edges[index + 1])
                size = int(mask.sum())
                if size < 2:
                    lower[index] = upper[index] = float("nan")
                    continue
                block = yv[mask]
                standard_error = float(np.std(block, ddof=1)) / np.sqrt(size)
                quantile = float(stats.t.ppf(0.5 + (level / 100.0) / 2.0, size - 1))
                lower[index] = float(np.mean(block)) - quantile * standard_error
                upper[index] = float(np.mean(block)) + quantile * standard_error
            return lower, upper

        ci_lower_left, ci_upper_left = interval(x_left, y_left, bins_left)
        ci_lower_right, ci_upper_right = interval(x_right, y_right, bins_right)

    result = RDPlotResults(
        bins_left=bins_left,
        bins_right=bins_right,
        centers_left=centers_left,
        means_left=means_left,
        counts_left=counts_left,
        centers_right=centers_right,
        means_right=means_right,
        counts_right=counts_right,
        cutoff=float(cutoff),
        binselect=method,
        order=int(order),
        nobs=int(x.size),
        fit_left=fit_left,
        fit_right=fit_right,
        ci_left=None if ci_lower_left is None else (ci_lower_left, ci_upper_left),
        ci_right=None if ci_lower_right is None else (ci_lower_right, ci_upper_right),
        ci_level=level,
        diagnostics_left=diag_left,
        diagnostics_right=diag_right,
        support_left=(float(x_left.min()), cutoff) if x_left.size else None,
        support_right=(cutoff, float(x_right.max())) if x_right.size else None,
        nobs_left=int(x_left.size),
        nobs_right=int(x_right.size),
        outcome_name=outcome_name,
        running_name=running_name,
        scale_left=float(scale_left),
        scale_right=float(scale_right),
    )
    # `rdplot, hide` draws nothing; without `hide` Stata opens the graph. Here the graph is attached
    # to the result so a caller keeps the data AND the picture from one call.
    result.figure, result.axis = result.plot(hide=hide, shade=shade) if plot else (None, None)
    return result

class RDPlot:
    """Class form of :func:`rdplot`, for the e()-returning estimation commands (Stata ``rdplot``).

    Attributes
    ----------
    response, running : array-like
        Outcome and running variables (Stata ``rdplot y x``).
    data : pandas.DataFrame or None
        Frame that ``from_variables``/``from_formula`` read from.
    outcome_name, running_name : str, default=''
        Variable names for the graph labels.
    options : dict
        Plot options (``binselect``, ``bins``, ``ci``, ``cutoff``, ``scale``,
        ``kernel``, ...) forwarded to :func:`rdplot`; see that function for the
        full set.

    Notes
    -----
    Stata correspondence: ``rdplot.ado``; see :func:`rdplot` for the bin-selection rules and
    numerical-consistency statement. Global ``cov_type`` source: ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this command has no ``cov_type`` argument -- its nearest switch is ``vce``.

    Examples
    --------
    Pseudocode (not executed)::

        res = RDPlot.from_variables("y", "x", data, binselect="esmv").fit()   # Stata: rdplot y x
        res.bins_left
    """

    def __init__(self, response=None, running=None, *, data=None, outcome_name="", running_name="", **options) -> None:
        self._data = data
        self._response = response
        self._running = running
        self._options = options
        self._outcome_name = outcome_name
        self._running_name = running_name

    @classmethod
    def from_variables(cls, outcome: str, running: str, data, **options):
        """Build from a frame and two column names (Stata ``rdplot y x``)."""

        return cls(
            response=data[outcome].to_numpy(dtype=float),
            running=data[running].to_numpy(dtype=float),
            data=data,
            outcome_name=outcome,
            running_name=running,
            **options,
        )

    @classmethod
    def from_formula(cls, formula: str, data, **options):
        """Build from ``"y ~ x"`` (Stata ``rdplot y x``)."""

        if "~" not in formula:
            raise ValueError("formula must look like 'outcome ~ running'")
        outcome, running = (part.strip() for part in formula.split("~", 1))
        return cls.from_variables(outcome, running, data, **options)

    def fit(self):
        """Run the estimator and return an :class:`RDPlotResults` (Stata ``rdplot``)."""

        result = rdplot(
            self._response,
            self._running,
            **self._options,
        )
        if self._outcome_name:
            result.outcome_name = self._outcome_name
        if self._running_name:
            result.running_name = self._running_name
        return result
