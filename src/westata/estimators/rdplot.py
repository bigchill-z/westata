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
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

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
    """Outcome of ``rdplot``: the chosen bin counts and the binned means that get drawn."""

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

    def to_dict(self) -> dict:
        """The bin counts plus the binned means, as plain lists."""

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
        """One row per bin, tagged by side."""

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

    def __str__(self) -> str:
        lines = [
            "RD Plot",
            "",
            f"{'Cutoff c =':>14s} {self.cutoff:>10.3f}    Number of obs = {self.nobs:>6d}",
            f"{'Bins left':>14s} {self.bins_left:>10d}    Bins right    = {self.bins_right:>6d}",
            f"{'Bin method':>14s} {self.binselect:>10s}    Order (p)     = {self.order:>6d}",
            "",
            f"{'left bins':>12s}  {'centre':>10s}  {'mean':>12s}  {'count':>7s}",
        ]
        for center, mean, count in zip(
            self.centers_left, self.means_left, self.counts_left
        ):
            lines.append(f"{'':>12s}  {center:>10.4f}  {mean:>12.4f}  {count:>7d}")
        lines.append(f"{'right bins':>12s}  {'centre':>10s}  {'mean':>12s}  {'count':>7s}")
        for center, mean, count in zip(
            self.centers_right, self.means_right, self.counts_right
        ):
            lines.append(f"{'':>12s}  {center:>10.4f}  {mean:>12.4f}  {count:>7d}")
        return "\n".join(lines)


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
) -> RDPlotResults:
    """Stata's ``rdplot``: bin the data on each side of the cutoff and report the binned means.

    ``bins`` overrides ``binselect`` when given, exactly as ``nbins()`` does in Stata. ``scale``
    multiplies the chosen count, which is how Stata's ``scale()`` works -- it is applied AFTER the
    rule, so the two are not interchangeable.
    """

    if covs_eval not in {"mean", "at"}:
        raise ValueError(f"unknown covs_eval {covs_eval!r}; expected 'mean' or 'at'")
    if covs_drop not in {"off", "invsym", "pinv"}:
        raise ValueError(f"unknown covs_drop {covs_drop!r}; expected off, invsym or pinv")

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

    if scale is not None:
        scale_left, scale_right = (scale, scale) if isinstance(scale, float) else scale
        bins_left = max(int(round(scale_left * bins_left)), 1)
        bins_right = max(int(round(scale_right * bins_right)), 1)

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

    return RDPlotResults(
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
    )

class RDPlot:
    """Class form of :func:`rdplot`, for the e()-returning estimation commands (R2.7)."""

    def __init__(self, response=None, running=None, *, data=None, **options) -> None:
        self._data = data
        self._response = response
        self._running = running
        self._options = options

    @classmethod
    def from_variables(cls, outcome: str, running: str, data, **options):
        """Build from a frame and two column names (R3.2)."""

        return cls(
            response=data[outcome].to_numpy(dtype=float),
            running=data[running].to_numpy(dtype=float),
            data=data,
            **options,
        )

    @classmethod
    def from_formula(cls, formula: str, data, **options):
        """Build from ``"y ~ x"``."""

        if "~" not in formula:
            raise ValueError("formula must look like 'outcome ~ running'")
        outcome, running = (part.strip() for part in formula.split("~", 1))
        return cls.from_variables(outcome, running, data, **options)

    def fit(self):
        """Run the estimator and return the results."""

        return rdplot(
            self._response,
            self._running,
            **self._options,
        )
