"""Implement `teoverlap` plus the `tebalance box` / `tebalance density` graphics.

MEASURED on nsw_dw (`atet nn(4)`):
  * `teoverlap, ptlevel(#)` treats `ptlevel` as a TREATMENT LEVEL, not a percentile: ptlevel(1)
    succeeds, ptlevel(0.5) and ptlevel(0.05) both exit r(198).
  * The plotted data is the propensity score BY ARM:
        treat=0  N 260  mean .5998967  sd .0933484  min .3567192  p50 .6236689  max .8051728
        treat=1  N 185  mean .5623074  sd .0955220  min .3244390  p50 .5903482  max .7620865
  * `tebalance box` and `tebalance density` announce "refitting the model using the generate()
    option" -- they re-derive the matched sample and draw the covariate distribution before and
    after matching. `tebalance box education` narrows to one covariate.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Sequence

import numpy as np
import pandas as pd

from westata.errors import ConsistencyError
from westata.plotting import make_axes, make_figure


def _arm_labels(treatment: np.ndarray, control: Any, tlevel: Any) -> tuple[float, float]:
    labels = sorted(set(np.unique(treatment).tolist()))
    if len(labels) != 2:
        raise ConsistencyError(
            f"teffects: the treatment variable must have exactly two levels, found {len(labels)}: "
            f"{labels}"
        )
    low = labels[0] if control is None else float(control)
    high = labels[1] if tlevel is None else float(tlevel)
    return low, high


def _stata_percentile(values: np.ndarray, q: float) -> float:
    """Stata's default percentile rule: the observation whose cumulative share first reaches ``q``.

    MEASURED against `summarize, detail` on nsw_dw: numpy's linear interpolation gives .5702389 where
    Stata reports .5695460 at p25 of the control arm; this rule reproduces all six quartiles of both
    arms exactly. When ``q * n`` lands on an integer, Stata averages the two neighbouring order
    statistics.
    """

    ordered = np.sort(values)
    n = ordered.size
    index = q * n
    if abs(index - round(index)) < 1e-12 and 1 <= index < n:
        return float((ordered[int(index) - 1] + ordered[int(index)]) / 2.0)
    return float(ordered[min(int(np.ceil(index)) - 1, n - 1)])


def _describe(values: np.ndarray) -> dict[str, float]:
    return {
        "n": float(values.size),
        "mean": float(values.mean()),
        "sd": float(values.std(ddof=1)) if values.size > 1 else float("nan"),
        "min": float(values.min()),
        "p25": _stata_percentile(values, 0.25),
        "p50": _stata_percentile(values, 0.50),
        "p75": _stata_percentile(values, 0.75),
        "max": float(values.max()),
    }


@dataclass
class OverlapTable:
    """Propensity-score summary by treatment arm; Stata ``teoverlap``.

    Returned by :func:`teoverlap` when ``plot=False``. Holds the per-arm
    descriptive statistics Stata reports plus the raw arrays behind them.

    Attributes
    ----------
    control_level : float
        Treatment value identifying the control arm.
    treated_level : float
        Treatment value identifying the treated arm (Stata's ``ptlevel()``).
    control, treated : dict of str to float
        Per-arm statistics: ``n``, ``mean``, ``sd``, ``min``, ``p25``, ``p50``,
        ``p75``, ``max`` (Stata's ``summarize, detail`` percentiles).
    values : ndarray
        The full propensity-score vector.
    treatment : ndarray
        The full treatment vector.

    See Also
    --------
    teoverlap : Produce this table (or the plot) from a score and treatment.
    OverlapTable.to_frame : One row per arm, one column per statistic.
    OverlapTable.to_dict : Stata's ``{"control", "treated"}`` vocabulary.

    Notes
    -----
    Corresponds to the numeric table behind Stata's ``teoverlap``. Percentiles
    use Stata's own rule (the observation whose cumulative share first reaches
    the quantile), not NumPy's linear interpolation. MEASURED against
    ``summarize, detail`` on nsw_dw.dta; numbers reproduced to the printed
    digits against captured StataNow 19.5 output.

    Examples
    --------
    Pseudocode (not executed)::

        table = teoverlap(score, treat, plot=False)
        print(table)          # Stata: teoverlap
        table.to_frame()
    """

    control_level: float
    treated_level: float
    control: dict[str, float]
    treated: dict[str, float]
    values: np.ndarray
    treatment: np.ndarray

    def to_dict(self) -> dict[str, dict[str, float]]:
        """The table as ``{"control": {...}, "treated": {...}}``, Stata's own vocabulary."""

        return {"control": dict(self.control), "treated": dict(self.treated)}

    def to_frame(self) -> pd.DataFrame:
        """One row per treatment arm, one column per statistic."""

        return pd.DataFrame(
            [self.control, self.treated],
            index=pd.Index(
                [self.control_level, self.treated_level], name="treat"
            ),
        )

    def __str__(self) -> str:
        header = (
            f"{'treat':>6s} {'N':>7s} {'Mean':>12s} {'Std. dev.':>12s} {'Min':>12s} "
            f"{'p25':>12s} {'p50':>12s} {'p75':>12s} {'Max':>12s}"
        )
        rows = [header, "-" * len(header)]
        for level, stats in (
            (self.control_level, self.control),
            (self.treated_level, self.treated),
        ):
            rows.append(
                f"{level:>6g} {int(stats['n']):>7d} {stats['mean']:>12.7f} "
                f"{stats['sd']:>12.7f} {stats['min']:>12.7f} {stats['p25']:>12.7f} "
                f"{stats['p50']:>12.7f} {stats['p75']:>12.7f} {stats['max']:>12.7f}"
            )
        return "\n".join(rows)


def _kernel_density(axes, values: np.ndarray, label: str, weights: np.ndarray | None = None):
    """Gaussian kernel density, Stata's `kdensity` default.

    Stata smooths with Silverman's rule, which is scipy's ``scott`` factor. A histogram is wrong here:
    with 16000 observations spanning 5e-06..0.49 every point lands in one bin, while Stata draws a
    curve that decays from 0.

    ``weights`` makes the curve the density of the WEIGHTED distribution, which is what the Matched
    panel needs: the reuse weights say how much mass each donor carries.
    """

    from scipy.stats import gaussian_kde

    series = np.asarray(values, dtype=float)
    if weights is None:
        mass = np.ones(series.size, dtype=float)
    else:
        mass = np.asarray(weights, dtype=float)
        keep = mass > 0.0
        series, mass = series[keep], mass[keep]
    if series.size < 2 or float(np.ptp(series)) <= 0.0:
        axes.axvline(float(series[0]) if series.size else 0.0, label=label, alpha=0.8)
        return axes
    try:
        kde = gaussian_kde(series, weights=mass, bw_method="scott")
    except Exception:  # noqa: BLE001 - singular covariance on a near-constant sample
        axes.hist(series, bins=40, alpha=0.5, density=True, weights=mass, label=label)
        return axes
    grid = np.linspace(float(series.min()), float(series.max()), 512)
    axes.plot(grid, kde(grid), label=label)
    return axes


def teoverlap(
    propensity_score: Any,
    treatment: Any,
    *,
    ptlevel: Any = 1,
    control: Any = None,
    title: str | None = None,
    plot: bool = True,
):
    """Stata's ``teoverlap``: the propensity-score distribution by treatment arm.

    ``ptlevel()`` names the TREATMENT LEVEL to draw, not a percentile -- measured: ``ptlevel(1)``
    runs and ``ptlevel(0.5)`` exits r(198).

    Parameters
    ----------
    propensity_score : Any
        The fitted score, e.g. ``result.propensity_score``.
    treatment : Any
        The treatment indicator (exactly two levels).
    ptlevel : Any, default=1
        Which treated level to highlight (Stata's ``ptlevel()``). This is a
        TREATMENT LEVEL, not a percentile: ``ptlevel(1)`` runs and
        ``ptlevel(0.5)`` exits r(198).
    control : Any, optional
        Value identifying the control arm; the lowest observed level when
        ``None``.
    title : str, optional
        x-axis label for the density plot; defaults to ``"propensity score"``.
    plot : bool, default=True
        When ``True`` return ``(figure, axes)``; when ``False`` return the
        :class:`OverlapTable` so the numbers can be read without a graphics
        backend.

    Returns
    -------
    OverlapTable or (figure, axes)
        The per-arm summary when ``plot=False``, otherwise the matplotlib
        figure and axes with a ``kdensity`` curve per arm.

    Raises
    ------
    ConsistencyError
        ``propensity_score`` and ``treatment`` differ in length, or the
        treatment does not have exactly two levels.

    See Also
    --------
    OverlapTable : The numeric result when ``plot=False``.

    Notes
    -----
    Mirrors Stata's ``teoverlap``. ``ptlevel()`` names the treatment level to
    draw, not which probability to plot. Numeric values (per-arm N, mean, sd,
    quartiles) were measured against captured StataNow 19.5 output on
    nsw_dw.dta.

    Examples
    --------
    Pseudocode (not executed)::

        fig, ax = teoverlap(result.propensity_score, result.treatment)
        table = teoverlap(score, treat, plot=False)   # Stata: teoverlap
    """

    score = np.asarray(propensity_score, dtype=float).reshape(-1)
    arm = np.asarray(treatment).reshape(-1)
    if score.size != arm.size:
        raise ConsistencyError(
            "teoverlap: propensity_score and treatment must have the same length"
        )
    low, high = _arm_labels(arm, control, ptlevel)

    # ORIENTATION: plot the propensity score itself, P(treat = 1). MEASURED on the large sample
    # (nsw_dw treated + cps_controls): the score spans 3.8e-06..0.488, and Stata's teoverlap draws
    # an x-axis of about -2..0.6 with the mass at 0 -- the same numbers, unflipped. An earlier
    # small-sample reading suggested a flip, but there both arms straddled 0.5 so the two
    # orientations looked alike; on a sample whose scores are all tiny they do not.
    #
    # `ptlevel()` names the treatment level to highlight; it never chose which probability.

    control_values = score[arm == low]
    treated_values = score[arm == high]
    table = OverlapTable(
        control_level=low,
        treated_level=high,
        control=_describe(control_values),
        treated=_describe(treated_values),
        values=score,
        treatment=arm,
    )
    if not plot:
        return table

    figure, axes = make_figure()
    # Stata's teoverlap draws `kdensity` curves, not histograms: with 16000 observations spanning
    # 5e-06..0.49 a histogram collapses into a single bar, which is not what Stata shows.
    for values, label in (
        (control_values, f"treat = {low:g}"),
        (treated_values, f"treat = {high:g}"),
    ):
        if values.size >= 2 and np.ptp(values) > 0.0:
            axes = _kernel_density(axes, values, label)
        elif values.size >= 1:
            # Degenerate spread: a single spike at the common value, which is what the reader sees.
            axes.axvline(float(values[0]), label=label, alpha=0.8)
    axes.set_xlabel(title or "propensity score")
    axes.set_ylabel("Density")
    axes.legend(loc="best", frameon=False)
    return figure, axes


def _covariate_block(covariates: Any, names: Sequence[str] | None, which: Any):
    frame = np.asarray(covariates, dtype=float)
    if frame.ndim == 1:
        frame = frame.reshape(-1, 1)
    labels = list(names) if names is not None else [f"x{i + 1}" for i in range(frame.shape[1])]
    if which is None:
        index = 0
    else:
        wanted = str(which)
        if wanted not in labels:
            raise ConsistencyError(
                f"tebalance: covariate {wanted!r} not found; available: {labels}"
            )
        index = labels.index(wanted)
    return frame[:, index], labels[index]


def _resolve_series(
    treatment: Any,
    covariates: Any,
    names: Sequence[str] | None,
    variable: Any,
) -> tuple[np.ndarray, np.ndarray, str, np.ndarray]:
    """Return (arm, series, label, match_weights) for the balance plots.

    With no ``variable`` the series is the PROPENSITY SCORE -- Stata's behaviour when no varlist is
    given. With one, it is that covariate.
    """

    weights = None
    score = None
    stored_weights = getattr(treatment, "match_weights", None)
    if stored_weights is not None:
        estimate = treatment
        weights = np.asarray(stored_weights, dtype=float)
        score = getattr(estimate, "propensity_score", None)
        arm = np.asarray(getattr(estimate, "treatment"), dtype=float).reshape(-1)
        if variable is not None and covariates is None:
            covariates = getattr(estimate, "covariates", None)
        if names is None:
            names = getattr(estimate, "covariate_names", None)
    else:
        arm = np.asarray(treatment, dtype=float).reshape(-1)

    if variable is None:
        if score is None:
            raise ConsistencyError(
                "tebalance: without a variable, the plot is of the propensity score; pass a "
                "PsmatchResults (which carries it) or name a covariate with variable="
            )
        series = np.asarray(score, dtype=float).reshape(-1)
        label = "Propensity score"
    else:
        if covariates is None:
            raise ConsistencyError(
                f"tebalance: variable={variable!r} needs covariates=..."
            )
        series, label = _covariate_block(covariates, names, variable)

    if weights is None:
        weights = np.ones(arm.size, dtype=float)
    if series.size != arm.size or weights.size != arm.size:
        raise ConsistencyError(
            "tebalance: treatment, series and match_weights must have the same length"
        )
    return arm, series, label, weights


def _weighted_quantile(values: np.ndarray, weights: np.ndarray, q: float) -> float:
    """A quantile of a weighted sample: walk the cumulative weight to ``q``.

    This is what Stata's box plot shows for weighted data. Replicating an observation by its rounded
    weight gives a different answer when the weights are large -- MEASURED on nsw_dw + cps_controls,
    the matched control median is 0.2565 by this rule against 0.4500 by replication and 0.1239
    unweighted, and the reference figure matches 0.2565.
    """

    order = np.argsort(values, kind="stable")
    ordered = np.asarray(values, dtype=float)[order]
    ordered_weights = np.asarray(weights, dtype=float)[order]
    total = float(ordered_weights.sum())
    if total <= 0.0:
        return float("nan")
    cumulative = np.cumsum(ordered_weights) / total
    return float(np.interp(q, cumulative, ordered))


def _weighted_box(axis, values: np.ndarray, weights: np.ndarray, position: float) -> None:
    """One weighted box: quartiles from the weighted distribution, whiskers at 1.5 IQR."""

    series = np.asarray(values, dtype=float)
    mass = np.asarray(weights, dtype=float)
    keep = mass > 0.0
    series, mass = series[keep], mass[keep]
    if series.size == 0:
        return
    q1 = _weighted_quantile(series, mass, 0.25)
    q2 = _weighted_quantile(series, mass, 0.50)
    q3 = _weighted_quantile(series, mass, 0.75)
    # 1.5-IQR FENCES with the outside values drawn as points -- Stata's box plot, not whiskers to the
    # extremes. MEASURED on the raw control here: q1 0.000013, q3 0.001847, IQR 0.001834, so the upper
    # fence is 0.004599 while the maximum is 0.488390. Nearly every control above the fence becomes a
    # plotted point, which is the dense vertical band the reference figure shows.
    spread = q3 - q1
    fence_low, fence_high = q1 - 1.5 * spread, q3 + 1.5 * spread
    inside = (series >= fence_low) & (series <= fence_high)
    low_whisker = float(series[inside].min()) if inside.any() else q1
    high_whisker = float(series[inside].max()) if inside.any() else q3

    from matplotlib.patches import Rectangle

    axis.add_patch(
        Rectangle((position - 0.25, q1), 0.5, q3 - q1, fill=False, linewidth=1.0)
    )
    axis.plot([position - 0.25, position + 0.25], [q2, q2], linewidth=1.0)
    axis.plot([position, position], [low_whisker, q1], linewidth=1.0)
    axis.plot([position, position], [q3, high_whisker], linewidth=1.0)
    axis.plot([position - 0.12, position + 0.12], [low_whisker, low_whisker], linewidth=1.0)
    axis.plot([position - 0.12, position + 0.12], [high_whisker, high_whisker], linewidth=1.0)

    # The values beyond the fences, as points. Their density is what the reference figure shows as a
    # solid band running from the box up to the maximum.
    outside = ~inside
    if outside.any():
        axis.plot(
            np.full(int(outside.sum()), position),
            series[outside],
            linestyle="none",
            marker="o",
            markersize=2.0,
            markeredgewidth=0.0,
        )


def tebalance_box(
    treatment: Any,
    covariates: Any = None,
    *,
    match_weights: Any = None,
    names: Sequence[str] | None = None,
    variable: Any = None,
    title: str | None = None,
    plot: bool = True,
):
    """``tebalance box [varlist]`` balance plot; Stata ``tebalance box``.

    Two panels (Raw, Matched), each a control box and a treated box. Without
    ``variable`` the plotted series is the propensity score, as Stata does
    when no varlist is named. The Raw panel is unweighted; the Matched panel
    applies the control-side match weights.

    Parameters
    ----------
    treatment : Any
        Treatment indicator (0/1), or a :class:`westata.PsmatchResults` from
        which the arm, score and weights are reused.
    covariates : Any, optional
        Covariate matrix (one column per covariate), or reuse from the result.
    match_weights : Any, optional
        Control-side matching weights; when given, ``variable`` must name a
        covariate (the propensity score needs a result that carries it).
    names : sequence of str, optional
        Labels for the covariate columns; reused from the result when omitted.
    variable : Any, optional
        Which covariate to plot; ``None`` plots the propensity score.
    title : str, optional
        Figure suptitle; defaults to ``"Balance plot"``.
    plot : bool, default=True
        When ``True`` return ``(figure, axes)``; when ``False`` return a dict
        ``{"label", "panels"}`` with the Raw/Matched series.

    Returns
    -------
    tuple or dict
        ``(figure, axes)`` when ``plot=True``, otherwise the panel data dict.

    Raises
    ------
    ConsistencyError
        ``variable`` is missing where required, is not among ``names``, or the
        series/weights lengths disagree with ``treatment``.

    See Also
    --------
    tebalance_density : Kernel-density version of this balance plot.
    teoverlap : Propensity-score distribution by arm.

    Notes
    -----
    Corresponds to Stata's ``tebalance box [varlist]``, which announces
    "refitting the model using the generate() option". Both panels share one
    y scale, as in the reference figure. Quartiles are weighted for the
    Matched panel; values beyond the 1.5-IQR fences are drawn as points.
    MEASURED against captured StataNow 19.5 output on nsw_dw.dta.

    Examples
    --------
    Pseudocode (not executed)::

        fig, axes = tebalance_box(result)
        data = tebalance_box(result, variable="education", plot=False)
        fig, axes = tebalance_box(treat, X, match_weights=w, variable="age")
        # Stata: tebalance box education
    """

    if match_weights is not None:
        arm = np.asarray(treatment, dtype=float).reshape(-1)
        if variable is None:
            raise ConsistencyError(
                "tebalance: the propensity score needs a PsmatchResults; pass one, or name a "
                "covariate with variable="
            )
        series, label = _covariate_block(covariates, names, variable)
        weights = np.asarray(match_weights, dtype=float).reshape(-1)
    else:
        arm, series, label, weights = _resolve_series(treatment, covariates, names, variable)

    low, high = _arm_labels(arm, None, None)
    used = weights > 0.0
    panels = {
        "Raw": (series[arm == low], series[arm == high]),
        "Matched": (series[used & (arm == low)], series[arm == high]),
    }
    if not plot:
        return {"label": label, "panels": panels}

    figure, axes = make_axes(1, 2, figsize=(9.0, 4.5))
    for axis, heading in zip(axes, panels):
        # RAW IS UNWEIGHTED. The reuse weights exist only because of the matching, so applying them
        # to the Raw panel would make the pre-match sample look already balanced -- which is exactly
        # how an earlier version broke the comparison.
        if heading == "Matched":
            control_mass = weights[arm == low]
        else:
            control_mass = np.ones(int((arm == low).sum()))
        _weighted_box(axis, series[arm == low], control_mass, 0.0)
        _weighted_box(axis, series[arm == high], np.ones(int((arm == high).sum())), 1.0)
        axis.set_xticks([0.0, 1.0])
        axis.set_xticklabels(["control", "treated"])
        axis.set_title(heading)
        axis.set_ylabel(label)    # Both panels carry the SAME y scale, as the reference figure does: the Matched panel's control
    # subset sits near zero while the Raw one spans the full range, and letting matplotlib autoscale
    # each panel separately made the two tick sets disagree.
    pooled = np.concatenate([values for pair in panels.values() for values in pair])
    if pooled.size:
        low_edge = float(np.nanmin(pooled))
        high_edge = float(np.nanmax(pooled))
        if high_edge > low_edge:
            margin = 0.05 * (high_edge - low_edge)
            for axis in axes:
                axis.set_ylim(low_edge - margin, high_edge + margin)
    figure.suptitle("Balance plot" if title is None else title)
    return figure, axes


def tebalance_density(
    treatment: Any,
    covariates: Any = None,
    *,
    match_weights: Any = None,
    names: Sequence[str] | None = None,
    variable: Any = None,
    title: str | None = None,
    plot: bool = True,
):
    """``tebalance density [varlist]`` balance plot; Stata ``tebalance density``.

    Two panels (Raw, Matched), each a control and a treated Gaussian kernel
    density. Both panels share the y axis (Density) and the x axis (the
    plotted series' name), as in the reference figure. The Raw panel is
    unweighted; the Matched panel applies the control-side match weights.

    Parameters
    ----------
    treatment : Any
        Treatment indicator (0/1), or a :class:`westata.PsmatchResults` from
        which the arm, score and weights are reused.
    covariates : Any, optional
        Covariate matrix (one column per covariate), or reuse from the result.
    match_weights : Any, optional
        Control-side matching weights; when given, ``variable`` must name a
        covariate.
    names : sequence of str, optional
        Labels for the covariate columns; reused from the result when omitted.
    variable : Any, optional
        Which covariate to plot; ``None`` plots the propensity score.
    title : str, optional
        Figure suptitle; defaults to ``"Balance plot"``.
    plot : bool, default=True
        When ``True`` return ``(figure, axes)``; when ``False`` return a dict
        ``{"label", "panels"}`` with the Raw/Matched series.

    Returns
    -------
    tuple or dict
        ``(figure, axes)`` when ``plot=True``, otherwise the panel data dict.

    Raises
    ------
    ConsistencyError
        ``variable`` is missing where required, is not among ``names``, or the
        series/weights lengths disagree with ``treatment``.

    See Also
    --------
    tebalance_box : Box-plot version of this balance plot.
    teoverlap : Propensity-score distribution by arm.

    Notes
    -----
    Corresponds to Stata's ``tebalance density [varlist]``, which announces
    "refitting the model using the generate() option". Densities use a
    Gaussian kernel (Stata's ``kdensity`` default), weighted for the Matched
    panel; both panels share one x and y range. MEASURED against captured
    StataNow 19.5 output on nsw_dw.dta.

    Examples
    --------
    Pseudocode (not executed)::

        fig, axes = tebalance_density(result, variable="education")
        data = tebalance_density(treat, X, match_weights=w, plot=False)
        # Stata: tebalance density education
    """

    if match_weights is not None:
        arm = np.asarray(treatment, dtype=float).reshape(-1)
        if variable is None:
            raise ConsistencyError(
                "tebalance: the propensity score needs a PsmatchResults; pass one, or name a "
                "covariate with variable="
            )
        series, label = _covariate_block(covariates, names, variable)
        weights = np.asarray(match_weights, dtype=float).reshape(-1)
    else:
        arm, series, label, weights = _resolve_series(treatment, covariates, names, variable)

    low, high = _arm_labels(arm, None, None)
    used = weights > 0.0
    panels = {
        "Raw": (series[arm == low], series[arm == high]),
        "Matched": (series[used & (arm == low)], series[arm == high]),
    }
    if not plot:
        return {"label": label, "panels": panels}

    figure, axes = make_axes(1, 2, figsize=(9.0, 4.5))
    control_rows = arm == low
    treated_rows = arm == high
    for axis, heading in zip(axes, panels):
        # RAW IS UNWEIGHTED, for the same reason as the box plot: the reuse weights exist only
        # because of the matching, so using them on the Raw panel would draw an already-balanced
        # picture and hide what the comparison is for.
        if heading == "Matched":
            control_mass = weights[control_rows]
        else:
            control_mass = np.ones(int(control_rows.sum()))
        _kernel_density(axis, series[control_rows], "control", control_mass)
        _kernel_density(
            axis, series[treated_rows], "treated", np.ones(int(treated_rows.sum()))
        )
        axis.set_title(heading)
        axis.set_xlabel(label)
        axis.legend(loc="best", frameon=False, fontsize=8)
    axes[0].set_ylabel("Density")

    # One x range and one y range for both panels, as the reference figure has. Without this each
    # panel autoscales to its own subset and the two grids do not line up.
    pooled = np.concatenate([values for pair in panels.values() for values in pair])
    if pooled.size and float(np.ptp(pooled)) > 0.0:
        for axis in axes:
            axis.set_xlim(float(np.nanmin(pooled)), float(np.nanmax(pooled)))
    top = max(
        (axis.get_ylim()[1] for axis in axes if axis.get_ylim()[1] > 0.0),
        default=None,
    )
    if top is not None:
        for axis in axes:
            axis.set_ylim(0.0, top)
    figure.suptitle("Balance plot" if title is None else title)
    return figure, axes
