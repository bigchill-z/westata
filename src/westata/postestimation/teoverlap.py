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
    """The data behind ``teoverlap``: the propensity score split by treatment arm."""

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
    propensity_score:
        The fitted score, e.g. ``result.propensity_score``.
    treatment:
        The 0/1 treatment indicator.
    ptlevel:
        Which arm to highlight (Stata's ``ptlevel()``).
    plot:
        When True (default) return ``(figure, axes)``; when False return the :class:`OverlapTable`
        so the numbers can be read without a graphics backend.

    Returns
    -------
    OverlapTable or (figure, axes)
    """

    score = np.asarray(propensity_score, dtype=float).reshape(-1)
    arm = np.asarray(treatment).reshape(-1)
    if score.size != arm.size:
        raise ConsistencyError(
            "teoverlap: propensity_score and treatment must have the same length"
        )
    low, high = _arm_labels(arm, control, ptlevel)

    # ORIENTATION. MEASURED in one Stata session on nsw_dw (`atet nn(4) gen(m)`):
    #     predict p, ps tlevel(1)  treat=0 .400103349  treat=1 .437692600   == P(treat = 1)
    #     predict p, ps            treat=0 .599896651  treat=1 .562307400   == P(treat = 0)
    # `teoverlap` draws the DEFAULT series -- P(treat = control) -- while the estimator's
    # `propensity_score` is P(treated). `ptlevel()` only picks the arm to highlight, so the flip is
    # unconditional.
    score = 1.0 - score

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
    bins = int(np.clip(np.sqrt(score.size), 10, 40))
    axes.hist(control_values, bins=bins, alpha=0.55, density=True, label=f"treat = {low:g}")
    axes.hist(treated_values, bins=bins, alpha=0.55, density=True, label=f"treat = {high:g}")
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


def tebalance_box(
    treatment: Any,
    covariates: Any,
    *,
    match_weights: Any = None,
    names: Sequence[str] | None = None,
    variable: Any = None,
    title: str | None = None,
    plot: bool = True,
):
    """Stata's ``tebalance box [varlist]``: covariate spread before and after matching."""

    arm = np.asarray(treatment).reshape(-1)
    values, label = _covariate_block(covariates, names, variable)
    low, high = _arm_labels(arm, None, None)

    if match_weights is None:
        weights = np.ones(arm.size, dtype=float)
    else:
        weights = np.asarray(match_weights, dtype=float).reshape(-1)
        if weights.size != arm.size:
            raise ConsistencyError(
                "tebalance: match_weights must have one entry per observation"
            )

    raw_treated = values[arm == high]
    raw_control = values[arm == low]
    used = weights > 0.0
    matched_control = values[used & (arm == low)]

    data = {
        "label": label,
        "raw_treated": raw_treated,
        "raw_control": raw_control,
        "matched_control": matched_control,
    }
    if not plot:
        return data

    figure, axes = make_figure()
    axes.boxplot(
        [raw_control, raw_treated, matched_control],
        tick_labels=["raw control", "raw treated", "matched control"],
    )
    axes.set_title(label if title is None else title)
    axes.set_ylabel(label)
    return figure, axes


def tebalance_density(
    treatment: Any,
    covariates: Any,
    *,
    match_weights: Any = None,
    names: Sequence[str] | None = None,
    variable: Any = None,
    title: str | None = None,
    plot: bool = True,
):
    """Stata's ``tebalance density [varlist]``: covariate density before and after matching."""

    arm = np.asarray(treatment).reshape(-1)
    values, label = _covariate_block(covariates, names, variable)
    low, high = _arm_labels(arm, None, None)

    if match_weights is None:
        weights = np.ones(arm.size, dtype=float)
    else:
        weights = np.asarray(match_weights, dtype=float).reshape(-1)
        if weights.size != arm.size:
            raise ConsistencyError(
                "tebalance: match_weights must have one entry per observation"
            )

    used = weights > 0.0
    groups = {
        "raw treated": values[arm == high],
        "raw control": values[arm == low],
        "matched control": values[used & (arm == low)],
    }
    if not plot:
        return {"label": label, **groups}

    figure, axes = make_figure()
    for name, sample in groups.items():
        if sample.size >= 2:
            axes.hist(sample, bins=int(np.clip(np.sqrt(sample.size), 6, 30)),
                      alpha=0.45, density=True, label=name)
    axes.set_title(label if title is None else title)
    axes.set_xlabel(label)
    axes.set_ylabel("Density")
    axes.legend(loc="best", frameon=False)
    return figure, axes
