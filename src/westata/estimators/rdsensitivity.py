"""Stata's ``rdsensitivity`` -- how sensitive is the RD conclusion to the window and the null?

TRANSCRIBED FROM ``rdlocrand/rdsensitivity.ado``. The command is a GRID: for every window in
``wlist`` crossed with every hypothesised effect in ``tlist``, it runs the randomization test of
``H0: tau = t`` and records the p-value. Reading the table down a column shows how the conclusion
depends on the window; reading across a row shows which effects the data can rule out.

DEFAULTS, both of which matter for reproducing Stata:
    wlist   the windows from ``rdwinselect``, if not given
    tlist   a grid spanning the 95% CI from a regression on the FIRST window, stepped in units of
            (upper-lower)/10 rounded to 0.01 -- see the ado's "Default tlist" block

The CI half of the output comes from ``rdrbounds``: the set of ``t`` NOT rejected at level ``alpha``.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

from westata.estimators.rdrandinf import rdrandinf
from westata.estimators.rdwinselect import rdwinselect


class RDSensitivityResults:
    """Outcome of ``rdsensitivity``: the window-by-effect p-value grid and the confidence set."""

    def __init__(
        self,
        *,
        windows: list[float],
        effects: list[float],
        pvalues: list[list[float]],
        ci: tuple[float, float] | None,
        ci_level: float,
        reps: int,
        order: int,
    ) -> None:
        self.windows = windows
        self.effects = effects
        self.pvalues = pvalues
        self.ci = ci
        self.ci_level = ci_level
        self.reps = reps
        self.order = order

    def to_dict(self) -> dict:
        """The grid plus the confidence set."""

        return {
            "windows": list(self.windows),
            "effects": list(self.effects),
            "pvalues": [list(row) for row in self.pvalues],
            "ci_lower": self.ci[0] if self.ci else None,
            "ci_upper": self.ci[1] if self.ci else None,
            "ci_level": self.ci_level,
            "reps": self.reps,
            "order": self.order,
        }

    def to_frame(self) -> "pd.DataFrame":
        """One row per (window, effect) pair -- long form, which is what plots want."""

        rows = []
        for window_index, window in enumerate(self.windows):
            for effect_index, effect in enumerate(self.effects):
                rows.append(
                    {
                        "window": window,
                        "effect": effect,
                        "pvalue": self.pvalues[window_index][effect_index],
                    }
                )
        return pd.DataFrame(rows)

    def __str__(self) -> str:
        header = "Window".rjust(10) + "".join(f"{effect:>9.2f}" for effect in self.effects)
        lines = [
            "",
            "Sensitivity to window and treatment effect",
            "",
            header,
            "-" * len(header),
        ]
        for window_index, window in enumerate(self.windows):
            row = f"{window:>10.4f}"
            for pvalue in self.pvalues[window_index]:
                row += f"{pvalue:>9.3f}" if np.isfinite(pvalue) else f"{'.':>9s}"
            lines.append(row)
        if self.ci is not None:
            lines.append("")
            lines.append(
                f"{self.ci_level:.0%} confidence set for the treatment effect: "
                f"[{self.ci[0]:.4f}, {self.ci[1]:.4f}]"
            )
        return "\n".join(lines)


def rdsensitivity(
    response,
    running,
    *,
    cutoff: float = 0.0,
    windows=None,
    effects=None,
    order: int = 0,
    kernel: str = "uniform",
    reps: int = 1000,
    ci_level: float = 0.95,
    evalat: str = "cutoff",
    statistic: str = "diffmeans",
    vce: str | None = None,
    ci_alpha: float | None = None,
    seed: int | None = None,
) -> RDSensitivityResults:
    """Stata's ``rdsensitivity``: a grid of randomization p-values over windows and null effects.

    ``windows=None`` derives the window list from ``rdwinselect``, as Stata does. ``effects=None``
    builds the default grid from the 95% CI on the first window.
    """
    if evalat not in {"cutoff", "means"}:
        raise ValueError(f"evalat must be 'cutoff' or 'means'; got {evalat!r}")
    if kernel not in {"triangular", "epanechnikov", "uniform"}:
        raise ValueError(f"unknown kernel {kernel!r}")

    if vce is not None:
        chosen = str(vce).strip().lower()
        if chosen not in {"hc1", "hc2", "hc3"}:
            # Stata's own error, measured: `rdsensitivity y x, ..., vce(jackknife)` ->
            # "vce must be hc1, hc2, or hc3". The package's jackknife default does NOT apply here.
            raise ValueError(
                f"rdsensitivity: vce must be hc1, hc2, or hc3; got {vce!r}. "
                "Stata rejects vce(jackknife) here with the same message."
            )
        if int(order) > 0:
            # MEASURED to matter only in the polynomial case: p(1) with vce(hc1)/hc2/hc3 gives
            # 6.967e-10 / 7.505e-10 / 1.367e-09 on the reference fixture, so the choice changes the
            # result by up to 2x. rdsensitivity.ado line 252 forwards it to rdrandinf, which uses it for
            # the large-sample standard error.
            raise NotImplementedError(
                f"rdsensitivity: vce={chosen!r} is not implemented for order>0. It is NOT cosmetic there: "
                "p(1) with vce(hc1)/hc2/hc3 yields 6.967e-10 / 7.505e-10 / 1.367e-09 on the reference "
                "fixture, a factor of two. rdsensitivity.ado line 252 forwards it to rdrandinf for the "
                "large-sample standard error, and line 369 reports it back only when p>0. With the "
                "default p=0 the value is inert (randomization inference has no variance estimator), "
                "which is why the option is accepted and ignored in that case."
            )
        # p == 0: accepted and ignored, exactly as Stata does. rdsensitivity.ado line 31 passes it to
        # rdlocrand_inference, which does not use it for randomization inference; line 369 reports it
        # back only when p>0.
    if ci_alpha is not None:
        # Stata names the alpha; this package names the level. Accept either, but not both.
        if ci_level != 0.95:
            raise ValueError("pass either ci_level or ci_alpha, not both")
        ci_level = 1.0 - float(ci_alpha)
    if statistic not in {"diffmeans", "ksmirnov", "ranksum"}:
        raise ValueError(
            f"unknown statistic {statistic!r}; expected diffmeans, ksmirnov or ranksum"
        )


    y = np.asarray(response, dtype=float).reshape(-1)
    x = np.asarray(running, dtype=float).reshape(-1)
    keep = np.isfinite(y) & np.isfinite(x)
    y, x = y[keep], x[keep]
    # `evalat(means)` evaluates the running variable at the within-window means on each side instead of
    # at the cutoff (rdrbounds.ado 163-169). But rdrandinf.ado line 426 reads evall/evalr ONLY inside
    # `if p>0`: at p=0 there is no polynomial to evaluate, so the option has no effect at all. Honour
    # that -- shifting unconditionally made order=0 respond, which Stata does not.
    if evalat == "means" and int(order) > 0:
        treated_side = x > 0.0
        left_mean = float(x[~treated_side].mean()) if (~treated_side).any() else 0.0
        right_mean = float(x[treated_side].mean()) if treated_side.any() else 0.0
        _evaluation_point = 0.5 * (left_mean + right_mean)
    else:
        _evaluation_point = 0.0
    x = x - float(cutoff) - _evaluation_point

    if windows is None:
        selection = rdwinselect(x, cutoff=0.0, reps=min(reps, 500), seed=seed)
        window_list = [abs(left) for left, _ in selection.windows]
    else:
        window_list = [abs(float(value)) for value in np.atleast_1d(windows)]

    first = window_list[0]
    if effects is None:
        inside = np.abs(x) <= first
        design = np.column_stack([(x[inside] >= 0).astype(float), np.ones(int(inside.sum()))])
        coefficients, *_ = np.linalg.lstsq(design, y[inside], rcond=None)
        residual = y[inside] - design @ coefficients
        gram_inverse = np.linalg.pinv(design.T @ design)
        leverage = np.einsum("ij,jk,ik->i", design, gram_inverse, design)
        meat = design.T @ ((residual**2 / np.clip(1 - leverage, 1e-12, None))[:, None] * design)
        errors = np.sqrt(np.maximum(np.diag(gram_inverse @ meat @ gram_inverse), 0.0))
        estimate = float(coefficients[0])
        lower = round(estimate - 1.96 * float(errors[0]), 2)
        upper = round(estimate + 1.96 * float(errors[0]), 2)
        step = round((upper - lower) / 10.0, 2)
        if step <= 0:
            step = 0.01
        count = int(round((upper - lower) / step)) + 1
        effect_list = [round(lower + step * index, 10) for index in range(max(count, 1))]
    else:
        effect_list = [float(value) for value in np.atleast_1d(effects)]

    grid: list[list[float]] = []
    for window in window_list:
        row: list[float] = []
        for effect in effect_list:
            try:
                result = rdrandinf(
                    y,
                    x,
                    cutoff=0.0,
                    window=(-window, window),
                    order=order,
                    kernel=kernel,
                    reps=reps,
                    nulltau=effect,
                    seed=seed,
                )
                row.append(
                    result.randomization_pvalue
                    if result.randomization_pvalue is not None
                    else float(result.asymptotic_pvalue)
                )
            except ValueError:
                row.append(float("nan"))
        grid.append(row)

    # the confidence set: effects NOT rejected at 1-ci_level, read off the first window's row
    alpha = 1.0 - float(ci_level)
    accepted = [
        effect
        for effect, pvalue in zip(effect_list, grid[0])
        if np.isfinite(pvalue) and pvalue > alpha
    ]
    ci = (min(accepted), max(accepted)) if accepted else None

    return RDSensitivityResults(
        windows=window_list,
        effects=effect_list,
        pvalues=grid,
        ci=ci,
        ci_level=float(ci_level),
        reps=int(reps),
        order=int(order),
    )
