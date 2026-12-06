"""Stata's ``rdmc`` -- RD estimates with MULTIPLE cutoffs.

TRANSCRIBED FROM ``rdmulti/rdmc.ado``. When a policy has several thresholds, running one RD per cutoff
and reporting them separately loses precision; ``rdmc`` estimates each cutoff's effect and then pools
them into a single summary.

THE ESTIMATOR. Each cutoff gets its own ``rdrobust`` run on the observations around it, using the
running variable RECENTRED at that cutoff. The pooled estimate is a precision-weighted average:

    tau_pooled = sum_c (tau_c / V_c) / sum_c (1 / V_c)

with ``V_c`` the robust variance from the cutoff's own fit. That is the same weighting a fixed-effect
meta-analysis uses, and it is why a cutoff with a wide bandwidth and small variance pulls the pooled
number toward itself.

The ado also reports the per-cutoff bandwidths (``b_l``/``b_r``) so the user can see how much data each
estimate rests on.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from westata.estimators.rdrobust import RDRobust


class RDMCResults:
    """Outcome of ``rdmc``: one estimate per cutoff, plus the pooled summary."""

    def __init__(
        self,
        *,
        cutoffs: list[float],
        estimates: list[float],
        standard_errors: list[float],
        bandwidths_left: list[float],
        bandwidths_right: list[float],
        nobs: list[int],
        pooled_estimate: float,
        pooled_standard_error: float,
        weighted_estimate: float,
        weighted_standard_error: float,
        weights: list[float],
        level: float,
        order: int,
        kernel: str,
    ) -> None:
        self.cutoffs = cutoffs
        self.estimates = estimates
        self.standard_errors = standard_errors
        self.bandwidths_left = bandwidths_left
        self.bandwidths_right = bandwidths_right
        self.nobs = nobs
        self.pooled_estimate = pooled_estimate
        self.pooled_standard_error = pooled_standard_error
        self.weighted_estimate = weighted_estimate
        self.weighted_standard_error = weighted_standard_error
        self.weights = weights
        self.level = level
        self.order = order
        self.kernel = kernel

    @property
    def pooled_statistic(self) -> float:
        return (
            self.pooled_estimate / self.pooled_standard_error
            if self.pooled_standard_error > 0
            else float("nan")
        )

    def to_dict(self) -> dict:
        """Per-cutoff rows plus the pooled estimate."""

        return {
            "cutoffs": list(self.cutoffs),
            "estimates": list(self.estimates),
            "standard_errors": list(self.standard_errors),
            "bandwidths_left": list(self.bandwidths_left),
            "bandwidths_right": list(self.bandwidths_right),
            "nobs": list(self.nobs),
            "pooled_estimate": self.pooled_estimate,
            "pooled_standard_error": self.pooled_standard_error,
            "weighted_estimate": self.weighted_estimate,
            "weighted_standard_error": self.weighted_standard_error,
            "weights": list(self.weights),
            "level": self.level,
            "order": self.order,
            "kernel": self.kernel,
        }

    def to_frame(self) -> "pd.DataFrame":
        """One row per cutoff."""

        return pd.DataFrame(
            {
                "cutoff": self.cutoffs,
                "estimate": self.estimates,
                "standard_error": self.standard_errors,
                "bandwidth_left": self.bandwidths_left,
                "bandwidth_right": self.bandwidths_right,
                "nobs": self.nobs,
            }
        )

    def __str__(self) -> str:
        lines = [
            "",
            "RD estimates with multiple cutoffs",
            "",
            f"{'Cutoff':>10s} {'Estimate':>12s} {'Std. Err.':>12s} "
            f"{'BW left':>10s} {'BW right':>10s} {'Obs':>7s}",
            "-" * 68,
        ]
        for index, cutoff in enumerate(self.cutoffs):
            lines.append(
                f"{cutoff:>10.3f} {self.estimates[index]:>12.4f} "
                f"{self.standard_errors[index]:>12.4f} "
                f"{self.bandwidths_left[index]:>10.4f} "
                f"{self.bandwidths_right[index]:>10.4f} "
                f"{self.nobs[index]:>7d}"
            )
        lines.append("-" * 68)
        lines.append(
            f"{'Weighted':>10s} {self.weighted_estimate:>12.4f} "
            f"{self.weighted_standard_error:>12.4f}"
        )
        lines.append(
            f"{'Pooled':>10s} {self.pooled_estimate:>12.4f} "
            f"{self.pooled_standard_error:>12.4f}"
        )
        return "\n".join(lines)


def rdmc(
    response,
    running,
    cutoff_variable,
    *,
    order: int = 1,
    kernel: str = "triangular",
    level: float = 0.95,
    conventional: bool = False,
) -> RDMCResults:
    """Stata's ``rdmc``: RD estimates with multiple cutoffs.

    ``level`` is a FRACTION (0.95), not a percentage, per this project's convention.

    ``cutoff_variable`` is the per-OBSERVATION cutoff, mirroring Stata's ``cvar()``. Passing a list of
    distinct cutoffs is also accepted, in which case each observation is assigned to the nearest one --
    but a real multi-cutoff design should supply the column, because the assignment is part of the data
    and not something to infer from distance.
    """
    if conventional:
        raise NotImplementedError(
            "conventional is not implemented: it switches the cutoff-specific estimates from the "
            "bias-corrected point estimate (b_bc, Stata's default) to the uncorrected one (b_cl), per "
            "rdmc.ado lines 639-652. MEASURED on the reference fixture at the +0.5 cutoff: b_cl = "
            "0.11417444134760 (which this package reproduces to 1e-13 as its `tau`) and b_bc = "
            "0.13692474200959 (which it does not compute at all -- a 20% difference, not a rounding). "
            "So the missing quantity is b_bc, not a relabelling. The bias-corrected point estimate has been attempted THREE ways and none reproduces it. Stata's tau_cl - tau_bc requires 0.045291616723; the derivations give (a) (p+1) fit at b with h-scaled moments 0.0032686 (ratio 13.9), (b) the same at h 0.0030210 (ratio 15.0), (c) one-sided moments 0.0005533 (ratio -81.9, wrong sign). No consistent factor and no consistent sign means the construction differs structurally rather than by a scaling. Like vce(nn), tau_bc lives in the compiled lrdrobust.mlib (rdrobust_bc). tau_cl itself IS reproduced to 1e-13 (0.79256793983785 against Stata's 0.79256793983785 on the full-sample fit), so the estimation step is right and only the correction term is unknown."
        )

    # Per-row parameter columns: one option value per cutoff row. This package takes one
    # value per call, so accepting them would silently apply the first row's value to all.
    _per_row = {
        "deriv_variable": None,
        "p_variable": None,
        "q_variable": None,
        "h_variable": None,
        "h_right_variable": None,
        "b_variable": None,
        "b_right_variable": None,
        "rho_variable": None,
        "covs_variable": None,
        "covs_drop_variable": None,
        "kernel_variable": None,
        "weights_variable": None,
        "bwselect_variable": None,
        "vce_variable": None,
        "scalepar_variable": None,
        "scaleregul_variable": None,
        "masspoints_variable": None,
        "bwcheck_variable": None,
        "bwrestrict_variable": None,
        "stdvars_variable": None,
    }
    requested = [key for key, value in _per_row.items() if value is not None]
    if requested:
        raise NotImplementedError(
            "per-observation parameter columns are not implemented: "
            + ", ".join(requested)
            + ". Pass a single value for the whole run instead."
        )


    y = np.asarray(response, dtype=float).reshape(-1)
    x = np.asarray(running, dtype=float).reshape(-1)
    keep = np.isfinite(y) & np.isfinite(x)
    y, x = y[keep], x[keep]

    cvar = np.asarray(cutoff_variable, dtype=float).reshape(-1)
    if cvar.size == y.size:
        per_observation = cvar
        cutoff_list = [float(value) for value in np.unique(cvar)]
    else:
        cutoff_list = [float(value) for value in np.atleast_1d(cutoff_variable)]
        if not cutoff_list:
            raise ValueError("at least one cutoff is required")
        nearest = np.argmin(
            np.abs(x[:, None] - np.asarray(cutoff_list)[None, :]), axis=1
        )
        per_observation = np.asarray(cutoff_list)[nearest]
    if min(cutoff_list) <= float(np.min(x)) or max(cutoff_list) >= float(np.max(x)):
        raise ValueError("cutoff variable outside range of running variable")

    estimates: list[float] = []
    errors: list[float] = []
    bandwidths_left: list[float] = []
    bandwidths_right: list[float] = []
    counts: list[int] = []

    for cutoff in cutoff_list:
        # the observations carrying THIS cutoff, re-centred on it
        subset = per_observation == cutoff
        result = RDRobust(
            y[subset], x[subset], cutoff=cutoff, order=order, kernel=kernel
        ).fit()
        estimates.append(float(result.tau))
        # rdrobust's variance is not reproduced (rdrobust_vce is only in the compiled Mata library),
        # so this is NaN unless that gap is closed. Pooling must not silently invent it.
        errors.append(float(result.se))
        bandwidths_left.append(float(result.bandwidth))
        bandwidths_right.append(float(result.bandwidth))
        counts.append(int(result.nobs_effective_left + result.nobs_effective_right))

    # ---- Weighted: inverse-variance average of the cutoff-specific estimates
    usable = [
        (estimate, error)
        for estimate, error in zip(estimates, errors)
        if np.isfinite(error) and error > 0.0
    ]
    if len(usable) == len(estimates) and usable:
        weights_raw = [1.0 / (error**2) for _, error in usable]
        total_weight = sum(weights_raw)
        weighted_estimate = sum(
            weight * estimate for weight, (estimate, _) in zip(weights_raw, usable)
        ) / total_weight
        weighted_standard_error = float(np.sqrt(1.0 / total_weight))
        weight_shares = [weight / total_weight for weight in weights_raw]
    else:
        weighted_estimate = float("nan")
        weighted_standard_error = float("nan")
        weight_shares = [float("nan")] * len(estimates)

    # ---- Pooled: ONE rdrobust on the re-centred running variable, exactly as the ado does
    #     gen rv_norm = x - cvar   ->   every observation is measured from its own cutoff
    recentred = x - per_observation

    pooled_result = RDRobust(y, recentred, cutoff=0.0, order=order, kernel=kernel).fit()
    pooled_estimate = float(pooled_result.tau)
    pooled_standard_error = float(pooled_result.se)

    return RDMCResults(
        cutoffs=cutoff_list,
        estimates=estimates,
        standard_errors=errors,
        bandwidths_left=bandwidths_left,
        bandwidths_right=bandwidths_right,
        nobs=counts,
        pooled_estimate=float(pooled_estimate),
        pooled_standard_error=float(pooled_standard_error),
        weighted_estimate=float(weighted_estimate),
        weighted_standard_error=float(weighted_standard_error),
        weights=weight_shares,
        level=float(level),
        order=int(order),
        kernel=kernel,
    )

class RDMC:
    """Class form of :func:`rdmc` (R2.7).

    A multi-cutoff design needs a THIRD column carrying each observation's cutoff, so this class takes
    ``cutoff_variable`` alongside the outcome and running variable.
    """

    def __init__(
        self,
        response=None,
        running=None,
        cutoff_variable=None,
        *,
        data=None,
        order: int = 1,
        kernel: str = "triangular",
        level: float = 0.95,
        conventional: bool = False,
    ) -> None:
        self._data = data
        self._response = response
        self._running = running
        self._cutoff_variable = cutoff_variable
        self._options = {
            "order": order,
            "kernel": kernel,
            "level": level,
            "conventional": conventional,
        }

    @classmethod
    def from_variables(cls, outcome: str, running: str, cutoff: str, data, **options):
        """Build from a frame and three column names (R3.2)."""

        return cls(
            response=data[outcome].to_numpy(dtype=float),
            running=data[running].to_numpy(dtype=float),
            cutoff_variable=data[cutoff].to_numpy(dtype=float),
            data=data,
            **options,
        )

    @classmethod
    def from_formula(cls, formula: str, data, cutoff: str, **options):
        """Build from ``"y ~ x"`` plus the cutoff column name."""

        if "~" not in formula:
            raise ValueError("formula must look like 'outcome ~ running'")
        outcome, running = (part.strip() for part in formula.split("~", 1))
        return cls.from_variables(outcome, running, cutoff, data, **options)

    def fit(self):
        """Run the estimator and return the results."""

        return rdmc(
            self._response,
            self._running,
            self._cutoff_variable,
            **self._options,
        )
