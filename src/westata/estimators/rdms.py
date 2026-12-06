"""Stata's ``rdms`` -- RD with multiple cutoffs that define a RANGE of treatment.

TRANSCRIBED FROM ``rdmulti/rdms.ado``. Where ``rdmc`` treats each cutoff as a separate threshold,
``rdms`` handles the case where treatment applies BETWEEN two cutoffs (a band), so the running variable
has to be folded onto a single scale before a local-polynomial fit makes sense.

THE FOLDING. The ado builds two auxiliary variables:

    range_c = left_cutoff  - cvar        distance to the band's left edge
    range_t = right_cutoff - cvar        distance to the band's right edge

and the estimation then runs on the observation's distance to the NEAREST band boundary, so that units
just inside the band and just outside it are comparable. That is what makes a single RD coefficient
interpretable when the design has an interval rather than a point.

This mirrors ``rdmc``'s ``rv_norm = x - cvar`` step, one level up.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from westata.estimators.rdrobust import RDRobust
from westata.errors import ConsistencyError


class RDMSResults:
    """Outcome of ``rdms``: the folded estimate, its error, and the band that defined it."""

    def __init__(
        self,
        *,
        estimate: float,
        standard_error: float,
        left_cutoff: float,
        right_cutoff: float,
        bandwidth: float,
        nobs: int,
        nobs_effective: int,
        order: int,
        kernel: str,
    ) -> None:
        self.estimate = estimate
        self.standard_error = standard_error
        self.left_cutoff = left_cutoff
        self.right_cutoff = right_cutoff
        self.bandwidth = bandwidth
        self.nobs = nobs
        self.nobs_effective = nobs_effective
        self.order = order
        self.kernel = kernel

    def to_dict(self) -> dict:
        """The estimate and the design that produced it."""

        return {
            "estimate": self.estimate,
            "standard_error": self.standard_error,
            "left_cutoff": self.left_cutoff,
            "right_cutoff": self.right_cutoff,
            "bandwidth": self.bandwidth,
            "nobs": self.nobs,
            "nobs_effective": self.nobs_effective,
            "order": self.order,
            "kernel": self.kernel,
        }

    def to_frame(self) -> "pd.DataFrame":
        """A single-row frame, for symmetry with the other result objects."""

        return pd.DataFrame([self.to_dict()])

    def __str__(self) -> str:
        return "\n".join(
            [
                "",
                "RD estimates with multiple cutoffs (range design)",
                "",
                f"Band              = [{self.left_cutoff:.3f}, {self.right_cutoff:.3f}]",
                f"Estimate          = {self.estimate:.4f}",
                f"Std. Err.         = {self.standard_error:.4f}",
                f"Bandwidth         = {self.bandwidth:.4f}",
                f"Obs               = {self.nobs}",
                f"Effective obs     = {self.nobs_effective}",
            ]
        )


def rdms(
    response,
    running,
    cutoff_variable,
    *,
    order: int = 1,
    kernel: str = "triangular",
    conventional: bool = False,
    bandwidth: float | None = None,
    bias_bandwidth: float | None = None,
) -> RDMSResults:
    """Stata's ``rdms``: RD where treatment applies between two cutoffs.

    ``cutoff_variable`` is either the per-observation LEFT cutoff or a ``(left, right)`` pair of
    scalars. The running variable is folded onto the distance from the nearer boundary, which is what
    lets one coefficient describe a band.
    """
    # `conventional` is honoured below, where each band's rdrobust fit is read: rdms.ado 534-537 shows
    # b_bc = e(tau_bc) and b_cl = e(tau_cl), exactly like rdmc.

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

    values = np.asarray(cutoff_variable, dtype=float).reshape(-1)
    if values.size == 2:
        left_cutoff, right_cutoff = float(values[0]), float(values[1])
        band_left = np.full(y.size, left_cutoff)
        band_right = np.full(y.size, right_cutoff)
    elif values.size == y.size:
        # the column encodes the left edge; the right edge is the next distinct value
        distinct = np.unique(values)
        if distinct.size < 2:
            raise ValueError("cutoff variable must define at least one band")
        left_cutoff, right_cutoff = float(distinct[0]), float(distinct[-1])
        band_left = values
        band_right = np.where(
            values == left_cutoff, right_cutoff, values
        )
    else:
        raise ValueError(
            "cutoff_variable must be a (left, right) pair or one value per observation"
        )

    # fold: distance to the nearest boundary, signed so that inside the band is positive
    distance_left = x - band_left
    distance_right = band_right - x
    inside = (distance_left >= 0) & (distance_right >= 0)
    folded = np.where(inside, np.minimum(distance_left, distance_right), -np.minimum(
        np.abs(distance_left), np.abs(distance_right)
    ))

    result = RDRobust(
        y, folded, cutoff=0.0, order=order, kernel=kernel,
        bandwidth=bandwidth, bias_bandwidth=bias_bandwidth,
    ).fit()

    # rdms.ado 534-537: b_bc = e(tau_bc) by default, b_cl = e(tau_cl) with `conventional`.
    chosen = result.tau if conventional else result.tau_bc
    if chosen is None:
        raise ConsistencyError(
            "rdms: the bias-corrected estimate (b_bc) could not be formed, and it is what Stata reports "
            "by default; pass conventional=True for the uncorrected b_cl"
        )

    return RDMSResults(
        estimate=float(chosen),
        standard_error=float(result.se),
        left_cutoff=left_cutoff,
        right_cutoff=right_cutoff,
        bandwidth=float(result.bandwidth),
        nobs=int(result.nobs),
        nobs_effective=int(result.nobs_effective_left + result.nobs_effective_right),
        order=int(order),
        kernel=kernel,
    )

class RDMS:
    """Class form of :func:`rdms` (R2.7).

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
        conventional: bool = False,
        bandwidth: float | None = None,
        bias_bandwidth: float | None = None,
    ) -> None:
        self._data = data
        self._response = response
        self._running = running
        self._cutoff_variable = cutoff_variable
        self._options = {
            "order": order,
            "kernel": kernel,
            "conventional": conventional,
            "bandwidth": bandwidth,
            "bias_bandwidth": bias_bandwidth,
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

        return rdms(
            self._response,
            self._running,
            self._cutoff_variable,
            **self._options,
        )
