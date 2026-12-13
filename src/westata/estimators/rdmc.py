"""Stata's ``rdmc`` -- RD estimates with MULTIPLE cutoffs.

TRANSCRIBED FROM ``rdmulti/rdmc.ado``. When a policy has several thresholds, running one RD per
cutoff and reporting them separately loses precision; ``rdmc`` estimates each cutoff's effect
and then pools them into a single summary.

THE ESTIMATOR. Each cutoff gets its own ``rdrobust`` run on the observations around it, using
the running variable RECENTRED at that cutoff. The pooled estimate is a precision-weighted
average:

    tau_pooled = sum_c (tau_c / V_c) / sum_c (1 / V_c)

with ``V_c`` the robust variance from the cutoff's own fit. That is the same weighting a fixed-effect
meta-analysis uses, and it is why a cutoff with a wide bandwidth and small variance pulls the pooled
number toward itself.

The ado also reports the per-cutoff bandwidths (``b_l``/``b_r``) so the user can see how much data each
estimate rests on.

Notes
-----
Stata correspondence: ``rdmulti/rdmc.ado``; option names ``cvar()`` and ``hvar()`` map to
``cutoff_variable`` and ``bandwidth``. Numerical consistency: the module transcribes the ado's
pooling arithmetic; individual numbers are not claimed to match Stata to any digit count here.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from westata.estimators.rdrobust import RDRobust
from westata.errors import ConsistencyError


class RDMCResults:
    """Outcome of ``rdmc``: one estimate per cutoff, plus the pooled summary (Stata ``rdmc``).

    Attributes
    ----------
    cutoffs : list of float
        The distinct cutoffs, one per row.
    estimates : list of float
        Per-cutoff RD point estimates (``e(tau_cl)`` style).
    standard_errors : list of float
        Per-cutoff standard errors.
    bandwidths_left, bandwidths_right : list of float
        Per-cutoff bandwidths on each side of the cutoff.
    nobs : list of int
        Observations used at each cutoff.
    pooled_estimate, pooled_standard_error : float
        The precision-weighted (fixed-effect meta-analysis) pooled estimate and its SE,
        from Stata's ``e(b)``/``e(V)`` pooled row.
    weighted_estimate, weighted_standard_error : float
        Alternative pooled summary reported by the ado alongside the standard pooled row.
    weights : list of float
        Precision weights ``1 / V_c`` used for the pooled estimate.
    level : float
        Confidence level as a fraction (0.95 == 95%).
    order : int
        Local-polynomial order used at each cutoff.
    kernel : str
        Kernel label (one of ``'triangular'``, ``'uniform'``, ``'epanechnikov'``).
        Enum source: the kernel accepted by ``westata.estimators.rdrobust._rdrobust_impl``.

    See Also
    --------
    rdmc : Compute this result.

    Notes
    -----
    Stata correspondence: ``rdmulti/rdmc.ado``. Numerical consistency: field meanings echo the
    ado's ``e()`` results; no per-number Stata-match claim is made in this class.

    Examples
    --------
    Pseudocode (not executed)::

        res = rdmc(y, x, cvar, level=0.95)   # Stata: rdmc y x, cvar(cvar) level(95)
        res.pooled_estimate, res.estimates
    """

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
        """Per-cutoff rows plus the pooled estimate, as a plain dict (Stata ``rdmc``)."""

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
        """One row per cutoff, as a pandas DataFrame (Stata ``rdmc``)."""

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
    bandwidth: float | list[float] | None = None,
    bias_bandwidth: float | list[float] | None = None,
) -> RDMCResults:
    """Stata's ``rdmc``: RD estimates with multiple cutoffs.

    ``level`` is a FRACTION (0.95), not a percentage, per this project's convention.

    ``cutoff_variable`` is the per-OBSERVATION cutoff, mirroring Stata's ``cvar()``. Passing a list of
    distinct cutoffs is also accepted, in which case each observation is assigned to the nearest one --
    but a real multi-cutoff design should supply the column, because the assignment is part of the data
    and not something to infer from distance.

    ``bandwidth`` is Stata's ``hvar()``: a scalar applies to every cutoff, or a list of length
    ``len(cutoffs)`` gives ONE BANDWIDTH PER CUTOFF. Stata's ``*var`` options are per-cutoff columns, not
    per-observation ones -- ``rdmcplot.ado`` 68-97 requires the variable's non-missing length to equal the
    cutoff count -- so a list is the natural shape here.

    Parameters
    ----------
    response : array_like
        Outcome values.
    running : array_like
        Running variable, centered at each cutoff internally.
    cutoff_variable : array_like
        Per-observation cutoff column (``cvar()``), or a list of distinct cutoff values; in the
        latter case observations are assigned to the nearest cutoff.
    order : int, default=1
        Local-polynomial order ``p`` passed to each per-cutoff ``rdrobust`` fit.
    kernel : {'triangular', 'uniform', 'epanechnikov'}, default='triangular'
        Kernel for each per-cutoff fit. Enum source: the kernel check in ``westata.estimators.rdrobust._rdrobust_impl``.
    level : float, default=0.95
        Confidence level as a fraction (0.95 == 95%), not a percentage.
    conventional : bool, default=False
        Report the conventional (``tau_cl``) estimate instead of the robust bias-corrected
        (``tau_bc``) one, matching Stata's ``conventional`` option.
    bandwidth : float or list of float, optional
        Stata's ``hvar()``: a scalar for all cutoffs, or one value per cutoff in a list.
        ``None`` lets each per-cutoff fit select its own bandwidth.
    bias_bandwidth : float or list of float, optional
        Stata's ``bvar()``: a scalar for all cutoffs, or one value per cutoff in a list.

    Returns
    -------
    RDMCResults
        Carries ``cutoffs``, ``estimates``, ``standard_errors``, per-cutoff ``bandwidths_left`` /
        ``bandwidths_right``, ``nobs``, and the ``pooled_estimate`` / ``pooled_standard_error``.

    Raises
    ------
    ValueError
        If ``bandwidth`` is a per-cutoff list whose length differs from the cutoff count, or
        if no cutoff is supplied.

    See Also
    --------
    RDMC : Class form of this command.
    rdmcplot : Binned plots for each cutoff of a multi-cutoff design.

    Notes
    -----
    Stata correspondence: ``rdmulti/rdmc.ado``; option names ``cvar()``/``hvar()`` map to
    ``cutoff_variable``/``bandwidth``. Numerical consistency: each per-cutoff fit uses the same
    ``rdrobust`` core as :func:`westata.rdrobust`, whose measured agreement with Stata is stated
    there; no additional Stata-match claim is made here.

    Examples
    --------
    Pseudocode (not executed)::

        res = rdmc(y, x, cvar, level=0.95)   # Stata: rdmc y x, cvar(cvar) level(95)
        res.pooled_estimate
    """
    # PER-CUTOFF OPTION COLUMNS. Stata's `*var` options (hvar, bvar, pvar, ...) take a VARIABLE whose
    # non-missing length must EQUAL the number of cutoffs -- one value per cutoff, not per observation
    # (rdmcplot.ado 68-97: `count if var != .` then `if n != n_cutoffs exit 125`). So the shape this
    # package needs is a list of length len(cutoffs), which is exactly what `bandwidth` below accepts.
    #
    # The previous block listed twenty `*_variable` names that were never parameters of this function, so
    # it could never fire: dead code that LOOKED like a considered refusal. Replaced with the one column
    # that is both useful and unambiguous, and a length check that mirrors Stata's own.
    per_cutoff_bias: list[float] | None = None
    if bias_bandwidth is not None:
        supplied_bias = np.asarray(bias_bandwidth, dtype=float).reshape(-1)
        if supplied_bias.size > 1:
            per_cutoff_bias = [float(value) for value in supplied_bias]
    per_cutoff_bandwidth: list[float] | None = None
    if bandwidth is not None:
        supplied = np.asarray(bandwidth, dtype=float).reshape(-1)
        if supplied.size == 1:
            per_cutoff_bandwidth = None
        else:
            per_cutoff_bandwidth = [float(value) for value in supplied]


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
    # Stata's own validation: rdmcplot.ado 76-79 raises `exit 125` when the column's non-missing length
    # differs from the cutoff count. Reproduce the check rather than letting a short list silently apply
    # one cutoff's bandwidth to another.
    if per_cutoff_bandwidth is not None and len(per_cutoff_bandwidth) != len(cutoff_list):
        raise ValueError(
            f"rdmc: bandwidth must be a scalar or have one value per cutoff "
            f"({len(cutoff_list)} cutoffs, got {len(per_cutoff_bandwidth)} values)"
        )
    if min(cutoff_list) <= float(np.min(x)) or max(cutoff_list) >= float(np.max(x)):
        raise ValueError("cutoff variable outside range of running variable")

    estimates: list[float] = []
    errors: list[float] = []
    bandwidths_left: list[float] = []
    bandwidths_right: list[float] = []
    counts: list[int] = []

    for index, cutoff in enumerate(cutoff_list):
        # the observations carrying THIS cutoff, re-centred on it
        subset = per_observation == cutoff
        # `hvar()`: one bandwidth per cutoff when a list was given (see the length check above)
        this_bandwidth = (
            None if per_cutoff_bandwidth is None else per_cutoff_bandwidth[index]
        )
        if per_cutoff_bias is not None:
            this_bias_bandwidth = per_cutoff_bias[index]
        elif bias_bandwidth is not None:
            this_bias_bandwidth = float(np.asarray(bias_bandwidth, dtype=float).reshape(-1)[0])
        else:
            this_bias_bandwidth = None
        result = RDRobust(
            y[subset], x[subset], cutoff=cutoff, order=order, kernel=kernel,
            bandwidth=this_bandwidth,
            bias_bandwidth=this_bias_bandwidth,
        ).fit()
        # rdmc.ado 639-652: the cutoff-specific estimate is b_bc (the bias-corrected one) by DEFAULT,
        # and b_cl (the uncorrected one) only with `conventional`. This package's `tau` IS tau_cl --
        # which is what rdrobust's main table prints -- so the default here must be `tau_bc`.
        estimate = result.tau_bc if not conventional else result.tau
        if estimate is None:
            # A caller-supplied bandwidth means no selector ran, so no `b` exists and the bias-corrected
            # estimate cannot be formed. Falling back silently to tau_cl would report a different
            # quantity under the default's name, so it is refused with the reason and the remedy.
            raise ConsistencyError(
                "rdmc: the bias-corrected estimate (b_bc) could not be formed for a cutoff. This happens "
                "when a bandwidth is supplied explicitly, because the bias bandwidth then has no selector "
                "to come from; pass bias_bandwidth as well, or conventional=True for the uncorrected b_cl"
            )
        estimates.append(float(estimate))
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
    # the pooled row follows the same b_bc / b_cl switch (rdmc.ado 727)
    pooled_value = pooled_result.tau_bc if not conventional else pooled_result.tau
    pooled_estimate = float(pooled_value) if pooled_value is not None else float(nan)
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
    """Class form of :func:`rdmc` (Stata ``rdmc``).

    A multi-cutoff design needs a THIRD column carrying each observation's cutoff, so this class takes
    ``cutoff_variable`` alongside the outcome and running variable. ``from_variables(...).fit()``
    mirrors Stata's two-variable-plus-``cvar()`` syntax.

    Attributes
    ----------
    response, running : array-like
        Outcome and running variables.
    cutoff_variable : array-like
        Per-observation cutoff (Stata ``cvar()``).
    data : pandas.DataFrame or None
        Frame that ``from_variables``/``from_formula`` read from.
    order : int, default=1
        Local-polynomial order.
    kernel : str, default='triangular'
        Kernel function (Stata ``kernel()``).
    level : float, default=0.95
        Confidence level as a fraction (Stata ``level()``).
    conventional : bool, default=False
        Whether to use the conventional (bias-uncorrected) variance.
    bandwidth, bias_bandwidth : float, list of float or None
        Bandwidth(s) and bias bandwidth(s); per-cutoff or common.

    Notes
    -----
    Stata correspondence: ``rdmulti/rdmc.ado``; see :func:`rdmc` for the estimator and its
    numerical-consistency statement.

    Examples
    --------
    Pseudocode (not executed)::

        res = RDMC.from_variables("y", "x", "cvar", data, level=0.95).fit()   # Stata: rdmc y x, cvar(cvar)
        res.pooled_estimate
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
        bandwidth: float | list[float] | None = None,
        bias_bandwidth: float | list[float] | None = None,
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
            "bandwidth": bandwidth,
            "bias_bandwidth": bias_bandwidth,
        }

    @classmethod
    def from_variables(cls, outcome: str, running: str, cutoff: str, data, **options):
        """Build a multi-cutoff fit from a frame and three column names (Stata ``rdmc``)."""

        return cls(
            response=data[outcome].to_numpy(dtype=float),
            running=data[running].to_numpy(dtype=float),
            cutoff_variable=data[cutoff].to_numpy(dtype=float),
            data=data,
            **options,
        )

    @classmethod
    def from_formula(cls, formula: str, data, cutoff: str, **options):
        """Build from ``"y ~ x"`` plus the cutoff column name (Stata ``rdmc``)."""

        if "~" not in formula:
            raise ValueError("formula must look like 'outcome ~ running'")
        outcome, running = (part.strip() for part in formula.split("~", 1))
        return cls.from_variables(outcome, running, cutoff, data, **options)

    def fit(self):
        """Run the estimator and return an :class:`RDMCResults` (Stata ``rdmc``)."""

        return rdmc(
            self._response,
            self._running,
            self._cutoff_variable,
            **self._options,
        )
