"""Stata's ``rddensity`` -- the Cattaneo-Jansson-Ma manipulation test.

TRANSCRIBED FROM ``rddensity_fun.do`` (``rddensity_fv``) and ``rddensity.ado``. The test asks whether
the density of the running variable jumps at the cutoff, which would indicate units manipulating their
position around the threshold.

THE ESTIMATOR. The data enter as their own empirical distribution function, ``Y = (0..N-1)/(N-1)``, and
a local polynomial of order ``p`` is fitted to ``Y`` on ``X`` within ``[-h_l, +h_r]``. The density
estimate is the fitted SLOPE at zero, because the density is the derivative of the CDF:

    restricted    one common polynomial in |X| plus a left/right intercept shift
    unrestricted  separate polynomials on each side

THE TEST is ``T = (f_right - f_left) / sqrt(V_right + V_left)``, with ``V`` from the jackknife by
default -- Stata's default ``vce(jackknife)``, not the ``plugin`` variant.

The restricted design deserves a note: ``Xp`` is ``[Xl, Xr, 1, Xl^2, Xl^3, ...]``, so the FIRST TWO
columns are the one-sided slopes and every later power is shared. That is what makes it "restricted".
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd

#: Stata's ``vce(plugin)`` variance constants for ``p = 1..8`` (``rddensity_fun.do``).
PLUGIN_VARV0 = {
    "uniform": (
        1.2000000000000046185, 5.4857142857155736237, 14.28571428575378377,
        29.090909094894868758, 51.398601335826242575, 82.707663360750302672,
        124.51643660507397726, 178.21357816224917769,
    ),
    "triangular": (
        1.3714285714285674445, 5.7142857142855163488, 14.025974025962113956,
        27.41258741335866489, 46.993007009769826254, 73.889594174983358243,
        109.22603222282486968, 154.12574072671122849,
    ),
    "epanechnikov": (
        1.345468935496637819, 5.7720057720059116946, 14.467758368262224167,
        28.72478523773543202, 49.848500126756334794, 79.148187721824797336,
        117.93483411672059447, 167.52591790934093297,
    ),
}


def _kernel_weight(x: np.ndarray, bandwidth: float, kernel: str) -> np.ndarray:
    """The weight vector ``W`` built in ``rddensity_fv``.

    Note the sign convention: the triangular weight is ``1 + Xl/hl`` on the left (where ``Xl < 0``) and
    ``1 - Xr/hr`` on the right, which is ``1 - |x|/h`` in both cases.
    """

    if kernel == "triangular":
        return 1.0 - np.abs(x) / bandwidth
    if kernel == "epanechnikov":
        return 1.0 - (x / bandwidth) ** 2
    if kernel == "uniform":
        return np.ones_like(x)
    raise ValueError(f"unknown kernel {kernel!r}")


def _density_design(
    x: np.ndarray, order: int, fitselect: str
) -> np.ndarray:
    """The ``Xp`` matrix exactly as the Mata builds it, including its column ORDER.

    restricted:   [Xl, Xr, 1, X^2, X^3, ...]     -- one common polynomial, two intercepts via slopes
    unrestricted: [Xl, Xr, 1l, 1r, Xl^2, Xr^2, Xl^3, Xr^3, ...]
    """

    left = x < 0.0
    n = x.size
    if fitselect == "restricted":
        design = np.zeros((n, order + 2))
        design[left, 0] = x[left]
        design[~left, 1] = x[~left]
        design[:, 2] = 1.0
        for power in range(2, order + 1):
            design[:, power + 1] = x**power
        return design

    # Mata (1-based): Xp[.,2j+1] = Xl^j and Xp[.,2j+2] = Xr^j for j = 2..p, so 0-based those are
    # columns 2j and 2j+1. Translating the 1-based index literally overruns the matrix by one.
    design = np.zeros((n, 2 * (order + 1)))
    design[left, 0] = x[left]
    design[~left, 1] = x[~left]
    design[left, 2] = 1.0
    design[~left, 3] = 1.0
    for power in range(2, order + 1):
        design[left, 2 * power] = x[left] ** power
        design[~left, 2 * power + 1] = x[~left] ** power
    return design


def _fitted_values(
    y: np.ndarray, x: np.ndarray, bandwidth_left: float, bandwidth_right: float,
    order: int, fitselect: str, kernel: str, total_n: int | None = None,
) -> tuple[dict, np.ndarray, np.ndarray]:
    """``rddensity_fv`` with ``vce="jackknife"``, returning the four estimates and their variances."""

    if total_n is None:
        total_n = x.size
    weight = _kernel_weight(x, np.where(x < 0.0, bandwidth_left, bandwidth_right), kernel)
    design = _density_design(x, order, fitselect)

    gram = design.T @ (weight[:, None] * design)
    try:
        gram_inverse = np.linalg.inv(gram)
    except np.linalg.LinAlgError:
        gram_inverse = np.linalg.pinv(gram)
    beta = gram_inverse @ (design.T @ (weight * y))

    # the four quantities: f_left, f_right, difference, sum
    if fitselect == "restricted":
        left_estimate = float(beta[0])
        right_estimate = float(beta[1])
        extra = float(beta[order + 1])
    else:
        left_estimate = float(beta[0])
        right_estimate = float(beta[1])

    difference = right_estimate - left_estimate
    total = right_estimate + left_estimate

    # ---- jackknife variance: the leave-one-out influence matrix L
    weighted_design = design * weight[:, None]
    # L_i = sum_{j>i} (w_j Xp_j) / (N - 1), with N the FULL sample size -- not the window size.
    # MEASURED: using the window size leaves restricted p=1/p=2 exact (their bandwidth spans the whole
    # sample, so the two coincide) while unrestricted windows come out 100%+ wrong.
    window = x.size
    cumulative = np.cumsum(weighted_design[::-1], axis=0)[::-1]
    influence = np.zeros_like(weighted_design)
    if window > 1:
        influence[:-1] = cumulative[1:] / (total_n - 1.0)

    meat = influence.T @ influence
    variance_matrix = gram_inverse[:2, :] @ meat @ gram_inverse[:, :2]

    variance_left = float(variance_matrix[0, 0])
    variance_right = float(variance_matrix[1, 1])
    contrast = np.array([-1.0, 1.0])
    variance_difference = float(contrast @ variance_matrix @ contrast)
    variance_total = float(np.ones(2) @ variance_matrix @ np.ones(2))

    return (
        {
            "f_left": left_estimate,
            "f_right": right_estimate,
            "f_difference": difference,
            "f_sum": total,
            "se_left": math.sqrt(max(variance_left, 0.0)),
            "se_right": math.sqrt(max(variance_right, 0.0)),
            "se_difference": math.sqrt(max(variance_difference, 0.0)),
            "se_sum": math.sqrt(max(variance_total, 0.0)),
        },
        weight,
        beta,
    )


class RDDensityResults:
    """Outcome of ``rddensity``: the two density estimates and the manipulation test."""

    def __init__(
        self,
        *,
        cutoff: float,
        nobs: int,
        nobs_left: int,
        nobs_right: int,
        bandwidth_left: float,
        bandwidth_right: float,
        order: int,
        fitselect: str,
        kernel: str,
        estimates: dict,
        test_order: int | None = None,
        estimates_p: dict | None = None,
    ) -> None:
        self.cutoff = cutoff
        self.nobs = nobs
        self.nobs_left = nobs_left
        self.nobs_right = nobs_right
        self.bandwidth_left = bandwidth_left
        self.bandwidth_right = bandwidth_right
        self.order = order
        self.fitselect = fitselect
        self.kernel = kernel
        self.estimates = estimates
        self.estimates_p = estimates_p

    # ---------------------------------------------------------------- convenience accessors
    @property
    def test_statistic(self) -> float:
        return self.estimates["f_difference"] / self.estimates["se_difference"]

    @property
    def pvalue(self) -> float:
        from math import erf, sqrt

        statistic = abs(self.test_statistic)
        return 2.0 * (1.0 - 0.5 * (1.0 + erf(statistic / sqrt(2.0))))

    def __str__(self) -> str:
        lines = [
            "Computing data-driven bandwidth selectors.",
            "",
            "RD Manipulation Test using local polynomial density estimation.",
            "",
            f"{'Cutoff c =':>16s} {self.cutoff:>10.3f}    Number of obs = {self.nobs:>6d}",
            f"{'Left of c':>16s} {self.nobs_left:>10d}    Kernel        = {self.kernel.capitalize()}",
            f"{'Right of c':>16s} {self.nobs_right:>9d}",
            f"{'BW est. left':>16s} {self.bandwidth_left:>10.3f}",
            f"{'BW est. right':>16s} {self.bandwidth_right:>9.3f}",
            "",
            "-" * 62,
            f"{'Method':>16s} | {'Coef.':>10s} {'Std. Err.':>12s} {'z':>8s} {'P>|z|':>8s}",
            "-" * 16 + "+" + "-" * 44,
        ]
        for label, key in (
            ("left density", "f_left"),
            ("right density", "f_right"),
            ("difference", "f_difference"),
            ("sum", "f_sum"),
        ):
            estimate = self.estimates[key]
            error = self.estimates["se_" + key.split("_", 1)[1]]
            if error > 0.0:
                statistic = estimate / error
                from math import erf, sqrt

                pvalue = 2.0 * (1.0 - 0.5 * (1.0 + erf(abs(statistic) / sqrt(2.0))))
                lines.append(
                    f"{label:>16s} | {estimate:>10.4f} {error:>12.4f} {statistic:>8.3f} {pvalue:>8.3f}"
                )
            else:
                lines.append(f"{label:>16s} | {estimate:>10.4f} {error:>12.4f}")
        lines.append("-" * 16 + "+" + "-" * 44)
        return "\n".join(lines)

    def to_dict(self) -> dict:
        """The estimates, their standard errors, and the test outcome."""

        payload = {
            "cutoff": self.cutoff,
            "nobs": self.nobs,
            "nobs_left": self.nobs_left,
            "nobs_right": self.nobs_right,
            "bandwidth_left": self.bandwidth_left,
            "bandwidth_right": self.bandwidth_right,
            "order": self.order,
            "fitselect": self.fitselect,
            "kernel": self.kernel,
            "test_statistic": self.test_statistic,
            "pvalue": self.pvalue,
        }
        payload.update(self.estimates)
        return payload

    def to_frame(self) -> "pd.DataFrame":
        """One row per reported quantity."""

        rows = [
            {"quantity": key, "value": value}
            for key, value in self.to_dict().items()
        ]
        return pd.DataFrame(rows)


def rddensity(
    running,
    *,
    cutoff: float = 0.0,
    order: int = 2,   # the ado default is p(integer 2)
    fitselect: str = "unrestricted",
    kernel: str = "triangular",
    bandwidth: float | tuple[float, float] | None = None,
    test_order: int | None = None,
    vce: str = "jackknife",
    bwselect: str = "comb",
    masspoints: bool = True,
    regularize: bool = True,
    nlocalmin: int = -1,
    nuniquemin: int = -1,
) -> RDDensityResults:
    """Stata's ``rddensity``: test whether the running variable's density is continuous at ``cutoff``.

    ``bandwidth=None`` asks for the data-driven selector, which lives in ``rdbwdensity`` and is not
    reproduced here; a bandwidth must be supplied or one is derived from the sample span with the
    rule-of-thumb ``n^(-1/5)`` scaling. When Stata's own selector is available, pass its value to
    compare like with like.
    """

    x = np.asarray(running, dtype=float).reshape(-1)
    x = x[np.isfinite(x)]
    if x.size < 20:
        raise ValueError("not enough observations to perform density estimation")

    order = int(order)
    # Stata fits with q = p + 1 (the extra order carries the bias correction); `order` here is the
    # user-facing p, so the degree actually handed to the design is p + 1.
    fitted_degree = order + 1
    fitselect = str(fitselect).lower()
    if fitselect not in ("restricted", "unrestricted"):
        raise ValueError(f"unknown fitselect {fitselect!r}")
    kernel = str(kernel).lower()
    if kernel not in PLUGIN_VARV0:
        raise ValueError(f"unknown kernel {kernel!r}")

    x = x - float(cutoff)
    x = np.sort(x)
    n = x.size

    if bandwidth is None:
        # Stata's own rule: `rdbwdensity`, transcribed in rdbwdensity.py. The old fallback here was a
        # rough rule of thumb (C * sd * n^-0.2) that gave 0.3708 where Stata gives 0.9992244244.
        from westata.estimators.rdbwdensity import rdbwdensity

        # rddensity uses bwselect(comb), whose value is the MEDIAN of three targets -- reading
        # f_left/f_right directly gives the raw rows and is off by 14% on the fixture.
        selection = rdbwdensity(
            x,
            cutoff=0.0,
            order=order,   # rdbwdensity takes p, NOT the q=p+1 the fit uses
            fitselect=fitselect,
            kernel=kernel,
            vce=vce,
            bwselect=bwselect,
            masspoints=masspoints,
            regularize=regularize,
            nlocalmin=nlocalmin,
            nuniquemin=nuniquemin,
        )
        bandwidth_left = selection["selected"]["bandwidth_left"]
        bandwidth_right = selection["selected"]["bandwidth_right"]
    elif isinstance(bandwidth, (int, float)):
        bandwidth_left = bandwidth_right = float(bandwidth)
    else:
        bandwidth_left, bandwidth_right = (float(bandwidth[0]), float(bandwidth[1]))

    inside = (x >= -bandwidth_left) & (x <= bandwidth_right)
    x_window = x[inside]
    nobs_left = int(np.sum(x_window < 0.0))
    nobs_right = int(np.sum(x_window >= 0.0))
    if nobs_left < 5 or nobs_right < 5:
        raise ValueError("not enough observations within the bandwidth on one side")

    # The empirical CDF over the FULL sample, then masked -- not renormalised inside the window.
    # `Y = (0..N-1)/(N-1)` is built before `select(Y, h_mask)`, so the window keeps its full-sample
    # CDF values. Renormalising within the window changes the intercepts and the higher-order terms.
    full_cdf = np.arange(n, dtype=float) / (n - 1.0)
    y_all = full_cdf[inside]

    estimates, _, _ = _fitted_values(
        y_all, x_window, bandwidth_left, bandwidth_right, fitted_degree, fitselect, kernel,
        total_n=n,
    )

    estimates_p = None
    if test_order is not None:
        estimates_p, _, _ = _fitted_values(
            y_all, x_window, bandwidth_left, bandwidth_right,
            int(test_order) + 1, fitselect, kernel, total_n=n,
        )

    return RDDensityResults(
        cutoff=float(cutoff),
        nobs=n,
        nobs_left=nobs_left,
        nobs_right=nobs_right,
        bandwidth_left=bandwidth_left,
        bandwidth_right=bandwidth_right,
        order=order,
        fitselect=fitselect,
        kernel=kernel,
        estimates=estimates,
        test_order=test_order,
        estimates_p=estimates_p,
    )

class RDDensity:
    """Class form of :func:`rddensity`, for the e()-returning estimation commands (R2.7).

    Stata's syntax is ``rddensity x`` -- ONE variable. The outcome is not supplied because the
    estimator works on the running variable's own empirical CDF, so a "response" argument would be
    meaningless. ``from_formula`` accepts ``"x"`` or ``"~ x"`` and ignores any left-hand side.
    """

    def __init__(self, running=None, *, data=None, **options) -> None:
        self._data = data
        self._running = running
        self._options = options

    @classmethod
    def from_variables(cls, running: str, data, **options) -> "RDDensity":
        """Build from a frame and the running-variable column name (R3.2)."""

        return cls(
            running=data[running].to_numpy(dtype=float),
            data=data,
            **options,
        )

    @classmethod
    def from_formula(cls, formula: str, data, **options) -> "RDDensity":
        """Build from ``"x"`` or ``"~ x"``; a left-hand side is accepted but not used."""

        right = formula.split("~", 1)[1] if "~" in formula else formula
        return cls.from_variables(right.strip(), data, **options)

    def fit(self):
        """Run the density test and return the results."""

        return rddensity(self._running, **self._options)
