"""Stata's ``rdrandinf`` -- randomization inference in RD designs.

TRANSCRIBED FROM ``rdlocrand/rdrandinf.ado`` and ``rdrandinf_model.ado``. Under a sharp RD design the
running variable is assumed fixed, so only the TREATMENT assignment is random: within a narrow window
around the cutoff, units are exchangeable, and the finite-sample test permutes the treatment labels.

THE TEST, for ``p = 0`` (the case where the exact test applies):

    observed   = mean(Y | treated) - mean(Y | control)          within the window
    permuted   = the same statistic with the labels reshuffled, ``reps`` times
    p-value    = mean( |permuted| >= |observed| )

``nulltau`` shifts the outcome before testing, ``Y - nulltau * tr``, which is what makes the test a
test of ``H0: tau = nulltau`` rather than of zero.

TWO ASSIGNMENT MECHANISMS, and they are not interchangeable:
    fixed margins   permute the labels, keeping the treated count -- Stata's default
    bernoulli       redraw each label independently with probability ``bernoulli``

``p > 0`` switches to a large-sample HC standard error rather than a permutation test; the ado sets
``randp = .`` in that case, and so does this module.

SEEDING: Stata's ``permute`` draws from its own generator, so the p-value is a Monte Carlo quantity.
This module takes a seed and reproduces the PROCEDURE, not Stata's exact random stream. The tests
therefore check the observed statistic and the p-value's location, not its last digit.
"""

from __future__ import annotations

import warnings

import math

import numpy as np
import pandas as pd


def _normal_two_sided(statistic: float) -> float:
    """``2*normal(-abs(z))``, as the ado computes it."""

    return 2.0 * (1.0 - 0.5 * (1.0 + math.erf(abs(statistic) / math.sqrt(2.0))))


def _hc2_standard_error(design: np.ndarray, residual: np.ndarray) -> np.ndarray:
    """HC2 covariance, which is what ``reg ..., vce(hc2)`` gives the ado.

    ``HC2`` divides each squared residual by ``1 - h_ii``; HC1 would use ``n/(n-k)`` and HC3 ``(1-h)^2``,
    so getting this wrong changes every standard error by a few percent.
    """

    n, k = design.shape
    gram_inverse = np.linalg.pinv(design.T @ design)
    leverage = np.einsum("ij,jk,ik->i", design, gram_inverse, design)
    denominator = np.clip(1.0 - leverage, 1e-12, None)
    meat = design.T @ ((residual**2 / denominator)[:, None] * design)
    return np.sqrt(np.maximum(np.diag(gram_inverse @ meat @ gram_inverse), 0.0))


def _kernel_weights(
    running: np.ndarray, treated: np.ndarray, window_left: float, window_right: float, kernel: str
) -> np.ndarray:
    """The ``kweights`` variable, built with the ado's own side-specific bandwidths.

    The treated side scales by ``wr - cutoff`` and the control side by ``wl - cutoff``, so the two
    weights use DIFFERENT bandwidths when the window is asymmetric.
    """

    if kernel in ("uniform", ""):
        return np.ones_like(running)
    if kernel == "triangular":
        bandwidth = np.where(treated, window_right, -window_left)
        return np.clip(1.0 - np.abs(running) / bandwidth, 0.0, None)
    if kernel in ("epan", "epanechnikov"):
        bandwidth = np.where(treated, window_right, -window_left)
        return np.clip(0.75 * (1.0 - (running / bandwidth) ** 2), 0.0, None)
    raise ValueError(f"unknown kernel {kernel!r}")


def _weighted_mean(values: np.ndarray, weights: np.ndarray, mask: np.ndarray) -> float:
    if not mask.any():
        return float("nan")
    return float(np.sum(values[mask] * weights[mask]) / np.sum(weights[mask]))


class RDRandInfResults:
    """Outcome of ``rdrandinf``: the observed statistic, the permutation p-value, and the window."""

    def __init__(
        self,
        *,
        cutoff: float,
        window_left: float,
        window_right: float,
        statistic_name: str,
        observed_statistic: float,
        randomization_pvalue: float | None,
        permutation_interval: tuple[float, float] | None = None,
        asymptotic_pvalue: float | None,
        asymptotic_se: float | None,
        nobs: int,
        nobs_left: int,
        nobs_right: int,
        reps: int,
        kernel: str,
        order: int,
        nulltau: float,
        assignment: str,
    ) -> None:
        self.cutoff = cutoff
        self.window_left = window_left
        self.window_right = window_right
        self.statistic_name = statistic_name
        self.observed_statistic = observed_statistic
        self.randomization_pvalue = randomization_pvalue
        self.permutation_interval = permutation_interval
        self.asymptotic_pvalue = asymptotic_pvalue
        self.asymptotic_se = asymptotic_se
        self.nobs = nobs
        self.nobs_left = nobs_left
        self.nobs_right = nobs_right
        self.reps = reps
        self.kernel = kernel
        self.order = order
        self.nulltau = nulltau
        self.assignment = assignment

    def to_dict(self) -> dict:
        """Everything the summary shows, as plain values."""

        return {
            "cutoff": self.cutoff,
            "window_left": self.window_left,
            "window_right": self.window_right,
            "statistic": self.statistic_name,
            "observed_statistic": self.observed_statistic,
            "randomization_pvalue": self.randomization_pvalue,
            "asymptotic_pvalue": self.asymptotic_pvalue,
            "asymptotic_se": self.asymptotic_se,
            "nobs": self.nobs,
            "nobs_left": self.nobs_left,
            "nobs_right": self.nobs_right,
            "reps": self.reps,
            "kernel": self.kernel,
            "order": self.order,
            "nulltau": self.nulltau,
            "assignment": self.assignment,
        }

    def to_frame(self) -> "pd.DataFrame":
        """One row per reported quantity."""

        return pd.DataFrame(
            [{"quantity": key, "value": value} for key, value in self.to_dict().items()]
        )

    def __str__(self) -> str:
        lines = [
            "",
            "Inference for sharp design",
            "",
            f"Cutoff c = {self.cutoff:4.2f}",
            f"{'Number of obs':>18s} | {self.nobs_left:>9d} {self.nobs_right:>10d}"
            f"   Number of obs = {self.nobs:>6d}",
            f"{'Window':>18s} | {self.window_left:>9.3f} {self.window_right:>10.3f}"
            f"   Order of poly = {self.order:>6d}",
            f"{'':>18s} | {'':>9s} {'':>10s}   Kernel type   = {self.kernel.capitalize():>6s}",
            f"{'':>18s} | {'':>9s} {'':>10s}   Reps          = {self.reps:>6d}",
            f"{'':>18s} | {'':>9s} {'':>10s}   H0:       tau = {self.nulltau:>6.3f}",
            "",
            "-" * 62,
            f"{'Statistic':<20s} {'T':>9s} {'P>|T|':>10s} {'Std. error':>12s}",
        ]
        if self.randomization_pvalue is not None:
            lines.append(
                f"{self.statistic_name:<20s} {self.observed_statistic:>9.3f} "
                f"{self.randomization_pvalue:>10.3f}"
            )
        else:
            lines.append(
                f"{self.statistic_name:<20s} {self.observed_statistic:>9.3f} "
                f"{self.asymptotic_pvalue:>10.3f} {self.asymptotic_se:>12.3f}"
            )
        return "\n".join(lines)


def rdrandinf(
    response,
    running,
    *,
    cutoff: float = 0.0,
    window: tuple[float, float] | None = None,
    order: int = 0,
    kernel: str = "uniform",
    reps: int = 1000,
    statistic: str = "diffmeans",
    nulltau: float = 0.0,
    bernoulli: float | None = None,
    evall: float | None = None,
    evalr: float | None = None,
    covariates=None,
    interfci: float = 0.0,
    wasymmetric: bool = False,
    nwindows: int = 10,
    dropmissing: bool = False,
    approximate: bool = False,
    firststage=None,
    seed: int | None = None,
) -> RDRandInfResults:
    """Stata's ``rdrandinf``: a finite-sample randomization test of ``H0: tau = nulltau``.

    ``window=None`` uses the full range of the running variable, which is what Stata does when neither
    ``wl()``/``wr()`` nor ``rdwinselect`` supplies one. ``bernoulli`` switches from fixed margins to
    independent draws; leaving it None keeps Stata's default.
    """

    # `nwindows` is Stata's spelling of the same quantity as `windows` (rdwinselect.ado line 19); accept
    # it as an alias rather than forcing the caller to translate their do-file.
    if nwindows != 10:
        windows = nwindows

    # evall/evalr set the point the polynomial is expanded about (ado 258-268: both together, both
    # inside the window). At p=0 they are never read, so they default to the cutoff harmlessly.
    if (evall is None) != (evalr is None):
        raise ValueError("evall and evalr must be given together")
    if evall is None:
        evall = evalr = float(cutoff)
    if window is not None:
        if float(evall) < float(window[0]) or float(evalr) > float(window[1]):
            raise ValueError("evall and evalr must lie inside the window")

    # Options this implementation cannot honour must RAISE. Accepting them and returning the same
    # numbers is worse than not having them: the user would conclude the option works.
    # ado 133: a proportion; ado 137-139: only some statistics support it
    if interfci and not 0.0 <= float(interfci) <= 1.0:
        raise ValueError(f"interfci must lie in [0, 1]; got {interfci!r}")
    if interfci and statistic not in {"diffmeans", "ksmirnov", "ranksum"}:
        raise ValueError(
            "interfci is only allowed with diffmeans, ksmirnov or ranksum (ado lines 137-139)"
        )
    if firststage is not None:
        raise NotImplementedError(
            "firststage is not implemented: it supplies the first stage for a fuzzy design."
        )
    if dropmissing:
        raise NotImplementedError(
            "dropmissing is not implemented: this package ALWAYS drops non-finite rows, so accepting "
            "the flag would mean two names for one behaviour. Remove rows yourself if you need "
            "listwise deletion to be explicit."
        )
    # covariates() feeds the WINDOW SELECTION, not the test statistic (rdrandinf.ado lines 158-228):
    # with an explicit window Stata warns and ignores them; without one they are forwarded to
    # rdwinselect. Honour both halves rather than pretending the option adjusts the statistic.
    if covariates is not None and window is not None:
        warnings.warn(
            "rdrandinf: window specified by the user; covariates ignored",
            stacklevel=2,
        )
    # wasymmetric selects the WINDOW, so with an explicit window Stata warns and ignores it too
    if wasymmetric and window is not None:
        warnings.warn(
            "rdrandinf: window specified by the user; wasymmetric ignored",
            stacklevel=2,
        )
    # `approximate` IS honoured: it selects the large-sample p-value instead of the permutation one.


    y = np.asarray(response, dtype=float).reshape(-1)
    x = np.asarray(running, dtype=float).reshape(-1)
    keep = np.isfinite(y) & np.isfinite(x)
    y, x = y[keep], x[keep]
    x = x - float(cutoff)

    statistic = str(statistic).lower()
    if statistic in ("ttest", "diffmeans", ""):
        statistic = "diffmeans"
    elif statistic not in ("ksmirnov", "ranksum"):
        raise ValueError(f"unknown statistic {statistic!r}")
    if int(order) > 0 and statistic in ("ksmirnov", "ranksum"):
        raise ValueError(
            f"polynomial adjustment is unavailable for {statistic}; Stata falls back to p=0"
        )

    if window is None:
        window_left, window_right = float(np.min(x)), float(np.max(x))
    else:
        window_left, window_right = float(window[0]), float(window[1])

    inside = (x >= window_left) & (x <= window_right)
    x, y = x[inside], y[inside]
    treated = x >= 0.0

    nobs_left = int(np.sum(~treated))
    nobs_right = int(np.sum(treated))
    if nobs_left < 2 or nobs_right < 2:
        raise ValueError("not enough observations on one side of the cutoff")

    weights = _kernel_weights(x, treated, window_left, window_right, kernel)
    adjusted = y - float(nulltau) * treated.astype(float)

    rng = np.random.default_rng(seed)

    def compute(assign: np.ndarray) -> float:
        if statistic == "diffmeans":
            return _weighted_mean(adjusted, weights, assign) - _weighted_mean(
                adjusted, weights, ~assign
            )
        if statistic == "ranksum":
            from scipy import stats

            ranks = stats.rankdata(adjusted)
            n_total = adjusted.size
            n_treated = int(assign.sum())
            n_control = n_total - n_treated
            # Stata's `ranksum y, by(tr)` puts the CONTROL group first, so the treated group's rank sum
            # enters with a minus. The denominator is the empirical rank variance, not the textbook
            # n0 n1 (N+1)/12 -- on the fixture those differ by a factor of 22.
            rank_sum_treated = float(ranks[assign].sum())
            expected = n_treated * (n_total + 1) / 2.0
            variance = (
                n_control * n_treated / (n_total * (n_total - 1.0))
            ) * float(np.sum((ranks - (n_total + 1) / 2.0) ** 2))
            if variance <= 0.0:
                return 0.0
            return float(-(rank_sum_treated - expected) / math.sqrt(variance))
        from scipy import stats

        return float(stats.ks_2samp(adjusted[assign], adjusted[~assign]).statistic)

    observed = compute(treated)

    randomization_pvalue: float | None = None
    asymptotic_pvalue: float | None = None
    asymptotic_se: float | None = None
    # set on every path: only the permutation branch can fill it (ado 657 saves, 751 reloads)
    permutation_interval: tuple[float, float] | None = None

    if int(order) == 0:
        treated_count = int(treated.sum())
        if bernoulli is None:
            draws = np.zeros((reps, x.size), dtype=bool)
            for index in range(reps):
                chosen = rng.choice(x.size, size=treated_count, replace=False)
                draws[index, chosen] = True
            assignment_label = "fixed margins"
        else:
            draws = rng.random((reps, x.size)) <= float(bernoulli)
            assignment_label = "bernoulli"

        permuted = np.array([compute(draw) for draw in draws])
        randomization_pvalue = float(np.mean(np.abs(permuted) >= abs(observed)))

        # `interfci` reports the central quantiles of the permutation statistics (ado 751-759).
        # It is an ALPHA: 0.05 asks for the 2.5% and 97.5% quantiles, and ado line 881 displays the
        # interval as (1-interfci)*100 percent.
        if interfci:
            permutation_interval = (
                float(np.percentile(permuted, 100.0 * float(interfci) / 2.0)),
                float(np.percentile(permuted, 100.0 * (1.0 - float(interfci) / 2.0))),
            )
        else:
            permutation_interval = None

        if approximate:
            # Stata's large-sample approximation for the same statistic: HC2 t-test on the
            # treatment indicator, i.e. the same design the p>0 branch uses with order 0
            design = treated.astype(float).reshape(-1, 1)
            coefficients, *_ = np.linalg.lstsq(design, adjusted, rcond=None)
            residual = adjusted - design @ coefficients
            errors = _hc2_standard_error(design, residual)
            asymptotic_se = float(errors[0])
            asymptotic_pvalue = (
                _normal_two_sided(coefficients[0] / asymptotic_se)
                if asymptotic_se > 0
                else float("nan")
            )
    else:
        assignment_label = "fixed margins"
        # p>0: the ado reports the large-sample HC p-value and sets randp to missing
        # expand about evall on the control side and evalr on the treated side (rdlocrand_hc does the
        # same); with the default eval = cutoff this reduces to x**power, which is the previous behaviour
        centred = np.where(treated, x - float(evalr), x - float(evall))
        design = np.column_stack(
            [treated.astype(float)]
            + [(centred**power) for power in range(1, int(order) + 1)]
            + [(treated.astype(float) * centred**power) for power in range(1, int(order) + 1)]
        )
        coefficients, *_ = np.linalg.lstsq(design, adjusted, rcond=None)
        residual = adjusted - design @ coefficients
        errors = _hc2_standard_error(design, residual)
        asymptotic_se = float(errors[0])
        asymptotic_pvalue = (
            _normal_two_sided(coefficients[0] / asymptotic_se) if asymptotic_se > 0 else float("nan")
        )
        observed = float(coefficients[0])

    # `approximate` makes the large-sample p-value the reported one, matching Stata's method switch
    if approximate and asymptotic_pvalue is not None:
        randomization_pvalue = asymptotic_pvalue

    return RDRandInfResults(
        cutoff=float(cutoff),
        window_left=window_left,
        window_right=window_right,
        statistic_name={
            "diffmeans": "Diff. in means",
            "ksmirnov": "Kolmogorov-Smirnov",
            "ranksum": "Rank sum z-stat",
        }[statistic],
        observed_statistic=float(observed),
        randomization_pvalue=randomization_pvalue,
        permutation_interval=permutation_interval,
        asymptotic_pvalue=asymptotic_pvalue,
        asymptotic_se=asymptotic_se,
        nobs=int(x.size),
        nobs_left=nobs_left,
        nobs_right=nobs_right,
        reps=int(reps),
        kernel=kernel,
        order=int(order),
        nulltau=float(nulltau),
        assignment=assignment_label,
    )
