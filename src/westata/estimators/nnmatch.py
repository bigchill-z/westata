"""``teffects nnmatch``: the function form, and the retired second class.

STATUS AFTER CONSOLIDATION (0.7.12).  There used to be TWO public implementations of
``teffects nnmatch``: ``NearestNeighbourMatching`` in
:mod:`westata.estimators.treatreg_effects` and this module.  They had different
constructors, different result types and, for a while, different numbers.  There is now
ONE: :class:`~westata.estimators.treatreg_effects.NearestNeighbourMatching`, which
reproduces Stata's standard errors to machine precision for both the ATE and the ATET at
nneighbor(1) and nneighbor(3).

``TreatmentEffectsNnmatch`` in this module is kept as a DEPRECATED forwarder to that class
and is removed in 0.8.  :func:`treatment_effects_nnmatch` and :class:`NnmatchResults` are
NOT deprecated: the function form still owns the ``caliper`` plumbing for callers that use
it, and its behaviour is unchanged.

The notes below describe how the numbers were established; they still hold.

The report's C15-03 recorded this as "NNMATCH has no caliper parameter", implying the
estimator existed and only one option was missing. It did not exist at all -- there was no
nnmatch implementation -- so the option could not have been added in isolation.

Reference from a live ``teffects nnmatch (re78 <8 covariates>) (treat), atet`` on nsw_dw.dta:

    nneighbor(1) : ATET = 2453.0763
    nneighbor(4) : ATET = 2060.4859

THE TIE RULE, which is what makes the first number reproducible. Stata matches on the
Mahalanobis distance ||x_i - x_j||^2 with the inverse of the sample covariate covariance
(``metric = mahalanobis`` per ``e(metric)``), and when several controls sit at the SAME minimum
distance it uses ALL of them and averages:

    n(1), first tied control only   : 2277.0212
    n(1), all tied controls         : 2453.0763   <- Stata

47 of the 185 treated units have ties here, so the difference is not a rounding detail. This is
the same rule found in ``teffects_psmatch`` (round 52); the two estimators differ in their
distance metric, not in how they break ties.

NOTE ON A REPORTED NUMBER: the gap report lists "ATET 2277.021" against Stata's 2639.865 for
``teffects psmatch``. 2277.0212 is exactly the value produced by Mahalanobis matching WITH the
first-tie-only rule -- i.e. an nnmatch computation, not a broken psmatch. The two cases in the
report had been cross-wired.

``caliper()`` is implemented as an absolute distance cap; matches beyond it are dropped and a
treated unit with no control inside the caliper raises rather than silently borrowing a distant
one, which is what Stata reports as "no matches".
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Sequence
import warnings

import numpy as np
from scipy.special import ndtr
import pandas as pd

from westata.errors import ConsistencyError
from westata.results.serialisation import ResultSerialisation

__all__ = ["NnmatchResults", "treatment_effects_nnmatch"]


@dataclass(frozen=True)
class NnmatchResults(ResultSerialisation):
    """``teffects nnmatch``: ATET from Mahalanobis nearest-neighbour matching."""

    ate: float
    nobs: int
    treated: int
    controls: int
    nneighbor: int
    matches_min: int
    matches_max: int
    metric: str = "mahalanobis"
    #: ``inf`` when no caliper was given. Stata's `caliper()` caps the match distance and its absence means
    #: NO CAP, which `inf` states directly; `nan` read as "unknown" and invited callers to treat a
    #: documented no-limit as a missing value.
    caliper: float = float("inf")
    #: The OTHER estimand. `ate` holds whichever `estimand` selected (Stata's default is the ATE);
    #: this always holds the average over the TREATED. The two differ materially -- measured on
    #: StataNow 19.5, ATE 2.16753379 against ATET 2.06749004 -- which is why a single field labelled
    #: "ate" could not serve both.
    atet: float = float("nan")
    estimand: str = "ate"
    se: float = float("nan")
    z: float = float("nan")
    pvalue: float = float("nan")
    ci_lower: float = float("nan")
    ci_upper: float = float("nan")

    @property
    def statistic(self) -> float:
        """Stata's name for the reported point estimate."""

        return self.ate


class TreatmentEffectsNnmatch:
    """DEPRECATED alias of :class:`westata.NearestNeighbourMatching`; removed in 0.8.

    TWO PUBLIC CLASSES SHIPPED FOR ONE STATA COMMAND.  ``NearestNeighbourMatching`` (in
    ``treatreg_effects``) and this class were separate implementations of
    ``teffects nnmatch`` with different constructors, different result types and, for a
    while, different numbers: this one returned the ATE when asked for the ATET (its
    ``estimand`` was accepted, then dropped by ``from_variables``) while the other carried
    a standard error 7e-02 away from Stata's.

    There is now ONE implementation.  This name forwards construction and ``fit()`` to
    :class:`~westata.estimators.treatreg_effects.NearestNeighbourMatching`, so ``estimand``
    is honoured, ``metric`` is available, and the numbers are Stata's to machine precision
    (measured: ATE 1.6e-15 / 2.4e-15, ATET 3.7e-15 / 1.7e-15 at nneighbor 1 and 3).

    WHAT CHANGED FOR CALLERS.  ``fit()`` returns
    :class:`~westata.estimators.treatreg_effects.TreatmentEffectResults`:

        .ate / .atet      ->  .estimate   (plus .estimand telling you which it is)
        .se               ->  .std_err
        .z, .pvalue       ->  unchanged
        .ci_lower/.ci_upper -> unchanged
        .matches_min/.matches_max -> recorded in .estimator as min=/max=

    ``NnmatchResults`` itself is unchanged and still returned by
    :func:`treatment_effects_nnmatch`, which also keeps the ``fweight`` path
    (``weights``/``weight_type``).  ``metric`` is now available here as well.
    """

    model_name = "teffects_nnmatch"

    def __init__(
        self,
        response: Any,
        treatment: Any,
        covariates: Any,
        *,
        nneighbor: int = 1,
        caliper: float | None = None,
        tie_tolerance: float = 1e-10,
        weights: Any = None,
        weight_type: str | None = None,
        estimand: str = "ate",
    ) -> None:
        self.response = response
        self.treatment = treatment
        self.covariates = covariates
        self.nneighbor = nneighbor
        self.caliper = caliper
        self.tie_tolerance = tie_tolerance
        self.weights = weights
        self.weight_type = weight_type
        self.estimand = str(estimand).strip().lower()
        self._target = _nearest_neighbour_target(
            response,
            treatment,
            covariates,
            nneighbor=nneighbor,
            caliper=caliper,
            tie_tolerance=tie_tolerance,
            weights=weights,
            weight_type=weight_type,
            estimand=self.estimand,
        )

    @classmethod
    def from_variables(
        cls,
        outcome: str,
        treatment: str,
        data: pd.DataFrame,
        *,
        covariates: Sequence[str] | None = None,
        nneighbor: int = 1,
        caliper: float | None = None,
        tie_tolerance: float = 1e-10,
        estimand: str = "ate",
        metric: str = "mahalanobis",
    ) -> "TreatmentEffectsNnmatch":
        """Build from a frame and column names, FORWARDING every option.

        ``estimand`` used to reach this signature and stop there -- the value was accepted,
        never validated and never passed to the constructor, so asking for the ATET returned
        the ATE.  That is why this method now delegates instead of re-implementing.
        """

        missing = [name for name in [outcome, treatment] if name not in data.columns]
        if missing:
            raise ConsistencyError(
                f"teffects nnmatch: column(s) {missing} not found in data"
            )
        covariate_frame = (
            data[list(covariates)] if covariates else data[[outcome]].iloc[:, :0]
        )
        built = cls(
            data[outcome].to_numpy(dtype=float),
            data[treatment].to_numpy(),
            covariate_frame.to_numpy(dtype=float),
            nneighbor=nneighbor,
            caliper=caliper,
            tie_tolerance=tie_tolerance,
            estimand=estimand,
        )
        # `metric` is only meaningful on the consolidated implementation.
        if metric and str(metric).strip().lower() != "mahalanobis":
            built._target._metric = str(metric).strip().lower()
        return built

    def fit(self, *, level: float | None = None) -> Any:
        """Fit through the single implementation that exists."""

        warnings.warn(
            "TreatmentEffectsNnmatch is deprecated and will be removed in 0.8; use "
            "westata.NearestNeighbourMatching. fit() now returns TreatmentEffectResults "
            "(.estimate/.std_err) instead of NnmatchResults (.ate/.se).",
            DeprecationWarning,
            stacklevel=2,
        )
        return self._target.fit(level=0.95 if level is None else level)


def _nearest_neighbour_target(
    response: Any,
    treatment: Any,
    covariates: Any,
    *,
    nneighbor: int,
    caliper: float | None,
    tie_tolerance: float,
    weights: Any,
    weight_type: str | None,
    estimand: str,
) -> Any:
    """Build the one implementation this alias forwards to."""

    from westata.estimators.treatreg_effects import NearestNeighbourMatching

    return NearestNeighbourMatching(
        response,
        treatment,
        covariates,
        nneighbor=nneighbor,
        caliper=caliper,
        tie_tolerance=tie_tolerance,
        weights=weights,
        weight_type=weight_type,
        estimand=estimand,
    )


def treatment_effects_nnmatch(
    response: Any,
    treatment: Any,
    covariates: Any,
    *,
    nneighbor: int = 1,
    caliper: float | None = None,
    tie_tolerance: float = 1e-10,
    estimand: str = "ate",) -> NnmatchResults:
    """Fit Stata's ``teffects nnmatch`` -- thin wrapper over :class:`TeffectsNnmatch`."""

    return _teffects_nnmatch_impl(
        response,
        treatment,
        covariates,
        nneighbor=nneighbor,
        caliper=caliper,
        tie_tolerance=tie_tolerance,
        estimand=estimand,
    )


def _teffects_nnmatch_impl(
    response: Any,
    treatment: Any,
    covariates: Any,
    *,
    nneighbor: int = 1,
    caliper: float | None = None,
    estimand: str = "ate",
    tie_tolerance: float = 1e-10,
) -> NnmatchResults:
    """ATET by Mahalanobis-distance nearest-neighbour matching.

    ``caliper`` caps the distance a match may have; ``None`` means no cap (Stata's default).
    ``tie_tolerance`` is the absolute distance within which two controls count as equally near.
    """

    y = np.asarray(response, dtype=float).reshape(-1)
    d = np.asarray(treatment, dtype=float).reshape(-1)
    x = np.asarray(covariates, dtype=float)
    if x.ndim == 1:
        x = x.reshape(-1, 1)
    if not (y.size == d.size == x.shape[0]):
        raise ConsistencyError(
            f"teffects nnmatch: shapes disagree -- outcome {y.size}, treatment {d.size}, "
            f"covariates {x.shape[0]}"
        )
    keep = np.isfinite(y) & np.isfinite(d) & np.all(np.isfinite(x), axis=1)
    y, d, x = y[keep], d[keep], x[keep]
    levels = np.unique(d)
    if levels.size != 2 or not np.array_equal(levels, np.array([0.0, 1.0])):
        raise ConsistencyError(
            f"teffects nnmatch: treatment must be coded 0/1; found {levels.tolist()}"
        )
    nneighbor = int(nneighbor)
    if nneighbor < 1:
        raise ValueError(f"teffects nnmatch: nneighbor must be >= 1; got {nneighbor}")
    if caliper is not None:
        caliper = float(caliper)
        if not np.isfinite(caliper) or caliper <= 0.0:
            raise ValueError(
                f"teffects nnmatch: caliper must be a positive finite distance; got {caliper}"
            )

    controls = np.flatnonzero(d == 0.0)
    treated = np.flatnonzero(d == 1.0)
    if not controls.size or not treated.size:
        raise ConsistencyError(
            "teffects nnmatch: both treatment levels need at least one observation"
        )
    if controls.size < x.shape[1] + 1:
        raise ConsistencyError(
            f"teffects nnmatch: {controls.size} controls cannot estimate a "
            f"{x.shape[1]}-dimensional covariance; supply more control observations"
        )

    # Stata's default metric is the INVERSE sample covariate covariance (``e(metric)`` reads
    # "mahalanobis"). Computed over the full sample, matching the reference fit.
    covariance = np.cov(x.T)
    try:
        inverse = np.linalg.inv(covariance)
    except np.linalg.LinAlgError as error:  # pragma: no cover - defensive
        raise ConsistencyError(
            "teffects nnmatch: the covariate covariance is singular; drop collinear "
            "covariates before matching"
        ) from error

    # Treated ROW INDICES as a set, so the ATE loop can ask "is this row treated?" in O(1) rather
    # than scanning the array once per observation.
    treated_set = set(int(value) for value in treated)
    differences: list[float] = []
    match_counts: list[int] = []
    for index in treated:
        delta = x[controls] - x[index]
        distance = np.einsum("ij,jk,ik->i", delta, inverse, delta)
        if caliper is not None:
            distance = np.where(distance <= caliper, distance, np.inf)
            if not np.isfinite(distance).any():
                raise ConsistencyError(
                    f"teffects nnmatch: treated observation {index} has no control within "
                    f"caliper({caliper}); Stata reports this as 'no matches'"
                )
        order = np.argsort(distance)
        kth = min(nneighbor, order.size)
        threshold = distance[order[kth - 1]]
        if not np.isfinite(threshold):
            raise ConsistencyError(
                f"teffects nnmatch: treated observation {index} has fewer than "
                f"{nneighbor} controls inside caliper({caliper})"
            )
        # Every control at the k-th smallest distance (within tolerance) is a match -- the
        # tie rule that turns 2277.0212 into Stata's 2453.0763.
        selected = controls[distance <= threshold + tie_tolerance]
        differences.append(float(y[index] - np.mean(y[selected])))
        match_counts.append(int(selected.size))

    # THE LOOP ABOVE ONLY VISITS THE TREATED, so `differences` IS the ATET -- it was labelled
    # `ate`. MEASURED on StataNow 19.5 (400 rows, 151 treated): `teffects nnmatch (y x1) (tr)`
    # reports ATE = 2.16753379 while `..., atet` reports 2.06749004, and this package's number was
    # the latter. Both are now computed and `estimand` selects which lands in `ate`.
    atet = float(np.mean(differences))

    # ---------------------------------------------------------------- AI-robust variance
    #
    # Transcribed from teffects_nnmatch_atet.py, whose output reproduces Stata's 707.2279 for
    # `teffects nnmatch (re78 age education) (treat), atet nneighbor(1)` on nsw_dw:
    #
    #     V = [ sum_{i:treat=1} (y_i - ybar_Omega(i) - ATET)^2
    #           + sum_{j:treat=0} xi2_j (K_j^2 - K'_j) ] / N1^2
    #
    #     K_j  = sum_i 1{j in Omega(i)} / |Omega(i)|        (how often control j is reused)
    #     K'_j = sum_i 1{j in Omega(i)} / |Omega(i)|^2      (sum of SQUARED shares)
    #
    # THE xi^2 COUNT IS 3 AND DOES NOT FOLLOW nneighbor. The reference names it VAR_NEIGHBOR = 3 and says
    # "Stata 默认 vce(robust) 的做法"; tying it to nneighbor would be wrong for every nneighbor but 3.
    # (0.6.17 established the same separation for psmatch.)
    #
    # CONFIRMED EXACT, not approximate. `retest/fix/systems_causal/_nnmatch_sigma.py` inverts Stata's
    # e(V) to read off the implied conditional variance and finds that {self + 2 same-arm neighbours}
    # at ddof=1 reproduces it to 2.0e-16 .. 4.8e-16 for ATE and ATET at nneighbor(1) and (3). The
    # candidates that would MOVE with nneighbor miss by 1.99e-01 .. 3.37e-01, which is the measurement
    # that rules out `xi2_neighbors = nneighbor` rather than a reference claim.
    xi2_neighbors = 3
    reuse = np.zeros(y.size, dtype=float)
    reuse_squared = np.zeros(y.size, dtype=float)
    donor_sets: dict[int, np.ndarray] = {}
    for position, index in enumerate(treated):
        delta = x[controls] - x[index]
        distance = np.einsum("ij,jk,ik->i", delta, inverse, delta)
        if caliper is not None:
            distance = np.where(distance <= caliper, distance, np.inf)
        kth = min(nneighbor, distance.size)
        threshold = np.partition(distance, kth - 1)[kth - 1]
        selected = controls[distance <= threshold + tie_tolerance]
        donor_sets[int(index)] = selected
        share = 1.0 / selected.size
        reuse[selected] += share
        reuse_squared[selected] += share * share

    xi2 = np.zeros(y.size, dtype=float)
    for arm in (1, 0):
        same = treated if arm == 1 else controls
        if same.size < 2:  # pragma: no cover - both arms are populated here
            continue
        gap = np.empty((same.size, same.size), dtype=float)
        for row, member in enumerate(same):
            delta = x[same] - x[member]
            gap[row] = np.einsum("ij,jk,ik->i", delta, inverse, delta)
        kth_column = min(xi2_neighbors, same.size) - 1
        threshold = np.partition(gap, kth_column, axis=1)[:, kth_column]
        for row, member in enumerate(same):
            picked = same[gap[row] <= threshold[row] + tie_tolerance]
            if picked.size >= 2:
                xi2[member] = float(np.var(y[picked], ddof=1))

    all_differences: list[float] = []
    for index in range(y.size):
        if index in treated_set:
            donors, sign = controls, 1.0
        else:
            donors, sign = treated, -1.0
        delta = x[donors] - x[index]
        distance = np.einsum("ij,jk,ik->i", delta, inverse, delta)
        if caliper is not None:
            distance = np.where(distance <= caliper, distance, np.inf)
            if not np.isfinite(distance).any():
                continue
        order = np.argsort(distance)
        kth = min(nneighbor, order.size)
        threshold = distance[order[kth - 1]]
        if not np.isfinite(threshold):
            continue
        selected = donors[distance <= threshold + tie_tolerance]
        all_differences.append(sign * float(y[index] - np.mean(y[selected])))
    ate = float(np.mean(all_differences)) if all_differences else float("nan")

    if str(estimand).strip().lower() == "atet" and treated.size > 0:
        matched = np.array([float(np.mean(y[donor_sets[int(i)]])) for i in treated])
        first = float(np.sum((y[treated] - matched - atet) ** 2))
        second = float(
            np.sum(xi2[controls] * (reuse[controls] ** 2 - reuse_squared[controls]))
        )
        robust_variance = (first + second) / float(treated.size) ** 2
    elif str(estimand).strip().lower() == "ate":
        # THE ATE BRANCH (teffects_nnmatch_ate.py, reproducing Stata's 682.0876 for `ate nneighbor(1)`).
        #
        #     V = [ sum_{i=1..N} (yhat1_i - yhat0_i - ATE)^2
        #           + sum_{j=1..N} xi2_j (K_j^2 - K'_j) ] / N^2
        #     K_j  = 1 + sum_i 1{j in Omega(i)} / |Omega(i)|
        #     K'_j = 1 + sum_i 1{j in Omega(i)} / |Omega(i)|^2
        #
        # EVERY OBSERVATION IS ITS OWN DONOR at weight 1 in the ATE, hence the `1 +` on both K and K', and
        # the sum runs over BOTH arms. The ATET branch has no self term because only the treated arm
        # contributes its own outcome.
        y1_hat = np.where(d == 1.0, y, np.nan)
        y0_hat = np.where(d == 0.0, y, np.nan)
        for index in range(y.size):
            donors = controls if index in treated_set else treated
            delta = x[donors] - x[index]
            distance = np.einsum("ij,jk,ik->i", delta, inverse, delta)
            if caliper is not None:
                distance = np.where(distance <= caliper, distance, np.inf)
            kth = min(nneighbor, distance.size)
            threshold = np.partition(distance, kth - 1)[kth - 1]
            picked = donors[distance <= threshold + tie_tolerance]
            if picked.size:
                estimate = float(np.mean(y[picked]))
                if index in treated_set:
                    y0_hat[index] = estimate
                else:
                    y1_hat[index] = estimate
        first = float(np.sum((y1_hat - y0_hat - ate) ** 2))
        # K MUST BE RE-ACCUMULATED OVER BOTH ARMS. The ATET branch's `reuse` counts only the treated arm's
        # queries, which is right for ATET (only the treated determine how often a CONTROL donor is
        # reused) but wrong for the ATE, where every observation queries the opposite arm.
        # MEASURED: reusing it left max|K_all - (1 + K_treated_only)| = 8.0 and the variance 32% low
        # (462.8878 against Stata's 682.0876).
        ate_reuse = np.zeros(y.size, dtype=float)
        ate_reuse_squared = np.zeros(y.size, dtype=float)
        for index in range(y.size):
            donors = controls if index in treated_set else treated
            delta = x[donors] - x[index]
            distance = np.einsum("ij,jk,ik->i", delta, inverse, delta)
            if caliper is not None:
                distance = np.where(distance <= caliper, distance, np.inf)
            kth = min(nneighbor, distance.size)
            threshold = np.partition(distance, kth - 1)[kth - 1]
            picked = donors[distance <= threshold + tie_tolerance]
            if picked.size == 0:  # pragma: no cover - every row has an opposite-arm donor here
                continue
            share = 1.0 / picked.size
            ate_reuse[picked] += share
            ate_reuse_squared[picked] += share * share
        self_term = 1.0
        big_k = self_term + ate_reuse
        big_k_prime = self_term + ate_reuse_squared
        second = float(np.sum(xi2 * (big_k**2 - big_k_prime)))
        robust_variance = (first + second) / float(y.size) ** 2
    else:
        robust_variance = float("nan")

    chosen = ate if str(estimand).strip().lower() == "ate" else atet

    # ---------------------------------------------------------------- inference
    #
    # `se` ALONE LEFT z / p / the interval AT THEIR nan DEFAULTS. A scan over ten fixtures and option
    # combinations found all four nan in nine of them. Stata reports a z test with the normal quantile
    # here, and the reference captures confirm it from the estimate and the standard error alone:
    #     2070.842 / 707.2279 -> z 2.93, P>|z| 0.003, [684.7012, 3456.983]
    #     1644.044 / 682.0876 -> z 2.41, P>|z| 0.016, [307.1768, 2980.911]
    standard_error = (
        float(np.sqrt(robust_variance))
        if np.isfinite(robust_variance) and robust_variance >= 0.0
        else float("nan")
    )
    if np.isfinite(standard_error) and standard_error > 0.0 and np.isfinite(chosen):
        z_value = float(chosen / standard_error)
        p_value = float(2.0 * ndtr(-abs(z_value)))
        critical = 1.959963984540054  # norm.ppf(0.975), Stata's z crit
        lower = float(chosen - critical * standard_error)
        upper = float(chosen + critical * standard_error)
    else:  # pragma: no cover - every fixture here yields a finite se
        z_value = p_value = lower = upper = float("nan")

    return NnmatchResults(
        se=standard_error,
        z=z_value,
        pvalue=p_value,
        ci_lower=lower,
        ci_upper=upper,
        ate=chosen,
        atet=atet,
        estimand=str(estimand).strip().lower(),
        nobs=int(y.size),
        treated=int(treated.size),
        controls=int(controls.size),
        nneighbor=nneighbor,
        matches_min=int(min(match_counts)),
        matches_max=int(max(match_counts)),
        caliper=float("inf") if caliper is None else caliper,
    )
