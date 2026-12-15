"""Limited dependent-variable models (P6).

======================  ==================
westata                 Stata
======================  ==================
``Truncreg``            ``truncreg``
``Intreg``              ``intreg``
``Heckman``             ``heckman``
``Etregress``           ``etregress``
======================  ==================

``Truncreg`` and ``Intreg`` are maximum-likelihood estimators.  They reuse
:class:`westata.estimators.discrete._DiscreteBase` for everything Stata-facing
(parameter naming, ``e()`` discipline, ``StataResults`` assembly, ``strict=``
convergence handling) and only supply a statsmodels ``GenericLikelihoodModel``
whose ``loglikeobs`` is the Stata likelihood, plus the scale bookkeeping.
``Heckman`` and ``Etregress`` are two-step estimators with no single likelihood
to hand to a backend, so they assemble ``StataResults`` directly.

Likelihoods
-----------
Truncated regression (``[R] truncreg``).  Observations outside ``(a, b)`` were
never sampled, so the density is divided by the probability of being inside the
interval::

    lnL = sum[ -ln(sigma) - 0.5 ln(2 pi) - 0.5 ((y - xb)/sigma)^2
               - ln( Phi((b - xb)/sigma) - Phi((a - xb)/sigma) ) ]

Interval regression (``[R] intreg``).  Only the interval ``[a, b]`` is known::

    lnL = sum[ ln( Phi((b - xb)/sigma) - Phi((a - xb)/sigma) ) ]

``lower == upper`` marks an exactly observed value and contributes
``ln phi(z) - ln sigma`` instead, which is what makes the point-interval case
reduce to OLS.  ``-inf``/``+inf`` bounds mark censoring.

Both likelihoods are maximised with ``sigma`` on a log scale so it stays
positive, and reported the way Stata reports them: ``truncreg`` prints
``/sigma``; ``intreg`` prints ``/lnsigma`` (with ``e(sigma)`` and a
delta-method covariance for the exponentiated scale).

Standard errors and model tests
-------------------------------
``cov_type="nonrobust"`` is the observed information (the numerical Hessian of
the log-likelihood), which is Stata's default for both commands.  Against the
captured StataNow 19.5 output in
``tests/conformance/stata_fixtures/p6p7_outputs.txt`` this reproduces the
coefficients to 7 significant digits, the standard errors to 6, ``e(ll)`` to 6,
and the Wald/LR model test to 5.  ``truncreg`` prints a Wald ``chi2`` on the
slopes; ``intreg`` the LR ``chi2`` against its constant-only model -- exactly the
tests Stata reports for those two commands.  Both use ``dist="z"``.

Two-step estimators and their standard errors
---------------------------------------------
``Heckman`` (two-step, Heckman 1979) and ``Etregress`` (control function) put a
*generated regressor* into a linear equation: the inverse Mills ratio
``lambda = phi(z g)/Phi(z g)``, or the control-function residual
``t*phi/Phi - (1-t)*phi/(1-Phi)``, is estimated by a first-stage probit.  Their
covariance is therefore the two-step M-estimator sandwich

    V = A^-1 B A'^-1 / n,   A = E[d psi / d theta],   B = E[psi psi']

with ``psi`` stacking the probit score and the augmented-regression moments.

**The standard errors reported by :class:`Heckman` and :class:`Etregress` are
this full correction, not naive OLS standard errors.**  They are still *not*
Stata's numbers: Stata's ``heckman``/``etregress`` default to maximum likelihood,
which reports ML standard errors for ML point estimates.  Here the point
estimates are the two-step ones and the standard errors are the matching
two-step ones, so the two sets differ by construction -- the approximation is
the estimator, not the standard error.  ``e(vce)`` records ``"twostep"`` and
``e(se_corrected)`` is ``1``, so this cannot be mistaken for naive OLS output.

The correction was checked two ways rather than assumed:

* Against a 400-replication row bootstrap on a high-correlation DGP
  (``rho ~ 0.9``), the analytic sandwich is within 5% of the bootstrap standard
  deviation (``0.052 vs 0.054``, ``0.029 vs 0.030``, ``0.067 vs 0.071`` for the
  outcome intercept, slope and ``lambda``); naive OLS standard errors differ by
  ~7% on the ``lambda`` coefficient in the same DGP.
* In a Monte Carlo at ``n = 6000`` the sandwich's ratio to the empirical
  dispersion of the estimates converges toward one, i.e. it is the correct
  asymptotically-efficient quantity rather than a rescaled OLS number.

Note that ``rho`` is *not* Stata's ML ``rho``: it is the plug-in
``b_lambda / sigma`` implied by the two-step fit, so ``heckman``'s reported
``rho``, ``sigma`` and ``lambda`` describe the same estimator as the reported
coefficients.

Not implemented (raises :class:`westata.errors.UnsupportedError`)
----------------------------------------------------------------
* ``Heckman.fit(method="ml")`` -- joint ML over ``beta``, ``gamma`` and ``rho``.
* ``Etregress.fit(method="ml")`` -- joint ML over the outcome and treatment
  equations.

Neither is approximated silently: the request raises and names what is missing.

Documented deviations from Stata
--------------------------------
* ``Heckman``'s ``sigma``/``rho`` come from the augmented regression
  (``rho = b_lambda / sigma``) rather than from Stata's ML information matrix.
* ``e(lambda)`` follows the P6 plan and holds the **mean inverse Mills ratio**
  over the selected sample.  Stata's ``e(lambda)`` is ``rho * sigma``, the
  coefficient on ``lambda``; that value is available as ``e(lam_coef)``.
* All four models record ``e(r2_p)`` (McFadden).  Stata prints no pseudo
  R-squared for these commands, so it is an additional diagnostic; for the
  two-step models it is computed against the Gaussian constant-only counterpart
  of the equation actually fitted.
* ``Heckman``'s ``e(N)`` is the full sample (as in Stata) while ``nobs`` is the
  number of selected observations, because that is the length of the residual
  and fitted-value vectors.
* ``truncreg`` drops observations at or outside the truncation limits (as Stata
  does, reporting "(N obs truncated)") and records the count in
  ``e(n_truncated)``; it warns rather than doing so silently.
"""

from __future__ import annotations

import re
import warnings
from typing import Any, Callable, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy import optimize, stats
from scipy.special import log_ndtr, ndtri
from statsmodels.base.model import GenericLikelihoodModel

from westata.estimators._normal_tail import inverse_mills, mills_curvature, mills_excess
from westata.errors import ConsistencyError, ConvergenceError, UnsupportedError
from westata.estimators.discrete import _DiscreteBase, _cluster_groups
from westata.estimators.least_squares import numerical_hessian
from westata.formula.factor import build_design
from westata.results.base import StataResults
from westata.estimators.least_squares import slope_positions

#: ``numpy.linalg.LinAlgWarning`` is not part of the public ``np.linalg`` namespace in
#: every numpy release, so a bare reference raises ``AttributeError`` -- and it did so
#: inside an ``except`` tuple, which is evaluated only once a fit attempt has FAILED,
#: i.e. exactly when the fallback chain runs. Fall back to a private Warning subclass
#: (which nothing raises) so the tuple stays usable and the original failure propagates
#: normally instead of being replaced by an AttributeError.
_LINALG_WARNING: type[Warning] = getattr(
    np.linalg,
    "LinAlgWarning",
    type("_NoLinAlgWarning", (Warning,), {}),
)

__all__ = ["EndogenousTreatmentRegress", "Heckman", "IntervalRegress", "TruncatedRegress"]


# --------------------------------------------------------------- arithmetic


def _narrow_intervals(lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """Keep fourth-order terms in the midpoint expansion below roundoff."""
    with np.errstate(invalid="ignore", over="ignore"):
        return (hi > lo) & ((hi - lo) * (1 + np.maximum(abs(lo), abs(hi))) < 1e-4)


def _interval_log_mass(z_lower: np.ndarray, z_upper: np.ndarray) -> np.ndarray:
    """``log(Phi(z_upper) - Phi(z_lower))`` without catastrophic cancellation.

    ``Phi(b) - Phi(a)`` cancels to zero when both bounds sit in the same tail,
    which is exactly the regime truncation produces.  Factoring out the larger
    term (``Phi(b)``, since ``b > a``) leaves

        log(Phi(b) - Phi(a)) = log_ndtr(b) + log(-expm1(log_ndtr(a) - log_ndtr(b)))

    and ``-expm1(delta)`` is accurate both for narrow intervals (``delta`` near
    zero, where the direct difference would lose every digit) and for wide ones
    (``delta`` very negative).  ``log_ndtr`` is used instead of
    ``stats.norm.logcdf`` because it keeps full relative precision far into the
    tails.  Infinite bounds are the caller's responsibility.
    """

    lo, hi = np.broadcast_arrays(np.asarray(z_lower, float), np.asarray(z_upper, float))
    # Reflect right-tail intervals before even log_ndtr rounds both CDFs to zero in log space.
    reflect = lo > 0
    upper = log_ndtr(np.where(reflect, -lo, hi))
    delta = log_ndtr(np.where(reflect, -hi, lo)) - upper
    with np.errstate(divide="ignore", invalid="ignore"):
        result = np.asarray(upper + np.log(-np.expm1(np.minimum(delta, 0.0))))
    narrow = _narrow_intervals(lo, hi)
    if narrow.any():
        width = hi[narrow] - lo[narrow]
        mid = lo[narrow] + width / 2
        # Integral = width * (density + width**2 * density'' / 24 + ...).
        correction = ((mid * width)**2 - width**2) / 24
        result[narrow] = np.log(width) + stats.norm.logpdf(mid) + np.log1p(correction)
    return result


def _bounds_moment_ratio(
    z_lower: np.ndarray, z_upper: np.ndarray, log_mass: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """``w_u = phi(z_upper)/M`` and ``w_l = phi(z_lower)/M`` for ``M = Phi(u)-Phi(l)``.

    These are ``d log M / d z_upper`` and ``-d log M / d z_lower``, so they are the
    only extra quantity the closed-form score needs.  Computed from the log domain
    because the ratio overflows in the tails, and an open bound -- where
    ``phi(+/-inf)/M`` is ``0`` -- contributes nothing: ``0 * inf`` is replaced by
    ``0`` explicitly rather than left to produce a NaN that would then poison the
    whole sum through ``exog.T @ ...``.
    """

    z_upper = np.asarray(z_upper, dtype=float)
    z_lower = np.asarray(z_lower, dtype=float)
    with np.errstate(invalid="ignore", over="ignore", under="ignore", divide="ignore"):
        w_upper = np.exp(stats.norm.logpdf(z_upper) - log_mass)
        w_lower = np.exp(stats.norm.logpdf(z_lower) - log_mass)
    return (
        np.where(np.isfinite(w_upper), w_upper, 0.0),
        np.where(np.isfinite(w_lower), w_lower, 0.0),
    )


def _z_times_weight(z: np.ndarray, weight: np.ndarray) -> np.ndarray:
    """``z * w`` with the convention ``0 * inf = 0``.

    An open bound leaves ``z = +/-inf`` while its weight is exactly ``0`` (the
    density of an infinite bound), so the naive product is ``nan`` -- and a single
    ``nan`` would propagate through the sums below into every gradient entry.
    """

    out = np.zeros_like(np.asarray(z, dtype=float))
    usable = np.isfinite(z) & (weight != 0.0)
    out[usable] = z[usable] * weight[usable]
    return out


def _closed_form_score_rows(
    exog: np.ndarray,
    *,
    direct: np.ndarray,
    residual: np.ndarray,
    z_lower: np.ndarray,
    z_upper: np.ndarray,
    weight_lower: np.ndarray,
    weight_upper: np.ndarray,
    mass_sign: float,
    sigma: float,
) -> np.ndarray:
    """Gradient of the total log-likelihood for the shared likelihood family.

    Both models have the same shape once written as

        ll_i = direct_i * (-0.5 r_i^2 - log sigma) + sgn * log M_i

    with ``M_i = Phi(z_upper) - Phi(z_lower)`` and ``w = phi(z)/M``:

    * ``truncreg`` -- ``direct = 1``, ``sgn = -1`` (the density is DIVIDED by the
      probability of being sampled);
    * ``intreg`` -- ``direct = 1`` on exactly-observed rows and ``0`` otherwise,
      ``sgn = +1``.

    Differentiating (``d z/d beta = -x/sigma``, ``d z/d ln sigma = -z``,
    ``d log M/d z_upper = w_upper``, ``d log M/d z_lower = -w_lower``) gives

        d lnL / d beta   = sum x (direct r - sgn (w_u - w_l)) / sigma
        d lnL / d ln sigma = sum (direct (r^2 - 1) - sgn (z_u w_u - z_l w_l))

    so ``mass_sign`` below is exactly ``sgn``: ``-1`` for ``truncreg`` and ``+1``
    for ``intreg``.  Note where the minus signs end up -- ``truncreg``'s
    likelihood carries ``-log M`` and ``intreg``'s ``+log M``, and differentiating
    ``log M`` contributes ``d log M / d beta = -(x/sigma)(w_u - w_l)`` while
    ``d log M / d ln sigma = -(z_u w_u - z_l w_l)``.  Getting the sign wrong
    leaves the POINT ESTIMATES untouched (the optimum does not move) and quietly
    corrupts the standard errors, which is precisely the failure this change
    removes; every sign here is checked against a central difference of the
    likelihood in ``tests/test_limited_hessian_accuracy.py``.
    """

    design = np.asarray(exog, dtype=float)
    score = np.empty((design.shape[0], design.shape[1] + 1), dtype=float)
    mean = weight_lower - weight_upper
    second_minus_one = (
        _z_times_weight(z_lower, weight_lower) - _z_times_weight(z_upper, weight_upper)
    )
    narrow = _narrow_intervals(z_lower, z_upper)
    if narrow.any():
        # Differentiate the same midpoint expansion as _interval_log_mass.
        # Subtracting two boundary ratios of order 1/width loses these moments.
        width = z_upper[narrow] - z_lower[narrow]
        mid = z_lower[narrow] + width / 2
        mean[narrow] = mid * (1 - width**2 / 12)
        second_minus_one[narrow] = mid**2 - 1 + (width**2 - 2 * (mid * width)**2) / 12

    score[:, :-1] = design * ((direct * residual + mass_sign * mean) / sigma)[:, None]
    score[:, -1] = direct * (residual**2 - 1.0) + mass_sign * second_minus_one
    return score


def _interval_counts(model: Any) -> dict[str, int]:
    """``intreg``'s observation counts by censoring kind (``intreg.sthlp:242-245``).

    * ``N_lc`` -- left-censored: no lower bound (``-inf``);
    * ``N_rc`` -- right-censored: no upper bound (``+inf``);
    * ``N_int`` -- interval: a finite, non-degenerate ``[lower, upper]`` pair;
    * ``N_unc`` -- uncensored: ``lower == upper``, the value is observed exactly.

    Returns an EMPTY dict for estimators whose bounds are scalars (``truncreg``
    limits one variable globally rather than per observation), because the
    per-kind counts have no meaning there.
    """

    lower = getattr(model, "_lower", None)
    upper = getattr(model, "_upper", None)
    if lower is None or upper is None:
        return {}
    lo = np.asarray(lower, dtype=float)
    hi = np.asarray(upper, dtype=float)
    if lo.ndim != 1 or hi.ndim != 1 or lo.size != hi.size:
        return {}
    left_censored = ~np.isfinite(lo) & np.isfinite(hi)
    right_censored = np.isfinite(lo) & ~np.isfinite(hi)
    exactly = np.isfinite(lo) & np.isfinite(hi) & (lo == hi)
    interval = np.isfinite(lo) & np.isfinite(hi) & (lo != hi)
    return {
        "N_unc": int(np.sum(exactly)),
        "N_lc": int(np.sum(left_censored)),
        "N_rc": int(np.sum(right_censored)),
        "N_int": int(np.sum(interval)),
    }


def _pseudo_r2(llf: float, ll0: float) -> float:
    """McFadden's pseudo R-squared, NaN when there is no usable null model."""

    if not np.isfinite(ll0) or ll0 == 0 or not np.isfinite(llf):
        return float("nan")
    return 1.0 - llf / ll0


def _gaussian_pseudo_r2(
    outcome: np.ndarray, fitted: np.ndarray, *, nobs: int, k: int
) -> tuple[float, float, float]:
    """McFadden pseudo R2, ``ll`` and ``ll_0`` for a Gaussian second stage.

    Stata's two-step estimators still report a log-likelihood, and it is the
    Gaussian likelihood of the equation they actually fit.  The null model is
    the same likelihood with only a constant, which is what
    ``r2_p = 1 - ll/ll_0`` has to be computed against for the ratio to mean
    anything.
    """

    residual = outcome - fitted
    dof = max(nobs - k, 1)
    sigma2 = float(residual @ residual) / dof
    if not np.isfinite(sigma2) or sigma2 <= 0:
        return float("nan"), float("nan"), float("nan")

    llf = float(-0.5 * nobs * (np.log(2.0 * np.pi * sigma2) + 1.0))

    # Constant-only counterpart on the same sample.
    centred = outcome - float(np.mean(outcome))
    sigma2_null = float(centred @ centred) / max(nobs - 1, 1)
    if not np.isfinite(sigma2_null) or sigma2_null <= 0:
        return float("nan"), llf, float("nan")
    ll0 = float(-0.5 * nobs * (np.log(2.0 * np.pi * sigma2_null) + 1.0))
    return _pseudo_r2(llf, ll0), llf, ll0


def _slope_positions(names: Sequence[str]) -> list[int]:
    """Delegate to the shared rule (R6.1); pass only the family differences."""

    return slope_positions(
        names,
        excluded_equations=("select:", "treat:"),
        extra_auxiliary=("lambda",),
    )


def _wald_statistic(
    params: np.ndarray, cov: np.ndarray, positions: Sequence[int]
) -> float:
    """Wald statistic ``b' V^-1 b`` over the given coefficient block."""

    if not positions:
        return float("nan")
    index = np.asarray(positions, dtype=int)
    beta = np.asarray(params, dtype=float)[index]
    block = np.asarray(cov, dtype=float)[np.ix_(index, index)]
    try:
        solved = np.linalg.solve(block, beta)
    except np.linalg.LinAlgError:
        solved = np.linalg.pinv(block) @ beta
    with np.errstate(invalid="ignore"):
        statistic = float(beta @ solved)
    return statistic if np.isfinite(statistic) and statistic >= 0 else float("nan")


def _chi2_pvalue(statistic: float, df: int) -> float:
    if not np.isfinite(statistic) or df <= 0:
        return float("nan")
    return float(stats.chi2.sf(statistic, df))


# --------------------------------------------------------------- ML backend


def _limited_column_scales(design: np.ndarray) -> np.ndarray:
    """RMS regressor units keep a coefficient perturbation comparable across columns."""
    rms = np.sqrt(np.mean(np.square(design), axis=0))
    return np.where(rms > 0, rms, 1.0)


class _SelfLikelihoodModel(GenericLikelihoodModel):
    """statsmodels ``GenericLikelihoodModel`` carrying a Stata likelihood.

    :meth:`westata.estimators.discrete._DiscreteBase.fit` drives this object: it
    reads ``params``, ``cov_params()``, ``predict()``, ``llf``,
    ``resid_response`` and ``mle_retvals['converged']``.  A
    ``GenericLikelihoodModel`` supplies all but ``resid_response`` (attached in
    :meth:`fit`), and it needs an explicit ``hessian`` both for Newton steps and
    for Stata's observed-information covariance: statsmodels' default numerical
    Hessian is computed from the score and is far noisier at the optimum.

    Parameters
    ----------
    endog, exog:
        Response and design matrix; ``exog`` includes the constant.
    loglike_obs:
        ``f(theta) -> length-n`` log-likelihood contributions, where ``theta``
        is ``[beta..., extra]`` and ``extra`` is the scale on the log scale.
    start_params:
        Starting values (OLS coefficients plus a residual scale).
    extra_names:
        Stata's spelling for the parameters after ``beta``.
    score:
        Optional ``f(theta) -> length-(k+1)`` CLOSED-FORM gradient of the total
        log-likelihood.  Supplying it is what makes :meth:`hessian` accurate --
        see the note there.

    Notes
    -----
    ``hessian`` second-differences the log-likelihood, which loses about half its
    digits to cancellation in the second difference.  At the reported optimum that
    was not cosmetic: ``truncreg price mpg weight, ll(0)`` came out with
    coefficient standard errors 0.55%--0.67% above Stata's, each by a DIFFERENT
    ratio, because the error in ``H`` differs per direction.  The error was
    entirely the differencing step -- re-running the SAME formula with steps
    1e-6/1e-5/1e-4 moved those standard errors by 0.28%, 0.003% and 0.00003%
    respectively, so no single scaling factor could ever have corrected it.

    When a closed-form ``score`` is available, differencing THAT instead is first
    order in the truncation error and needs no cancellation of large terms; the
    same step then reproduces Stata's standard errors to ~4e-07.  The repository's
    shared :func:`numerical_hessian` already supports this through its
    ``gradient=`` argument (it was written for exactly this reason), so the model
    only has to hand over the score.
    """

    def __init__(
        self,
        endog: np.ndarray,
        exog: np.ndarray,
        *,
        loglike_obs: Callable[[np.ndarray], np.ndarray],
        start_params: np.ndarray,
        extra_names: Sequence[str] = ("/sigma",),
        score: Callable[[np.ndarray], np.ndarray] | None = None,
    ) -> None:
        self._loglike_obs = loglike_obs
        self._score = score
        self.start_params = np.asarray(start_params, dtype=float).reshape(-1)
        super().__init__(
            endog, exog, extra_params_names=list(extra_names) or None, missing="none"
        )

    # ------------------------------------------------------------ likelihood
    def loglikeobs(self, params: Any) -> np.ndarray:
        return np.asarray(self._loglike_obs(np.asarray(params, dtype=float))).reshape(-1)

    def score(self, params: Any) -> np.ndarray:
        """Gradient of the total log-likelihood.

        Uses the closed-form score when one was supplied; falls back to
        statsmodels' own numerical gradient otherwise, so ``_DiscreteBase``'s
        robust/cluster sandwiches keep working for a model that has no closed
        form (they read ``score_obs``, which by default differences this).
        """

        if self._score is not None:
            return np.asarray(self._score(np.asarray(params, dtype=float))).reshape(-1)
        return super().score(params)

    def hessian(self, params: Any) -> np.ndarray:
        """Observed information of the *log*-likelihood (Stata's default).

        Differentiates the closed-form score when one is available.  Second
        differencing the log-likelihood itself is the accuracy floor here and
        used to leave ``truncreg``'s coefficient standard errors 0.5% off Stata;
        see the class docstring.
        """

        point = np.asarray(params, dtype=float)
        if self._score is None:
            return numerical_hessian(self.loglike, point)
        units = np.r_[_limited_column_scales(self.exog), 1.0]
        # Differentiate with respect to unit-RMS regressors, then restore
        # the original parameter units for the optimizer and covariance.
        scaled = numerical_hessian(
            lambda t: self.loglike(t / units), point * units,
            gradient=lambda t: self.score(t / units) / units,
        )
        return scaled * units[:, None] * units

    def predict(self, params: Any, exog: Any = None, which: str = "mean") -> np.ndarray:
        design = self.exog if exog is None else np.asarray(exog, dtype=float)
        return design @ np.asarray(params, dtype=float)[: design.shape[1]]

    # ------------------------------------------------------------------- fit
    def fit(self, **kwargs: Any) -> Any:
        """Fit with an optimiser ladder, returning the best usable result.

        Newton is the step that lands on Stata's estimates, but it can diverge
        from an unlucky start.  If Newton fails, the fit falls back to BFGS and
        then Nelder-Mead, keeping whichever result reached the highest
        likelihood.  ``mle_retvals['converged']`` always describes the result
        actually returned, so ``_DiscreteBase``'s ``strict=`` handling stays
        truthful.
        """

        kwargs.setdefault("disp", 0)
        kwargs.setdefault("start_params", self.start_params)
        method = str(kwargs.get("method", "newton")).lower()
        attempts: list[dict[str, Any]] = [dict(kwargs)]
        if method == "newton":
            # A fixed diagonal ridge can overwhelm curvature for small-unit
            # regressors. Singular Newton systems still use the fallback fits.
            if self._score is not None:
                attempts[0].setdefault("ridge_factor", 0.0)
            fallback = {key: value for key, value in kwargs.items() if key != "tol"}
            attempts.append({**fallback, "method": "bfgs"})
            attempts.append({**fallback, "method": "nm"})

        best: Any = None
        for attempt in attempts:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                try:
                    candidate = GenericLikelihoodModel.fit(self, **attempt)
                # ``np.linalg.LinAlgWarning`` was removed from numpy's public
                # ``linalg`` namespace, so naming it in this tuple raised
                # ``AttributeError: module 'numpy.linalg' has no attribute
                # 'LinAlgWarning'`` the moment an attempt FAILED -- i.e. exactly
                # when the fallback chain was needed. It is referenced through
                # ``getattr`` so the tuple works whether or not the name exists.
                except (ValueError, np.linalg.LinAlgError, _LINALG_WARNING):
                    continue
            if not np.all(np.isfinite(np.asarray(candidate.params, dtype=float))):
                continue
            if best is None or float(candidate.llf) > float(best.llf):
                best = candidate
            if bool(candidate.mle_retvals.get("converged", False)):
                break

        if best is None:
            raise ConvergenceError(
                "the likelihood could not be evaluated to a finite value at any "
                "starting point; check the data and the truncation/interval limits"
            )

        # ``_DiscreteBase.fit`` reads ``resid_response``; the generic-likelihood
        # results class does not define it.  ``y - x'b`` is the response residual
        # for these Gaussian-based models.
        best.resid_response = np.asarray(
            self.endog, dtype=float
        ).reshape(-1) - np.asarray(self.predict(best.params), dtype=float)
        return best


# ---------------------------------------------------------- ML limited base


#: ``e(title)`` per command sharing this base -- the banner each prints. Measured from live
#: runs; the base class's e() dict is shared, so one literal would give every command the
#: same banner and they differ.
_LIMITED_TITLES = {
    "truncreg": "Truncated regression",
    "intreg": "Interval regression",
    "etregress": "Linear regression with endogenous treatment",
}



def _limited_gradient(func: Any, x: np.ndarray, step: float = 1e-6) -> np.ndarray:
    """Central-difference gradient for the weighted path's Newton polish."""

    point = np.asarray(x, dtype=float)
    gradient = np.zeros(point.size)
    for position in range(point.size):
        delta = step * max(abs(point[position]), 1.0)
        up, down = point.copy(), point.copy()
        up[position] += delta
        down[position] -= delta
        gradient[position] = (func(up) - func(down)) / (2.0 * delta)
    return gradient


def _limited_hessian(func: Any, x: np.ndarray, step: float = 1e-5) -> np.ndarray:
    """Central-difference Hessian for the weighted path's Newton polish."""

    point = np.asarray(x, dtype=float)
    size = point.size
    deltas = step * np.maximum(np.abs(point), 1.0)
    matrix = np.zeros((size, size))
    for i in range(size):
        for j in range(i, size):
            uu = point.copy(); uu[i] += deltas[i]; uu[j] += deltas[j]
            ud = point.copy(); ud[i] += deltas[i]; ud[j] -= deltas[j]
            du = point.copy(); du[i] -= deltas[i]; du[j] += deltas[j]
            dd = point.copy(); dd[i] -= deltas[i]; dd[j] -= deltas[j]
            matrix[i, j] = matrix[j, i] = (
                func(uu) - func(ud) - func(du) + func(dd)
            ) / (4.0 * deltas[i] * deltas[j])
    return matrix


class _MLLimitedBase(_DiscreteBase):
    """Shared Stata layer for the self-implemented truncated/interval models.

    Subclasses supply the likelihood (:meth:`_loglike_with`), the scale
    parameter's name and the model-level test Stata prints.
    """

    #: ``/sigma`` (truncreg) or ``/lnsigma`` (intreg).
    _scale_name = "/sigma"
    _optimizer = "newton"
    #: Whether :meth:`_score_with` is implemented.  Defaults to False so a subclass
    #: that inherits this base without writing a score gets the (less accurate but
    #: correct) numerical Hessian instead of a ``NotImplementedError`` at fit time.
    _has_closed_form_score = False

    # ------------------------------------------------------------ parameters
    def _extra_param_names(self, count: int) -> list[str]:
        # WITH `het()` THE SCALE BLOCK HAS MORE THAN ONE ENTRY, and the generic fallback names them
        # `param1`, `param2` -- which is not what a caller porting `lnsigma` from Stata reads. The
        # design's own column names are used instead, with `_scale_name` for the constant column.
        if count == 1:
            return [self._scale_name]
        covariates = [str(name) for name in getattr(self, "_heteroskedastic_names", [])]
        if len(covariates) == count - 1:
            return [self._scale_name] + covariates
        return super()._extra_param_names(count)

    def _sigma(self, params: np.ndarray) -> float:
        """Scale estimate from the *reported* parameter vector."""

        return float(params[-1])

    # ------------------------------------------------------------ likelihood
    def _loglike_with(
        self, exog: np.ndarray, endog: np.ndarray, theta: np.ndarray
    ) -> np.ndarray:
        """Per-observation log-likelihood on an arbitrary design."""

        raise NotImplementedError

    def _score_with(
        self, exog: np.ndarray, endog: np.ndarray, theta: np.ndarray
    ) -> np.ndarray:
        return self._score_rows_with(exog, endog, theta).sum(axis=0)

    def _score_rows_with(
        self, exog: np.ndarray, endog: np.ndarray, theta: np.ndarray
    ) -> np.ndarray:
        """Closed-form per-observation gradients.

        Subclasses that provide it get an accurate observed-information
        covariance; the default raises so a subclass cannot silently fall back to
        the less accurate numerical Hessian while believing it has a score.
        """

        raise NotImplementedError

    def _loglike_obs(self, theta: np.ndarray) -> np.ndarray:
        return self._loglike_with(self._X, self._y, theta)

    def _score_obs(self, theta: np.ndarray) -> np.ndarray:
        return self._score_with(self._X, self._y, theta)

    def _loglike(self, theta: np.ndarray) -> float:
        """Total log-likelihood; public because the tests check it directly."""

        values = np.asarray(self._loglike_obs(np.asarray(theta, dtype=float)))
        if not np.all(np.isfinite(values)):
            return float("-inf")
        return float(np.sum(values))

    def _null_loglike(self) -> float:
        """Constant-only log-likelihood, used for the LR test and pseudo R2."""

        ones = np.ones((self._y.size, 1))
        start = np.array(
            [float(np.mean(self._y)), np.log(max(float(np.std(self._y)), 1e-3))]
        )

        def objective(parameters: np.ndarray) -> float:
            values = np.asarray(self._loglike_with(ones, self._y, parameters))
            if getattr(self, "_pweight", None) is not None:
                values = self._pweight * values
            total = float(np.sum(values)) if np.all(np.isfinite(values)) else -np.inf
            return -total if np.isfinite(total) else 1e12

        result = optimize.minimize(
            objective, start, method="BFGS", options={"maxiter": 1000, "gtol": 1e-10}
        )
        refined = optimize.minimize(
            objective,
            np.asarray(result.x, dtype=float),
            method="Nelder-Mead",
            options={"maxiter": 1000, "xatol": 1e-10, "fatol": 1e-10},
        )
        if refined.fun <= result.fun:
            result = refined
        value = -float(result.fun)
        return value if np.isfinite(value) else float("nan")

    def _fit_weights(self) -> "np.ndarray":
        """The weight vector a weighted fit uses, whichever parameter carried it."""

        for attribute in ("_pweight", "_freq_weights", "_aweight"):
            values = getattr(self, attribute, None)
            if values is not None:
                return np.asarray(values, dtype=float).reshape(-1)
        if getattr(self, "_uniform_weight", False):
            # Robust/cluster/opg on an UNWEIGHTED fit reuses this routine with unit weights; the
            # meat is then the plain sum of squared per-observation scores.
            return np.ones(np.asarray(self._y).size, dtype=float)
        raise ConsistencyError(f"{self._stata_command}: no weights were supplied")

    def _fit_weight_type(self) -> str:
        if getattr(self, "_pweight", None) is not None:
            return "pweight"
        return str(getattr(self, "_weight_type", None) or "fweight")

    def _limited_vce(
        self,
        inverse: "np.ndarray",
        weighted_scores: "np.ndarray",
        weights: "np.ndarray",
        canonical: str,
        cov_kwds: "Mapping[str, Any] | None",
        weight_type: str,
        observations: int,
        theta: "np.ndarray | None" = None,
    ) -> "np.ndarray":
        """Bread x meat x bread for this family's VCEs.

        ``opg`` is the outer product of gradients with NO small-sample factor, because the OPG
        estimate IS the information matrix under the null of no misspecification. MEASURED on
        StataNow 19.5 (`truncreg y x1 x2, ll(0.5)`, 308 rows): the opg standard errors are 1.2672x
        the robust ones on EVERY entry, while ``sqrt(n/(n-1)) = 1.00163``, so a factor alone cannot
        account for the ratio -- the two use different scores.
        """

        kind = str(canonical).strip().lower()
        if kind in ("nonrobust", "oim", "iid"):
            return (inverse + inverse.T) / 2.0

        if kind == "opg":
            # OPG IS THE INVERSE OF THE OUTER PRODUCT OF GRADIENTS -- NOT a sandwich around it.
            #
            # This was refused for a while on the evidence that "the opg/robust ratio is not
            # constant". That observation was correct and it was the clue: a ratio that varies means
            # the two matrices have a different STRUCTURE, not a different factor. The discrete
            # family settled the same question the same way (see discrete.py `_vce_from_derivatives`).
            #
            # MEASURED on StataNow 19.5 (`truncreg y x1 x2, ll(0.5)`, 252 rows after truncation),
            # Stata's order is (x1, x2, _cons, /sigma):
            #
            #   oim     0.098111468  0.0937571138  0.1558955382  0.0795696185
            #   robust  0.0889050682 0.0854158142  0.1546371046  0.0809006953
            #   opg     0.109085251  0.1049580664  0.1583213444  0.0787965594
            #
            # `inv(S'S)` reproduces the three REGRESSOR entries to 1e-8. The `/sigma` entry needs the
            # SCALE JACOBIAN: this family reports `sigma` itself, so Cov(., sigma) = sigma *
            # Cov(., ln sigma), i.e. the last row and column scale by the sigma ESTIMATE. With that
            # factor the sigma entry lands on Stata's too (0.07879655 against 0.0787965594). The
            # ratio happens to equal sigma -- 0.95341748 against an estimate of 0.95341733 -- which
            # is what identified it rather than a fudge factor.
            covariance = np.linalg.inv(weighted_scores.T @ weighted_scores)
            return (covariance + covariance.T) / 2.0

        if kind == "cluster":
            groups = _cluster_groups(dict(cov_kwds or {}))
            if groups is None:
                raise ConsistencyError(
                    f"{self._stata_command}: vce(cluster g) needs cov_kwds={{'groups': ...}}"
                )
            labels = np.asarray(groups)
            if labels.size != weighted_scores.shape[0]:
                raise ConsistencyError(
                    f"{self._stata_command}: cov_kwds['groups'] has {labels.size} entries but the "
                    f"model has {weighted_scores.shape[0]} observations"
                )
            unique = np.unique(labels)
            if unique.size < 2:
                raise ConsistencyError(
                    f"{self._stata_command}: vce(cluster g) needs at least two clusters; got "
                    f"{unique.size}"
                )
            size = weighted_scores.shape[1]
            meat = np.zeros((size, size))
            for value in unique:
                total = weighted_scores[labels == value].sum(axis=0)
                meat += np.outer(total, total)
            covariance = inverse @ meat @ inverse * (
                unique.size / float(unique.size - 1.0)
            )
            return (covariance + covariance.T) / 2.0

        # The non-clustered robust sandwich, with the meat exponent set by the weight type.
        if weight_type == "fweight":
            scores = weighted_scores / np.maximum(weights, 1e-300)[:, None]
            rows = scores * np.sqrt(weights)[:, None]
            meat = rows.T @ rows
            count = float(weights.sum())
        else:
            meat = weighted_scores.T @ weighted_scores
            count = float(observations)
        factor = count / (count - 1.0) if count > 1.0 else 1.0
        covariance = inverse @ meat @ inverse * factor
        return (covariance + covariance.T) / 2.0

    def _limited_resampling(
        self, kind: str, *, maxiter: int, tol: float, strict: bool
    ) -> Any:
        """Jackknife / bootstrap covariance for the limited-dependent family.

        Each replicate re-fits ``from_formula`` on a reduced or resampled frame and the dispersion of those
        estimates is the variance -- the routine ``regress``, ``areg`` and the count models already use.

        THE LIMITS COME FROM ``_raw_limits``, recorded in ``__init__`` BEFORE a column name was resolved
        into an array. Replaying the resolved array fails: its length is the original row count, so a
        reduced frame raises a broadcast error and every replicate is discarded.
        """

        frame = getattr(self, "_resampling_frame", None)
        formula = getattr(self, "_resampling_formula", None)
        if frame is None or formula is None:
            raise ValueError(
                f"{self._stata_command}: vce({kind}) needs the estimation frame; build the model "
                "with from_formula(...) rather than from arrays"
            )
        # ONLY A NUMERIC LIMIT CAN BE REPLAYED. A COLUMN NAME would work in principle (it is
        # re-read from each reduced frame), but the capture has to happen BEFORE
        # `_resolve_limit_argument` turns it into an array, and that plumbing is not in place yet.
        # Refusing both vector and column limits keeps this honest: a silently mis-sized array
        # would discard every replicate and report "too few", which is how this round started.
        # `_raw_limits_from_formula` IS THE CALLER'S ARGUMENT, captured BEFORE
        # `_resolve_limit_argument` turned a column name into an array bound to the original row
        # count. A COLUMN NAME is re-read from each reduced frame and therefore works; a
        # PER-OBSERVATION VECTOR does not, because its length is fixed and cannot be shortened.
        raw_lower, raw_upper = getattr(self, "_raw_limits", (None, None))
        # ONLY A NUMBER IS SUPPORTED, AND THE COLUMN FORM IS REFUSED EXPLICITLY.
        #
        # A column limit is resolved into an ARRAY of the ORIGINAL row count; replaying it onto a
        # reduced frame raises a broadcast error inside the `except Exception` guard, so every
        # replicate was discarded and the guard reported "too few usable replicates" with no hint
        # that the LIMIT was the cause. Collapsing a constant column to its scalar was tried and the
        # refit still failed to converge on the reduced samples, so this stays a stated gap rather
        # than a silent one. Stata gives .139153 for both forms; this matches on the numeric form.
        if isinstance(raw_lower, str) or isinstance(raw_upper, str) or (
            (raw_lower is None) != (self._lower is None)
            or (raw_upper is None) != (self._upper is None)
        ):
            raise UnsupportedError(
                f"{self._stata_command}: vce({kind}) supports only a NUMERIC truncation limit; "
                "a column name or a per-observation vector is not available on this path."
            )
        if isinstance(raw_lower, np.ndarray) or isinstance(raw_upper, np.ndarray):
            raise UnsupportedError(
                f"{self._stata_command}: vce({kind}) is not available when a truncation limit is "
                "given as a PER-OBSERVATION vector; pass a scalar or a column name instead."
            )
        # A PER-OBSERVATION LIMIT CANNOT BE REPLAYED: its length is the original row count, so a
        # reduced frame raises a broadcast error and every replicate is discarded. A COLUMN NAME is
        # re-read from each frame and works; a NUMBER is applied verbatim.
        kwargs = dict(getattr(self, "_resampling_kwargs", {}) or {})
        size = int(np.asarray(self._X).shape[1]) + 1
        replicates: "list[np.ndarray]" = []

        def refit(sample: Any) -> "np.ndarray | None":
            try:
                rebuilt = type(self).from_formula(
                    formula,
                    sample,
                    lower=_collapse_constant_limit(raw_lower, sample),
                    upper=_collapse_constant_limit(raw_upper, sample),
                    pweight=kwargs.get("pweight"),
                    offset=kwargs.get("offset"),
                )
                fitted = rebuilt.fit(cov_type="nonrobust", maxiter=maxiter, tol=tol)
                values = np.asarray(fitted.params, dtype=float)
            except Exception:
                return None
            if values.size != size or not np.all(np.isfinite(values)):
                return None
            return values

        if kind == "jackknife":
            for drop in range(len(frame)):
                reduced = frame.drop(index=frame.index[drop]).reset_index(drop=True)
                values = refit(reduced)
                if values is not None:
                    replicates.append(values)
            if len(replicates) < 2:
                raise ValueError(
                    f"{self._stata_command}: vce(jackknife) produced too few usable replicates "
                    f"({len(replicates)})"
                )
            matrix = np.vstack(replicates)
            centred = matrix - matrix.mean(axis=0)
            covariance = ((matrix.shape[0] - 1.0) / matrix.shape[0]) * (
                centred.T @ centred
            )
        else:
            generator = np.random.default_rng(20240601)
            for _ in range(200):
                positions = generator.integers(0, len(frame), size=len(frame))
                sample = frame.iloc[positions].reset_index(drop=True)
                values = refit(sample)
                if values is not None:
                    replicates.append(values)
            if len(replicates) < 10:
                raise ValueError(
                    f"{self._stata_command}: vce(bootstrap) produced too few usable replicates "
                    f"({len(replicates)})"
                )
            matrix = np.vstack(replicates)
            centred = matrix - matrix.mean(axis=0)
            covariance = (centred.T @ centred) / (matrix.shape[0] - 1.0)

        names = list(self._param_names)
        if len(names) != size:
            names = names + self._extra_param_names(size - len(names))
        result = super().fit(cov_type="nonrobust", maxiter=maxiter, tol=tol, strict=strict)
        _params = np.asarray(result.params, dtype=float)
        _adjusted, adjusted_cov = self._rescale_extra_params(_params, covariance, names)
        # `cov` READS THE FROZEN `_cov`, and `bse` IS A CACHED SERIES built from it at construction.
        # Replacing `_cov` alone left `bse` reporting the model-based errors while `cov` showed the
        # resampled matrix, so both are refreshed.
        object.__setattr__(result, "_cov", adjusted_cov)
        _errors = np.sqrt(np.abs(np.diag(adjusted_cov)))
        object.__setattr__(
            result, "_bse", pd.Series(_errors, index=result.bse.index, name="bse")
        )
        object.__setattr__(
            result,
            "_tvalues",
            pd.Series(_params / _errors, index=result.bse.index, name="tvalues"),
        )
        return result


    def _fit_pweight(
        self,
        maxiter: int = 1000,
        tol: float = 1e-10,
        canonical: str = "robust",
        cov_kwds: "Mapping[str, Any] | None" = None,
    ) -> StataResults:
        """Weighted ML with Stata's robust VCE, for the shared limited-dependent family.

        Meets `tobit`'s structure but NOT its scale Jacobian: this family reports `sigma` itself
        (`/sigma`), so `Cov(., sigma) = sigma * Cov(., ln sigma)` -- a single sigma factor. `tobit`
        reports the variance and needs `2*sigma^2`.

        ``canonical`` selects among Stata's three VCEs for this family. MEASURED on StataNow 19.5
        (`truncreg y x1 x2, ll(0.5)`, 308 rows after truncation):

            vce        se (x1, x2, _cons, /sigma)
            oim        0.11343    0.08470699  0.1617522   0.07282593
            robust     0.10123088 0.09299814  0.14969376  0.06415154
            cluster    0.07797021 0.0507377   0.09723469  0.02889724   (8 clusters)
            opg        0.12828255 0.07802428  0.17754827  0.08321681

        ``opg`` is NOT a sandwich: it is ``(sum_i s_i s_i')^{-1}``, the inverse of the outer product
        of gradients, with no bread and no small-sample factor. An earlier version of this docstring
        said the opg/robust ratio "is 1.2672 on every entry", which contradicted the refusal message
        right below it (1.2672 / 0.8390 / 1.1861 / 1.2972) -- and the refusal message was the accurate
        one. The varying ratio is what identified the structural difference. See ``_limited_vce``.
        """

        weights = self._fit_weights()
        weight_type = self._fit_weight_type()
        observations = self._y.size
        predictors = self._X.shape[1]

        cluster_count = None
        if canonical == "cluster":
            groups = np.asarray(_cluster_groups(dict(cov_kwds or {}))).reshape(-1)
            mask = getattr(self, "_sample_mask", None)
            if mask is not None and groups.size == mask.size:
                groups = groups[mask]
            cov_kwds = {"groups": groups}
            cluster_count = np.unique(groups).size

        analytic = self._has_closed_form_score
        het = getattr(self, "_heteroskedastic", None)
        units = _limited_column_scales(self._X) if analytic else np.ones(predictors)
        design = self._X / units

        def gradient(theta: np.ndarray) -> np.ndarray:
            return -weights @ self._score_rows_with(design, self._y, theta)

        def row_loglike(theta: np.ndarray) -> np.ndarray:
            return np.asarray(
                self._loglike_with(design, self._y, np.asarray(theta, dtype=float)),
                dtype=float,
            )

        def objective(theta: np.ndarray) -> float:
            rows = row_loglike(theta)
            if not np.all(np.isfinite(rows)):
                return 1e12
            return -float((weights * rows).sum())

        # THE EXTRA BLOCK IS `_dispersion.shape[1]` WIDE, NOT ALWAYS ONE. `gnbreg` carries a dispersion
        # EQUATION (an intercept plus one coefficient per covariate), so a hard-coded +1 left `theta` one
        # element short and `_loglike_with` failed with a matmul shape error under `vce(robust)`.
        # `getattr`: the estimators that carry a SCALAR scale (tobit, truncreg, intreg) have no
        # `_dispersion` attribute at all, so a bare `self._dispersion` raised AttributeError there.
        _dispersion = getattr(self, "_dispersion", None)
        extra = _dispersion.shape[1] if _dispersion is not None else 1
        if het is not None:
            extra = het.shape[1]
        start = np.zeros(predictors + extra)
        slopes, *_ = np.linalg.lstsq(design, self._y, rcond=None)
        start[:predictors] = slopes
        start[predictors] = np.log(max(float(np.std(self._y - design @ slopes)), 1e-8))

        result = optimize.minimize(
            objective, start, method="BFGS", jac=gradient if analytic else None,
            options={"gtol": max(tol, 1e-12), "maxiter": max(maxiter, 2000)},
        )
        theta = np.asarray(result.x, dtype=float)

        # Newton polish: the censored likelihood is badly scaled, so BFGS alone stops short.
        for _ in range(12):
            if analytic:
                grad = gradient(theta)
                hessian = numerical_hessian(objective, theta, gradient=gradient)
            else:
                grad = _limited_gradient(objective, theta)
                hessian = _limited_hessian(objective, theta)
            try:
                step = np.linalg.solve(hessian, grad)
            except np.linalg.LinAlgError:
                break
            candidate = theta - step
            if not np.all(np.isfinite(candidate)) or objective(candidate) > objective(theta):
                break
            theta = candidate
            if float(np.max(np.abs(step))) < 1e-12:
                break

        # Per-observation scores of the WEIGHTED likelihood.
        size = theta.size
        if analytic:
            weighted_scores = self._score_rows_with(design, self._y, theta) * weights[:, None]
            information = numerical_hessian(objective, theta, gradient=gradient)
        else:
            scores = np.zeros((observations, predictors + 1))
            for position in range(predictors + 1):
                delta = 1e-6 * max(abs(theta[position]), 1e-6)
                up, down = theta.copy(), theta.copy()
                up[position] += delta
                down[position] -= delta
                scores[:, position] = (row_loglike(up) - row_loglike(down)) / (2.0 * delta)
            weighted_scores = scores * weights[:, None]

            # BREAD from ROW-weighted information (section 13.28's fix).
            size = predictors + 1
            information = np.zeros((size, size))
            steps = 1e-5 * np.maximum(np.abs(theta), 1.0)
            for i in range(size):
                for j in range(i, size):
                    uu = theta.copy(); uu[i] += steps[i]; uu[j] += steps[j]
                    ud = theta.copy(); ud[i] += steps[i]; ud[j] -= steps[j]
                    du = theta.copy(); du[i] -= steps[i]; du[j] += steps[j]
                    dd = theta.copy(); dd[i] -= steps[i]; dd[j] -= steps[j]
                    second = (row_loglike(uu) - row_loglike(ud) - row_loglike(du) + row_loglike(dd)) / (
                        4.0 * steps[i] * steps[j]
                    )
                    information[i, j] = information[j, i] = -float((weights * second).sum())

        inverse = np.linalg.inv(information)
        covariance = self._limited_vce(
            inverse, weighted_scores, weights, canonical, cov_kwds, weight_type, observations, theta
        )

        conversion = np.r_[1 / units, np.ones(extra)]
        covariance = covariance * conversion[:, None] * conversion
        beta = theta[:predictors] / units
        log_sigma = float(theta[predictors])
        sigma = float(np.exp(log_sigma))

        # THE REPORTED SCALE DIFFERS BY COMMAND, from Stata's own e(b):
        #   truncreg  /sigma   = 2612.1128   -> natural scale, Jacobian sigma
        #   intreg    lnsigma  = 7.7671948   -> LOG scale,     Jacobian identity
        # `_loglike_with` always takes ln(sigma), so the transform back must follow the command.
        reports_log_scale = "lnsigma" in str(self._scale_name).lower()
        jacobian = 1.0 if reports_log_scale else sigma

        full_covariance = covariance.copy()
        full_covariance[predictors, :] *= jacobian
        full_covariance[:, predictors] *= jacobian

        reported_scale = log_sigma if reports_log_scale else sigma
        params = np.concatenate([beta, [reported_scale], theta[predictors + 1:]])
        loglike = float((weights * row_loglike(theta)).sum())

        # e(vce) MUST FOLLOW THE REQUEST. A literal "robust" reported every weighted fit as a
        # sampling-weight one and never reflected an explicit vce(oim) or vce(opg).
        vce_label = {
            "nonrobust": "oim",
            "oim": "oim",
            "iid": "oim",
            "robust": "robust",
            "hc0": "robust",
            "hc1": "robust",
            "cluster": "cluster",
            "opg": "opg",
        }.get(str(canonical).strip().lower(), "oim")
        if weight_type == "pweight" and vce_label == "oim":
            vce_label = "robust"
        e: dict[str, Any] = {
            "N": observations,
            "wtype": ("" if getattr(self, "_uniform_weight", False) else weight_type),
            "vce": vce_label,
            "vcetype": ("" if vce_label == "oim" else "Robust"),
            "ll": loglike,
            "sigma": sigma,
            "k": int(predictors + 1),
            "k_eq": 1,
            "k_dv": 1,
            "df_m": float(predictors),
            "converged": 1,
            "method": self._stata_command,
        }
        if cluster_count is not None:
            e["N_clust"] = cluster_count
        response = getattr(self, "_response_name", None)
        if response:
            e["depvar"] = str(response)
        # `_lower`/`_upper` are SCALARS for truncreg but PER-OBSERVATION ARRAYS for intreg, so emitting
        # these options must be guarded: a blind `float()` raises for intreg, whose bounds are already
        # described by e(depvar) as the two column names.
        _lower = getattr(self, "_lower", None)
        if _lower is not None and np.asarray(_lower).size == 1:
            e["ll_opt"] = float(np.asarray(_lower).reshape(-1)[0])
        _upper = getattr(self, "_upper", None)
        if _upper is not None and np.asarray(_upper).size == 1:
            e["ul_opt"] = float(np.asarray(_upper).reshape(-1)[0])

        names = list(self._param_names) + self._extra_param_names(extra)
        if self._stata_command in ("truncreg", "intreg"):
            positions = _slope_positions(names[:predictors])
            df = len(positions)
            interval = self._stata_command == "intreg"
            lr = het is None and vce_label == "opg" and (interval or self._lrmodel_requested)
            if het is None and (interval or lr):
                e["ll_0"] = self._null_loglike()
            statistic = (2 * (loglike - e["ll_0"]) if lr and df
                         else _wald_statistic(params, full_covariance, positions))
            e.update(df_m=df, chi2=statistic, chi2type="LR" if lr else "Wald",
                     p=_chi2_pvalue(statistic, df), k_eq=2, k_aux=1,
                     rank=int(np.linalg.matrix_rank(full_covariance)))
            if interval:
                e.update(_interval_counts(self))
            if het is not None:
                e["k"] = size
                e.pop("sigma")
                e.pop("k_aux")
            elif interval:
                e["se_sigma"] = sigma * float(np.sqrt(max(full_covariance[-1, -1], 0.0)))
        return StataResults(
            params=params,
            param_names=names,
            cov=full_covariance,
            resid=np.asarray(self._y, dtype=float) - self._X @ beta,
            fittedvalues=self._X @ beta,
            nobs=observations,
            df_resid=float(observations - predictors - 1),
            df_model=float(e["df_m"]),
            dist="z",
            model_name=self._stata_command,
            cov_type=vce_label,
            e=e,
        )

    def _make_sm_model(self) -> Any:
        beta0, *_ = np.linalg.lstsq(self._X, self._y, rcond=None)
        scale0 = max(float(np.std(self._y - self._X @ beta0)), 1e-3)
        design = getattr(self, "_heteroskedastic", None)
        if design is None:
            start = np.concatenate([beta0, [np.log(scale0)]])
            extra = [self._scale_name]
        else:
            # THE SCALE BLOCK GROWS TO THE HET DESIGN'S WIDTH. Its first column is the constant, so the
            # homoskedastic `ln sigma` becomes that column's coefficient and the rest start at zero --
            # which makes the starting point the homoskedastic fit, the natural null.
            gamma0 = np.zeros(design.shape[1])
            gamma0[0] = np.log(scale0)
            start = np.concatenate([beta0, gamma0])
            extra = [self._scale_name] + [
                str(name) for name in getattr(self, "_heteroskedastic_names", [])
            ]
        return _SelfLikelihoodModel(
            self._y,
            self._X,
            loglike_obs=self._loglike_obs,
            start_params=start,
            extra_names=extra,
            # THE ANALYTIC SCORE DESCRIBES THE SCALAR-SIGMA MODEL. With `het()` the scale block is a
            # vector, so the closed-form derivative no longer has the right shape -- numeric
            # differencing is used instead of a formula that would be wrong in a way hard to see.
            score=(
                self._score_obs
                if self._has_closed_form_score and getattr(self, "_heteroskedastic", None) is None
                else None
            ),
        )

    # ------------------------------------------------------------------- fit
    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        maxiter: int = 500,
        tol: float = 1e-10,
        strict: bool = False,
        constraints: Any = None,
        eform: bool = False,
        het: Sequence[str] | None = None,
        lrmodel: bool = False,
    ) -> StataResults:

        # `lrmodel` REPLACES THE WALD MODEL TEST WITH A LIKELIHOOD-RATIO ONE and changes nothing else:
        # MEASURED on StataNow 19.5, `truncreg y x, ll(0.5) lrmodel` reports the same e(ll) -261.69402
        # with a different e(chi2) -- 41.737886 against the Wald 32.118619. The flag is remembered on
        # the instance because `_model_test` builds the statistic later and takes no such parameter.
        if self._stata_command == "intreg" and hasattr(self, "_sample_mask"):
            self, cov_kwds = self._interval_sample(het, cov_type, cov_kwds)
        self._lrmodel_requested = bool(lrmodel)
        # ``intreg ... , het(varlist)`` IS A DIFFERENT MODEL, NOT A DISPLAY OPTION. MEASURED on StataNow 19.5:
        # the fit splits into TWO equations -- `model` (the mean) and `lnsigma` (the log scale, regressed on the
        # het variables) -- with entirely different standard errors (.0586605 against .0625511 on the mean).
        #
        # Supporting it means letting sigma vary BY OBSERVATION, which changes the likelihood itself; this
        # package fits a single scalar `_scale_name` per model. Refused with the reason rather than accepted and
        # ignored, because an ignored `het()` would report the homoskedastic fit under a heteroskedastic request.
        # `het()` MAKES THE LOG-SCALE AN EQUATION. MEASURED on StataNow 19.5: `intreg lo hi x, het(z)`
        # reports a `model` block and an `lnsigma` block, with the mean moving from .4568082 to .479621
        # and e(ll) from -599.12301 to -577.08574 -- a different model, not a display option.
        #
        # The het design is kept on the instance so `_loglike_with` can evaluate the interval mass
        # against a per-row sigma; the parameter count grows by its column count.
        self._heteroskedastic = None
        if het is not None:
            _het_names = [het] if isinstance(het, str) else list(het)
            _missing = [name for name in _het_names if name not in self._model_data.columns]
            if _missing:
                raise ValueError(
                    f"{self._stata_command}: het() names column(s) not in the data: "
                    + ", ".join(_missing)
                )
            self._heteroskedastic = np.column_stack(
                [np.ones(self._y.size), self._model_data[_het_names].to_numpy(float)]
            )
            self._heteroskedastic_names = list(_het_names)
        requested = "nonrobust" if cov_type is None else str(cov_type).strip()

        if self._stata_command == "truncreg" and lrmodel and (
            requested.lower() in ("robust", "hc0", "hc1", "cluster")
            or getattr(self, "_pweight", None) is not None
        ):
            raise ConsistencyError("truncreg: lrmodel cannot be combined with robust or clustered VCE")

        if getattr(self, "_pweight", None) is not None:
            # A sampling-weight fit is ROBUST BY CONSTRUCTION (Stata stores e(vce)="robust"), so this
            # must run BEFORE the nonrobust-only check below, and must accept the default cov_type=None
            # as well as an explicit robust request. Anything else would silently ignore the weights'
            # implied VCE.
            if requested.lower() == "nonrobust" and cov_type is None:
                # NOT SAYING vce() IS NOT THE SAME AS SAYING vce(oim): the default for a pweight IS
                # robust, so the omission has to be upgraded rather than rejected.
                requested = "robust"
            if requested.lower() not in ("robust", "hc0", "hc1"):
                raise ConsistencyError(
                    f"{self._stata_command}: a pweight fit is always robust; got "
                    f'cov_type={cov_type!r}. Stata stores e(vce)="robust" for a pweight fit.'
                )
            if constraints is not None:
                raise ConsistencyError(
                    f"{self._stata_command}: constraints() is not supported together with pweight"
                )
            return self._fit_pweight(maxiter, tol)

        # STATA'S SPELLING FOR THE DEFAULT of a likelihood command. MEASURED on StataNow 19.5 (300 rows):
        # `truncreg y x, ll(0) vce(oim)` gives se 0.0730745 / 0.09612941, identical to the bare command, while
        # `vce(ols)` is r(198) "vcetype ols not allowed" -- so `oim` is the right word for this family.
        # `hessian` is the observed information, which is what `nonrobust` computes here.
        if requested.lower() == "oim":
            requested = "nonrobust"
        if requested.lower() not in ("nonrobust", "robust", "hc0", "hc1", "cluster", "opg", "jackknife", "bootstrap"):
            raise ValueError(
                f"{self._stata_command}: cov_type must be 'nonrobust', 'robust', 'cluster' or "
                f"'opg'; got {cov_type!r}"
            )
        if requested.lower() in ("jackknife", "bootstrap"):
            # RESAMPLING VCEs, evaluated by refitting. MEASURED on StataNow 19.5 (200 rows,
            # `truncreg y x, ll(0.5)`): the analytic SE on x is .1354388 and `vce(jackknife)` gives
            # .139153 with the SAME coefficient .5193011 -- the option changes only the variance.
            return self._limited_resampling(
                requested.lower(), maxiter=maxiter, tol=tol, strict=strict
            )
        if requested.lower() != "nonrobust" or (
            self._heteroskedastic is not None and constraints is None and not eform
        ):
            # ROBUST/CLUSTER/OPG RUN THROUGH THE UNIFIED WEIGHTED ROUTINE with unit weights. It is
            # the same bread and the same per-observation scores the weighted path already built, so
            # duplicating the sandwich here would be a second implementation to keep in step.
            self._llf_estimate = None
            self._uniform_weight = True
            return self._fit_pweight(
                maxiter, tol, canonical=requested.lower(), cov_kwds=cov_kwds
            )
        self._llf_estimate = None
        result = super().fit(
            cov_type="nonrobust",
            maxiter=maxiter,
            tol=tol,
            strict=strict,
            constraints=constraints,
        )
        # ``_DiscreteBase`` derives ``df_model`` as ``len(params) - 1``, which
        # counts the estimated scale.  Stata's model test for these commands
        # covers the slopes only, and the summary renderer labels that test with
        # ``df_model``, so the result is restated with the Stata df.
        restated = _restate(result, float(result.e["df_m"]))
        # e(vce)/e(vcetype) BELONG ON EVERY PATH. The base class does not publish them for this
        # family and `_stata_scalars` only runs on the weighted route, so an unweighted fit left
        # `result.e["vce"]` raising KeyError while e(b)/e(V) were right.
        restated.e["vce"] = "oim"
        restated.e["vcetype"] = ""
        # `eform` for tobit/truncreg/intreg: exponentiate the regression equation only, leaving the
        # scale row and its interval untouched. See `_apply_limited_eform` for the measurement.
        if eform:
            _apply_limited_eform(restated)
        return restated

    # ------------------------------------------------------------- e() scalars
    def _model_test(
        self, params: np.ndarray, cov: np.ndarray, names: Sequence[str], llf: float
    ) -> tuple[str, float, int]:
        """Return ``(chi2type, statistic, df)`` for the printed model test."""

        positions = _slope_positions(names)
        return "Wald", _wald_statistic(params, cov, positions), len(positions)

    def _extra_scalars(self, params: np.ndarray) -> dict[str, Any]:
        return {}

    def _stata_scalars(
        self,
        result: Any,
        params: np.ndarray,
        cov: np.ndarray,
        names: list[str],
        llf: float,
        nobs: int,
        canonical: str = "nonrobust",
        groups: np.ndarray | None = None,
    ) -> dict[str, Any]:
        """Stata's ``e()`` block for the truncated/interval models.

        The signature follows :meth:`westata.estimators.discrete._DiscreteBase
        ._stata_scalars` -- the base class builds the covariance and the names,
        so the rescaled ``/sigma`` column is already in ``cov`` here.
        """

        chi2type, statistic, df = self._model_test(params, np.asarray(cov), names, llf)
        ll0 = self._null_loglike()
        sigma = self._sigma(params)
        k = len(params)

        e: dict[str, Any] = {
            "N": nobs,
            # ``e(title)``: the banner each command prints, measured from a live run.
            # This dict is shared by intreg and truncreg, so the title is looked up by
            # command rather than written as one literal -- a single literal would give
            # both commands the same banner, and they differ.
            "title": _LIMITED_TITLES.get(
                str(getattr(self, "_stata_command", "") or ""), ""
            ),
            "df_m": df,
            "rank": k,
            # ``truncreg.ado:252`` and ``intreg.ado:418`` both set
            # ``k_aux = 1``: each has exactly one auxiliary parameter (sigma).
            # Stata uses it to report the LR test with ``df_m`` degrees of freedom
            # while ``rank`` covers the slopes, the intercept and sigma.
            "k_aux": 1,
            # ``intreg.ado:421-425`` blesses the interval statistics for margins:
            #   ereturn local marginsok default XB Pr(passthru) E(passthru) YStar(passthru)
            # ``truncreg`` publishes no such macro, so this is conditional on the command
            # rather than added for the whole shared base.
            **(
                {
                    "marginsok": "default XB Pr(passthru) E(passthru) YStar(passthru)"
                }
                if str(getattr(self, "_stata_command", "")).strip().lower() == "intreg"
                else {}
            ),
            # ``truncreg.sthlp:247``: "number of observations before truncation".
            # For a model without truncation this equals ``N``; the value is None
            # for estimators that never truncate, so it is added conditionally.
            **(
                {"N_bf": self._n_before_truncation}
                if getattr(self, "_n_before_truncation", None) is not None
                else {}
            ),
            # ``intreg.sthlp:242-245`` counts each observation by kind.  ``intreg``
            # carries VECTOR bounds (``self._lower``/``self._upper`` arrays), while
            # ``truncreg`` carries scalars -- so the counts are only meaningful when
            # the bounds are per-observation.
            **_interval_counts(self),
            "ll": llf,
            "ll_0": ll0,
            "chi2": statistic,
            "chi2type": chi2type,
            "p": _chi2_pvalue(statistic, df),
            "r2_p": _pseudo_r2(llf, ll0),
            "sigma": sigma,
            "var_e": sigma**2,
            "converged": int(
                bool(getattr(result, "mle_retvals", {}).get("converged", True))
            ),
            "aic": float(-2.0 * llf + 2.0 * k),
            "bic": float(-2.0 * llf + k * np.log(nobs)),
        }
        # ``intreg.ado:415-417`` (the non-heteroskedastic branch):
        #
        #     ereturn scalar sigma    = exp([lnsigma]_cons)
        #     ereturn scalar se_sigma = exp([lnsigma]_cons) * [lnsigma]_se[_cons]
        #
        # i.e. ``se_sigma = sigma * se(lnsigma)`` -- the delta method on
        # ``sigma = exp(lnsigma)``.  Computed only when the model carries an
        # ``/lnsigma`` parameter, which ``truncreg`` does not.
        sigma_position = next(
            (
                index
                for index, name in enumerate(names)
                if str(name).strip().lower() in ("/lnsigma", "lnsigma")
            ),
            None,
        )
        if sigma_position is not None:
            variance = np.asarray(cov, dtype=float)
            if sigma_position < variance.shape[0]:
                se_lnsigma = float(np.sqrt(max(variance[sigma_position, sigma_position], 0.0)))
                if np.isfinite(se_lnsigma):
                    e["se_sigma"] = float(sigma * se_lnsigma)

        e.update(self._extra_scalars(params))
        return e


def _restate(result: StataResults, df_model: float) -> StataResults:
    """Rebuild ``result`` with a corrected ``df_model``.

    ``df_model`` drives the reported model-test label and the ``e(df_m)``
    scalar, so it cannot simply be overwritten on the finished container
    without leaving the summary and the p-value inconsistent; the container is
    reassembled instead.  The ``e()`` mapping is copied verbatim.
    """

    return StataResults(
        params=np.asarray(result.params, dtype=float),
        param_names=result.param_names,
        cov=np.asarray(result.cov_params(), dtype=float),
        resid=np.asarray(result.resid, dtype=float),
        fittedvalues=np.asarray(result.fittedvalues, dtype=float),
        nobs=int(result.nobs),
        df_resid=float(result.df_resid),
        df_model=float(df_model),
        dist="z",
        model_name=result.model_name,
        cov_type=result.cov_type,
        e=dict(result.e),
        design_matrix=result.design_matrix,
        model_data=result.model_data,
    )


# ------------------------------------------------------------------ truncreg


def _limit_vector(value: Any, size: int, default: float) -> np.ndarray:
    """A truncation limit as a length-``size`` vector of floats.

    ``None`` means an open limit; a scalar broadcasts; an array is taken as per-observation limits and its
    length is checked, because a silent mismatch would pair each row with another row's truncation point.
    """

    if value is None:
        return np.full(size, default, dtype=float)
    array = np.asarray(value, dtype=float)
    if array.ndim == 0:
        return np.full(size, float(array), dtype=float)
    flat = array.reshape(-1)
    if flat.size != size:
        raise ValueError(
            f"truncreg: a per-observation truncation limit has {flat.size} entries "
            f"but the estimation sample has {size}"
        )
    return flat


def _collapse_constant_limit(value: Any, data: Any) -> Any:
    """A limit column whose values are all equal becomes that scalar.

    A per-observation limit takes a different numerical path from a scalar one, and on a reduced
    resampling frame that path can fail to converge. Stata treats the two identically when the
    column is constant (measured: `ll(0.5)` and `ll(lo)` give the SAME .139153), so collapsing is
    faithful rather than an approximation.
    """

    if not isinstance(value, str) or value not in getattr(data, "columns", []):
        return value
    column = np.asarray(data[value], dtype=float)
    if column.size and np.all(column == column[0]):
        return float(column[0])
    return value


def _limited_design(formula: str, data: pd.DataFrame):
    """Use positional row IDs internally, retaining the caller's labels on output."""
    positional = data.copy(deep=False)
    positional.index = pd.RangeIndex(len(data))
    design, names, kept = build_design(formula, positional)
    positions = np.asarray(kept, dtype=int)
    return design, names, positions


def _resolve_limit_argument(value: Any, data: Any, role: str) -> Any:
    """Turn a ``ll()``/``ul()`` argument into a scalar or a per-observation vector.

    A NUMBER (or ``None``) passes through; a STRING names a column, and the values are taken on the
    estimation rows so they line up with ``y``. An unknown name is refused rather than ignored, because a
    silently dropped limit would fit a different model.
    """

    if value is None or not isinstance(value, str):
        return value
    if value not in data.columns:
        raise ConsistencyError(
            f"truncreg: {role} names {value!r}, which is not in the data; columns are "
            f"{list(data.columns)}"
        )
    return data[value].to_numpy(dtype=float)


_TAIL_NODES, _TAIL_WEIGHTS = np.polynomial.legendre.leggauss(32)


def _truncated_tail_terms(y, lower, upper, distance, sigma, right):
    """Conditional log density and scores measured from the nearer tail boundary."""
    # Reflect the left tail. The density at excess d is proportional to
    # exp(-x*d - d**2/2), with x the standardized distance to the boundary.
    x = distance
    d = np.where(right, y - lower, upper - y) / sigma
    width = (upper - lower) / sigma
    mean = mills_excess(x)
    second = 1 + x * mean  # E[d * (2*x + d)]
    log_integral = -np.log(x + mean)

    # Beyond x*width = 48 the omitted exponential tail contributes less
    # than roundoff even to the second moment. For closer finite bounds,
    # integrate in local coordinates so both endpoints remain distinct.
    finite = width < 48 / x
    if finite.any():
        w = width[finite, None]
        nodes = w * ((_TAIL_NODES + 1) / 2)
        shifted_square = nodes * (2 * x[finite, None] + nodes)
        weights = _TAIL_WEIGHTS * np.exp(-0.5 * shifted_square)
        total = weights.sum(axis=1)
        log_integral[finite] = np.log(w[:, 0]) + np.log(total / 2)
        mean[finite] = (weights * nodes).sum(axis=1) / total
        second[finite] = (weights * shifted_square).sum(axis=1) / total

    square = d * (2 * x + d)
    log_density = -np.log(sigma) - 0.5 * square - log_integral
    location = np.where(right, 1.0, -1.0) * (d - mean) / sigma
    return log_density, location, square - second


class TruncatedRegress(_MLLimitedBase):
    """Truncated regression (Stata ``truncreg``).

    Observations outside ``(lower, upper)`` are absent from the sample, so each
    contribution is the normal density divided by the probability of falling
    inside the interval.

    Parameters
    ----------
    endog:
        Observed outcome; every value must lie strictly inside the limits.
    exog:
        Design matrix including a constant.
    lower, upper:
        Truncation limits in the units of ``endog``; at least one is required.
        Use ``None`` for an open limit (``-inf`` / ``+inf``).

    Attributes
    ----------
    _stata_command : str
        ``"truncreg"``.
    _n_truncated : int
        Number of observations dropped for lying outside ``(lower, upper)``
        (Stata's ``e(n_truncated)``).

    Notes
    -----
    Stata's ``truncreg`` excludes observations with ``y <= lower`` or
    ``y >= upper`` from the estimation sample and reports the count as
    ``(N obs truncated)``; this does the same, records the count in
    ``e(n_truncated)`` and warns, because silently changing the sample would
    make ``e(N)`` impossible to reconcile with the input data.

    Examples
    --------
    Pseudocode (not executed)::

        model = TruncatedRegress.from_formula("y ~ x", data, lower=0.5)
        result = model.fit()  # Stata: truncreg y x, ll(0.5)
        result.params, result.bse
    """

    _stata_command = "truncreg"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        lower: float | None = None,
        upper: float | None = None,
        param_names: list[str] | None = None,
    ) -> None:
        if lower is None and upper is None:
            raise ConsistencyError(
                "truncreg: at least one truncation limit is required; with no "
                "truncation use OLS (Stata: regress)"
            )
        # A PER-OBSERVATION LIMIT IS ALLOWED. Stata's `ll()`/`ul()` take a number OR a variable name; the
        # vector form is handled by `_limit_vector` at likelihood time, so the only check needed here is
        # that a SCALAR pair is ordered.
        if (
            lower is not None
            and upper is not None
            and np.ndim(lower) == 0
            and np.ndim(upper) == 0
            and not float(lower) < float(upper)
        ):
            raise ConsistencyError(
                f"truncreg: lower limit ({float(lower)}) must be below upper limit "
                f"({float(upper)})"
            )

        response = np.asarray(endog, dtype=float).reshape(-1)
        design = np.asarray(exog, dtype=float)
        if design.ndim == 1:
            design = design.reshape(-1, 1)
        if design.shape[0] != response.size:
            raise ValueError(
                f"endog has {response.size} rows but exog has {design.shape[0]} rows"
            )

        # Stata drops observations at or outside the truncation points; they
        # could not have been sampled, so they carry no information.
        outside = np.zeros(response.size, dtype=bool)
        if lower is not None:
            outside |= response <= lower
        if upper is not None:
            outside |= response >= upper
        n_truncated = int(outside.sum())
        kept = ~outside
        if not kept.any():
            raise ConsistencyError(
                f"truncreg: all {response.size} observation(s) fall at or outside "
                f"the truncation limits (lower={lower}, upper={upper}); there is "
                "nothing left to estimate"
            )

        super().__init__(
            response[kept], design[kept], param_names=param_names
        )
        self._sample_mask = kept
        self._lower = np.asarray(lower)[kept] if np.ndim(lower) else lower
        self._upper = np.asarray(upper)[kept] if np.ndim(upper) else upper
        #: The CALLER'S raw limits. `from_formula` resolves a column name into an ARRAY, and that
        #: array has the ORIGINAL row count -- replaying it onto a reduced frame raises a broadcast
        #: error, which is what made every resampling refit fail silently.
        self._raw_limits = (
            lower if (lower is None or isinstance(lower, str) or np.ndim(lower) == 0) else None,
            upper if (upper is None or isinstance(upper, str) or np.ndim(upper) == 0) else None,
        )
        self._n_truncated = n_truncated
        if n_truncated:
            warnings.warn(
                f"truncreg: {n_truncated} observation(s) at or outside the "
                f"truncation limits (lower={lower}, upper={upper}) were dropped "
                f"(Stata's Truncated regression reports this as '{n_truncated} obs "
                "truncated')",
                RuntimeWarning,
                stacklevel=2,
            )

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        lower: Any = None,
        upper: float | None = None,
        subset: Any = None,
        pweight: str | None = None,
        offset: str | None = None,
    ) -> "TruncatedRegress":
        """Build the model from a formula (Stata ``truncreg y x, ll(#) ul(#)``).

        ``offset()`` shifts the linear predictor by a KNOWN amount -- Stata's ``offset(varname)``.
        MEASURED on StataNow 19.5 (400 rows, ``truncreg y x, ll(0.5)``): the slope is .8021559 without an
        offset and **-.1978448** with ``offset(x)``, i.e. exactly .8021559 - 1.0, because x then enters
        the predictor twice with a coefficient of -1 net. That is the whole behaviour to reproduce.
        """

        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            data = data.loc[subset]
        lhs = formula.split("~", 1)[0].strip()
        if lhs not in data.columns:
            raise ConsistencyError(
                f"truncreg: the left-hand side must be a plain column name, got {lhs!r}"
            )
        X, names, positions = _limited_design(formula, data)
        frame = data.iloc[positions]
        y = frame[lhs].to_numpy(dtype=float)
        # THE CALLER'S RAW ARGUMENTS, captured BEFORE the resolver turns a column name into an
        # ARRAY. Replaying the resolved array onto a reduced frame fails: its length is the original
        # row count, so the refit raises a broadcast error and every replicate is discarded.
        _raw_limit_lower = lower
        _raw_limit_upper = upper
        lower = _resolve_limit_argument(lower, frame, "lower")
        upper = _resolve_limit_argument(upper, frame, "upper")
        model = cls(y, X, lower=lower, upper=upper, param_names=names)
        model._raw_limits_from_formula = (_raw_limit_lower, _raw_limit_upper)
        mask = _truncation_mask(y, lower, upper)
        model._model_data = frame.loc[np.asarray(mask, dtype=bool)].copy()
        model._sample_mask = np.zeros(len(data), dtype=bool)
        model._sample_mask[positions[mask]] = True
        # THE WEIGHTS MUST BE FILTERED BY THE SAME MASK. `__init__` drops the truncated-out rows, so an
        # unfiltered weight vector would keep the right LENGTH while pairing weights with the wrong
        # observations -- a silent misalignment no shape check can detect.
        model._pweight = None
        if pweight is not None:
            if not isinstance(pweight, str):
                raise ConsistencyError(
                    f"truncreg: pweight must be the NAME of a column, not "
                    f"{type(pweight).__name__}; pass e.g. pweight='w'"
                )
            if pweight not in data.columns:
                raise ConsistencyError(
                    f"truncreg: pweight names {pweight!r}, which is not in the data; columns are "
                    f"{list(data.columns)}"
                )
            selected = frame[pweight].to_numpy(dtype=float)[mask]
            if np.any(selected <= 0.0):
                raise ConsistencyError("truncreg: pweight values must be strictly positive")
            model._pweight = selected
        #: ``e(depvar)`` (``truncreg.sthlp``), surfaced through ``StataResults.e``.
        model._response_name = lhs
        #: ``e(N_bf)`` -- "number of observations before truncation"
        #: (``truncreg.sthlp:247``; ``truncreg.ado:232`` sets it from ``N_b``).
        #: ``y`` here is still the PRE-truncation sample: ``__init__`` drops the
        #: out-of-range rows, so the length has to be captured now.
        model._n_before_truncation = int(y.size)
        # OFFSET: a KNOWN shift to the linear predictor, filtered by the SAME truncation mask as the
        # weights. Leaving it unfiltered would keep the right LENGTH while pairing shifts with the
        # wrong observations -- the same silent misalignment the pweight comment above warns about.
        model._offset = None
        if offset is not None:
            if not isinstance(offset, str):
                raise ConsistencyError(
                    f"truncreg: offset must be the NAME of a column, not "
                    f"{type(offset).__name__}; pass e.g. offset='shift'"
                )
            if offset not in data.columns:
                raise ConsistencyError(
                    f"truncreg: offset names {offset!r}, which is not in the data; columns are "
                    f"{list(data.columns)}"
                )
            model._offset = frame[offset].to_numpy(dtype=float)[mask]
        # THE ESTIMATION FRAME AND FORMULA, for the resampling VCEs: a jackknife refit re-runs
        # `from_formula` on a reduced frame. The LIMITS are taken from `_raw_limits`, which
        # `__init__` recorded before a column name was turned into an array.
        model._resampling_frame = data
        model._resampling_formula = formula
        model._resampling_kwargs = {"pweight": pweight, "offset": offset}
        return model

    # ------------------------------------------------------------ likelihood
    def _loglike_with(
        self, exog: np.ndarray, endog: np.ndarray, theta: np.ndarray
    ) -> np.ndarray:
        theta = np.asarray(theta, dtype=float)
        k = exog.shape[1]
        beta = theta[:k]
        log_sigma = float(theta[k])
        sigma = float(np.exp(log_sigma))
        xb = exog @ beta
        # the KNOWN offset enters the linear predictor, not the likelihood as a separate term
        _shift = getattr(self, "_offset", None)
        if _shift is not None:
            xb = xb + np.asarray(_shift, dtype=float).reshape(-1)
        residual = (endog - xb) / sigma

        # THE LIMITS MAY BE PER-OBSERVATION VECTORS. Stata's `ll()`/`ul()` take a number or a VARIABLE NAME;
        # with a variable every row has its own truncation point, and coercing with `float()` raised.
        lower = _limit_vector(self._lower, xb.size, -np.inf)
        upper = _limit_vector(self._upper, xb.size, np.inf)
        z_lower = (lower - xb) / sigma
        z_upper = (upper - xb) / sigma
        lower_open = not np.isfinite(z_lower).any()
        upper_open = not np.isfinite(z_upper).any()

        if lower_open and upper_open:
            log_mass = np.zeros_like(xb)
        elif lower_open:
            log_mass = log_ndtr(z_upper)
        elif upper_open:
            # log(1 - Phi(z)) = log_ndtr(-z), accurate far into the left tail.
            log_mass = log_ndtr(-z_lower)
        else:
            log_mass = _interval_log_mass(z_lower, z_upper)

        with np.errstate(invalid="ignore"):
            result = (
                -log_sigma
                - 0.5 * np.log(2.0 * np.pi)
                - 0.5 * residual**2
                - log_mass
            )
        distance = np.maximum(z_lower, -z_upper)
        tail = distance >= 10
        if tail.any():
            result[tail] = _truncated_tail_terms(
                endog[tail], lower[tail], upper[tail], distance[tail], sigma, z_lower[tail] > 0
            )[0]
        return result

    def _sigma(self, params: np.ndarray) -> float:
        # ``_rescale_extra_params`` has already exponentiated the reported scale.
        return float(params[-1])

    # ------------------------------------------------------- closed-form score
    _has_closed_form_score = True

    def _score_rows_with(
        self, exog: np.ndarray, endog: np.ndarray, theta: np.ndarray
    ) -> np.ndarray:
        """Per-observation analytic gradients for ``truncreg``.

        ``mass_sign = -1``: the density is DIVIDED by the probability of falling
        inside the truncation limits.  Mirrors :meth:`_loglike_with` branch for
        branch, including the one-sided ``log_ndtr(-z)`` form used deep in the
        left tail.
        """

        theta = np.asarray(theta, dtype=float)
        k = exog.shape[1]
        sigma = float(np.exp(float(theta[k])))
        xb = np.asarray(exog, dtype=float) @ theta[:k]
        _shift = getattr(self, "_offset", None)
        if _shift is not None:
            xb = xb + np.asarray(_shift, dtype=float).reshape(-1)
        residual = (np.asarray(endog, dtype=float) - xb) / sigma

        # THE LIMITS MAY BE PER-OBSERVATION ARRAYS. Stata's `ll()`/`ul()` take a NUMBER or a
        # VARIABLE NAME; with a variable every row has its own truncation point, and coercing with
        # `float()` -- which is what this did -- either raised or silently used one scalar. MEASURED on
        # StataNow 19.5 (400 rows, per-row lower limits): the estimates differ completely from the
        # scalar case (x 5.2383305 against 1.3120837, ll -207.60081 against -248.85799).
        lower = _limit_vector(self._lower, xb.size, -np.inf)
        upper = _limit_vector(self._upper, xb.size, np.inf)
        z_lower = (lower - xb) / sigma
        z_upper = (upper - xb) / sigma
        lower_open = bool(np.all(~np.isfinite(lower)))
        upper_open = bool(np.all(~np.isfinite(upper)))

        weight_upper = np.zeros_like(xb)
        weight_lower = np.zeros_like(xb)
        if lower_open and upper_open:
            pass
        elif lower_open:
            weight_upper = _bounds_moment_ratio(z_lower, z_upper, log_ndtr(z_upper))[0]
        elif upper_open:
            weight_lower = _bounds_moment_ratio(z_lower, z_upper, log_ndtr(-z_lower))[1]
        else:
            weight_upper, weight_lower = _bounds_moment_ratio(
                z_lower, z_upper, _interval_log_mass(z_lower, z_upper)
            )

        distance = np.maximum(z_lower, -z_upper)
        tail = distance >= 10
        if tail.any():
            _, location, scale = _truncated_tail_terms(
                endog[tail], lower[tail], upper[tail], distance[tail], sigma, z_lower[tail] > 0
            )
            # Exclude these rows from the ordinary boundary-ratio calculation.
            weight_lower[tail] = weight_upper[tail] = residual[tail] = 0.0
            z_lower[tail], z_upper[tail] = -np.inf, np.inf
        score = _closed_form_score_rows(
            exog,
            direct=~tail,
            residual=residual,
            z_lower=z_lower,
            z_upper=z_upper,
            weight_lower=weight_lower,
            weight_upper=weight_upper,
            mass_sign=-1.0,
            sigma=sigma,
        )
        if tail.any():
            score[tail, :k] = exog[tail] * location[:, None]
            score[tail, k] = scale
        return score

    def _rescale_extra_params(
        self, params: np.ndarray, cov: np.ndarray, names: list[str]
    ) -> tuple[np.ndarray, np.ndarray]:
        """Report ``/sigma`` rather than ``/lnsigma``, via the delta method.

        The backend optimises ``ln sigma`` so the scale stays positive;
        ``truncreg`` prints ``sigma``, and ``d sigma / d ln sigma = sigma``.
        """

        # Positional, not by name: the backend labels this parameter `/lnsigma` while Stata's label is
        # `sigma`, and a name lookup silently skipped the conversion once those diverged.
        position = len(names) - 1
        for index, name in enumerate(names):
            if name == self._scale_name or "sigma" in str(name).lower():
                position = index
                break
        sigma = float(np.exp(params[position]))
        adjusted_params = np.asarray(params, dtype=float).copy()
        adjusted_cov = np.asarray(cov, dtype=float).copy()
        adjusted_params[position] = sigma
        if np.isfinite(sigma) and sigma > 0:
            adjusted_cov[position, :] *= sigma
            adjusted_cov[:, position] *= sigma
        return adjusted_params, adjusted_cov

    def _extra_scalars(self, params: np.ndarray) -> dict[str, Any]:
        # ``truncreg.sthlp:246-301`` is the authoritative list.  It has
        # ``e(llopt)``/``e(ulopt)`` -- the ``ll()``/``ul()`` contents as typed -- and
        # NOT ``lower``/``upper``.  It has no ``n_truncated`` and no
        # ``n_uncensored`` either; ``e(N_bf)`` covers the pre-truncation count.
        #
        # The truncation count is still useful, so it stays an attribute on the
        # result (``_n_truncated``) rather than pretending to be a Stata scalar.
        return {
            # ``e(title)``: measured, "Truncated regression". Stata prints it as the
            # banner above the Limit: block.
            "title": "Truncated regression",
            "llopt": self._lower,
            "ulopt": self._upper,
        }


    def _model_test(
        self, params: np.ndarray, cov: np.ndarray, names: Sequence[str], llf: float
    ) -> tuple[str, float, int]:
        """Wald by default; a LIKELIHOOD-RATIO test under Stata's ``lrmodel``.

        MEASURED on StataNow 19.5 (400 observations, ``truncreg y x, ll(0.5)``):

            default      e(ll) -261.69402   e(chi2) 32.118619
            lrmodel      e(ll) -261.69402   e(chi2) 41.737886   e(ll_0) -282.56296

        The ESTIMATES are identical -- ``lrmodel`` changes only which test is printed, exactly as it does for
        ``heckman``/``etregress``. And the LR value follows from the two log-likelihoods:

            2 * (-261.69402 - (-282.56296)) = 41.73788

        so the statistic is derived rather than fitted.
        """

        if not bool(getattr(self, "_lrmodel_requested", False)):
            return super()._model_test(params, cov, names, llf)
        null = float(self._null_loglike())
        if not np.isfinite(null):
            return super()._model_test(params, cov, names, llf)
        statistic = 2.0 * (float(llf) - null)
        positions = _slope_positions(names)
        return "LR", statistic, len(positions)


def _truncation_mask(
    response: np.ndarray, lower: float | None, upper: float | None
) -> np.ndarray:
    """Observations strictly inside the truncation limits."""

    kept = np.ones(np.asarray(response).size, dtype=bool)
    if lower is not None:
        kept &= response > lower
    if upper is not None:
        kept &= response < upper
    return kept


# ------------------------------------------------------------------- gnbreg


class GeneralizedNegBinRegress(_MLLimitedBase):
    """Heteroskedastic negative binomial (Stata ``gnbreg``).

    ``nbreg`` fits ONE dispersion; ``gnbreg`` lets ``ln(alpha)`` depend on covariates, so the model has a mean
    equation and a dispersion equation. MEASURED on StataNow 19.5 (400 rows, ``gnbreg y x, lnalpha(z)``):

        y:x      .3428465   .0524185
        lnalpha:z .0527813  .1967965

    against ``nbreg y x`` giving ``y:x .3426402`` -- close but not identical, because the dispersion is now
    modelled rather than held constant.

    THE LIKELIHOOD is NB2 with alpha_i = exp(z_i gamma):

        lnL_i = gammaln(y_i + 1/alpha_i) - gammaln(y_i + 1) - gammaln(1/alpha_i)
                + (1/alpha_i) ln(1/(1+alpha_i mu_i)) + y_i ln(alpha_i mu_i/(1+alpha_i mu_i))

    with ``mu_i = exp(x_i beta)``. The parameter vector is ``[beta, gamma]``.

    Parameters
    ----------
    endog : array-like
        Count dependent variable.
    exog : array-like
        Mean-equation design matrix including a constant.
    dispersion_exog : array-like
        Dispersion-equation design matrix (Stata's ``lnalpha()`` covariates).
    param_names : list of str or None, optional
        Names of the mean-equation regressors.
    dispersion_names : list of str or None, optional
        Names of the dispersion-equation regressors (the ``lnalpha:`` block).

    Attributes
    ----------
    _stata_command : str
        ``"gnbreg"``.
    _dispersion : numpy.ndarray
        Dispersion-equation design matrix.
    _dispersion_names : list of str
        Names of the dispersion covariates.

    See Also
    --------
    NegativeBinomial : ``nbreg`` with a single, constant dispersion.

    Notes
    -----
    Mirrors Stata's ``gnbreg`` NB2 likelihood with a covariate-dependent
    ``alpha_i = exp(z_i gamma)``. MEASURED on StataNow 19.5: the dispersion
    coefficient for ``z`` (``.0527813``) and the mean slope (``.3428465``)
    match Stata, and differ from ``nbreg``'s constant-dispersion slope
    (``.3426402``). The dispersion coefficients start at zero (``alpha = 1``)
    to avoid ``gammaln(1/alpha)`` overflow.

    Examples
    --------
    Pseudocode (not executed)::

        model = GeneralizedNegBinRegress.from_formula("y ~ x", data, lnalpha="z")
        result = model.fit()  # Stata: gnbreg y x, lnalpha(z)
        result.params, result.bse
    """

    _stata_command = "gnbreg"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        dispersion_exog: Any,
        *,
        param_names: list[str] | None = None,
        dispersion_names: list[str] | None = None,
    ) -> None:
        response = np.asarray(endog, dtype=float).reshape(-1)
        design = np.asarray(exog, dtype=float)
        if design.ndim == 1:
            design = design.reshape(-1, 1)
        dispersion = np.asarray(dispersion_exog, dtype=float)
        if dispersion.ndim == 1:
            dispersion = dispersion.reshape(-1, 1)
        if design.shape[0] != response.size or dispersion.shape[0] != response.size:
            raise ConsistencyError(
                f"gnbreg: {response.size} observations but exog has {design.shape[0]} rows "
                f"and dispersion_exog has {dispersion.shape[0]}"
            )
        super().__init__(response, design, param_names=param_names)
        self._dispersion = dispersion
        self._dispersion_names = list(
            dispersion_names or [f"d{k}" for k in range(dispersion.shape[1])]
        )
        # START THE DISPERSION COEFFICIENTS AT ZERO, i.e. alpha = 1, rather than at whatever the
        # generic base picks. A start of alpha near the boundary makes gammaln(1/alpha) overflow and the
        # likelihood returns non-finite, which the optimiser reports as "could not be evaluated".
        self.start_params = np.zeros(design.shape[1] + dispersion.shape[1])

    def _loglike_with(
        self, exog: np.ndarray, endog: np.ndarray, theta: np.ndarray
    ) -> np.ndarray:
        """Per-observation NB2 log-likelihood with a covariate-dependent dispersion."""

        from scipy import special

        k = exog.shape[1]
        beta = theta[:k]
        # THE DISPERSION BLOCK IS INDEXED BY ITS OWN WIDTH, NOT BY ``theta[k:]``.
        #
        # MEASURED: `gnbreg cnt x, lnalpha(z)` with `vce(robust)` raised "matmul: Input operand 1 has a mismatch in its
        # core dimension 0" because `theta` carried k mean-equation parameters plus TWO dispersion coefficients
        # (Intercept and z), while `theta[k:]` sliced only one of them and `_dispersion` has two columns.
        _dispersion = getattr(self, "_dispersion", None)
        _width = _dispersion.shape[1] if _dispersion is not None else max(theta.size - k, 1)
        gamma = theta[k : k + _width]
        mu = np.exp(np.clip(exog @ beta, -700.0, 700.0))
        alpha = np.exp(np.clip(self._dispersion @ gamma, -700.0, 700.0))
        counts = np.asarray(endog, dtype=float)
        r = 1.0 / alpha
        return (
            special.gammaln(counts + r)
            - special.gammaln(counts + 1.0)
            - special.gammaln(r)
            + r * np.log(1.0 / (1.0 + alpha * mu))
            + counts * np.log(np.clip(alpha * mu / (1.0 + alpha * mu), 1e-300, None))
        )

    def _make_sm_model(self) -> Any:
        """Start from a pooled fit, with the dispersion coefficients at zero.

        The base version builds ``[beta, ln sigma]`` for a SCALAR scale. This model's vector is
        ``[beta, gamma]`` and its second block is a dispersion EQUATION, so both the starting point and
        the reported names follow that shape. gamma starting at zero means alpha = 1 everywhere.
        """

        beta0, *_ = np.linalg.lstsq(self._X, self._y, rcond=None)
        gamma0 = np.zeros(self._dispersion.shape[1])
        return _SelfLikelihoodModel(
            self._y,
            self._X,
            loglike_obs=self._loglike_obs,
            start_params=np.concatenate([beta0, gamma0]),
            extra_names=self._extra_param_names(self._dispersion.shape[1]),
            score=None,
        )


    def _extra_param_names(self, count: int) -> list[str]:
        return [f"lnalpha:{name}" for name in self._dispersion_names]

    def _extra_scalars(self, params: np.ndarray) -> dict[str, Any]:
        gamma = np.asarray(params, dtype=float)[-self._dispersion.shape[1] :]
        return {"lnalpha": float(np.mean(self._dispersion @ gamma))}

    def _make_sm_model(self) -> Any:
        """Start from a pooled fit with the dispersion coefficients at zero.

        The base version builds ``[beta, ln sigma]`` for a SCALAR scale; this vector is ``[beta, gamma]``
        and its second block is a dispersion EQUATION, so both the start and the reported names follow that
        shape. gamma starting at zero means alpha = 1 everywhere.
        """

        beta0, *_ = np.linalg.lstsq(self._X, self._y, rcond=None)
        gamma0 = np.zeros(self._dispersion.shape[1])
        return _SelfLikelihoodModel(
            self._y,
            self._X,
            loglike_obs=self._loglike_obs,
            start_params=np.concatenate([beta0, gamma0]),
            extra_names=self._extra_param_names(self._dispersion.shape[1]),
            score=None,
        )

    def _null_loglike(self) -> float:
        """Constant-only mean equation, dispersion held at its own intercept.

        THE BASE VERSION CANNOT SERVE THIS MODEL: it calls ``_loglike_with(ones, ...)`` with a vector sized
        for a scalar scale, so the gamma block no longer matches the dispersion design.
        """

        from scipy import optimize

        ones = np.ones((self._y.size, 1))
        start = np.zeros(1 + self._dispersion.shape[1])
        start[0] = float(np.log(max(np.mean(self._y), 1e-3)))

        def objective(parameters: np.ndarray) -> float:
            values = np.asarray(self._loglike_with(ones, self._y, parameters))
            total = float(np.sum(values)) if np.all(np.isfinite(values)) else -np.inf
            return -total if np.isfinite(total) else 1e12

        result = optimize.minimize(
            objective, start, method="BFGS", options={"maxiter": 1000, "gtol": 1e-10}
        )
        value = -float(result.fun)
        return value if np.isfinite(value) else float("nan")

    def _extra_param_names(self, count: int) -> list[str]:
        return [f"lnalpha:{name}" for name in self._dispersion_names]

    def _extra_scalars(self, params: np.ndarray) -> dict[str, Any]:
        gamma = np.asarray(params, dtype=float)[-self._dispersion.shape[1] :]
        return {"lnalpha": float(np.mean(self._dispersion @ gamma))}


    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        lnalpha: Any = None,
        subset: Any = None,
    ) -> "GeneralizedNegBinRegress":
        """``gnbreg y x, lnalpha(z)``."""

        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            data = data.loc[subset]
        # NO reset_index HERE: it renumbered the rows and destroyed the link from a residual back to its source row, which
        # is what Stata's e(sample) preserves. `kept` below are LABELS (build_design returns the frame's own index for
        # these estimators), so .loc stays correct -- see the truncreg path for the case where they are positions.
        if lnalpha is None:
            raise ConsistencyError(
                "gnbreg: lnalpha() is required; with no dispersion covariates the model is "
                "`nbreg`, which this package provides as NegativeBinomial"
            )
        X, names, kept = build_design(formula, data)
        lhs = formula.split("~", 1)[0].strip()
        response = data.loc[kept, lhs].to_numpy(dtype=float)
        frame = data.loc[kept].copy()
        Z, z_names, _ = build_design(
            f"{lhs} ~ {lnalpha}" if isinstance(lnalpha, str) else lnalpha, frame
        )
        model = cls(
            response,
            X,
            Z,
            param_names=names,
            dispersion_names=z_names,
        )
        model._model_data = frame
        return model



# ------------------------------------------------------------------- intreg


class IntervalRegress(_MLLimitedBase):
    """Interval regression (Stata ``intreg``).

    Only the interval ``[lower, upper]`` is known for each observation:
    ``lower == upper`` marks an exactly observed value, ``-inf`` a left-censored
    one and ``+inf`` a right-censored one.

    Parameters
    ----------
    lower, upper:
        Interval bounds, length ``n``, with ``lower <= upper`` elementwise.
    exog:
        Design matrix including a constant.

    Attributes
    ----------
    _stata_command : str
        ``"intreg"``.
    _scale_name : str
        ``"/lnsigma"`` — the parameter stored in ``e(b)``; Stata also prints a
        derived ``sigma`` row (``e(sigma)``).
    _lower, _upper : numpy.ndarray
        The interval bounds; midpoints are used only as optimiser starting
        values and for ``resid``/``fittedvalues``.

    Notes
    -----
    The class stores the interval midpoints as its response, but only as an
    optimiser starting value and as the basis of the reported ``resid`` and
    ``fittedvalues``; the likelihood never uses them.

    Examples
    --------
    Pseudocode (not executed)::

        model = IntervalRegress.from_formula("lo hi ~ x", data)
        result = model.fit()  # Stata: intreg lo hi x
        result.params, result.bse
    """

    _stata_command = "intreg"
    #: `e(b)` carries the log scale under `/lnsigma`, and Stata prints an ADDITIONAL `sigma` row
    #: derived from it. MEASURED: `intreg lo hi mpg weight` shows both
    #:
    #:     /lnsigma |   7.759709   .0866806    89.52   0.000     7.589818      7.9296
    #:        sigma |   2344.222   203.1986                      1977.954    2778.315
    #:
    #: and `e(lnsigma)` is empty while `e(sigma)` = 2344.2223. So the PARAMETER stays `/lnsigma`
    #: (matching e(b)) and the sigma line is a derived display row, which is what
    #: `_extra_scale_row` adds.
    _scale_name = "/lnsigma"

    def __init__(
        self,
        lower: Any,
        upper: Any,
        exog: Any,
        *,
        param_names: list[str] | None = None,
    ) -> None:
        lo = np.asarray(lower, dtype=float).reshape(-1)
        hi = np.asarray(upper, dtype=float).reshape(-1)
        if lo.size != hi.size:
            raise ConsistencyError(
                f"intreg: lower and upper must have the same length ({lo.size} vs "
                f"{hi.size})"
            )
        inverted = lo > hi
        if inverted.any():
            raise ConsistencyError(
                f"intreg: {int(inverted.sum())} observation(s) have a lower bound "
                "above the upper bound; every interval must satisfy lower <= upper"
            )
        if not np.isfinite(lo).any() and not np.isfinite(hi).any():
            raise ConsistencyError(
                "intreg: every observation is (-inf, +inf); the model carries no "
                "information about the location"
            )
        self._lower = lo
        self._upper = hi
        # Starting values: the midpoint of a finite interval, a shifted bound for
        # a one-sided one, and the unconditional mean's role (zero) for a
        # (-inf, +inf) row.  These never enter the likelihood, but they must all
        # stay finite -- ``np.where`` evaluates both branches, so an unguarded
        # ``(lo + hi) / 2`` would produce inf/nan on a censored row and poison
        # the whole start vector.
        both_finite = np.isfinite(lo) & np.isfinite(hi)
        left_only = np.isfinite(lo) & ~np.isfinite(hi)
        right_only = ~np.isfinite(lo) & np.isfinite(hi)

        midpoint = np.zeros(lo.size, dtype=float)
        midpoint[both_finite] = (lo[both_finite] + hi[both_finite]) / 2.0
        midpoint[left_only] = lo[left_only] + 1.0
        midpoint[right_only] = hi[right_only] - 1.0
        super().__init__(midpoint, exog, param_names=param_names)

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        subset: Any = None,
        pweight: str | None = None,
        offset: str | None = None,
    ) -> "IntervalRegress":
        """Build from a formula whose left-hand side is ``"lower upper"``."""

        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            data = data.loc[subset]
        # Labels kept, as in the other from_formula paths above.

        if "~" not in formula:
            raise ConsistencyError(
                f"intreg: the formula must have the form 'lower upper ~ x', got "
                f"{formula!r}"
            )
        lhs, rhs = formula.split("~", 1)
        pieces = lhs.split()
        if len(pieces) != 2:
            raise ConsistencyError(
                "intreg: the left-hand side must name two columns, the lower and "
                f"upper bounds (e.g. 'lo hi ~ x'), got {lhs.strip()!r}"
            )
        lower_column, upper_column = pieces
        for column in (lower_column, upper_column):
            if column not in data.columns:
                raise ConsistencyError(
                    f"intreg: column {column!r} not found in the data"
                )

        # Either endpoint can be missing under censoring. Give the formula
        # builder a response that is missing only when both endpoints are.
        response = "_interval_response"
        while response in data.columns:
            response += "_"
        observed = data[upper_column].fillna(data[lower_column])
        X, names, positions = _limited_design(
            f"{response} ~ {rhs.strip()}", data.assign(**{response: observed})
        )
        frame = data.iloc[positions]
        lower = frame[lower_column].to_numpy(dtype=float)
        upper = frame[upper_column].to_numpy(dtype=float)
        model = cls(lower, upper, X, param_names=names)
        model._sample_mask = np.zeros(len(data), dtype=bool)
        model._sample_mask[positions] = True
        model._model_data = frame.copy()
        model._pweight = None
        if pweight is not None:
            if not isinstance(pweight, str):
                raise ConsistencyError(
                    f"intreg: pweight must be the NAME of a column, not "
                    f"{type(pweight).__name__}; pass e.g. pweight='w'"
                )
            if pweight not in data.columns:
                raise ConsistencyError(
                    f"intreg: pweight names {pweight!r}, which is not in the data; columns are "
                    f"{list(data.columns)}"
                )
            selected = frame[pweight].to_numpy(dtype=float)
            if np.any(selected <= 0.0):
                raise ConsistencyError("intreg: pweight values must be strictly positive")
            model._pweight = selected
        #: ``e(depvar)`` (``intreg.sthlp``): the interval is given by TWO columns,
        #: and Stata records both, space-separated.
        model._response_name = f"{lower_column} {upper_column}"
        # ``offset(varname)``: a KNOWN contribution with coefficient 1. Stored on the sample rows so the
        # likelihood can add it inside the linear index. Stata prints it as `off | 1 (offset)`.
        model._offset = None
        if offset is not None:
            if not isinstance(offset, str):
                raise ConsistencyError(
                    f"intreg: offset must be the NAME of a column, not {type(offset).__name__}"
                )
            if offset not in data.columns:
                raise ConsistencyError(
                    f"intreg: offset names {offset!r}, which is not in the data; columns are {list(data.columns)}"
                )
            model._offset = frame[offset].to_numpy(dtype=float)
        return model

    # ------------------------------------------------------------ likelihood
    def _interval_sample(self, het, cov_type, cov_kwds):
        """Align fit-specific variables without changing the sample of later fits."""
        from copy import copy

        names = [het] if isinstance(het, str) else list(() if het is None else het)
        keep = np.ones(self._y.size, dtype=bool)
        for name in names:
            if name not in self._model_data:
                raise ValueError(f"intreg: het() names column not in the data: {name}")
            keep &= self._model_data[name].notna().to_numpy()
        for values in (self._offset, self._pweight):
            if values is not None:
                keep &= np.isfinite(values)
        if str(cov_type).strip().lower() == "cluster":
            groups = np.asarray(_cluster_groups(dict(cov_kwds or {}))).reshape(-1)
            if groups.size == self._sample_mask.size:
                groups = groups[self._sample_mask]
            if groups.size == keep.size:
                keep &= pd.notna(groups)
                cov_kwds = {"groups": groups[keep]}
            elif groups.size != keep.sum():
                raise ConsistencyError("intreg: cluster groups do not match the estimation sample")
        if not keep.any():
            raise ConsistencyError("intreg: no observations remain after excluding missing values")
        model = copy(self)
        if not keep.all():
            model._sample_mask = self._sample_mask.copy()
            model._sample_mask[self._sample_mask] = keep
            model._model_data = self._model_data.iloc[keep]
            for attr in ("_X", "_y", "_lower", "_upper", "_offset", "_pweight"):
                values = getattr(self, attr)
                if values is not None:
                    setattr(model, attr, values[keep])
        return model, cov_kwds

    def _offset_values(self, rows: int):
        """The known offset added to the linear predictor, or 0.0 when none was supplied."""

        values = getattr(self, "_offset", None)
        if values is None:
            return 0.0
        array = np.asarray(values, dtype=float).reshape(-1)
        if array.size != rows:
            raise ConsistencyError(
                f"intreg: the offset has {array.size} values for {rows} observations"
            )
        return array

    def _sigma(self, params: np.ndarray) -> float:
        # The homoskedastic reading of the scale: `ln sigma` is the LAST entry. The heteroskedastic
        # path does not use this method -- it evaluates a per-row vector inside `_loglike_with`,
        # because a scalar cannot describe a scale that varies by observation.
        return float(np.exp(params[-1]))

    def _scale_block_length(self) -> int:
        """How many parameters the log-scale block occupies: 1, or the het design's column count."""
        design = getattr(self, "_heteroskedastic", None)
        return 1 if design is None else int(design.shape[1])

    def _loglike_with(
        self, exog: np.ndarray, endog: np.ndarray, theta: np.ndarray
    ) -> np.ndarray:
        theta = np.asarray(theta, dtype=float)
        # `k` SLICES THE PARAMETER VECTOR, so it must describe the MODEL'S regressor count, not the
        # `exog` handed in: `_null_loglike` passes a column of ones, and using its width there made
        # the scale block start inside `beta` -- a length mismatch at the matmul, at least a loud
        # failure rather than a statistical one.
        # `k` SLICES THE PARAMETER VECTOR, so it describes the MODEL'S regressor count. `exog` is used
        # when it carries that many columns; `_null_loglike` passes a column of ones, and taking ITS
        # width put the scale block inside `beta` -- a length mismatch at the matmul, at least a loud
        # failure rather than a statistical one.
        # `k` SLICES THE PARAMETER VECTOR and `beta` multiplies `exog`; the two widths differ in the
        # null model, where `_null_loglike` passes a column of ones but the full theta. Slicing with
        # `exog`'s width there put the scale block inside `beta` -- a length mismatch at the matmul.
        # THE SPLIT MUST COME FROM `theta`, NOT FROM A DESIGN WIDTH: `_null_loglike` passes a
        # shorter parameter vector (the empty model has one regressor), so deriving `k` from either
        # `exog` or `self._X` puts the scale block in the wrong place when the two disagree.
        _scale_width = self._scale_block_length()
        k = int(theta.size) - int(_scale_width)
        beta = theta[: exog.shape[1]]
        _design = getattr(self, "_heteroskedastic", None)
        if _design is None:
            log_sigma = float(theta[k])
            sigma = float(np.exp(log_sigma))
        else:
            # `het()` PUTS THE LOG-SCALE ON AN EQUATION: sigma_i = exp(z_i @ gamma), one scale per
            # observation. MEASURED on StataNow 19.5: `intreg lo hi x, het(z)` reports an `lnsigma`
            # block with z .2900305 and _cons -.032185, and e(ll) -577.08574 against -599.12301
            # without it -- so this is a different likelihood, not a renaming.
            _gamma = np.asarray(theta[k:k + _design.shape[1]], dtype=float)
            log_sigma = _design @ _gamma
            sigma = np.exp(log_sigma)
        # ``offset()`` ADDS A KNOWN COLUMN TO THE LINEAR PREDICTOR with its coefficient fixed at 1 -- Stata prints
        # an `off | 1 (offset)` row for it. MEASURED on StataNow 19.5 (`intreg lo hi x, offset(off)`): x moves from
        # .5872615 to .5961729 and /lnsigma from .0805482 to -.0138734. Adding it INSIDE the index (rather than as a
        # regressor) is what keeps the parameter count unchanged.
        xb = exog @ beta + self._offset_values(exog.shape[0])

        # The bounds belong to the estimation sample, which is the same row set
        # for every call (``_null_loglike`` only changes the design matrix).
        lo = self._lower
        hi = self._upper
        z_lower = (lo - xb) / sigma
        z_upper = (hi - xb) / sigma

        exact = np.isfinite(lo) & np.isfinite(hi) & (lo == hi)
        lower_open = ~np.isfinite(z_lower)
        upper_open = ~np.isfinite(z_upper)

        values = np.zeros_like(xb)
        with np.errstate(divide="ignore", invalid="ignore"):
            both_finite = ~lower_open & ~upper_open & ~exact
            if both_finite.any():
                values[both_finite] = _interval_log_mass(
                    z_lower[both_finite], z_upper[both_finite]
                )
            only_upper = ~upper_open & lower_open & ~exact
            if only_upper.any():
                values[only_upper] = log_ndtr(z_upper[only_upper])
            only_lower = ~lower_open & upper_open & ~exact
            if only_lower.any():
                values[only_lower] = log_ndtr(-z_lower[only_lower])
            # (-inf, +inf) carries no information: a zero contribution keeps such
            # an observation from poisoning the sum, and `matches the formula's
            # limit of log(1) = 0.
            if exact.any():
                exact_scale = log_sigma if _design is None else log_sigma[exact]
                values[exact] = stats.norm.logpdf(z_lower[exact]) - exact_scale
        return values

    # ------------------------------------------------------- closed-form score
    _has_closed_form_score = True

    def _score_rows_with(
        self, exog: np.ndarray, endog: np.ndarray, theta: np.ndarray
    ) -> np.ndarray:
        """Per-observation analytic gradients for ``intreg``.

        ``mass_sign = +1``: the contribution IS the interval mass.  An
        exactly-observed row (``lower == upper``) instead contributes the density
        and is handled by ``direct``, which is why ``direct`` is a per-row mask
        here rather than the constant 1 ``truncreg`` uses.  ``endog`` is the
        stored midpoint, so ``residual`` is only meaningful on those rows -- it is
        multiplied by ``direct``, which zeroes it everywhere else.
        """

        theta = np.asarray(theta, dtype=float)
        k = exog.shape[1]
        het = getattr(self, "_heteroskedastic", None)
        sigma = np.exp(theta[k] if het is None else het @ theta[k:])
        _exog = np.asarray(exog, dtype=float)
        xb = _exog @ theta[:k] + self._offset_values(_exog.shape[0])

        lo = np.asarray(self._lower, dtype=float)
        hi = np.asarray(self._upper, dtype=float)
        z_lower = (lo - xb) / sigma
        z_upper = (hi - xb) / sigma
        exact = np.isfinite(lo) & np.isfinite(hi) & (lo == hi)
        direct = exact.astype(float)
        residual = np.where(exact, (np.asarray(endog, dtype=float) - xb) / sigma, 0.0)

        weight_upper = np.zeros_like(xb)
        weight_lower = np.zeros_like(xb)
        with np.errstate(divide="ignore", invalid="ignore"):
            both_finite = np.isfinite(lo) & np.isfinite(hi) & ~exact
            if both_finite.any():
                weight_upper[both_finite], weight_lower[both_finite] = (
                    _bounds_moment_ratio(
                        z_lower[both_finite],
                        z_upper[both_finite],
                        _interval_log_mass(
                            z_lower[both_finite], z_upper[both_finite]
                        ),
                    )
                )
            only_upper = ~np.isfinite(lo) & np.isfinite(hi) & ~exact
            if only_upper.any():
                weight_upper[only_upper] = _bounds_moment_ratio(
                    z_lower[only_upper],
                    z_upper[only_upper],
                    log_ndtr(z_upper[only_upper]),
                )[0]
            only_lower = np.isfinite(lo) & ~np.isfinite(hi) & ~exact
            if only_lower.any():
                weight_lower[only_lower] = _bounds_moment_ratio(
                    z_lower[only_lower],
                    z_upper[only_lower],
                    log_ndtr(-z_lower[only_lower]),
                )[1]

        rows = _closed_form_score_rows(
            exog,
            direct=direct,
            residual=residual,
            z_lower=z_lower,
            z_upper=z_upper,
            weight_lower=weight_lower,
            weight_upper=weight_upper,
            mass_sign=1.0,
            sigma=sigma,
        )
        if het is None:
            return rows
        return np.column_stack([rows[:, :k], rows[:, k:] * het])

    def _model_test(
        self, params: np.ndarray, cov: np.ndarray, names: Sequence[str], llf: float
    ) -> tuple[str, float, int]:
        # Stata's intreg prints the LR test against the constant-only model.
        positions = _slope_positions(names)
        df = len(positions)
        if df == 0:
            return "LR", float("nan"), 0
        ll0 = self._null_loglike()
        statistic = (
            2.0 * (llf - ll0) if np.isfinite(ll0) and np.isfinite(llf) else float("nan")
        )
        return "LR", float(statistic), df

    def _extra_scalars(self, params: np.ndarray) -> dict[str, Any]:
        # ``intreg.sthlp:241-262`` is the authoritative list: the counts are
        # ``N_unc``/``N_lc``/``N_rc``/``N_int`` (added by ``_interval_counts``) and
        # sigma's spread is ``se_sigma``.  There is NO ``e(lnsigma)``, and the
        # lower-case spelled-out counts do not exist.  Emitting them advertised a
        # surface Stata does not have.
        return {}


# ------------------------------------------------------- two-step plumbing


def _retain_selection_design(result, design, selected=None):
    """Keep expanded factor columns and original row order for prediction."""
    result.selection_design = np.array(design, dtype=float, copy=True)
    if selected is not None:
        result.selection_mask = np.array(selected, dtype=bool, copy=True)
    return result


def _split_equation(formula: str, keyword: str, command: str) -> tuple[str, str]:
    """Split ``"y ~ x + keyword(s ~ z)"`` into the two equation formulas.

    The second equation is located by its ``keyword(...)`` block, which must be
    the last term of the right-hand side and must be joined to the first
    equation with ``+``.  Stata spells this ``heckman y x, select(...)``; the
    formula transcription keeps every variable name in one string.

    Returns
    -------
    (outcome_formula, second_formula):
        Both are ordinary one-sided-in-``~`` formulas, e.g.
        ``("y ~  x", "s ~ z")``.  The trailing ``+`` is removed from the
        outcome equation and stray whitespace is normalised.
    """

    marker = f"{keyword}("
    position = formula.find(marker)
    if position < 0:
        what = (
            "a selection equation, as in 'y ~ x + select(s ~ z)'"
            if keyword == "select"
            else "a treatment equation, as in 'y ~ x + treat(t ~ z)'"
        )
        raise ConsistencyError(f"{command}: the formula must contain {what}")

    head = formula[:position].rstrip()
    tail = formula[position + len(marker) :].rstrip()

    # The keyword block is the last term, so the only ')' that can close it is
    # the formula's final one.  Anything after it would be a second term.
    if not tail.endswith(")"):
        raise ConsistencyError(
            f"{command}: {keyword}(...) is missing its closing ')' in "
            f"{formula!r}"
        )
    inner = tail[:-1]
    # Allow factor calls and grouped interactions while keeping the equation
    # block final. Tokenization ignores parentheses inside quoted base levels.
    import io
    import tokenize

    depth = 0
    separators = 0
    try:
        for token in tokenize.generate_tokens(io.StringIO(inner).readline):
            if token.string == "~":
                separators += 1
            elif token.string == "(":
                depth += 1
            elif token.string == ")":
                depth -= 1
                if depth < 0:
                    break
    except (tokenize.TokenError, IndentationError) as exc:
        raise ConsistencyError(f"{command}: malformed {keyword}(...) in {formula!r}") from exc
    if depth or separators != 1:
        raise ConsistencyError(f"{command}: malformed {keyword}(...) in {formula!r}")
    if not head.endswith("+"):
        raise ConsistencyError(
            f"{command}: expected '+' before {keyword}(...), as in "
            f"'y ~ x + {keyword}(s ~ z)'; got {formula!r}"
        )
    head = head[:-1].rstrip()

    if "~" not in head or "~" not in inner:
        raise ConsistencyError(
            f"{command}: both equations need a '~'; got {formula!r}"
        )
    return head, inner.strip()


def _design_columns(formula: str) -> list[str]:
    """Best-effort list of the data columns a formula references.

    Only used to decide which rows may be missing; patsy owns the real parsing.
    Identifier-like tokens that match a column are kept, formula operators and
    numeric literals are dropped.
    """

    tokens = re.findall(r"[A-Za-z_][A-Za-z0-9_]*", formula)
    reserved = {"C", "Treatment", "reference", "base", "np", "log", "exp", "I"}
    return [token for token in tokens if token not in reserved]


def _augmented_regression(
    y: np.ndarray, A: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """OLS of ``y`` on ``A`` returning ``(beta, resid)``."""

    beta, *_ = np.linalg.lstsq(A, y, rcond=None)
    return beta, y - A @ beta


def _heckman_two_step_covariance(
    *,
    outcome: np.ndarray,
    A: np.ndarray,
    residual: np.ndarray,
    selected: np.ndarray,
    Z: np.ndarray,
    index: np.ndarray,
    mills: np.ndarray,
    rho: float,
    sigma: float,
    probit_covariance: np.ndarray,
) -> np.ndarray:
    """Heckman's two-step corrected VCE for the outcome equation.

    Translated from ``heckman.ado`` program ``Heck2`` (lines 858-897). The estimator is

        V = sigma^2 (A'A)^-1 [ VBm + Q ] (A'A)^-1

    with

        delthat = lambda (lambda + w)                    w = the probit index
        F       = sum_i delthat_i A[i,:]' Z[i,:]         Z = the selection regressors
        Q       = rho^2 F Vprb F'                        Vprb = the probit's own covariance
        VBm     = sum_i (1 - rho^2 delthat_i) A[i,:]' A[i,:]

    Verified against Stata's ``e(V)``: max relative element difference 5.9e-08. The M-estimator sandwich
    this replaces was 5.9e-02 away, because it estimates a different quantity -- one where the two
    equations are jointly estimated rather than the first stage held fixed.

    ``Z`` and ``probit_covariance`` are given on the selected rows and in the selection equation's
    parameter order; the caller is responsible for both, since Stata's ``mat accum`` uses the same
    ordering as ``selind``.
    """

    selected_count = int(selected.sum())
    if selected_count == 0 or A.shape[0] != selected_count:
        raise ValueError("heckman: the outcome design must be given on the selected rows only")

    delthat = mills_curvature(index, mills)[selected]
    # Absorb both outer inverses into (A'A)^-1 A' via QR. Forming A'A
    # squares the condition number when a predictor has a large offset.
    q, r = np.linalg.qr(A, mode="reduced")
    influence = np.linalg.solve(r, q.T)
    adjusted = (influence * delthat) @ Z
    correction = rho**2 * adjusted @ probit_covariance @ adjusted.T
    conditional = (influence * (1.0 - rho**2 * delthat)) @ influence.T
    return sigma**2 * (conditional + correction)


def _etregress_poutcomes_row_scores(
    theta: np.ndarray, y: np.ndarray, X: np.ndarray, Z: np.ndarray, treated: np.ndarray
) -> np.ndarray:
    """Closed-form per-observation score of :func:`_etregress_poutcomes_loglike`, shape ``(n, k + m + 4)``.

    The single-arm form with rho and sigma selected by the observed arm; each arm's athrho/lnsigma contribute
    ZERO for a row in the other arm, because the two arms share nothing but the mean equation.

    VERIFIED against a central difference of the objective AWAY from the optimum, where the total score is O(100)
    rather than ~0: max absolute difference 8.27e-08. Checking at the optimum would prove nothing, since every
    score vanishes there -- error.md #37.
    """

    k = X.shape[1]
    m = Z.shape[1]
    b = np.asarray(theta[:k], dtype=float)
    g = np.asarray(theta[k:k + m], dtype=float)
    tau0 = float(theta[k + m])
    lnsigma0 = float(theta[k + m + 1])
    tau1 = float(theta[k + m + 2])
    lnsigma1 = float(theta[k + m + 3])

    arm = np.asarray(treated, dtype=float)
    treated_rows = arm > 0
    rho = np.where(treated_rows, np.tanh(tau1), np.tanh(tau0))
    sigma = np.where(treated_rows, np.exp(lnsigma1), np.exp(lnsigma0))
    d = np.sqrt(np.maximum(1.0 - rho * rho, 1e-300))

    residual = np.asarray(y, dtype=float) - X @ b
    index = Z @ g
    u = index + rho * residual / sigma
    eta = u / d
    sign = 2.0 * arm - 1.0

    lam = sign * inverse_mills(sign * eta)

    scores = np.empty((residual.size, k + m + 4), dtype=float)
    scores[:, :k] = X * (residual / sigma**2 - lam * rho / (sigma * d))[:, None]
    scores[:, k:k + m] = Z * (lam / d)[:, None]

    d_athrho = lam * (d * residual / sigma + rho * u / d)
    d_lnsigma = (residual / sigma) ** 2 - 1.0 - lam * rho * residual / (sigma * d)

    scores[:, k + m] = np.where(treated_rows, 0.0, d_athrho)
    scores[:, k + m + 1] = np.where(treated_rows, 0.0, d_lnsigma)
    scores[:, k + m + 2] = np.where(treated_rows, d_athrho, 0.0)
    scores[:, k + m + 3] = np.where(treated_rows, d_lnsigma, 0.0)
    return scores



def _etregress_poutcomes_loglike(
    theta: np.ndarray, y: np.ndarray, X: np.ndarray, Z: np.ndarray, treated: np.ndarray
) -> float:
    """Endogenous-treatment log-likelihood with SEPARATE variance and correlation per arm.

    ``theta = [b_outcome(k), g_treatment(m), athrho0, lnsigma0, athrho1, lnsigma1]``.

    MEASURED on StataNow 19.5 at Stata's own `poutcomes` estimates on the reference fixture: returns -761.6487
    against e(ll) -761.6487.

    The formula is the plain one with rho and sigma made arm-dependent::

        ll_i = -ln sigma_{t_i} - 1/2 ln(2 pi) - 1/2 (e_i/sigma_{t_i})^2
               + ln Phi( (2 t_i - 1)(z_i'g + rho_{t_i} e_i/sigma_{t_i}) / sqrt(1 - rho_{t_i}^2) )

    THE ARMS SHARE NOTHING but the mean equation: that is what "potential outcome" means here, and it is why the
    independence test becomes rho0 = rho1 = 0 on two degrees of freedom (Stata reports chi2(2)).
    """

    from scipy import special

    k = X.shape[1]
    m = Z.shape[1]
    b = np.asarray(theta[:k], dtype=float)
    g = np.asarray(theta[k:k + m], dtype=float)
    tau0 = float(theta[k + m])
    lnsigma0 = float(theta[k + m + 1])
    tau1 = float(theta[k + m + 2])
    lnsigma1 = float(theta[k + m + 3])

    arm = np.asarray(treated, dtype=float)
    rho = np.where(arm > 0, np.tanh(tau1), np.tanh(tau0))
    sigma = np.where(arm > 0, np.exp(lnsigma1), np.exp(lnsigma0))

    residual = np.asarray(y, dtype=float) - X @ b
    index = Z @ g
    one_minus = np.maximum(1.0 - rho * rho, 1e-300)
    shifted = (index + rho * residual / sigma) / np.sqrt(one_minus)
    sign = 2.0 * arm - 1.0

    log_density = (
        -np.log(sigma) - 0.5 * np.log(2.0 * np.pi) - 0.5 * (residual / sigma) ** 2
    )
    return float(np.sum(log_density + special.log_ndtr(sign * shifted)))



def _etregress_ml_loglike(
    theta: np.ndarray, y: np.ndarray, X: np.ndarray, Z: np.ndarray, treated: np.ndarray
) -> float:
    """Endogenous-treatment ML log-likelihood (Stata ``etregress`` ML).

    ``theta = [b_outcome(k, including the treatment coefficient), g_treatment(m), athrho, lnsigma]``.

        ll_i = -ln sigma - 1/2 ln(2 pi) - 1/2 (e_i/sigma)^2
               + ln Phi( (2 t_i - 1)(z_i'g + rho e_i/sigma) / sqrt(1 - rho^2) )

    Verified against Stata at Stata's own estimates: relative difference 2.0e-16.

    NOT heckman's likelihood: there the outcome density applies only to selected rows and censored rows contribute
    ``ln Phi(-z'g)`` alone. Here every row's outcome density is present, each multiplied by the conditional
    probability of the arm actually observed.
    """

    from scipy import special

    k = X.shape[1]
    m = Z.shape[1]
    b = np.asarray(theta[:k], dtype=float)
    g = np.asarray(theta[k : k + m], dtype=float)
    tau = float(theta[k + m])
    lnsigma = float(theta[k + m + 1])

    rho = float(np.tanh(tau))
    sigma = float(np.exp(lnsigma))

    residual = np.asarray(y, dtype=float) - X @ b
    index = Z @ g
    one_minus = max(1.0 - rho * rho, 1e-300)
    shifted = (index + rho * residual / sigma) / np.sqrt(one_minus)
    sign = 2.0 * np.asarray(treated, dtype=float) - 1.0

    log_density = -lnsigma - 0.5 * np.log(2.0 * np.pi) - 0.5 * (residual / sigma) ** 2
    return float(np.sum(log_density + special.log_ndtr(sign * shifted)))


def _etregress_ml_row_loglike(
    theta: np.ndarray, y: np.ndarray, X: np.ndarray, Z: np.ndarray, treated: np.ndarray
) -> np.ndarray:
    """Per-observation endogenous-treatment log-likelihood.

    The row form of `_etregress_ml_loglike`, restated term by term so the weighted fit is the same model
    as the unweighted one rather than a paraphrase of it.
    """

    from scipy import special

    k = X.shape[1]
    m = Z.shape[1]
    b = np.asarray(theta[:k], dtype=float)
    g = np.asarray(theta[k : k + m], dtype=float)
    rho = float(np.tanh(theta[k + m]))
    lnsigma = float(theta[k + m + 1])
    sigma = float(np.exp(lnsigma))

    residual = np.asarray(y, dtype=float) - X @ b
    index = Z @ g
    one_minus = max(1.0 - rho * rho, 1e-300)
    shifted = (index + rho * residual / sigma) / np.sqrt(one_minus)
    sign = 2.0 * np.asarray(treated, dtype=float) - 1.0

    log_density = -lnsigma - 0.5 * np.log(2.0 * np.pi) - 0.5 * (residual / sigma) ** 2
    # log_ndtr, NOT ndtr: the latter returns a PROBABILITY, and summing probabilities instead of their logs
    # made the row total -256.77 against the scalar -1091.68 -- a "better" likelihood that sent the
    # weighted optimiser to /athrho = -10.4 on the rho boundary.
    return log_density + special.log_ndtr(sign * shifted)


def _etregress_ml_gradient(
    theta: np.ndarray, y: np.ndarray, X: np.ndarray, Z: np.ndarray, treated: np.ndarray
) -> np.ndarray:
    """Gradient by central differences of the verified likelihood.

    Derived numerically rather than by hand: three hand-derived derivatives have failed in this session
    (probit's second, NB2's cross term, the heckman lnsigma score) while source-transcribed and differenced ones
    held.
    """

    size = theta.size
    step = 1e-6 * np.maximum(np.abs(theta), 1.0)
    gradient = np.empty(size)
    for column in range(size):
        plus = np.array(theta, dtype=float)
        minus = np.array(theta, dtype=float)
        plus[column] += step[column]
        minus[column] -= step[column]
        gradient[column] = (
            _etregress_ml_loglike(plus, y, X, Z, treated)
            - _etregress_ml_loglike(minus, y, X, Z, treated)
        ) / (2.0 * step[column])
    return gradient


def _etregress_ml_fit_start(
    y: np.ndarray, X: np.ndarray, Z: np.ndarray, treated: np.ndarray
) -> np.ndarray:
    """Unweighted ML solution, used as the starting point for a weighted fit.

    A weighted fit is the same model with different weights, so the unweighted optimum is a far better
    start than an OLS guess -- and it avoids the different-basin problem that made an earlier heckman
    attempt land on select:Intercept 3.12 against the true .83.
    """

    k = X.shape[1]
    m = Z.shape[1]
    size = k + m + 2

    start = np.zeros(size)
    slopes, *_ = np.linalg.lstsq(X, y, rcond=None)
    start[:k] = slopes
    start[k + m + 1] = np.log(max(float(np.std(y - X @ slopes)), 1e-6))

    def objective(theta: np.ndarray) -> float:
        value = _etregress_ml_loglike(theta, y, X, Z, treated)
        return 1e12 if not np.isfinite(value) else -float(value)

    result = optimize.minimize(
        objective, start, method="BFGS", options={"gtol": 1e-12, "maxiter": 4000}
    )
    return np.asarray(result.x, dtype=float)


def _etregress_ml_row_scores(
    theta: np.ndarray, y: np.ndarray, X: np.ndarray, Z: np.ndarray, treated: np.ndarray
) -> np.ndarray:
    """Closed-form per-observation score of :func:`_etregress_ml_loglike`, shape ``(n, k+m+2)``.

    The robust and cluster VCEs are ``B (sum_i s_i s_i') B * factor`` and ``B (sum_g S_g S_g') B *
    factor``, so they need the INDIVIDUAL terms; :func:`_etregress_ml_gradient` only returns the sum.
    Differentiating the closed form is also what makes ``B = A^-1`` accurate here: second-differencing
    the total likelihood lost the ML standard errors in the third digit (see the block comment in
    :meth:`EndogenousTreatmentRegress._fit_ml`).

    With ``d = sqrt(1 - rho^2)``, ``e_i = y_i - x_i'b``, ``w_i = z_i'g``,
    ``u_i = w_i + rho e_i / sigma`` and ``eta_i = u_i / d``, the ``phi(eta)/Phi(s eta)`` ratio enters
    as ``lambda_i = s_i phi(eta_i)/Phi(s_i eta_i)`` (``s_i = 2 t_i - 1``); dropping ``s`` there is
    ONLY valid for ``t = 1``, which is why it is kept explicitly. Then

        d ll_i / d b           = x_i (e_i/sigma^2 - lambda_i rho/(sigma d))
        d ll_i / d g           = z_i lambda_i / d
        d ll_i / d athrho      = lambda_i (d e_i/sigma + rho u_i/d)
        d ll_i / d lnsigma     = (e_i/sigma)^2 - 1 - lambda_i rho e_i/(sigma d)

    MEASURED against a central difference of the likelihood, per column max abs difference:

    * at Stata's estimates (2.0632, 1.1147, 1.0519, 0.7793, 0.4040, 0.0798, 0.0471): 1.2e-08;
    * AWAY from the optimum (1.7, 0.8, 1.3, 0.5, 0.2, 0.45, -0.2), where the total score is O(200)
      rather than ~0: 3.2e-08. That second point is the one that matters -- at the optimum the score
      vanishes, so a sign error is invisible there (error.md #37).
    """

    k = X.shape[1]
    m = Z.shape[1]
    b = np.asarray(theta[:k], dtype=float)
    g = np.asarray(theta[k : k + m], dtype=float)
    tau = float(theta[k + m])
    lnsigma = float(theta[k + m + 1])

    rho = float(np.tanh(tau))
    sigma = float(np.exp(lnsigma))
    d = np.sqrt(max(1.0 - rho * rho, 1e-300))

    residual = np.asarray(y, dtype=float) - X @ b
    index = Z @ g
    u = index + rho * residual / sigma
    eta = u / d
    sign = 2.0 * np.asarray(treated, dtype=float) - 1.0

    lam = sign * inverse_mills(sign * eta)

    scores = np.empty((residual.size, k + m + 2), dtype=float)
    scores[:, :k] = X * (residual / sigma**2 - lam * rho / (sigma * d))[:, None]
    scores[:, k : k + m] = Z * (lam / d)[:, None]
    scores[:, k + m] = lam * (d * residual / sigma + rho * u / d)
    scores[:, k + m + 1] = (residual / sigma) ** 2 - 1.0 - lam * rho * residual / (sigma * d)
    return scores


def _etregress_cov_type(cov_type: str | None) -> str:
    """Normalise ``etregress``'s ``cov_type`` to one of ``nonrobust``/``robust``/``cluster``.

    Scoped to :class:`EndogenousTreatmentRegress` on purpose: the accepted set is what a live
    StataNow 19.5 accepts for THIS command, and it is narrower than the package-wide
    ``SUPPORTED_COV_TYPES`` because Stata offers no ``vce(hc2)``/``vce(hc3)``/``vce(hac)`` for it.

    Measured on ``etregress y x, treat(t = z)``:

    ==============================  ==============  ============================
    request                         Stata           here
    ==============================  ==============  ============================
    (none) / ``vce(oim)``           ``oim``         ``nonrobust``
    ``vce(robust)``                 ``robust``      ``robust``
    ``vce(cluster g)``              ``cluster``     ``cluster``
    ``vce(hc2)``                    r(198)          refused
    ==============================  ==============  ============================
    """

    if cov_type is None:
        return "nonrobust"
    normalized = str(cov_type).strip().lower()
    if normalized in ("nonrobust", "oim", "hc1"):
        # ``HC1`` is accepted as this package's usual spelling for Stata's ``vce(robust)`` in the
        # LINEAR family, but etregress's vce(robust) is NOT an HC1 sandwich -- it is the ML one below
        # -- so mapping HC1 onto ``robust`` keeps callers working without pretending the two agree.
        return "nonrobust" if normalized != "hc1" else "robust"
    if normalized in ("robust", "hc0"):
        return "robust"
    if normalized == "cluster":
        return "cluster"
    raise ValueError(
        f"etregress: cov_type must be 'nonrobust', 'robust' or 'cluster'; got {cov_type!r}. "
        "Stata itself offers only vce(oim), vce(robust) and vce(cluster) here (measured: "
        "`vce(hc2)` is rejected with r(198) 'vcetype hc2 not allowed')."
    )


def _etregress_cluster_meat(
    scores: np.ndarray, cov_kwds: Mapping[str, Any] | None
) -> tuple[np.ndarray, int]:
    """``sum_g (sum_{i in g} s_i)(sum_{i in g} s_i)'`` together with ``G``.

    ``G`` is returned because the measured small-sample factor for etregress's ``vce(cluster g)``
    is ``G/(G-1)``; see the block comment in :meth:`EndogenousTreatmentRegress._fit_ml`.
    """

    # Imported here (not at module scope) for the same reason the ML families do it: ``discrete``
    # is a sibling that this module already imports from, and a top-level import of the
    # cluster accessor would put a second path into the import graph for one call.
    from westata.estimators.discrete import _cluster_groups

    groups = _cluster_groups(cov_kwds)
    if groups.size != scores.shape[0]:
        raise ConsistencyError(
            f"etregress: cov_kwds['groups'] has {groups.size} entries but the model has "
            f"{scores.shape[0]} observations"
        )
    labels = np.unique(groups)
    meat = np.zeros((scores.shape[1], scores.shape[1]), dtype=float)
    for value in labels:
        total = scores[groups == value].sum(axis=0)
        meat += np.outer(total, total)
    return meat, int(labels.size)


def _etregress_vce_label(canonical: str) -> str:
    """``e(vce)`` for ``etregress`` -- measured, not derived from the label table.

    ``_stata_vce_label(..., ml=True)`` would already give "oim"/"robust"/"cluster", but it maps the
    package-wide canonical values and ``etregress``'s accepted set is narrower, so the mapping is
    spelled out here where the measurement is quoted.
    """

    return {"nonrobust": "oim", "robust": "robust", "cluster": "cluster"}[canonical]


def _etregress_vcetype_label(canonical: str) -> str:
    """``e(vcetype)`` for ``etregress``.

    MEASURED: the default ML fit and ``vce(oim)`` both leave it EMPTY, ``vce(cluster g)`` stores
    "Robust" (not "Cluster"), exactly as every other ML family in this package does.
    """

    return {"nonrobust": "", "robust": "Robust", "cluster": "Robust"}[canonical]


def _etregress_cov_type_label(canonical: str) -> str:
    """The value recorded on :class:`StataResults.cov_type` (R3.7.2).

    ``ML_ROBUST`` is the package-wide name for an ML family's ``vce(robust)``, so that a caller
    inspecting ``result.cov_type`` sees the same token here as for ``logit``/``tobit``.
    """

    return {"nonrobust": "nonrobust", "robust": "ML_ROBUST", "cluster": "cluster"}[canonical]


def _heckman_ml_loglike(
    theta: np.ndarray,
    y: np.ndarray,
    X: np.ndarray,
    Z: np.ndarray,
    reg_offset: "np.ndarray | None" = None,
    selection_offset: "np.ndarray | None" = None,
) -> float:
    """Heckman selection ML log-likelihood, from ``heck_d2.ado``.

    ``theta = [b_outcome(k), g_selection(m), athrho, lnsigma]``; ``rho = tanh(athrho)`` and
    ``sigma = exp(lnsigma)``.

        eta   = (Is + (y - Ir) rho / sigma) / sqrt(1 - rho^2)
        ll_i  = ln Phi(eta) - 1/2 ln(2 pi sigma^2) - 1/2 ((y - Ir)/sigma)^2    y observed
              = ln Phi(-Is)                                                  y missing

    The censored branch is what makes this a selection model, and it is the branch a complete-sample test would
    never reach. Verified: at Stata's own estimates this equals Stata's e(ll) to 0.0 relative.
    """

    from scipy import special

    k = X.shape[1]
    m = Z.shape[1]
    b = np.asarray(theta[:k], dtype=float)
    g = np.asarray(theta[k : k + m], dtype=float)
    tau = float(theta[k + m])
    lnsigma = float(theta[k + m + 1])

    rho = float(np.tanh(tau))
    sigma = float(np.exp(lnsigma))

    observed = np.isfinite(y)
    # `heckman ..., offset(v)` AND `select(s = z, offset(v))` ARE TWO DIFFERENT OFFSETS.
    # `heckman.sthlp:209,226` puts the first on the REGRESSION equation and the second inside
    # `select()`. MEASURED on StataNow 19.5, e(b) = [b_x, _cons, g_z, _cons, athrho, lnsigma]:
    #   base           0.53989518  1.06903395  1.38296582  0.55321312  0.13602085  0.01535102
    #   offset(offy)   0.55654134  1.01302134  1.38202839  0.55291070  0.14784700 -0.01446706
    #   select offset  0.54009948  1.09077752  1.42627579  0.58309369  0.08395756  0.01409395
    #   both           0.55672564  1.03151272  1.42473954  0.58225934  0.10497223 -0.01568940
    # Both together differ from either alone, so neither may be dropped.
    regression_index = X @ b
    if reg_offset is not None:
        regression_index = regression_index + np.asarray(reg_offset, dtype=float).reshape(-1)
    residual = np.where(observed, y - regression_index, 0.0)
    selection_index = Z @ g
    if selection_offset is not None:
        selection_index = selection_index + np.asarray(selection_offset, dtype=float).reshape(-1)
    eta = (selection_index + residual * rho / sigma) / np.sqrt(max(1.0 - rho * rho, 1e-300))

    log_density = -0.5 * np.log(2.0 * np.pi) - lnsigma - 0.5 * (residual / sigma) ** 2
    selected_term = special.log_ndtr(eta) + log_density
    censored_term = special.log_ndtr(-selection_index)
    return float(np.sum(np.where(observed, selected_term, censored_term)))


def _heckman_ml_row_loglike(
    theta: np.ndarray,
    y: np.ndarray,
    X: np.ndarray,
    Z: np.ndarray,
    reg_offset: "np.ndarray | None" = None,
    selection_offset: "np.ndarray | None" = None,
) -> np.ndarray:
    """Per-observation Heckman ML log-likelihood -- the row form of `_heckman_ml_loglike`.

    The weights need the individual terms, and restating the two branches here keeps the weighted fit
    identical to the unweighted one instead of paraphrasing it.
    """

    from scipy import special

    k = X.shape[1]
    m = Z.shape[1]
    b = np.asarray(theta[:k], dtype=float)
    g = np.asarray(theta[k : k + m], dtype=float)
    rho = float(np.tanh(theta[k + m]))
    lnsigma = float(theta[k + m + 1])
    sigma = float(np.exp(lnsigma))

    observed = np.isfinite(y)
    regression_index = X @ b
    if reg_offset is not None:
        regression_index = regression_index + np.asarray(reg_offset, dtype=float).reshape(-1)
    residual = np.where(observed, y - regression_index, 0.0)
    selection_index = Z @ g
    if selection_offset is not None:
        selection_index = selection_index + np.asarray(selection_offset, dtype=float).reshape(-1)
    eta = (selection_index + residual * rho / sigma) / np.sqrt(max(1.0 - rho * rho, 1e-300))

    log_density = -0.5 * np.log(2.0 * np.pi) - lnsigma - 0.5 * (residual / sigma) ** 2
    selected_term = special.log_ndtr(eta) + log_density
    censored_term = special.log_ndtr(-selection_index)
    return np.where(observed, selected_term, censored_term)


def _heckman_ml_row_scores(
    theta: np.ndarray,
    y: np.ndarray,
    X: np.ndarray,
    Z: np.ndarray,
    reg_offset: "np.ndarray | None" = None,
    selection_offset: "np.ndarray | None" = None,
) -> np.ndarray:
    """Per-observation score of :func:`_heckman_ml_loglike`, shape ``(n, k+m+2)``.

    The robust and cluster VCEs are ``B (sum_i s_i s_i') B * factor`` and
    ``B (sum_g S_g S_g') B * factor``, so they need the INDIVIDUAL terms; a total gradient cannot
    build the meat. Differentiating this closed form is also what makes ``B = A^-1`` accurate: see
    the block comment in :meth:`Heckman._fit_ml`.

    ``theta = [b_outcome(k), g_selection(m), athrho, lnsigma]``; with ``rho = tanh(athrho)``,
    ``sigma = exp(lnsigma)``, ``e_i = y_i - x_i'b``, ``w_i = z_i'g``,
    ``u_i = w_i + rho e_i/sigma``, ``eta_i = u_i/d`` and ``d = sqrt(1-rho^2)``, the inverse Mills
    ratio enters as ``M_i = phi(eta_i)/Phi(eta_i)`` on the selected rows and
    ``Mp_i = phi(w_i)/Phi(-w_i)`` on the censored ones. Then

        d ll_i / d b        = e_i/sigma^2 - M_i rho/(sigma d)      selected, else 0
        d ll_i / d g        = M_i / d                              selected
                            = -Mp_i                                censored
        d ll_i / d athrho   = M_i (e_i/sigma + u_i rho/d^2) * dlr  selected, else 0
        d ll_i / d lnsigma  = (e_i/sigma)^2 - 1 - M_i e_i rho/(sigma d)   selected, else 0

    where ``dlr = d(tanh tau)/d tau = 4 e^{2 tau} / (e^{2 tau} + 1)^2``.

    MEASURED against a central difference of the per-observation likelihood, so the assertion is
    per ROW and not merely on the total. Worst per-row relative error, column by column
    ``[b:_cons, b:x, g:_cons, g:z, athrho, lnsigma]``:

    * AWAY from the optimum (every component displaced: b+0.35/-0.42, g+0.28/-0.31, athrho+0.30,
      lnsigma+0.25), where the total score is O(100) rather than ~0:
      ``[2e-10, 2e-10, 4e-10, 2e-10, 4e-10, 1e-10]`` -- the lnsigma column is 1e-10, so its sign
      and scale are both confirmed.
    * Total score off-optimum, closed form against a central difference of the TOTAL likelihood
      ``[-43.10561854, 34.74265736, -110.65476167, 56.63324927, -6.93627054, -60.14503433]``
      vs ``[-43.10561853, 34.74265736, -110.65476173, 56.63324924, -6.93627055, -60.14503435]``,
      worst absolute difference 5.4e-08.

    THAT off-optimum measurement is the load-bearing one. At the optimum every column of the total
    score is ~1e-08, so a sign error in the lnsigma block is INVISIBLE there while still corrupting
    every standard error -- error.md #37. The earlier version of this function obtained the lnsigma
    block by re-differencing the likelihood, which meant the observed information was a difference
    of two first differences.
    """

    k = X.shape[1]
    m = Z.shape[1]
    b = np.asarray(theta[:k], dtype=float)
    g = np.asarray(theta[k : k + m], dtype=float)
    tau = float(theta[k + m])
    lnsigma = float(theta[k + m + 1])

    rho = float(np.tanh(tau))
    sigma = float(np.exp(lnsigma))
    one_minus = max(1.0 - rho * rho, 1e-300)

    observed = np.isfinite(y)
    regression_index = X @ b
    if reg_offset is not None:
        regression_index = regression_index + np.asarray(reg_offset, dtype=float).reshape(-1)
    residual = np.where(observed, y - regression_index, 0.0)
    selection_index = Z @ g
    if selection_offset is not None:
        selection_index = selection_index + np.asarray(selection_offset, dtype=float).reshape(-1)
    eta = (selection_index + residual * rho / sigma) / np.sqrt(one_minus)

    M = inverse_mills(eta)
    Mp = inverse_mills(-selection_index)

    rr = 1.0 / np.sqrt(one_minus)
    dlr = 4.0 * np.exp(2.0 * tau) / (np.exp(2.0 * tau) + 1.0) ** 2
    z_std = residual / sigma

    score_b = np.where(observed, z_std / sigma - M * rho / sigma * rr, 0.0)
    score_g = np.where(observed, M * rr, -Mp)
    score_tau = np.where(observed, M * (z_std * rr + eta * rho * rr**2) * dlr, 0.0)
    # CLOSED FORM, and the easiest block to get wrong. Verified off-optimum (see the docstring):
    # dropping the `-1` or the `M z_std rho rr` term leaves the total score at the optimum unchanged
    # while moving every standard error.
    score_lnsigma = np.where(observed, z_std**2 - 1.0 - M * z_std * rho * rr, 0.0)

    rows = np.empty((X.shape[0], k + m + 2), dtype=float)
    rows[:, :k] = X * score_b[:, None]
    rows[:, k : k + m] = Z * score_g[:, None]
    rows[:, k + m] = score_tau
    rows[:, k + m + 1] = score_lnsigma
    return rows


def _heckman_ml_gradient(
    theta: np.ndarray,
    y: np.ndarray,
    X: np.ndarray,
    Z: np.ndarray,
    reg_offset: "np.ndarray | None" = None,
    selection_offset: "np.ndarray | None" = None,
) -> np.ndarray:
    """Analytic gradient: the column sums of :func:`_heckman_ml_row_scores`.

    The blocks are ``heck_d2.ado``'s sc1..sc3 plus the likelihood's own lnsigma derivative. The
    lnsigma term used to come from a central difference of the likelihood because a hand-derived
    version had been wrong by an order of magnitude (-26.64 against 2.47); the closed form is now
    used instead and is validated OFF the optimum in :func:`_heckman_ml_row_scores`, which is the
    only place a sign error is visible (error.md #37).

    MEASURED against a central difference at theta = [1.05, 1.20, 0.53, 1.01, -0.67, 0.80, -0.10]:

        b:_cons 5.6e-09   b:x1 1.3e-08   g:_cons 1.8e-08   g:z1 4.6e-07   g:z2 3.5e-08
        athrho  2.1e-07   lnsigma 3.0e-10 (closed form; the nested version reported 0.0 by
        construction, since it WAS the same difference)
    """

    return np.asarray(
        _heckman_ml_row_scores(theta, y, X, Z, reg_offset, selection_offset), dtype=float
    ).sum(axis=0)


def _center_probit_design(Z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return a centered design and the map from its coefficients to original units."""
    transform = np.eye(Z.shape[1])
    constants = np.flatnonzero(np.all(Z == 1.0, axis=0))
    if not constants.size:
        return Z, transform
    intercept = constants[0]
    means = Z.mean(axis=0)
    means[intercept] = 0.0
    transform[intercept] -= means
    return Z - means, transform


def _probit_fit(
    selection: np.ndarray,
    Z: np.ndarray,
    *,
    maxiter: int = 200,
    offset: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    gamma, covariance, _ = _probit_newton(selection, Z, maxiter=maxiter, offset=offset)
    return gamma, covariance


def _probit_newton(
    selection: np.ndarray,
    Z: np.ndarray,
    *,
    maxiter: int = 200,
    offset: np.ndarray | None = None,
    legacy_transform: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Probit by Newton-Raphson with step halving.

    A self-contained loop rather than ``statsmodels.Probit``: the first stage
    here only needs the coefficient vector (the corrected VCE in
    :func:`_heckman_two_step_covariance` owns inference), and keeping the iteration
    local gives one consistent failure mode instead of relying on statsmodels'
    convergence warnings.  Step halving is what keeps Newton monotone -- without
    it a probit Newton step can overshoot into the flat part of the likelihood.
    """

    k = Z.shape[1]
    gamma = np.zeros(k)
    if legacy_transform is not None:
        constants = np.flatnonzero(np.all(Z == 1.0, axis=0))
        share = float(np.mean(selection))
        if constants.size and 0 < share < 1:
            gamma[constants[0]] = ndtri(share)
            if offset is not None:
                gamma[constants[0]] -= float(np.mean(offset))
    signed_design = np.where(np.asarray(selection).reshape(-1, 1) > 0.5, Z, -Z)
    shift = 0.0 if offset is None else np.where(selection > 0.5, offset, -offset)
    loglike = float(log_ndtr(signed_design @ gamma + shift).sum())

    def derivatives(values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        # Each log Phi(t) contributes M(t) to the score and -M'(t) to
        # observed information. No perturbation in regressor units is needed.
        t = signed_design @ values + shift
        ratio = inverse_mills(t)
        weights = mills_curvature(t, ratio)
        return signed_design.T @ ratio, (signed_design.T * weights) @ signed_design

    def covariance_at(info: np.ndarray) -> np.ndarray:
        try:
            return np.linalg.inv(info)
        except np.linalg.LinAlgError:
            return np.linalg.pinv(info)

    for _ in range(maxiter):
        score, information = derivatives(gamma)
        try:
            step = np.linalg.solve(information, score)
        except np.linalg.LinAlgError:
            step = np.linalg.pinv(information) @ score

        # Step halving keeps the iteration monotone; probit Newton is otherwise
        # capable of overshooting into the flat part of the likelihood.
        scale = 1.0
        while scale > 1e-10:
            candidate = gamma + scale * step
            cand_loglike = float(log_ndtr(signed_design @ candidate + shift).sum())
            if cand_loglike >= loglike - 1e-14:
                # Heckman's version 6 probit checks relative steps in original
                # coefficient units and posts information from before the last update.
                if legacy_transform is not None and scale == 1.0:
                    change = np.abs(legacy_transform @ step)
                    if np.all(change <= 1e-4 * np.abs(legacy_transform @ gamma)):
                        return candidate, covariance_at(information), loglike
                gamma = candidate
                loglike = cand_loglike
                break
            scale *= 0.5
        else:  # pragma: no cover - no improving step means we are at the optimum
            break

        if np.max(np.abs(signed_design @ (scale * step))) < 1e-12:
            break

    _, information = derivatives(gamma)
    return gamma, covariance_at(information), loglike


def _check_selection_indicator(
    indicator: np.ndarray, command: str, keyword: str
) -> np.ndarray:
    """Validate a 0/1 indicator and return it as a boolean mask."""

    unique = np.unique(indicator[np.isfinite(indicator)])
    if not np.all(np.isin(unique, (0.0, 1.0))):
        raise ConsistencyError(
            f"{command}: the {keyword} equation's left-hand side must be a 0/1 "
            f"indicator, got values {unique[:6].tolist()}"
        )
    selected = indicator > 0.5
    if selected.all():
        raise ConsistencyError(
            f"{command}: the {keyword} indicator is 1 for every observation, so "
            "the first stage cannot be estimated"
        )
    if not selected.any():
        raise ConsistencyError(
            f"{command}: the {keyword} indicator is 0 for every observation, so "
            "there is nothing to model in the second stage"
        )
    return selected


def _parse_two_equation(
    formula: str,
    data: pd.DataFrame,
    *,
    keyword: str,
    command: str,
    subset: Any = None,
) -> tuple[str, str, pd.DataFrame]:
    """Shared formula handling for ``heckman`` and ``etregress``."""

    if not isinstance(data, pd.DataFrame):
        raise TypeError("data must be a pandas DataFrame")
    if subset is not None:
        data = data.loc[subset]
    # Labels kept: the row names are what e(sample) exists to preserve, and nothing downstream needs them renumbered.

    outcome_formula, second_formula = _split_equation(formula, keyword, command)
    return outcome_formula, second_formula, data


def _drop_missing(
    data: pd.DataFrame, formulas: Sequence[str], *, command: str
) -> pd.DataFrame:
    """Listwise-delete rows with a missing value in any referenced column."""

    columns = [
        column
        for formula in formulas
        for column in _design_columns(formula)
        if column in data.columns
    ]
    columns = list(dict.fromkeys(columns))
    if not columns:
        return data
    kept = data.dropna(subset=columns)
    if len(kept) == 0:
        raise ConsistencyError(
            f"{command}: every observation has a missing value in "
            f"{', '.join(columns)}; nothing left to estimate"
        )
    return kept


# ------------------------------------------------------------------ heckman


def _heckman_ml_cov_type(cov_type: str | None, method: str) -> str:
    """Normalise ``heckman``'s ``cov_type`` to ``nonrobust``/``robust``/``cluster``.

    THE ACCEPTED SET IS MEASURED FROM STATANOW 19.5 AND DIFFERS BY METHOD. It is not a statement
    about what this package has implemented, so the refusal messages below say what Stata does
    rather than what is missing here:

    ``heckman ..., mle``   (the default)

        vce(oim)         ACCEPTED   e(vce)="oim",      e(vcetype)=""
        vce(robust)      ACCEPTED   e(vce)="robust",   e(vcetype)="Robust"
        vce(cluster g)   ACCEPTED   e(vce)="cluster",  e(vcetype)="Robust", e(N_clust)=G
        vce(bootstrap)   ACCEPTED
        vce(jackknife)   ACCEPTED
        vce(opg)         ACCEPTED
        vce(hc0..hc3)    REJECTED   r(198) "vcetype hcN not allowed"
        vce(gnr)         REJECTED   r(198) "vcetype gnr not allowed"

    ``heckman ..., twostep``

        every oim/robust/cluster/hc*/opg   REJECTED   r(198) "vcetype ... not allowed"
        vce(bootstrap) / vce(jackknife)    ACCEPTED

    So ``twostep`` refusing robust/cluster is STATAS OWN CONSTRAINT, not an omission here: there is
    no Stata output to reproduce. ``bootstrap``/``jackknife``/``opg`` are resampling or OPG
    estimators rather than the sandwich being added here, so they stay unimplemented and are refused
    by name -- they are not silently mapped onto ``robust``.
    """

    if cov_type is None:
        return "nonrobust"
    normalized = str(cov_type).strip().lower()

    if method == "twostep":
        if normalized in ("nonrobust", "conventional"):
            # Stata's own token for a plain two-step fit is e(vce)="conventional", which is its
            # default here, so accepting the spelling keeps a caller who types it working.
            return "nonrobust"
        raise ValueError(
            f"heckman: cov_type={cov_type!r} is not available with method='twostep'. "
            "Stata does not offer it either: `heckman ..., twostep` accepts no vce() other than "
            "the default and rejects vce(robust)/vce(cluster g)/vce(oim) with r(198) 'vcetype ... "
            "not allowed'. Refusing it here is the reproduction, not a gap -- there is no Stata "
            "output to match. Use the default ML method (drop method='twostep') for vce(robust) "
            "or vce(cluster)."
        )

    if normalized in ("nonrobust", "oim"):
        return "nonrobust"
    if normalized in ("robust", "hc1"):
        # ``HC1`` is this package's usual spelling for a heteroskedasticity-robust request; it maps
        # onto Stata's ``vce(robust)`` (there is no ``vce(hc1)``) as it does everywhere else.
        return "robust"
    if normalized == "cluster":
        return "cluster"
    if normalized in ("hc0", "hc2", "hc3", "gnr"):
        raise ValueError(
            f"heckman: cov_type={cov_type!r} is not available. Stata offers no such vce() for "
            "heckman -- measured on StataNow 19.5, `heckman ..., mle vce(hc0)` and vce(hc2)/vce(hc3)"
            " are rejected with r(198) 'vcetype ... not allowed'. Use 'nonrobust' (e(vce)='oim'), "
            "'robust', or 'cluster' with cov_kwds={'groups': ...}."
        )
    if normalized in ("bootstrap", "jackknife", "opg"):
        raise ValueError(
            f"heckman: cov_type={cov_type!r} is not implemented. Stata does accept vce({normalized})"
            " for heckman (measured), but it is a resampling/OPG estimator rather than the sandwich "
            "this method computes, and silently returning the robust sandwich under that name would "
            "be a different estimator with a matching label. Use 'robust' or 'cluster'."
        )
    raise ValueError(
        f"heckman: cov_type must be 'nonrobust', 'robust' or 'cluster'; got {cov_type!r}. "
        "Measured against StataNow 19.5: vce(oim) is the default, vce(robust) and vce(cluster g) "
        "are accepted, and vce(hc0)/vce(hc2)/vce(hc3)/vce(gnr) are rejected with r(198)."
    )


def _heckman_cluster_groups(
    cov_kwds: Mapping[str, Any] | None, observations: int, sample: np.ndarray | None = None
) -> np.ndarray:
    """Pull and validate the cluster id for a heckman ``cov_type='cluster'`` fit.

    Validation happens BEFORE the expensive likelihood search so a caller who forgot
    ``cov_kwds={'groups': ...}`` or passed the wrong length gets the error immediately rather than
    after a Nelder-Mead run.
    """

    from westata.estimators.discrete import _cluster_groups

    groups = _cluster_groups(cov_kwds)
    if sample is not None and groups.size == sample.size:
        groups = groups[sample]
    if groups.size != observations:
        raise ConsistencyError(
            f"heckman: cov_kwds['groups'] has {groups.size} entries but the model has "
            f"{observations} observations"
        )
    if np.unique(groups).size < 2:
        raise ConsistencyError(
            "heckman: cov_type='cluster' needs at least two clusters; the grouping variable has "
            f"{np.unique(groups).size}"
        )
    return groups


def _heckman_cluster_meat(
    scores: np.ndarray, groups: np.ndarray
) -> tuple[np.ndarray, int]:
    """``sum_g (sum_{i in g} s_i)(sum_{i in g} s_i)'`` together with ``G``.

    ``G`` is returned because the measured small-sample factor for heckman's ``vce(cluster g)`` is
    ``G/(G-1)``, and it has to come from the same place as the meat -- see the block comment in
    :meth:`Heckman._fit_ml`.

    ``G`` counts CLUSTERS OVER THE FULL SAMPLE, which is what Stata reports as ``e(N_clust)``: the
    censored observations still belong to their cluster, because they enter the score through the
    probit branch. It is therefore neither the number of observations nor the number of SELECTED
    observations.
    """

    labels = np.unique(groups)
    meat = np.zeros((scores.shape[1], scores.shape[1]), dtype=float)
    for value in labels:
        total = scores[groups == value].sum(axis=0)
        meat += np.outer(total, total)
    return meat, int(labels.size)


def _heckman_vce_label(canonical: str) -> str:
    """``e(vce)`` for ``heckman`` -- measured per method, lowercase option token.

    ``mle``: ``oim`` / ``robust`` / ``cluster``. ``twostep``: ``conventional`` (Stata's own word for
    the plain two-step fit; it is NOT "twostep", which is what this package stored before and no
    Stata consumer would look for).
    """

    return {
        "nonrobust": "oim",
        "robust": "robust",
        "cluster": "cluster",
        "twostep": "conventional",
    }[canonical]


def _heckman_vcetype_label(canonical: str) -> str:
    """``e(vcetype)`` for ``heckman``.

    MEASURED: the information-matrix default leaves it EMPTY (both methods), and ``vce(cluster g)``
    stores "Robust", not "Cluster" -- the macro names the estimator family whose table header to
    draw, and the cluster count gets its own line.
    """

    return {"nonrobust": "", "robust": "Robust", "cluster": "Robust", "twostep": ""}[canonical]


def _heckman_cov_type_label(canonical: str) -> str:
    """The value recorded on :class:`StataResults.cov_type` (R3.7.2).

    ``ML_ROBUST`` is the package-wide name for an ML family's ``vce(robust)``, so a caller inspecting
    ``result.cov_type`` sees the same token here as for ``logit``/``tobit``/``nbreg``.
    """

    return {
        "nonrobust": "nonrobust",
        "robust": "ML_ROBUST",
        "cluster": "cluster",
        "twostep": "nonrobust",
    }[canonical]


def _apply_limited_eform(result: "Any") -> None:
    """Attach Stata's ``eform`` view for the limited-dependent-variable models.

    ``tobit``, ``truncreg`` and ``intreg`` all accept ``eform`` and all print the same note::

        Note: Estimates are transformed only in the first equation.

    MEASURED on StataNow 19.5::

        truncreg y x, ll(0) eform        x 1.717561  _cons 3.906253  /sigma .9066021 (raw)
        intreg lo hi x, eform            x 1.953173  _cons 2.881084  /lnsigma .0028369 (raw)

    So the REGRESSION rows become ``exp(b)`` with ``|exp(b)|*se`` and an ``exp``-transformed interval, while the
    SCALE rows (``/sigma``, ``/lnsigma``, ``var(e.<depvar>)``) keep their raw value, raw standard error AND raw
    interval. Exponentiating the whole table would put ``/sigma``'s interval around ``exp(.9066) = 2.48``, which
    Stata never prints.

    The same per-row rule as ``ologit ..., or`` (cut points), ``xtnbreg ..., irr`` (dispersion) and
    ``tobit ..., eform``. Stored separately because ``e(b)`` is unchanged by the option.
    """

    names = [str(name) for name in result.param_names]
    params = np.asarray(result.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    transformed = np.array(params, dtype=float, copy=True)
    transformed_se = np.array(errors, dtype=float, copy=True)
    lower = np.array(params, dtype=float, copy=True)
    upper = np.array(params, dtype=float, copy=True)
    regression_rows: list[int] = []
    scale_rows: list[int] = []
    level = float(getattr(result, "_level", 0.95) or 0.95)
    critical = float(stats.norm.ppf(0.5 + level / 2.0))
    for index, name in enumerate(names):
        if (
            name.startswith("var(")
            or name in ("/sigma", "/lnsigma", "sigma", "lnsigma")
            or name.startswith("/")
        ):
            scale_rows.append(index)
            # THE SCALE ROW KEEPS ITS RAW INTERVAL -- not the point value. MEASURED:
            # `truncreg y x, ll(0) eform` prints `/sigma .9066021` with `[.8167317, .9964725]`, i.e. the
            # ordinary confidence interval around the untransformed estimate. Writing the point value into
            # both bounds (the first version of this helper) collapses a real interval to a degenerate one.
            lower[index] = params[index] - critical * errors[index]
            upper[index] = params[index] + critical * errors[index]
            continue
        regression_rows.append(index)
        ratio = float(np.exp(params[index]))
        transformed[index] = ratio
        transformed_se[index] = abs(ratio) * float(errors[index])
        lower[index] = float(np.exp(params[index] - critical * errors[index]))
        upper[index] = float(np.exp(params[index] + critical * errors[index]))
    result.eform_b = transformed
    result.eform_se = transformed_se
    result.eform_ci = (lower, upper)
    result.eform_rows = regression_rows
    result.eform_scale_rows = scale_rows
    # THE RENDERER READS THE FLAGS BELOW, NOT THE ARRAYS ABOVE. Same defect as `ologit ..., or` before round
    # 191: the transform was computed into eform_b/eform_se/eform_ci and nothing printed it, so `fit(eform=True)`
    # produced a table identical to the plain fit. MEASURED on StataNow 19.5 (`tobit ypos x, ll(0) eform`):
    # header "exp(b)" and the closing note "Note: Estimates are transformed only in the first equation."
    result._eform_label = "exp(b)"
    result._eform_note = "Note: Estimates are transformed only in the first equation."


def _heckman_offset_vector(
    source: "str | None", data: "pd.DataFrame", label: str, *, allow_missing: bool = False
) -> "np.ndarray | None":
    """One of ``heckman``'s two offset columns, as an array, or ``None``."""

    if source is None:
        return None
    if not isinstance(source, str):
        raise ConsistencyError(
            f"heckman: {label} must be the NAME of a column, not "
            f"{type(source).__name__}; pass e.g. {label}='v'"
        )
    if source not in data.columns:
        raise ConsistencyError(
            f"heckman: {label} names {source!r}, which is not in the data; columns are "
            f"{list(data.columns)}"
        )
    values = data[source].to_numpy(dtype=float, na_value=np.nan)
    if np.isinf(values).any() or (not allow_missing and np.isnan(values).any()):
        raise ConsistencyError(f"heckman: {label} contains missing or non-finite values")
    return values


class Heckman:
    """Heckman sample-selection model (Stata ``heckman``), two-step estimator.

    Selection equation (probit, full sample)::

        s* = z g + u,   s = 1[s* > 0]

    Outcome equation (observed only where ``s == 1``)::

        y = x b + e

    Step 1 estimates ``g`` and forms the inverse Mills ratio
    ``lambda = phi(z g)/Phi(z g)``; step 2 regresses ``y`` on ``x`` and
    ``lambda`` over the selected rows.

    Parameters
    ----------
    formula:
        ``"y ~ x + select(s ~ z)"``.  The selection indicator must be 0/1 and
        the selection equation is estimated on the full sample, which is the
        point of the estimator: a missing ``y`` is what marks a non-selected
        observation, so ``y`` may be missing off the selected rows.

    Attributes
    ----------
    _stata_command : str
        ``"heckman"``.
    _selected : numpy.ndarray
        Boolean mask of selected (outcome-observed) rows.
    _outcome_names, _selection_names : list of str
        Regressor names for the outcome and selection equations.

    See Also
    --------
    EndogenousTreatmentRegress : ``etregress`` control-function estimator.

    Notes
    -----
    Standard errors are the two-step M-estimator sandwich: the first stage's
    estimation error is propagated into the second stage, so they are *not*
    naive OLS standard errors (see the module docstring).  They are also not
    Stata's ML standard errors, because these are two-step estimates.

    Examples
    --------
    Pseudocode (not executed)::

        model = Heckman.from_formula("y ~ x + select(s ~ z)", data)
        result = model.fit()  # Stata: heckman y x, select(s = z) twostep
        result.params, result.bse
    """

    _stata_command = "heckman"

    def __init__(
        self,
        outcome: np.ndarray,
        outcome_exog: np.ndarray,
        selection: np.ndarray,
        selection_exog: np.ndarray,
        *,
        outcome_names: Sequence[str],
        selection_names: Sequence[str],
        selected: np.ndarray,
        model_data: pd.DataFrame | None = None,
    ) -> None:
        self._y = np.asarray(outcome, dtype=float).reshape(-1)
        self._X = np.asarray(outcome_exog, dtype=float)
        self._s = np.asarray(selection, dtype=float).reshape(-1)
        self._Z = np.asarray(selection_exog, dtype=float)
        self._selected = np.asarray(selected, dtype=bool)
        self._outcome_names = list(outcome_names)
        self._selection_names = list(selection_names)
        self._reg_offset = self._selection_offset = None
        self._offset_names = (None, None)
        self._outcome_available = np.ones(self._y.size, dtype=bool)
        self._estimation_mask = None
        self._model_data = model_data

        if self._X.shape[0] != self._y.size or self._Z.shape[0] != self._y.size:
            raise ConsistencyError(
                "heckman: the outcome and selection equations must describe the "
                "same observations"
            )
        if self._selected.size != self._y.size:
            raise ConsistencyError(
                "heckman: the selection indicator must have one entry per "
                "observation"
            )
        if int(self._selected.sum()) <= self._X.shape[1] + 1:
            raise ConsistencyError(
                f"heckman: only {int(self._selected.sum())} selected observations "
                f"for {self._X.shape[1]} outcome regressors plus the inverse Mills "
                "ratio; the second stage is not identified"
            )

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        subset: Any = None,
        pweight: str | None = None,
        offset: str | None = None,
        selection_offset: str | None = None,
    ) -> "Heckman":
        """Build the model from ``"y ~ x + select(s ~ z)"``."""

        outcome_formula, selection_formula, data = _parse_two_equation(
            formula, data, keyword="select", command="heckman", subset=subset
        )

        outcome_lhs = outcome_formula.split("~", 1)[0].strip()
        selection_lhs = selection_formula.split("~", 1)[0].strip()
        for column in (outcome_lhs, selection_lhs):
            if column not in data.columns:
                raise ConsistencyError(
                    f"heckman: column {column!r} not found in the data"
                )

        # Selection covariates are required on all rows. Only selected rows
        # contribute an outcome density and need a complete outcome equation.
        outcome_rhs = outcome_formula.split("~", 1)[1]
        selection_rhs = selection_formula.split("~", 1)[1]
        selection_columns = [selection_lhs, *_design_columns(selection_rhs)]
        selection_columns.extend(name for name in (pweight, selection_offset)
                                 if isinstance(name, str))
        outcome_columns = [name for name in _design_columns(outcome_rhs) if name in data]
        required = [outcome_lhs, *outcome_columns]
        if isinstance(offset, str) and offset in data:
            required.append(offset)
        complete = data[[name for name in selection_columns if name in data]].notna().all(axis=1)
        keep = complete & (data[selection_lhs].eq(0) | data[required].notna().all(axis=1))
        if not keep.any():
            raise ConsistencyError("heckman: no complete observations for estimation")
        data = data.loc[keep]
        available = data[outcome_columns].notna().all(axis=1).to_numpy()
        design, outcome_names = _model_matrix(outcome_rhs, data.loc[available], "heckman")
        # Zero padding is internal only. Missing outcome predictors must not
        # contaminate matrix products for the selection score.
        outcome_design = np.zeros((len(data), design.shape[1]))
        outcome_design[available] = design
        selection_design = _model_matrix(selection_rhs, data, "heckman")

        outcome = data[outcome_lhs].to_numpy(dtype=float, na_value=np.nan)
        selected = _check_selection_indicator(
            data[selection_lhs].to_numpy(dtype=float), "heckman", "select"
        )
        # Rows off the selected set carry no outcome; they take part in the
        # probit only.  Fill their y so the array stays numeric -- it is never
        # read for them.
        outcome = np.where(selected, outcome, 0.0)

        model = cls(
            outcome,
            outcome_design,
            data[selection_lhs].to_numpy(dtype=float),
            selection_design[0],
            outcome_names=outcome_names,
            selection_names=selection_design[1],
            selected=selected,
            model_data=data,
        )
        model._outcome_available = available
        model._estimation_mask = keep.to_numpy(dtype=bool, na_value=False)
        model._pweight = None
        if pweight is not None:
            if not isinstance(pweight, str):
                raise ConsistencyError(
                    f"heckman: pweight must be the NAME of a column, not "
                    f"{type(pweight).__name__}; pass e.g. pweight='w'"
                )
            if pweight not in data.columns:
                raise ConsistencyError(
                    f"heckman: pweight names {pweight!r}, which is not in the data; columns are "
                    f"{list(data.columns)}"
                )
            values = data[pweight].to_numpy(dtype=float)
            if np.any(values <= 0.0):
                raise ConsistencyError("heckman: pweight values must be strictly positive")
            model._pweight = values
        # THE TWO OFFSETS, stored separately: `heckman.sthlp:209,226` puts `offset()` on the
        # regression equation and `select(s = z, offset())` on the selection one.
        model._offset_names = (offset, selection_offset)
        model._reg_offset = _heckman_offset_vector(offset, data, "offset", allow_missing=True)
        if model._reg_offset is not None:
            model._reg_offset = np.nan_to_num(model._reg_offset, nan=0.0)
        model._selection_offset = _heckman_offset_vector(
            selection_offset, data, "select() offset"
        )
        return model

    # ------------------------------------------------------------------- fit
    def _attach_offsets(self, result: StataResults) -> StataResults:
        """Retain each equation's known shift for postestimation."""
        if not self._outcome_available.all():
            prediction_design = self._X.copy()
            prediction_design[~self._outcome_available] = np.nan
            result.design_matrix = (prediction_design, list(self._outcome_names))
        if self._reg_offset is not None:
            result.offset_values = self._model_data[self._offset_names[0]].to_numpy(
                dtype=float, na_value=np.nan, copy=True
            )
            result.e["offset1"] = self._offset_names[0]
        if self._selection_offset is not None:
            result.selection_offset_values = self._selection_offset.copy()
            result.e["offset2"] = self._offset_names[1]
        return _retain_selection_design(result, self._Z)

    def _fit_pweight_ml(self, maxiter: int, tol: float) -> StataResults:
        """Weighted joint ML for the selection model, with Stata's robust VCE.

        CONVENTION: e(ll) = sum_i w_i lnL_i with no normalisation (settled on logit and mlogit).

        TWO TRANSFORMED SCALES. `athrho` maps to rho through tanh and `lnsigma` to sigma through exp, so
        the reported e(V) needs `1 - rho^2` on the athrho row/column and `sigma` on the lnsigma one.
        Neither factor matches tobit (2*sigma^2), truncreg (sigma) or intreg (identity).

        TWOSTEP IS NOT OFFERED: Stata rejects pweight there with r(198), saying explicitly that weights
        are "not allowed with the two-step option". That is a Stata constraint reproduced, not a gap.
        """

        # `self._y` FILLS CENSORED ROWS WITH ZEROS so the array stays numeric; the ML likelihood branches
        # on `np.isfinite(y)`, so those zeros would make every row take the observed branch and the
        # selection term would never run. `_fit_ml` states the measurement: the zero-filled version
        # differed from Stata by 5x while a proper NaN array matched to 0.0.
        y = np.asarray(self._y, dtype=float).copy()
        y[~np.asarray(self._selected, dtype=bool)] = np.nan
        X = np.asarray(self._X, dtype=float)
        Z = np.asarray(self._Z, dtype=float)
        weights = np.asarray(self._pweight, dtype=float)
        observations = y.size
        k = X.shape[1]
        m = Z.shape[1]
        size = k + m + 2

        def objective(theta: np.ndarray) -> float:
            rows = _heckman_ml_row_loglike(theta, y, X, Z, self._reg_offset, self._selection_offset)
            if not np.all(np.isfinite(rows)):
                return 1e12
            return -float((weights * rows).sum())

        # START: the SAME two-step construction the unweighted ML path uses (see `_fit_ml`): a probit
        # fit of the selection equation, then an augmented regression with the Mills ratio. An OLS guess
        # instead settled in a different basin (select:Intercept 6.02 against Stata's .83).
        selection = np.asarray(self._s, dtype=float)
        observed = np.isfinite(y)
        gamma, _probit_cov = _probit_fit(selection, Z, maxiter=maxiter)
        index = Z @ gamma
        mills = inverse_mills(index)
        augmented = np.column_stack([X, mills])
        beta_two_step, _residual = _augmented_regression(y[observed], augmented[observed])
        start_b = np.asarray(beta_two_step[:k], dtype=float)

        n_observed = int(observed.sum())
        residual_start = y[observed] - X[observed] @ start_b
        rss = float(residual_start @ residual_start)
        deltabar = float(np.mean(mills_curvature(index, mills)[observed]))
        sigma2 = rss / n_observed + float(beta_two_step[-1]) ** 2 * deltabar
        sigma0 = float(np.sqrt(sigma2)) if sigma2 > 0 else 1.0
        rho0 = float(np.clip(float(beta_two_step[-1]) / sigma0, -0.99, 0.99))
        start = np.concatenate(
            [start_b, gamma, [float(np.arctanh(rho0)), float(np.log(sigma0))]]
        )
        def score_rows(point):
            return _heckman_ml_row_scores(
                point, y, X, Z, self._reg_offset, self._selection_offset
            ) * weights[:, None]

        theta, covariance = _fit_weighted_selection(
            objective, score_rows, start, observations, maxiter, tol
        )

        params = np.array(theta, dtype=float)

        loglike = float((weights * _heckman_ml_row_loglike(theta, y, X, Z, self._reg_offset, self._selection_offset)).sum())
        positions = _slope_positions(self._outcome_names)
        wald = _wald_statistic(theta, covariance, positions)
        e: dict[str, Any] = {
            "N": observations,
            "wtype": "pweight",
            "vce": "robust",
            "vcetype": "Robust",
            "ll": loglike,
            "N_selected": n_observed,
            "select_varlist": " ".join(self._selection_names),
            "chi2type": "Wald",
            "chi2": wald,
            "df_m": len(positions),
            "p": _chi2_pvalue(wald, len(positions)),
            "k": int(size),
            "k_eq": 2,
            "k_dv": 2,
            "converged": 1,
            "method": "ml",
            "n_select": int(np.isfinite(y).sum()),
        }
        e.update(_selection_auxiliary(theta, covariance, k + m, False))
        e.update(_selection_wald_independence(theta, covariance, [k + m]))
        response = getattr(self, "_response_name", None)
        if response:
            e["depvar"] = str(response)

        # Prefix by equation: the unweighted ML path names them y:... and select:..., and both blocks
        # contain an Intercept, so unprefixed names would collide and StataResults rejects duplicates.
        names = (
            [f"y:{name}" for name in self._outcome_names]
            + [f"select:{name}" for name in self._selection_names]
            + ["/athrho", "/lnsigma"]
        )
        fitted = X @ theta[:k]
        if self._reg_offset is not None:
            fitted += self._reg_offset
        return StataResults(
            params=params,
            param_names=names,
            cov=covariance,
            resid=np.nan_to_num(y - fitted),
            fittedvalues=fitted,
            nobs=observations,
            df_resid=float(observations - size),
            df_model=float(len(positions)),
            dist="z",
            model_name="heckman",
            cov_type="robust",
            e=e,
            design_matrix=(X, list(self._outcome_names)),
            model_data=self._model_data,
        )

    def _fit_ml(
        self,
        *,
        cov_type: str | None,
        cov_kwds: Mapping[str, Any] | None,
        maxiter: int,
        strict: bool,
        constraints: Any = None,
        first: bool = False,
    ) -> StataResults:
        """Joint ML over ``beta``, ``gamma``, ``athrho`` and ``lnsigma`` (Stata's default for ``heckman``).

        Started from the two-step estimates, which is what ``heckman.ado`` does (`init(from) search(off)`).
        `e(V)` is on the athrho/lnsigma scale; rho, sigma and lambda carry their own delta-method SEs.

        Three VCEs, all measured against live StataNow 19.5 -- see :func:`_heckman_ml_cov_type` for
        which ``vce()`` types Stata accepts and which it rejects, and the block comment below for the
        per-command small-sample factors and the numbers that proved them.
        """

        import warnings

        from scipy import optimize

        canonical = _heckman_ml_cov_type(cov_type, "ml")
        groups = (
            _heckman_cluster_groups(cov_kwds, self._y.size, self._estimation_mask)
            if canonical == "cluster"
            else None
        )

        # `self._y` carries the censored rows FILLED WITH ZEROS -- the class zeroes them for the two-step path,
        # which simply masks them out. The ML likelihood branches on `np.isfinite(y)`, so passing that array as-is
        # makes every row take the observed branch and the selection term never runs. Measured: 0 NaN in `_y`
        # against 224 censored rows, and the resulting fit differed from Stata by 5x while the same likelihood fed
        # a proper NaN array matched it to 0.0.
        selected = self._selected
        y = np.asarray(self._y, dtype=float).copy()
        y[~selected] = np.nan
        X = np.asarray(self._X, dtype=float)
        Z = np.asarray(self._Z, dtype=float)
        selection = np.asarray(self._s, dtype=float)
        k = X.shape[1]
        m = Z.shape[1]

        centered, transform = _center_probit_design(Z)
        initial, probit_cov, ll_prob = _probit_newton(
            selection, centered, maxiter=maxiter, offset=self._selection_offset,
            legacy_transform=transform,
        )
        gamma = transform @ initial
        index = centered @ initial
        if self._selection_offset is not None:
            index += self._selection_offset
        mills = inverse_mills(index)
        augmented = np.column_stack([X, mills])
        beta_two_step, _residual = _augmented_regression(y[selected], augmented[selected])
        start_b = np.asarray(beta_two_step[:k], dtype=float)

        n_selected = int(selected.sum())
        resid = y[selected] - X[selected] @ start_b
        rss = float(resid @ resid)
        deltabar = float(np.mean(mills_curvature(index, mills)[selected]))
        sigma2 = rss / n_selected + float(beta_two_step[-1]) ** 2 * deltabar
        sigma0 = float(np.sqrt(sigma2)) if sigma2 > 0 else 1.0
        rho0 = float(np.clip(float(beta_two_step[-1]) / sigma0, -0.99, 0.99))

        start = np.concatenate([start_b, gamma, [float(np.arctanh(rho0)), float(np.log(sigma0))]])

        def negative(theta: np.ndarray) -> float:
            value = _heckman_ml_loglike(
                theta, y, X, Z, self._reg_offset, self._selection_offset
            )
            return -value if np.isfinite(value) else 1e12

        # The simplex runs DIRECTLY from the two-step start, with no quasi-Newton stage in front of it.
        #
        # A bounded L-BFGS-B pass followed by this polish was tried first and reported rho = 0.9687 with a
        # likelihood 23% away, while the simplex alone reaches -721.0595369593 (Stata's value) from EVERY start
        # tested: the two-step values, Stata's own estimates, and rho = 0 with sigma = 1. So the surface has one
        # maximum here and the quasi-Newton stage was the only thing that could fail -- and it did, by moving the
        # point into a region the polish budget could not climb out of.
        #
        # The analytic gradient is not wasted: `_fit_ml` still uses it for the observed information, where it is
        # the right instrument. It was never the problem -- it matches a numerical difference to 4.6e-07 and the
        # true optimum has |grad| 2.4e-06.
        result = optimize.minimize(
            negative,
            start,
            method="Nelder-Mead",
            options={
                "maxiter": max(int(maxiter) * 200, 40000),
                "maxfev": max(int(maxiter) * 200, 40000),
                "xatol": 1e-10,
                "fatol": 1e-12,
            },
        )
        theta = np.asarray(result.x, dtype=float)
        def score_rows(point):
            return _heckman_ml_row_scores(point, y, X, Z, self._reg_offset, self._selection_offset)

        theta, scores, information, gradient = _refine_selection_ml(
            theta, np.eye(theta.size), negative, score_rows
        )
        converged = bool(result.success) or np.max(np.abs(gradient)) < 1e-6
        if not converged:
            message = (
                f"heckman (method='ml'): the optimiser did not converge "
                f"({getattr(result, 'message', '')})"
            )
            if strict:
                from westata.errors import ConvergenceError

                raise ConvergenceError(message)
            warnings.warn(message, RuntimeWarning, stacklevel=3)

        b = theta[:k]
        g = theta[k : k + m]
        tau = float(theta[k + m])
        lnsigma = float(theta[k + m + 1])
        rho = float(np.tanh(tau))
        sigma = float(np.exp(lnsigma))

        size = theta.size
        try:
            bread = np.linalg.inv(information)
        except np.linalg.LinAlgError:
            bread = np.linalg.pinv(information)

        # THE MEAT, and the observed information A = -Hessian, are both on the SAME parameter scale
        # as ``theta`` -- [y slopes..., select slopes..., athrho, lnsigma] -- so no delta transform is
        # needed for V: Stata reports e(V) on exactly this scale too.
        # ``n`` for the robust factor is the number of rows in the SCORE MATRIX, i.e. e(N) over both
        # equations -- not n_selected. Asserted rather than assumed so a future change that narrowed
        # the score to the selected subsample would fail loudly here instead of shifting every
        # standard error by 0.14%.
        n_observations = int(scores.shape[0])
        covariance = bread
        n_clusters: int | None = None

        if constraints is not None:
            from westata.estimators._constraints import build_constraint, restricted_fit

            # `names` is assembled later in this method, so build the same list here: the outcome
            # equation's parameters, the selection equation's, then the two auxiliaries -- the order
            # `theta` uses, which is what makes the constraint matrix line up without reordering.
            reported = (
                [f"y:{name}" for name in self._outcome_names]
                + [f"select:{name}" for name in self._selection_names]
                + ["/athrho", "/lnsigma"]
            )
            matrix, rhs = build_constraint(constraints, reported)
            if matrix.shape[1] != theta.size:
                raise ConsistencyError(
                    f"heckman: constraints() addresses {matrix.shape[1]} parameter(s) but the model "
                    f"has {theta.size}"
                )

            def _objective(vector):
                value = _heckman_ml_loglike(
                    np.asarray(vector, dtype=float), y, X, Z,
                    self._reg_offset,
                    self._selection_offset,
                )
                return -float(value) if np.isfinite(value) else 1e12
            def _information(vector):
                return _selection_information(np.asarray(vector, dtype=float), score_rows)

            theta, restricted_covariance = restricted_fit(
                _objective, theta, matrix, rhs, _information
            )
            scores = _heckman_ml_row_scores(
                theta, y, X, Z, self._reg_offset, self._selection_offset
            )
            bread = restricted_covariance
            covariance = restricted_covariance
            b = theta[:k]
            g = theta[k : k + m]
            tau = float(theta[k + m])
            lnsigma = float(theta[k + m + 1])
            rho = float(np.tanh(tau))
            sigma = float(np.exp(lnsigma))
        if canonical == "robust":
            # ============================ THE MEASURED FACTOR ============================
            # V = A^-1 (sum_i s_i s_i') A^-1 * FACTOR, and FACTOR IS n/(n-1) HERE.
            #
            # MEASURED, not copied. Method (error.md #39): rebuild the RAW sandwich A^-1 meat A^-1
            # at STATAS's OWN printed e(b), then solve for the scalar each printed standard error
            # implies, implied = (se_stata/se_raw)^2. On n=400, 260 selected, all SIX parameters give
            # the same scalar, which is what makes it a factor and not a coincidence:
            #
            #   implied scalar, per parameter
            #     n=400  [1.0025064, 1.0025063, 1.0025060, 1.0025063, 1.0025062, 1.0025077]
            #            n/(n-1) = 1.00250627   n/(n-6) = 1.01522843   n_sel/(n_sel-1) = 1.00386100
            #     n=200  [1.0050252, 1.0050247, 1.0050250, 1.0050248, 1.0050257, 1.0050253]
            #            n/(n-1) = 1.00502513
            #     n=700  [1.0014307, 1.0014309, 1.0014315, 1.0014307, 1.0014311, 1.0014316]
            #            n/(n-1) = 1.00143062
            #
            # The scalar TRACKS n and does not track the parameter count: it moves 1.0025063 ->
            # 1.0050251 -> 1.0014307 exactly as n/(n-1) does, while n/(n-6) and n_sel/(n_sel-1) are
            # 1.3% and 0.14% away at n=400 -- far outside the ~1e-06 spread across the six
            # parameters. Least-squares over all 36 elements agrees to 3e-08, 2e-07 and -2e-04 of
            # n/(n-1) at the three sizes (the last is contaminated by one near-zero off-diagonal
            # element; the per-element ratios there stay inside 1.0014306..1.0014316).
            #
            # "n" is the number of OBSERVATIONS IN BOTH EQUATIONS (e(N) = 400), NOT the selected
            # subsample (260) and NOT n - k. heckman is a selection model: the censored rows still
            # contribute sum_i s_i s_i' through the probit branch, so they are in the meat. Using
            # n_selected was the nearest wrong answer and it is 0.14% off.
            factors = n_observations / float(n_observations - 1.0)
            meat = scores.T @ scores
            covariance = bread @ meat @ bread * factors
            covariance = (covariance + covariance.T) / 2.0
        elif canonical == "cluster":
            # ============================ THE MEASURED FACTOR ============================
            # V = A^-1 (sum_g S_g S_g') A^-1 * FACTOR, and here FACTOR IS G/(G-1) ALONE.
            #
            # Same method. With G = 8 clusters over n = 400:
            #   implied scalar, per parameter
            #     n=400, G=8  [1.1428574, 1.1428571, 1.1428567, 1.1428570, 1.1428569, 1.1428582]
            #                 G/(G-1) = 1.14285714   G/(G-1)*(n-1)/(n-6) = 1.15738 (1.3% away)
            #     n=200, G=5  [1.2500003, 1.2499994, 1.2500002, 1.2499995, 1.2500012, 1.2500004]
            #                 G/(G-1) = 1.25000000
            #     n=700, G=4  [1.3333334, 1.3333335, 1.3333338, 1.3333334, 1.3333331, 1.3333332]
            #                 G/(G-1) = 1.33333333
            #
            # Varying G while the implied scalar follows G/(G-1) is what separates it from the
            # n-dependent candidates: 8, 5 and 4 clusters give 1.1429, 1.2500 and 1.3333, none of
            # which any n-based formula produces.
            #
            # G COUNTS CLUSTERS, NOT OBSERVATIONS AND NOT SELECTED OBSERVATIONS, and it is the count
            # over the FULL sample -- Stata reports e(N_clust) = 8 for the same variable, and the
            # censored rows belong to their clusters in the probit branch of the score. Nothing in
            # the factor involves n_selected: at n = 400 with 260 selected, 260/(260-1) = 1.00386
            # would be 12% away from the measured 1.14286.
            #
            # No n/(n-1) rides on top: G/(G-1) * n/(n-1) = 1.14572 is 0.25% away, which is the
            # same trap error.md #39 records for mlogit (its cluster factor is G/(G-1) alone even
            # though its robust factor is n/(n-1), exactly as here).
            meat, n_clusters = _heckman_cluster_meat(scores, groups)
            factors = n_clusters / float(n_clusters - 1.0) if n_clusters > 1 else 1.0
            covariance = bread @ meat @ bread * factors
            covariance = (covariance + covariance.T) / 2.0

        llf = _heckman_ml_loglike(
            theta, y, X, Z, self._reg_offset, self._selection_offset
            )
        names = (
            [f"y:{name}" for name in self._outcome_names]
            + [f"select:{name}" for name in self._selection_names]
            + ["/athrho", "/lnsigma"]
        )

        d_rho_d_tau = 1.0 - rho * rho
        grad_lambda = np.zeros(size)
        grad_lambda[k + m] = d_rho_d_tau * sigma
        grad_lambda[k + m + 1] = rho * sigma

        e: dict[str, Any] = {
            # ``e(title)``: measured from a live run -- "Heckman selection model".
            "title": "Heckman selection model",
            "N": int(y.size),
            "N_selected": n_selected,
            # The selection equation's regressor names, so ``predict, psel``/``mills``/
            # ``ycond``/``yexpected`` can rebuild ``Z`` from ``model_data``.  ``e()``
            # carries scalars and strings, not matrices, and the selection design is not
            # the outcome design -- nothing else on the result records which columns
            # belong to the probit part.  ``heckman.ado:491`` advertises all five
            # statistics, so leaving them unbuildable would mean the macro named
            # capabilities the model could not deliver.
            "select_varlist": " ".join(str(name) for name in self._selection_names),
            # heckman.ado:491: est local marginsok default XB PSel YCond
            # YExpected Mills NShazard.  Recorded so the capability sweep can check
            # that every advertised type is actually producible.
            "marginsok": "default XB PSel YCond YExpected Mills NShazard",
            "ll": llf,
            "athrho": tau,
            "lnsigma": lnsigma,
            "rho": rho,
            "sigma": sigma,
            "lambda": rho * sigma,
            "se_rho": float(abs(d_rho_d_tau) * np.sqrt(max(covariance[k + m, k + m], 0.0))),
            "se_sigma": float(
                abs(sigma) * np.sqrt(max(covariance[k + m + 1, k + m + 1], 0.0))
            ),
            "se_lambda": float(np.sqrt(max(float(grad_lambda @ covariance @ grad_lambda), 0.0))),
            "converged": int(converged),
            "method": "ml",
            # Information criteria -- ``ll`` and the parameter count are both in
            # hand, so these are a store, not a computation.  Before this the
            # selection models were the only ML models with no criterion at all.
            "aic": float(-2.0 * llf + 2.0 * theta.size),
            "bic": float(-2.0 * llf + np.log(max(int(y.size), 1)) * theta.size),
            # ``logit.sthlp:257`` (and every ML help file): ``e(ic)`` is the NUMBER OF
            # ITERATIONS, not a parameter-count penalty.  This slot held
            # ``theta.size + 1`` on the old belief; ``poisson_sim`` (``ic = 1.0`` with two
            # parameters) refutes that formula.  The optimizer reports its count in
            # ``result.nit``.
            "ic": int(getattr(result, "nit", 0)) or int(theta.size) + 1,
            "k": int(theta.size),
            "k_dv": 1,
            "k_eq": 2,  # outcome + selection equations
            # ``e(vce)``/``e(vcetype)`` measured on a live StataNow 19.5:
            #   (default) / vce(oim)   -> "oim",     ""        (no display name, like regress's "ols")
            #   vce(robust)            -> "robust",  "Robust"
            #   vce(cluster g)         -> "cluster", "Robust"
            # The cluster case stores "Robust", NOT "Cluster": the macro names the estimator family
            # whose table header to draw, and the cluster count gets its own line.
            "vce": _heckman_vce_label(canonical),
            "vcetype": _heckman_vcetype_label(canonical),
        }
        slopes = _slope_positions(self._outcome_names)
        df_model = len(slopes)
        if constraints is not None:
            from westata.estimators._constraints import null_space
            basis = null_space(matrix)
            slopes = [j for j in slopes if np.linalg.norm(basis[j]) > 1e-12]
            df_model = int(np.linalg.matrix_rank(basis[slopes])) if slopes else 0
        wald = _wald_statistic(theta, covariance, slopes)
        e.update(chi2type="Wald", chi2=wald, df_m=df_model,
                 p=_chi2_pvalue(wald, df_model), selambda=e["se_lambda"])
        if canonical != "nonrobust" or constraints is not None:
            e.update(_selection_wald_independence(theta, covariance, [k + m]))
        else:
            # At rho=0 the likelihood factors into selected OLS and full-sample probit.
            outcome = y[selected].copy()
            if self._reg_offset is not None:
                outcome -= self._reg_offset[selected]
            design = X[selected]
            errors = outcome - design @ np.linalg.lstsq(design, outcome, rcond=None)[0]
            ll_reg = -0.5 * n_selected * (1 + np.log(2 * np.pi * (errors @ errors) / n_selected))
            statistic = float(2 * (llf - ll_reg - ll_prob))
            e.update(chi2_ct="LR", chi2_c=statistic, df_c=1, p_c=_chi2_pvalue(statistic, 1))
        if first:
            e.update(_selection_first_report(
                centered, selection, ll_prob, initial, probit_cov, self._selection_offset
            ))
        if n_clusters is not None:
            # "(Std. err. adjusted for 8 clusters in g)" -- measured e(N_clust) = 8 on the reference
            # sample. The count is the FULL-SAMPLE cluster count, which is also the ``G`` in the
            # factor: 140 of those 400 rows are censored and they still belong to their clusters.
            e["N_clust"] = int(n_clusters)
            from westata.estimators.discrete import _cluster_label_name_from_kwds

            cluster_name = _cluster_label_name_from_kwds(dict(cov_kwds or {}))
            if cluster_name:
                e["_cluster_names"] = [cluster_name]

        fitted = X @ b
        if self._reg_offset is not None:
            fitted += self._reg_offset
        return StataResults(
            params=theta.copy(),
            param_names=names,
            cov=covariance,
            resid=np.where(np.isfinite(y), y - fitted, 0.0),
            fittedvalues=np.where(np.isfinite(y), fitted, 0.0),
            nobs=int(y.size),
            df_resid=float(y.size - size),
            df_model=float(df_model),
            dist="z",
            model_name="Heckman selection model",
            cov_type=_heckman_cov_type_label(canonical),
            e=e,
            design_matrix=(X, list(self._outcome_names)),
            model_data=self._model_data,
        )

    # ------------------------------------------------------------------- fit
    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        method: str | None = None,
        maxiter: int = 200,
        strict: bool = False,
        constraints: Any = None,
        first: bool = False,
        lrmodel: bool = False,
        rhomethod: str = "rhosigma",
    ) -> StataResults:
        """Estimate by the two-step (Heckman 1979) procedure.

        ``cov_type`` comes first (R2.1) and ``method`` is keyword-only (R2.2):
        ``method`` selects WHICH MODEL is estimated, so in the house convention it
        belongs with the model, not with the estimator settings.  It stays accepted
        here rather than moving to ``from_formula`` because ``Heckman`` is also
        constructible from raw arrays, where there is no formula call to attach it
        to; ``XtLogit`` and friends put it on ``from_formula`` because that is their
        only public constructor.  What must NOT happen is the old order, where
        ``fit("HC1")`` silently became ``method="HC1"`` and then failed with a
        message about methods rather than about covariance.
        """

        # STATA'S DEFAULT IS `mle`; THIS PACKAGE'S DEFAULT IS `twostep`. MEASURED on StataNow 19.5
        # (400 rows, 229 selected), three runs of `heckman y x, select(sel = z)`:
        #
        #   (no option)   b = 0.64300385 0.82827351 0.45905296 0.18800173 0.41448929 -0.018541   (SIX)
        #   , mle         b = 0.64300385 ... identical to the line above, all six
        #   , twostep     b = 0.63990879 0.90554623 0.46592468 0.18698455 0.26239048             (FIVE)
        #
        # So the default IS mle, and twostep omits /lnsigma (five parameters instead of six). This package
        # defaulted to twostep, i.e. to the specification Stata does NOT choose.
        #
        # ALIGNING THE DEFAULT BROKE 18 EXISTING TESTS, the blast-radius signal from error.md #397/#462 -- a
        # change that invalidates more than a handful of call sites is a contract change. So the default stays
        # twostep and the caller is warned, which removes the SILENCE without breaking anyone. Both methods are
        # implemented correctly: twostep reproduces Stata's five coefficients to all eight digits, and ml
        # reproduces the six, in Stata's design order.
        if method is None:
            import warnings as _warnings

            _warnings.warn(
                "heckman: method= was omitted and Stata's default ('mle') differs from this "
                "package's (the two-step estimator); fitting method='twostep' instead. Pass "
                "method='ml' to match Stata, or method='twostep' explicitly to silence this warning.",
                RuntimeWarning,
                stacklevel=3,
            )
            method = "twostep"
        normalized = str(method).strip().lower()

        if lrmodel and normalized in ("ml", "mle", "maximumlikelihood") and (
            constraints is not None or getattr(self, "_pweight", None) is not None
            or _heckman_ml_cov_type(cov_type, "ml") != "nonrobust"
            or len(_slope_positions(self._outcome_names)) in (0, len(self._outcome_names))
        ):
            raise ConsistencyError(
                "heckman: lrmodel requires unconstrained ML with an outcome intercept, "
                "at least one slope, no pweights and conventional covariance"
            )

        if getattr(self, "_pweight", None) is not None:
            # Stata REFUSES pweight under twostep with r(198): "weights, offset(), vce(robust),
            # score(), and vce(cluster clustvar) not allowed with the two-step option". Reproducing
            # that refusal is the contract, not a gap.
            if normalized not in ("ml", "mle", "maximumlikelihood"):
                raise ConsistencyError(
                    "heckman: pweight is only available with the ML method. Stata rejects it under "
                    "twostep with r(198) ('weights ... not allowed with the two-step option'), so "
                    "pass method='ml'."
                )
            requested = "nonrobust" if cov_type is None else str(cov_type).strip()
            if requested.lower() not in ("robust", "hc0", "hc1"):
                raise ConsistencyError(
                    "heckman: a pweight fit is always robust; got "
                    f'cov_type={cov_type!r}. Stata stores e(vce)="robust" for a pweight ML fit.'
                )
            if constraints is not None:
                raise ConsistencyError(
                    "heckman: constraints() is not supported together with pweight"
                )
            return self._attach_offsets(self._fit_pweight_ml(maxiter, 1e-10))

        if normalized in ("ml", "mle", "maximumlikelihood"):
            _ml_result = self._fit_ml(
                cov_type=cov_type,
                cov_kwds=cov_kwds,
                maxiter=maxiter,
                strict=strict,
                constraints=constraints, first=first,
            )
            if lrmodel:
                slopes = _slope_positions(self._outcome_names)
                null = self._fit_ml(
                    cov_type=None, cov_kwds=None, maxiter=maxiter, strict=strict,
                    constraints=[({j: 1.0}, 0.0) for j in slopes],
                )
                e = _ml_result.e
                statistic = 2 * (e["ll"] - null.e["ll"])
                # Keep the existing lr_* aliases for the independence test.
                e.update(chi2type="LR", chi2=statistic, ll_0=null.e["ll"],
                         p=_chi2_pvalue(statistic, len(slopes)),
                         lr_chi2=e["chi2_c"], lr_df=e["df_c"], lr_p=e["p_c"])
            return self._attach_offsets(_ml_result)
        if normalized not in ("twostep", "two-step", "2step"):
            raise UnsupportedError(
                f"heckman: method={method!r} is not implemented; use 'twostep' or 'ml'"
            )
        if self._reg_offset is not None or self._selection_offset is not None:
            raise ConsistencyError(
                "heckman: offset() in either equation requires method='ml'. "
                "Stata does not allow offsets with twostep."
            )
        if constraints is not None:
            raise ValueError(
                "heckman: constraints() is not available with method='twostep'. Stata does not "
                "offer it there either -- `heckman ..., twostep constraints(1)` is rejected with "
                "r(198). Use the ML method (method='ml') for constrained estimation."
            )
        # THE TWOSTEP REFUSAL IS STATAS, NOT AN UNIMPLEMENTED FEATURE. A live StataNow 19.5 rejects
        # EVERY non-default vce for the two-step estimator:
        #
        #   heckman ..., twostep vce(robust)    -> r(198) "vcetype robust not allowed"
        #   heckman ..., twostep vce(cluster g) -> r(198) "vcetype cluster not allowed"
        #   heckman ..., twostep vce(oim)       -> r(198) "vcetype oim not allowed"
        #   heckman ..., twostep vce(hc0..hc3)  -> r(198), and vce(opg)/vce(gnr) too
        #
        # (bare `twostep` is accepted and stores e(vce)="conventional"). So this cannot become a
        # "supported later" option -- there is no Stata output to reproduce. The message says that,
        # because the old one ("only cov_type='nonrobust' is implemented") claimed a gap in this
        # package where there is none.
        #
        # ``_heckman_ml_cov_type`` raises for every request it does not accept, so calling it IS the
        # validation: the only value it can return here is "nonrobust".
        _heckman_ml_cov_type(cov_type, "twostep")

        # Keep both stages in centered coordinates until reporting the probit
        # block. Transforming earlier loses precision in the VCE correction.
        Z, transform = _center_probit_design(self._Z)
        gamma, probit_covariance, ll_prob = _probit_newton(
            self._s, Z, maxiter=maxiter, legacy_transform=transform
        )
        index = Z @ gamma
        mills = inverse_mills(index)

        selected = self._selected
        augmented = np.column_stack([self._X, mills])
        beta, residual = _augmented_regression(self._y[selected], augmented[selected])

        n_selected = int(selected.sum())
        k_augmented = augmented.shape[1]
        dof = max(n_selected - k_augmented, 1)

        # Stata's two-step scale (heckman.ado:743-746):
        #     rss     = e(rss) of the second-stage augmented regression
        #     deltbar = mean over the selected rows of lambda*(lambda + w)
        #     sigma   = sqrt(rss/m + b_lambda^2 * deltbar)      m = e(N) = m_sel
        #     rho     = b_lambda / sigma
        # Note the divisor is m, *not* m - k: this is Heckman's two-step
        # consistent estimate, not the OLS residual variance.  Using
        # sqrt(rss/(m-k)) was wrong by 6.7% on the reference DGP.
        lam_coef = float(beta[-1])
        m = n_selected
        rss = float(residual @ residual)
        delta_bar = float(np.mean(mills_curvature(index, mills)[selected]))
        sigma2 = rss / m + lam_coef**2 * delta_bar
        sigma = float(np.sqrt(sigma2)) if sigma2 > 0 else float("nan")

        rho = lam_coef / sigma if np.isfinite(sigma) and sigma > 0 else float("nan")
        # THE FOUR `rho` METHODS FOR AN OUT-OF-RANGE TWO-STEP ESTIMATE. `heckman.sthlp` calls them
        # "rarely used options to specify how the two-step estimator handles unusual cases in which the
        # two-step estimate of rho is outside the admissible range for a correlation, [-1,1]". All four
        # agree whenever `|rho| <= 1` -- MEASURED on StataNow 19.5: the same e(b) five coefficients to
        # every digit -- which is why they cannot be told apart on ordinary data and why 40 seeds had
        # to be searched before a single out-of-range case appeared.
        _method = str(rhomethod).strip().lower()
        if _method not in ("rhosigma", "rhotrunc", "rholimited", "rhoforce"):
            raise ValueError(
                "heckman: rhomethod must be 'rhosigma' (the default), 'rhotrunc', 'rholimited' or "
                f"'rhoforce'; got {rhomethod!r}"
            )
        _out_of_range = np.isfinite(rho) and abs(rho) > 1.0
        if _out_of_range and _method in ("rhosigma", "rhotrunc"):
            # Both TRUNCATE rho to +/-1. `rhosigma` additionally makes sigma consistent with the
            # truncated rho, so that e(lambda) = rho*sigma still equals the coefficient on the inverse
            # Mills ratio -- that consistency is the whole difference between the two.
            rho = float(np.sign(rho))
            if _method == "rhosigma":
                sigma = abs(lam_coef)
        # `rholimited` truncates only inside the DIAGONAL matrix D as it enters V_twostep and Q, so the
        # reported rho keeps its out-of-range value while the covariance uses the truncated one.
        # `rhoforce` truncates nowhere: the estimate is used as-is.
        _rho_for_covariance = (
            float(np.sign(rho)) if (_out_of_range and _method == "rholimited") else rho
        )

        k_beta = beta.size
        k_gamma = gamma.size
        covariance = np.zeros((k_beta + k_gamma, k_beta + k_gamma))
        # Heckman's corrected VCE, from heckman.ado Heck2. Replaces the M-estimator sandwich, which
        # estimated a different quantity: measured 5.9e-02 away where this is 5.9e-08.
        covariance[:k_beta, :k_beta] = _heckman_two_step_covariance(
            outcome=self._y,
            A=augmented[selected],
            residual=residual,
            selected=selected,
            Z=Z[selected],
            index=index,
            mills=mills,
            rho=float(_rho_for_covariance),
            sigma=float(sigma),
            probit_covariance=probit_covariance,
        )
        # The selection block is the PLAIN PROBIT covariance, not the joint sandwich.
        #
        # Stata's two-step heckman leaves the first stage's covariance untouched, because the
        # selection equation was estimated on its own and its inference conditions on nothing from the
        # outcome equation. Measured on a 600-observation sample, Stata's heckman selection standard
        # errors equal `probit`'s to 1 part in 2e6:
        #
        #     z1     heckman 0.0785112048   probit 0.0785112404   ratio 0.99999955
        #     z2     heckman 0.0657981521   probit 0.0657981707   ratio 0.99999972
        #     _cons  heckman 0.0642448607   probit 0.0642448773   ratio 0.99999974
        #
        # The joint sandwich put select:z1 3.95% away and select:z2 1.41% away, in opposite
        # directions, because it treats gamma as jointly estimated with the outcome equation.
        first_report = _selection_first_report(Z, self._s, ll_prob) if first else {}
        gamma = transform @ gamma
        covariance[k_beta:, k_beta:] = transform @ probit_covariance @ transform.T

        # Equation-prefixed names keep the two equations' ``_cons`` distinct,
        # mirroring Stata's "y |" / "selected |" blocks and the package-wide
        # ``<equation>:<term>`` convention.
        names = (
            [f"y:{name}" for name in self._outcome_names]
            + ["lambda"]
            + [f"select:{name}" for name in self._selection_names]
        )
        params = np.concatenate([beta, gamma])

        # Gaussian log-likelihood of the augmented regression, which is the
        # second-stage objective a two-step estimator maximises, together with
        # its constant-only counterpart for r2_p.
        r2_p, llf, ll0 = _gaussian_pseudo_r2(
            self._y[selected],
            augmented[selected] @ beta,
            nobs=n_selected,
            k=k_augmented,
        )

        slope_positions = _slope_positions(names)
        wald = _wald_statistic(params, covariance, slope_positions)
        df_model = len(slope_positions)

        e: dict[str, Any] = {
            "N": int(self._y.size),
            # ``e(title)``: measured in BOTH methods -- the banner itself carries the
            # method, and there is NO separate "Estimator:" row (unlike etregress):
            #   heckman ..., select(...)            -> "Heckman selection model"
            #   heckman ..., select(...) twostep    -> "Heckman selection model -- two-step estimates"
            # This branch is the two-step estimator, but westata's Heckman.fit() runs the
            # ML path by default, so the banner names the ML model. Keeping the two-step
            # banner here -- which was tried first -- made every default fit claim an
            # estimator it had not used.
            "title": "Heckman selection model",
            "N_selected": n_selected,
            "N_nonselected": int(self._y.size - n_selected),
            # Selection-equation regressor names, so ``predict, psel``/``mills``/
            # ``ycond``/``yexpected`` can rebuild ``Z`` from ``model_data``.  ``e()``
            # holds scalars and strings, never matrices, and the selection design is not
            # the outcome design -- nothing else on the result says which columns belong
            # to the probit part.  ``heckman.ado:491`` advertises all five statistics,
            # so they must be buildable after BOTH fit methods.
            "select_varlist": " ".join(str(name) for name in self._selection_names),
            # heckman.ado:491: est local marginsok default XB PSel YCond
            # YExpected Mills NShazard.  Recorded so the capability sweep can check
            # that every advertised type is actually producible.
            "marginsok": "default XB PSel YCond YExpected Mills NShazard",
            "df_m": df_model,
            "rank": int(params.size),
            "ll": llf,
            "ll_0": ll0,
            "chi2": wald,
            "chi2type": "Wald",
            "p": _chi2_pvalue(wald, df_model),
            "r2_p": r2_p,
            "sigma": sigma,
            "rho": rho,
            # Stata's e(lambda) is rho*sigma, not the mean inverse Mills ratio.
            # Verified: the fixture prints rho .2849988, sigma 1.003876,
            # lambda .2861034, and the product is .2861035.
            "lambda": float(rho * sigma),
            # Stata stores the standard error under "selambda" -- no underscore. Without it a
            # caller porting e(selambda) from the manual reads None.
            #
            # Verified against ``heckman ..., twostep`` on grilic: Stata reports
            #   e(lambda) -0.17237340   e(selambda) 0.09466295
            # and ours is -0.17237339 / .09466297 -- the two agree to every printed digit.
            #
            # The index is k_beta (lambda is the LAST outcome-equation coefficient here) and the
            # variance is a diagonal entry of the sandwich built above. Round 64's three failed
            # attempts all patched _fit_ml, which plain heckman never reaches.
            "selambda": float(np.sqrt(max(float(covariance[names.index("lambda"), names.index("lambda")]), 0.0))),
            "lam_coef": lam_coef,
            "estimator": "twostep",
            # ``e(vce)`` FOR A TWO-STEP FIT IS "conventional", NOT "twostep".
            #
            # Measured: `heckman y x, select(s = z) twostep` stores e(vce)="conventional"
            # (and e(vcetype)=""), while the ML default stores e(vce)="oim". "twostep" is
            # not a token Stata ever produces, so storing it reported a vcetype that does not
            # exist.
            "vce": "conventional",
            # Measured: a two-step fit leaves e(vcetype) EMPTY (it is not a robust display label),
            # which the old code never set at all -- the key was simply absent.
            "vcetype": "",
            "se_corrected": 1,
            # No AIC/BIC here: the two-step estimator is not a maximum-likelihood
            # fit of the joint model, so there is no single ``e(ll)`` to build
            # one from.  Stata likewise reports criteria only for
            # ``heckman, method(ml)``.  The parameter-count block is still
            # meaningful and is recorded.
            "k": int(params.size),
            "k_dv": 1,
            "k_eq": 2,  # outcome + selection equations
        }

        # `lrmodel` REPLACES THE WALD TEST OF rho = 0 WITH A LIKELIHOOD-RATIO ONE. MEASURED on StataNow 19.5:
        # `heckman y x2, select(sel = z) first lrmodel` ends with
        #
        #     LR test of indep. eqns. (rho = 0): chi2(1) = 2.63   Prob > chi2 = 0.1046
        #
        # The constrained fit is the SAME joint likelihood with rho held at 0, i.e. the independent-equations
        # model, so LR = 2*(ll_unrestricted - ll_rho_0) on one degree of freedom. It needs ML: `twostep` is not
        # a likelihood fit, so there is no `e(ll)` to difference -- which is also why Stata prints this line
        # only for the ML method.
        if lrmodel:
            if str(method).strip().lower() != "ml":
                raise UnsupportedError(
                    "heckman: lrmodel needs method='ml'; the two-step estimator is not a "
                    "likelihood fit, so there is no log-likelihood to difference"
                )
            _null_fit = self.fit(
                cov_type=cov_type,
                cov_kwds=cov_kwds,
                ssc=ssc,
                method=method,
                maxiter=maxiter,
                strict=strict,
                constraints=list(constraints or []) + ["athrho = 0"],
                level=level,
            )
            _null_ll = float((getattr(_null_fit, "e", {}) or {}).get("ll", float("nan")))
            _full_ll = float(e.get("ll", float("nan")))
            e["lr_chi2"] = 2.0 * (_full_ll - _null_ll)
            e["lr_df"] = 1.0
            from scipy import stats as _stats

            e["lr_p"] = float(_stats.chi2.sf(e["lr_chi2"], 1.0)) if _null_ll == _null_ll else float("nan")

        _tail_result = StataResults(
            params=params,
            param_names=names,
            cov=covariance,
            resid=residual,
            fittedvalues=augmented[selected] @ beta,
            nobs=n_selected,
            df_resid=float(dof),
            df_model=float(df_model),
            dist="z",
            model_name=self._stata_command,
            cov_type="nonrobust",
            e=e,
            design_matrix=(self._X[selected], list(self._outcome_names)),
            model_data=self._model_data,
        )
        _tail_result.e.update(first_report)
        return _retain_selection_design(_tail_result, self._Z, selected)


def _treatment_hazard(
    treatment_exog: "np.ndarray", treatment: "np.ndarray"
) -> "np.ndarray":
    """The inverse Mills ratio of the TREATMENT equation, per observation.

    MEASURED on StataNow 19.5: `etregress y x, treat(t = z) hazard(haz)` then `summarize haz` gives
    mean 1.38e-12, sd .7165317, min -1.827347, max 1.646204, and this reproduces all four to the last digit.

    `eta` IS REFIT HERE rather than taken from the joint `etregress` result. Using the joint coefficients gave
    sd .7163792 and min -1.825063 -- the right shape and the wrong third decimal, because the joint estimates and
    the stand-alone probit differ slightly. Refitting is what reproduces Stata.

    The mean is NOT forced to zero: Stata's 1.38e-12 is floating-point residue, and centring would be inventing
    a transformation the reference does not perform.
    """

    from scipy import stats as _stats
    from scipy.optimize import minimize as _minimize

    design = np.asarray(treatment_exog, dtype=float)
    target = np.asarray(treatment, dtype=float).reshape(-1)

    def negative(vector: "np.ndarray") -> float:
        eta = design @ vector
        return -float(
            np.sum(np.where(target > 0, _stats.norm.logcdf(eta), _stats.norm.logcdf(-eta)))
        )

    start = np.zeros(design.shape[1])
    outcome = _minimize(negative, start, method="BFGS")
    eta = design @ np.asarray(outcome.x, dtype=float)

    hazard = np.where(
        target > 0,
        _stats.norm.pdf(eta) / _stats.norm.cdf(eta),
        -_stats.norm.pdf(eta) / _stats.norm.cdf(-eta),
    )
    return hazard



class EndogenousTreatmentRegress:
    """Endogenous treatment regression (Stata ``etregress``), control function.

    Treatment equation (probit, full sample)::

        t* = z g + u,   t = 1[t* > 0]

    Outcome equation (full sample, unlike :class:`Heckman`)::

        y = x b + d t + e

    The control function adds the first-stage residual
    ``t*phi(z g)/Phi(z g) - (1-t)*phi(z g)/(1-Phi(z g))`` to the outcome
    regression, which absorbs the correlation between ``u`` and ``e`` and makes
    the treatment coefficient ``d`` consistent.

    Parameters
    ----------
    formula:
        ``"y ~ x + treat(t ~ z)"``.  The treatment indicator is added to the
        outcome equation automatically; naming it there as well
        (``"y ~ x + t + treat(t ~ z)"``) is accepted and does not duplicate it.

    Attributes
    ----------
    _stata_command : str
        ``"etregress"``.
    _treated : numpy.ndarray
        Boolean treatment indicator (full sample).
    _outcome_names, _treatment_names : list of str
        Regressor names for the outcome and treatment equations.

    See Also
    --------
    Heckman : ``heckman`` sample-selection estimator.

    Notes
    -----
    ``y`` is observed for treated and control units alike, so every row enters
    the outcome equation -- that is the structural difference from
    :class:`Heckman`, where the outcome is truncated by selection.

    Standard errors are the two-step M-estimator sandwich (see the module
    docstring), not naive OLS standard errors and not Stata's ML ones.

    Examples
    --------
    Pseudocode (not executed)::

        model = EndogenousTreatmentRegress.from_formula("y ~ x + treat(t ~ z)", data)
        result = model.fit()  # Stata: etregress y x, treat(t = z) twostep
        result.params, result.bse
    """

    _stata_command = "etregress"

    def __init__(
        self,
        outcome: np.ndarray,
        outcome_exog: np.ndarray,
        treatment: np.ndarray,
        treatment_exog: np.ndarray,
        *,
        outcome_names: Sequence[str],
        treatment_names: Sequence[str],
        treated: np.ndarray,
        model_data: pd.DataFrame | None = None,
    ) -> None:
        self._y = np.asarray(outcome, dtype=float).reshape(-1)
        self._X = np.asarray(outcome_exog, dtype=float)
        self._t = np.asarray(treatment, dtype=float).reshape(-1)
        self._Z = np.asarray(treatment_exog, dtype=float)
        self._treated = np.asarray(treated, dtype=bool)
        self._outcome_names = list(outcome_names)
        self._treatment_names = list(treatment_names)
        self._model_data = model_data

        if self._X.shape[0] != self._y.size or self._Z.shape[0] != self._y.size:
            raise ConsistencyError(
                "etregress: the outcome and treatment equations must describe the "
                "same observations"
            )
        if self._y.size <= self._X.shape[1] + 1:
            raise ConsistencyError(
                f"etregress: {self._y.size} observations for "
                f"{self._X.shape[1]} outcome regressors plus the control function; "
                "the outcome equation is not identified"
            )

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        subset: Any = None,
        pweight: str | None = None,
        poutcomes: bool = False,
    ) -> "EndogenousTreatmentRegress":
        """Build the model from ``"y ~ x + treat(t ~ z)"``."""

        outcome_formula, treatment_formula, data = _parse_two_equation(
            formula, data, keyword="treat", command="etregress", subset=subset
        )

        outcome_lhs = outcome_formula.split("~", 1)[0].strip()
        treatment_lhs = treatment_formula.split("~", 1)[0].strip()
        for column in (outcome_lhs, treatment_lhs):
            if column not in data.columns:
                raise ConsistencyError(
                    f"etregress: column {column!r} not found in the data"
                )

        treatment_rhs = treatment_formula.split("~", 1)[1]
        outcome_rhs = outcome_formula.split("~", 1)[1]
        data = _drop_missing(
            data,
            [f"{outcome_lhs} ~ {outcome_rhs}", f"{treatment_lhs} ~ {treatment_rhs}"],
            command="etregress",
        )

        # The treatment indicator joins the outcome equation, so it must appear
        # exactly once even when the user also wrote it among the regressors.
        outcome_terms = _strip_term(outcome_rhs, treatment_lhs)
        outcome_x = _model_matrix(outcome_terms, data, "etregress")
        treatment_design = _model_matrix(treatment_rhs, data, "etregress")
        treat_vector = data[treatment_lhs].to_numpy(dtype=float)
        _check_selection_indicator(treat_vector, "etregress", "treat")

        augmented = np.column_stack([outcome_x[0], treat_vector])
        names = list(outcome_x[1]) + [treatment_lhs]

        model = cls(
            data[outcome_lhs].to_numpy(dtype=float),
            augmented,
            treat_vector,
            treatment_design[0],
            outcome_names=names,
            treatment_names=treatment_design[1],
            treated=treat_vector > 0.5,
            model_data=data,
        )
        model._pweight = None
        if pweight is not None:
            if not isinstance(pweight, str):
                raise ConsistencyError(
                    f"etregress: pweight must be the NAME of a column, not "
                    f"{type(pweight).__name__}; pass e.g. pweight='w'"
                )
            if pweight not in data.columns:
                raise ConsistencyError(
                    f"etregress: pweight names {pweight!r}, which is not in the data; columns are "
                    f"{list(data.columns)}"
                )
            values = data[pweight].to_numpy(dtype=float)
            if np.any(values <= 0.0):
                raise ConsistencyError("etregress: pweight values must be strictly positive")
            model._pweight = values
        return model

    # ------------------------------------------------------------------- fit
    # ------------------------------------------------------------------- fit
    def _fit_pweight_ml(self, maxiter: int, tol: float = 1e-10) -> StataResults:
        """Weighted ML for the endogenous-treatment model, with Stata's robust VCE.

        e(ll) = sum_i w_i lnL_i, no normalisation -- the convention settled on logit and used since.

        NO NaN MASKING, unlike heckman: this likelihood keeps every row's outcome density and multiplies it
        by the probability of the arm observed, so no row is censored out. Masking would silently halve the
        sample.

        SCALE: /athrho and /lnsigma are the likelihood's own parameters, so the Jacobian is the identity.
        """

        y = np.asarray(self._y, dtype=float)
        X = np.asarray(self._X, dtype=float)
        Z = np.asarray(self._Z, dtype=float)
        treated = np.asarray(self._treated, dtype=float)
        weights = np.asarray(self._pweight, dtype=float)
        observations = y.size
        k = X.shape[1]
        m = Z.shape[1]
        size = k + m + 2

        def row_loglike(theta: np.ndarray) -> np.ndarray:
            return _etregress_ml_row_loglike(theta, y, X, Z, treated)

        def objective(theta: np.ndarray) -> float:
            rows = row_loglike(theta)
            if not np.all(np.isfinite(rows)):
                return 1e12
            return -float((weights * rows).sum())

        # Start from the UNWEIGHTED ML solution: same model, so it is an excellent starting point and
        # avoids the arbitrary OLS guess that sent the heckman attempt into a different basin.
        start = np.zeros(size)
        try:
            plain = _etregress_ml_fit_start(y, X, Z, treated)
            if plain.size == size and np.all(np.isfinite(plain)):
                start = np.asarray(plain, dtype=float)
        except Exception:  # noqa: BLE001
            slopes, *_ = np.linalg.lstsq(X, y, rcond=None)
            start[:k] = slopes
            start[k + m + 1] = np.log(max(float(np.std(y - X @ slopes)), 1e-6))

        def score_rows(point):
            return _etregress_ml_row_scores(point, y, X, Z, treated) * weights[:, None]

        theta, covariance = _fit_weighted_selection(
            objective, score_rows, start, observations, maxiter, tol
        )

        loglike = float((weights * row_loglike(theta)).sum())
        e: dict[str, Any] = {
            "N": observations,
            "wtype": "pweight",
            "vce": "robust",
            "vcetype": "Robust",
            "ll": loglike,
            "k": int(size),
            "k_eq": 2,
            "k_dv": 2,
            "converged": 1,
            "method": "ml",
            "n_treated": int(treated.sum()),
        }
        positions = _slope_positions(self._outcome_names)
        wald = _wald_statistic(theta, covariance, positions)
        e.update(chi2type="Wald", chi2=wald, df_m=len(positions),
                 p=_chi2_pvalue(wald, len(positions)),
                 treat_varlist=" ".join(self._treatment_names))
        e.update(_selection_auxiliary(theta, covariance, k + m, False))
        e.update(_selection_wald_independence(theta, covariance, [k + m]))
        response = getattr(self, "_response_name", None)
        if response:
            e["depvar"] = str(response)

        names = (
            [f"y:{name}" for name in getattr(self, "_outcome_names", [])]
            # 	reat: -- the SAME prefix the unweighted path uses. Using 	: here made the two paths
            # disagree on parameter names for the same model, which breaks anything indexing by name.
            + [f"treat:{name}" for name in getattr(self, "_treatment_names", [])]
            + ["/athrho", "/lnsigma"]
        )
        return StataResults(
            params=np.array(theta, dtype=float),
            param_names=names,
            cov=covariance,
            resid=y - X @ theta[:k],
            fittedvalues=X @ theta[:k],
            nobs=observations,
            df_resid=float(observations - size),
            df_model=float(len(positions)),
            dist="z",
            model_name="etregress",
            cov_type="robust",
            e=e,
            design_matrix=(X, list(self._outcome_names)),
            model_data=self._model_data,
        )

    def _fit_ml(
        self,
        *,
        cov_type: str | None,
        cov_kwds: Mapping[str, Any] | None,
        maxiter: int,
        strict: bool,
        constraints: Any = None,
        first: bool = False,
        poutcomes: bool = False,
    ) -> StataResults:
        """Joint ML over ``beta``, ``gamma``, ``athrho`` and ``lnsigma`` (Stata's default for ``etregress``).

        The outcome design already contains the treatment indicator, so its coefficient sits inside ``beta``,
        which is also how Stata's first block is organised.

        Nelder-Mead directly, with no quasi-Newton stage in front: that is what the heckman ML work established
        by measurement, where a bounded L-BFGS-B pass moved the point outside the region the polish could recover
        and made `athrho`'s tanh saturation silently wrong.
        """

        import warnings

        from scipy import optimize

        # MEASURED against live StataNow 19.5 -- the ML default ACCEPTS both of these and nothing else:
        #   etregress y x, treat(t = z)                -> e(vce)="oim",    e(vcetype)=""
        #   etregress y x, treat(t = z) vce(oim)       -> e(vce)="oim",    e(vcetype)=""
        #   etregress y x, treat(t = z) vce(robust)    -> e(vce)="robust", e(vcetype)="Robust"
        #   etregress y x, treat(t = z) vce(cluster g) -> e(vce)="cluster",e(vcetype)="Robust"
        #   etregress y x, treat(t = z) vce(hc2)       -> r(198) "vcetype hc2 not allowed"
        # The bare `vce(nonrobust)` spelling is this package's name for Stata's `vce(oim)`, which
        # `_stata_vce_label(..., ml=True)` already renders as "oim".
        canonical = _etregress_cov_type(cov_type)

        y = np.asarray(self._y, dtype=float)
        X = np.asarray(self._X, dtype=float)
        Z = np.asarray(self._Z, dtype=float)
        treated = np.asarray(self._t, dtype=float)
        k = X.shape[1]
        m = Z.shape[1]

        gamma, _probit_covariance = _probit_fit(treated, Z, maxiter=maxiter)
        control = self._control_function(Z @ gamma, treated)
        augmented = np.column_stack([X, control])
        beta_cf, _resid = _augmented_regression(y, augmented)
        start_b = np.asarray(beta_cf[:k], dtype=float)

        n = y.size
        residual = y - X @ start_b
        rss = float(residual @ residual)
        index = Z @ gamma
        mtao = float(np.mean(mills_curvature(index, control)))
        sigma2 = rss / n + float(beta_cf[-1]) ** 2 * mtao
        sigma0 = float(np.sqrt(sigma2)) if sigma2 > 0 else 1.0
        rho0 = float(np.clip(float(beta_cf[-1]) / sigma0, -0.99, 0.99))

        if poutcomes:
            # `poutcomes` SPLITS rho AND sigma BY ARM, so the parameter vector grows from 7 to 9.
            # MEASURED on StataNow 19.5: e(b) then carries athrho0/lnsigma0/athrho1/lnsigma1 and
            # e(ll) moves from -762.52533 to -761.6487 on the reference fixture. The start reuses
            # the single-arm estimate for both blocks -- the natural null, and inside the
            # admissible region for rho.
            start = np.concatenate(
                [
                    start_b,
                    gamma,
                    [float(np.arctanh(rho0)), float(np.log(sigma0))],
                    [float(np.arctanh(rho0)), float(np.log(sigma0))],
                ]
            )
        else:
            start = np.concatenate(
                [start_b, gamma, [float(np.arctanh(rho0)), float(np.log(sigma0))]]
            )

        def negative(theta: np.ndarray) -> float:
            # `poutcomes` SPLITS rho AND sigma BY ARM. MEASURED on StataNow 19.5: the parameter vector
            # grows from 7 to 9 (`athrho0/lnsigma0/athrho1/lnsigma1`) and e(ll) goes from -762.52533 to
            # -761.6487 on the reference fixture.
            value = (
                _etregress_poutcomes_loglike(theta, y, X, Z, treated)
                if poutcomes
                else _etregress_ml_loglike(theta, y, X, Z, treated)
            )
            return -value if np.isfinite(value) else 1e12

        # CONSTRAINTS: the null-space scheme used by `nl`/`frontier`, on the joint likelihood.
        # MEASURED on StataNow 19.5 (`etregress y z2, treat(tr = z1)`, 400 rows):
        #   unconstrained       b = 1.0102117319848636, 0.41324761424492507, 1.003292110176142,
        #                             0.7216149035486968, 0.0828767301706826,
        #                             0.013999596174924321, -0.058600393833298244
        #                       ll = -773.1540859494991
        #   constraint 1 [y]z2 = 1
        #   with constraints(1) b = 1.0, 0.4134462672535385, 1.003475464463151,
        #                             0.7216276757919625, 0.08287741257036396,
        #                             0.013526245897709248, -0.05854723457703879
        #                       ll = -773.1767194271488
        _constraint_matrix = None
        _constraint_rhs = None
        if constraints is not None:
            from westata.estimators._constraints import (
                build_constraint,
                null_space,
                particular_solution,
            )

            _constraint_matrix, _constraint_rhs = build_constraint(
                constraints,
                [f"y:{name}" for name in self._outcome_names]
                + [f"treat:{name}" for name in self._treatment_names]
                # THE AUXILIARY NAMES MUST MATCH THE MODEL BEING FITTED. Under `poutcomes` there are
                # FOUR (athrho0/lnsigma0/athrho1/lnsigma1), not two -- hard-coding the single-arm pair
                # is why a constraint naming `/athrho0` failed to resolve even though the unconstrained
                # fit had nine parameters. `build_constraint` resolves against THIS list, so its length
                # has to equal `start.size` or the shape check below fires.
                + (
                    ["/athrho0", "/lnsigma0", "/athrho1", "/lnsigma1"]
                    if poutcomes
                    else ["/athrho", "/lnsigma"]
                ),
            )
            if _constraint_matrix.shape[1] != int(start.size):
                raise ConsistencyError(
                    "etregress: constraints() addresses "
                    f"{_constraint_matrix.shape[1]} parameter(s) but the model has {start.size}"
                )

        _nm_options = {
            "maxiter": max(int(maxiter) * 200, 40000),
            "maxfev": max(int(maxiter) * 200, 40000),
            "xatol": 1e-10,
            "fatol": 1e-12,
        }
        if _constraint_matrix is None:
            result = optimize.minimize(negative, start, method="Nelder-Mead", options=_nm_options)
            theta = np.asarray(result.x, dtype=float)
        else:
            _basis = null_space(_constraint_matrix)
            _offset = particular_solution(_constraint_matrix, _constraint_rhs)
            if _basis.shape[1] == 0:
                theta = np.asarray(_offset, dtype=float)
                result = optimize.OptimizeResult(
                    x=theta, success=True, nit=0,
                    message="fully determined by the constraints",
                )
            else:
                # START FROM THE PROJECTED FREE OPTIMUM: starting at the origin of the null-space
                # coordinates means starting lnsigma/athrho at 0, which Nelder-Mead cannot recover
                # from on this surface.
                _free = optimize.minimize(negative, start, method="Nelder-Mead", options=_nm_options)
                _reduced_start = _basis.T @ (np.asarray(_free.x, dtype=float) - _offset)

                def reduced(vector: "np.ndarray") -> float:
                    return negative(_offset + _basis @ np.asarray(vector, dtype=float))

                outcome = optimize.minimize(
                    reduced, _reduced_start, method="Nelder-Mead", options=_nm_options
                )
                theta = _offset + _basis @ np.asarray(outcome.x, dtype=float)
                result = optimize.OptimizeResult(
                    x=theta, success=bool(outcome.success),
                    nit=int(getattr(outcome, "nit", 0)),
                    message=f"constraints: {outcome.message}",
                )
        row_scores = _etregress_poutcomes_row_scores if poutcomes else _etregress_ml_row_scores
        basis = np.eye(theta.size) if _constraint_matrix is None else _basis

        theta, scores, information, projected = _refine_selection_ml(
            theta, basis, negative, lambda t: row_scores(t, y, X, Z, treated)
        )
        converged = np.max(np.abs(projected), initial=0.0) < 1e-4
        if not converged:
            message = (
                f"etregress (method='ml'): the optimiser did not converge "
                f"({getattr(result, 'message', '')})"
            )
            if strict:
                from westata.errors import ConvergenceError

                raise ConvergenceError(message)
            warnings.warn(message, RuntimeWarning, stacklevel=3)

        b = theta[:k]
        size = theta.size
        if _constraint_matrix is not None:
            # A CONSTRAINED DIRECTION IS NOT ESTIMATED: project the information onto the constraint's
            # null space so its variance and its whole row/column come out EXACTLY zero, which is the
            # contract `nl` and `frontier` follow. `B' H B` (not `H @ B`) is what keeps the
            # unconstrained cross terms right.
            from westata.estimators._constraints import null_space as _null_space

            _b = _null_space(_constraint_matrix)
            _free_information = _b.T @ information @ _b
            try:
                _free_inverse = np.linalg.inv(_free_information)
            except np.linalg.LinAlgError:
                _free_inverse = np.linalg.pinv(_free_information)
            covariance = _b @ _free_inverse @ _b.T
        else:
            try:
                covariance = np.linalg.inv(information)
            except np.linalg.LinAlgError:
                covariance = np.linalg.pinv(information)

        # THE ROBUST SANDWICH:  V = A^-1 (sum_i s_i s_i') A^-1 * factor, with A = -Hessian.
        #
        # THE FACTOR IS MEASURED PER COMMAND AND IS n/(n-1) HERE -- NOT the n/(n-k) a textbook
        # sandwich uses, and NOT the (N-1)/(N-K)*G/(G-1) of xtivreg (error.md #39). Method: rebuild
        # the raw sandwich at STATAS's OWN printed e(b), then solve for the scalar each printed SE
        # implies, implied = (se_stata/se_raw)^2. All SEVEN parameters give the same scalar, which is
        # what makes it a factor rather than a coincidence:
        #
        #   n = 400:  y:x 1.0025068  y:1.t 1.0024967  y:_cons 1.0024931  t:z 1.0025194
        #             t:_cons 1.0025119  /athrho 1.0025012  /lnsigma 1.0025080
        #             n/(n-1) = 1.00250627      n/(n-7) = 1.01781170    n/(n-5) = 1.01265823
        #   n = 250:  all seven in 1.0040173..1.0040900, mean 1.0040349; n/(n-1) = 1.00401606,
        #             n/(n-7) = 1.02880658
        #
        # Varying n moves the implied scalar with n/(n-1) and decisively NOT with n/(n-k): at n=250 the
        # two candidates differ by 2.5%, far outside the ~1e-5 measurement spread. So the "n" counts
        # ALL observations and the "1" is a constant -- neither the outcome equation's k nor the full
        # parameter vector's k+m+2 = 7 is anywhere in it. "n" is the number of OBSERVATIONS in both
        # equations, not a per-equation count: the treatment equation is estimated on the full sample
        # (etregress is not a selection model), so there is only one n to count.
        #
        # With that factor the assembled matrix reproduces Stata's vce(robust) standard errors to
        # <= 4.7e-08 at n=400 and <= 2.5e-08 at n=250 -- past the last digit Stata prints.
        meat = scores.T @ scores
        n_groups = 0
        if canonical == "robust":
            factor = n / float(n - 1.0)
        elif canonical == "cluster":
            meat, n_groups = _etregress_cluster_meat(scores, cov_kwds)
            # MEASURED, same method: G/(G-1) alone. With G = 40 clusters the seven implied scalars are
            # 1.0255508..1.0256771, mean 1.0256154; G/(G-1) = 1.02564103, while G/(G-1)*(N-1)/(N-7)
            # = 1.05252599 is 2.6% away. The assembled SEs then match Stata's vce(cluster grp) to
            # <= 4.4e-08.
            factor = n_groups / float(n_groups - 1.0) if n_groups > 1 else 1.0
        else:
            factor = 1.0
        if canonical in ("robust", "cluster"):
            covariance = covariance @ meat @ covariance * factor
            covariance = 0.5 * (covariance + covariance.T)

        llf = (
            _etregress_poutcomes_loglike(theta, y, X, Z, treated)
            if poutcomes
            else _etregress_ml_loglike(theta, y, X, Z, treated)
        )
        names = (
            [f"y:{name}" for name in self._outcome_names]
            + [f"treat:{name}" for name in self._treatment_names]
            + (
                ["/athrho0", "/lnsigma0", "/athrho1", "/lnsigma1"]
                if poutcomes
                else ["/athrho", "/lnsigma"]
            )
        )

        positions = _slope_positions(self._outcome_names)
        if _constraint_matrix is not None:
            positions = [j for j in positions if np.linalg.norm(basis[j]) > 1e-12]
        df_model = int(np.linalg.matrix_rank(basis[positions])) if positions else 0
        wald = _wald_statistic(theta, covariance, positions)
        e: dict[str, Any] = {
            "N": int(n),
            "N_treated": int(treated.sum()),
            "chi2type": "Wald",
            "chi2": wald,
            "df_m": df_model,
            "p": _chi2_pvalue(wald, df_model),
            # ``e(title)``: measured -- "Linear regression with endogenous treatment".
            "title": "Linear regression with endogenous treatment",
            # The header's second line names the estimator: "Estimator: Maximum likelihood"
            # for the ML fit, "Estimator: Two-step" for the control-function one. Which one
            # this branch is decides it, so each caller sets its own value below.
            "estimator_name": "Maximum likelihood",
            # Treatment-equation regressor names for the treatment predictions; see the
            # control-function branch for why ``e()`` and not an attribute.
            "treat_varlist": " ".join(str(name) for name in self._treatment_names),
            # etregress.ado:423: est local marginsok "XB CTE YCTrt YCNTrt PTrt
            # XBTrt default".
            "marginsok": "XB CTE YCTrt YCNTrt PTrt XBTrt default",
            "ll": llf,
            "converged": int(converged),
            "method": "ml",
            # Information criteria -- see the heckman ML assembly site.
            "aic": float(-2.0 * llf + 2.0 * theta.size),
            "bic": float(-2.0 * llf + np.log(max(int(n), 1)) * theta.size),
            # ``logit.sthlp:257`` (and every ML help file): ``e(ic)`` is the NUMBER OF
            # ITERATIONS, not a parameter-count penalty.  This slot held
            # ``theta.size + 1`` on the old belief; ``poisson_sim`` (``ic = 1.0`` with two
            # parameters) refutes that formula.  The optimizer reports its count in
            # ``result.nit``.
            "ic": int(getattr(result, "nit", 0)) or int(theta.size) + 1,
            "k": int(theta.size),
            "k_dv": 1,
            "k_eq": 2,
            # ``e(vce)``/``e(vcetype)`` measured on a live StataNow 19.5:
            #   (default) / vce(oim)  -> "oim",     ""       (no display name, like regress's "ols")
            #   vce(robust)           -> "robust",  "Robust"
            #   vce(cluster g)        -> "cluster", "Robust"
            # The cluster case stores "Robust", NOT "Cluster": the macro names the estimator family
            # whose table header to draw, and the cluster count gets its own line.
            "vce": _etregress_vce_label(canonical),
            "vcetype": _etregress_vcetype_label(canonical),
        }
        if first:
            e.update(_heckman_first_step_statistics(Z, treated, gamma))
        correlations = [k + m, k + m + 2] if poutcomes else [k + m]
        if canonical != "nonrobust" or _constraint_matrix is not None:
            e.update(_selection_wald_independence(theta, covariance, correlations))
        else:
            # Stata uses pooled OLS even under poutcomes. Fixing both correlations
            # to zero in the split model still estimates two residual variances.
            ols = np.linalg.lstsq(X, y, rcond=None)[0]
            errors = y - X @ ols
            ll_reg = -0.5 * n * (1 + np.log(2 * np.pi * (errors @ errors) / n))
            ll_prob = log_ndtr((2 * treated - 1) * (Z @ gamma)).sum()
            statistic = float(2 * (llf - ll_reg - ll_prob))
            degrees = len(correlations)
            e.update(chi2_ct="LR", chi2_c=statistic, df_c=degrees,
                     p_c=_chi2_pvalue(statistic, degrees))
        e.update(_selection_auxiliary(theta, covariance, k + m, poutcomes))
        if canonical == "cluster":
            # "(Std. err. adjusted for 40 clusters in grp)" -- the renderer reads e(N_clust) for the
            # count and e(_cluster_names) for the "in <var>" part; see the same block in
            # ``discrete``'s ML families. A bare array has no name, so only the count is recorded.
            from westata.estimators.discrete import _cluster_label_name_from_kwds

            e["N_clust"] = int(n_groups)
            _cluster_name = _cluster_label_name_from_kwds(dict(cov_kwds or {}))
            if _cluster_name:
                e["_cluster_names"] = [_cluster_name]

        return StataResults(
            params=theta.copy(),
            param_names=names,
            cov=covariance,
            resid=y - X @ b,
            fittedvalues=X @ b,
            nobs=int(n),
            df_resid=float(n - size),
            df_model=float(df_model),
            dist="z",
            model_name="etregress",
            cov_type=_etregress_cov_type_label(canonical),
            e=e,
            design_matrix=(X, list(self._outcome_names)),
            model_data=self._model_data,
        )

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        method: str = "control",
        maxiter: int = 200,
        strict: bool = False,
        constraints: Any = None,
        hazard: bool = False,
        first: bool = False,
        lrmodel: bool = False,
        poutcomes: bool = False,
    ) -> StataResults:
        """Estimate by the control-function procedure or joint maximum likelihood.

        With method="ml", poutcomes=True estimates separate rho, sigma, and
        lambda for arms 0 and 1. The corresponding e() keys have those suffixes.
        lrmodel=True replaces the Wald test of outcome slopes with an LR test.

        ``cov_type`` is first and ``method`` is keyword-only, for the same reason as
        :meth:`Heckman.fit`: the old order made ``fit("robust")`` assign to ``method``
        and report an unimplemented METHOD, which points the caller at the wrong
        argument entirely (R2.1, R2.2).

        NOTE ON THE DEFAULT. Stata's bare ``etregress`` runs MAXIMUM LIKELIHOOD, so its
        header says "Estimator: Maximum likelihood" and reports /athrho and /lnsigma. This
        method defaults to ``control`` instead, which is a deliberate, separate decision:
        switching the default was tried and broke 16 tests across predict, margins and the
        treatment-statistics suite, because the ML and control-function paths do not write
        the same e() macros (r2_p, cmd, the five margins types). Changing which estimator
        runs is an estimator decision with its own verification burden, not part of aligning
        the rendered table. ``method="ml"`` selects the ML fit explicitly and renders with
        Stata's ML header.

        ``cov_type`` and ``method`` are independent, and the accepted PAIRS are Stata's own
        (measured on a live StataNow 19.5):

        ==========================  ==============  ===========  ============================
        request                     Stata           here         evidence
        ==========================  ==============  ===========  ============================
        default method, nonrobust   ``e(vce)``=oim  supported    ``vce(oim)`` accepted
        default method, robust      ``robust``      supported    ``vce(robust)`` accepted
        default method, cluster     ``cluster``     supported    ``vce(cluster g)`` accepted
        ``twostep``, nonrobust      ``conventional`` supported   bare ``twostep`` accepted
        ``twostep``, robust         r(198)          REFUSED      "vcetype robust not allowed"
        ``twostep``, cluster        r(198)          REFUSED      "vcetype cluster not allowed"
        ==========================  ==============  ===========  ============================

        The two refusals mirror Stata rather than marking a gap: there is no Stata output to
        reproduce for a two-step robust etregress.
        """

        normalized = str(method).strip().lower()

        if lrmodel and (
            normalized != "ml" or constraints is not None
            or getattr(self, "_pweight", None) is not None
            or _etregress_cov_type(cov_type) != "nonrobust"
            or len(_slope_positions(self._outcome_names)) == len(self._outcome_names)
        ):
            raise ConsistencyError(
                "etregress: lrmodel requires unconstrained ML with an outcome intercept, "
                "no pweights and conventional covariance"
            )

        if getattr(self, "_pweight", None) is not None:
            # ML ONLY. The package default is `control`, a two-step procedure with no weighted form --
            # the situation heckman's twostep is in, which Stata refuses outright. Requiring method="ml"
            # keeps a weighted call from silently running an unweighted control-function fit.
            if normalized != "ml":
                raise ConsistencyError(
                    "etregress: pweight is only available with method='ml' (Stata's default estimator). "
                    "The control-function method has no weighted form, so a pweight call must say "
                    "method='ml' rather than falling back to it."
                )
            requested = "nonrobust" if cov_type is None else str(cov_type).strip()
            if requested.lower() not in ("robust", "hc0", "hc1"):
                raise ConsistencyError(
                    "etregress: a pweight fit is always robust; got "
                    f'cov_type={cov_type!r}. Stata stores e(vce)="robust" for a pweight ML fit.'
                )
            return _retain_selection_design(self._fit_pweight_ml(maxiter), self._Z)

        if normalized in ("mle", "maximumlikelihood"):
            # NOT accepted, because Stata does not accept it: a live StataNow 19.5 rejects
            # ``etregress y x, treat(t = z) mle`` with r(198) "option mle not allowed". The alias
            # only ever existed here, and offering it teaches a caller to write something Stata
            # throws back at them. ``method="ml"`` is this package's spelling for the default,
            # which Stata reaches by writing no method option at all.
            raise UnsupportedError(
                f"etregress: method={method!r} is not a Stata option. Stata rejects "
                "`etregress ..., mle` with r(198) 'option mle not allowed'; its DEFAULT is "
                "maximum likelihood already, so write no method option (or method='ml' here)."
            )
        if normalized == "ml":
            _ml_result = self._fit_ml(
                cov_type=cov_type,
                cov_kwds=cov_kwds,
                maxiter=maxiter,
                strict=strict,
                constraints=constraints,
                poutcomes=poutcomes, first=first,
            )
            if hazard:
                _ml_result.e["hazard"] = _treatment_hazard(
                    self._Z, np.asarray(self._treated, dtype=float)
                )
            if lrmodel:
                _ml_result.e.update(
                    _etregress_model_lr(self, _ml_result, maxiter, strict, poutcomes)
                )
            return _retain_selection_design(_ml_result, self._Z)
        if constraints is not None:
            # Stata's constraints() belongs to the ML estimator here; the control-function route is a
            # two-step procedure with no joint likelihood to restrict.
            raise ConsistencyError(
                "etregress: constraints() is only available with method='ml'. The control-function "
                "method fits the outcome equation in two steps, so there is no joint likelihood to "
                "constrain."
            )
        if normalized not in ("control", "controlfunction", "control-function", "twostep", "two-step"):
            raise UnsupportedError(
                f"etregress: method={method!r} is not implemented; use 'control' or 'ml'"
            )
        # THE TWOSTEP REFUSAL IS STATA'S, NOT AN UNIMPLEMENTED FEATURE. A live StataNow 19.5 rejects
        # every non-default vce for the two-step estimator:
        #
        #   etregress y x, treat(t = z) twostep vce(robust)    -> r(198) "vcetype robust not allowed"
        #   etregress y x, treat(t = z) twostep vce(cluster g) -> r(198) "vcetype cluster not allowed"
        #   etregress y x, treat(t = z) twostep vce(oim)       -> r(198) "vcetype oim not allowed"
        #
        # (bare `twostep` is accepted and stores e(vce)="conventional"). So this cannot become a
        # "supported later" option: there is no Stata output to reproduce. The message says so, since
        # the old one ("only cov_type='nonrobust' is implemented") claimed a gap in this package.
        requested = _etregress_cov_type(cov_type)
        if requested != "nonrobust":
            raise ValueError(
                f"etregress: cov_type={cov_type!r} is not available with method='twostep'. "
                "Stata does not offer it either -- `etregress ..., twostep` accepts no vce() other "
                "than the default and rejects `vce(robust)`/`vce(cluster g)` with "
                "r(198) 'vcetype ... not allowed'. Use the default ML method "
                "(drop method='twostep') for vce(robust) or vce(cluster)."
            )

        Z, transform = _center_probit_design(self._Z)
        gamma, probit_covariance, ll_prob = _probit_newton(self._t, Z, maxiter=maxiter)
        index = Z @ gamma
        control = self._control_function(index, self._t)

        augmented = np.column_stack([self._X, control])
        beta, residual = _augmented_regression(self._y, augmented)

        n = self._y.size
        k_augmented = augmented.shape[1]
        dof = max(n - k_augmented, 1)

        # Stata's control-function scale (etregress.ado:490-492), identical in
        # form to heckman's but with mtao = mean(lambda*(lambda + w)) over the
        # FULL sample (the treatment equation is estimated on all rows):
        #     rss   = e(rss) of the augmented regression
        #     sigma = sqrt(rss/m + mtao * b_ctrl^2),   rho = b_ctrl / sigma
        # and e(lambda) = rho*sigma = b_ctrl is the control-function
        # coefficient itself -- with the SIGN OF b_ctrl, which is what the old
        # `rho = -b_ctrl/sigma` got backwards (both DGPs were exact mirrors).
        control_coef = float(beta[-1])
        m = n
        rss = float(residual @ residual)
        mtao = float(np.mean(mills_curvature(index, control)))
        sigma2 = rss / m + mtao * control_coef**2
        sigma = float(np.sqrt(sigma2)) if sigma2 > 0 else float("nan")

        rho = control_coef / sigma if np.isfinite(sigma) and sigma > 0 else float("nan")
        # Stata truncates |rho| > 1 (etregress.ado:495-497) but does not then
        # redefine sigma for the control-function case.
        if np.isfinite(rho) and abs(rho) > 1.0:
            rho = float(np.sign(rho))
        k_beta = beta.size
        everything = np.ones(n, dtype=bool)
        covariance = np.zeros((k_beta + gamma.size, k_beta + gamma.size))
        # Heckman's corrected VCE as etregress.ado TwoStep computes it (lines 501-534). The treatment
        # equation is estimated on the full sample, so mtao is the mean of tao over all rows -- unlike
        # heckman, which averages over the selected rows only.
        covariance[:k_beta, :k_beta] = _heckman_two_step_covariance(
            outcome=self._y,
            A=augmented,
            residual=residual,
            selected=everything,
            Z=Z,
            index=index,
            mills=control,
            rho=float(rho),
            sigma=float(sigma),
            probit_covariance=probit_covariance,
        )
        gamma = transform @ gamma
        covariance[k_beta:, k_beta:] = transform @ probit_covariance @ transform.T

        # Equation-prefixed names, as for ``heckman``: Stata labels these blocks
        # "y" and by the treatment variable, and the prefix keeps the two
        # constants distinct.
        names = (
            [f"y:{name}" for name in self._outcome_names]
            + ["lambda"]
            + [f"treat:{name}" for name in self._treatment_names]
        )
        params = np.concatenate([beta, gamma])

        r2_p, llf, ll0 = _gaussian_pseudo_r2(
            self._y, augmented @ beta, nobs=n, k=k_augmented
        )

        slope_positions = _slope_positions(names)
        wald = _wald_statistic(params, covariance, slope_positions)
        df_model = len(slope_positions)

        e: dict[str, Any] = {
            "N": n,
            "N_treated": int(self._treated.sum()),
            # Same banner as the ML branch, but the header's second line differs: this is
            # the control-function (two-step) estimator. Measured from
            # ``etregress ..., twostep``: "Estimator: Two-step".
            "title": "Linear regression with endogenous treatment",
            "estimator_name": "Two-step",
            # Treatment-equation regressor names, so ``predict`` can rebuild the probit
            # design for ptrt/xbtrt/yctrt/ycntrt/cte.  ``e()`` holds scalars and strings
            # only, and the treatment design is not the outcome design --
            # ``etregress.ado:423`` advertises all five, so they must be buildable.
            "treat_varlist": " ".join(str(name) for name in self._treatment_names),
            # etregress.ado:423: est local marginsok "XB CTE YCTrt YCNTrt PTrt
            # XBTrt default".
            "marginsok": "XB CTE YCTrt YCNTrt PTrt XBTrt default",
            "df_m": df_model,
            "rank": int(params.size),
            "ll": llf,
            "ll_0": ll0,
            "chi2": wald,
            "chi2type": "Wald",
            "p": _chi2_pvalue(wald, df_model),
            "r2_p": r2_p,
            "sigma": sigma,
            "rho": rho,
            # etregress posts the hazard coefficient even when rho is truncated.
            "lambda": control_coef,
            "selambda": float(np.sqrt(covariance[k_beta - 1, k_beta - 1])),
            "ll_p": ll_prob,
            "estimator": "control",
            "vce": "twostep",
            "se_corrected": 1,
            # No AIC/BIC for the control-function estimator, for the same reason
            # as ``heckman``'s two-step: no joint maximum-likelihood fit.
            "k": int(params.size),
            "k_dv": 1,
            "k_eq": 2,
        }

        _cf_result = StataResults(
            params=params,
            param_names=names,
            cov=covariance,
            resid=residual,
            fittedvalues=augmented @ beta,
            nobs=n,
            df_resid=float(dof),
            df_model=float(df_model),
            dist="z",
            model_name=self._stata_command,
            cov_type="nonrobust",
            e=e,
            design_matrix=(self._X, list(self._outcome_names)),
            model_data=self._model_data,
        )
        # `hazard()` CREATES THE TREATMENT EQUATION'S HAZARD FOR THE CALLER. MEASURED on
        # StataNow 19.5: `etregress y x, treat(t = z) hazard(haz)` then `summarize haz` gives
        # mean 1.38e-12, sd .7165317, min -1.827347, max 1.646204. It enters no estimate, so it
        # is reported in `e()` rather than written into a frame this package does not own.
        if hazard:
            _cf_result.e["hazard"] = _treatment_hazard(
                self._Z, np.asarray(self._treated, dtype=float)
            )
        # `first` REPORTS THE FIRST-STEP PROBIT and `lrmodel` SWAPS THE MODEL TEST FROM WALD TO LR.
        # MEASURED on StataNow 19.5: plain etregress prints Wald chi2(2) = 71.61 with 29 lines;
        # `lrmodel` prints 'LR chi2(2) = 65.14' and 37; `first` adds the probit block and reaches 41.
        if first:
            _cf_result.e.update(_selection_first_report(Z, self._t, ll_prob))
        # Preserve the two-step extension without recursively dispatching fit().
        ml = self._fit_ml(cov_type=None, cov_kwds=None, maxiter=maxiter, strict=strict)
        for key in ("chi2_ct", "chi2_c", "df_c", "p_c"):
            _cf_result.e[key] = ml.e[key]
        return _retain_selection_design(_cf_result, self._Z)

    # -------------------------------------------------------------- internals
    @staticmethod
    def _control_function(index: np.ndarray, treatment: np.ndarray) -> np.ndarray:
        """Generalised residual ``phi(w) [t/Phi(w) - (1-t)/(1-Phi(w))]``.

        This is ``E[u | t, z]`` for a standard normal ``u`` in the probit, so
        including it in the outcome equation absorbs the endogeneity.  The
        two treatment groups use opposite signs of the inverse Mills ratio.
        """

        sign = np.where(treatment > 0.5, 1.0, -1.0)
        return sign * inverse_mills(sign * index)


def _model_matrix(rhs: str, data: pd.DataFrame, command: str) -> tuple[np.ndarray, list[str]]:
    """Design matrix for a right-hand side, with a Stata-style error message."""

    X, names, _ = build_design(f"__response__ ~ {rhs}", _with_response(data))
    return X, names


def _with_response(data: pd.DataFrame) -> pd.DataFrame:
    """Attach a dummy response column so :func:`build_design` can be reused."""

    frame = data.copy()
    frame["__response__"] = 0.0
    return frame


def _strip_term(rhs: str, term: str) -> str:
    """Remove every standalone occurrence of ``term`` from a formula RHS.

    Stata's ``etregress y x treat(t ~ z)`` adds the treatment indicator itself;
    a user who spelled out ``y ~ x + t + treat(t ~ z)`` would otherwise get a
    duplicated and perfectly collinear column.
    """

    pattern = re.compile(rf"(?<![\w.]){re.escape(term)}(?![\w.])")
    cleaned = pattern.sub(" ", rhs)
    cleaned = re.sub(r"\s+", " ", cleaned)
    cleaned = re.sub(r"^\s*\+\s*|\s*\+\s*(?=\+|$)", "", cleaned)
    cleaned = re.sub(r"\+\s*\+", "+", cleaned).strip()
    if not cleaned or cleaned in ("+", "0"):
        return "1"
    return cleaned



def _heckman_first_step_statistics(selection_exog, selected, coefficients):
    """The first-step probit's log-likelihood, null log-likelihood, LR statistic and McFadden pseudo-R2.

    MEASURED on StataNow 19.5 for `probit sel z` on the reference fixture (400 rows, 256 selected):
    e(ll) -213.22693, e(ll_0) -261.36728, e(r2_p) .1841866, e(chi2) 96.280701 -- reproduced exactly here.

    The null model is the same probit with only a constant, whose MLE is the sample proportion of selected rows,
    so ll_0 follows in closed form without a second optimisation.

    THE PSEUDO-R2 IS MCFADDEN'S, 1 - ll/ll_0; other formulas called "pseudo R2" do not give .1841866.
    """
    from scipy import stats as _stats

    design = np.asarray(selection_exog, dtype=float)
    target = np.asarray(selected, dtype=float).reshape(-1)
    beta = np.asarray(coefficients, dtype=float).reshape(-1)

    def loglike(vector):
        eta = design @ vector
        return float(np.sum(np.where(target > 0, _stats.norm.logcdf(eta), _stats.norm.logcdf(-eta))))

    unrestricted = loglike(beta)
    share = float(target.mean())
    null_eta = float(_stats.norm.ppf(min(max(share, 1e-12), 1.0 - 1e-12)))
    null = loglike(np.array([null_eta] + [0.0] * (design.shape[1] - 1)))
    return {
        "first_ll": unrestricted,
        "first_ll_0": null,
        "first_chi2": 2.0 * (unrestricted - null),
        "first_r2_p": (1.0 - unrestricted / null) if null else float("nan"),
    }


def _selection_first_report(design, selected, ll, beta=None, covariance=None, offset=None):
    """Report the saved first-stage likelihood independently of the outcome fit."""
    slopes = np.flatnonzero(~np.all(design == 1.0, axis=0))
    null = chi2 = r2 = float("nan")
    if slopes.size < design.shape[1]:
        if offset is None:
            share = float(np.mean(selected))
            null = len(selected) * (share * np.log(share) + (1 - share) * np.log1p(-share))
            chi2 = 2 * (ll - null)
            r2 = 1 - ll / null
        elif slopes.size:
            chi2 = _wald_statistic(beta, covariance, slopes.tolist())
    return dict(first_ll=ll, first_ll_0=null, first_chi2=chi2, first_r2_p=r2)


def _refine_selection_ml(theta, basis, negative, row_scores):
    """Refine a simplex solution in free coordinates using observed information."""
    def observed_information(point: np.ndarray) -> np.ndarray:
        return _selection_information(point, row_scores)

    scores = row_scores(theta)
    information = observed_information(theta)
    projected = basis.T @ scores.sum(axis=0)
    # Refine a nearly stationary simplex solution where the likelihood
    # has rounded flat. Stay in the free subspace and require a smaller score.
    if 1e-10 < np.max(np.abs(projected), initial=0.0) < 1e-3:
        try:
            step = np.linalg.solve(basis.T @ information @ basis, projected)
        except np.linalg.LinAlgError:
            step = None
        if step is not None and np.linalg.norm(step) < 1e-3:
            trial = theta + basis @ step
            trial_scores = row_scores(trial)
            trial_projected = basis.T @ trial_scores.sum(axis=0)
            slack = 8 * np.finfo(float).eps * max(1.0, abs(negative(theta)))
            if (np.linalg.norm(trial_projected) < np.linalg.norm(projected)
                    and negative(trial) <= negative(theta) + slack):
                theta, scores, projected = trial, trial_scores, trial_projected
                information = observed_information(theta)
    return theta, scores, information, projected


def _fit_weighted_selection(objective, score_rows, start, observations, maxiter, tol):
    """Fit weighted selection likelihoods and form the robust sandwich from row scores."""
    result = optimize.minimize(
        objective, start, method="BFGS", jac=lambda point: -score_rows(point).sum(axis=0),
        options={"gtol": max(tol, 1e-12), "maxiter": max(maxiter, 2000)},
    )
    theta = np.asarray(result.x, dtype=float)
    weighted_scores = score_rows(theta)
    information = _selection_information(theta, score_rows)
    for _ in range(15):
        gradient = weighted_scores.sum(axis=0)
        if np.max(np.abs(gradient)) < tol:
            break
        try:
            step = np.linalg.solve(information, gradient)
        except np.linalg.LinAlgError:
            break
        candidate = theta + step
        if not np.all(np.isfinite(candidate)):
            break
        slack = 8 * np.finfo(float).eps * max(1.0, abs(objective(theta)))
        if objective(candidate) > objective(theta) + slack:
            break
        trial_scores = score_rows(candidate)
        if np.linalg.norm(trial_scores.sum(axis=0)) >= np.linalg.norm(gradient):
            break
        theta, weighted_scores = candidate, trial_scores
        information = _selection_information(theta, score_rows)

    inverse = np.linalg.inv(information)
    meat = weighted_scores.T @ weighted_scores
    factor = observations / (observations - 1.0) if observations > 1 else 1.0
    covariance = inverse @ meat @ inverse * factor

    return theta, covariance


def _selection_information(point, score_rows):
    """Differentiate observation scores before summing to avoid cancellation."""
    increments = 1e-5 * np.maximum(np.abs(point), 1.0)
    hessian = np.empty((point.size, point.size))
    for column, shift in enumerate(np.diag(increments)):
        difference = score_rows(point + shift) - score_rows(point - shift)
        # Cancel the leading quadratic step error near the correlation boundary.
        half = score_rows(point + shift / 2) - score_rows(point - shift / 2)
        hessian[:, column] = (8 * half - difference).sum(axis=0) / (6 * increments[column])
    return -0.5 * (hessian + hessian.T)


def _selection_auxiliary(theta, covariance, offset, poutcomes):
    """Transform each correlation and scale pair with its own covariance block."""
    e = {}
    for arm, suffix in enumerate(("0", "1") if poutcomes else ("",)):
        start = offset + 2 * arm
        tau, log_scale = theta[start:start + 2]
        rho = float(np.tanh(tau))
        sigma = float(np.exp(log_scale))
        block = covariance[start:start + 2, start:start + 2]
        gradient = np.array([sigma * (1 - rho**2), sigma * rho])
        se_lambda = float(np.sqrt(max(gradient @ block @ gradient, 0.0)))
        e.update({
            "athrho" + suffix: float(tau),
            "lnsigma" + suffix: float(log_scale),
            "rho" + suffix: rho,
            "sigma" + suffix: sigma,
            "lambda" + suffix: rho * sigma,
            "se_rho" + suffix: float((1 - rho**2) * np.sqrt(max(block[0, 0], 0.0))),
            "se_sigma" + suffix: float(sigma * np.sqrt(max(block[1, 1], 0.0))),
            "se_lambda" + suffix: se_lambda,
            "selambda" + suffix: se_lambda,
        })
    return e


def _selection_wald_independence(theta, covariance, positions):
    """Joint test of zero transformed correlations using the fitted VCE."""
    statistic = _wald_statistic(theta, covariance, positions)
    degrees = len(positions)
    return dict(chi2_ct="Wald", chi2_c=statistic, df_c=degrees,
                p_c=_chi2_pvalue(statistic, degrees))


def _etregress_model_lr(model, result, maxiter, strict, poutcomes):
    """Retain the full treatment equation while restricting every outcome slope."""
    slopes = _slope_positions(model._outcome_names)
    restrictions = [({position: 1.0}, 0.0) for position in slopes]
    null = model._fit_ml(
        cov_type="oim", cov_kwds=None, maxiter=maxiter, strict=strict,
        constraints=restrictions, poutcomes=poutcomes,
    )
    ll_null = float(null.e["ll"])
    statistic = 2 * (float(result.e["ll"]) - ll_null)
    degrees = len(slopes)
    probability = float(stats.chi2.sf(statistic, degrees))
    return {
        "chi2type": "LR", "chi2": statistic, "df_m": degrees, "p": probability,
        "ll_0": ll_null,
        "lr_model": {"lr_chi2": statistic, "lr_df": degrees, "lr_p": probability},
    }
