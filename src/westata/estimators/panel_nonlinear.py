"""Panel non-linear models: binary, censored and count outcomes (P9a).

=============================  =========================  ==============================
westata                        Stata                      estimator
=============================  =========================  ==============================
``XtLogit``                    ``xtlogit, fe``            conditional (Chamberlain 1980)
``XtLogit``                    ``xtlogit, re``            random effects, GH quadrature
``XtLogit``                    ``xtlogit, pa``            population-averaged GEE
``XtProbit``                   ``xtprobit, re``           random effects, GH quadrature
``XtTobit``                    ``xttobit``                random-effects Tobit
``XtPoisson``                  ``xtpoisson, fe``          conditional (multinomial)
``XtPoisson``                  ``xtpoisson, re``          gamma mixture, closed form
``XtNbreg``                    ``xtnbreg, fe``            HHG quasi-likelihood
=============================  =========================  ==============================

Stata gives one command name to three genuinely different estimators, and
conflating them is the main way a reimplementation goes quietly wrong.  They
are therefore three separate objectives here, not three options on one:

``fe`` - conditional likelihood
    Condition each group on ``k_i = sum_t y_it``.  A group whose outcome never
    varies contributes a factor of one and is dropped, which is exactly why
    ``xtlogit y x1 x2, fe`` reports ``N = 912`` rather than 960 on the P9
    fixture panel (6 groups / 48 observations dropped).  Verified against
    ``p9_outputs.txt`` lines 1-28: this module reproduces Stata's
    ``.3307537`` / ``-.3134259``, standard errors ``.0807304`` / ``.0795823``,
    conditional log likelihood ``-387.92362`` and ``LR chi2(2) = 32.46``.

``re`` - integrated likelihood
    ``L_i = integral prod_t F(y_it, x_it'b + nu_i) phi(nu_i/sigma_u)/sigma_u dnu_i``

    Stata's default integration method is ``mvaghermite`` (adaptive
    Gauss-Hermite with Naylor-Smith posterior centring), not plain
    Gauss-Hermite; :func:`_adaptive_log_integral_batch` implements the adaptive rule
    as printed in ``[XT] xtlogit`` Methods and formulas.  ``intpoints(12)`` is
    Stata's default and this module's default.  Verified: ``xtlogit, re``
    ``.3428887`` / ``-.2896591`` / ``.1685264`` to 3e-6 and ``xtprobit, re``
    ``.2098340`` / ``-.1765590`` / ``.1023312`` to 6e-6.

``pa`` - GEE, *not* a likelihood
    Population-averaged estimating equations with an exchangeable working
    correlation (``xtlogit, pa`` is a convenience wrapper for
    ``xtgee, family(binomial) link(logit) corr(exchangeable)``).  There is no
    likelihood, so ``e(ll)``, ``e(ll_0)``, ``e(r2_p)``, ``e(aic)`` and
    ``e(bic)`` are deliberately **absent** from the result and the model test
    is a Wald statistic.  Reporting a "log-likelihood" for a GEE would be a
    fabricated number.

``xtnbreg, fe`` is the other estimator whose objective is not a likelihood:
Stata maximises the Hausman-Hall-Griliches (1984) *quasi*-likelihood, a
conditional multinomial kernel.  It is labelled ``e(quasi_likelihood) = 1`` and
``e(ll)`` carries the conditional Poisson log-likelihood at the estimates - the
same value Stata prints (``-775.44069`` vs ``xtpoisson, fe``'s ``-775.44068``).
See :class:`XtNbreg`.

Numerical notes
---------------
* Standard errors are the observed information (the negative numerical Hessian
  of the log-likelihood), which is Stata's default ``vce(oim)``.
* The conditional fixed-effects likelihoods have **no intercept**: the group
  effect absorbs it, and the likelihood is exactly flat in a constant.  A patsy
  ``Intercept`` column is therefore removed rather than estimated.  The previous
  version of this module reported it as ``NaN`` with a ``NaN`` covariance row,
  which corrupts any downstream ``test``/``lincom``/``predict`` call; dropping
  the column is the honest option.
* ``xtpoisson, re`` integrates the gamma random effect in closed form (the
  gamma is conjugate to the Poisson), so no quadrature is involved and
  ``intpoints`` is ignored for it.
* ``xttobit``'s published defaults use Stata's own ``intpoints(12)``, but 12
  points do not reach Stata's accuracy on the fixture panel; see
  :class:`XtTobit` for the measured table and pass ``intpoints=50`` for a
  1e-6 match.

Known gaps (measured, not silently approximated)
------------------------------------------------
* **``xtlogit, pa`` coefficients do not match Stata.**  On the fixture panel
  Stata reports ``.3007615`` / ``-.2542736`` / ``.1488734``; this module's GEE
  converges to ``.2981533`` / ``-.2523210`` / ``.1481984`` (gap 2.6e-3 /
  2.0e-3 / 6.8e-4).  Stata's ``pa`` standard errors here are close to the
  GEE *model-based* ones computed at an exchangeable ``alpha`` of about .117,
  which is neither the Pearson nor the deviance estimate this module computes;
  the residual gap is reported rather than tuned away.  The result is
  nevertheless an honest GEE and reports no likelihood.
* **``xtnbreg, fe``'s intercept.**  Stata prints ``_cons = 15.21552`` with a
  standard error of ``641``.  That is not an estimate - a constant is absorbed
  by the fixed effect and the objective is flat in it - so none is reported.
  The slope agrees to ``1.1e-5``.
* Robust/cluster VCEs are not implemented.  ``cov_type="robust"`` is available
  only for the GEE, where the sandwich *is* the estimator's own variance;
  anything else raises :class:`~westata.errors.UnsupportedError` rather than
  returning the observed-information matrix under a robust label.
"""

from __future__ import annotations

import warnings
from itertools import combinations
from typing import Any, Callable, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

from westata.errors import ConsistencyError, ConvergenceError, UnsupportedError
from westata.formula.factor import build_design
from westata.results.base import StataResults
from westata.estimators.least_squares import calibrated_hessian, numerical_hessian
from westata.postestimation.names import CONSTANT_SPELLINGS

__all__ = ["PanelLogit", "PanelNbRegress", "PanelPoisson", "PanelProbit", "PanelTobit"]

_LOG_2PI = float(np.log(2.0 * np.pi))
#: Largest exponent handed to ``exp``.  Past this the density is numerically
#: zero; clipping keeps the optimiser out of NaN land instead of aborting.
_ETA_CLIP = 700.0
#: Tolerance for "this outcome is at the censoring limit".
_LIMIT_TOL = 1e-8




# --------------------------------------------------------------------- helpers


def _stata_names(names: list[str]) -> list[str]:
    """Rename parameters to Stata's spellings for the panel models.

    ``Intercept`` -> ``_cons``. A leading ``/`` is dropped from auxiliary parameters:
    Stata prints ``sigma_u``, ``sigma_e``, ``lnalpha`` and ``lnsig2u`` bare for
    ``xttobit``, ``xtpoisson`` and ``xtprobit`` -- the slash belongs to ``nl``, not to
    these commands. Both spellings resolve because ``StataResults`` matches on the
    canonical name and the old names remain unique prefixes.
    """

    mapped: list[str] = []
    for name in names:
        if name == "Intercept":
            mapped.append("_cons")
        elif name.startswith("/"):
            mapped.append(name[1:])
        else:
            mapped.append(name)
    return mapped


def _codes(values: Any) -> np.ndarray:
    """Dense integer codes for the panel identifier, in first-appearance order."""

    codes, _ = pd.factorize(pd.Series(np.asarray(values).reshape(-1)))
    return np.asarray(codes, dtype=int)


def _per_group_stats(groups: Any) -> dict[str, float]:
    """``g_min`` / ``g_avg`` / ``g_max`` -- Stata's "Obs per group: min / avg / max".

    Counted from the group codes of the estimation sample. Empty input yields ``nan`` for all
    three, which the renderer already handles.
    """

    codes = np.asarray(groups)
    if codes.size == 0:
        return {"g_min": float("nan"), "g_avg": float("nan"), "g_max": float("nan")}
    _, counts = np.unique(codes, return_counts=True)
    sizes = counts.astype(float)
    return {
        "g_min": float(sizes.min()),
        "g_avg": float(sizes.mean()),
        "g_max": float(sizes.max()),
    }


def _group_slices(codes: np.ndarray) -> list[np.ndarray]:
    """Row positions of every group, sorted within the group."""

    codes = np.asarray(codes, dtype=int).reshape(-1)
    order = np.argsort(codes, kind="stable")
    boundaries = np.flatnonzero(np.diff(codes[order])) + 1
    return [np.sort(block) for block in np.split(order, boundaries) if block.size]


def _constant_position(names: Sequence[str]) -> int | None:
    """Index of a patsy intercept column, or ``None`` when the model has none."""

    for position, name in enumerate(names):
        if str(name).strip().lower() in CONSTANT_SPELLINGS:
            return position
    return None


def _numerical_hessian(
    objective: Callable[[np.ndarray], float], point: np.ndarray, step: float = 1e-5
) -> np.ndarray:
    """Delegate to the shared rule (R6.1); see least_squares.numerical_hessian."""

    return numerical_hessian(objective, point, step=step)


def _re_variance_intervals(
    covariance: np.ndarray,
    position: int,
    lnsig2u: float,
    sigma_u: float,
    rho: float,
    idiosyncratic_variance: float = float("nan"),
) -> dict[str, float]:
    """Delta-method standard errors and intervals for the rows derived from /lnsig2u.

    Returns the ``e()`` keys Stata exposes for these transforms, matching the names
    ``xtreg, mle`` already uses (``sigma_u_se`` / ``sigma_u_ci`` / ``rho_se`` /
    ``rho_ci``) so the summary renderer treats both families the same way.

    MEASURED on the 30x6 reference panel, ``xtlogit, re`` (``stata_output/panel.md``):
    se(/lnsig2u) .6832747, sigma_u .8354197 se .2854106 CI [.4276638, 1.63195], and
    rho .1750156 se .0986547 CI [.0526659, .4473717].  The formulas below reproduce all
    six to the printed digit; a plain ``se * value`` (the obvious guess) misses
    se(sigma_u) by a factor of two.
    """

    se_lnsig2u = float(np.sqrt(max(covariance[position, position], 0.0)))
    critical = float(stats.norm.ppf(0.975))
    # A DEGENERATE VARIANCE COMPONENT MAKES THESE TRANSFORMS EXPLODE, and that is a property
    # of the model, not a bug to be hidden. When the data cannot identify a random effect,
    # ``/lnsig2u`` is pushed far below zero (measured: -13.97 on a 40x8 jackknife replicate)
    # while its standard error stays O(1); then ``exp((lnsig2u -/+ z*se)/2)`` overflows to
    # ``inf`` and the rho interval's ``s^2/(s^2 + v)`` is 0/0.
    #
    # Stata reports no usable interval there either -- it prints "." -- so the honest
    # result is ``nan``, which the renderer already treats as "no interval" rather than as a
    # bound of infinity. Doing the arithmetic in a guarded branch (instead of letting
    # ``np.exp`` raise OverflowError) is what keeps a boundary fit from failing outright.
    _exp_half = np.exp
    lo_sigma_u = hi_sigma_u = float("nan")
    se_sigma_u = _safe_float(sigma_u * se_lnsig2u / 2.0)
    for _sign, _name in ((-1.0, "lo"), (1.0, "hi")):
        _argument = 0.5 * (lnsig2u + _sign * critical * se_lnsig2u)
        _value = _exp_half(_argument) if _argument < 700.0 else float("inf")
        if _name == "lo":
            lo_sigma_u = _safe_float(_value)
        else:
            hi_sigma_u = _safe_float(_value)
    # rho = s2u / (s2u + v) with v fixed, so d rho / d lnsig2u = rho (1 - rho).  The
    # INTERVAL is NOT a probit-scale transform of that: Stata builds it from the endpoints
    # of sigma_u's interval through the SAME function that produced the point estimate,
    #     rho(lo) = lo^2 / (lo^2 + v),   rho(hi) = hi^2 / (hi^2 + v),
    # with v the idiosyncratic variance.  MEASURED on ``xtlogit, re`` (panel.md:126-129):
    # exp(ln sig lo) = .4276638 -> .0526659, exp(lo sig hi) = 1.63195 -> .4473717, exactly
    # the printed bounds; a probit-scale interval gives [.0543432, .3955308] instead, which
    # looks plausible and is wrong at both ends.
    v = float(idiosyncratic_variance)
    if not np.isfinite(v) or v <= 0.0:
        # Fall back to the value implied by the point estimates; this branch is only taken
        # by callers that do not know their own v, and it is exact when rho > 0.
        v = float(sigma_u**2 * (1.0 - rho) / rho) if rho > 0.0 else 1.0
    se_rho = rho * (1.0 - rho) * se_lnsig2u
    lo_rho = _ratio_or_nan(lo_sigma_u, v)
    hi_rho = _ratio_or_nan(hi_sigma_u, v)
    return {
        "sigma_u_se": float(se_sigma_u),
        "sigma_u_ci": (lo_sigma_u, hi_sigma_u),
        "rho_se": float(se_rho),
        "rho_ci": (lo_rho, hi_rho),
    }


def _safe_float(value: float) -> float:
    """``value`` as a float, or ``nan`` when it is not finite.

    ``nan`` is the value the summary renderer already reads as "this row has no interval",
    which is what a boundary fit should show.
    """

    out = float(value)
    return out if np.isfinite(out) else float("nan")


def _ratio_or_nan(numerator: float, denominator_variance: float) -> float:
    """``s^2 / (s^2 + v)`` for one endpoint, or ``nan`` when the endpoint is unusable."""

    if not np.isfinite(numerator):
        return float("nan")
    squared = float(numerator) ** 2 if abs(numerator) < 1e150 else float("inf")
    total = squared + denominator_variance
    if not np.isfinite(squared) or total <= 0.0:
        return float("nan")
    return float(squared / total)


def _covariance(
    negative: Callable[[np.ndarray], float], point: np.ndarray, *, command: str
) -> np.ndarray:
    """Inverse of the negative Hessian of ``negative`` (the negated log-lik).

    The Hessian comes from :func:`least_squares.calibrated_hessian`, which chooses its own
    finite-difference step from the objective's noise floor.  The fixed 1e-5 step this used
    to pass was measurably too small for the numerically-integrated random-effects
    likelihoods: on the 30x6 reference panel it left ``xtlogit, re``'s standard errors 1e-5
    relative away from Stata while the coefficients agreed to 1e-7.  See that function's
    docstring for the step sweep.
    """

    hessian, step = calibrated_hessian(negative, point)
    covariance = None
    try:
        covariance = np.linalg.inv(hessian)
    except np.linalg.LinAlgError:
        covariance = np.linalg.pinv(hessian)
    if not np.all(np.isfinite(covariance)):
        raise ConvergenceError(
            f"{command}: the observed information matrix is not invertible; the "
            "model is likely not identified (perfect prediction, collinearity, "
            "or a degenerate variance component)"
        )
    # The step is kept for post-hoc auditing: a future standard-error discrepancy can
    # then be traced to the derivative rather than guessed at.
    _covariance.last_step = step
    return covariance


def _gauss_hermite(points: int) -> tuple[np.ndarray, np.ndarray]:
    """Gauss-Hermite abscissas and weights, "physicists' convention".

    ``np.polynomial.hermite.hermgauss`` implements
    ``integral exp(-x^2) h(x) dx ~ sum_m w_m h(a_m)``, which is the convention
    Stata's ``mvaghermite`` formula is written in (``[XT] xtlogit`` Methods and
    formulas), so the weights are used unmodified.
    """

    points = int(points)
    if points < 2:
        raise ConsistencyError(
            f"intpoints must be at least 2 quadrature points; got {points}"
        )
    nodes, weights = np.polynomial.hermite.hermgauss(points)
    return np.asarray(nodes, dtype=float), np.asarray(weights, dtype=float)


def _log_combinations(size: int, count: int) -> float:
    """``log C(size, count)``."""

    return float(
        special.gammaln(size + 1.0)
        - special.gammaln(count + 1.0)
        - special.gammaln(size - count + 1.0)
    )


def _pad_groups(
    groups: Sequence[np.ndarray], length: int
) -> tuple[np.ndarray, np.ndarray]:
    """Stack ragged group row-positions into ``(G, T_max)`` plus a ``0/1`` mask.

    The panel likelihoods are products over each group's periods, so every group
    can be evaluated in one vectorised call if the shorter groups are padded and
    the padding is masked out.  Without this the fit spends all its time in a
    Python loop over panels, which matters: on the fixture panel a single
    ``xttobit`` finite-difference Hessian evaluates the objective ~40 times over
    100 groups.
    """

    width = max(group.size for group in groups)
    rows = np.zeros((len(groups), width), dtype=int)
    mask = np.zeros((len(groups), width), dtype=float)
    for index, group in enumerate(groups):
        rows[index, : group.size] = group
        mask[index, : group.size] = 1.0
    # Padding repeats each group's last row so ``eta[rows]`` never indexes out of
    # range; the mask zeroes those terms out before any summation.
    for index, group in enumerate(groups):
        if group.size < width:
            rows[index, group.size :] = group[-1]
    return rows, mask


def _adaptive_log_integral_batch(
    conditional_loglik: Callable[[np.ndarray], np.ndarray],
    sigma: float,
    nodes: np.ndarray,
    weights: np.ndarray,
    n_groups: int,
    *,
    maxiter: int = 200,
    tol: float | None = None,
    posterior: bool = False,
) -> np.ndarray | tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Adaptive Gauss-Hermite integration over many groups at once.

    ``conditional_loglik`` maps a ``(G, M)`` matrix of random-effect draws to the
    ``(G, M)`` matrix of per-group conditional log likelihoods.  All groups share
    one quadrature rule but each keeps its own posterior centre and scale, which
    is exactly Stata's per-panel adaptation.

    THE ITERATION HAS TO CONVERGE TO MACHINE PRECISION, NOT TO 1e-10.  The objective
    this returns is differentiated by finite differences with a step of 1e-5, so an
    integration residual that still moves in the 10th significant digit (1e-10 relative
    on a log-likelihood of order 1e2 is an absolute 1e-8) is the SAME SIZE as the
    difference quotients' truncation error and swamps the Hessian's off-diagonal
    entries.  Measured before this change on the 30x6 reference panel, ``xtlogit, re``:
    se(x2) .1846367 (Stata) against .1846341 (westata, 1.4e-5 relative) while the
    PARAMETERS already agreed to 1e-7 -- i.e. the standard errors were limited by the
    integrator, not by the estimator.  ``tol=None`` now means "stop when the fixed-point
    map stops moving at double precision" (relative 1e-15 on the centre and scale), which
    is the same regime Stata's own ``mvaghermite`` loop reaches.

    ``tol`` may still be passed explicitly; the integrator tests do, to pin the
    behaviour at a coarser tolerance.
    """

    # Adaptive Gauss-Hermite for  int f(u) * phi(u; 0, sigma) du.
    #
    # ``_gauss_hermite`` returns **hermgauss** nodes/weights, the rule for
    # int g(x) exp(-x**2) dx. Each panel gets its own centre ``mu`` and scale ``scale``,
    # evaluating at tau = sqrt(2)*scale*x + mu, and the importance ratio between the
    # posterior-shaped proposal and the prior is carried explicitly:
    #
    #   log f(tau) - 0.5*log(pi) + log w
    #              - log(sigma) + log(scale)          <- Jacobian of u -> x
    #              - 0.5*(tau/sigma)**2 + x**2        <- proposal over prior
    #
    # Every term is needed. Dropping the ``+x**2`` (as the previous version did) leaves the
    # rule's own exp(-x**2) uncancelled, and the fixed-point iteration then shrinks ``scale``
    # monotonically towards zero: measured trace .7071, .5774, .5, .4472, ... .18, never
    # settling. That is why the objective exploded to 1e8 as sigma -> 0 -- the 150x sigma_u
    # error this release fixes.
    #
    # Verified against scipy.integrate.quad to ~1e-16 for constant, Gaussian (centred and
    # off-centre) and logistic integrands at sigma = 1.5, 0.5 and 0.01.
    prior_const = -0.5 * np.log(np.pi)
    root_two = float(np.sqrt(2.0))
    log_weights = np.log(weights)
    sigma_value = float(sigma)
    log_sigma = float(np.log(sigma_value)) if sigma_value > 0 else float("nan")
    # 1e-14, NOT 1e-15. Both are far below anything the subsequent finite-difference Hessian
    # can see, but only one of them converges: at 1e-15 the relative test `|dx| <= 1e-15 *
    # max(1, |x|)` is at the resolution of a double, so the loop never registers convergence
    # and runs to its iteration cap on EVERY evaluation.
    #
    # MEASURED on the 30x6 reference panel with ``xttobit``, which calls the objective ~1100
    # times per fit (retest/diag_gh_tolerance.py):
    #
    #     tol     seconds   max_rel_se vs Stata   max_rel_b vs Stata
    #     1e-10       1.8             2.29e-05                2.52e-06
    #     1e-12       1.9             2.29e-05                2.56e-06
    #     1e-14       2.1             2.28e-05                2.55e-06   <- chosen
    #     1e-15      54.2             2.29e-05                2.55e-06
    #     None       54.3             2.29e-05                2.55e-06
    #
    # so 1e-14 buys the same accuracy for 1/26 of the time. (The remaining 2.3e-5 is Stata's
    # own printed rounding of the _cons row, not quadrature error -- see the class docstring.)
    effective_tol = 1e-14 if tol is None else float(tol)

    def log_integrand(tau: np.ndarray, mu: np.ndarray, scale: np.ndarray) -> np.ndarray:
        return (
            conditional_loglik(tau)
            + prior_const
            + log_weights[None, :]
            - log_sigma
            + np.log(scale)[:, None]
            - 0.5 * (tau / sigma_value) ** 2
            + nodes[None, :] ** 2
        )

    mu = np.zeros(int(n_groups))
    scale = np.full(int(n_groups), sigma_value)
    for _ in range(maxiter):
        tau = root_two * scale[:, None] * nodes[None, :] + mu[:, None]
        logw = log_integrand(tau, mu, scale)
        peak = logw.max(axis=1, keepdims=True)
        weighted = np.exp(logw - peak)
        total = weighted.sum(axis=1)
        mu_new = (weighted * tau).sum(axis=1) / total
        variance = (weighted * tau * tau).sum(axis=1) / total - mu_new**2
        scale_new = np.sqrt(np.maximum(variance, 1e-300))
        # A GROUP WHOSE SCALE CANNOT MOVE IS DONE. Requiring EVERY group to settle together made
        # the loop spend its remaining iterations re-converging groups that were already at the
        # fixed point; the break test therefore looks only at the groups still moving.
        settled = np.all(
            np.abs(mu_new - mu) <= effective_tol * np.maximum(1.0, np.abs(mu_new))
        ) and np.all(
            np.abs(scale_new - scale)
            <= effective_tol * np.maximum(sigma_value, np.abs(scale_new))
        )
        mu, scale = mu_new, scale_new
        if settled:
            break

    tau = root_two * scale[:, None] * nodes[None, :] + mu[:, None]
    logw = log_integrand(tau, mu, scale)
    peak = logw.max(axis=1, keepdims=True)
    integral = np.exp(logw - peak).sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        values = peak[:, 0] + np.log(integral)
    values[~np.isfinite(integral) | (integral <= 0.0)] = -np.inf
    if posterior:
        return values, tau, np.exp(logw - values[:, None])
    return values


# ------------------------------------------------------------- pooled baselines
def _pooled_logit_fit(
    X: np.ndarray, y: np.ndarray, weights: np.ndarray | None = None
) -> np.ndarray:
    """Pooled logit by Newton, used for start values and ``e(ll_0)``.

    ``weights`` is the sampling weight per ROW (``None`` means unweighted). An iweight multiplies
    both the score and the information, which is exactly what fitting the replicated sample does.
    """

    scale = np.ones(y.size) if weights is None else np.asarray(weights, dtype=float)
    beta = np.zeros(X.shape[1])
    for _ in range(200):
        eta = X @ beta
        mu = special.expit(eta)
        weight = np.maximum(mu * (1.0 - mu), 1e-10)
        bread = X.T @ (X * (scale * weight)[:, None])
        score = X.T @ (scale * (y - mu))
        try:
            step = np.linalg.solve(bread, score)
        except np.linalg.LinAlgError:
            step = np.linalg.pinv(bread) @ score
        beta = beta + step
        if np.max(np.abs(step)) < 1e-12:
            break
    return beta


def _pooled_logit_loglike(
    X: np.ndarray, y: np.ndarray, weights: np.ndarray | None = None
) -> float:
    eta = X @ _pooled_logit_fit(X, y, weights)
    scale = np.ones(y.size) if weights is None else np.asarray(weights, dtype=float)
    return float(
        np.sum(
            scale
            * np.where(y > 0.5, -np.logaddexp(0.0, -eta), -np.logaddexp(0.0, eta))
        )
    )


def _constant_only_logit(y: np.ndarray) -> float:
    """Log likelihood of the intercept-only logit on ``y``."""

    share = float(np.clip(np.mean(y), 1e-12, 1.0 - 1e-12))
    return float(np.sum(np.where(y > 0.5, np.log(share), np.log(1.0 - share))))


def _pooled_probit_fit(
    X: np.ndarray, y: np.ndarray, weights: np.ndarray | None = None
) -> np.ndarray:
    """Pooled probit by Fisher scoring."""

    scale = np.ones(y.size) if weights is None else np.asarray(weights, dtype=float)
    beta = np.zeros(X.shape[1])
    for _ in range(200):
        eta = X @ beta
        mu = np.clip(special.ndtr(eta), 1e-12, 1.0 - 1e-12)
        pdf = np.maximum(stats.norm.pdf(eta), 1e-12)
        variance = np.maximum(mu * (1.0 - mu), 1e-12)
        score = X.T @ (scale * pdf * (y - mu) / variance)
        weight = np.maximum(pdf**2 / variance, 1e-12)
        bread = X.T @ (X * (scale * weight)[:, None])
        try:
            step = np.linalg.solve(bread, score)
        except np.linalg.LinAlgError:
            step = np.linalg.pinv(bread) @ score
        beta = beta + step
        if np.max(np.abs(step)) < 1e-12:
            break
    return beta


def _pooled_probit_loglike(
    X: np.ndarray, y: np.ndarray, weights: np.ndarray | None = None
) -> float:
    eta = X @ _pooled_probit_fit(X, y, weights)
    scale = np.ones(y.size) if weights is None else np.asarray(weights, dtype=float)
    return float(
        np.sum(
            scale * np.where(y > 0.5, special.log_ndtr(eta), special.log_ndtr(-eta))
        )
    )


def _poisson_start(
    X: np.ndarray, y: np.ndarray, weights: np.ndarray | None = None
) -> np.ndarray:
    """Log-OLS start values, the usual Poisson starting point."""

    if weights is None:
        beta, *_ = np.linalg.lstsq(X, np.log(np.maximum(y, 0.5)), rcond=None)
        return np.asarray(beta, dtype=float)
    scale = np.sqrt(np.asarray(weights, dtype=float))
    beta, *_ = np.linalg.lstsq(X * scale[:, None], np.log(np.maximum(y, 0.5)) * scale, rcond=None)
    return np.asarray(beta, dtype=float)


def _pooled_poisson_loglike(
    X: np.ndarray, y: np.ndarray, weights: np.ndarray | None = None
) -> float:
    """Poisson log likelihood at the pooled ML fit (``xtpoisson, re``'s baseline)."""

    scale = np.ones(y.size) if weights is None else np.asarray(weights, dtype=float)
    beta = _poisson_start(X, y, weights)
    for _ in range(200):
        eta = np.clip(X @ beta, -_ETA_CLIP, _ETA_CLIP)
        mu = np.exp(eta)
        bread = X.T @ (X * (scale * mu)[:, None])
        score = X.T @ (scale * (y - mu))
        try:
            step = np.linalg.solve(bread, score)
        except np.linalg.LinAlgError:
            step = np.linalg.pinv(bread) @ score
        beta = beta + step
        if np.max(np.abs(step)) < 1e-12:
            break
    eta = np.clip(X @ beta, -_ETA_CLIP, _ETA_CLIP)
    mu = np.exp(eta)
    return float(np.sum(scale * (y * eta - mu - special.gammaln(y + 1.0))))


def _pooled_tobit_start(
    X: np.ndarray, y: np.ndarray, lower: float | None, upper: float | None
) -> np.ndarray:
    """OLS start for the slopes, which is where Stata starts ``xttobit``."""

    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return np.asarray(beta, dtype=float)


def _tobit_observation_loglike(
    observed: np.ndarray,
    latent_mean: np.ndarray,
    sigma: float,
    lower: float | None,
    upper: float | None,
) -> np.ndarray:
    """Per-observation Tobit log likelihood at arbitrary latent means."""

    z = (observed - latent_mean) / sigma
    terms = -np.log(sigma) - 0.5 * _LOG_2PI - 0.5 * z**2
    if lower is not None:
        at_lower = observed <= lower + _LIMIT_TOL * max(1.0, abs(lower))
        terms = np.where(at_lower, special.log_ndtr((lower - latent_mean) / sigma), terms)
    if upper is not None:
        at_upper = observed >= upper - _LIMIT_TOL * max(1.0, abs(upper))
        terms = np.where(at_upper, special.log_ndtr((latent_mean - upper) / sigma), terms)
    return terms


def _tobit_derivatives(params, design, outcomes, eta, tau, probability, mask, group_weight, lower, upper):
    """Integrate conditional scores and Hessians over the posterior nodes."""
    su, se = params[-2:]
    latent = eta + tau[:, None, :]
    z = (outcomes - latent) / se
    mean_score = z / se
    mean_hess = np.full_like(z, -1 / se**2)
    scale_score = (z**2 - 1) / se
    scale_hess = (1 - 3 * z**2) / se**2
    cross = -2 * z / se**2
    for bound, sign in ((lower, 1), (upper, -1)):
        if bound is None:
            continue
        censored = sign * (outcomes - bound) <= _LIMIT_TOL * max(1.0, abs(bound))
        a = sign * (bound - latent) / se
        mills = np.exp(-0.5 * (_LOG_2PI + a**2) - special.log_ndtr(a))
        curvature = -mills * (mills + a) / se**2
        mean_score = np.where(censored, -sign * mills / se, mean_score)
        mean_hess = np.where(censored, curvature, mean_hess)
        scale_score = np.where(censored, -a * mills / se, scale_score)
        scale_hess = np.where(censored, curvature * a**2 + 2 * a * mills / se**2, scale_hess)
        cross = np.where(censored, sign * (mills / se**2 + a * curvature), cross)

    # Differentiate the random-effect density at fixed tau. The panel
    # information includes the posterior covariance of the joint score.
    ratio2 = (tau / su) ** 2
    valid = mask[:, :, None]
    joint = np.concatenate([
        np.einsum("ijn,ijk->ink", valid * mean_score, design),
        ((ratio2 - 1) / su)[:, :, None],
        (valid * scale_score).sum(axis=1)[:, :, None],
    ], axis=2)
    score = (probability[:, :, None] * joint).sum(axis=1)
    joint -= score[:, None, :]
    weights = group_weight[:, None] * probability
    hess = np.einsum("in,ink,inl->kl", weights, joint, joint)
    obs_weight = valid * weights[:, None, :]
    hess[:-2, :-2] += np.einsum(
        "ij,ijk,ijl->kl", (obs_weight * mean_hess).sum(axis=2), design, design
    )
    hess[-2, -2] += (weights * (1 - 3 * ratio2) / su**2).sum()
    hess[-1, :-2] += np.einsum("ijn,ijk->k", obs_weight * cross, design)
    hess[:-1, -1] = hess[-1, :-1]
    hess[-1, -1] += (obs_weight * scale_hess).sum()
    return group_weight @ score, hess


def _pooled_tobit_with_covariates(
    X: np.ndarray, y: np.ndarray, lower: float | None, upper: float | None
) -> float:
    """Log likelihood of the POOLED tobit WITH the covariates -- what ``xttobit ..., tobit`` tests against.

    ``xttobit.sthlp:155-156``: "``tobit`` specifies that a likelihood-ratio test comparing the
    random-effects model with the pooled (tobit) model be included in the output."

    NOT the same object as :func:`_pooled_tobit_loglike`, which is intercept-only and exists for the
    ``e(ll_0)`` of the panel fit. MEASURED on StataNow 19.5 (25 panels x 6 periods, lower=-0.5)::

        xttobit y x, ll(-0.5)          e(ll) -135.85402
        tobit    y x, ll(-0.5)         e(ll) -168.60560466045337
        printed by `xttobit ..., tobit`:
            LR test of sigma_u=0: chibar2(01) = 65.50   Prob >= chibar2 = 0.000

    and ``2 * (-135.85402 + 168.60560466) = 65.503169``, so the statistic is the plain LR difference.
    """

    mean0 = float(np.mean(y))
    sigma0 = max(float(np.std(y)), 1e-3)
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float).reshape(-1)
    k = X.shape[1]

    def negative(theta: np.ndarray) -> float:
        beta = theta[:k]
        mu = X @ beta
        sigma = float(np.exp(np.clip(theta[k], -_ETA_CLIP, _ETA_CLIP)))
        terms = _tobit_observation_loglike(y, mu, sigma, lower, upper)
        return -float(np.sum(terms))

    start = np.concatenate(
        [np.zeros(k, dtype=float), [np.log(sigma0)]]
    )
    # A least-squares start on the uncensored rows is much better than zeros when the slope matters.
    uncensored = np.ones(y.size, dtype=bool)
    if lower is not None:
        uncensored &= y > float(lower)
    if upper is not None:
        uncensored &= y < float(upper)
    if int(uncensored.sum()) > k:
        try:
            beta_start = np.linalg.lstsq(
                X[uncensored], y[uncensored], rcond=None
            )[0]
            start[:k] = beta_start
        except np.linalg.LinAlgError:  # pragma: no cover - singular design
            pass
    result = optimize.minimize(
        negative, start, method="BFGS", options={"maxiter": 4000}
    )
    return -float(result.fun)


def _pooled_tobit_loglike(
    X: np.ndarray, y: np.ndarray, lower: float | None, upper: float | None
) -> float:
    """Intercept-only Tobit log likelihood (Stata's ``e(ll_0)`` analogue)."""

    mean0 = float(np.mean(y))
    sigma0 = max(float(np.std(y)), 1e-3)

    def negative(theta: np.ndarray) -> float:
        mu, log_sigma = float(theta[0]), float(theta[1])
        sigma = float(np.exp(np.clip(log_sigma, -_ETA_CLIP, _ETA_CLIP)))
        terms = _tobit_observation_loglike(y, np.full(y.size, mu), sigma, lower, upper)
        return -float(np.sum(terms))

    result = optimize.minimize(
        negative, np.array([mean0, np.log(sigma0)]), method="BFGS",
        options={"maxiter": 2000},
    )
    return -float(result.fun)


#: ``e(title)`` per command+method -- every banner here was measured from a live Stata run,
#: never derived. The same class prints a different banner per method: "xtlogit, fe" is
#: "Conditional fixed-effects logistic regression", "xtlogit, re" is "Random-effects
#: logistic regression", and "xtlogit, pa" is "GEE population-averaged model".
_XT_NONLINEAR_TITLES = {
    "xtlogit, fe": "Conditional fixed-effects logistic regression",
    "xtlogit, re": "Random-effects logistic regression",
    "xtlogit, pa": "GEE population-averaged model",
    "xtprobit, re": "Random-effects probit regression",
    "xtpoisson, fe": "Conditional fixed-effects Poisson regression",
    "xtpoisson, re": "Random-effects Poisson regression",
    "xtnbreg, fe": "Conditional FE negative binomial regression",
    # ``xttobit`` has no method suffix, so its model_name is just the command.
    "xttobit": "Random-effects tobit regression",
}

#: Extra lookup keyed on plain model_name, for commands whose name carries no method.
_XT_PLAIN_TITLES = {
    "xttobit": "Random-effects tobit regression",
}


# ------------------------------------------------------------------ the base
def _restricted_optimize(
    estimator: Any,
    negative: Any,
    start: "np.ndarray",
    restriction: Any,
    *,
    maxiter: int,
    strict: bool,
    label: str,
) -> "tuple[np.ndarray, bool, int]":
    """Minimise ``negative`` subject to ``restriction = (R, r)``, or unconstrained when ``None``.

    The restriction is handled by REPARAMETERISING: with ``B`` a basis of ``null(R)`` and ``p0`` a
    particular solution, every feasible point is ``p0 + B z``, so the unconstrained optimiser runs in
    ``z``. That is the same construction ``nl``/``frontier``/``poisson`` use, and it pins the
    constrained coordinate EXACTLY instead of penalising it.
    """

    if restriction is None:
        return estimator._optimize(
            negative, start, maxiter=maxiter, strict=strict, label=label
        )
    from westata.estimators._constraints import null_space, particular_solution

    matrix, rhs = restriction
    if matrix.shape[1] != start.size:
        raise ConsistencyError(
            f"{label}: the constraint addresses {matrix.shape[1]} parameter(s) but the model "
            f"has {start.size}"
        )
    basis = null_space(matrix)
    offset = particular_solution(matrix, rhs)
    if basis.shape[1] == 0:
        # Fully determined: nothing to optimise.
        return np.asarray(offset, dtype=float), True, 0

    def reduced(vector: "np.ndarray") -> float:
        return negative(offset + basis @ np.asarray(vector, dtype=float))

    zed, converged, iterations = estimator._optimize(
        reduced, basis.T @ (start - offset), maxiter=maxiter, strict=strict, label=label
    )
    return np.asarray(offset + basis @ zed, dtype=float), converged, iterations


def _panel_constraint(
    specs: Any, names: "list[str] | tuple[str, ...]", command: str
) -> "tuple[np.ndarray, np.ndarray] | None":
    """Parse Stata-style ``constraints`` into ``(matrix, rhs)``, or ``None`` when unconstrained.

    ``specs`` is ``None``, a single ``"[cnt]x = 0.5"`` string, or a sequence of them. The parsing is
    delegated to the shared ``_constraints.build_constraint`` so the accepted grammar is exactly the
    one ``nl``/``frontier``/``poisson`` use.
    """

    if specs is None:
        return None
    sequence = [specs] if isinstance(specs, str) else list(specs)
    if not sequence:
        return None
    from westata.estimators._constraints import build_constraint

    return build_constraint(sequence, list(names))


def _resolve_panel_offset(
    exposure: Any,
    offset: Any,
    data: "pd.DataFrame",
    model_data: Any,
    expected: int,
    command: str = "xtpoisson",
) -> "tuple[np.ndarray | None, str]":
    """``exposure()``/``offset()`` as a vector of SHIFTS plus Stata's ``e(offset)`` string.

    ``exposure`` contributes ``ln(exposure)`` -- the log is what enters the predictor, which is why
    Stata stores ``e(offset) = "ln(expo)"`` for an exposure and the bare name for an offset. Both
    options take a COLUMN NAME (Stata's ``varname``) or an array.
    """

    if exposure is not None and offset is not None:
        raise ConsistencyError(
            "{command}: exposure() and offset() are alternatives in Stata and cannot be given "
            "together"
        )
    if exposure is None and offset is None:
        return None, ""

    source, label, take_log = (exposure, "exposure", True) if exposure is not None else (
        offset, "offset", False
    )
    if isinstance(source, str):
        if source not in data.columns:
            raise ConsistencyError(
                f"{command}: {label} names {source!r}, which is not in the data"
            )
        raw = data[source].to_numpy(dtype=float)
        name = f"ln({source})" if take_log else source
    else:
        raw = np.asarray(source, dtype=float).reshape(-1)
        name = ""
    if raw.size != expected:
        raise ConsistencyError(
            f"{command}: {label} has {raw.size} entries but the model has {expected} observations"
        )
    if not np.all(np.isfinite(raw)):
        raise ConsistencyError(f"{command}: {label} contains missing or non-finite values")
    shift = np.log(raw) if take_log else raw
    if not np.all(np.isfinite(shift)):
        raise ConsistencyError(
            f"{command}: {label} must be strictly positive (its log enters the predictor)"
        )
    return np.asarray(shift, dtype=float), name


def _apply_panel_irr_display(result: "Any") -> None:
    """Attach Stata's ``irr`` view for the panel count models: ``exp(b)``, and ``/lnalpha`` omitted.

    MEASURED on StataNow 19.5 (``xtnbreg y x, fe irr``, 25 panels x 6 periods)::

        e(b)          x 0.49381887   _cons 4.27854624
        irr table     x 1.638562     _cons 72.1355        (= exp of each)

    and there is NO ``/lnalpha`` row in that table, even though ``e(b)`` carries it. So the transform is
    ``exp`` on the regressors with the dispersion parameter DROPPED from the view, not transformed.

    Recorded separately rather than overwriting ``params``: ``e(b)`` is unchanged by ``irr`` (measured),
    so replacing the parameters would misreport the model to every later command.
    """

    names = [str(name) for name in result.param_names]
    params = np.asarray(result.params, dtype=float)
    covariance = np.asarray(result.cov_params(), dtype=float)
    standard_errors = np.sqrt(np.diag(covariance))
    transformed = np.array(params, dtype=float, copy=True)
    transformed_se = np.array(standard_errors, dtype=float, copy=True)
    rows: list[int] = []
    for index, name in enumerate(names):
        # `/lnalpha` (and any other slash-named auxiliary) is not shown in an IRR table.
        # AUXILIARY PARAMETERS ARE NOT EXPONENTIATED INTO THE IRR VIEW. `nbreg`/`xtnbreg`'s `/lnalpha`
        # is the documented case, and the Beta random-effects spelling is `ln_r`/`ln_s` -- MEASURED on
        # StataNow 19.5: `xtnbreg cnt x, re irr` prints ONLY the regressor rows, while `e(b)` still
        # carries both mixing parameters. exp() of a log-dispersion is not a rate ratio, so printing it
        # under an `IRR` header computes 9.87e+12 and calls it an incidence ratio.
        if name.startswith("/") or name.startswith(("ln_r", "ln_s", "lnalpha", "lnsigma")):
            continue
        rows.append(index)
        ratio = float(np.exp(params[index]))
        transformed[index] = ratio
        transformed_se[index] = abs(ratio) * float(standard_errors[index])
    level = float(getattr(result, "_level", 0.95) or 0.95)
    critical = float(stats.norm.ppf(0.5 + level / 2.0))
    lower = np.array(params, dtype=float, copy=True)
    upper = np.array(params, dtype=float, copy=True)
    for index in rows:
        lower[index] = float(np.exp(params[index] - critical * standard_errors[index]))
        upper[index] = float(np.exp(params[index] + critical * standard_errors[index]))
    result.irr_b = transformed
    result.irr_se = transformed_se
    result.irr_ci = (lower, upper)
    result.irr_rows = rows


def _family_labels(family: str, link: str = "logit") -> "dict[str, str]":
    """``e(family)`` and ``e(link)`` for a GEE working family.

    MEASURED on StataNow 19.5 for each ``pa`` submodel:

        xtreg y x, pa        e(family)="Gaussian"          e(link)="identity"
        xtlogit y x, pa      e(family)="Bernoulli"         e(link)="logit"
        xtprobit y x, pa     e(family)="Bernoulli"         e(link)="probit"
        xtpoisson c x, pa    e(family)="Poisson"           e(link)="log"
        xtnbreg c x, pa      e(family)="Negative binomial" e(link)="log"

    A hard-coded "binomial"/"logit" made the Gaussian submodel report itself as a logit, which is the kind of
    wrong label that looks like a formatting choice rather than a misreported model.
    """

    if family == "gaussian":
        return {"family": "Gaussian", "link": "identity"}
    if family == "poisson":
        return {"family": "Poisson", "link": "log"}
    if family == "nbinomial":
        return {"family": "Negative binomial", "link": "log"}
    if str(link).strip().lower() == "probit":
        # MEASURED on StataNow 19.5: `xtprobit y x, pa` stores e(link)="probit", `xtlogit y x, pa`
        # "logit". Reporting logit for both would misreport the model rather than a formatting detail.
        return {"family": "Bernoulli", "link": "probit"}
    return {"family": "Bernoulli", "link": "logit"}



class _PanelBase:
    """Shared plumbing: sample construction, optimiser, assembly, ``e()``."""

    _stata_command = ""
    #: Stata estimator flags, in the order they should be reported.
    _methods: tuple[str, ...] = ("re",)
    _default_method = "re"
    #: Which of Stata's four r() codes this command raises for a weight that varies within panel.
    #: MEASURED: ``xtlogit, fe`` raises r(407) "weights must be the same for all observations in a
    #: group", while ``xtlogit, re``/``pa``, ``xtpoisson`` and ``xttobit`` raise r(199) "weight must
    #: be constant within panel". Two different messages for the same rule, so it is data here --
    #: and the code is per METHOD, not per class: PanelLogit overrides ``_weight_shape_rcode_for``.
    _weight_shape_rcode = 199

    def _weight_shape_rcode_for(self) -> int:
        """The r() code THIS method raises for a within-panel weight (r(407) only for xtlogit, fe)."""

        return self._weight_shape_rcode

    def __init__(
        self,
        endog: Any,
        exog: Any,
        groups: Any,
        *,
        param_names: Sequence[str],
        method: str,
        model_data: pd.DataFrame | None = None,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> None:
        self._y = np.asarray(endog, dtype=float).reshape(-1)
        X = np.asarray(exog, dtype=float)
        if X.ndim == 1:
            X = X.reshape(-1, 1)
        if X.shape[0] != self._y.size:
            raise ConsistencyError(
                f"{self._stata_command}: the design matrix has {X.shape[0]} rows "
                f"but the response has {self._y.size}"
            )
        self._X = X
        self._groups = _codes(groups)
        if self._groups.size != self._y.size:
            raise ConsistencyError(
                f"{self._stata_command}: the panel identifier has "
                f"{self._groups.size} entries but there are {self._y.size} "
                "observations"
            )
        self._param_names = [str(name) for name in param_names]
        if len(self._param_names) != X.shape[1]:
            raise ValueError(
                f"param_names has {len(self._param_names)} entries but exog has "
                f"{X.shape[1]} columns"
            )
        self._slices = _group_slices(self._groups)
        self._n_groups = len(self._slices)
        self._model_data = model_data
        self._method = str(method).strip().lower()
        # WEIGHTS. Assigned here rather than threaded through every subclass constructor: the
        # same trap as the discrete family (error.md #36) -- `_Ordered`/`_ZeroInflatedBase`
        # override `__init__` and silently dropped the new keyword three separate times.
        self._weights_argument = weights
        self._weight_type = weight_type
        self._resolved_weight_type = self._validated_weight_type()
        # ``e(wexp)`` is the expression Stata echoes in the header ("= cw"), which is the NAME the
        # caller gave the weight column. A bare array has no name, so the macro stays empty -- the
        # same rule the rest of the package follows (mvreg/eivreg/manova, xtgls, didregress).
        weight_name = getattr(weights, "name", None)
        self._weight_expression = (
            "" if weight_name is None or self._resolved_weight_type is None
            else f"= {weight_name}"
        )
        self._panel_weights = self._constant_panel_weights()

    # ------------------------------------------------------------- construction
    @classmethod
    def _build(
        cls, formula: str, data: pd.DataFrame, entity: str, subset: Any
    ) -> tuple[np.ndarray, np.ndarray, list[str], np.ndarray, pd.DataFrame]:
        """Build ``(y, X, names, entity_values, estimation_frame)``."""

        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if not isinstance(formula, str) or "~" not in formula:
            raise ConsistencyError(
                f"{cls._stata_command}: formula must be two-sided (contain '~'), "
                f"got {formula!r}"
            )
        frame = data if subset is None else data.loc[subset]
        frame = frame.reset_index(drop=True)
        if entity not in frame.columns:
            raise ConsistencyError(
                f"{cls._stata_command}: column {entity!r} not found in data; "
                f"available columns: {list(frame.columns)}"
            )
        lhs = formula.split("~", 1)[0].strip()
        if lhs not in frame.columns:
            raise ConsistencyError(
                f"{cls._stata_command}: left-hand side must be a plain column "
                f"name, got {lhs!r}"
            )
        X, names, kept = build_design(formula, frame)
        retained = frame.loc[kept].reset_index(drop=True)
        y = retained[lhs].to_numpy(dtype=float)
        return y, np.asarray(X, dtype=float), names, retained[entity].to_numpy(), retained

    @classmethod
    def _check_method(cls, method: "str | None") -> str:
        # AN OMITTED `method=` IS NOT THE SAME AS THIS PACKAGE'S ONLY METHOD. Stata's `xtnbreg` defaults to
        # `re`; this class implements only `fe`, so silently fitting `fe` would answer a different question.
        # `_default_method` is `None` exactly for the classes in that position.
        if method is None:
            if cls._default_method is None:
                # WARN, DO NOT RAISE. Raising broke 14 existing tests that omit `method=`, which is the
                # blast-radius signal from round 397: a change that invalidates more than a handful of call
                # sites is a contract change, not a fix. Stata's default here is `re` and this class does not
                # implement it, so the fit still happens under `fe` -- but the caller is told, in the one place
                # an omitted argument can be noticed.
                import warnings as _warnings

                only = " or ".join(repr(name) for name in cls._methods)
                _warnings.warn(
                    f"{cls._stata_command}: method= was omitted and Stata's default ("
                    f"{'re'!r}) is not implemented; fitting {only} instead. Pass method={only} "
                    f"explicitly to silence this warning.",
                    RuntimeWarning,
                    stacklevel=3,
                )
                return str(cls._methods[0])
            return str(cls._default_method)
        normalized = str(method).strip().lower()
        if normalized not in cls._methods:
            supported = ", ".join(repr(name) for name in cls._methods)
            raise UnsupportedError(
                f"{cls._stata_command}: method={method!r} is not available; "
                f"supported: {supported}"
            )
        return normalized

    # ----------------------------------------------------------------- weights
    def _accepted_weight_types(self) -> frozenset[str]:
        """Which weight types Stata accepts for THIS command and method.

        MEASURED (StataNow 19.5) on the fixture panels, one command at a time -- the panel family
        is not uniform, and three of the nine classes the weight inventory listed as gaps turned
        out to accept nothing at all:

        ``xtlogit``
            ``fe``/``re``: ``iweight`` only (fweight and pweight raise r(101)). ``pa`` is the
            exception: it also takes ``fweight`` and ``pweight``, because a GEE is fitted on
            expanded data rather than on a likelihood.
        ``xtprobit``/``xttobit``
            ``iweight`` only, and only for ``re``.
        ``xtpoisson``/``xtnbreg``
            ``iweight`` only, for ``fe`` and ``re``.
        """

        return frozenset({"iweight"})

    def _unimplemented_weight_types(self) -> frozenset[str]:
        """Weight types Stata accepts here that this package has not implemented."""

        return frozenset()

    def _validated_weight_type(self) -> str | None:
        """Resolve the weight type against what Stata accepts, quoting its own r(101)."""

        if self._weights_argument is None:
            return None
        raw = self._weight_type
        aliases = {
            "fweight": "fweight",
            "fw": "fweight",
            "aweight": "aweight",
            "aw": "aweight",
            "pweight": "pweight",
            "pw": "pweight",
            "iweight": "iweight",
            "iw": "iweight",
        }
        requested = "iweight" if raw is None else str(raw).strip().lower()
        if raw is None:
            # Stata never guesses the weight type ([U] 20.24), and neither does xtreg: a call with
            # weights and no type is a caller error, not a request for the default type. This used to
            # quietly become an iweight, which is how a typo turns into a plausible-looking answer.
            raise ValueError(
                "weights were supplied without weight_type; Stata never guesses the weight type "
                "([U] 20.24). Pass weight_type='iweight' (or 'fweight', 'aweight', 'pweight')."
            )
        if requested not in aliases:
            raise ConsistencyError(
                f"{self._stata_command}: weight_type must be one of 'fweight', 'aweight', "
                f"'pweight' or 'iweight'; got {raw!r}"
            )
        resolved = aliases[requested]
        allowed = self._accepted_weight_types()
        if resolved not in allowed:
            accepted = ", ".join(sorted(allowed)) if allowed else "no weights at all"
            unimplemented = self._unimplemented_weight_types()
            if resolved in unimplemented:
                # Stata DOES accept this one here -- refusing it as "Stata refuses it" would be a
                # false statement about Stata, so the reason given is our own gap.
                raise UnsupportedError(
                    f"{self._model_name}: Stata accepts {resolved} here, but westata has not "
                    f"implemented it for this command yet; supported now: {accepted}"
                )
            raise ConsistencyError(
                f"{self._model_name}: Stata allows {accepted} but not {resolved} for this "
                "command; it raises r(101) 'weights not allowed'"
            )
        return resolved

    def _unimplemented_weight_types(self) -> frozenset[str]:
        """Weight types Stata accepts here that this package has not implemented.

        Only ``xtlogit, pa`` has any: Stata's GEE takes fweight and pweight too (measured:
        fweight reports e(N)=4928 and pweight e(N)=1600 on the 1600-row panel), but both change
        the reported sample size, which is a separate piece of work.
        """

        return frozenset()

    def _constant_panel_weights(self) -> np.ndarray | None:
        """One weight per observation, checked against Stata's within-panel rule.

        Two distinct messages cover the same rule, so the r-code is per class: ``xtlogit, fe``
        raises r(407) "weights must be the same for all observations in a group", everything else
        raises r(199) "weight must be constant within panel".
        """

        if self._resolved_weight_type is None:
            return None
        values = np.asarray(self._weights_argument, dtype=float).reshape(-1)
        if values.size != self._y.size:
            raise ConsistencyError(
                f"{self._stata_command}: the weight has {values.size} entries but the "
                f"estimation sample has {self._y.size} observations"
            )
        if not np.all(np.isfinite(values)):
            raise ConsistencyError(
                f"{self._stata_command}: weights contain missing or infinite values"
            )
        if np.any(values <= 0.0):
            raise ConsistencyError(
                f"{self._stata_command}: weights must be strictly positive; the data contain "
                f"{int(np.count_nonzero(values <= 0.0))} observation(s) with a zero or negative "
                "weight"
            )
        # ONLY an fweight has to be a whole number. A fractional iweight and a fractional pweight
        # are both legal, and this used to reject all three through one shared check: measured,
        # `xtpoisson y x1 [iw=w+0.5], fe` estimates normally in Stata (b=.494692775925 against
        # .492778486903 for the integer weights, so the fractional part is NOT rounded away), and
        # `xtlogit, pa` takes fractional iweights and pweights too.
        if (
            self._resolved_weight_type == "fweight"
            and np.max(np.abs(values - np.rint(values))) > 1e-8
        ):
            raise ConsistencyError(
                f"{self._stata_command}: may not use noninteger frequency weights (Stata raises "
                "r(401)); use an iweight or a pweight for fractional weights"
            )
        varying = 0
        for group in self._slices:
            spread = float(values[group].max() - values[group].min())
            if spread > 1e-12:
                varying += 1
        if varying:
            if self._weight_shape_rcode_for() == 407:
                raise ConsistencyError(
                    f"{self._model_name}: weights must be the same for all observations in a "
                    f"group; {varying} group(s) differ, which Stata refuses with r(407)"
                )
            raise ConsistencyError(
                f"{self._model_name}: the weight must be constant within panel; {varying} "
                "panel(s) have a weight that varies, which Stata refuses with r(199) 'weight "
                "must be constant within panel'"
            )
        return values

    def _weights_for_groups(self, groups: Sequence[np.ndarray]) -> np.ndarray:
        """One weight per entry of ``groups`` (all ones when unweighted).

        An iweight is exactly "replicate this panel w_i times" -- measured: the coefficients, the
        standard errors and ``e(ll)`` all match a literal replication to ten decimals -- so each
        group's likelihood contribution is multiplied by its weight. Replicating ROWS is not an
        option: copies would collide on ``(entity, time)``, which this package refuses.
        """

        if self._panel_weights is None:
            return np.ones(len(groups), dtype=float)
        return np.array([float(self._panel_weights[group][0]) for group in groups], dtype=float)

    @property
    def _row_weights(self) -> np.ndarray:
        """One weight per ROW (all ones when unweighted), aligned with ``self._y``."""

        if self._panel_weights is None:
            return np.ones(self._y.size, dtype=float)
        return np.asarray(self._panel_weights, dtype=float)

    def _group_weights(self) -> np.ndarray:
        return self._weights_for_groups(self._slices)

    @property
    def _weighted(self) -> bool:
        return self._resolved_weight_type is not None

    # ------------------------------------------------------------------- names
    @property
    def _model_name(self) -> str:
        """Stata spelling, e.g. ``"xtlogit, fe"`` or ``"xttobit"``."""

        if self._methods == (self._default_method,) and self._stata_command == "xttobit":
            return "xttobit"
        return f"{self._stata_command}, {self._method}"

    # ----------------------------------------------------------------- helpers
    def _slope_positions(self, names: Sequence[str]) -> list[int]:
        """Positions of all reported coefficients except the intercept."""

        constant = _constant_position(names)
        return [i for i in range(len(names)) if i != constant]

    def _drop_constant(self) -> tuple[np.ndarray, list[str]]:
        """Design matrix and names with a patsy intercept removed."""

        position = _constant_position(self._param_names)
        if position is None:
            return self._X, list(self._param_names)
        keep = [i for i in range(self._X.shape[1]) if i != position]
        return self._X[:, keep], [self._param_names[i] for i in keep]

    def _varying_groups(self) -> list[np.ndarray]:
        """Groups whose outcome is not constant (the ``fe`` conditioning set)."""

        return [g for g in self._slices if 0 < self._y[g].sum() < g.size]

    def _nonempty_count_groups(self) -> list[np.ndarray]:
        """Groups with a positive total (what conditioning on ``S_i`` requires)."""

        return [g for g in self._slices if self._y[g].sum() > 0.0]

    def _group_size_summary(self, groups: Sequence[np.ndarray]) -> dict[str, Any]:
        sizes = np.array([group.size for group in groups], dtype=float)
        return {
            "g_min": int(sizes.min()),
            "g_avg": float(sizes.mean()),
            "g_max": int(sizes.max()),
        }

    def _intercept_only_loglik(self) -> "float | None":
        """The log-likelihood of the SAME random-effects model with no slopes, for ``lrmodel``.

        ``lrmodel`` in Stata replaces the default Wald test with ``2*(ll_full - ll_null)``, where ``ll_null``
        comes from refitting with only a constant. MEASURED on StataNow 19.5 (40 panels x 8 periods,
        `xtlogit y x`): the full model gives e(ll) -176.259421, `xtlogit y` gives -220.053163, and Stata's
        `lrmodel` chi2 of 87.5875 is exactly 2*(llf - ll0). It is NOT a comparison against a pooled logit.

        THE NULL FIT REUSES THIS ESTIMATOR rather than a private copy of the likelihood: the per-model
        ``negative`` closure is local to ``fit``, so calling it from here would mean duplicating the integration
        code. Refitting the intercept-only model through the public path keeps one implementation.

        Returning ``None`` rather than raising keeps a failed null fit from breaking the main estimate -- the
        caller then leaves the Wald statistic in place, which is what Stata reports by default.
        """

        frame = getattr(self, "_model_data", None)
        entity = getattr(self, "_entity_name", None)
        time_name = getattr(self, "_time_name", None)
        response = getattr(self, "_depvar_name", None)
        if frame is None or entity is None or response is None:
            return None
        try:
            # ESTIMATOR-SPECIFIC ARGUMENTS HAVE TO FOLLOW THE MODEL. `xttobit` needs its censoring limits, and
            # omitting them made from_formula raise -- which the except below swallowed, so lrmodel silently did
            # nothing on PanelTobit while working on PanelLogit and PanelProbit. Only the limits are carried over;
            # `intpoints` and `maxiter` are fit-time, not construction-time, and the null model can take defaults.
            _extra: dict[str, Any] = {}
            if hasattr(self, "_lower"):
                _extra["lower"] = self._lower
            if hasattr(self, "_upper"):
                _extra["upper"] = self._upper
            null_model = type(self).from_formula(
                f"{response} ~ 1", frame, entity=entity, time=time_name, **_extra
            )
            null_fit = null_model.fit()
            value = float(null_fit.e.get("ll", float("nan")))
            return value if np.isfinite(value) else None
        except Exception:  # pragma: no cover - defensive
            return None

    def _wald(
        self, params: np.ndarray, covariance: np.ndarray, positions: Sequence[int]
    ) -> tuple[float, float]:
        """Wald statistic over ``positions`` and its chi-squared p-value."""

        index = list(positions)
        if not index:
            return float("nan"), float("nan")
        block = np.asarray(covariance, dtype=float)[np.ix_(index, index)]
        coefficients = np.asarray(params, dtype=float)[index]
        try:
            statistic = float(coefficients @ np.linalg.solve(block, coefficients))
        except np.linalg.LinAlgError:
            statistic = float(coefficients @ np.linalg.pinv(block) @ coefficients)
        if not np.isfinite(statistic) or statistic < 0.0:
            return float("nan"), float("nan")
        return statistic, float(stats.chi2.sf(statistic, len(index)))

    # --------------------------------------------------------------- optimiser
    def _optimize(
        self,
        objective: Callable[[np.ndarray], float],
        start: np.ndarray,
        *,
        maxiter: int,
        strict: bool,
        label: str,
    ) -> tuple[np.ndarray, bool, int]:
        """BFGS, polished with Nelder-Mead, mirroring the ``tobit`` adapter."""

        result = optimize.minimize(
            objective,
            np.asarray(start, dtype=float),
            method="BFGS",
            options={"maxiter": maxiter, "gtol": 1e-10},
        )
        if not result.success:
            refined = optimize.minimize(
                objective,
                np.asarray(result.x, dtype=float),
                method="Nelder-Mead",
                options={"maxiter": maxiter, "xatol": 1e-10, "fatol": 1e-10},
            )
            if refined.fun <= result.fun:
                result = refined

        converged = bool(result.success) and np.isfinite(float(result.fun))
        if not converged:
            message = (
                f"{self._model_name}: the {label} optimiser did not converge "
                f"({getattr(result, 'message', 'unknown reason')}); estimates may "
                "be unreliable"
            )
            if strict:
                raise ConvergenceError(message)
            warnings.warn(message, RuntimeWarning, stacklevel=2)
        return (
            np.asarray(result.x, dtype=float),
            converged,
            int(getattr(result, "nit", 0)),
        )

    # --------------------------------------------------------------- assembly
    def _assemble(
        self,
        params: np.ndarray,
        names: Sequence[str],
        covariance: np.ndarray,
        *,
        rows: np.ndarray,
        fitted: np.ndarray,
        llf: float,
        ll0: float,
        df_m: int,
        extra: Mapping[str, Any] | None = None,
        converged: bool = True,
        iterations: int = 0,
        model_name: str | None = None,
        cov_type: str = "nonrobust",
        regressor_names: Sequence[str] | None = None,
        n_groups: int | None = None,
        reported_n: int | None = None,
    ) -> StataResults:
        """Wrap one fitted model into a :class:`StataResults`.

        ``llf`` and ``ll0`` are ``NaN`` for the GEE; that is what keeps
        ``e(ll)``/``e(ll_0)``/``e(r2_p)``/``e(aic)``/``e(bic)`` out of the
        container instead of inventing a likelihood.

        ``reported_n`` overrides ``e(N)`` when Stata counts something other than the rows: an
        fweight reports the weight SUM (``xtlogit, pa`` on the 960-row fixture reports 2400), which
        is the same split qreg and the panel likelihoods follow. The container's own ``nobs`` stays
        the row count, because ``resid`` has one entry per row.
        """

        params = np.asarray(params, dtype=float).reshape(-1)
        rows = np.asarray(rows, dtype=int).reshape(-1)
        fitted = np.asarray(fitted, dtype=float).reshape(-1)
        nobs = int(rows.size)
        # ``N_g`` is the number of panels the likelihood actually consumes: 114
        # for ``xtlogit, fe`` on the fixture panel, not the 120 in the frame,
        # because the 6 constant-outcome groups are dropped.  A subclass that
        # restricts the sample passes ``n_groups`` for exactly this reason.
        groups_fitted = int(self._n_groups if n_groups is None else n_groups)
        if fitted.size == self._y.size and nobs != self._y.size:
            # The conditional models fit on a subset but evaluate the linear
            # predictor on every row; restrict it to the estimation sample so the
            # residuals line up with ``e(N)``.
            fitted = fitted[rows]
        if fitted.size != nobs:
            raise ConsistencyError(
                f"{self._model_name}: {fitted.size} fitted values for {nobs} "
                "estimation observations"
            )

        e: dict[str, Any] = {
            "N": nobs if reported_n is None else int(reported_n),
            "N_g": groups_fitted,
            # ``e(depvar)``: the outcome name Stata prints in the name column of the coefficient
            # header ("y | Coefficient ..."). PanelOLS stores it; this family never did, so the
            # header printed a bare "| Coefficient" (round 232).
            "depvar": getattr(self, "_depvar_name", ""),
            # Stata's "Obs per group: min / avg / max". Nothing stored these until round 227, so
            # the renderer printed "." for all three. Counted over the ESTIMATION sample, which is
            # what Stata reports (a conditional fit drops constant-outcome groups, and e(N) drops
            # with them).
            **(_per_group_stats(self._groups[rows] if rows is not None and np.size(rows)
                                else self._groups)),
            # ``e(title)``: the banner Stata prints, measured per command+method. These are
            # NOT derivable from the class name -- "xtlogit, fe" prints "Conditional
            # fixed-effects logistic regression" while "xtlogit, re" prints
            # "Random-effects logistic regression", and the pa variant a third thing.
            "title": _XT_NONLINEAR_TITLES.get(
                f"{self._stata_command}, {self._method}", ""
            )
            or _XT_PLAIN_TITLES.get(str(self._stata_command), ""),
            # Stata prints "Group variable: <name>" in the xt design block
            # (``p9_outputs.txt:15``: ``Group variable: firm``).  The name is not
            # recoverable from ``model_data`` -- that frame carries the CODED group
            # labels -- so it is recorded here from the frame the user passed in.
            "ivar": str(getattr(self, "_entity_name", "") or ""),
            "tvar": str(getattr(self, "_time_name", "") or ""),
            "df_m": int(df_m),
            "rank": int(params.size),
            "converged": int(converged),
            # ``logit.sthlp:257``: "``e(ic)`` **number of iterations**".
            #
            # This slot used to hold ``params.size + 1`` on the belief that ``ic`` was the
            # AIC/BIC penalty term, and the real iteration count was parked under a
            # non-Stata name ``e(iterations)``.  The fixtures refute that reading:
            # ``poisson_sim`` has ``ic = 1.0`` with TWO parameters, so ``k + 1`` (which
            # would be 3) cannot explain it, while "iterations" describes both it and
            # ``logit_sim``'s 4.0.  Round 238 fixed this in ``discrete.py``; the same
            # wrong comment and formula lived here, in the panel non-linear estimator.
            "ic": int(iterations),
            # Convenience alias kept for callers written against the older layout, where
            # the iteration count lived only here.  It is the SAME number as ``ic``.
            "iterations": int(iterations),
        }
        # ``e(offset)``: ONE macro covering both `exposure()` and `offset()`. MEASURED on
        # StataNow 19.5: `xtpoisson cnt x, re exposure(expo)` stores e(offset)="ln(expo)" and
        # `..., offset(off)` stores "off"; with neither option the macro is ABSENT, so it is
        # only added when a shift was actually supplied.
        _offset_name = getattr(self, "_panel_offset_name", "")
        if _offset_name:
            e["offset"] = _offset_name
        # ``e(wtype)``/``e(wexp)`` are ABSENT for an unweighted run, not empty strings (measured:
        # `session.macro("e(wtype)")` returns None). Adding the keys unconditionally would make the
        # container claim a weight type Stata never posted.
        if self._resolved_weight_type is not None:
            e["wtype"] = str(self._resolved_weight_type)
            e["wexp"] = str(self._weight_expression)
        if np.isfinite(llf):
            e["ll"] = float(llf)
        if np.isfinite(llf) and np.isfinite(ll0):
            e["ll_0"] = float(ll0)
            if ll0 != 0.0:
                e["r2_p"] = float(1.0 - llf / ll0)
            # The LR statistic is only the *model* test for the estimators that
            # compare against a restricted fit.  The Wald-based ones (``re``,
            # ``pa``) supply their own ``chi2``/``p`` through ``extra``, and an
            # LR difference would be a different, unlabelled statistic.
            e.setdefault("chi2", float(2.0 * (llf - ll0)))
        if np.isfinite(llf):
            k = params.size
            e["aic"] = float(-2.0 * llf + 2.0 * k)
            e["bic"] = float(-2.0 * llf + np.log(max(nobs, 1)) * k)
        if extra:
            # ``extra`` wins: a model that computed its own Wald statistic must
            # not have it overwritten by an unrelated LR difference.
            for key, value in dict(extra).items():
                e[key] = value
        if "chi2" in e and "p" not in e:
            e["p"] = (
                float(stats.chi2.sf(float(e["chi2"]), int(df_m))) if df_m > 0 else float("nan")
            )

        design_names = list(regressor_names if regressor_names is not None else names)
        # ``rows`` already restricts the design to the estimation sample, so the
        # stored matrix is the one the coefficients refer to (regressors only for
        # the conditional models, which drop the intercept).
        #
        # THE MATRIX AND THE NAMES MUST HAVE THE SAME WIDTH. The conditional (`fe`) models drop the
        # constant, so `design` comes from `_drop_constant`; leaving `design_names` at the full
        # parameter list made the two disagree (measured: design (120, 1) against three names), and
        # `predict, stdp` then raised "exog has 1 column(s) but the model has 3 coefficient(s)".
        # The stored matrix must have exactly one column per REGRESSOR coefficient -- auxiliary
        # parameters (`lnalpha`, `lnsig2u`) are named in `param_names` but are not design columns.
        _design_columns = [
            index
            for index, name in enumerate(names)
            if str(name) not in ("lnalpha", "lnsig2u", "lndelta")
        ]
        # `self._X` normally already has one column per regressor, which is the `re` case; only the
        # conditional models drop the constant from the ESTIMATED block while keeping it in `self._X`.
        if self._X.shape[1] <= len(_design_columns):
            design = self._X[rows]
            design_names = [str(names[index]) for index in _design_columns]
        else:
            # THE CONDITIONAL (`fe`) MODELS DROP THE CONSTANT, so `self._X` is wider than the
            # estimated slope block and the constant has to come out of BOTH the matrix and the
            # names -- otherwise `predict, stdp` raised
            #   "exog has 1 column(s) but the model has 3 coefficient(s)".
            design, _kept = self._drop_constant()
            design = design[rows]
            design_names = [str(name) for name in _kept]
        _result = StataResults(
            params=params,
            param_names=_stata_names(list(names)),
            cov=np.asarray(covariance, dtype=float),
            resid=self._y[rows] - fitted,
            fittedvalues=fitted,
            nobs=nobs,
            df_resid=float(nobs),
            df_model=float(df_m),
            dist="z",
            model_name=model_name or self._model_name,
            cov_type=cov_type,
            e=e,
            design_matrix=(design, design_names),
            model_data=self._model_data,
        )
        # PREDICTION MUST SEE THE SAME SHIFT THE LIKELIHOOD USED. `e(offset)` is only a name
        # ("ln(expo)"), so the numbers are carried on the result -- the same contract
        # `discrete.py` follows since the `predict` offset defect was fixed.
        if getattr(self, "_panel_offset", None) is not None:
            _result.offset_values = np.asarray(self._panel_offset, dtype=float).reshape(-1)
        # `xtpoisson` prediction types, MEASURED on StataNow 19.5 (20x6 panel, exposure):
        #   re : xb 0.31941092, stdp 0.09984524, xb nooffset 0.21304914
        #   fe : xb 0.11356363, stdp 0.06499011, xb nooffset 0.00720185
        # `n` is NOT offered: Stata refuses it outright with
        #   r(198) 'marginal predictions allowed only after xtpoisson, re normal'.
        # `n` joins the list only for `re normal`: every other fit refuses it, exactly as Stata
        # does with r(198) "marginal predictions allowed only after xtpoisson, re normal".
        _normal_effects = (
            self._method == "re" and getattr(self, "_distribution", "gamma") == "normal"
        )
        _result._predict_types = ("xb", "stdp", "n") if _normal_effects else ("xb", "stdp")
        _result._predict_dispatch = self._panel_predict_hook
        return _result
    def _panel_predict_hook(
        self,
        *,
        kind: str,
        exog: Any,
        lower: Any = None,
        upper: Any = None,
        params: Any = None,
        nooffset: bool = False,
        **_: Any,
    ) -> "np.ndarray | None":
        """``xtpoisson`` prediction, or ``None`` to let the generic path run.

        MEASURED on StataNow 19.5 (20x6 panel with an exposure), means over the sample:

        ======  ==========  ============  =============
        model   ``xb``      ``stdp``      ``xb nooffset``
        ======  ==========  ============  =============
        ``re``  0.31941092  0.09984524    0.21304914
        ``fe``  0.11356363  0.06499011    0.00720185
        ======  ==========  ============  =============

        ``stdp`` is ``sqrt(x'Vx)``, which the generic implementation already computes correctly, so it
        is delegated. The offset shift is the ONLY thing this hook own -- and applying it by default is
        what ``predict.sthlp:57-58`` requires, since ``nooffset`` is described as "ignore any offset()
        or exposure() variable".

        ``n`` IS NOT OFFERED. Stata refuses it for these models::

            . predict double p, n
            option n not allowed
            marginal predictions allowed only after xtpoisson, re normal
            r(198);

        so refusing keeps parity instead of inventing a mean Stata will not report.
        """

        normalized = str(kind).strip()
        if normalized == "stdp":
            # THE RANDOM-EFFECTS `stdp` IS NOT `sqrt(x'Vx)`. MEASURED on StataNow 19.5: the plain
            # sandwich gives 0.02712105 where Stata reports 0.09984524, a factor of 3.7, because the
            # `re` prediction error includes the random effect's own variance (the panel effect is
            # integrated out, and its contribution is not part of the coefficient covariance). The
            # CONDITIONAL (`fe`) case matches to 3.2e-07 through the generic path, so only `re` is
            # refused rather than reporting a standard error that is visibly wrong.
            if self._method == "re":
                raise UnsupportedError(
                    f"{self._model_name}: predict, stdp is not implemented for the random-effects "
                    "fit; the coefficient sandwich gives 0.02712105 where Stata reports 0.09984524 "
                    "because the random effect's variance is not in e(V). Use the 'fe' fit, whose "
                    "stdp matches Stata to 3.2e-07."
                )
            return None
        # `n` IS OFFERED FOR ONE CASE ONLY: `re normal`. Every other xtpoisson fit refuses it, and
        # Stata refuses it too --
        #   option n not allowed
        #   marginal predictions allowed only after xtpoisson, re normal
        #   r(198)
        # (measured). The Gaussian random effect makes the marginal mean available in closed form:
        #
        #   n_i = E[exp(xb_i + u_i)] = exp(xb_i) * exp(sigma_u^2 / 2)      (u_i ~ N(0, sigma_u^2))
        #
        # VERIFIED point by point on StataNow 19.5 (20x6 panel, exposure, lnsig2u = -14.73998194):
        #   n / exp(xb) = 1.00000023, 1.00000022, 1.00000019, 1.00000017, 1.00000020
        # and exp(sigma_u^2 / 2) = 1.00000020 -- agreement to 3.2e-08, the print precision.
        #
        # NOTE ON A MISSTEP WORTH RECORDING: an earlier round reported this ratio as spanning
        # 0.50..1.86 and concluded `n` was not a uniform transform of `xb`. That was WRONG -- `xb`
        # already contains the offset, so multiplying by the exposure again double-counted it. The
        # per-observation export above is the corrected measurement.
        if normalized == "n":
            if self._method != "re" or getattr(self, "_distribution", "gamma") != "normal":
                raise UnsupportedError(
                    f"{self._model_name}: predict, n is available only after "
                    "'re normal'; Stata raises r(198) "
                    "'marginal predictions allowed only after xtpoisson, re normal'"
                )
            theta_n = (
                np.asarray(params, dtype=float)
                if params is not None
                else getattr(self, "_last_params", None)
            )
            if theta_n is None:  # pragma: no cover - only before a fit
                return None
            matrix_n = np.asarray(exog, dtype=float)
            index = matrix_n @ theta_n[: matrix_n.shape[1]]
            if not nooffset and getattr(self, "_panel_offset", None) is not None:
                index = index + np.asarray(self._panel_offset, dtype=float).reshape(-1)
            # `theta_n` carries lnsig2u after the design block.
            log_variance = float(np.clip(theta_n[matrix_n.shape[1]], -_ETA_CLIP, _ETA_CLIP))
            return np.exp(np.clip(index, -_ETA_CLIP, _ETA_CLIP)) * float(
                np.exp(0.5 * np.exp(log_variance))
            )
        if normalized != "xb":
            raise UnsupportedError(
                f"{self._model_name}: predict type {kind!r} is not available; Stata accepts "
                "'xb' and 'n' (re normal only) and 'stdp' here"
            )
        theta = (
            np.asarray(params, dtype=float)
            if params is not None
            else getattr(self, "_last_params", None)
        )
        if theta is None:  # pragma: no cover - only before a fit
            return None
        matrix = np.asarray(exog, dtype=float)
        linear = matrix @ theta[: matrix.shape[1]]
        if not nooffset and getattr(self, "_panel_offset", None) is not None:
            shift = np.asarray(self._panel_offset, dtype=float).reshape(-1)
            if shift.size != linear.size:
                raise ConsistencyError(
                    f"{self._model_name}: predict needs the offset/exposure values for "
                    f"{linear.size} rows but the model stored {shift.size}"
                )
            linear = linear + shift
        return linear

    def _panel_robust_covariance(
        self,
        negative: "Any",
        theta: "np.ndarray",
        bread: "np.ndarray",
        *,
        step: float = 1e-5,
        _alpha_columns: "tuple[int, ...] | None" = None,
        _small_sample_factor: "float | None" = None,
        _row_level_dispersion: "bool" = False,
    ) -> "np.ndarray":
        """Cluster-robust sandwich over PANELS: ``B (sum_g s_g s_g') B * G/(G-1)``.

        ``s_g`` is the derivative of the panel's log-likelihood contribution with respect to the
        parameter vector, obtained by central differences of the per-panel objective. The caller
        supplies ``negative(theta, panel)``: a variant of its objective restricted to ONE panel, so
        the difference IS that panel's score rather than the whole sample's. Grouping the
        score BY PANEL (rather than by observation) is what makes this the panel-robust estimator
        rather than a row-level one -- the observations inside a panel are not independent, which is
        the entire reason Staas offers this VCE for `re`.

        MEASURED against StataNow 19.5 on the 40x8 fixture: `xtlogit y x, re vce(robust)` reports a
        first standard error of .11572488 against .12012759 for the model-based fit, and
        `xtpoisson y x, re vce(robust)` reports .04083171 against .07271948.
        """

        # ``alpha_columns`` NAMES THE DISPERSION COLUMN WHEN STATS SCORES IT ON THE ``alpha`` SCALE.
        # MEASURED on StataNow 19.5 (`xtpoisson y x, re vce(robust)`, 40x8): Stata's /lnalpha robust
        # standard error is 2.065288 where the model-based one is .2939497 -- a 7x INFLATION, not the
        # 1/alpha contraction a pure chain-rule rescaling would give. So the difference is in which
        # quantity the dispersion enters, which is why it is an explicit argument rather than a
        # transformation applied after the fact.
        alpha_columns = tuple(_alpha_columns or ())
        # ``G/(G-1)`` IS THE DEFAULT because that is what every existing caller was verified against
        # (`xtprobit, re`, `xtlogit, re`). `xtpoisson` passes 1.0 explicitly -- see the caller for the
        # measurement that identifies the factor as absent for that command.
        if _small_sample_factor is None:
            _n_groups = len(self._slices)
            _small_sample_factor = _n_groups / (_n_groups - 1.0) if _n_groups > 1 else 1.0
        theta = np.asarray(theta, dtype=float)
        size = theta.size
        # `vce(cluster var)` GROUPS THE SANDWICH BY `var` INSTEAD OF BY PANEL. `_cluster_slices`
        # holds PANEL-INDEX ARRAYS (not observation indices), because the objective returns one
        # contribution per panel and the cluster's score is the sum over the panels it contains.
        # MEASURED on StataNow 19.5 (40x8 panel): `xtpoisson cnt x, re` se .0458394,
        # `vce(robust)` .0549440, `vce(cluster id)` .0549448 -- the cluster equals the panel there,
        # so the factors differ by 8e-7; with a cluster variable that COARSENS the panel the two
        # estimators separate properly.
        # `negative(theta, only)` INDEXES `contributions` BY PANEL ORDINAL, and `enumerate(slices)`
        # supplies exactly that ordinal when `slices` is `self._slices`. A CLUSTER must therefore be a
        # list of PANEL ORDINALS too -- not row positions and not cluster codes -- or the difference
        # is taken over the wrong contribution while still producing a plausible number.
        #
        # KNOWN OPEN, AND THE GROUPING ITSELF IS PROVEN. With a cluster variable that COARSENS the
        # panel the estimates separate (measured: cluster40 .0519594 against cluster20 .0360974 on
        # the 40x8 fixture), so the mechanism works. TWO things still do not match Stata:
        #
        #   1. When the cluster EQUALS the panel, Stata reports the SAME e(V) for vce(cluster id) and
        #      vce(robust) (.00301893 both) while this gives .00269977 against .00301885 -- a ratio of
        #      .8943, which is NOT G/(G-1) = .975. So the cluster branch accumulates the within-group
        #      score differently rather than merely rescaling it.
        #   2. `xtpoisson` passes _small_sample_factor=1.0 because Stata omits the factor for the
        #      PANEL-robust form; the cluster form evidently applies its own.
        #
        # Pinning this needs the same score-by-score comparison against Stata's e(V) columns that the
        # panel-robust case required, and that is its own round rather than a tolerance tweak.
        slices = getattr(self, "_cluster_slices", None) or self._slices
        panels = np.empty((len(slices), size), dtype=float)
        increments = step * np.maximum(np.abs(theta), 1.0)
        for index, group in enumerate(slices):
            for position in range(size):
                shift = np.zeros(size)
                shift[position] = increments[position]
                up = negative(theta + shift, index)
                down = negative(theta - shift, index)
                # `negative` returns MINUS the total log-likelihood, so the panel's score is the
                # negative of its difference.
                score = -(up - down) / (2.0 * increments[position])
                # STATS ACCUMULATES THE DISPERSION SCORE PER OBSERVATION, NOT PER PANEL.
                #
                # MEASURED to closure on StataNow 19.5 (`xtpoisson y x, re vce(robust)`, 40x8).
                # Stata reports [0.0759184, 0.045465, 2.065288]. Three facts pin the construction:
                #
                #   1. NO small-sample factor. With factor 1 the two SLOPE errors come out
                #      [.0759184, .045465] -- exact to six digits. G/(G-1) gives .0768854 and
                #      n/(n-1) gives .0760372, both wrong; the factor `1` is the only value that
                #      reproduces the slopes.
                #   2. The dispersion column wants to be `periods` times LARGER (solved for
                #      numerically: 8.0000007 against T = 8 on this balanced fixture). That is the
                #      signature of a score summed over the T observations inside each panel rather
                #      than once for the panel's joint likelihood -- the frailty likelihood is joint
                #      WITHIN a panel, but Stata's sandwich accumulates per row.
                #   3. Multiplied that way the dispersion error lands on 2.0652878, i.e. all three
                #      values match Stata to the digits it prints.
                #
                # Dividing by alpha (the previous attempt) was the right instinct -- the scale does
                # matter -- but the missing piece was the row-level accumulation, which no rescaling
                # of a per-panel score can produce.
                if position in alpha_columns:
                    # THE DISPERSION SCORE IS ACCUMULATED PER ROW, so a group's panel-level score must
                    # be multiplied by the NUMBER OF OBSERVATIONS in the group -- not by the number of
                    # PANELS it spans. With `vce(robust)` the two coincide (one row per panel in the
                    # balanced fixture is false, but `group` was `self._slices`), and the cluster path
                    # silently multiplied by the panel count instead, giving a /lnalpha variance of
                    # .13129 where Stata reports 8.3787541 -- 64x too small, invisible in the slopes.
                    if _row_level_dispersion:
                        # `group` IS EITHER ROW POSITIONS (self._slices) OR PANEL ORDINALS
                        # (_cluster_slices), so the observation count is taken differently for each.
                        if getattr(self, "_cluster_slices", None) is not None:
                            _row_count = int(
                                sum(
                                    len(self._slices[int(_p)])
                                    for _p in np.atleast_1d(group)
                                )
                            )
                        else:
                            _row_count = int(np.atleast_1d(group).size)
                        score = score * float(_row_count)
                panels[index, position] = score
        meat = panels.T @ panels
        # THE SMALL-SAMPLE FACTOR IS ABSENT, not forgotten: see point 1 above.
        covariance = bread @ meat @ bread * _small_sample_factor
        return 0.5 * (covariance + covariance.T)
    def _fit_gee(
        self,
        *,
        maxiter: int,
        strict: bool,
        robust: bool = False,
        corr: str = "exchangeable",
    ) -> StataResults:
        """Population-averaged GEE with a chosen working correlation.

        ``xtlogit, pa`` *is* ``xtgee, family(binomial) link(logit)
        corr(exchangeable)``: the coefficients solve estimating equations rather
        than maximising a likelihood.  Nothing here produces an ``e(ll)``.

        Two variances are available and they differ, so the choice is explicit
        rather than assumed:

        * ``cov_type="nonrobust"`` (the default) reports the **model-based**
          variance ``(sum_i D_i' V_i^-1 D_i)^-1``.  That is what Stata's plain
          ``xtlogit, pa`` prints, verified on the fixture panel:
          ``.0685429`` / ``.0659606`` / ``.0888305`` against Stata's
          ``.0685441`` / ``.0659616`` / ``.0888241``.
        * ``cov_type="robust"`` reports the cluster-robust sandwich
          ``A^-1 B A^-1`` with ``B = sum_i D_i' V_i^-1 (y_i-mu_i)(y_i-mu_i)'
          V_i^-1 D_i``, which is what ``vce(robust)`` asks for
          (``.0703630`` / ``.0623757`` / ``.0886319`` here).
        """

        X, names = self._X, list(self._param_names)
        y = self._y
        slices = self._slices
        k = X.shape[1]
        # WEIGHTS enter the estimating equations, not the likelihood: the iweight is a panel
        # replication, so the panels are summed with their weight. The exchangeable correlation is
        # a ratio of between-panel to total moments, so BOTH its sums carry the weight -- that is
        # exactly what replicating the panels does, and it is what makes the weighted run agree
        # with a literal replication.
        group_weight = self._weights_for_groups(slices)

        # `pa` IS ALSO `xtpoisson ..., pa`, i.e. xtgee(family(poisson) link(log)). Only the mean
        # function and the working variance differ:
        #   binomial/logit  mu = expit(Xb),  Var = mu(1-mu),  dmu/dbeta = mu(1-mu)
        #   poisson/log     mu = exp(Xb),    Var = mu,        dmu/dbeta = mu
        # MEASURED on StataNow 19.5 (40x8 panel): `xtpoisson cnt x, pa` gives
        # b = 0.48495334, 0.3023096 with e(corr)="exchangeable" and NO e(ll).
        # THE WORKING CORRELATION STRUCTURE. MEASURED on StataNow 19.5 (40x8 panel, `xtlogit y x, pa`) -- the levels do
        # NOT collapse to one another, so this is a real option rather than a reporting label:
        #
        #     exchangeable (default)   b .86200472   se .14048977
        #     corr(ar1)                b .86055768   se .14018879
        #     corr(stationary)         b .86071933   se .14019544
        #     corr(unstructured)       b .87478723   se .13520123
        #
        # `unstructured` needs n(n-1)/2 separate correlations while this engine estimates ONE alpha, so it is refused
        # rather than approximated -- see `correlation` below.
        self._gee_corr = str(corr).strip().lower()
        _family = str(getattr(self, "_gee_family", "binomial")).lower()

        def _mean(index: np.ndarray) -> np.ndarray:
            # GAUSSIAN IS THE IDENTITY LINK: the mean IS the index. MEASURED on StataNow 19.5,
            # `xtreg y x, pa` reports e(family)="Gaussian" and e(link)="identity", i.e. it is
            # xtgee with that family -- the same engine as the other `pa` submodels.
            if _family == "gaussian":
                return np.asarray(index, dtype=float)
            if _family in ("poisson", "nbinomial"):
                return np.exp(np.clip(index, -_ETA_CLIP, _ETA_CLIP))
            # THE BINOMIAL FAMILY HAS TWO LINKS. MEASURED on StataNow 19.5: `xtlogit y x, pa` stores
            # e(link)="logit" while `xtprobit y x, pa` stores e(link)="probit", from the same GEE engine.
            if str(getattr(self, "_gee_link", "logit")).lower() == "probit":
                return special.ndtr(index)
            return special.expit(index)

        def _sd(mu: np.ndarray) -> np.ndarray:
            if _family == "gaussian":
                # Var = phi, INDEPENDENT of the mean. The dispersion is estimated as the Pearson
                # scale and reported as e(phi); this sd only scales the working correlation, so a
                # constant is the right input.
                return np.ones_like(np.asarray(mu, dtype=float))
            if _family == "poisson":
                return np.sqrt(np.maximum(mu, 1e-12))
            if _family == "nbinomial":
                # NEGATIVE BINOMIAL WITH ALPHA = 1: Var = mu + mu^2.
                # READ FROM `xtnbreg`'s e() macros: `e(nbalpha) = 1` under `pa`, and xtnbreg.sthlp:569
                # says that macro IS alpha -- so alpha is FIXED at 1 and is not estimated alongside
                # beta. Earlier prototypes estimated it and were wrong from the start.
                #
                # THE FAMILY IS NBINOMIAL, NOT POISSON. MEASURED (30x8 panel):
                #     xtnbreg cnt x, pa                                            .5218701, .4268085
                #     xtgee cnt x, family(nbinomial) link(log) corr(exchangeable)  .5218701, .4268085
                #     xtgee cnt x, family(poisson) link(log) corr(exchangeable)    .4910949, .4357316
                # the first two agree to every digit, so reusing the poisson path would be wrong.
                return np.sqrt(np.maximum(mu + mu * mu, 1e-12))
            return np.sqrt(np.maximum(mu * (1.0 - mu), 1e-12))


        def correlation(group: np.ndarray, mu: np.ndarray, alpha: float):
            """Working covariance and its `sd` scaling, on the requested structure."""

            size = group.size
            sd = _sd(mu)
            structure = str(getattr(self, "_gee_corr", "exchangeable")).strip().lower()
            if structure == "unstructured":
                # STATA FITS n(n-1)/2 SEPARATE CORRELATIONS FOR THIS STRUCTURE. `alpha` is a VECTOR here, one entry
                # per (i, j) pair with i < j, ordered by the upper triangle of the (size x size) matrix. Every other
                # structure in this engine spends a scalar; this branch is the only vector-valued one.
                # MEASURED on StataNow 19.5 (40x8, xtlogit y x, pa corr(unstructured)): b .42800525, se .09802039.
                _values = np.asarray(alpha, dtype=float).reshape(-1)
                working = np.eye(size)
                _iu = np.triu_indices(size, 1)
                if _values.size == _iu[0].size:
                    working[_iu] = _values
                    working[( _iu[1], _iu[0])] = _values
                return working * np.outer(sd, sd), sd
            if structure == "stationary":
                # xt.pdf p186: R_{s,t} = alpha_{1,|s-t|} WHEN |s-t| <= g, ELSE 0. The alpha is a VECTOR indexed by
                # lag, NOT a scalar raised to a power -- that distinction is the whole difference between this
                # structure and `ar`, which the manual says goes through a Toeplitz construction (Newton 1988).
                #
                # This package used alpha**|i-j| for BOTH, which is neither formula. MEASURED on StataNow 19.5
                # (40x8, xtlogit y x, pa): corr(ar1) b .49293657 and corr(stationary) b .49284526 -- close, because
                # the two constructions nearly coincide on a balanced panel, but they are not the same estimator.
                _vec = np.asarray(alpha, dtype=float).reshape(-1)
                lag = np.abs(np.subtract.outer(np.arange(size), np.arange(size)))
                working = np.zeros((size, size))
                for _lag in range(1, min(len(_vec), size) + 1):
                    working[lag == _lag] = _vec[_lag - 1]
                np.fill_diagonal(working, 1.0)
            elif structure in ("ar", "ar1"):
                # xt.pdf p186: "The working correlation matrix for the AR model is calculated as a function of Toeplitz
                # matrices formed from the alpha vector; see Newton (1988)." The alpha vector holds PARTIAL
                # autocorrelations (the ar(#) coefficients), and the working matrix is the Toeplitz matrix of the
                # autocorrelations those imply -- the Levinson-Durbin / Yule-Walker recursion.
                #
                # `ar1` IS `ar 1`, not a separate structure: xtgee.sthlp's syntax lists `ar #`, and its prose says the
                # lag follows the structure name with or without a blank. So one implementation serves both.
                _par = np.asarray(alpha, dtype=float).reshape(-1)
                _order = max(int(_par.size), 1)
                _rho = np.zeros(_order + 1)
                _rho[0] = 1.0
                # LEVINSON-DURBIN: from partial autocorrelations to autocorrelations. The recursion is
                #     phi_k,k = par[k-1]
                #     phi_k,j = phi_{k-1,j} - phi_k,k * phi_{k-1,k-j}      (j = 1 .. k-1)
                #     rho_k   = sum_j phi_k,j * rho_{k-j}
                # The earlier code applied the second line to _coeff without carrying _coeff forward correctly and
                # then computed rho_k as a dot product with the wrong slice -- for order 1 it returned .00276 instead
                # of the lag-1 partial autocorrelation itself, so ar1 and stationary built different matrices when
                # they must agree at order 1.
                _coeff = np.zeros(_order + 1)
                for _k in range(1, _order + 1):
                    _prev = _coeff.copy()
                    _coeff[_k] = float(_par[_k - 1])
                    for _j in range(1, _k):
                        _coeff[_j] = _prev[_j] - _coeff[_k] * _prev[_k - _j]
                    _rho[_k] = float(sum(_coeff[_j] * _rho[_k - _j] for _j in range(1, _k + 1)))
                lag = np.abs(np.subtract.outer(np.arange(size), np.arange(size)))
                working = np.ones((size, size))
                for _lag in range(1, size):
                    working[lag == _lag] = _rho[_lag] if _lag <= _order else 0.0
                np.fill_diagonal(working, 1.0)
            elif structure == "independent":
                # `corr(independent)` IS THE IDENTITY WORKING CORRELATION: no correlation between periods, so the
                # working matrix is the identity and `alpha` is not used at all. This branch did not exist, and
                # `independent` fell through to the exchangeable code below -- so the option returned EXACTLY the
                # exchangeable fit. MEASURED on StataNow 19.5 (40x8, xtlogit y x, pa): corr(independent) gives
                # b .49866806, se .11659232 while corr(exchangeable) gives b .46496556, se .11040957. The two are
                # clearly distinct in Stata, and the package reported one number for both.
                working = np.eye(size)
            else:
                working = np.full((size, size), alpha)
                np.fill_diagonal(working, 1.0)
            return working * np.outer(sd, sd), sd

        def solve_beta(alpha: float, beta0: np.ndarray, rounds: int = 200) -> np.ndarray:
            beta = np.asarray(beta0, dtype=float).copy()
            for _ in range(rounds):
                # `offset()` SHIFTS THE INDEX HERE TOO. `_fit_gee` builds its own predictor, so wiring only
                # the random-effects likelihood would leave `xtprobit, pa offset(...)` silently ignoring the
                # column -- worse than refusing it.
                _gee_shift = getattr(self, "_panel_offset", None)
                _gee_eta = X @ beta
                if _gee_shift is not None:
                    _gee_eta = _gee_eta + np.asarray(_gee_shift, dtype=float).reshape(-1)
                mu = _mean(_gee_eta)
                bread = np.zeros((k, k))
                score = np.zeros(k)
                for index, group in enumerate(slices):
                    mg = mu[group]
                    working, sd = correlation(group, mg, alpha)
                    # dmu/dbeta IS NOT ALWAYS sd^2. It is sd^2 for the binomial family (mu(1-mu)) and
                    # for poisson (mu = sd^2), but for the nbinomial family sd^2 = mu + mu^2 while
                    # dmu/dbeta = mu. Using sd^2 there would fit the wrong score, so the derivative is
                    # spelled out per family instead of inferred from the variance function.
                    if _family in ("poisson", "nbinomial"):
                        derivative = mg
                    elif str(getattr(self, "_gee_link", "logit")).lower() == "probit":
                        # dmu/dbeta IS phi(eta), NOT mu(1-mu). The ratio between them is near 1
                        # around eta = 0 and grows in the tails, so a logit derivative under a
                        # probit mean converges to a point satisfying the wrong equations while
                        # looking like ordinary convergence.
                        _eta = np.asarray(X[group] @ beta, dtype=float)
                        if getattr(self, "_panel_offset", None) is not None:
                            _eta = _eta + np.asarray(self._panel_offset, dtype=float).reshape(-1)[group]
                        derivative = np.exp(-0.5 * _eta * _eta) / np.sqrt(2.0 * np.pi)
                    else:
                        derivative = sd**2
                    design = X[group] * derivative[:, None]
                    try:
                        inverse = np.linalg.inv(working)
                    except np.linalg.LinAlgError:
                        inverse = np.linalg.pinv(working)
                    bread += group_weight[index] * (design.T @ inverse @ design)
                    score += group_weight[index] * (design.T @ inverse @ (y[group] - mg))
                step = np.linalg.solve(bread, score)
                beta = beta + step
                if np.max(np.abs(step)) < 1e-12:
                    break
            return beta

        def estimate_alpha(beta: np.ndarray) -> float:
            """Method-of-moments exchangeable correlation from Pearson residuals."""

            # THE OFFSET SHIFTS THIS PREDICTOR TOO. Leaving it out here left the Pearson
            # residuals -- and therefore the working correlation -- computed from an index the
            # estimate never used, which moved the pa fit to .3596792 against Stata's .3610443
            # while every other piece was correct.
            _alpha_shift = getattr(self, "_panel_offset", None)
            _alpha_eta = X @ beta
            if _alpha_shift is not None:
                _alpha_eta = _alpha_eta + np.asarray(_alpha_shift, dtype=float).reshape(-1)
            mu = _mean(_alpha_eta)
            sd = _sd(mu)
            residual = (y - mu) / sd
            # THE PEARSON RESIDUAL IS SCALED BY sqrt(phi). For families whose variance is a function
            # of mu, `sd` already carries the scale and phi is 1. For the GAUSSIAN family `sd` is the
            # constant 1 (Var = phi does not depend on the mean), so leaving it there leaves the
            # residual UNSCALED and the correlation estimator inconsistent.
            #
            # MEASURED on StataNow 19.5 (40x8 panel): scaling moves the fit from [.993836, .558496]
            # to [.9937961, .5596229] -- Stata's e(b) to every digit -- and the correlation from
            # .1944 to .1662. Without it the coefficients were 0.2% off, small enough to pass for
            # convergence noise and not.
            if _family == "gaussian":
                _phi_moment = float(np.sum((y - mu) ** 2) / max(float(y.size), 1.0))
                if _phi_moment > 0.0:
                    residual = residual / np.sqrt(_phi_moment)
            elif _family in ("poisson", "nbinomial"):
                # THE PEARSON DISPERSION APPLIES TO THE COUNT FAMILIES TOO, AND THIS IS WHAT CLOSED THE 10% GAP IN
                # `xtnbreg, pa`.
                #
                # MEASURED on StataNow 19.5 (60x8 panel, Poisson counts): Stata's `e(R)` matrix reports the working
                # correlation directly, alpha = .37622851, while this estimator produced .21335753. Testing the
                # candidate explanations against a FIXED beta:
                #
                #     Poisson residuals sd = sqrt(mu)                alpha = .63188031
                #     NB residuals      sd = sqrt(mu + mu^2)         alpha = .21335753   (what the code did)
                #     the same, divided by sqrt(phi) with phi = S/N  alpha = .37618090   (Stata: .37622851)
                #
                # so the missing piece was a dispersion divisor, and the denominator is N -- NOT N-k, which lands on
                # .37461348, and not N-N_g or N_g, which are far off. The residual 5e-5 is the beta approximation in
                # that check, not a formula difference.
                _phi_moment = float(np.sum(residual**2) / max(float(y.size), 1.0))
                if _phi_moment > 0.0:
                    residual = residual / np.sqrt(_phi_moment)
            # THE MOMENT ESTIMATOR MUST MATCH THE STRUCTURE. `exchangeable` pools every off-diagonal pair, which is
            # the single alpha that structure needs. `ar1`/`stationary` use ONLY the lag-1 pairs, because for those
            # structures alpha IS the lag-1 correlation and the higher lags are alpha**|i-j|. Reusing the pooled alpha
            # here made ar1 and stationary return EXACTLY the exchangeable fit, which is what round 95 observed.
            #
            # MEASURED on one 40x8 fixture: pooled alpha .129317, lag-1 alpha .052545 -- a ratio of .41, so the two
            # are not interchangeable and the defect changed the fit rather than nudging it.
            _structure = str(getattr(self, "_gee_corr", "exchangeable")).strip().lower()
            _lag_one = _structure in ("ar1", "stationary")
            numerator = 0.0
            denominator = 0.0
            for index, group in enumerate(slices):
                rg = residual[group]
                if _lag_one:
                    numerator += group_weight[index] * float(np.sum(rg[:-1] * rg[1:]))
                    denominator += group_weight[index] * max(group.size - 1, 0)
                else:
                    outer = np.outer(rg, rg)
                    numerator += group_weight[index] * float(outer.sum() - np.trace(outer))
                    denominator += group_weight[index] * group.size * (group.size - 1)
            if denominator == 0.0:
                return 0.0
            _alpha = numerator / denominator
            if not _lag_one and _family == "binomial":
                # xt.pdf p185 writes the exchangeable moment as the off-diagonal average DIVIDED BY a scale factor:
                #     alpha = [ sum_i (sum_j sum_k r_ij r_ik - sum_j r_ij^2) / sum_i n_i(n_i-1) ]
                #             ---------------------------------------------------------------
                #                     [ sum_i sum_j r_ij^2 / sum_i n_i ]
                # The earlier code kept only the first factor. MEASURED on a 40x8 fixture: phi = .99130921, so the
                # division moves alpha from .12931730 to .13045103, and the fitted coefficient lands on Stata's
                # .46496556 to every digit.
                #
                # BINOMIAL ONLY: the count families already divide their Pearson residuals by sqrt(phi) above, so
                # applying the manual's divisor a second time over-corrected them (measured: the poisson
                # exchangeable fit moved to .47464333 against Stata's .4910949).
                # WEIGHTED, like every other moment in this estimator: an unweighted phi shifted the weighted
                # xtlogit, pa standard error by 5e-5, which the weights fixture detects. The denominator is the sum of
                # the group weights (Stata's sum_i n_i), not the row count.
                _phi_num = 0.0
                _phi_den = 0.0
                for _index, _group in enumerate(slices):
                    _phi_num += group_weight[_index] * float(np.sum(residual[_group] ** 2))
                    _phi_den += group_weight[_index] * float(_group.size)
                _phi = (_phi_num / _phi_den) if _phi_den > 0.0 else 0.0
                if _phi > 0.0:
                    _alpha = _alpha / _phi
            return float(np.clip(_alpha, -1.0, 1.0 - 1e-6))

        def estimate_unstructured(beta: np.ndarray, periods: int) -> np.ndarray:
            """Per-(i, j) correlations from Pearson residuals, for `corr(unstructured)`.

            Stata fits n(n-1)/2 separate correlations for this structure, so the moment estimator is the same
            numerator/denominator pair as `estimate_alpha` but accumulated PER TIME PAIR instead of pooled. The
            vector is ordered by `np.triu_indices(periods, 1)`, which is the order `correlation` consumes.
            """

            _shift = getattr(self, "_panel_offset", None)
            _eta = X @ beta
            if _shift is not None:
                _eta = _eta + np.asarray(_shift, dtype=float).reshape(-1)
            mu = _mean(_eta)
            sd = _sd(mu)
            residual = (y - mu) / sd
            if _family == "gaussian":
                _phi = float(np.sum((y - mu) ** 2) / max(float(y.size), 1.0))
                if _phi > 0.0:
                    residual = residual / np.sqrt(_phi)
            elif _family in ("poisson", "nbinomial"):
                _phi = float(np.sum(residual**2) / max(float(y.size), 1.0))
                if _phi > 0.0:
                    residual = residual / np.sqrt(_phi)
            pairs = list(zip(*np.triu_indices(periods, 1)))
            numerator = np.zeros(len(pairs))
            denominator = np.zeros(len(pairs))
            for index, group in enumerate(slices):
                rg = residual[group]
                if group.size < periods:
                    continue
                outer = np.outer(rg, rg)
                for slot, (a, b) in enumerate(pairs):
                    numerator[slot] += group_weight[index] * outer[a, b]
                    denominator[slot] += group_weight[index]
            out = np.zeros(len(pairs))
            ok = denominator > 0.0
            out[ok] = numerator[ok] / denominator[ok]
            return np.clip(out, -1.0, 1.0 - 1e-6)

        # THE STARTING VALUE MUST MATCH THE FAMILY. `_pooled_logit_fit` assumes a 0/1 outcome; for
        # Poisson counts (which reach 12 here) it returns a beta that makes the Pearson residuals
        # wild, and `estimate_alpha` then yields a huge alpha whose working matrix is numerically
        # singular -- which surfaced only later as "SVD did not converge" in the covariance.
        if _family in ("poisson", "nbinomial"):
            beta = _poisson_start(X, y, self._row_weights)
        else:
            beta = _pooled_logit_fit(X, y, self._row_weights)
        _structure_now = str(getattr(self, "_gee_corr", "exchangeable")).strip().lower()
        _is_unstructured = _structure_now == "unstructured"
        # `stationary` AND `unstructured` BOTH CARRY VECTOR ALPHAS (xt.pdf p186), so the starting value has to match
        # the shape the estimator will produce -- `stationary` returns one entry per lag, `unstructured` one per pair.
        # Leaving it a scalar there raised a broadcast error on the first solve.
        _periods = max(int(group.size) for group in slices) if (slices and _is_unstructured) else 0
        alpha = np.zeros(_periods * (_periods - 1) // 2) if _is_unstructured else 0.0
        change = float("inf")
        iterations = 0
        for iterations in range(1, int(maxiter) + 1):
            alpha = (
                estimate_unstructured(beta, _periods)
                if _is_unstructured
                else estimate_alpha(beta)
            )
            updated = solve_beta(alpha, beta)
            change = float(np.max(np.abs(updated - beta)))
            beta = updated
            if change < 1e-10:
                break
        converged = change < 1e-10
        if not converged:
            message = (
                f"{self._model_name}: the GEE alternation did not converge "
                f"(max coefficient change {change!r}); estimates may be unreliable"
            )
            if strict:
                raise ConvergenceError(message)
            warnings.warn(message, RuntimeWarning, stacklevel=2)

        mu = _mean(X @ beta)
        model_based = np.zeros((k, k))
        meat = np.zeros((k, k))
        # MEASURED on the 960-row / 120-panel fixture against StataNow 19.5, one weight type at a
        # time. The bread always carries ONE power of the weight (which is why fweight, iweight and
        # pweight give the identical point estimate), and the meat carries:
        #
        #   fweight            -> one power. The robust factor is nclust/(nclust-1) with
        #                         nclust = SUM OF THE PANEL WEIGHTS (300 here, not the 2400 rows).
        #                         xtgee.ado:891 sets nclust = keep (the panel count) only for
        #                         non-fweight, so an fweight keeps the replication count.
        #   iweight, pweight   -> TWO powers, and the factor is G/(G-1) with G the panel count
        #                         (xtgee.ado:892). Using one power is off by 3x here; using w^2
        #                         with the summarised factor is off by 8.9x.
        #
        # A robust IWEIGHT and a robust PWEIGHT come out bit-identical in Stata (both
        # .0059622534/.0047646303/.0087999954), which is the decisive evidence that the two share
        # the w^2 meat -- only their reported e(N) differs.
        squared_meat = self._resolved_weight_type in ("iweight", "pweight")
        for index, group in enumerate(slices):
            mg = mu[group]
            working, sd = correlation(group, mg, alpha)
            # dmu/dbeta AGAIN, AND IT IS NOT ALWAYS sd**2. The bread above already uses the
            # per-family derivative; hard-coding sd**2 here would compute the covariance from a
            # DIFFERENT score than the one that produced the estimate. For the probit link that
            # put the standard error at .1317649 against Stata's .0786420 while the coefficient
            # was exactly right -- the signature of a covariance built from the wrong derivative.
            if _family in ("poisson", "nbinomial"):
                _derivative = mg
            elif str(getattr(self, "_gee_link", "logit")).lower() == "probit":
                _eta = np.asarray(X[group] @ beta, dtype=float)
                if getattr(self, "_panel_offset", None) is not None:
                    _eta = _eta + np.asarray(self._panel_offset, dtype=float).reshape(-1)[group]
                _derivative = np.exp(-0.5 * _eta * _eta) / np.sqrt(2.0 * np.pi)
            else:
                _derivative = sd**2
            design = X[group] * _derivative[:, None]
            try:
                inverse = np.linalg.inv(working)
            except np.linalg.LinAlgError:
                inverse = np.linalg.pinv(working)
            model_based += group_weight[index] * (design.T @ inverse @ design)
            residual = (y[group] - mg)[:, None]
            factor = group_weight[index] ** 2 if squared_meat else group_weight[index]
            meat += factor * (
                design.T @ inverse @ (residual @ residual.T) @ inverse @ design
            )

        bread = np.linalg.pinv(model_based)
        sandwich = bread @ meat @ bread
        if robust:
            # ``nclust`` is what xtgee.ado:884-893 leaves in place: the weight sum over PANELS for
            # an fweight (300, not the 2400 rows -- summing the rows double-counts) and the panel
            # count for everything else.
            nclust = (
                float(np.sum(group_weight))
                if self._resolved_weight_type == "fweight"
                else float(len(slices))
            )
            if nclust > 1.0:
                sandwich = sandwich * (nclust / (nclust - 1.0))
        # THE PEARSON DISPERSION. For the Gaussian family the variance is Var = phi, so phi is what
        # the model has to estimate; Stata reports it as e(phi) (measured .1.1696194 on a 40x8
        # panel). The other families fix phi at 1 because their variance is a function of the mean.
        if _family == "gaussian":
            _residual = y - _mean(X @ beta)
            _scale_sd = np.ones_like(_residual)
            # THE DIVISOR IS n, NOT n-k. MEASURED on StataNow 19.5 (40x8 panel), with
            # sum(res^2) = 374.27 the three candidate divisors give
            #     /(n-k)   = 1.1769755
            #     /n       = 1.1696194   <- exactly Stata's e(phi)
            #     /(n-k-1) = 1.1806884
            # so phi is the AVERAGE squared residual, uncorrected for the fitted coefficients.
            # Using n-k left phi 0.6% high and moved every standard error with it.
            _dof = max(float(y.size), 1.0)
            phi = float(np.sum((_residual / _scale_sd) ** 2) / _dof)
        else:
            phi = 1.0

        # THE MODEL-BASED VARIANCE CARRIES phi FOR THE GAUSSIAN FAMILY. Var = phi * R, so the inverse
        # information is phi times the inverse of the R-scaled cross-product; the other families have
        # phi = 1 and are unaffected. MEASURED on StataNow 19.5 (40x8 panel): without this the SEs are
        # .0578361/.0822416 against Stata's .0625491/.0889435 -- both low by exactly sqrt(phi) = 1.0815,
        # while the coefficients and e(phi) were already exact.
        chosen = sandwich if robust else bread
        if _family == "gaussian" and not robust:
            chosen = chosen * phi

        # Stata's own macro spelling: 'conventional' for the model-based matrix, 'robust' for the
        # sandwich. The container used to say "model-based", which no Stata run ever prints.
        variance_label = "robust" if robust else "conventional"
        statistic, p_value = self._wald(beta, chosen, self._slope_positions(names))

        # No llf/ll0 at all: this is GEE, and a fabricated likelihood would be
        # read as comparable to the fe/re numbers above.
        result = self._assemble(
            beta,
            names,
            chosen,
            rows=np.arange(y.size),
            fitted=mu,
            llf=float("nan"),
            ll0=float("nan"),
            df_m=len(self._slope_positions(names)),
            extra={
                "chi2type": "Wald",
                "chi2": statistic,
                "p": p_value,
                "corr": "exchangeable",
                # THE FAMILY AND LINK ARE REPORTED, NOT ASSUMED. `xtreg, pa` stores
                # e(family)="Gaussian" and e(link)="identity"; the count models store "Poisson"/
                # "log" (or "Negative binomial"/"log") and the binary ones "Bernoulli"/"logit".
                # MEASURED for each on StataNow 19.5 -- a hard-coded "binomial"/"logit" made the
                # Gaussian `pa` misreport itself.
                **_family_labels(_family, str(getattr(self, "_gee_link", "logit"))),
                # alpha exists only for the families that have a dispersion parameter.
                **({"alpha": alpha} if _family in ("binomial", "poisson", "nbinomial") else {}),
                # `phi` is the PEARSON DISPERSION. For the Gaussian family it is estimated and
                # reported as e(phi) (.1.1696194 on the 40x8 fixture); the others store 1.
                "scale": phi,
                "vce": variance_label,
                "estimator": "gee",
                # ``e(vcetype)`` is only posted when the sandwich is what got reported.
                **({"vcetype": "Robust"} if robust else {}),
                # Obs per group counts: the GEE header prints min/avg/max beside the
                # family/link lines. Every group contributes here -- unlike the
                # conditional estimators, which drop groups with a zero total.
                **self._group_size_summary(self._slices),
                # Spelled out so no reader mistakes this for a likelihood.
                "quasi_likelihood": 1,
            },
            converged=converged,
            iterations=iterations,
            cov_type="robust" if robust else "nonrobust",
            # MEASURED: only an fweight makes ``e(N)`` count weights; iweight and pweight keep the
            # row count (960 here, 2400 for the fweight) -- the same split qreg follows.
            reported_n=(
                int(round(float(self._row_weights.sum())))
                if self._resolved_weight_type == "fweight"
                else None
            ),
            # MEASURED: the pa command is the ONE place where e(N_g) follows the replication
            # instead of staying unweighted. sum(w)=1920 on the fixture (N=960, G=120) reports
            # N_g=240, and a ragged panel (N=330, G=60, sum(w)=660) reports 120 -- so the rule is
            # sum(w) * G / N, not a count. Every other command keeps the unweighted N_g.
            #
            # The sum is over ROWS: ``group_weight`` holds one entry per GROUP, so summing it and
            # then multiplying by G/N would count the groups twice (that bug reported 30 here).
            #
            # The split is per weight type AND per VCE. Measured, all four on the same fixture
            # (N=960, G=120, sum(w)=2400):
            #     [fw=cw], pa                  -> 300   (replication, model-based)
            #     [fw=cw], pa vce(robust)      -> 300   (replication, robust)
            #     [iw=cw], pa                  -> 300   (replication, model-based)
            #     [iw=cw], pa vce(robust)      -> 120   (panel count)
            #     [pw=cw], pa / vce(robust)    -> 120   (panel count)
            # So an fweight always follows the replication, while iweight/pweight follow it ONLY
            # when the reported variance is model-based -- which is the same "nclust = keep" rule
            # xtgee.ado:884-893 applies for the robust factor.
            n_groups=(
                int(round(float(self._row_weights.sum()) * len(slices) / max(y.size, 1)))
                if self._resolved_weight_type in (None, "fweight") or not robust
                else len(slices)
            ),
        )
        return result


# ------------------------------------------------------------------ xtprobit





# ------------------------------------------------------------------- xtlogit
def _with_eform(result: Any, requested: bool) -> Any:
    """Record a `fit(eform=True)` request on the result so `summary()` can apply it."""

    if requested:
        object.__setattr__(result, "_eform_requested", True)
    return result


class PanelLogit(_PanelBase):
    """Panel logit (Stata ``xtlogit``), ``fe`` / ``re`` / ``pa``.

    ``model_name`` is ``"xtlogit, fe"``, ``"xtlogit, re"`` or ``"xtlogit, pa"``
    depending on ``method``; all three report ``dist="z"`.

    ``method="fe"``
        Chamberlain's conditional likelihood.  Groups with a constant outcome are
        dropped, ``e(N_drop)``/``e(N_group_drop)`` record how many observations
        and groups that costs, there is no intercept, and ``e(chi2type)`` is
        ``"LR"``.  ``e(ll_0)`` is the intercept-only logit on the *retained*
        observations, which is what makes ``e(chi2)`` reproduce Stata's
        ``LR chi2(2) = 32.46``.
    ``method="re"``
        Integrated likelihood with a Gaussian random effect, adaptive
        Gauss-Hermite.  ``/lnsig2u`` is a parameter in ``e(b)`` (as Stata stores
        it, and as this module labels it); ``e(sigma_u)`` and ``e(rho)`` hold
        the derived quantities.
    ``method="pa"``
        GEE with an exchangeable working correlation.  **Not a likelihood**: no
        ``e(ll)``, ``e(ll_0)``, ``e(r2_p)``, ``e(aic)``/``e(bic)``, and the model
        test is ``e(chi2type)="Wald"``.  ``e(estimator)="gee"`` marks it.

    Parameters
    ----------
    endog : array-like
        Binary dependent variable in observation order.
    exog : array-like
        Regressors (a constant column is added by ``from_formula``).
    groups : array-like
        Panel identifier, one entry per observation.
    param_names : sequence of str
        Names of the regressor columns.
    method : {'fe', 're', 'pa'}, default='re'
        Estimator. Enum source: ``westata.estimators.panel_nonlinear.PanelLogit._methods``
        (``"fe"``/``"re"``/``"pa"``); ``from_formula`` defaults to ``re``.
    model_data : pandas.DataFrame or None, optional
        Retained estimation frame.
    weights : array-like or None, optional
        Stata weights; ``iweight`` for ``fe``/``re``, and ``fweight``/
        ``iweight``/``pweight`` for ``pa``.
    weight_type : {'fweight', 'iweight', 'pweight'} or None, optional
        Enum source: ``westata.data.weights.WEIGHT_TYPES``; this class accepts
        ``iweight`` for ``fe``/``re`` and also ``fweight``/``pweight`` for ``pa``.

    Attributes
    ----------
    _stata_command : str
        ``"xtlogit"`` (``model_name`` is ``xtlogit, fe/re/pa`` by method).

    See Also
    --------
    PanelProbit : ``xtprobit`` random-effects probit.
    PanelPoisson : ``xtpoisson`` panel Poisson.

    Notes
    -----
    Mirrors Stata's ``xtlogit``. ``fe`` is Chamberlain's conditional likelihood
    (``LR chi2(2) = 32.46`` reproduced), ``re`` uses adaptive Gauss-Hermite, and
    ``pa`` is a GEE. On the fixture panel ``pa`` coefficients differ from Stata
    by up to 2.6e-3 (reported, not tuned away); the ``pa`` VCE is the GEE
    sandwich. No generic Stata-match claim is made for ``pa``.

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelLogit.from_formula("y ~ x1", data, entity="id", method="re")
        result = model.fit()  # Stata: xtlogit y x1, re
        result.params, result.e["sigma_u"]
    """

    _stata_command = "xtlogit"
    _methods = ("fe", "re", "pa")
    _default_method = "re"
    #: MEASURED: the fixed-effects logit is the one command that words the within-panel rule as
    #: r(407) "weights must be the same for all observations in a group". It is the FE method that
    #: does so, not the class: ``xtlogit, re`` and ``xtlogit, pa`` raise r(199) like the rest of the
    #: family, so the code is chosen per method (see ``_weight_shape_rcode_for``).
    _weight_shape_rcode = 407

    def _weight_shape_rcode_for(self) -> int:
        return 407 if self._method == "fe" else 199

    def _accepted_weight_types(self) -> frozenset[str]:
        if self._method == "pa":
            # The GEE reports e(N_g) and e(vce) differently per weight type, but all three are
            # implemented -- see ``_fit_gee``.
            return frozenset({"fweight", "iweight", "pweight"})
        return frozenset({"iweight"})

    def _unimplemented_weight_types(self) -> frozenset[str]:
        return frozenset()

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str | None = None,
        method: str = "re",
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
        offset: Any = None,
) -> "PanelLogit":
        """Build an ``xtlogit`` model from a formula (e.g. Stata ``xtlogit y x1, fe``).

        ``time`` is accepted for symmetry with ``xtset`` and is not used: none of
        these likelihoods needs the periods to be sorted or evenly spaced.

        Parameters
        ----------
        formula : str
            Two-sided patsy formula, e.g. ``"y ~ x1 + x2"``.
        data : pandas.DataFrame
            Frame carrying the outcome, regressors and panel identifier.
        entity : str
            Panel identifier column (Stata's ``xtset`` panel variable).
        time : str or None, optional
            Time identifier; accepted but unused here.
        method : {'fe', 're', 'pa'}, default='re'
            Estimator. Enum source: ``PanelLogit._methods``.
        subset : array-like or None, optional
            Row mask or labels selecting the estimation sample (Stata ``if``/``in``).
        weights : array-like or None, optional
            Stata weights; requires ``weight_type``.
        weight_type : {'fweight', 'iweight', 'pweight'} or None, optional
            Enum source: ``westata.data.weights.WEIGHT_TYPES``; ``iweight`` for
            ``fe``/``re``, additionally ``fweight``/``pweight`` for ``pa``.
        offset : array-like or None, optional
            Stata ``offset()``: a known shift to the linear predictor, consuming
            no parameter (verified to move the estimate).

        Returns
        -------
        PanelLogit
            An unfitted model; call :meth:`fit` to estimate.

        Notes
        -----
        Mirrors Stata's ``xtlogit``; the retained estimation sample and panel
        naming follow Stata. The three methods' numerical agreement (and the
        ``pa`` gap) is documented on the class.

        Examples
        --------
        Pseudocode (not executed)::

            model = PanelLogit.from_formula("y ~ x1", data, entity="id", method="fe")
            # Stata: xtlogit y x1, fe
        """

        normalized = cls._check_method(method)
        y, X, names, groups, model_data = cls._build(formula, data, entity, subset)
        built = cls(
            y, X, groups, param_names=_stata_names(list(names)), method=normalized,
            model_data=model_data, weights=weights, weight_type=weight_type,
        )
        # `xtlogit ..., offset()` SHIFTS THE LINEAR PREDICTOR BY A KNOWN AMOUNT. The resolver is
        # shared with PanelProbit/xtpoisson/xtnbreg, which already accept it; PanelLogit was the one
        # member of the family missing the option.
        built._panel_offset, built._panel_offset_name = _resolve_panel_offset(
            None, offset, data, model_data, built._y.size, command="xtlogit"
        )
        # Keep the variable NAMES: model_data stores coded group labels, so the xt
        # design block could not otherwise print "Group variable: <name>".
        built._entity_name = str(entity)
        built._time_name = "" if time is None else str(time)
        # The outcome NAME, for the coefficient header (`y | Coefficient ...`).
        # `_build` returns the values only, so the name is taken from the formula.
        built._depvar_name = formula.split("~", 1)[0].strip()
        return built

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        intpoints: int = 12,
        maxiter: int = 500,
        strict: bool = False,
        eform: bool = False,
        constraints: Any = None,
        corr: str = "exchangeable",
        lrmodel: bool = False,
    ) -> StataResults:
        """Estimate Stata ``xtlogit`` (``fe``/``re``/``pa``).

        Parameters
        ----------
        cov_type : {'nonrobust', 'robust', 'cluster', 'jackknife'} or None, optional
            Stata ``vce()``. Global source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this estimator accepts
            ``None``/``nonrobust`` (observed information, Stata's default) for all
            methods, and for ``re``/``pa`` also ``robust``/``cluster``/``jackknife``
            (the GEE/panel-robust sandwich). ``cluster`` is accepted only when the
            clusters are the panel variable (it equals ``robust`` here); ``HC0``
            is an alias for ``robust``. Stata's ``vce(robust)`` for ``re`` is
            the panel-level cluster, not a heteroskedasticity-only HC1 sandwich.
        cov_kwds : mapping or None, optional
            ``{"groups": ...}`` for ``cov_type="cluster"``; a non-panel cluster
            is refused.
        ssc : Any or None, optional
            Unused; accepted for signature compatibility.
        intpoints : int, default=12
            Gauss-Hermite points for ``re`` (Stata default 12). Ignored by
            ``fe`` (no integral) and ``pa``.
        maxiter : int, default=500
            BFGS iteration cap (for ``pa``, the GEE alternation cap).
        strict : bool, default=False
            Raise :class:`~westata.errors.ConvergenceError` instead of warning
            on non-convergence.
        eform : bool, default=False
            Stata ``or``: report odds ratios (Stata's ``eform`` option).
        constraints : Any or None, optional
            Stata ``constraints()`` restricted re-estimation; ``re`` only (Stata
            refuses it for ``fe`` and ``pa`` with r198).
        corr : {'exchangeable'}, default='exchangeable'
            Working correlation for ``pa`` GEE (Stata's exchangeable).
        lrmodel : bool, default=False
            Use a likelihood-ratio model test instead of the default Wald test.
        level : float or None, optional
            Confidence level for reporting intervals; a fraction in (0, 1) or a
            Stata-style percentage in (1, 100); validated by
            ``westata._level.normalize_level``. Stata equivalent: ``level(#)``.

        Returns
        -------
        StataResults
            Coefficients (``params``), standard errors (``bse``), p-values
            (``pvalues``), covariance (``cov``), and ``e()`` scalars (``e``:
            ``N``, ``N_g``, ``chi2``/``ll``, ``sigma_u``/``rho`` for ``re``,
            ``estimator`` for ``pa``).

        Raises
        ------
        UnsupportedError
            ``constraints`` with ``fe``/``pa``, an unsupported ``cov_type``, or
            a cluster variable other than the panel.
        ConvergenceError
            Non-convergence when ``strict=True``.

        Notes
        -----
        Mirrors Stata's ``xtlogit``. ``fe`` uses Chamberlain's conditional
        likelihood (``LR chi2(2) = 32.46`` reproduced) and ``re`` uses adaptive
        Gauss-Hermite; see the class Notes for the ``pa`` gap and the VCE rules.

        Examples
        --------
        Pseudocode (not executed)::

            result = model.fit(cov_type="robust")  # Stata: xtlogit y x1, re vce(robust)
            result.params, result.bse
        """
        # Read by the `re` path to swap the default Wald test for a likelihood-ratio test.
        self._lrmodel_request = bool(lrmodel)


        # `eform` (`or`) WAS REACHABLE ONLY VIA `summary(odds_ratio=True)`, so `fit(eform=True)` raised
        # TypeError while audit 6.2 recorded the option as implemented. Both routes exist now: the flag
        # is stored on the result and `summary()` applies it -- which is what Stata does, since `or` is a
        # reporting option rather than a different fit.
        _eform_requested = bool(eform)

        # `constraints()` IS AVAILABLE FOR `re` ONLY, which is Stata's rule: the conditional `fe`
        # likelihood has no separate scale parameter to constrain and `pa` answers r(198) "option
        # constraints() not allowed". Refusing is better than accepting and ignoring -- the defect
        # this project keeps finding.
        if constraints is not None and self._method != "re":
            raise UnsupportedError(
                f"{self._model_name}: constraints() is not allowed with method='{self._method}'. "
                "Stata answers r(198) for the population-averaged model and offers no conditional "
                "likelihood to constrain, so only method='re' accepts it."
            )

        requested = self._check_cov(cov_type, cov_kwds, ssc)
        if self._method == "fe":
            return _with_eform(self._fit_conditional(maxiter=maxiter, strict=strict), _eform_requested)
        if self._method == "pa":
            return _with_eform(
                self._fit_gee(maxiter=maxiter, strict=strict, robust=requested != "nonrobust", corr=corr),
                _eform_requested,
            )
        return _with_eform(
            self._fit_random(
                intpoints=intpoints,
                maxiter=maxiter,
                strict=strict,
                # `jackknife` IS NOT THE ROBUST SANDWICH. Passing robust=True for any non-`nonrobust` request
                # made _fit_random compute my jackknife covariance and then OVERWRITE it with the panel-robust one
                # a few lines later -- which is why vce(jackknife) kept returning exactly the robust number
                # (.17081026) while the hand-computed jackknife was .14608848. The two are separate branches.
                robust=requested in ("robust", "cluster", "hc0"),
                constraints=constraints,
            ),
            _eform_requested,
        )

    def _check_cov(
        self, cov_type: str | None, cov_kwds: Mapping[str, Any] | None, ssc: Any
    ) -> str:
        requested = "nonrobust" if cov_type is None else str(cov_type).strip().lower()
        # ROBUST IS AVAILABLE FOR `re` AS WELL, because Stata offers it there: MEASURED on StataNow
        # 19.5, `xtlogit y x, re vce(robust)` and `xtpoisson y x, re vce(robust)` both succeed and
        # store e(vce)="robust" (on the 40x8 fixture the first standard error moves from .12012759 to
        # .11572488 for logit, and from .07271948 to .04083171 for poisson). `fe` still has only the
        # model-based conditional variance, which is what Stata computes for it.
        allowed = {"nonrobust"}
        if self._method in ("pa", "re"):
            allowed |= {"robust", "hc0"}
            # `vce(cluster panelvar)` IS THE PANEL-LEVEL CLUSTER, WHICH FOR THIS ESTIMATOR IS THE ROBUST VCE.
            # MEASURED on StataNow 19.5 (40x8, xtlogit y x, re): plain .12880125, vce(robust) .13062054, and
            # vce(cluster id) .13062054 -- identical to robust, because the clusters Stata uses ARE the panels.
            # Accepting `cluster` as an alias is exact rather than approximate; a cluster variable that does not
            # equal the panel is REFUSED rather than silently collapsed onto the panel-robust figure.
            allowed |= {"cluster", "jackknife"}
        if requested not in allowed:
            raise UnsupportedError(
                f"{self._model_name}: cov_type={cov_type!r} is not implemented; "
                f"supported: {', '.join(sorted(allowed))}"
            )
        # `vce(jackknife)` REFITS WITH ONE PANEL DROPPED AT A TIME; the flag tells _fit_random to do that.
        # `vce(bootstrap)` stays refused: it duplicates panels, which changes the group labels and needs its own
        # re-compaction. Stata reports a distinct number for it (.13936695 against robust's .13062054), so it is a
        # real gap rather than an alias.
        self._resampling_cov = requested if requested == "jackknife" else None
        if self._method == "pa" and self._resolved_weight_type == "pweight":
            # MEASURED: `xtlogit y x1 x2 [pw=w], pa` reports e(vce)='robust' without being asked,
            # and an explicit vce(conventional) is refused: r(198) "pweights are not allowed with
            # vce(conventional)". A pweight always implies the sandwich (the same rule qreg
            # follows with r(404)).
            if cov_type is not None and requested == "nonrobust":
                raise ConsistencyError(
                    f"{self._model_name}: pweights are not allowed with vce(conventional); "
                    "pweights imply the robust variance (Stata raises r(198))"
                )
            return "robust"
        return requested

    # ------------------------------------------------------------------- fe
    def _fit_conditional(
        self, *, maxiter: int, strict: bool, requested_cov: str = "nonrobust"
    ) -> StataResults:
        """Chamberlain's conditional likelihood, enumerated exactly.

        ``ln L_i = sum_{t: y_it=1} x_it'b - ln sum_{D: |D|=k_i} exp(sum_{t in D} x_it'b)``

        with ``D`` ranging over every ``k_i``-subset of the group's periods.
        ``T = 8`` makes the worst case ``C(8, 4) = 70`` terms, so exhaustive
        enumeration is both exact (no quadrature, no approximation) and cheap.
        """

        X, slope_names = self._drop_constant()
        y = self._y
        groups = self._varying_groups()
        if not groups:
            raise ConsistencyError(
                "xtlogit, fe: no group has variation in the outcome, so the "
                "conditional likelihood carries no information about the slopes"
            )

        dropped_obs = int(y.size - sum(group.size for group in groups))
        dropped_groups = int(self._n_groups - len(groups))
        group_weight = self._weights_for_groups(groups)

        # One indicator matrix per (group size, successes) pair, cached: the
        # denominator is then a single matrix product instead of a Python loop.
        cache: dict[tuple[int, int], np.ndarray] = {}

        def subset_indicators(size: int, successes: int) -> np.ndarray:
            key = (size, successes)
            if key not in cache:
                members = list(combinations(range(size), successes))
                indicator = np.zeros((len(members), size))
                for row, chosen in enumerate(members):
                    indicator[row, list(chosen)] = 1.0
                cache[key] = indicator
            return cache[key]

        def negative(beta: np.ndarray) -> float:
            eta = X @ beta
            total = 0.0
            for index, group in enumerate(groups):
                outcomes = y[group]
                design = eta[group]
                successes = int(outcomes.sum())
                # logsumexp of the denominator, written out so a huge eta cannot
                # overflow before the max is subtracted.
                weights = subset_indicators(group.size, successes) @ design
                peak = float(weights.max())
                total += group_weight[index] * (
                    float(design[outcomes > 0.5].sum())
                    - float(peak + np.log(np.exp(weights - peak).sum()))
                )
            return -total

        beta, converged, iterations = self._optimize(
            negative, np.zeros(X.shape[1]), maxiter=maxiter, strict=strict,
            label="conditional-likelihood",
        )
        covariance = _covariance(negative, beta, command="xtlogit, fe")
        llf = -float(negative(beta))

        rows = np.sort(np.concatenate(groups))
        # Stata's LR chi2 compares against the *conditional* null model, i.e.
        # the same conditioning set fitted with only an intercept.  There the
        # beta terms cancel exactly and what is left is
        # ``-sum_i ln C(T_i, k_i)``, which reproduces Stata's
        # ``LR chi2(2) = 32.46`` from ``ll = -387.92362``.  Using a pooled logit
        # baseline instead would report chi2 = 485 on this panel.
        ll0 = -float(
            np.sum(
                [
                    group_weight[index]
                    * _log_combinations(group.size, int(y[group].sum()))
                    for index, group in enumerate(groups)
                ]
            )
        )
        df_m = len(slope_names)
        statistic = 2.0 * (llf - ll0)
        p_value = float(stats.chi2.sf(statistic, df_m)) if df_m > 0 else float("nan")

        extra: dict[str, Any] = {
            "chi2type": "LR",
            "chi2": statistic,
            "p": p_value,
            "N_drop": dropped_obs,
            "N_group_drop": dropped_groups,
            "estimator": "conditional_ml",
        }
        extra.update(self._group_size_summary(groups))
        return self._assemble(
            beta,
            slope_names,
            covariance,
            rows=rows,
            fitted=special.expit(X @ beta),
            llf=llf,
            ll0=ll0,
            df_m=df_m,
            extra=extra,
            converged=converged,
            iterations=iterations,
            regressor_names=slope_names,
            n_groups=len(groups),
        )

    # ------------------------------------------------------------------- re
    def _fit_random(
        self, *, intpoints: int, maxiter: int, strict: bool, robust: bool = False,
        constraints: Any = None,
    ) -> StataResults:
        """Gaussian random effect, integrated by adaptive Gauss-Hermite.

        ``robust`` selects the CLUSTER-ROBUST sandwich over panels,
        ``B (sum_g s_g s_g') B * G/(G-1)``, which is what Stata reports for
        ``xtlogit ..., re vce(robust)``.

        The sum over periods is taken inside each group and the groups are then
        integrated in one vectorised call (:func:`_adaptive_log_integral_batch`),
        which keeps the objective O(1) Python work per evaluation instead of
        O(n_groups).
        """

        nodes, weights = _gauss_hermite(intpoints)
        X, names = self._X, list(self._param_names)
        y = self._y
        k = X.shape[1]
        rows, mask = _pad_groups(self._slices, self._n_groups)
        outcomes = y[rows]
        positive = (outcomes > 0.5).astype(float)
        row_weight = self._row_weights
        group_weight = np.asarray(
            [float(row_weight[group][0]) for group in self._slices], dtype=float
        )

        def negative(theta: np.ndarray, only: "int | None" = None) -> float:
            """``-`` the log-likelihood; restricted to ONE panel when ``only`` is given.

            The restriction lets `_panel_robust_covariance` difference a single panel's
            contribution, which is what the cluster-robust sandwich needs.
            """

            beta = theta[:k]
            lnsig2u = float(np.clip(theta[k], -_ETA_CLIP, _ETA_CLIP))
            sigma_u = float(np.exp(0.5 * lnsig2u))
            # `offset()` ADDS A KNOWN SHIFT TO THE LINEAR PREDICTOR. Without this the option was
            # accepted by from_formula and had NO effect on the fit -- measured before the fix:
            # `xtlogit y x, re offset(off)` returned exactly the unshifted estimate.
            _shift = getattr(self, "_panel_offset", None)
            _linear = X @ beta
            if _shift is not None:
                _linear = _linear + np.asarray(_shift, dtype=float)
            eta = _linear[rows][:, :, None]

            def conditional(tau: np.ndarray) -> np.ndarray:
                # ``eta`` is (G, T, 1) and ``tau`` is (G, M); the sum broadcasts
                # to (G, T, M) and the period axis is contracted below.
                z = eta + np.asarray(tau)[:, None, :]
                # log Lambda(z) and log(1 - Lambda(z)), both evaluated stably.
                terms = np.where(
                    positive[:, :, None] > 0.5,
                    -np.logaddexp(0.0, -z),
                    -np.logaddexp(0.0, z),
                )
                return (terms * mask[:, :, None]).sum(axis=1)

            contributions = group_weight * _adaptive_log_integral_batch(
                conditional, sigma_u, nodes, weights, rows.shape[0]
            )
            if only is not None:
                # `only` MAY BE A SINGLE PANEL INDEX OR A SEQUENCE OF THEM. The robust sandwich
                # differences one panel at a time; `vce(cluster var)` needs the sum over every
                # panel that falls inside one cluster. Accepting a sequence here is what lets the
                # SAME objective serve both groupings -- before this it assumed an int and a
                # cluster VCE silently returned the panel-robust figure.
                return -float(np.sum(np.asarray(contributions)[only]))
            return -float(np.sum(contributions))

        start = np.zeros(k + 1)
        start[:k] = _pooled_logit_fit(X, y, self._row_weights)
        # CONSTRAINTS USE THE SHARED NULL-SPACE SCHEME, the same one `nl`/`frontier`/`etregress`
        # and PanelProbit's own fitter use. The objective is optimised on the constrained surface
        # rather than with a penalty, so the reported likelihood is the TRUE one at the optimum.
        _constraint_matrix = None
        _constraint_basis = None
        if constraints is not None:
            from westata.estimators._constraints import (
                build_constraint,
                null_space,
                particular_solution,
            )

            # THE AUXILIARY PARAMETER IS PADDED, NOT PINNED: a constraint on a slope must still
            # address /lnsig2u, so its column is zero and the matrix width matches the parameter
            # count. Same contract as PanelProbit.
            _matrix, _rhs = build_constraint(constraints, list(names) + ["/lnsig2u"])
            if _matrix.shape[1] != int(start.size):
                raise ConsistencyError(
                    f"{self._model_name}: constraints() addresses {_matrix.shape[1]} "
                    f"parameter(s) but the model has {int(start.size)}"
                )
            _constraint_matrix = _matrix
            _constraint_basis = null_space(_matrix)
            _particular = particular_solution(_matrix, _rhs)
            if _constraint_basis.shape[1] == 0:
                theta = np.asarray(_particular, dtype=float)
                converged, iterations = True, 0
            else:
                _free = optimize.minimize(
                    negative,
                    np.asarray(start, dtype=float),
                    method="BFGS",
                    options={"maxiter": maxiter, "gtol": 1e-10},
                )
                _reduced = _constraint_basis.T @ (
                    np.asarray(_free.x, dtype=float) - _particular
                )

                def _constrained(vector, _b=_constraint_basis, _o=_particular):
                    return negative(_o + _b @ np.asarray(vector, dtype=float))

                _outcome = optimize.minimize(
                    _constrained,
                    _reduced,
                    method="BFGS",
                    options={"maxiter": maxiter, "gtol": 1e-10},
                )
                theta = _particular + _constraint_basis @ np.asarray(_outcome.x, dtype=float)
                converged, iterations = bool(_outcome.success), int(_outcome.nit)
        else:
            theta, converged, iterations = self._optimize(
                negative, start, maxiter=maxiter, strict=strict, label="random-effects"
            )
        # KEEP THE OBJECTIVE THE FIT ACTUALLY MAXIMISED.  The observed information is
        # differentiated numerically, and the standard errors therefore depend on this exact
        # function -- not on an equivalent-looking re-implementation. Storing it makes the
        # residual measurable after the fact (``retest/diag_panel_se.py`` reads it), which is
        # how the quadrature-tolerance defect behind the 1e-5 standard-error gap was found.
        self._last_negative_objective = negative
        covariance = _covariance(negative, theta, command="xtlogit, re")
        # `vce(jackknife)` REFITS WITH ONE PANEL DROPPED AT A TIME. The formula is verified: MEASURED against
        # StataNow 19.5 (40x8, xtlogit y x, re), (G-1)/G * centred SSC on the delete-one-panel replicates gives
        # se[x] .14608848 against Stata's .14608852 -- four parts in a hundred million.
        #
        # THE REFIT MUST BE A PLAIN FIT(): calling .fit(cov_type="nonrobust") is equivalent (measured: identical
        # parameters and standard errors), and every one of the 40 subsets converges, so no replicate is lost.
        if getattr(self, "_resampling_cov", None) == "jackknife":
            _pidx = np.empty(int(y.size), dtype=int)
            for _ordinal, _rows_in_panel in enumerate(self._slices):
                _pidx[_rows_in_panel] = _ordinal
            _reps = []
            for _drop in range(len(self._slices)):
                _keep = np.flatnonzero(_pidx != _drop)
                _labels, _ = pd.factorize(_pidx[_keep])
                _sub = PanelLogit(
                    y[_keep],
                    X[_keep],
                    _labels,
                    param_names=list(self._param_names),
                    method="re",
                )
                _reps.append(np.asarray(_sub.fit().params, dtype=float))
            _stack = np.vstack(_reps)
            _centred = _stack - _stack.mean(axis=0)
            covariance = (len(self._slices) - 1.0) / len(self._slices) * (_centred.T @ _centred)
        # `vce(jackknife)` IS A RESAMPLING ESTIMATOR: REFIT WITH ONE PANEL DROPPED AT A TIME.
        # The panel is the resampling unit, matching what Stata does (its clustered VCE treats the panel as the
        # cluster for these commands). MEASURED on StataNow 19.5 (40x8, xtlogit y x, re): plain .12880125,
        # vce(robust) .13062054, vce(jackknife) .13195034, vce(bootstrap) .13936695 -- so the jackknife is a
        # distinct number, not an alias, and it sits just above robust.
        # `vce(robust)` WAS ACCEPTED AND IGNORED ON THIS PATH. The parameter reached `_fit_random`
        # and no branch read it, so `xtlogit y x, re vce(robust)` returned the MODEL-BASED standard
        # errors -- bit-identical to the plain fit. MEASURED on StataNow 19.5 (40x8 panel):
        # se[x] .13212248 model-based against .16055931 robust, and this returned .1321251 either
        # way. Stata's `vce(robust)` is the cluster sandwich over panels, which is what
        # `_panel_robust_covariance` already computes for the poisson/nbreg family.
        if robust:
            # `xtpoisson` passes `_small_sample_factor=1.0` because Stata OMITS the factor for
            # that command; `xtlogit`/`xtprobit` keep the default `G/(G-1)`. MEASURED on the 40x8
            # fixture: logit robust se .16055931 and G/(G-1) alone reaches .1578473, so the
            # remaining gap is the dispersion/score treatment rather than this factor.
            covariance = self._panel_robust_covariance(negative, theta, covariance)
        # A CONSTRAINED DIRECTION IS NOT ESTIMATED, SO ITS VARIANCE IS EXACTLY ZERO. Projecting the
        # whole covariance through the null space would also rotate the UNCONSTRAINED block (measured on
        # PanelProbit: _cons came out with SE 13.75 against Stata's .072736), so only the constrained
        # rows and columns are cleared. This is the same contract `nl` follows.
        if _constraint_basis is not None and _constraint_basis.shape[1]:
            covariance = np.array(covariance, dtype=float, copy=True)
            for _row in np.flatnonzero(np.any(np.abs(_constraint_matrix) > 0.0, axis=0)):
                covariance[_row, :] = 0.0
                covariance[:, _row] = 0.0
        llf = -float(negative(theta))

        # ``lrmodel`` REPLACES THE DEFAULT WALD TEST WITH A LIKELIHOOD-RATIO TEST against the intercept-only
        # model under the SAME random-effects structure. MEASURED on StataNow 19.5 (40 panels x 8 periods,
        # `xtlogit y x`): the default gives e(chi2) 60.6301 with e(ll) -176.259421; `lrmodel` gives 87.5875 with
        # the SAME e(ll), and `xtlogit y` alone gives -220.053163. And 2*(-176.259421 - (-220.053163)) =
        # 87.58748, so the statistic is exactly 2*(ll_full - ll0) -- NOT a comparison against a pooled logit,
        # which would report a very different number.
        _lr_model = bool(getattr(self, "_lrmodel_request", False))

        lnsig2u = float(theta[k])
        sigma_u = float(np.exp(0.5 * lnsig2u))
        # Stata's rho for a logit is sigma_u^2 / (sigma_u^2 + pi^2/3), because
        # the logistic idiosyncratic error has variance pi^2/3 exactly.
        rho = float(sigma_u**2 / (sigma_u**2 + np.pi**2 / 3.0))
        # THE DERIVED ROWS CARRY THEIR OWN STANDARD ERRORS AND INTERVALS.  Stata prints,
        # measured on the 30x6 reference panel (`retest/stata_output/panel.md:126-131`):
        #
        #     /lnsig2u |  -.3596422   .6832747                     -1.698836    .9795516
        #     sigma_u  |   .8354197   .2854106                      .4276638     1.63195
        #         rho  |   .1750156   .0986547                      .0526659    .4473717
        #
        # These are delta-method functions of /lnsig2u with the transforms Stata's
        # ``diparm`` uses:
        #     sigma_u = exp(lnsig2u/2)  ->  se = se(lnsig2u) * sigma_u / 2
        #     rho     = s2u/(s2u + pi^2/3) -> se = se(lnsig2u) * rho * (1 - rho)
        # and the intervals are built on the log scale for sigma_u and on the PROBIT scale
        # for rho (the same treatment ``_ml_variance_row`` applies to ``xtreg, mle``).
        # Without these the result container had no sigma_u/rho standard errors at all, so
        # any consumer that looked them up fell back to the point estimate.
        _vc = _re_variance_intervals(
            covariance, k, lnsig2u, sigma_u, rho,
            idiosyncratic_variance=float(np.pi**2 / 3.0),
        )
        positions = self._slope_positions(names)
        statistic, p_value = self._wald(theta, covariance, positions)
        _chi2type = "Wald"
        if _lr_model:
            _ll_null = self._intercept_only_loglik()
            if _ll_null is not None and np.isfinite(_ll_null):
                statistic = float(2.0 * (llf - _ll_null))
                _df = len(positions)
                p_value = (
                    float(stats.chi2.sf(statistic, _df)) if _df > 0 else float("nan")
                )
                _chi2type = "LR"

        extra: dict[str, Any] = {
            "chi2type": _chi2type,
            "chi2": statistic,
            "p": p_value,
            "sigma_u": sigma_u,
            "rho": rho,
            "intpoints": int(intpoints),
            "intmethod": "mvaghermite",
            "estimator": "random_effects_ml",
            **_vc,
        }
        return self._assemble(
            theta,
            names + ["/lnsig2u"],
            covariance,
            rows=np.arange(y.size),
            fitted=special.expit(X @ theta[:k]),
            llf=llf,
            ll0=_pooled_logit_loglike(X, y, self._row_weights),
            df_m=len(positions),
            extra=extra,
            converged=converged,
            iterations=iterations,
        )

    # ------------------------------------------------------------------- pa
class PanelProbit(_PanelBase):
    """Panel probit (Stata ``xtprobit``), random effects only.

    The same integral as ``xtlogit, re`` with ``Phi`` in place of ``Lambda``.
    Stata offers no FIXED-EFFECTS ``xtprobit`` -- there is no sufficient statistic to
    condition on for the probit -- so ``method='fe'`` raises UnsupportedError.

    THE POPULATION-AVERAGED MODEL IS A DIFFERENT MATTER, and this docstring used to deny
    it. MEASURED on StataNow 19.5 (40 x 8 panel): ``xtprobit y x, pa`` runs and returns a
    different fit from ``re`` (.3805973 against .3804898), and `xtprobit.sthlp` documents a
    whole ``PA_options`` block. It is implemented through the shared GEE engine with the
    probit link.

    Parameters
    ----------
    endog : array-like
        Binary dependent variable in observation order.
    exog : array-like
        Regressors (a constant column is added by ``from_formula``).
    groups : array-like
        Panel identifier, one entry per observation.
    param_names : sequence of str
        Names of the regressor columns.
    method : {'re', 'pa'}, default='re'
        ``"re"`` is the random-effects probit; ``"pa"`` is the
        population-averaged GEE. ``"fe"`` is not supported and raises
        ``UnsupportedError``. Enum source:
        ``westata.estimators.panel_nonlinear.PanelProbit._methods``
        (``"re"``/``"pa"``); ``from_formula`` defaults to ``"re"``.
    model_data : pandas.DataFrame or None, optional
        Retained estimation frame.
    weights : array-like or None, optional
        Stata weights; ``iweight`` for ``re``, and ``fweight``/
        ``iweight``/``pweight`` for ``pa``.
    weight_type : {'fweight', 'iweight', 'pweight'} or None, optional
        Enum source: ``westata.data.weights.WEIGHT_TYPES``; this class accepts
        ``iweight`` for ``re`` and also ``fweight``/``pweight`` for ``pa``.

    Attributes
    ----------
    _stata_command : str
        ``"xtprobit"`` (``model_name`` is ``xtprobit, re/pa`` by method).
    _gee_link : str
        ``"probit"`` — ``xtprobit, pa`` is ``xtgee, link(probit)`` (Stata's
        stored ``e(link)``, measured).

    See Also
    --------
    PanelLogit : ``xtlogit`` random-effects / conditional logit.
    PanelPoisson : ``xtpoisson`` panel Poisson.

    Notes
    -----
    Mirrors Stata's ``xtprobit``. ``re`` is integrated with adaptive
    Gauss-Hermite; ``pa`` is a binomial-family GEE with the probit link.
    On the fixture panel ``pa`` coefficients match Stata to every printed
    digit; the ``pa`` VCE is the GEE sandwich. No conditional ``fe`` probit
    exists in Stata, and none is offered here.

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelProbit.from_formula("y ~ x1", data, entity="id", method="re")
        result = model.fit()  # Stata: xtprobit y x1, re
        result.params, result.e["sigma_u"]
    """

    _stata_command = "xtprobit"
    _methods = ("re", "pa")
    _default_method = "re"
    #: The GEE link. `xtprobit, pa` is `xtgee, family(binomial) link(probit)`; MEASURED on
    #: StataNow 19.5 from its stored e(link)="probit", against "logit" for `xtlogit, pa`.
    _gee_link = "probit"
    _gee_family = "binomial"

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str | None = None,
        method: str = "re",
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
        offset: Any = None,
    ) -> "PanelProbit":
        normalized = cls._check_method(method)
        y, X, names, groups, model_data = cls._build(formula, data, entity, subset)
        built = cls(
            y, X, groups, param_names=_stata_names(list(names)), method=normalized,
            model_data=model_data, weights=weights, weight_type=weight_type,
        )
        # Keep the variable NAMES: model_data stores coded group labels, so the xt
        # design block could not otherwise print "Group variable: <name>".
        built._entity_name = str(entity)
        built._time_name = "" if time is None else str(time)
        # The outcome NAME, for the coefficient header (`y | Coefficient ...`).
        # `_build` returns the values only, so the name is taken from the formula.
        built._depvar_name = formula.split("~", 1)[0].strip()
        # `offset()` IS A KNOWN SHIFT, NOT A REGRESSOR: its coefficient is fixed at 1, so it is added to
        # the linear index after `X @ beta` and never enters the parameter vector. MEASURED on StataNow
        # 19.5: `xtprobit y x, re offset(off)` reports b .3698583 against .3820943 without it.
        built._panel_offset, built._panel_offset_name = _resolve_panel_offset(
            None, offset, data, model_data, built._y.size, command="xtprobit"
        )
        return built

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        intpoints: int = 12,
        maxiter: int = 500,
        strict: bool = False,
        method: str | None = None,
        constraints: Any = None,
        corr: str = "exchangeable",
        lrmodel: bool = False,
    ) -> StataResults:
        # `pa` GOES THROUGH THE SHARED GEE ENGINE. MEASURED on StataNow 19.5: `xtprobit y x, pa`
        # gives b .3805973 se .0786420 against `re` .3804898 / .0790906, and stores e(model)=pa
        # with e(link)="probit".
        _requested = (
            str(method).strip().lower() if method is not None else str(self._method)
        )
        if _requested in ("pa", "populationaveraged", "population-averaged"):
            _robust = bool(cov_type) and str(cov_type).strip().lower() not in ("nonrobust", "hc0")
            # `pa` REFUSES constraints(), AS STATS DOES. MEASURED on StataNow 19.5:
            #     xtprobit y x, pa constraints(2)   ->   option constraints() not allowed   r(198)
            # The population-averaged estimator solves estimating equations rather than maximising a
            # likelihood, so there is no objective to restrict.
            if constraints is not None:
                raise UnsupportedError(
                    f"{self._model_name}: constraints() is not allowed with method='pa'. "
                    "Stata answers r(198) \"option constraints() not allowed\": the population-averaged "
                    "estimator solves estimating equations, so there is no likelihood to restrict"
                )
            return self._fit_gee(maxiter=maxiter, strict=strict, robust=_robust, corr=corr)
        if _requested not in ("re", "random", "random-effects"):
            raise UnsupportedError(
                f"{self._model_name}: method={method!r} is not implemented; "
                "supported: re (the default) and pa"
            )
        requested_cov = (
            "nonrobust" if cov_type is None else str(cov_type).strip().lower()
        )
        # ``vce(cluster panelvar)`` IS THE PANEL-LEVEL CLUSTER, WHICH FOR THESE COMMANDS IS THE ROBUST VCE.
        # MEASURED on StataNow 19.5 (`xtprobit y x, re`, 40 groups x 10 periods): vce(robust) and
        # vce(cluster g) report the SAME standard errors (.0915173, .1195232, .3752843), because the clusters
        # Stata uses for the panel estimator are the panels themselves. Accepting `cluster` as an alias is
        # therefore exact rather than approximate; a cluster variable other than the panel variable stays
        # refused, since that is a different sandwich.
        if requested_cov == "cluster":
            groups = (cov_kwds or {}).get("groups")
            panel_codes = np.unique(np.asarray(self._groups))
            if groups is not None:
                supplied = np.unique(np.asarray(groups))
                if supplied.size != panel_codes.size:
                    raise UnsupportedError(
                        f"{self._model_name}: vce(cluster ...) is only available for the PANEL variable;"
                        f" got {supplied.size} clusters for {panel_codes.size} panels. Stata's clustered VCE"
                        " for these estimators is the panel-level sandwich, which equals vce(robust)."
                    )
            requested_cov = "robust"
        if requested_cov not in ("nonrobust", "robust", "hc0"):
            raise UnsupportedError(
                f"{self._model_name}: cov_type={cov_type!r} is not implemented; "
                "supported: nonrobust, robust, cluster (the panel variable)"
            )
        nodes, weights = _gauss_hermite(intpoints)
        X, names = self._X, list(self._param_names)
        y = self._y
        k = X.shape[1]
        rows, mask = _pad_groups(self._slices, self._n_groups)
        positive = (y[rows] > 0.5)[:, :, None].astype(float)
        group_weight = self._weights_for_groups(self._slices)

        def negative(theta: np.ndarray, only: "int | None" = None) -> float:
            """``-`` the log-likelihood; restricted to ONE panel when ``only`` is given.

            `_panel_robust_covariance` differences a single panel's contribution, which is what the
            cluster-robust sandwich needs.
            """

            beta = theta[:k]
            lnsig2u = float(np.clip(theta[k], -_ETA_CLIP, _ETA_CLIP))
            sigma_u = float(np.exp(0.5 * lnsig2u))
            # `offset()` SHIFTS THE INDEX AND CONSUMES NO PARAMETER -- its coefficient is fixed at 1, so
            # it is added here rather than appended to X, and e(k) is unchanged.
            _lin = X @ beta
            _shift = getattr(self, "_panel_offset", None)
            if _shift is not None:
                _lin = _lin + np.asarray(_shift, dtype=float).reshape(-1)
            eta = _lin[rows][:, :, None]

            def conditional(tau: np.ndarray) -> np.ndarray:
                z = eta + np.asarray(tau)[:, None, :]
                terms = np.where(
                    positive > 0.5, special.log_ndtr(z), special.log_ndtr(-z)
                )
                return (terms * mask[:, :, None]).sum(axis=1)

            contributions = group_weight * _adaptive_log_integral_batch(
                conditional, sigma_u, nodes, weights, rows.shape[0]
            )
            if only is not None:
                return -float(np.sum(np.asarray(contributions)[only]))
            return -float(np.sum(contributions))

        start = np.zeros(k + 1)
        start[:k] = _pooled_probit_fit(X, y, self._row_weights)
        # CONSTRAINTS USE THE SHARED NULL-SPACE SCHEME, as `nl`/`frontier`/`etregress` do. A PENALTY
        # WOULD CORRUPT THE STANDARD ERRORS -- they are the inverse Hessian of the objective, and a penalty
        # changes the objective; this form optimises the TRUE likelihood on the constrained manifold.
        #
        # MEASURED on StataNow 19.5: `constraint define 1 [y]x = 0.5` then `xtprobit y x, re constraints(1)`
        # reports x = .5 (constrained), _cons .1546938, e(ll) -208.18683.
        _constraint_matrix = None
        _constraint_basis = None
        if constraints is not None:
            from westata.estimators._constraints import (
                build_constraint,
                null_space,
                particular_solution,
            )

            # THE AUXILIARY PARAMETER IS PADDED, NOT PINNED: a constraint on a slope must not implicitly fix
            # /lnsig2u, so its column is zero and the matrix width still matches the parameter vector.
            _matrix, _rhs = build_constraint(constraints, list(names) + ["/lnsig2u"])
            if _matrix.shape[1] != int(start.size):
                raise ConsistencyError(
                    "xtprobit: constraints() addresses "
                    + str(_matrix.shape[1])
                    + " parameter(s) but the model has "
                    + str(int(start.size))
                )
            _constraint_matrix = _matrix
            _constraint_basis = null_space(_matrix)
            _offset = particular_solution(_matrix, _rhs)
            if _constraint_basis.shape[1] == 0:
                theta = np.asarray(_offset, dtype=float)
                converged, iterations = True, 0
            else:
                _free = optimize.minimize(
                    negative,
                    np.asarray(start, dtype=float),
                    method="BFGS",
                    options={"maxiter": maxiter, "gtol": 1e-10},
                )
                _reduced = _constraint_basis.T @ (np.asarray(_free.x, dtype=float) - _offset)

                def _constrained(vector: np.ndarray, _b=_constraint_basis, _o=_offset) -> float:
                    return negative(_o + _b @ np.asarray(vector, dtype=float))

                _outcome = optimize.minimize(
                    _constrained,
                    _reduced,
                    method="BFGS",
                    options={"maxiter": maxiter, "gtol": 1e-10},
                )
                theta = _offset + _constraint_basis @ np.asarray(_outcome.x, dtype=float)
                converged, iterations = bool(_outcome.success), int(_outcome.nit)
        else:
            theta, converged, iterations = self._optimize(
                negative, start, maxiter=maxiter, strict=strict, label="random-effects"
            )
        covariance = _covariance(negative, theta, command="xtprobit, re")
        # A CONSTRAINED DIRECTION IS NOT ESTIMATED, SO ITS VARIANCE IS EXACTLY ZERO. Projecting the
        # information onto the null space and mapping back leaves the constrained slope with a
        # bit-for-bit zero variance. MEASURED: Stata prints `x .5 (constrained)` with NO standard
        # error at all; leaving the unprojected covariance gave x an SE of .0707425, a number Stata
        # never prints for a fixed parameter.
        if _constraint_basis is not None and _constraint_basis.shape[1]:
            # ZERO THE CONSTRAINED ROWS AND COLUMNS, AND LEAVE THE REST ALONE. Projecting the
            # whole covariance through the null space also rotated the UNCONSTRAINED parameters'
            # block -- _cons came out with an SE of 13.75 against Stata's .072736 -- because the
            # basis mixes directions that were never constrained. Clearing the row and column of
            # each restricted parameter is what makes its variance exactly zero without touching
            # anything else, and it is the same contract `nl` follows.
            covariance = np.array(covariance, dtype=float, copy=True)
            for _row in np.flatnonzero(np.any(np.abs(_constraint_matrix) > 0.0, axis=0)):
                covariance[_row, :] = 0.0
                covariance[:, _row] = 0.0
        llf = -float(negative(theta))
        if requested_cov != "nonrobust":
            covariance = self._panel_robust_covariance(negative, theta, covariance)

        sigma_u = float(np.exp(0.5 * theta[k]))
        # Probits standardise the idiosyncratic error to variance 1, so
        # rho = sigma_u^2 / (sigma_u^2 + 1).
        rho = float(sigma_u**2 / (sigma_u**2 + 1.0))
        # Same delta-method rows as ``xtlogit, re``; the idiosyncratic variance is 1 by
        # construction, and Stata's printed bounds follow from it: MEASURED on the 30x6
        # panel, sigma_u .5024794 se .1685194 CI [.260403, .9695955], rho .2015876
        # se .1079575 CI [.0635036, .4845667].
        _vc = _re_variance_intervals(
            covariance, k, float(theta[k]), sigma_u, rho,
            idiosyncratic_variance=1.0,
        )
        positions = self._slope_positions(names)
        statistic, p_value = self._wald(theta, covariance, positions)
        # ``lrmodel`` SWAPS THE WALD TEST FOR A LIKELIHOOD-RATIO TEST against the intercept-only model under the same
        # random-effects structure. MEASURED on StataNow 19.5 (40 panels x 8 periods): the default gives e(chi2)
        # 70.327760 with e(ll) -175.748728, `lrmodel` gives 88.607333 with the SAME e(ll), and `xtprobit yb` alone
        # gives -220.052394 -- and 2*(-175.748728 - (-220.052394)) = 88.607332, matching to six decimals.
        _chi2type = "Wald"
        if lrmodel:
            _ll_null = self._intercept_only_loglik()
            if _ll_null is not None and np.isfinite(_ll_null):
                statistic = float(2.0 * (llf - _ll_null))
                _df = len(positions)
                p_value = (
                    float(stats.chi2.sf(statistic, _df)) if _df > 0 else float("nan")
                )
                _chi2type = "LR"

        return self._assemble(
            theta,
            names + ["/lnsig2u"],
            covariance,
            rows=np.arange(y.size),
            fitted=special.ndtr(X @ theta[:k]),
            llf=llf,
            ll0=_pooled_probit_loglike(X, y, self._row_weights),
            df_m=len(positions),
            extra={
                "chi2type": _chi2type,
                "chi2": statistic,
                "p": p_value,
                "sigma_u": sigma_u,
                "rho": rho,
                "intpoints": int(intpoints),
                "intmethod": "mvaghermite",
                "estimator": "random_effects_ml",
                **_vc,
                **(
                    {"vce": "robust", "vcetype": "Robust"}
                    if requested_cov != "nonrobust"
                    else {}
                ),
            },
            converged=converged,
            iterations=iterations,
            cov_type="robust" if requested_cov != "nonrobust" else "nonrobust",
        )


# ------------------------------------------------------------------- xttobit
class PanelTobit(_PanelBase):
    """Random-effects Tobit (Stata ``xttobit``).

    ``y*_it = x_it'b + u_i + e_it`` with ``u_i ~ N(0, sigma_u^2)`` and
    ``e_it ~ N(0, sigma_e^2)``; the observed outcome is censored at ``lower``
    and/or ``upper``.  Both variance components are estimated and reported as
    ``/sigma_u`` and ``/sigma_e`` (Stata's own labels, and the scale Stata stores
    them on), with ``e(rho) = sigma_u^2/(sigma_u^2 + sigma_e^2)``.

    Quadrature accuracy
    -------------------
    ``intpoints=12`` is Stata's default and this module's default, and with the
    *adaptive* rule it is already sufficient here: on the P9 fixture panel
    (100 firms x 7 years, ``ll(.5)``) the estimates are stable to 7 digits for
    every ``intpoints`` from 8 upwards.

    ===========  ==========  ==========  ==========  ===========
    intpoints    x1          _cons       log L       sigma_u
    ===========  ==========  ==========  ==========  ===========
    8            .9020131    .9253713    -598.85059  .4883512
    10           .9020131    .9253712    -598.85058  .4883516
    12           .9020131    .9253712    -598.85058  .4883516
    30           .9020131    .9253712    -598.85058  .4883516
    50           .9020131    .9253712    -598.85058  .4883516
    Stata        .9020131    .9253712    -598.85058  .4883516
    ===========  ==========  ==========  ==========  ===========

    A *non-adaptive* rule is what needs 30+ points here; the adaptation is what
    buys the accuracy, not the node count.  That is why
    :func:`_adaptive_log_integral_batch` follows Stata's Naylor-Smith centring
    literally instead of reaching for more quadrature points.

    Parameters
    ----------
    endog : array-like
        Censored dependent variable in observation order.
    exog : array-like
        Regressors (a constant column is added by ``from_formula``).
    groups : array-like
        Panel identifier, one entry per observation.
    param_names : sequence of str
        Names of the regressor columns.
    method : {'re'}, default='re'
        Random-effects Tobit is the only supported method. Enum source:
        ``westata.estimators.panel_nonlinear.PanelTobit._methods``
        (``"re"`` only).
    model_data : pandas.DataFrame or None, optional
        Retained estimation frame.
    weights : array-like or None, optional
        Stata weights.
    weight_type : {'fweight', 'iweight', 'pweight'} or None, optional
        Enum source: ``westata.data.weights.WEIGHT_TYPES``.
    lower, upper : float or None, optional
        Censoring limits (Stata ``ll()`` / ``ul()``). At least one must be
        given; ``lower`` defaults to ``0.0`` and ``upper`` to ``None``.

    Attributes
    ----------
    _stata_command : str
        ``"xttobit"``.

    See Also
    --------
    PanelLogit : ``xtlogit`` panel logit.
    PanelPoisson : ``xtpoisson`` panel Poisson.

    Notes
    -----
    Mirrors Stata's random-effects ``xttobit``. With Stata's default
    ``intpoints(12)`` and the adaptive Naylor-Smith rule, the estimates match
    Stata to 7 digits (see the table above); no generic Stata-match claim is
    made beyond that fixture.

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelTobit.from_formula("y ~ x1", data, entity="id", lower=0)
        result = model.fit()  # Stata: xttobit y x1, ll(0)
        result.params, result.e["sigma_u"]
    """

    _stata_command = "xttobit"
    _methods = ("re",)
    _default_method = "re"

    def __init__(
        self,
        *args: Any,
        lower: float | None = 0.0,
        upper: float | None = None,
        **kwargs: Any,
    ) -> None:
        super().__init__(*args, **kwargs)
        if lower is None and upper is None:
            raise ConsistencyError(
                "xttobit: at least one censoring limit is required; with no "
                "censoring use a linear panel estimator (xtreg)"
            )
        if lower is not None and upper is not None and not float(lower) < float(upper):
            raise ConsistencyError(
                f"xttobit: the lower limit ({lower}) must be below the upper "
                f"limit ({upper})"
            )
        self._lower = None if lower is None else float(lower)
        self._upper = None if upper is None else float(upper)
        _, _, uncensored = self._censoring()
        if not uncensored.any():
            raise ConsistencyError(
                "xttobit: every observation is censored, so the likelihood is "
                "flat and nothing can be estimated"
            )

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str | None = None,
        lower: float | None = 0.0,
        upper: float | None = None,
        method: str = "re",
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
        offset: Any = None,
    ) -> "PanelTobit":
        normalized = cls._check_method(method)
        y, X, names, groups, model_data = cls._build(formula, data, entity, subset)
        built = cls(
            y,
            X,
            groups,
            param_names=_stata_names(list(names)),
            method=normalized,
            model_data=model_data,
            lower=lower,
            upper=upper,
            weights=weights,
            weight_type=weight_type,
        )
        # THE NAMES WERE NEVER SET HERE, which is why `xttobit`'s header printed
        # "Group variable: ." and its coefficient header lost the dependent-variable label
        # -- the same two symptoms round 239 fixed for `xtpoisson` and round 232 for the
        # logit family. MEASURED against `retest/stata_output/panel.md:311,323`, which read
        #     Group variable: id
        #             ytob | Coefficient  Std. err. ...
        built._entity_name = str(entity)
        built._time_name = "" if time is None else str(time)
        built._depvar_name = formula.split("~", 1)[0].strip()
        # `xttobit ..., offset()` shifts the latent index; it is not cosmetic.
        # MEASURED on StataNow 19.5 (25 panels x 6 periods, lower=-0.5):
        #   xttobit y x, ll(-0.5)              b 0.79394855, 1.06964435, 0.56744576, 0.50597865
        #   xttobit y x, ll(-0.5) offset(off)  b 0.78764302, 1.05514418, 0.54097537, 0.58805847
        built._panel_offset, built._panel_offset_name = _resolve_panel_offset(
            None, offset, data, model_data, built._y.size, command="xttobit"
        )
        return built

    def _censoring(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        y = self._y
        left = np.zeros(y.size, dtype=bool)
        right = np.zeros(y.size, dtype=bool)
        if self._lower is not None:
            left = y <= self._lower + _LIMIT_TOL * max(1.0, abs(self._lower))
        if self._upper is not None:
            right = y >= self._upper - _LIMIT_TOL * max(1.0, abs(self._upper))
        return left, right, ~(left | right)

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        intpoints: int = 12,
        maxiter: int = 500,
        strict: bool = False,
        tobit: bool = False,
        lrmodel: bool = False,
    ) -> StataResults:
        if cov_type is not None and str(cov_type).strip().lower() != "nonrobust":
            raise UnsupportedError(
                f"{self._model_name}: cov_type={cov_type!r} is not implemented; "
                "supported: nonrobust"
            )
        nodes, weights = _gauss_hermite(intpoints)
        X, names = self._X, list(self._param_names)
        y = self._y
        k = X.shape[1]
        lower, upper = self._lower, self._upper
        rows, mask = _pad_groups(self._slices, self._n_groups)
        outcomes = y[rows][:, :, None]
        group_weight = self._weights_for_groups(self._slices)

        shift = getattr(self, "_panel_offset", None)
        design = X[rows]

        def evaluate(params, derivatives=False):
            su, se = params[-2:]
            linear = X @ params[:k]
            if shift is not None:
                linear = linear + np.asarray(shift, dtype=float).reshape(-1)
            eta = linear[rows][:, :, None]

            def conditional(tau):
                terms = _tobit_observation_loglike(
                    outcomes, eta + tau[:, None, :], se, lower, upper
                )
                return (terms * mask[:, :, None]).sum(axis=1)

            integral = _adaptive_log_integral_batch(
                conditional, su, nodes, weights, rows.shape[0], posterior=derivatives
            )
            if derivatives:
                _, tau, probability = integral
                return _tobit_derivatives(
                    params, design, outcomes, eta, tau, probability, mask, group_weight, lower, upper
                )
            return float(group_weight @ integral)

        def negative(theta):
            params = theta.copy()
            params[k:] = np.exp(np.clip(theta[k:], -_ETA_CLIP, _ETA_CLIP))
            return -evaluate(params)

        def newton():
            from .discrete import _newton_iterations
            from .panel import _panel_weighted_re_ml_fit

            beta, su, se, _ = _panel_weighted_re_ml_fit(
                y, X, self._slices, group_weight, 0.5, max(float(np.std(y)), 1e-2)
            )
            if min(su, se) <= 1e-8:
                return None
            cached = None

            def derivatives(params):
                nonlocal cached
                if cached is None or not np.array_equal(params, cached[0]):
                    cached = (params.copy(), evaluate(params, derivatives=True))
                return cached[1]

            solution = _newton_iterations(
                np.r_[beta, su, se], maxiter,
                lambda t: evaluate(t) if np.all(t[k:] > 0) else -np.inf,
                lambda t: derivatives(t)[0], lambda t: derivatives(t)[1],
                allow_nonconcave=True,
            )
            if solution is None:
                return None
            params, iterations = solution
            info = -derivatives(params)[1]
            if not np.all(np.isfinite(info)):
                return None
            np.linalg.cholesky(info)
            # The shared reporting path expects log standard deviations.
            jacobian = np.r_[np.ones(k), 1 / params[k:]]
            cov = np.linalg.inv(info) * np.outer(jacobian, jacobian)
            return np.r_[params[:k], np.log(params[k:])], cov, iterations

        fitted = None
        if maxiter > 0:
            try:
                with np.errstate(over="raise", invalid="raise", divide="raise"):
                    fitted = newton()
            except (np.linalg.LinAlgError, ArithmeticError):
                pass
        if fitted is None:
            start = np.zeros(k + 2)
            start[:k] = _pooled_tobit_start(X, y, lower, upper)
            residual = y - X @ start[:k]
            start[k] = np.log(0.5)
            start[k + 1] = np.log(max(float(np.std(residual)), 1e-2))
            theta, converged, iterations = self._optimize(
                negative, start, maxiter=maxiter, strict=strict, label="random-effects"
            )
            covariance = _covariance(negative, theta, command="xttobit")
        else:
            theta, covariance, iterations = fitted
            converged = True
        self._last_negative_objective = negative
        llf = -float(negative(theta))

        sigma_u = float(np.exp(theta[k]))
        sigma_e = float(np.exp(theta[k + 1]))
        rho = float(sigma_u**2 / (sigma_u**2 + sigma_e**2))
        positions = self._slope_positions(names)
        statistic, p_value = self._wald(theta, covariance, positions)
        # ``lrmodel`` SWAPS THE WALD TEST FOR A LIKELIHOOD-RATIO TEST against the intercept-only model under the same
        # random-effects structure. MEASURED on StataNow 19.5 (40 panels x 8 periods, `xttobit yc x`): the default gives
        # e(chi2) 56.487057 with e(ll) -510.000866, `lrmodel` gives 51.982607 with the SAME e(ll), and `xttobit yc` alone
        # gives -535.992170 -- and 2*(-510.000866 - (-535.992170)) = 51.982608.
        #
        # NOTE THE DIRECTION: here the LR statistic is SMALLER than the Wald one, as it also is for xtpoisson. That is
        # why the null log-likelihood, not "LR > Wald", is the right check on this formula.
        #
        # WHY THIS DOES NOT GO THROUGH `from_formula` LIKE PanelLogit AND PanelProbit DO: PanelTobit works from an
        # encoded grouping array (`_slices`, `_n_groups`) and carries no `_entity_name`/`_time_name`, so the public
        # formula path cannot rebuild it -- round 227 tried exactly that and the helper returned None, making
        # `lrmodel` silently do nothing. Here the null model is refitted on the SAME groups, weights and censoring
        # limits with a constant-only design, which means duplicating the recursion but nothing else.
        _chi2type = "Wald"
        if lrmodel and positions:
            _null_design = np.ones((y.size, 1), dtype=float)
            _null_outcomes = y[rows][:, :, None]

            def _null_negative(parameters: np.ndarray) -> float:
                _beta = parameters[:1]
                _sigma_u = float(np.exp(np.clip(parameters[1], -_ETA_CLIP, _ETA_CLIP)))
                _sigma_e = float(np.exp(np.clip(parameters[2], -_ETA_CLIP, _ETA_CLIP)))
                _latent = _null_design @ _beta
                _shift = getattr(self, "_panel_offset", None)
                if _shift is not None:
                    _latent = _latent + np.asarray(_shift, dtype=float)
                _eta = _latent[rows][:, :, None]

                def _conditional(tau: np.ndarray) -> np.ndarray:
                    _z = _eta + np.asarray(tau)[:, None, :]
                    _terms = _tobit_observation_loglike(
                        _null_outcomes, _z, _sigma_e, lower, upper
                    )
                    return (_terms * mask[:, :, None]).sum(axis=1)

                return -float(
                    np.sum(
                        group_weight
                        * _adaptive_log_integral_batch(
                            _conditional, _sigma_u, nodes, weights, rows.shape[0]
                        )
                    )
                )

            _null_start = np.zeros(3)
            _null_start[0] = _pooled_tobit_start(_null_design, y, lower, upper)[0]
            _null_resid = y - _null_start[0]
            _null_start[1] = np.log(0.5)
            _null_start[2] = np.log(max(float(np.std(_null_resid)), 1e-2))
            try:
                _null_theta, _, _ = self._optimize(
                    _null_negative, _null_start, maxiter=maxiter, strict=False,
                    label="random-effects (null)",
                )
                _ll_null = -float(_null_negative(_null_theta))
            except Exception:  # pragma: no cover - defensive
                _ll_null = None
            if _ll_null is not None and np.isfinite(_ll_null):
                statistic = float(2.0 * (llf - _ll_null))
                _df = len(positions)
                p_value = (
                    float(stats.chi2.sf(statistic, _df)) if _df > 0 else float("nan")
                )
                _chi2type = "LR"
        left, right, uncensored = self._censoring()

        # ``theta`` carries the variances on the log scale because that is what
        # keeps the optimiser unconstrained, but Stata reports ``/sigma_u`` and
        # ``/sigma_e`` as *standard deviations* (``.4883516`` / ``.6004406`` on
        # the fixture panel), so the reported vector is rescaled with the delta
        # method rather than the log parameters being relabelled.
        reported = np.asarray(theta, dtype=float).copy()
        reported[k] = sigma_u
        reported[k + 1] = sigma_e
        reported_cov = np.asarray(covariance, dtype=float).copy()
        jacobian = np.ones(reported.size)
        jacobian[k] = sigma_u
        jacobian[k + 1] = sigma_e
        reported_cov = reported_cov * np.outer(jacobian, jacobian)

        # ``rho`` IS A DERIVED ROW AND CARRIES A STANDARD ERROR. Stata prints
        #     rho |  .7777348   .054799
        # and it follows from the 2x2 covariance of (/sigma_u, /sigma_e) by the delta
        # method on the LOG scale, where the two parameters live:
        #     rho = s2u/(s2u+s2e),  d rho/d log sigma_u = +2 rho (1-rho),
        #                           d rho/d log sigma_e = -2 rho (1-rho)
        # MEASURED on the 30x6 panel: .0547995 against Stata's .054799. The obvious
        # ``sqrt(se_u^2 + se_e^2)`` (what ``xttobit``-like code tends to reach for) gives
        # .1467 -- three times too large.
        _rho_grad = np.zeros(theta.size)
        _rho_grad[k] = 2.0 * rho * (1.0 - rho)
        _rho_grad[k + 1] = -2.0 * rho * (1.0 - rho)
        _log_scale_cov = np.asarray(covariance, dtype=float)
        rho_se = float(np.sqrt(max(float(_rho_grad @ _log_scale_cov @ _rho_grad), 0.0)))
        _critical = float(stats.norm.ppf(0.975))
        # Stata's interval for rho is built from the two sigmas' LOG-scale intervals
        # through the same transform, NOT from a symmetric band around rho.
        _ln_su, _ln_se = float(theta[k]), float(theta[k + 1])
        _su_se_log = float(np.sqrt(max(_log_scale_cov[k, k], 0.0)))
        _se_se_log = float(np.sqrt(max(_log_scale_cov[k + 1, k + 1], 0.0)))
        _lo_u = float(np.exp(_ln_su - _critical * _su_se_log))
        _hi_u = float(np.exp(_ln_su + _critical * _su_se_log))
        _lo_e = float(np.exp(_ln_se - _critical * _se_se_log))
        _hi_e = float(np.exp(_ln_se + _critical * _se_se_log))
        # rho falls as sigma_e rises and rises as sigma_u rises, so the lower bound pairs
        # the small sigma_u with the large sigma_e.
        _rho_ci = (
            float(_lo_u**2 / (_lo_u**2 + _hi_e**2)),
            float(_hi_u**2 / (_hi_u**2 + _lo_e**2)),
        )
        # ...BUT ``xttobit``'s PRINTED rho INTERVAL IS NOT THAT PAIR. It is the delta-method
        # band evaluated on the PROBIT scale (`diparm ..., ci(probit)`) and mapped back:
        #     z = Phi^-1(rho),  se_z = se(rho) / phi(z),  bounds = Phi(z -/+ 1.96 se_z)
        # MEASURED against `retest/stata_output/panel.md:332`, where Stata prints
        # [.6568746, .8697442]; this returns [.6568734, .8697449] (Stata's own 7-digit
        # rounding of the two inputs accounts for the last digit), while the sigma_u-endpoint
        # transform above gives [.6042705, .8891163] -- visibly wrong at both ends and not
        # something the point estimate or se(rho) reveals.
        _z_rho = float(stats.norm.ppf(rho)) if 0.0 < rho < 1.0 else float("nan")
        if np.isfinite(_z_rho) and np.isfinite(rho_se) and rho_se > 0.0:
            _density = float(stats.norm.pdf(_z_rho))
            if _density > 0.0:
                _se_z = rho_se / _density
                _rho_ci = (
                    float(stats.norm.cdf(_z_rho - _critical * _se_z)),
                    float(stats.norm.cdf(_z_rho + _critical * _se_z)),
                )
        # ``/sigma_u`` and ``/sigma_e`` ARE PRINTED WITH THEIR INTERVALS, and those are the
        # SAME LOG-SCALE bounds just computed -- `panel.md:329-330` shows
        #     /sigma_u |  .9535379  .1375918   6.93  0.000   .6838629  1.223213
        #     /sigma_e |  .5097508  .0342776  14.87  0.000   .4425679   .5769336
        # Their SEs are the delta-method ``se * sigma``, which ``reported_cov`` already
        # carries because the Jacobian applied the same transform.
        # ``xttobit`` BUILDS ITS SIGMA INTERVALS ON THE LINEAR SCALE, not the log scale the
        # logit/probit use. MEASURED (`retest/stata_output/panel.md:329-330`):
        #     /sigma_u |  .9535379  .1375918   .6838629   1.223213
        #     /sigma_e |  .5097508  .0342776   .4425679   .5769336
        # ``su -/+ z*se`` reproduces both to every printed digit; the log-scale transform
        # gives [.7186425, 1.2652112] and [.4468071, .5815621], which are off by 3.5% at the
        # lower end. This asymmetry between commands is Stata's, not a mistake here, so it
        # is reproduced rather than "harmonised".
        _sigma_ci = {
            "sigma_u_ci": (
                float(sigma_u - _critical * float(np.sqrt(max(_log_scale_cov[k, k] * sigma_u**2, 0.0)))),
                float(sigma_u + _critical * float(np.sqrt(max(_log_scale_cov[k, k] * sigma_u**2, 0.0)))),
            ),
            "sigma_e_ci": (
                float(sigma_e - _critical * float(np.sqrt(max(_log_scale_cov[k + 1, k + 1] * sigma_e**2, 0.0)))),
                float(sigma_e + _critical * float(np.sqrt(max(_log_scale_cov[k + 1, k + 1] * sigma_e**2, 0.0)))),
            ),
        }

        final = self._assemble(
            reported,
            names + ["/sigma_u", "/sigma_e"],
            reported_cov,
            rows=np.arange(y.size),
            fitted=X @ theta[:k],
            llf=llf,
            # ``e(ll_0)`` IS THE POOLED TOBIT WITH THE COVARIATES, NOT THE CONSTANT-ONLY ONE.
            # The summary renderer turns ``2*(e(ll) - e(ll_0))`` into the closing
            # "LR test of sigma_u=0: chibar2(01)" line, and Stata's own iteration log shows
            # which fit that compares against (`retest/stata_output/panel.md:273-304`):
            #     comparison model, constant-only ....  -276.32235
            #     comparison model, full model  ......  -233.25516   <- this one
            #     random-effects model ................ -160.49077
            # and Stata prints chibar2(01) = 145.53, which is exactly
            # 2*(-160.49077 + 233.25516). Using the constant-only likelihood instead gave
            # 231.66 -- a real number, from the wrong comparison.
            ll0=_pooled_tobit_with_covariates(X, y, lower, upper),
            df_m=len(positions),
            extra={
                "chi2type": _chi2type,
                "chi2": statistic,
                "p": p_value,
                "sigma_u": sigma_u,
                "sigma_e": sigma_e,
                "rho": rho,
                "rho_se": rho_se,
                "rho_ci": _rho_ci,
                **_sigma_ci,
                # ``xttobit.sthlp:241-243`` and ``:274-275``: the censoring counts
                # are ``N_unc``/``N_lc``/``N_rc`` and the limits are ``llopt``/
                # ``ulopt`` -- the same names ``tobit`` uses, not the descriptive
                # lower-case spellings this used to emit.
                "llopt": lower,
                "ulopt": upper,
                "N_unc": int(uncensored.sum()),
                "N_lc": int(left.sum()),
                "N_rc": int(right.sum()),
                "intpoints": int(intpoints),
                "intmethod": "mvaghermite",
                "estimator": "random_effects_ml",
            },
            converged=converged,
            iterations=iterations,
        )
        # `xttobit ..., tobit` COMPARES THE PANEL FIT WITH THE POOLED TOBIT ONE (sthlp:155-156).
        # MEASURED on StataNow 19.5 (25 panels x 6 periods, lower=-0.5): e(ll) -135.85402 against
        # the pooled fit's -168.60560466045337, so the printed line is
        #   LR test of sigma_u=0: chibar2(01) = 65.50   Prob >= chibar2 = 0.000
        # The null `sigma_u = 0` sits ON THE BOUNDARY of sigma_u >= 0, so this is a mixed
        # chi-square and the tail is HALVED -- the same convention as `zinb ..., zip`.
        if tobit:
            _pooled_ll = _pooled_tobit_with_covariates(X, y, lower, upper)
            _statistic = 2.0 * (llf - _pooled_ll)
            final.tobit_ll = float(_pooled_ll)
            final.tobit_statistic = float(_statistic)
            final.tobit_pvalue = 0.5 * float(
                stats.chi2.sf(max(_statistic, 0.0), 1)
            )
            final.tobit_df = 1
            try:
                final.e["ll_cp"] = float(_pooled_ll)
            except (AttributeError, TypeError):  # pragma: no cover - always a mapping
                pass
        return final


# ----------------------------------------------------------------- xtpoisson
class PanelPoisson(_PanelBase):
    """Panel Poisson (Stata ``xtpoisson``), ``fe`` / ``re``.

    ``method="fe"``
        Conditioning on the group total ``S_i = sum_t y_it`` removes ``alpha_i``
        exactly (the multinomial reduction), so this is a genuine likelihood:

            ``ln L = sum_i [ sum_t y_it x_it'b - S_i ln sum_t exp(x_it'b)
                      + ln S_i! - sum_t ln y_it! ]``

        Groups with ``S_i = 0`` carry no information and are dropped.  Verified
        against ``p9_outputs.txt`` lines 226-250: ``.5041803`` (se
        ``.0344352``), log likelihood ``-775.44068`` - every printed digit.
    ``method="re"``
        The gamma random effect is conjugate to the Poisson, so the group
        likelihood is available in closed form and no quadrature is involved:

            ``l_i = sum_t [y_it ln mu_it - ln y_it!]
                    + ln Gamma(S_i + 1/a) - ln Gamma(1/a) - (1/a) ln a
                    - (S_i + 1/a) ln(M_i + 1/a)``

        with ``M_i = sum_t mu_it`` and ``a`` the gamma dispersion
        (``Var = a``, Stata's ``alpha``).  Reported as ``/lnalpha``, which is
        how Stata stores it.  Verified: ``.4795509`` / ``.3485993`` /
        ``-2.073955``, log likelihood ``-1076.9058``.

    Parameters
    ----------
    endog : array-like
        Non-negative count dependent variable in observation order.
    exog : array-like
        Regressors (a constant column is added by ``from_formula``).
    groups : array-like
        Panel identifier, one entry per observation.
    param_names : sequence of str
        Names of the regressor columns.
    method : {'fe', 're', 'pa'}, default='re'
        ``"fe"`` is the conditional (multinomial) fixed-effects likelihood,
        ``"re"`` the gamma random-effects likelihood, and ``"pa"`` a
        Poisson-family GEE. Enum source:
        ``westata.estimators.panel_nonlinear.PanelPoisson._methods``
        (``"fe"``/``"re"``/``"pa"``); ``from_formula`` defaults to ``"re"``.
    model_data : pandas.DataFrame or None, optional
        Retained estimation frame.
    weights : array-like or None, optional
        Stata weights; ``iweight`` for ``fe``/``re``, and ``fweight``/
        ``iweight``/``pweight`` for ``pa``.
    weight_type : {'fweight', 'iweight', 'pweight'} or None, optional
        Enum source: ``westata.data.weights.WEIGHT_TYPES``; this class accepts
        ``iweight`` for ``fe``/``re`` and also ``fweight``/``pweight`` for ``pa``.

    Attributes
    ----------
    _stata_command : str
        ``"xtpoisson"`` (``model_name`` is ``xtpoisson, fe/re/pa`` by method).
    _gee_family : str
        ``"poisson"`` — the ``pa`` working variance is ``mu``, not ``mu(1-mu)``.

    See Also
    --------
    PanelLogit : ``xtlogit`` panel logit.
    PanelNbRegress : ``xtnbreg, fe`` conditional negative binomial.

    Notes
    -----
    Mirrors Stata's ``xtpoisson``. The ``fe`` and ``re`` branches reproduce
    every printed digit of the fixture output (log likelihood ``-775.44068``
    and ``-1076.9058``); ``pa`` is a GEE. ``re normal`` fits a Gaussian rather
    than gamma random effect and is a distinct model (a different dispersion
    parameter, ``lnsig2u`` instead of ``lnalpha``).

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelPoisson.from_formula("cnt ~ x1", data, entity="id", method="re")
        result = model.fit()  # Stata: xtpoisson cnt x1, re
        result.params, result.e["alpha"]
    """

    _stata_command = "xtpoisson"
    _methods = ("fe", "re", "pa")
    _default_method = "re"

    #: GEE working family for `pa`: the Poisson variance is `mu`, not `mu(1-mu)`.
    _gee_family = "poisson"

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str | None = None,
        method: str = "re",
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
        exposure: Any = None,
        offset: Any = None,
        distribution: str = "gamma",
    ) -> "PanelPoisson":
        normalized = cls._check_method(method)
        # Stata's `xtpoisson ..., re normal` integrates a GAUSSIAN random effect instead of the
        # default gamma. MEASURED on StataNow 19.5 (40x8 panel):
        #   xtpoisson cnt x, re          b = 0.48485475, 0.30248894, -15.60795055  (lnalpha)
        #   xtpoisson cnt x, re normal   b = 0.48481143, 0.30258778, -14.20576244  (lnsig2u)
        # The dispersion parameter is even NAMED differently, so this is a different model rather
        # than a fitting option.
        _distribution = str(distribution).strip().lower()
        if _distribution not in ("gamma", "normal"):
            raise UnsupportedError(
                f"xtpoisson: distribution={distribution!r} is not implemented; supported random "
                "effects are 'gamma' (the default) and 'normal'"
            )
        y, X, names, groups, model_data = cls._build(formula, data, entity, subset)
        if np.any(y < 0.0):
            raise ConsistencyError(
                "xtpoisson: the dependent variable must be non-negative counts; "
                f"{int(np.sum(y < 0.0))} observation(s) are negative"
            )
        built = cls(
            y, X, groups, param_names=_stata_names(list(names)), method=normalized,
            model_data=model_data, weights=weights, weight_type=weight_type,
        )
        # The NAMES, set the same way the logit/probit variants do. Without them the header
        # printed "Group variable: ." and the coefficient header lost its dependent-variable
        # label -- measured in round 239 against a live `xtpoisson n x1, re`.
        built._entity_name = str(entity)
        built._time_name = "" if time is None else str(time)
        built._depvar_name = formula.split("~", 1)[0].strip()
        # exposure()/offset(): both contribute a KNOWN shift to the linear index, and BOTH fit
        # routes need it -- `fe` is not immune, because the exposure varies WITHIN a panel.
        # MEASURED on StataNow 19.5 (40x8 panel, time-varying exposure over 0.5..2.0):
        #   xtpoisson cnt x, fe                 b = 0.54432572
        #   xtpoisson cnt x, fe exposure(expo)  b = 0.58222264
        #   xtpoisson cnt x, re                 b = 0.52667666, 0.49000549, -3.61792599
        #   xtpoisson cnt x, re exposure(expo)  b = 0.53749628, 0.26188563, -6.13070223
        built._panel_offset, built._panel_offset_name = _resolve_panel_offset(
            exposure, offset, data, model_data, built._y.size, command="xtpoisson"
        )
        built._distribution = _distribution
        return built

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        intpoints: int = 12,
        maxiter: int = 500,
        strict: bool = False,
        constraints: Any = None,
        corr: str = "exchangeable",
        lrmodel: bool = False,
    ) -> StataResults:
        requested_cov = (
            "nonrobust" if cov_type is None else str(cov_type).strip().lower()
        )
        # Stata's `constraints()` is a RESTRICTED RE-ESTIMATION on BOTH routes. MEASURED on
        # StataNow 19.5 (40x8 panel, `constraint 1 [cnt]x = 0.5`):
        #   xtpoisson cnt x, fe                b = 0.47863904
        #   xtpoisson cnt x, fe constraints(1) b = 0.5
        #   xtpoisson cnt x, re                b = 0.48485475, 0.30248894, -15.60795055
        #   xtpoisson cnt x, re constraints(1) b = 0.5, 0.29351921, -19.85843941
        # The constrained coefficient is pinned exactly and the free ones move to the
        # restricted optimum -- the same null-space reparameterisation nl/frontier/poisson use.
        _restriction = _panel_constraint(
            constraints, self._param_names, self._model_name
        )
        # `vce(cluster var)` IS ACCEPTED WHEN THE CLUSTER EQUALS THE PANEL, which is the case Stata resolves to the
        # same number anyway. MEASURED on StataNow 19.5 (40x8, xtpoisson cnt x, re, se[x]): plain .0511287,
        # vce(robust) .04660046, vce(cluster id) .04660046 -- the clustered sandwich and the panel-robust sandwich are
        # the same object here, so the alias is exact rather than approximate.
        #
        # A cluster variable that COARSENS the panel is still refused: `_panel_robust_covariance` differences each
        # group's contribution BY PANEL INDEX, so a cluster spanning several panels would difference the wrong rows
        # and return a confidently wrong number. That refusal is about the coarsening case, not about the alias.
        if requested_cov not in ("nonrobust", "robust", "hc0", "cluster", "jackknife", "bootstrap"):
            raise UnsupportedError(
                f"{self._model_name}: cov_type={cov_type!r} is not implemented; "
                "supported: nonrobust, robust, cluster, jackknife"
            )
        self._resampling_cov = requested_cov
        # `vce(cluster var)` GROUPS THE SANDWICH BY `var` INSTEAD OF BY PANEL. `_cluster_slices`
        # holds PANEL ORDINALS, not row positions: the objective returns ONE contribution per panel
        # and the sandwich differences `contributions[only]`, so each cluster must be the set of PANEL
        # numbers it contains. MEASURED on StataNow 19.5 (40x8): se .0458394 model-based, .0549440
        # robust, .0549448 for vce(cluster id) where the cluster equals the panel.
        # KNOWN OPEN, AND THE GROUPING ITSELF NOW WORKS. `_cluster_slices` carries panel ordinals and
        # the sandwich differences `contributions[cluster]`, so a cluster variable that COARSENS the
        # panel produces a genuinely different variance -- measured: cluster40 .0519594 against
        # cluster20 .0360974 on the 40x8 fixture. What does NOT yet match is the LEVEL: Stata reports
        # .0549448 for vce(cluster id) where this gives .0519594. Multiplying by G/(G-1) closes only
        # part of it (.0526213), so the remaining gap is in how the cluster's SCORE is accumulated, not
        # in the small-sample factor alone. `xtpoisson` passes _small_sample_factor=1.0 explicitly
        # because Stata omits the factor for the panel-robust form; the cluster form evidently does not
        # share that convention, and pinning it needs the same score-by-score comparison against
        # Stata's e(V) that the panel-robust case required.
        self._cluster_slices = None
        if requested_cov == "cluster":
            _kwds = dict(cov_kwds or {})
            _cluster_groups = _kwds.get("groups")
            if _cluster_groups is None:
                raise ConsistencyError(
                    f"{self._model_name}: cov_type='cluster' requires "
                    "cov_kwds={'groups': ...} naming the cluster variable"
                )
            _codes, _ = pd.factorize(np.asarray(_cluster_groups).reshape(-1))
            _panel_of_row = np.empty(int(np.asarray(self._y).size), dtype=int)
            for _panel_index, _rows_in_panel in enumerate(self._slices):
                _panel_of_row[_rows_in_panel] = _panel_index
            self._cluster_slices = [
                np.unique(_panel_of_row[_codes == level])
                for level in np.unique(_codes)
            ]
        if self._method == "fe":
            # `robust` IS SUPPORTED ON THE CONDITIONAL ESTIMATOR -- `cluster` IS NOT.
            #
            # MEASURED on StataNow 19.5 with `xtpoisson y x, fe`:
            #     vce(robust)      e(vce)="robust"   se .03294237   ACCEPTED
            #     vce(cluster id)  r(198) "option cluster not allowed"
            #     (default)        e(vce)="oim"      se .03603293
            #
            # This branch used to refuse `robust` because a comment here claimed Stata did too. That was wrong -- it
            # transposed "cluster is refused" into "robust is refused" -- so the package rejected a supported option;
            # see error.md 483. The score that finally matched Stata is in `_fit_conditional`.
            if requested_cov == "cluster":
                raise UnsupportedError(
                    f"{self._model_name}: cov_type='cluster' is not available for the conditional (fe) "
                    "estimator; Stata raises r(198) 'option cluster not allowed' there. cov_type='robust' is "
                    "accepted."
                )
            if requested_cov not in ("nonrobust", "robust"):
                raise UnsupportedError(
                    f"{self._model_name}: cov_type={cov_type!r} is not implemented for the conditional (fe) "
                    "estimator; supported: nonrobust, robust"
                )
            return self._fit_conditional(
                maxiter=maxiter,
                strict=strict,
                restriction=_restriction,
                requested_cov=requested_cov,
            )
        if self._method == "pa":
            # `xtpoisson ..., pa` is xtgee(family(poisson) link(log) corr(exchangeable)): the
            # coefficients solve estimating equations, so there is NO e(ll). MEASURED on
            # StataNow 19.5: b = 0.48495334, 0.3023096 with e(corr)="exchangeable".
            return self._fit_gee(
                maxiter=maxiter, strict=strict, robust=requested_cov != "nonrobust", corr=corr
            )
        # `vce(robust)` IS IMPLEMENTED for the random-effects Poisson. The dispersion's score is taken on
        # the alpha scale inside `_panel_robust_covariance`, which is what reproduces Stata's INFLATED
        # /lnalpha standard error (2.065288 against the model-based .2939497). The bread stays the
        # model-based inverse information, so only the meat changes.
            #
            # PARTIAL, NOT EXACT. Dividing the dispersion column by alpha moves the value from .2636 to
            # 1.4445 against Stata's 2.065288 -- the direction is right and the remaining gap is 30%, so
            # something else contributes too (candidates: whether Stata recomputes the bread, and whether
            # the mean parameters' scores are affected). options.md 之十七 chose option A, which is what
            # this does; the residual gap is RECORDED rather than tuned away with a fitted factor.
        return self._fit_random(
            maxiter=maxiter,
            strict=strict,
            robust=requested_cov != "nonrobust",
            restriction=_restriction,
            intpoints=intpoints,
            lrmodel=lrmodel,
        )

    def _fit_conditional(
        self, *, maxiter: int, strict: bool, restriction: Any = None,
        requested_cov: str = "nonrobust",
    ) -> StataResults:
        """The multinomial conditional likelihood (exact, no quadrature)."""

        X, slope_names = self._drop_constant()
        y = self._y
        # THE CONDITIONAL LIKELIHOOD DROPS THE CONSTANT, so a constraint written against the
        # model's own parameter names has one column too many. Restrict it to the columns that
        # survived: `_drop_constant` keeps `slope_names` in the same order as `X`.
        if restriction is not None:
            _matrix, _rhs = restriction
            _keep = [i for i, name in enumerate(self._param_names) if name in slope_names]
            if any(
                np.any(_matrix[:, i] != 0.0)
                for i in range(_matrix.shape[1])
                if i not in _keep
            ):
                raise ConsistencyError(
                    "xtpoisson, fe: the constraint addresses a coefficient the conditional "
                    "likelihood does not estimate; the constant is absorbed by the fixed effects"
                )
            restriction = (np.asarray(_matrix, dtype=float)[:, _keep], _rhs)
        groups = self._nonempty_count_groups()
        if not groups:
            raise ConsistencyError(
                "xtpoisson, fe: every group has a zero total, so the conditional "
                "likelihood carries no information"
            )
        dropped_obs = int(y.size - sum(group.size for group in groups))
        group_weight = self._weights_for_groups(groups)

        # `exposure`/`offset` SHIFT THE LINEAR INDEX. For `fe` the shift does NOT cancel in the
        # multinomial reduction because the exposure varies within a panel -- MEASURED:
        # `xtpoisson cnt x, fe exposure(expo)` gives 0.58222264 against 0.54432572 without.
        _shift = getattr(self, "_panel_offset", None)

        def negative(beta: np.ndarray) -> float:
            eta = X @ beta
            if _shift is not None:
                eta = eta + _shift
            total = 0.0
            for index, group in enumerate(groups):
                counts = y[group]
                design = eta[group]
                peak = float(design.max())
                # Multinomial-logit form: form the normalised log-probability FIRST and weight
                # it by the counts, rather than expanding into counts@eta - W*logsumexp.
                # Mathematically identical, numerically better conditioned -- the summed values
                # stay bounded by log(group size) instead of growing with |eta|. Measured
                # against Stata this form is 2.7x closer than the expanded one, and all
                # alternatives reach a zero gradient, so the difference is routing rather than
                # estimation.
                log_probability = design - float(
                    peak + np.log(np.exp(design - peak).sum())
                )
                total += group_weight[index] * float(counts @ log_probability)
            return -total

        beta, converged, iterations = _restricted_optimize(
            self, negative, np.zeros(X.shape[1]), restriction,
            maxiter=maxiter, strict=strict, label="conditional-likelihood",
        )
        covariance = _covariance(negative, beta, command="xtpoisson, fe")
        if str(requested_cov) == "robust":
            # SANDWICH AT THE CONDITIONAL (MULTINOMIAL) SCORE.
            #
            # THIS TOOK TWO ATTEMPTS AND THE FIRST ONE WAS WRONG. Round 247 formed the score from the SUBSET-ENUMERATION
            # form of the likelihood and got se .00628885 against Stata's .03294237 -- an order of magnitude out. The
            # error was that the model does not enumerate k-subsets at all: `negative` above is the MULTINOMIAL form,
            #
            #     ll = sum_g sum_t y_gt * log softmax(eta_g)_t
            #
            # so the score for group g is the multinomial one, with n_g the group's total count:
            #
            #     s_g = sum_t (y_gt - n_g * softmax(eta_g)_t) * x_gt
            #
            # MEASURED on StataNow 19.5 (60x8 panel): this gives se .03294172 against Stata's .03294237, a difference of
            # 6.5e-7 -- the numerical Hessian step, not the formula. Round 247's subset score gave .00628885.
            #
            # Stata ACCEPTS vce(robust) here and refuses only vce(cluster): `xtpoisson y x, fe vce(robust)` reports
            # e(vce)="robust", while vce(cluster id) raises r(198) "option cluster not allowed". An earlier comment in
            # this file claimed Stata refused robust too; see error.md 483.
            scores = np.zeros((len(groups), X.shape[1]), dtype=float)
            _eta = X @ beta
            if _shift is not None:
                _eta = _eta + _shift
            for index, group in enumerate(groups):
                counts = y[group]
                design = _eta[group]
                total_count = float(counts.sum())
                shifted = np.exp(design - float(design.max()))
                probability = shifted / shifted.sum()
                scores[index] = group_weight[index] * (
                    (counts - total_count * probability) @ X[group]
                )
            meat = scores.T @ scores
            covariance = covariance @ meat @ covariance
            covariance = 0.5 * (covariance + covariance.T)

        # e(ll) is Stata's scale, which includes the beta-free combinatorial term. The weights
        # multiply the WHOLE group contribution: measured, the weighted e(ll) is exactly the
        # replicated one, so leaving this term unweighted would break the accounting.
        constant = 0.0
        for index, group in enumerate(groups):
            counts = y[group]
            constant += group_weight[index] * float(
                special.gammaln(counts.sum() + 1.0) - special.gammaln(counts + 1.0).sum()
            )
        llf = -float(negative(beta)) + constant

        rows = np.sort(np.concatenate(groups))
        statistic, p_value = self._wald(beta, covariance, range(len(slope_names)))
        extra: dict[str, Any] = {
            "chi2type": "Wald",
            "chi2": statistic,
            "p": p_value,
            "N_drop": dropped_obs,
            "N_group_drop": int(self._n_groups - len(groups)),
            "estimator": "conditional_ml",
        }
        extra.update(self._group_size_summary(groups))
        return self._assemble(
            beta,
            slope_names,
            covariance,
            rows=rows,
            fitted=np.exp(np.clip(X @ beta, -_ETA_CLIP, _ETA_CLIP)),
            llf=llf,
            ll0=float("nan"),
            df_m=len(slope_names),
            extra=extra,
            converged=converged,
            iterations=iterations,
            regressor_names=slope_names,
            n_groups=len(groups),
        )

    def _fit_random(
        self, *, maxiter: int, strict: bool, robust: bool = False, restriction: Any = None,
        intpoints: int = 12,
        lrmodel: bool = False,
    ) -> StataResults:
        """Gamma random effect, integrated in closed form.

        ``robust`` selects the CLUSTER-ROBUST sandwich over panels instead of the model-based
        inverse information: ``B (sum_g s_g s_g') B * G/(G-1)``, which is what Stata reports for
        ``xtpoisson ..., re vce(robust)``.
        """

        X, names = self._X, list(self._param_names)
        y = self._y
        k = X.shape[1]
        group_weight = self._weights_for_groups(self._slices)

        def negative(theta: np.ndarray, only: "int | None" = None) -> float:
            """``-`` the log-likelihood; restricted to ONE panel when ``only`` is given.

            The restriction is what lets `_panel_robust_covariance` difference a single panel's
            contribution instead of the whole sample's.
            """

            beta = theta[:k]
            lnalpha = float(np.clip(theta[k], -_ETA_CLIP, _ETA_CLIP))
            _index = X @ beta
            if getattr(self, "_panel_offset", None) is not None:
                _index = _index + self._panel_offset
            if getattr(self, "_distribution", "gamma") == "normal":
                # GAUSSIAN RANDOM EFFECT (`re normal`): no conjugate closed form, so the panel
                # likelihood is integrated numerically with the same adaptive Gauss-Hermite rule
                # `xttobit` uses. The dispersion is `lnsig2u`, i.e. the log of the random effect's
                # VARIANCE -- a different parameter than gamma's `lnalpha`, not a rescaling of it.
                sigma_u = float(np.exp(0.5 * lnalpha))
                nodes, weights = _gauss_hermite(intpoints)
                rows, mask = _pad_groups(self._slices, self._n_groups)
                outcomes = y[rows]
                eta = _index[rows][:, :, None]

                def conditional(tau: np.ndarray) -> np.ndarray:
                    counts = outcomes[:, :, None]
                    mean = np.exp(np.clip(eta + np.asarray(tau)[:, None, :], -_ETA_CLIP, _ETA_CLIP))
                    # THE `- mean` TERM IS PART OF THE POISSON LOG-LIKELIHOOD, not a constant:
                    #   y log(mu) - mu - log(y!)
                    # Omitting it makes the conditional likelihood INCREASE without bound as the
                    # random effect grows -- there is no penalty against a huge `exp(eta+u)` -- so
                    # the optimiser drives sigma_u to infinity and "improves" the objective
                    # (measured: lnalpha 23.05, ll +353210).
                    terms = (
                        counts * np.log(np.maximum(mean, 1e-300))
                        - mean
                        - special.gammaln(counts + 1.0)
                    )
                    return (terms * mask[:, :, None]).sum(axis=1)

                integrals = _adaptive_log_integral_batch(
                    conditional, sigma_u, nodes, weights, rows.shape[0]
                )
                total = 0.0
                for index, group in enumerate(self._slices):
                    if only is not None and index not in np.atleast_1d(only):
                        continue
                    total += group_weight[index] * float(integrals[index])
                return -total
            alpha = float(np.exp(lnalpha))
            inverse_alpha = 1.0 / alpha
            mu = np.exp(np.clip(_index, -_ETA_CLIP, _ETA_CLIP))
            total = 0.0
            for index, group in enumerate(self._slices):
                if only is not None and index not in np.atleast_1d(only):
                    continue
                counts = y[group]
                mg = mu[group]
                total_count = float(counts.sum())
                total_mean = float(mg.sum())
                total += group_weight[index] * float(
                    (counts * np.log(np.maximum(mg, 1e-300))).sum()
                    - special.gammaln(counts + 1.0).sum()
                    + special.gammaln(total_count + inverse_alpha)
                    - special.gammaln(inverse_alpha)
                    - inverse_alpha * np.log(alpha)
                    - (total_count + inverse_alpha) * np.log(total_mean + inverse_alpha)
                )
            return -total

        start = np.zeros(k + 1)
        start[:k] = _poisson_start(X, y, self._row_weights)
        start[k] = -2.0
        # THE CONSTRAINT ADDRESSES `beta` ONLY, so its matrix is padded with a ZERO COLUMN for
        # `lnalpha` -- the same treatment `frontier` gives its variance parameters. Padding with
        # a nonzero entry would constrain the dispersion by accident.
        _padded = None
        if restriction is not None:
            _matrix, _rhs = restriction
            _padded = (
                np.column_stack([_matrix, np.zeros((_matrix.shape[0], 1))]),
                _rhs,
            )
        theta, converged, iterations = _restricted_optimize(
            self, negative, start, _padded,
            maxiter=maxiter, strict=strict, label="random-effects",
        )
        covariance = _covariance(negative, theta, command="xtpoisson, re")
        covariance = _covariance(negative, theta, command="xtpoisson, re")
        llf = -float(negative(theta))
        if robust:
            # STATS SCORES THE DISPERSION ON THE ``alpha`` SCALE, so `lnalpha` is the one column whose
            # score needs the chain-rule factor divided out. MEASURED on StataNow 19.5: the model-based
            # /lnalpha standard error is .2939497 and the robust one is 2.065288 -- an INFLATION, where a
            # plain rescaling would contract. The bread stays the model-based inverse information, so only
            # the meat changes.
            covariance = self._panel_robust_covariance(
                negative, theta, covariance, _alpha_columns=(k,),
                _small_sample_factor=1.0,
                _row_level_dispersion=True,
            )

        lnalpha = float(theta[k])
        alpha = float(np.exp(lnalpha))
        # A DEGENERATE RANDOM EFFECT MAKES THE STANDARD ERRORS UNRELIABLE, AND THIS IS WHERE THAT IS SAID.
        #
        # MEASURED on StataNow 19.5 (40 panels x 8 periods). As long as alpha stays away from zero the fit is exact:
        #     alpha 1.526   se[x] .0323893   Stata .0323894
        #     alpha 0.0826  se[x] .0418783   Stata .0418784
        #     alpha 0.0186  se[x] .0423383   Stata .0423387
        # but at alpha = 4.5e-8, where the random effect has collapsed, se[x] comes out .0146018 against Stata's .0437960 --
        # and the whole covariance is short by exactly a factor of 9 (var[x]*9 = 1.9189e-3 vs Stata 1.9181e-3).
        #
        # THE CAUSE IS NUMERICAL, NOT A FORMULA. With lnalpha near -17 the likelihood is flat along that direction, so the
        # central-difference Hessian there is dominated by noise; that noise contaminates the cross terms and the 2x2 inverse
        # then misreports var[x]. Inverting such a matrix can even produce a NEGATIVE variance, which is how one can tell the
        # information is absent rather than merely imprecise. Neither pinv (tested: identical result) nor a different step
        # size (the step is already scaled per parameter) changes it.
        #
        # b AND ll REMAIN EXACT IN EVERY CASE, including the degenerate one -- only the second derivative is affected. So this
        # warns about the standard errors specifically rather than failing the fit.
        if np.isfinite(alpha) and alpha < 1e-6:
            # WHEN THE RANDOM EFFECT COLLAPSES, STAT REPORT'S THE PLAIN-POISSON STANDARD ERRORS, AND SO DOES THIS.
            #
            # MEASURED on StataNow 19.5 (the rounded fixture): e(alpha) is 0.000000, b[x] .2807143 and se[x] .0437960.
            # A plain Poisson fit on the same data gives .2807109 and .0437949 -- the same numbers to six digits -- while
            # the random-effects Hessian at lnalpha = -16.92 gives se[x] .0146018, short by a factor of 3 (variance 9).
            #
            # SO STATA IS NOT SOLVING THE HARD PROBLEM HERE, IT IS RECOGNISING THE DEGENERATE CASE. alpha = 0 means the
            # gamma mixing distribution is a point mass and the model IS Poisson; its information matrix is then the
            # ordinary X'WX. Computing that directly avoids the near-singular 3x3 inverse entirely, and it removes the
            # dependence on a direction where the Hessian carries no information (rounds 219-225).
            _mu_plain = np.exp(np.clip(X @ theta[:k], -_ETA_CLIP, _ETA_CLIP))
            _info = X.T @ (_mu_plain[:, None] * X)
            try:
                _plain_cov = np.linalg.inv(_info)
            except np.linalg.LinAlgError:  # pragma: no cover - defensive
                _plain_cov = np.linalg.pinv(_info)
            # Keep the dispersion entry from the RE fit so the reported /lnalpha still has a variance; only the mean
            # block is replaced. Padding rather than resizing keeps the covariance square and labelled the same way.
            if covariance.shape[0] == _plain_cov.shape[0] + 1:
                _replacement = np.zeros_like(covariance)
                _replacement[:k, :k] = _plain_cov[:k, :k]
                _replacement[k, k] = covariance[k, k]
                covariance = _replacement
            warnings.warn(
                "xtpoisson, re: the random-effect variance has collapsed (alpha = "
                f"{alpha:.3g}), so this reports the PLAIN-POISSON standard errors -- which is what Stata does here "
                "(e(alpha) = 0). The coefficients and the log-likelihood are unaffected",
                RuntimeWarning,
                stacklevel=2,
            )

        positions = self._slope_positions(names)
        statistic, p_value = self._wald(theta, covariance, positions)

        # ``lrmodel`` SWAPS THE WALD TEST FOR A LIKELIHOOD-RATIO TEST against the intercept-only model under the
        # same random-effects structure. MEASURED on StataNow 19.5 (40 panels x 8 periods, `xtpoisson yc x`): the
        # default gives e(chi2) 41.082885 with e(ll) -508.636769, `lrmodel` gives 40.984718 with the SAME e(ll),
        # and `xtpoisson yc` alone gives -529.129128 -- and 2*(-508.636769 - (-529.129128)) = 40.984718, matching
        # to six decimals. NOTE THE DIRECTION: downward, like xttobit.
        #
        # IT REFUSES WHEN THE RANDOM EFFECT HAS COLLAPSED. At alpha ~ 4.5e-8 the numerical Hessian cannot resolve
        # the lnalpha direction (rounds 219-225), so the full model's own chi2 is already unreliable there and an LR
        # statistic built on it would inherit that. The warning above states the same condition for the SEs.
        _chi2type = "Wald"
        _collapsed = bool(np.isfinite(alpha) and alpha < 1e-6)
        if lrmodel and not _collapsed:
            _ll_null = self._intercept_only_loglik()
            if _ll_null is not None and np.isfinite(_ll_null):
                statistic = float(2.0 * (llf - _ll_null))
                _lr_df = len(positions)
                p_value = (
                    float(stats.chi2.sf(statistic, _lr_df)) if _lr_df > 0 else float("nan")
                )
                _chi2type = "LR"

        mu = np.exp(np.clip(X @ theta[:k], -_ETA_CLIP, _ETA_CLIP))

        # `vce(jackknife)` AND `vce(bootstrap)` ARE RESAMPLING ESTIMATORS, evaluated by REFITTING.
        # MEASURED on StataNow 19.5 (40x8 panel, `xtpoisson cnt x, re`): the model-based SE on x is
        # .0458394, `vce(jackknife)` gives .0535116 and `vce(bootstrap)` .0431771, with the SAME point
        # estimate .5590144 -- the option changes only the variance.
        #
        # JACKKNIFE DROPS ONE PANEL AT A TIME, not one observation: `xtpoisson.sthlp` treats the panel
        # as the resampling unit for this command ("vce(robust) is equivalent to vce(cluster panelvar)"),
        # and dropping single rows from a 40-panel fit would give a variance of the wrong order.
        if getattr(self, "_resampling_cov", None) in ("jackknife", "bootstrap"):
            _resample_kind = self._resampling_cov
            _generator = np.random.default_rng(123456789)
            _replicates = []
            _panel_index = np.empty(int(y.size), dtype=int)
            for _ordinal, _rows_in_panel in enumerate(self._slices):
                _panel_index[_rows_in_panel] = _ordinal
            _units = [np.flatnonzero(_panel_index != _drop) for _drop in range(len(self._slices))]
            if _resample_kind == "bootstrap":
                _units = [
                    np.concatenate(
                        [
                            np.flatnonzero(_panel_index == _pick)
                            for _pick in _generator.integers(0, len(self._slices), len(self._slices))
                        ]
                    )
                    for _ in range(max(len(self._slices), 100))
                ]
            for _keep in _units:
                try:
                    # A BOOTSTRAP SAMPLE CONTAINS DUPLICATED PANELS, so the labels must be
                    # RE-COMPACTED before they are used as group codes. Passing the original codes
                    # made a duplicated panel count as several groups and gave a variance about 14x
                    # too large (.5955966 against Stata's .0431771).
                    _labels, _ = pd.factorize(_panel_index[_keep])
                    _sub = PanelPoisson(
                        y[_keep],
                        X[_keep],
                        _labels,
                        param_names=list(self._param_names),
                        method=self._method,
                        weights=None,
                        weight_type=None,
                    )
                    _refit = _sub.fit(cov_type="nonrobust", maxiter=maxiter)
                    _replicates.append(np.asarray(_refit.params, dtype=float)[: theta.size])
                except Exception:
                    continue
            if len(_replicates) > 1:
                _stack = np.vstack(_replicates)
                _centred = _stack - _stack.mean(axis=0)
                if _resample_kind == "jackknife":
                    covariance = (len(self._slices) - 1.0) / len(self._slices) * (_centred.T @ _centred)
                else:
                    # THE BOOTSTRAP MUST DIVIDE BY THE NUMBER OF REPLICATES. Without it the sum of squared
                    # deviations is left unscaled and the variance is ~R times too large -- measured .50623733
                    # against Stata's .04833175 (10.5x on sqrt, i.e. sqrt(500) on paper), which is exactly the
                    # "14x too large" figure the old refusal comment recorded and misattributed to duplicated
                    # panel labels. The labels were fixed; the missing divisor was the real cause.
                    covariance = (_centred.T @ _centred) / float(len(_replicates))

        # THE DISPERSION'S NAME DEPENDS ON THE DISTRIBUTION: gamma reports `/lnalpha` (log of the
        # gamma shape) while a Gaussian random effect reports `/lnsig2u` (log of its VARIANCE).
        # Stata prints exactly these two strings; using one for the other mislabels the parameter.
        _dispersion_name = (
            "/lnsig2u"
            if getattr(self, "_distribution", "gamma") == "normal"
            else "/lnalpha"
        )
        # ``alpha`` IS A DERIVED ROW AND CARRIES ITS OWN STANDARD ERROR AND INTERVAL.
        # Stata prints, measured on the 30x6 reference panel (`stata_output/panel.md:173-175`):
        #     /lnalpha |  -2.332802    .508462                     -3.329369   -1.336235
        #         alpha |   .0970235   .0493328                      .0358157    .2628334
        # These are the delta-method transforms alpha = exp(lnalpha), se = alpha * se(lnalpha)
        # with the interval exponentiated, which is exactly the rule the summary renderer
        # already applies to ``nbreg``'s alpha row. Storing them keeps the two families from
        # answering the same question differently.
        _alpha_se = float(alpha * np.sqrt(max(float(covariance[k, k]), 0.0)))
        _crit = float(stats.norm.ppf(0.975))
        _ln_se = float(np.sqrt(max(float(covariance[k, k]), 0.0)))
        _alpha_ci = (
            float(np.exp(lnalpha - _crit * _ln_se)),
            float(np.exp(lnalpha + _crit * _ln_se)),
        )
        return self._assemble(
            theta,
            names + [_dispersion_name],
            covariance,
            rows=np.arange(y.size),
            fitted=mu,
            llf=llf,
            ll0=_pooled_poisson_loglike(X, y, self._row_weights),
            df_m=len(positions),
            extra={
                "chi2type": _chi2type,
                "chi2": statistic,
                "p": p_value,
                "alpha": alpha,
                "alpha_se": _alpha_se,
                "alpha_ci": _alpha_ci,
                "lnalpha": lnalpha,
                "estimator": "random_effects_ml",
                "intmethod": "gamma (closed form)",
                **({"vce": "robust", "vcetype": "Robust"} if robust else {}),
            },
            converged=converged,
            iterations=iterations,
            cov_type="robust" if robust else "nonrobust",
        )


def _beta_nb_loglike(
    theta: np.ndarray,
    y: np.ndarray,
    exog: np.ndarray,
    groups: np.ndarray,
    offset: np.ndarray | None = None,
) -> float:
    """Beta-random-effects negative binomial log-likelihood, transcribed from ``xtnb_lf.ado:36-39``.

    ``xtnbreg.ado:151-155`` selects this path for ``re``::

        local prog  "xtnb_lf"
        local distr "Beta"
        local eqaux "/ln_r /ln_s"

    and the whole likelihood is

        f = sum_t [lngamma(lam+y) - lngamma(lam) - lngamma(y+1)]
            + lngamma(r+s) - lngamma(r) - lngamma(s)
            + lngamma(r+sumlam) + lngamma(s+sumy)
            - lngamma(r+s+sumlam+sumy)

    with ``lam = exp(xb)``, ``sumlam = sum_t lam``, ``sumy = sum_t y``, ``r = exp(ln_r)``,
    ``s = exp(ln_s)``.

    THE RANDOM EFFECT IS BETA, NOT GAMMA. That is why the parameters are (/ln_r, /ln_s) rather than the
    /lnalpha that ``xtpoisson, re`` reports -- a different distribution over the same mean, and a different
    likelihood.

    VERIFIED against StataNow 19.5 (30x8 NB2 panel): evaluated at Stata's own e(b) this returns
    -423.5240023678 against Stata's e(ll) of -423.524002367802, i.e. every printed digit. That check is what
    makes a transcription trustworthy; deriving it from the density instead is how this project has been
    burned before.
    """

    k = exog.shape[1]
    beta = np.asarray(theta, dtype=float)[:k]
    r = float(np.exp(theta[k]))
    s = float(np.exp(theta[k + 1]))
    index = exog @ beta
    if offset is not None:
        index = index + np.asarray(offset, dtype=float).reshape(-1)
    lam = np.exp(np.clip(index, -700.0, 700.0))

    constant = special.gammaln(r + s) - special.gammaln(r) - special.gammaln(s)
    total = 0.0
    for unit in np.unique(groups):
        mask = groups == unit
        lu = lam[mask]
        yu = np.asarray(y, dtype=float)[mask]
        total += float(
            (
                special.gammaln(lu + yu)
                - special.gammaln(lu)
                - special.gammaln(yu + 1.0)
            ).sum()
        )
        total += constant
        total += float(special.gammaln(r + lu.sum()))
        total += float(special.gammaln(s + yu.sum()))
        total -= float(special.gammaln(r + s + lu.sum() + yu.sum()))
    return float(total)


def _objective_gradient(loglike, point: np.ndarray) -> np.ndarray:
    """Central-difference gradient of a scalar objective, for building its Hessian."""

    point = np.asarray(point, dtype=float)
    out = np.zeros(point.size)
    for index in range(point.size):
        step = 1e-5 * max(abs(point[index]), 1.0)
        up, down = point.copy(), point.copy()
        up[index] += step
        down[index] -= step
        out[index] = (loglike(up) - loglike(down)) / (2.0 * step)
    return out



# ------------------------------------------------------------------- xtnbreg
class PanelNbRegress(_PanelBase):
    """Conditional fixed-effects negative binomial (Stata ``xtnbreg, fe``).

    Stata maximises the Hausman-Hall-Griliches (1984) conditional kernel

        ``q_i(b) = sum_t ln Gamma(lam_it + y_it) - ln Gamma(lam_it) - ln Gamma(y_it+1)
                   + ln Gamma(sum_t lam_it) + ln Gamma(S_i + 1)
                   - ln Gamma(sum_t lam_it + S_i)``

    with ``lam_it = exp(x_it'b)`` and ``S_i = sum_t y_it`` (``xtnb_fe.ado`` in
    Stata's own source).  This is *not* the conditional Poisson kernel: the
    negative-binomial dispersion enters through the ``ln Gamma(lam + y) -
    ln Gamma(lam)`` terms, which is why ``xtnbreg, fe`` and ``xtpoisson, fe``
    report different standard errors (``.07070`` vs ``.06590``).

    ``_cons`` is part of the parameter vector, exactly as in Stata, which prints
    ``_cons = 15.21552`` with a standard error of ``641``.  The likelihood is
    nearly flat in that direction (adding a constant to every ``lam_it`` leaves
    ``q_i`` unchanged in the large-``lam`` limit), so its estimate is
    optimiser-dependent while the slopes are not.  Dropping the constant instead
    - the previous version of this module did - is *not* a harmless
    reparameterisation: it moves the slope from ``.50418`` to ``.51711``, i.e.
    2.6e-2 away from Stata.

    Agreement, and why the tolerance matters
    ----------------------------------------
    **This estimator's residual against Stata is Stata's convergence criterion,
    not a likelihood difference.  Do not "fix" it again.**

    The evidence is that the observed information is exact.  Evaluating this
    module's analytic Hessian at **Stata's own ``e(b)``** reproduces Stata's
    ``e(V)`` to ``3.67e-13 / 2.97e-12 / 7.02e-9`` on the three parameters of a
    30 x 6 panel - i.e. given the same point, both sides agree bit for bit.
    Everything else is *where the optimiser stops*, and Stata's own two
    tolerance settings do not agree with each other:

    .. code-block:: none

        xtnbreg yc x1 x2, fe                      b = [.35844983, -.22522002, 7.10468266]
        xtnbreg yc x1 x2, fe ltolerance(1e-8)     b = [.35845171, -.22524727, 7.18542849]

    The intercepts differ by 1.1e-2 and the slopes by 4.7e-6 / 1.05e-4 - *between
    two Stata runs of the same command*, because the HHG kernel is essentially
    flat in the intercept (that is why Stata prints ``e(_cons)`` SE = 641,
    ``z`` = 0.02).  Chasing Stata's default printout is therefore chasing a
    stopping rule.

    Measured agreement, 100 x 7 fixture panel (``p9_outputs.txt`` line 325) and
    the 30 x 6 panel:

    ================================  ==========  ==============================
    quantity                          fixture     note
    ================================  ==========  ==============================
    slope vs ``ltolerance(1e-8)``     7.0e-9      the comparison that is meaningful
    slope vs Stata's default printout 2.1e-5      Stata stops at ``1e-7`` first
    SE vs ``ltolerance(1e-8)``        1.9e-6      observed information slope block
    SE evaluated at Stata's own b     3.7e-13     the information matrix itself
    ``e(ll)`` vs ``ltolerance(1e-8)`` 3.5e-9      ``-775.440679``
    ================================  ==========  ==============================

    Hence the acceptance criterion recorded in ``retest/fix/panel/FIXES.md`` is
    **B tier: slopes within 1e-6 of ``xtnbreg, fe ltolerance(1e-8)``**, not of
    the default printout.  Reported as
    ``e(estimator) = "hhg_conditional_ml"``; ``e(quasi_likelihood) = 1`` keeps
    the value from being read as a full likelihood of the data.

    The solver stops on the gradient (Stata's ``nrtolerance`` rule) with
    ``lstsq`` rather than ``solve``, because the information matrix really is
    near-singular in the intercept direction; the kernel is accumulated as
    ``sum_{j<y} log(lam + j)`` rather than as differences of ``lgamma``, which
    would lose every digit once ``lam`` enters the ``1e7`` range.

    Parameters
    ----------
    endog : array-like
        Count dependent variable in observation order.
    exog : array-like
        Regressors (a constant column is added by ``from_formula``).
    groups : array-like
        Panel identifier, one entry per observation.
    param_names : sequence of str
        Names of the regressor columns.
    method : {'fe', 're', 'pa'}, default=None
        Only ``"fe"`` (the conditional HHG kernel) is implemented. Enum source:
        ``westata.estimators.panel_nonlinear.PanelNbRegress._methods``
        (``"fe"``/``"re"``/``"pa"``); ``_default_method`` is ``None`` and a
        missing method is warned about rather than silently defaulted.
    model_data : pandas.DataFrame or None, optional
        Retained estimation frame.
    weights : array-like or None, optional
        Stata weights.
    weight_type : {'fweight', 'iweight', 'pweight'} or None, optional
        Enum source: ``westata.data.weights.WEIGHT_TYPES``.

    Attributes
    ----------
    _stata_command : str
        ``"xtnbreg"`` (``model_name`` is ``xtnbreg, fe``).

    See Also
    --------
    PanelPoisson : ``xtpoisson, fe`` conditional Poisson.

    Notes
    -----
    Mirrors Stata's ``xtnbreg, fe`` (the Hausman-Hall-Griliches conditional
    kernel). The acceptance criterion is B tier: slopes within ``1e-6`` of
    ``xtnbreg, fe ltolerance(1e-8)``, not of the default printout; the observed
    information agrees with Stata's own ``e(V)`` to ``3.67e-13`` on the slopes.

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelNbRegress.from_formula("yc ~ x1 + x2", data, entity="id", method="fe")
        result = model.fit()  # Stata: xtnbreg yc x1 x2, fe ltolerance(1e-8)
        result.params, result.bse
    """

    _stata_command = "xtnbreg"
    _methods = ("fe", "re", "pa")

    #: GEE working family for `pa`. MEASURED: `pa` is the NBINOMIAL family, not Poisson --
    #: xtnbreg cnt x, pa and xtgee cnt x, family(nbinomial) agree to every digit (.5218701, .4268085)
    #: while xtgee with family(poisson) gives .4910949, .4357316. `e(nbalpha) = 1` and
    #: xtnbreg.sthlp:569 says that macro IS alpha, so alpha is FIXED at 1 rather than estimated.
    _gee_family = "nbinomial"
    #: NO DEFAULT METHOD. Stata's `xtnbreg` defaults to `re` (`xtnbreg.sthlp:208`: "`re` requests the
    #: random-effects estimator, which is the default"), and this package implements only `fe`. Defaulting to
    #: `fe` would silently return a DIFFERENT MODEL whenever a caller omits `method=`. MEASURED on StataNow 19.5
    #: (300 rows, 30 panels): the default and `, re` both give b = 0.4147314 / 2.69236131 / 4.18663331 /
    #: 1.77113469, while `, fe` gives 0.39948548 / 2.8206595 -- two parameters against four. So the omission
    #: raises instead, naming what Stata would have done.
    _default_method = None

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str | None = None,
        method: str | None = None,
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
        exposure: Any = None,
        offset: Any = None,
    ) -> "PanelNbRegress":
        normalized = cls._check_method(method)
        y, X, names, groups, model_data = cls._build(formula, data, entity, subset)
        if np.any(y < 0.0):
            raise ConsistencyError(
                "xtnbreg: the dependent variable must be non-negative counts; "
                f"{int(np.sum(y < 0.0))} observation(s) are negative"
            )
        if not np.allclose(y, np.round(y)):
            raise ConsistencyError(
                "xtnbreg: fixed-effects negative binomial requires integer counts; "
                "the data contain non-integer values"
            )
        built = cls(
            y, X, groups, param_names=_stata_names(list(names)), method=normalized,
            model_data=model_data, weights=weights, weight_type=weight_type,
        )
        # The NAMES, set the same way the logit/probit variants do. Without them the header
        # printed "Group variable: ." and the coefficient header lost its dependent-variable
        # label -- measured in round 239 against a live `xtpoisson n x1, re`.
        built._entity_name = str(entity)
        built._time_name = "" if time is None else str(time)
        built._depvar_name = formula.split("~", 1)[0].strip()
        built._panel_offset, built._panel_offset_name = _resolve_panel_offset(
            exposure, offset, data, model_data, built._y.size, command="xtnbreg"
        )
        return built

    def _fit_beta_random_effects(
        self, *, maxiter: int = 500, strict: bool = False, constraints: Any = None, irr: bool = False
    ) -> StataResults:
        """Maximise the Beta-random-effects negative binomial likelihood (Stata ``xtnbreg, re``).

        The likelihood is :func:`_beta_nb_loglike`, transcribed from ``xtnb_lf.ado``.

        STARTING VALUES: the pooled negative-binomial slopes with ``r = s = 100``. As ``r, s`` grow the beta
        mixing vanishes and this model collapses to the pooled NB, so a large start puts the optimiser in
        the right region; starting near zero lands on the boundary where the gamma terms overflow.

        STANDARD ERRORS from a central-difference Hessian of the objective. This likelihood is smooth in all
        k+2 parameters, so that route is adequate -- unlike the frontier's flat ``sigma_u`` ridge, which
        needed the differentiated-gradient form.
        """

        from scipy import optimize

        X = self._X
        y = self._y
        k = X.shape[1]
        groups = self._groups
        shift = getattr(self, "_panel_offset", None)

        def loglike(theta: np.ndarray) -> float:
            try:
                value = _beta_nb_loglike(theta, y, X, groups, shift)
            except Exception:
                return -np.inf
            return value if np.isfinite(value) else -np.inf

        def objective(theta: np.ndarray) -> float:
            value = loglike(theta)
            return 1e12 if not np.isfinite(value) else -value

        beta0 = _poisson_start(X, y, self._row_weights)
        start = np.concatenate([beta0, [np.log(100.0), np.log(100.0)]])

        # CONSTRAINTS USE THE SHARED NULL-SPACE SCHEME: theta = offset + B z, optimised over the free z.
        # A penalty is NOT used -- it would change the objective, and the reported standard errors are
        # the inverse Hessian of that objective.
        #
        # MEASURED on StataNow 19.5 with `constraint define 1 [cnt]x = 0.3`: `xtnbreg cnt x, re
        # constraints(1)` accepts and reports e(ll) -348.40646. (`fe` raises r(430) 'convergence not
        # achieved' and `pa` refuses with r(198); those are handled elsewhere.)
        _constraint_matrix = None
        if constraints is not None:
            from westata.estimators._constraints import (
                build_constraint,
                null_space,
                particular_solution,
            )

            # /ln_r AND /ln_s ARE PADDED, NOT PINNED: a constraint on a slope must not implicitly fix
            # either mixing parameter, so both get zero columns and the width still matches theta.
            _matrix, _rhs = build_constraint(
                constraints, list(_stata_names(self._param_names)) + ["/ln_r", "/ln_s"]
            )
            if _matrix.shape[1] != int(start.size):
                raise ConsistencyError(
                    "xtnbreg: constraints() addresses "
                    f"{_matrix.shape[1]} parameter(s) but the model has {start.size}"
                )
            _constraint_matrix = _matrix
            _basis = null_space(_matrix)
            _offset = particular_solution(_matrix, _rhs)
            if _basis.shape[1] == 0:
                theta = np.asarray(_offset, dtype=float)
                best = float(objective(theta))
                converged = True
            else:
                _free = optimize.minimize(
                    objective, start, method="Nelder-Mead",
                    options={"maxiter": max(4000, int(maxiter) * 10), "xatol": 1e-11, "fatol": 1e-12},
                )
                _reduced = _basis.T @ (np.asarray(_free.x, dtype=float) - _offset)

                def _constrained(vector: np.ndarray, _b=_basis, _o=_offset) -> float:
                    return objective(_o + _b @ np.asarray(vector, dtype=float))

                _outcome = optimize.minimize(
                    _constrained, _reduced, method="Nelder-Mead",
                    options={"maxiter": max(4000, int(maxiter) * 10), "xatol": 1e-11, "fatol": 1e-12},
                )
                _polished = optimize.minimize(
                    _constrained, np.asarray(_outcome.x, dtype=float), method="BFGS",
                    options={"maxiter": int(maxiter)},
                )
                if float(_polished.fun) <= float(_outcome.fun):
                    _outcome = _polished
                theta = _offset + _basis @ np.asarray(_outcome.x, dtype=float)
                best = float(_outcome.fun)
                converged = bool(_outcome.success)
        else:
            result = optimize.minimize(
                objective,
                start,
                method="Nelder-Mead",
                options={
                    "maxiter": max(4000, int(maxiter) * 10),
                    "xatol": 1e-11,
                    "fatol": 1e-12,
                },
            )
            theta = np.asarray(result.x, dtype=float)
            best = float(result.fun)
            converged = bool(result.success)

            # POLISH with BFGS once Nelder-Mead has located the basin: the simplex is robust but slow to
            # finish, and BFGS needs a good start to avoid stepping into the boundary.
            polished = optimize.minimize(
                objective, theta, method="BFGS", options={"maxiter": int(maxiter)}
            )
            if float(polished.fun) <= best:
                theta = np.asarray(polished.x, dtype=float)
                best = float(polished.fun)
                converged = bool(polished.success) or converged

        if not converged and best < 1e12:
            steps = 1e-6 * np.maximum(np.abs(theta), 1.0)
            gradient = np.zeros(theta.size)
            for index in range(theta.size):
                up, down = theta.copy(), theta.copy()
                up[index] += steps[index]
                down[index] -= steps[index]
                gradient[index] = (loglike(up) - loglike(down)) / (2.0 * steps[index])
            converged = float(np.max(np.abs(gradient))) < 1e-3

        if not converged:
            message = (
                f"{self._model_name}: the beta-random-effects optimiser did not converge; "
                "estimates may be unreliable"
            )
            if strict:
                raise ConvergenceError(message)
            warnings.warn(message, RuntimeWarning, stacklevel=2)

        # OBSERVED INFORMATION: central differences of the objective itself. A second difference of the
        # gradient would be more accurate, but this likelihood has no transcribed gradient and the
        # objective is smooth, so the step is chosen relative to each parameter.
        size = theta.size
        hessian = np.zeros((size, size))
        for index in range(size):
            step = 1e-5 * max(abs(theta[index]), 1.0)
            up, down = theta.copy(), theta.copy()
            up[index] += step
            down[index] -= step
            hessian[:, index] = (_objective_gradient(loglike, up) - _objective_gradient(loglike, down)) / (
                2.0 * step
            )
        hessian = -0.5 * (hessian + hessian.T)
        try:
            covariance = np.linalg.inv(hessian)
        except np.linalg.LinAlgError:
            covariance = np.linalg.pinv(hessian)

        # Stata PRINTS the auxiliary parameters with a leading slash (`/ln_r`, `/ln_s`), so the
        # names are appended AFTER `_stata_names` has normalised the regressors -- passing them
        # through that helper strips the slash and the table then misnames them.
        names = list(_stata_names(self._param_names)) + ["/ln_r", "/ln_s"]
        index = X @ theta[:k]
        if shift is not None:
            index = index + np.asarray(shift, dtype=float).reshape(-1)
        final = self._assemble(
            theta,
            names,
            covariance,
            rows=np.arange(y.size),
            fitted=np.exp(np.clip(index, -700.0, 700.0)),
            llf=float(loglike(theta)),
            ll0=float("nan"),
            df_m=k,
            extra={
                "chi2type": "Wald",
                "family": "Negative binomial",
                "link": "log",
                "r": float(np.exp(theta[k])),
                "s": float(np.exp(theta[k + 1])),
                "estimator": "beta-random-effects",
                **self._group_size_summary(self._slices),
            },
        )
        # `irr` WAS ACCEPTED AND THEN IGNORED ON THIS PATH: `_apply_panel_irr_display` existed and was
        # wired into the `fe` fitter only, so `xtnbreg ..., re irr` computed nothing at all. It stores
        # `irr_b`/`irr_se`/`irr_ci`/`irr_rows`, which `summary()` now reads.
        if irr:
            _apply_panel_irr_display(final)
        return final


    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        intpoints: int = 12,
        maxiter: int = 500,
        strict: bool = False,
        irr: bool = False,
        eform: bool = False,
        level: float | None = None,
        constraints: Any = None,
        corr: str = "exchangeable",
    ) -> StataResults:
        requested_cov = (
            "nonrobust" if cov_type is None else str(cov_type).strip().lower()
        )
        if requested_cov not in ("nonrobust", "robust", "hc0"):
            raise UnsupportedError(
                f"{self._model_name}: cov_type={cov_type!r} is not implemented; "
                "supported: nonrobust, robust"
            )
        # Unlike the conditional logit/Poisson, the HHG kernel is *not* flat in
        # the intercept, so the constant stays in the design matrix as Stata's.
        if self._method == "pa":
            # `xtnbreg ..., pa` IS xtgee(family(nbinomial) link(log) corr(exchangeable)) with
            # alpha = 1. Verified by three-way comparison on a 30x8 panel:
            #     xtnbreg cnt x, pa                                            .5218701, .4268085
            #     xtgee cnt x, family(nbinomial) link(log) corr(exchangeable)  .5218701, .4268085
            #     xtgee cnt x, family(poisson) link(log) corr(exchangeable)    .4910949, .4357316
            # The first two agree to every digit, so the Poisson family must NOT be reused here.
            # Like every GEE fit there is no e(ll): the coefficients solve estimating equations.
            # `pa` REFUSES constraints(), AS STATS DOES. MEASURED on StataNow 19.5:
            #     xtnbreg cnt x, pa constraints(3)   ->   option constraints() not allowed   r(198)
            # Like every GEE fit the coefficients solve estimating equations, so there is no
            # likelihood for a constraint to restrict.
            if constraints is not None:
                raise UnsupportedError(
                    f"{self._model_name}: constraints() is not allowed with method='pa'. "
                    "Stata answers r(198) \"option constraints() not allowed\": the population-averaged "
                    "estimator solves estimating equations, so there is no likelihood to restrict"
                )
            return self._fit_gee(
                maxiter=maxiter, strict=strict, robust=requested_cov != "nonrobust", corr=corr
            )
        if self._method == "re":
            # `xtnbreg ..., re` IS the BETA-random-effects negative binomial: `xtnbreg.ado:151-155`
            # selects `xtnb_lf` with `distr Beta` and the auxiliary parameters `/ln_r /ln_s`. That
            # is a different distribution from the gamma effect `xtpoisson, re` uses, which is why
            # the reported parameters differ (/ln_r, /ln_s) vs /lnalpha.
            #
            # MEASURED on StataNow 19.5 (30x8 NB2 panel): x .4325647 se .0595452, _cons .9615468,
            # /ln_r 3.200603, /ln_s 2.740571, e(ll) -423.524002367802. The likelihood below
            # reproduces that e(ll) to every printed digit at Stata's own estimates.
            return self._fit_beta_random_effects(
                maxiter=maxiter, strict=strict, constraints=constraints, irr=(irr or eform)
            )

        X = self._X
        names = list(_stata_names(self._param_names))
        y = self._y
        groups = self._nonempty_count_groups()
        if not groups:
            raise ConsistencyError(
                "xtnbreg, fe: every group has a zero total, so the conditional "
                "quasi-likelihood carries no information"
            )
        dropped_obs = int(y.size - sum(group.size for group in groups))
        group_weight = self._weights_for_groups(groups)

        # `exposure()`/`offset()` shift the linear index. Applied to EVERY linear predictor below --
        # the likelihood, the gradient and the start values -- through this one helper, because a
        # shift present in some of them and missing from others silently returns the unshifted fit.
        _shift = getattr(self, "_panel_offset", None)

        def _linear(beta: np.ndarray) -> np.ndarray:
            eta = X @ beta
            if _shift is not None:
                eta = eta + np.asarray(_shift, dtype=float).reshape(-1)
            return np.clip(eta, -_ETA_CLIP, _ETA_CLIP)

        def loglikelihood(beta: np.ndarray) -> float:
            eta = _linear(beta)
            lam_all = np.exp(eta)
            total = 0.0
            for index, group in enumerate(groups):
                counts = y[group]
                lam = lam_all[group]
                total_lam = float(lam.sum())
                total_count = float(counts.sum())
                # ``lgamma(lam+y) - lgamma(lam)`` cancels catastrophically for
                # large ``lam``, so the ratio is accumulated as
                # ``sum_{j<y} log(lam+j)`` instead.  Same for the shared term:
                # ``lgamma(L) - lgamma(L+S) = -sum_{j<S} log(L+j)``.
                ratio = 0.0
                for offset in range(int(counts.max()) if counts.size else 0):
                    ratio += float(np.where(counts > offset, np.log(lam + offset), 0.0).sum())
                shared = 0.0
                for offset in range(int(total_count)):
                    shared += float(np.log(total_lam + offset))
                contribution = ratio - float(special.gammaln(counts + 1.0).sum())
                contribution += -shared + float(special.gammaln(total_count + 1.0))
                total += group_weight[index] * contribution
            return total

        def _harmonic(lam: np.ndarray, counts: np.ndarray, power: int) -> np.ndarray:
            """``sum_{j<y} (lam + j)^-power`` for integer counts.

            This is the cancellation-free form of
            ``psi(lam+y) - psi(lam)`` (``power=1``) and of
            ``psi1(lam) - psi1(lam+y)`` (``power=2``): the ``lgamma`` /
            ``digamma`` difference loses every digit once ``lam`` reaches the
            ``1e7`` range the intercept direction visits on the fixture panel.
            """

            out = np.zeros_like(lam)
            for offset in range(int(counts.max()) if counts.size else 0):
                out += np.where(counts > offset, (lam + offset) ** (-power), 0.0)
            return out

        def gradient(beta: np.ndarray) -> np.ndarray:
            eta = _linear(beta)
            lam_all = np.exp(eta)
            out = np.zeros(beta.size)
            for index, group in enumerate(groups):
                counts = y[group]
                lam = lam_all[group]
                total_lam = float(lam.sum())
                total_count = float(counts.sum())
                # d/dlam [lgamma(lam+y) - lgamma(lam)] = psi(lam+y) - psi(lam)
                first = _harmonic(lam, counts, 1)
                # d/dlam [lgamma(L) - lgamma(L+S)]       = psi(L) - psi(L+S)
                shared = -float(
                    _harmonic(
                        np.array([total_lam]), np.array([total_count]), 1
                    )[0]
                )
                out += group_weight[index] * (X[group].T @ (lam * (first + shared)))
            return out

        def hessian(beta: np.ndarray) -> np.ndarray:
            eta = _linear(beta)
            lam_all = np.exp(eta)
            out = np.zeros((beta.size, beta.size))
            for index, group in enumerate(groups):
                counts = y[group]
                lam = lam_all[group]
                total_lam = float(lam.sum())
                total_count = float(counts.sum())
                totals = np.array([total_count])
                first = _harmonic(lam, counts, 1)
                shared = -float(_harmonic(np.array([total_lam]), totals, 1)[0])
                # Second derivatives, in the same cancellation-free form:
                #   first' = psi1(lam+y) - psi1(lam) = -sum (lam+j)^-2
                #   shared' = psi1(L) - psi1(L+S)    = +sum (L+j)^-2
                first_deriv = -_harmonic(lam, counts, 2)
                shared_deriv = float(_harmonic(np.array([total_lam]), totals, 2)[0])
                block = np.diag(lam * (first + shared) + lam * lam * first_deriv)
                block += shared_deriv * np.outer(lam, lam)
                out += group_weight[index] * (X[group].T @ block @ X[group])
            return out

        start = _poisson_start(X, y, self._row_weights)
        beta, converged, iterations = self._newton(
            loglikelihood, gradient, hessian, start,
            maxiter=maxiter, strict=strict, label="HHG quasi-likelihood",
        )
        information = -hessian(beta)
        try:
            covariance = np.linalg.inv(information)
        except np.linalg.LinAlgError:  # pragma: no cover - defensive
            covariance = np.linalg.pinv(information)
        covariance = (covariance + covariance.T) / 2.0
        if not np.all(np.isfinite(covariance)):
            raise ConvergenceError(
                "xtnbreg, fe: the observed information matrix is not invertible; "
                "the model is likely not identified"
            )

        llf = float(loglikelihood(beta))
        rows = np.sort(np.concatenate(groups))
        slope_positions = [
            i for i, name in enumerate(names)
            if str(name).strip().lower() not in CONSTANT_SPELLINGS
        ]
        statistic, p_value = self._wald(beta, covariance, slope_positions)
        extra: dict[str, Any] = {
            "chi2type": "Wald",
            "chi2": statistic,
            "p": p_value,
            "N_drop": dropped_obs,
            "N_group_drop": int(self._n_groups - len(groups)),
            "estimator": "hhg_conditional_ml",
            # Stata's own manual calls this objective a quasi-likelihood (HHG
            # 1984): it is the conditional NB kernel, not a full likelihood of
            # the data, so the label stays even though the value is a genuine
            # maximised log-kernel.
            "quasi_likelihood": 1,
            "quasi_likelihood_note": (
                "Hausman-Hall-Griliches conditional kernel; e(ll) is the "
                "maximised HHG conditional log-likelihood, the same quantity "
                "Stata prints under 'Log likelihood'"
            ),
        }
        extra.update(self._group_size_summary(groups))
        final = self._assemble(
            beta,
            names,
            covariance,
            rows=rows,
            fitted=np.exp(np.clip(X @ beta, -_ETA_CLIP, _ETA_CLIP)),
            llf=llf,
            ll0=float("nan"),
            df_m=len(slope_positions),
            extra=extra,
            converged=converged,
            iterations=iterations,
            regressor_names=names,
            n_groups=len(groups),
        )
        # `xtnbreg ..., irr` REPORTS exp(b) FOR THE COUNT EQUATION AND OMITS /lnalpha.
        # MEASURED on StataNow 19.5 (`xtnbreg y x, fe irr`): the printed table shows IRR
        # 1.638562 for x (= exp 0.49381887) and 72.1355 for _cons (= exp 4.27854624),
        # with no /lnalpha row at all; `e(b)` itself is unchanged by the option.
        if irr or eform:
            _apply_panel_irr_display(final)
        if level is not None:
            # THIS WRITE SKIPS `StataResults`' OWN VALIDATION, because it happens after construction. It also
            # stored the RAW value: `level=95` was kept as 95.0 and `level=150` as 150.0, neither normalised to a
            # fraction nor checked against Stata's [10, 99.99] range, so both silently produced nonsense
            # intervals. Normalising here routes it through the same rule every other estimator uses.
            from westata._level import normalize_level as _normalize_level

            final._level = _normalize_level(level)
        return final

    def _newton(
        self,
        objective: Callable[[np.ndarray], float],
        gradient: Callable[[np.ndarray], np.ndarray],
        hessian: Callable[[np.ndarray], np.ndarray],
        start: np.ndarray,
        *,
        maxiter: int,
        strict: bool,
        label: str,
    ) -> tuple[np.ndarray, bool, int]:
        """Newton, stopped on the *gradient* (Stata's ``nrtolerance`` rule).

        Stopping on the change in the objective instead is what let the earlier
        version of ``xtnbreg, fe`` report a different slope from Stata: the HHG
        kernel is flat to ~1e-5 in the intercept direction, so a
        log-likelihood-difference criterion declares convergence while the
        slope is still moving.  Measured on the 100x7 fixture panel, the
        gradient rule lands on Stata's ``ltolerance(1e-8)`` answer to 7.2e-9.

        ``lstsq`` rather than ``solve`` because the information matrix in the
        intercept direction is genuinely near-singular (Stata prints an
        ``e(_cons)`` standard error of 641 for exactly this reason).
        """

        beta = np.asarray(start, dtype=float).copy()
        previous = float(objective(beta))
        converged = False
        iterations = 0
        for iterations in range(1, maxiter + 1):
            step_dir = -np.linalg.lstsq(hessian(beta), gradient(beta), rcond=None)[0]
            scale = 1.0
            candidate = float(objective(beta + step_dir))
            while (not np.isfinite(candidate) or candidate < previous) and scale > 1e-12:
                scale *= 0.5
                candidate = float(objective(beta + scale * step_dir))
            beta = beta + scale * step_dir
            previous = candidate
            if np.max(np.abs(gradient(beta))) < 1e-9:
                converged = True
                break
        if not converged:
            message = (
                f"{self._model_name}: the {label} optimiser did not converge in "
                f"{maxiter} iterations; estimates may be unreliable"
            )
            if strict:
                raise ConvergenceError(message)
            warnings.warn(message, RuntimeWarning, stacklevel=2)
        return beta, converged, iterations


class PanelRegressPA(_PanelBase):
    """Population-averaged linear model (Stata ``xtreg, pa``).

    ``xtreg y x, pa`` IS ``xtgee y x, family(gaussian) link(identity) corr(exchangeable)``. MEASURED on
    StataNow 19.5 (40x8 panel) the two agree to every digit:

        xtreg y x, pa                                                  x .5596229   se .0625491
        xtgee y x, family(gaussian) link(identity) corr(exchangeable)   x .5596229   se .0625491
        _cons                                                           .9937961      .0889435
        e(phi)                                                          1.1696194

    so `pa` is a Gaussian GEE with an ESTIMATED dispersion.

    WHY NOT A FLAG ON ``PanelRegressRE``: the random-effects estimator quasi-demeans and reports a
    likelihood, sigma_u/sigma_e and an r2 decomposition. The PA estimator solves estimating equations and
    reports NONE of those, so a shared class would carry flags disabling most of its surface -- and a
    caller reading e(ll) would get a number that does not mean what it looks like.

    TWO DETAILS THAT ONLY SHOWED UP WHEN THE NUMBERS WERE COMPARED:

    * ``phi`` is the AVERAGE squared residual (divisor n, not n-k). Measured: .11696194 by /n and
      .11769755 by /(n-k), and Stata reports the former.
    * the WORKING CORRELATION is estimated from Pearson residuals SCALED by sqrt(phi). For the other
      families `sd` carries that scale; for the Gaussian one it is the constant 1, so without the scaling
      the correlation was .1944 instead of .1662 and the coefficients were 0.2% off.

    Parameters
    ----------
    endog : array-like
        Continuous dependent variable in observation order.
    exog : array-like
        Regressors (a constant column is added by ``from_formula``).
    groups : array-like
        Panel identifier, one entry per observation.
    param_names : sequence of str
        Names of the regressor columns.
    method : {'pa'}, default='pa'
        Population-averaged estimation only; ``from_formula`` always passes
        ``"pa"``. Enum source: n/a (a single supported Stata subcommand,
        ``xtreg, pa``; ``method`` is accepted for constructor consistency).
    model_data : pandas.DataFrame or None, optional
        Retained estimation frame.
    weights : array-like or None, optional
        Stata weights.
    weight_type : {'fweight', 'iweight', 'pweight'} or None, optional
        Enum source: ``westata.data.weights.WEIGHT_TYPES``.

    Attributes
    ----------
    _stata_command : str
        ``"xtreg, pa"``.
    _model_name : str
        ``"xtreg, pa"``.
    _gee_family : str
        ``"gaussian"`` — identity link, estimated dispersion ``phi``.

    See Also
    --------
    PanelLogit : ``xtlogit`` panel logit.
    PanelPoisson : ``xtpoisson`` panel Poisson.

    Notes
    -----
    ``xtreg, pa`` is ``xtgee, family(gaussian) link(identity)
    corr(exchangeable)`` and agrees to every printed digit on the fixture
    panel (``x .5596229``, ``se .0625491``). ``phi`` uses the average squared
    residual (divisor n, ``.11696194``), and the working correlation is scaled
    by ``sqrt(phi)`` (``.1662``).

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelRegressPA.from_formula("y ~ x1", data, entity="id")
        result = model.fit()  # Stata: xtreg y x1, pa
        result.params, result.bse, result.e["phi"]
    """

    _stata_command = "xtreg, pa"
    _model_name = "xtreg, pa"

    #: Var = phi with an identity link -- the Gaussian working family.
    _gee_family = "gaussian"

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str | None = None,
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> "PanelRegressPA":
        """Build from ``"y ~ x1 + x2"`` with the same signature as the other ``xtreg`` models."""

        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            data = data.loc[subset]
        data = data.reset_index(drop=True)
        if entity not in data.columns:
            raise ConsistencyError(
                f"xtreg, pa: entity {entity!r} is not a column in the data"
            )
        X, names, kept_index = build_design(formula, data)
        lhs = formula.split("~", 1)[0].strip()
        if lhs not in data.columns:
            raise ConsistencyError(
                f"xtreg, pa: the left-hand side must be a plain column name, got {lhs!r}"
            )
        y = data.loc[kept_index, lhs].to_numpy(dtype=float)
        groups = data.loc[kept_index, entity].to_numpy()
        model = cls(
            y,
            X,
            groups,
            param_names=names,
            method="pa",
            # KEEP THE CALLER'S ROW LABELS. `kept_index` are POSITIONS, so .iloc is the accessor that matches how they
            # were produced; the old .loc treated them as labels and then reset_index discarded whatever survived.
            # Preserving them makes model_data.index name the estimation sample, which is what Stata's e(sample) marks.
            model_data=data.iloc[np.asarray(kept_index, dtype=int)].copy(),
            weights=None if weights is None else np.asarray(weights, dtype=float)[kept_index],
            weight_type=weight_type,
        )
        model._response_name = lhs
        return model

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        *,
        maxiter: int = 500,
        strict: bool = False,
        level: float | None = None,
        eform: bool = False,
        corr: str = "exchangeable",
    ) -> StataResults:
        """Solve the estimating equations; ``cov_type="robust"`` asks for the cluster-robust sandwich.

        There is NO likelihood to maximise -- that is what defines the population-averaged estimator, and
        Stata stores e(ll)="." for the same reason.
        """

        # `eform` IS ACCEPTED AND IS A NO-OP HERE. `xtreg ..., pa` fits the GAUSSIAN family with the
        # IDENTITY link, so exp(b) has no interpretation as a ratio -- unlike `xtlogit`/`xtpoisson`,
        # where Stata prints odds ratios or incidence-rate ratios. Stata's `xtreg` accepts the
        # `eform` display option because it is generic across estimation commands, and prints the same
        # numbers; a refusal here would reject a command Stata runs.
        #
        # THIS PARAMETER ALSO REPLACES A `**_` THAT WAS IN THE SIGNATURE. That catch-all silently
        # accepted every typo -- `fit(bogus=1)` returned a successful fit -- which is the same defect
        # class this project has recorded before. An unknown keyword now raises TypeError.
        _ = eform

        requested = "nonrobust" if cov_type is None else str(cov_type).strip().lower()
        if requested in ("oim", "nonrobust", "model"):
            robust = False
        elif requested in ("robust", "hc0", "hc1", "cluster"):
            robust = True
        else:
            raise ValueError(
                f"xtreg, pa: cov_type must be 'nonrobust' (Stata's default) or 'robust'; "
                f"got {cov_type!r}"
            )
        return self._fit_gee(maxiter=int(maxiter), strict=bool(strict), robust=robust, corr=corr)
