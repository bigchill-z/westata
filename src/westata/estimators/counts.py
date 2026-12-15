"""Zero-inflated and truncated count models.

==============================  ==================================
westata                         Stata
==============================  ==================================
``ZeroInflatedPoisson``         ``zip``
``ZeroInflatedNegativeBinomial``  ``zinb``
``TruncatedPoisson``            ``ztp`` / ``tpoisson`` / ``tpois``
``TruncatedNegativeBinomial``   ``tnbreg``
==============================  ==================================

Likelihoods
-----------
Zero-inflated (inflation probability ``pi = logistic(w'g)``, ``f`` the Poisson
or negative-binomial mass)::

    P(y = 0) = pi + (1 - pi) f(0; mu)
    P(y = k) = (1 - pi) f(k; mu),   k > 0

With ``inflate is None`` there is no mixture: ``P(y = k) = f(k; mu)`` and the
model *is* the plain Poisson / negative binomial of
:mod:`westata.estimators.discrete`.  That degenerate case is the strongest
available correctness check and is covered by a regression test.

Truncated counts, observed only for integers in ``[lower, upper]``::

    P(y = k | lower <= k <= upper) = f(k; mu) / (F(upper) - F(lower - 1))

Zero truncation (``ztp`` / ``tnbreg``) is the special case ``lower = 1``.

Why not wrap statsmodels?
-------------------------
statsmodels offers ``ZeroInflatedPoisson``/``ZeroInflatedNegativeBinomialP``,
but its inflation equation is written with the opposite sign convention from
Stata's ``inflate()`` and its finite-difference Hessian is not what Stata
reports; it has no truncated-count model at all.  Wrapping would therefore
leave one convention per family and no way to test the likelihood itself, so
the likelihoods here are written out explicitly and verified two ways: against
a hand-written ``sum(log ...)`` in the tests, and against captured StataNow
19.5 output in ``tests/conformance/stata_fixtures/p6p7_outputs.txt``.

What *is* reused is all the surrounding machinery: these classes subclass
:class:`westata.estimators.discrete._DiscreteBase`, so parameter naming,
``cov_type`` dispatch, the convergence policy (``strict=True`` raises
:class:`~westata.errors.ConvergenceError`) and the ``StataResults`` assembly are
shared with ``poisson``/``nbreg``.  Only the likelihood, the start values and
the constant-only baseline are new.

Stata reporting notes
---------------------
* ``e(ll_0)`` is Stata's "constant-only model": the *main* equation reduced to a
  constant, with the inflation equation (and the NB dispersion) left as
  specified.  This matters: ``e(chi2)``, ``e(p)`` and ``e(r2_p)`` are all
  relative to it, and using ``mean(y)`` as the null instead makes ``zip``
  report chi2 657.68 where Stata reports 248.04.
* ``e(df_m)`` counts only the main-equation regressors beyond the constant, so
  ``zip y x1, inflate(x1)`` prints ``LR chi2(1)`` even though it estimates four
  parameters (``e(rank)`` is 4).
* The NB dispersion is parameterised as ``alpha`` with ``Var = mu +
  alpha*mu^2`` (Stata's NB2) and estimated on the log scale, so the reported
  coefficient is ``/lnalpha`` exactly as ``nbreg``/``zinb``/``tnbreg`` print it;
  ``e(alpha)`` is the exponentiated value.
* Robust/cluster VCEs are passed through to statsmodels' sandwich and are *not*
  yet verified against Stata ``vce(robust)``; the default observed-information
  covariance is verified (ztp: .0350626/.04102 vs Stata .0350626/.04102).
"""

from __future__ import annotations

from typing import Any, Mapping, TypeVar

import numpy as np
import pandas as pd
from scipy import special, stats
from scipy.stats import norm
from scipy.special import gammaln

from statsmodels.base.model import (
    GenericLikelihoodModel,
    GenericLikelihoodModelResults,
)

from westata.errors import ConsistencyError, ConvergenceError, UnsupportedError
from westata.estimators.discrete import (
    _DiscreteBase,
    _chi2_pvalue,
    _iteration_count,
    _poisson_newton,
    _richardson_hessian,
    _wald_statistic,
)
from westata.formula.factor import build_design
from westata.results.base import StataResults

__all__ = [
    "TruncatedNegativeBinomial",
    "TruncatedPoisson",
    "ZeroInflatedNegativeBinomial",
    "ZeroInflatedPoisson",
]

#: Largest linear predictor fed through ``exp``.  Beyond this the density is
#: numerically zero anyway, and clipping keeps ``mu`` finite so the optimiser
#: sees ``-inf`` instead of NaN when it wanders.
_ETA_CLIP = 700.0


# --------------------------------------------------------------------- weights

#: Weights the truncated count commands accept.  MEASURED on StataNow 19.5 with
#: ``ztp``/``tpoisson``/``tnbreg``: ``fweight``, ``iweight`` and ``pweight`` are
#: all accepted, and ``aweight`` is refused everywhere with r(101) "aweights not
#: allowed".  That is the reverse of ``mvreg``/``eivreg``/``manova`` (which take
#: ``fweight``/``aweight`` and refuse ``iweight``/``pweight``), so the option set
#: cannot be shared between the two families.
_TRUNCATION_WEIGHT_TYPES: tuple[str, ...] = ("fweight", "iweight", "pweight")

_TRUNCATION_WEIGHT_ALIASES: dict[str, str] = {
    "fweight": "fweight",
    "fw": "fweight",
    "frequency": "fweight",
    "iweight": "iweight",
    "iw": "iweight",
    "importance": "iweight",
    "pweight": "pweight",
    "pw": "pweight",
    "sampling": "pweight",
}

#: Weight spellings Stata understands but REJECTS for these commands.  Naming
#: them separately keeps the error message truthful ("Stata refuses aweight")
#: instead of pretending the option was never heard of.
_REFUSED_TRUNCATION_WEIGHTS: dict[str, str] = {
    "aweight": "aweights not allowed",
    "aw": "aweights not allowed",
    "analytic": "aweights not allowed",
}


def _truncation_weight_type(weight_type: Any, weights: Any, command: str) -> str | None:
    """Resolve the weight type, refusing what Stata refuses, for a truncated count model."""

    if weights is None:
        if weight_type is not None:
            raise ConsistencyError(
                f"{command}: weight_type={weight_type!r} was given without any weights"
            )
        return None
    if weight_type is None:
        # Stata NEVER infers the weight type from the prefix alone ([U] 20.24):
        # `ztp y x1 [w=w]` is an error, not a guess.  Defaulting to iweight here
        # would answer a question Stata insists on having answered explicitly.
        raise ConsistencyError(
            f"{command}: weights were given without weight_type. Stata never infers the "
            "weight type; pass weight_type='fweight', 'iweight' or 'pweight'."
        )
    requested = str(weight_type).strip().lower()
    if requested in _REFUSED_TRUNCATION_WEIGHTS:
        raise ConsistencyError(
            f"{command}: {requested} is not allowed. Stata REJECTS it for this command "
            f'(r(101) "{_REFUSED_TRUNCATION_WEIGHTS[requested]}"); use fweight, iweight '
            "or pweight instead."
        )
    if requested not in _TRUNCATION_WEIGHT_ALIASES:
        allowed = " or ".join(repr(kind) for kind in _TRUNCATION_WEIGHT_TYPES)
        raise ConsistencyError(
            f"{command}: weight_type must be {allowed}; got {weight_type!r}"
        )
    return _TRUNCATION_WEIGHT_ALIASES[requested]


def _truncation_weight_values(
    weights: Any,
    weight_type: str | None,
    data: pd.DataFrame,
    kept_index: Any,
    command: str,
) -> np.ndarray | None:
    """Resolve the weight column on the rows the design kept."""

    if weights is None:
        return None
    if not isinstance(weights, str):
        raise ConsistencyError(
            f"{command}: weights must be the NAME of a column, not a "
            f"{type(weights).__name__}; pass e.g. weights='w'"
        )
    if weights not in data.columns:
        raise ConsistencyError(
            f"{command}: weights names {weights!r}, which is not in the data; "
            f"columns are {list(data.columns)}"
        )
    values = data.loc[kept_index, weights].to_numpy(dtype=float)
    if not np.all(np.isfinite(values)):
        raise ConsistencyError(f"{command}: the weights contain non-finite values")
    if np.any(values <= 0.0):
        raise ConsistencyError(
            f"{command}: weights must be strictly positive; "
            f"{int(np.sum(values <= 0.0))} observation(s) have a weight <= 0"
        )
    if weight_type == "fweight" and not np.allclose(values, np.round(values)):
        # MEASURED: `ztp y x1 [fw=wf], ll(0)` with wf = 0.5 + 0.25*(i%4) gives
        # r(401) "may not use noninteger frequency weights", while `[iw=wf]` and
        # `[pw=wf]` are accepted with the same non-integer column.
        raise ConsistencyError(
            f"{command}: may not use noninteger frequency weights; an fweight must "
            "count whole observations (use iweight for a non-integer scale)"
        )
    return values


def _resolve_shift_like(
    value: Any,
    data: pd.DataFrame,
    kept_index: Any,
    command: str,
    label: str,
) -> np.ndarray | None:
    """Resolve Stata's ``offset(varname)`` / ``exposure(varname)`` to a vector.

    Unlike the weight resolver this accepts an ARRAY as well as a column name: ``offset`` is a
    prediction shift rather than a data weight, so there is nothing semantically wrong with
    passing values already in memory.  An exposure must be strictly positive because it enters
    the predictor inside a logarithm; an offset may take any finite value.
    """

    if value is None:
        return None
    if isinstance(value, str):
        if value not in data.columns:
            raise ConsistencyError(
                f"{command}: {label} names {value!r}, which is not in the data; "
                f"columns are {list(data.columns)}"
            )
        values = data.loc[kept_index, value].to_numpy(dtype=float)
    else:
        array = np.asarray(value, dtype=float).reshape(-1)
        if array.size == len(data):
            values = array[np.asarray(kept_index)]
        else:
            values = array
        if values.size != len(np.asarray(kept_index)):
            raise ConsistencyError(
                f"{command}: {label} has {values.size} entries but the estimation sample "
                f"has {len(np.asarray(kept_index))} rows"
            )
    if not np.all(np.isfinite(values)):
        raise ConsistencyError(f"{command}: {label} contains non-finite values")
    if label == "exposure" and np.any(values <= 0.0):
        raise ConsistencyError(
            f"{command}: exposure must be strictly positive: it enters the linear "
            "predictor as ln(exposure)"
        )
    return values


# ----------------------------------------------------------------- mass functions


def _poisson_logpmf(y: np.ndarray, mu: np.ndarray) -> np.ndarray:
    """Poisson log mass, evaluated without leaving ``[0, 1]`` probabilities."""

    return y * np.log(mu) - mu - gammaln(y + 1.0)


def _nb_terms(mu: np.ndarray, alpha: float) -> tuple[float, np.ndarray]:
    """``(size, p)`` of the NB2 mass written as ``nbinom(size, p)``.

    Stata's ``alpha`` satisfies ``Var = mu + alpha*mu^2``, i.e.
    ``size = 1/alpha`` and ``p = size / (size + mu)``.
    """

    size = 1.0 / max(alpha, 1e-12)
    return size, size / (size + mu)


def _nb_logpmf(y: np.ndarray, mu: np.ndarray, alpha: float) -> np.ndarray:
    size, p = _nb_terms(mu, alpha)
    if alpha < 1e-4 and np.max(y) < 10000 and np.all(y == np.floor(y)):
        # Factor size**y out of the rising factorial before taking logs.
        # Near the Poisson limit subtracting two large lgamma values loses digits.
        a = 1.0 / size
        correction = np.r_[0.0, np.log1p(a * np.arange(int(np.max(y)))).cumsum()]
        return (
            correction[y.astype(int)] + y * np.log(mu) - gammaln(y + 1)
            - (size + y) * np.log1p(a * mu)
        )
    return (
        gammaln(y + size)
        - gammaln(size)
        - gammaln(y + 1.0)
        + size * np.log(p)
        + y * np.log(np.maximum(1.0 - p, 1e-300))
    )


def _nb1_terms(mu: np.ndarray, delta: float) -> tuple[np.ndarray, np.ndarray]:
    """``(size, p)`` of the NB1 mass written as ``nbinom(size, p)``.

    NB1 IS A DIFFERENT DISTRIBUTION FROM NB2, not the same one renamed. NB1 has a LINEAR variance
    function ``Var = mu*(1 + delta)``, so its size parameter DEPENDS ON ``mu``:
    ``size = mu/delta`` and ``p = 1/(1 + delta)``. NB2 instead has ``Var = mu + alpha*mu^2`` with a
    CONSTANT ``size = 1/alpha``. MEASURED on StataNow 19.5, ``tnbreg y x1 x2, ll(1)
    dispersion(constant)`` reports ``e(b) = 0.7897227129184197, -0.4163072733019305,
    -0.23240269550331813, -3.411713355729364`` with ``ll = -412.8440006982596`` and the last
    parameter NAMED ``lndelta`` -- Stata spells the NB1 dispersion ``delta`` and the NB2 one
    ``alpha``, which is the clearest signal that they are not interchangeable.
    """

    bounded = max(float(delta), 1e-12)
    return mu / bounded, 1.0 / (1.0 + bounded)


def _nb1_logpmf(y: np.ndarray, mu: np.ndarray, delta: float) -> np.ndarray:
    size, p = _nb1_terms(mu, delta)
    return (
        gammaln(y + size)
        - gammaln(size)
        - gammaln(y + 1.0)
        + size * np.log(p)
        + y * np.log(np.maximum(1.0 - p, 1e-300))
    )


# ---------------------------------------------------------- statsmodels backend


def _inflation_cdf(index: np.ndarray, link: str) -> np.ndarray:
    """Both links are symmetric, so CDF(-index) gives the count share."""
    return special.ndtr(index) if link == "probit" else special.expit(index)


class _CountResults(GenericLikelihoodModelResults):
    """Results object the generic likelihood needs to look like a real fit.

    ``GenericLikelihoodModelResults`` already supplies ``params``, ``llf``,
    ``aic``, ``bic``, ``cov_params`` and ``predict``; the two pieces the
    :class:`._DiscreteBase` plumbing expects and it does not provide are
    ``resid_response`` (response minus fitted) and ``llnull`` (Stata's
    constant-only baseline, which the model knows how to compute).
    """

    @property
    def resid_response(self) -> np.ndarray:
        return np.asarray(self.model.endog, dtype=float) - np.asarray(
            self.predict(), dtype=float
        )

    @property
    def llnull(self) -> float:
        return self.model.null_loglike()


class _CountLikelihood(GenericLikelihoodModel):
    """One explicit count likelihood, optimised by statsmodels' machinery.

    Parameters are ordered ``[beta, gamma, lnalpha]``, where ``gamma`` is
    present only when an inflation equation was given and ``lnalpha`` only for
    a negative binomial.  Keeping the dispersion on the log scale (as ``nbreg``
    reports it) means no delta-method rescaling is needed afterwards, unlike
    :class:`westata.estimators.discrete.NegativeBinomial`.

    The truncation/zero-inflation switch is explicit rather than implied: the
    two are never combined, but the branch order keeps that obvious.
    """

    results_class = _CountResults

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        family: str = "poisson",
        inflate_exog: Any = None,
        lower: float | None = None,
        upper: float | None = None,
        weights: Any = None,
        offset: Any = None,
        exposure: Any = None,
        dispersion: str = "mean",
        inflate_link: str = "logit",
        **kwargs: Any,
    ) -> None:
        if family not in ("poisson", "nb"):
            raise ValueError(f"unknown count family {family!r}")
        self.family = family
        # THE INFLATION EQUATION HAS A LINK, and `zip`/`zinb` accept `probit` for it.
        # MEASURED on StataNow 19.5 (800 rows, 30% inflated): `zinb y x1 x2, inflate(x1)` gives
        # ll -1064.6929328298 while the SAME call with `probit` gives -1064.6924493636 and different
        # inflation coefficients (-0.05787040 vs -0.03569080 on x1). So the option really changes
        # the estimate and cannot be accepted-and-ignored. The count equation is untouched.
        key = str(inflate_link).strip().lower()
        if key not in ("logit", "probit"):
            raise ValueError(
                f"unknown inflation link {inflate_link!r}; Stata offers 'logit' or 'probit'"
            )
        self._inflate_link = key
        # THE DISPERSION HAS TO TRAVEL WITH THE LIKELIHOOD OBJECT. `_make_sm_model` builds a FRESH
        # `_CountLikelihood`, so setting `_dispersion` on the estimator alone left this object at its
        # default: `tnbreg ..., dispersion(constant)` fitted NB2 and reported ll = -411.5060280967
        # where Stata gives -412.8440006986. MEASURED after passing it through: b agrees with
        # StataNow 19.5 to 5e-8 and ll to 3e-10.
        self._dispersion = (
            "constant" if str(dispersion).strip().lower() in ("constant", "nb1", "linear")
            else "mean"
        )
        # WEIGHTS MULTIPLY THE LOG-LIKELIHOOD, as Stata does for ``ztp``/``tnbreg``: ``fweight``,
        # ``iweight`` and ``pweight`` all enter the likelihood the same way and differ ONLY in what
        # ``e(N)`` reports and (for ``pweight``) in the VCE. MEASURED: `ztp y x1 [fw=w]` and
        # `[iw=w]` give bit-identical coefficients, standard errors and ``e(ll)`` while ``e(N)`` is
        # 1200 versus 400, and ``[pw=w]`` gives the same point estimates again with a sandwich VCE.
        # Row expansion (which is how ``fweight`` works for ``logit``/``poisson``) would reproduce
        # the same likelihood for an integer ``fweight`` but not for a non-integer ``iweight``.
        self._weights = (
            None if weights is None else np.asarray(weights, dtype=float).reshape(-1)
        )
        self._inflate_exog = (
            None if inflate_exog is None else np.asarray(inflate_exog, dtype=float)
        )
        self.lower = lower
        self.upper = upper
        self._null_loglike: float | None = None
        # Stata's ``offset()`` and ``exposure()`` both shift the log mean: an offset is added to
        # the linear predictor as given, an exposure inside the logarithm (``mu = exp(xb)*expo``).
        # Keeping them as one ``eta`` shift means the likelihood, the null model and the
        # covariance all see the same predictor without three plumbing paths.
        #
        # MEASURED (400-row fixture, default_rng(77)): `ztp y x1 x2, offset(off)` gives
        # b = [0.57668747, -0.257139, 0.14486013], ll = -456.14783920; `exposure(expo)` gives
        # b = [0.56552092, ...], ll = -495.34058146. Both options are accepted by zip, zinb,
        # ztp, tpoisson and tnbreg -- rejecting them here was a gap in this package, not a
        # Stata limitation.
        self._offset = (
            None
            if offset is None
            else np.asarray(offset, dtype=float).reshape(-1)
        )
        self._exposure = (
            None
            if exposure is None
            else np.asarray(exposure, dtype=float).reshape(-1)
        )
        if self._offset is not None and self._exposure is not None:
            raise ValueError(
                "count model: offset and exposure are alternatives in Stata "
                "(offset() shifts the index, exposure() scales the mean); pass one"
            )

        n_main = np.asarray(exog, dtype=float).shape[1]
        n_inflate = 0 if self._inflate_exog is None else self._inflate_exog.shape[1]
        n_extra = n_inflate + (1 if family == "nb" else 0)

        super().__init__(endog, exog, **kwargs)

        if n_extra:
            # statsmodels sizes its parameter vector from ``exog_names``; the
            # real names are supplied by the westata wrapper, these are only
            # placeholders that keep the generic model consistent.
            self.exog_names.extend([f"param{i + 1}" for i in range(n_extra)])
            self.k_extra = n_extra
            self.nparams = n_main + n_extra

        # Keep statsmodels' own bookkeeping self-consistent so its results
        # constructor does not emit "df_model/df_resid differs from k_params"
        # warnings.  These values are *not* what westata reports: ``_DiscreteBase``
        # supplies ``e(df_m)``/``df_model`` from Stata's convention (main-equation
        # regressors beyond the constant, excluding inflation and dispersion).
        self.df_model = float(n_main - self.k_constant)
        self.df_resid = float(np.asarray(endog).shape[0] - self.nparams)

    # ------------------------------------------------------------ parameters
    @property
    def start_params(self) -> np.ndarray:
        """Start from a plain Poisson / log-OLS fit, as Stata does."""

        log_y = np.log(np.maximum(np.asarray(self.endog, dtype=float), 0.5))
        # Regress on the SHIFTED target: fitting ``log(y)`` on ``X`` while the model predicts
        # ``X b + offset`` biases the starting point by the offset and, with a large one, puts the
        # optimiser many iterations away from the answer.  ``log_y - shift = X b`` is the same
        # least-squares problem the model actually solves.
        shift = np.zeros_like(log_y)
        if self._offset is not None:
            shift = shift + self._offset
        if self._exposure is not None:
            shift = shift + np.log(self._exposure)
        beta0, *_ = np.linalg.lstsq(self.exog, log_y - shift, rcond=None)

        parts = [np.asarray(beta0, dtype=float)]
        if self._inflate_exog is not None:
            share_zero = float(np.mean(np.asarray(self.endog, dtype=float) == 0.0))
            share_zero = min(max(share_zero, 1e-3), 0.95)
            gamma0 = np.zeros(self._inflate_exog.shape[1])
            gamma0[0] = np.log(share_zero / (1.0 - share_zero))
            parts.append(gamma0)
        if self.family == "nb":
            counts = np.asarray(self.endog, dtype=float)
            mean = max(float(np.mean(counts)), 1e-6)
            variance = float(np.var(counts))
            alpha0 = max((variance - mean) / max(mean**2, 1e-12), 0.1)
            parts.append(np.array([np.log(alpha0)]))
        return np.concatenate(parts)

    def _shift_vector(self, rows: int) -> np.ndarray | None:
        """``offset + ln(exposure)`` as one additive vector, or ``None`` when there is no shift.

        Returning ``None`` rather than zeros lets the caller keep the plain-mean shortcut, which
        is both faster and the exact Stata value when no offset is present.
        """

        if self._offset is None and self._exposure is None:
            return None
        shift = np.zeros(rows)
        if self._offset is not None:
            shift = shift + self._offset
        if self._exposure is not None:
            shift = shift + np.log(self._exposure)
        return shift

    def _shifted_eta(self, eta: np.ndarray) -> np.ndarray:
        """Add the offset/exposure shift and clip, so ``exp`` cannot overflow.

        An offset enters the index directly; an exposure enters inside the logarithm
        (``mu = exp(xb) * exposure``), which is the same thing once logged.  Applying the
        shift BEFORE the clip matters: clipping first and then adding a large offset could
        still overflow ``exp``.
        """

        if self._offset is not None:
            eta = eta + self._offset
        if self._exposure is not None:
            eta = eta + np.log(self._exposure)
        return np.clip(eta, -_ETA_CLIP, _ETA_CLIP)

    def _split(self, params: np.ndarray) -> tuple[np.ndarray, np.ndarray | None, float | None]:
        """Unpack ``[beta, gamma, lnalpha]`` into mean, pi-index and alpha."""

        params = np.asarray(params, dtype=float).reshape(-1)
        k = self.exog.shape[1]
        eta = self._shifted_eta(self.exog @ params[:k])
        mu = np.exp(eta)

        gamma = None
        if self._inflate_exog is not None:
            m = self._inflate_exog.shape[1]
            gamma = self._inflate_exog @ params[k : k + m]
        alpha = None
        if self.family == "nb":
            # ONE SLOT, TWO DISTRIBUTIONS: NB2 reads it as `alpha` (Var = mu + alpha*mu^2), NB1 as
            # `delta` (Var = mu*(1 + delta)). Both are estimated on the log scale, so the same
            # exponentiation is right for either; which one it means is decided by
            # `_dispersion`, and the accessors below dispatch on it.
            alpha = float(np.exp(np.clip(params[-1], -_ETA_CLIP, _ETA_CLIP)))
        return mu, gamma, alpha

    # ------------------------------------------------------------ likelihood
    def _log_mass(self, mu: np.ndarray, alpha: float | None) -> np.ndarray:
        if alpha is None:
            return _poisson_logpmf(np.asarray(self.endog, dtype=float), mu)
        if getattr(self, "_dispersion", "mean") == "constant":
            return _nb1_logpmf(np.asarray(self.endog, dtype=float), mu, alpha)
        return _nb_logpmf(np.asarray(self.endog, dtype=float), mu, alpha)

    def _log_truncation(self, mu: np.ndarray, alpha: float | None) -> np.ndarray:
        """``log(F(upper) - F(lower - 1))``, the truncation normaliser."""

        assert self.lower is not None
        if self.lower == 1 and self.upper is None:
            return np.log(self._positive_mass(mu, alpha))
        return self._log_interval(mu, alpha, shift=0)

    def _positive_mass(self, mu, alpha):
        if alpha is None:
            log_zero = -mu
        elif self._dispersion == "constant":
            log_zero = -mu * (np.log1p(alpha) / alpha)
        else:
            log_zero = -np.log1p(alpha * mu) / alpha
        return -np.expm1(log_zero)

    def _log_interval(self, mu, alpha, *, shift):
        # y f_r(y) = mu f_{r+1}(y-1) for NB with unchanged success probability.
        assert self.lower is not None
        below = self.lower - 1 - shift
        if alpha is None:
            dist, args = stats.poisson, (mu,)
        else:
            terms = _nb1_terms if self._dispersion == "constant" else _nb_terms
            size, prob = terms(mu, alpha)
            dist, args = stats.nbinom, (size + shift, prob)
        if self.upper is None:
            return dist.logsf(below, *args)
        upper = self.upper - shift
        # Subtract in the smaller tail to preserve narrow intervals.
        left = dist.cdf(below, *args)
        mass = np.where(
            left > 0.5,
            dist.sf(below, *args) - dist.sf(upper, *args),
            dist.cdf(upper, *args) - left,
        )
        return np.log(np.maximum(mass, 1e-300))

    def loglikeobs(self, params: np.ndarray) -> np.ndarray:
        values = self._unweighted_loglikeobs(params)
        if self._weights is None:
            return values
        return self._weights * values

    def _unweighted_loglikeobs(self, params: np.ndarray) -> np.ndarray:
        mu, gamma, alpha = self._split(params)
        log_f = self._log_mass(mu, alpha)

        if self.lower is not None:
            return log_f - self._log_truncation(mu, alpha)

        if gamma is None:
            return log_f

        # Zero-inflated: P(0) = pi + (1-pi) f(0), P(k>0) = (1-pi) f(k).
        # Both logarithms are taken in log-space (log sigmoid / log 1-sigmoid)
        # so a near-certain structural zero cannot underflow to log(0).
        gamma = np.clip(gamma, -_ETA_CLIP, _ETA_CLIP)
        if getattr(self, "_inflate_link", "logit") == "probit":
            # pi = Phi(gamma), so log pi = log Phi(gamma) and log(1-pi) = log Phi(-gamma). Keeping
            # those in log space means a near-certain structural zero cannot underflow.
            log_pi = stats.norm.logcdf(gamma)
            log_one_minus = stats.norm.logcdf(-gamma)
        else:
            log_pi = -np.logaddexp(0.0, -gamma)
            log_one_minus = -np.logaddexp(0.0, gamma)
        log_zero = np.logaddexp(log_pi, log_one_minus + self._zero_log_mass(mu, alpha))
        y = np.asarray(self.endog, dtype=float)
        return np.where(y == 0.0, log_zero, log_one_minus + log_f)

    def _has_analytic_score(self, params: np.ndarray) -> bool:
        # Near the Poisson boundary the NB2 digamma difference loses precision.
        return (
            ((self._inflate_exog is not None and self.lower is None)
             or (self.lower == 1 and self.upper is None))
            and (self.family == "poisson" or (
                self._dispersion == "mean" and params[-1] > np.log(1e-5)
            ))
        )

    def score_obs(self, params: np.ndarray) -> np.ndarray:
        """Per-row derivatives for zero-truncated and zero-inflated counts."""
        if not self._has_analytic_score(params):
            return super().score_obs(params)
        mu, gamma, alpha = self._split(params)
        y = np.asarray(self.endog, dtype=float)
        if self.lower == 1:
            positive = self._positive_mass(mu, alpha)
            slope = y - mu / positive
            if alpha is None:
                scores = self.exog * slope[:, None]
            else:
                size, prob = _nb_terms(mu, alpha)
                slope *= prob
                dispersion = slope + size * (
                    special.digamma(size) - special.digamma(size + y)
                    + np.log1p(alpha * mu) / positive
                )
                scores = np.column_stack((self.exog * slope[:, None], dispersion))
            return scores if self._weights is None else scores * self._weights[:, None]

        count, structural, count_score, structural_score = self._mixture_parts(mu, gamma, alpha)
        inflation = structural * structural_score + count * count_score
        slope = y - mu
        if alpha is not None:
            size, prob = _nb_terms(mu, alpha)
            slope = slope * prob
            dispersion = slope + size * (
                special.digamma(size) - special.digamma(size + y) + np.log1p(alpha * mu)
            )
        blocks = [self.exog * (count * slope)[:, None], self._inflate_exog * inflation[:, None]]
        if alpha is not None:
            blocks.append(count * dispersion)
        scores = np.column_stack(blocks)
        if self._weights is not None:
            scores *= self._weights[:, None]
        return scores

    def _mixture_parts(self, mu, gamma, alpha):
        """Posterior component probabilities and inflation-index scores."""
        y = self.endog
        gamma = np.clip(gamma, -_ETA_CLIP, _ETA_CLIP)
        if self._inflate_link == "probit":
            log_pi = special.log_ndtr(gamma)
            log_count = special.log_ndtr(-gamma)
            log_pdf = -0.5 * (gamma**2 + np.log(2 * np.pi))
            structural_score = np.exp(log_pdf - log_pi)
            count_score = -np.exp(log_pdf - log_count)
            log_odds = log_pi - log_count
        else:
            structural_score = special.expit(-gamma)
            count_score = -special.expit(gamma)
            log_odds = gamma

        # Positive counts always come from the count equation. For zeros,
        # compute both posterior tails directly to avoid cancellation.
        zero = y == 0
        odds = log_odds - self._zero_log_mass(mu, alpha)
        count = np.where(zero, special.expit(-odds), 1.0)
        structural = np.where(zero, special.expit(odds), 0.0)
        return count, structural, count_score, structural_score

    def score(self, params: np.ndarray) -> np.ndarray:
        if not self._has_analytic_score(params):
            return super().score(params)
        return self.score_obs(params).sum(axis=0)

    def hessian(self, params: np.ndarray) -> np.ndarray:
        """Observed curvature for truncated and inflated likelihoods."""
        if self.lower == 1 and self.upper is None and self.family == "poisson":
            mu, _, _ = self._split(params)
            mean = mu / self._positive_mass(mu, None)
            variance = mean * (1 + mu - mean)
            if self._weights is not None:
                variance *= self._weights
            return -(self.exog.T * variance) @ self.exog
        if not self._has_analytic_score(params):
            return super().hessian(params)
        if self.lower == 1:
            return self._positive_nb_hessian(params)
        return self._mixture_hessian(params)

    def _mixture_hessian(self, params):
        """Posterior mean of component Hessians plus covariance of component scores."""
        mu, gamma, alpha = self._split(params)
        count, structural, cs, ss = self._mixture_parts(mu, gamma, alpha)
        x, z, y = self.exog, self._inflate_exog, self.endog
        k = x.shape[1]
        end = k + z.shape[1]
        weights = 1.0 if self._weights is None else self._weights
        wc = weights * count
        if self._inflate_link == "probit":
            index = np.clip(gamma, -_ETA_CLIP, _ETA_CLIP)
            inflation = -wc * cs * (index + cs) - weights * structural * ss * (index + ss)
        else:
            inflation = weights * cs * ss
        h = np.zeros((len(params), len(params)))
        h[k:end, k:end] = (z.T * inflation) @ z
        slope = y - mu
        curvature = -mu
        if alpha is not None:
            r, p = _nb_terms(mu, alpha)
            slope = slope * p
            curvature = -mu * (1 + alpha * y) * p**2
            mixed = -alpha * mu * p * slope
            dispersion = r * (
                special.digamma(r) - special.digamma(r + y) + np.log1p(alpha * mu)
            )
            h[:k, -1] = h[-1, :k] = x.T @ (wc * mixed)
            h[-1, -1] = wc @ (
                mixed + mu * p - dispersion
                + r**2 * (special.polygamma(1, r + y) - special.polygamma(1, r))
            )
        h[:k, :k] = (x.T * (wc * curvature)) @ x
        # Only zeros have uncertain component membership.
        zero = y == 0
        difference = [x[zero] * slope[zero, None], z[zero] * (cs - ss)[zero, None]]
        if alpha is not None:
            difference.append((slope + dispersion)[zero])
        delta = np.column_stack(difference)
        return h + (delta.T * (wc * structural)[zero]) @ delta

    def _positive_nb_hessian(self, params):
        """NB2 curvature conditional on a positive count, in log-alpha units."""
        mu, _, alpha = self._split(params)
        y = self.endog
        r, p = _nb_terms(mu, alpha)
        log_d = np.log1p(alpha * mu)
        positive = self._positive_mass(mu, alpha)
        zero = np.exp(-r * log_d)
        odds = zero / positive
        # Differentiating -log(1-f0) adds odds * H0 plus
        # odds / (1-f0) times the outer product of the zero score.
        eta0 = -mu * p
        phi0 = eta0 + r * log_d
        outer = odds / positive
        eta_eta = -mu * p**2 * (1 + alpha * y + odds) + outer * eta0**2
        mixed = -alpha * mu * p**2 * (y - mu / positive)
        eta_phi = mixed + outer * eta0 * phi0
        phi_phi = (
            mixed - phi0 / positive + outer * phi0**2
            + r * (special.digamma(y + r) - special.digamma(r))
            + r**2 * (special.polygamma(1, y + r) - special.polygamma(1, r))
        )
        w = 1.0 if self._weights is None else self._weights
        h = np.empty((len(params), len(params)))
        h[:-1, :-1] = (self.exog.T * (w * eta_eta)) @ self.exog
        h[-1, :-1] = h[:-1, -1] = self.exog.T @ (w * eta_phi)
        h[-1, -1] = np.sum(w * phi_phi)
        return h

    def _zero_log_mass(self, mu: np.ndarray, alpha: float | None) -> np.ndarray:
        """``log f(0; mu)`` -the mass the mixture replaces at ``y = 0``."""

        zeros = np.zeros_like(mu)
        if alpha is None:
            return _poisson_logpmf(zeros, mu)
        return _nb_logpmf(zeros, mu, alpha)

    # --------------------------------------------------------------- predict
    def predict(self, params: np.ndarray, exog: Any = None, **kwargs: Any) -> np.ndarray:
        """Conditional mean of the observed count (Stata ``predict, n``)."""

        params = np.asarray(params, dtype=float).reshape(-1)
        if exog is None:
            exog = self.exog
        exog = np.asarray(exog, dtype=float)
        # The shift applies only when predicting ON THE ESTIMATION DATA: ``exog`` supplied by the
        # caller comes without a matching offset, so applying one there would silently add a
        # term the caller never passed.
        eta = exog @ params[: exog.shape[1]]
        if exog.shape[0] == self.exog.shape[0]:
            eta = self._shifted_eta(eta)
        else:
            eta = np.clip(eta, -_ETA_CLIP, _ETA_CLIP)
        mu = np.exp(eta)

        if self.lower is not None:
            return self._truncated_mean(mu, params)

        if self._inflate_exog is None:
            return mu
        m = self._inflate_exog.shape[1]
        k = self.exog.shape[1]
        gamma = self._inflate_exog @ params[k : k + m]
        return _inflation_cdf(-gamma, self._inflate_link) * mu

    def _truncated_mean(self, mu: np.ndarray, params: np.ndarray) -> np.ndarray:
        """``E[Y | lower <= Y <= upper]`` using ``E[Y; sel] = mu (F(u-1)-F(l-2))``."""

        assert self.lower is not None
        alpha = None
        if self.family == "nb":
            alpha = float(np.exp(np.clip(params[-1], -_ETA_CLIP, _ETA_CLIP)))

        if self.lower == 1 and self.upper is None:
            return mu / self._positive_mass(mu, alpha)
        return mu * np.exp(
            self._log_interval(mu, alpha, shift=1) - self._log_truncation(mu, alpha)
        )

    # ------------------------------------------------------- constant-only ll
    def null_loglike(self) -> float:
        """Log-likelihood of Stata's "constant-only model" for this family.

        Stata's baseline is *not* uniform across these commands, and using one
        rule everywhere silently breaks ``e(chi2)``/``e(r2_p)``:

        * ``zip``/``zinb``/``tnbreg`` print a "Fitting constant-only model" block
          and use its *maximised* log-likelihood, i.e. the model refitted with
          the main equation reduced to a constant but the inflation equation
          kept.  For the ``zip`` fixture that is -1824.7258 (chi2 248.04) and
          for ``tnbreg`` -1407.598 (chi2 171.80).
        * ``ztp`` prints no such block and measures chi2 against the
          ``mean(y)`` single-parameter null *with the truncation applied*:
          -1051.8155 (chi2 270.42).  Refitting a truncated constant-only model
          instead gives -1039.73 and chi2 246.25, which matches no Stata output.

        The evidence for the split is in ``p6p7_outputs.txt``: only ``ztp``
        lacks a constant-only block, and only ``ztp``'s chi2 is reproducible
        from ``mean(y)``.
        """

        if self._null_loglike is not None:
            return self._null_loglike

        y = np.asarray(self.endog, dtype=float)
        n = y.shape[0]
        weight = np.ones(n) if self._weights is None else self._weights
        if self.lower is not None and self.family == "poisson":
            # ztp/tpoisson: single-parameter null, truncation kept.
            # WEIGHTED: measured on the 400-row fixture, `ztp y x1 [fw=w]` reports
            # e(ll_0) = -1727.961471155567 against -571.379901663369 unweighted, i.e.
            # exactly ``sum(w * (logpmf - log_trunc))`` at the WEIGHTED mean of y, not
            # the unweighted null rescaled.  A null built from the unweighted mean
            # would corrupt e(chi2) and e(r2_p) without any visible shape error.
            #
            # WITH AN OFFSET/EXPOSURE the null is no longer flat: the shift varies by row, so
            # ``mu`` is ``exp(c + shift)`` and ``c`` is chosen so the PREDICTED TOTAL matches
            # the observed one, ``sum(w*mu) == sum(w*y)``.  That reduces to ``mu = mean(y)``
            # when there is no shift, which is why the unshifted code was right.
            #
            # MEASURED: `ztp yp x1 x2, offset(off)` gives e(ll_0) = -597.4925735712033 and the
            # moment-matched null gives -597.4925735712 (gap 0.0e+00); refitting the
            # constant-only truncated model by ML gives -582.6778, which is 14.8 units away, so
            # the moment match is the right reading of Stata's null here.
            shift = self._shift_vector(n)
            if shift is None:
                mu = np.full(n, max(float((weight * y).sum() / max(weight.sum(), 1e-300)), 1e-6))
            else:
                weighted_mean = max(float((weight * y).sum() / max(weight.sum(), 1e-300)), 1e-6)
                base = float((weight * np.exp(shift)).sum() / max(weight.sum(), 1e-300))
                mu = np.exp(np.log(max(weighted_mean, 1e-300) / max(base, 1e-300)) + shift)
            value = float(
                np.sum(weight * (_poisson_logpmf(y, mu) - self._log_truncation(mu, None)))
            )
        else:
            # tnbreg: the null is the constant-only model REFITTED with the same
            # weights (measured: -1548.004982698166 for `[fw=w]` versus -512.9001
            # unweighted).  Passing the weights through ``type(self)`` keeps that
            # identity without a second weighting convention.
            null = type(self)(
                self.endog,
                np.ones((n, 1)),
                family=self.family,
                inflate_exog=self._inflate_exog,
                inflate_link=self._inflate_link,
                dispersion=self._dispersion,
                lower=self.lower,
                upper=self.upper,
                weights=self._weights,
                # The constant-only model keeps the SAME offset/exposure: Stata's null is the
                # model with the main equation reduced to a constant, not one that also drops
                # the shift.  MEASURED: `tnbreg yp x1 x2, ll(0) offset(off)` reports
                # e(ll_0) = -534.4775253975882, exactly the ll of `tnbreg yp, ll(0) offset(off)`.
                offset=self._offset,
                exposure=self._exposure,
            )
            try:
                fitted = null.fit(
                    method="bfgs", maxiter=2000, disp=0, start_params=null.start_params,
                    gtol=1e-9,
                )
                value = float(fitted.llf)
            except Exception:  # noqa: BLE001 - a failed null fit only costs e(ll_0)
                value = float("nan")
        self._null_loglike = value
        return value


# ------------------------------------------------------------ model-test helper
def _count_model_test(
    params: np.ndarray,
    cov: np.ndarray,
    names: list[str],
    df_m: int,
) -> tuple[str, float, int]:
    """``(chi2type, statistic, df)`` for a count model under a robust VCE.

    Stata switches the printed test from ``LR chi2`` to ``Wald chi2`` as soon as
    ``vce(robust)`` or ``vce(cluster g)`` is requested.  The Wald statistic is
    the main-equation *slope* block only: the inflation equation and the
    dispersion parameter take no part.

    Verified on StataNow 19.5 (2026-10-24) for ``zip``/``zinb``/``ztp``/
    ``tnbreg``: ``b_main_slopes' V_ss^-1 b_main_slopes`` (constant excluded)
    reproduces ``e(chi2)`` to 0.0e+00, while including the inflation slopes
    would be off by 14%-35% and including everything by 70%-135%.
    """

    main = _main_slope_positions(names)
    statistic = _wald_statistic(params, cov, main)
    return "Wald", statistic, df_m


def _main_slope_positions(names: list[str]) -> list[int]:
    """Indices of the main-equation slopes (constant, inflate, dispersion out)."""

    positions = []
    for position, name in enumerate(names):
        if name.startswith("inflate:") or name.startswith("/"):
            continue
        if name in ("Intercept", "_cons", "const"):
            continue
        positions.append(position)
    return positions


# ---------------------------------------------------------------- westata layer


class _CountBase(_DiscreteBase):
    """Shared Stata-facing behaviour for the count extensions."""

    _family = "poisson"

    #: Resolved weight column and its type; ``None`` until ``from_formula`` sets them.
    #: Initialised as CLASS defaults so a directly-constructed model (as the tests do)
    #: is simply unweighted rather than raising AttributeError from ``_make_sm_model``.
    _truncation_weights: np.ndarray | None = None
    _weight_type: str | None = None
    _weight_expression: str = ""
    #: ``offset()``/``exposure()`` vectors, aligned to the estimation rows.  Class defaults so a
    #: directly-constructed model is simply unshifted.
    _offset_values: np.ndarray | None = None
    _exposure_values: np.ndarray | None = None
    _offset_name: str = ""
    _exposure_name: str = ""

    def _main_count(self) -> int:
        """Regressors in the main equation (including the constant)."""

        return int(self._X.shape[1])

    def _model_df(self) -> int:
        """``e(df_m)``: main-equation regressors *beyond* the constant.

        Stata prints ``LR chi2(df_m)`` for these models and neither the
        inflation equation nor the dispersion parameter contributes to it:
        ``zip y x1, inflate(x1)`` reports ``LR chi2(1)`` with ``e(rank) = 4``,
        and ``zinb``/``tnbreg`` report ``LR chi2(2)`` with ``e(rank) = 7``/``4``
        and ``e(k_aux) = 1``.  Verified on StataNow 19.5.
        """

        return max(self._main_count() - 1, 0)

    # -- backend -----------------------------------------------------------
    def _make_sm_model(self) -> Any:
        return _CountLikelihood(
            self._y,
            self._X,
            family=self._family,
            inflate_exog=getattr(self, "_inflate_exog", None),
            lower=getattr(self, "_lower", None),
            upper=getattr(self, "_upper", None),
            weights=getattr(self, "_truncation_weights", None),
            offset=getattr(self, "_offset_values", None),
            exposure=getattr(self, "_exposure_values", None),
            dispersion=getattr(self, "_dispersion", "mean"),
            inflate_link=getattr(self, "_inflate_link", "logit"),
        )

    def _resolve_shift(
        self, data: Any, kept_index: Any, offset: Any = None, exposure: Any = None
    ) -> None:
        """Resolve ``offset``/``exposure`` names to vectors on the estimation rows.

        The values are attached to the MODEL rather than passed straight to the likelihood so
        ``null_loglike`` -- which builds a second likelihood -- sees the same shift.
        """

        if offset is None and exposure is None:
            return
        self._offset_values = _resolve_shift_like(
            offset, data, kept_index, self._stata_command, "offset"
        )
        self._exposure_values = _resolve_shift_like(
            exposure, data, kept_index, self._stata_command, "exposure"
        )
        if self._offset_values is not None and self._exposure_values is not None:
            raise ConsistencyError(
                f"{self._stata_command}: offset() and exposure() are alternatives in Stata "
                "(offset() shifts the index, exposure() scales the mean); pass one"
            )
        if offset is not None and isinstance(offset, str):
            self._offset_name = offset
        if exposure is not None and isinstance(exposure, str):
            self._exposure_name = exposure

    # -- derivatives -------------------------------------------------------
    def _information(self, model: Any, params: np.ndarray) -> np.ndarray:
        """Use the score Jacobian for mixtures and Richardson differences otherwise."""
        if model._has_analytic_score(params):
            return -model.hessian(params)
        return -_richardson_hessian(model.loglike, params)

    # -- helpers used by the tests and by postestimation -------------------
    def _loglike(self, theta: np.ndarray) -> float:
        """Log-likelihood at ``theta`` (kept public-ish for verification)."""

        return float(np.sum(self._make_sm_model().loglikeobs(np.asarray(theta, dtype=float))))

    def start_params(self) -> np.ndarray:
        return self._make_sm_model().start_params

    # -- Stata e() ---------------------------------------------------------
    def _stata_scalars(
        self,
        result: Any,
        params: np.ndarray,
        cov: np.ndarray,
        names: list[str],
        llf: float,
        nobs: int,
        canonical: str,
        groups: np.ndarray | None,
    ) -> dict[str, Any]:
        ll0 = getattr(result, "llnull", None)
        ll_null = float(ll0) if ll0 is not None else float("nan")
        df_m = self._model_df()
        # `opg` IS NOT A ROBUST VCE -- it is `(sum_i s_i s_i')^-1`, with no bread and no
        # small-sample factor. Treating it as "any non-nonrobust" got the VARIANCE right (the
        # generic `_vce_from_derivatives` now implements opg properly) but labelled it "robust".
        # MEASURED on StataNow 19.5, `zip yz x, inflate(x) vce(opg)` on 400 rows:
        #   e(vce) = "opg", e(vcetype) = "Robust", se = .06456337 .08789724 .20456905 .20729791
        # against robust's .07739928 .07978389 .172845 .1955659 -- three different matrices.
        #
        # The model TEST still follows the Wald/robust branch for opg, because Stata switches the
        # header to a Wald chi-square for any explicit VCE request (measured: e(chi2type)="Wald").
        is_opg = str(canonical).strip().lower() == "opg"
        robust = canonical != "nonrobust" and not is_opg
        weight_type = getattr(self, "_weight_type", None)

        if robust:
            chi2type, chi2, df_test = _count_model_test(params, cov, names, df_m)
        else:
            chi2type = "LR"
            chi2 = 2.0 * (llf - ll_null) if np.isfinite(ll_null) else float("nan")
            df_test = df_m

        if np.isfinite(ll_null) and ll_null:
            pseudo_r2 = 1.0 - llf / ll_null
        else:
            pseudo_r2 = float("nan")

        # Stata's ``e(p)`` for the multi-equation count commands is NOT
        # ``chi2.sf`` on ``e(df_m)``: ``zip``/``zinb`` use ``e(rank) - 1``
        # degrees of freedom (every parameter but the first), while the printed
        # "LR chi2(df_m)" label uses ``df_m``.  Verified on StataNow 19.5: a zip
        # with df_m=2, rank=6, chi2=3.566291547919718 reports
        # e(p)=0.6133814699910781, which is chi2.sf(3.566..., 5) to 1.7e-15
        # (chi2.sf(..., 2) = 0.1681 is what using df_m would give).  Under
        # vce(robust) Stata switches to df_m, and ztp/tnbreg always use df_m.
        if self._two_equation_p and not robust:
            p_value = _chi2_pvalue(chi2, int(params.size) - 1)
        else:
            p_value = _chi2_pvalue(chi2, df_test)

        # e(N) SPLITS BY WEIGHT TYPE, exactly as in `regress`: `ztp y x1 [fw=w]` stores
        # e(N) = 1200 (the weight total) while `[iw=w]` and `[pw=w]` store 400 (the rows
        # supplied), with bit-identical coefficients in all three cases. Reporting the row
        # count for an fweight would understate the sample without moving any estimate.
        reported_n = nobs
        if weight_type == "fweight" and getattr(self, "_truncation_weights", None) is not None:
            reported_n = int(round(float(np.sum(self._truncation_weights))))

        scalars: dict[str, Any] = {
            "N": reported_n,
            "ic": _iteration_count(result),
            "converged": int(result.mle_retvals.get("converged", True)),
            "df_m": df_m,
            "rank": int(params.size),
            "ll": float(llf),
            "ll_0": ll_null,
            "chi2": chi2,
            "chi2type": chi2type,
            "p": p_value,
            "r2_p": pseudo_r2,
            "aic": float(-2.0 * llf + 2.0 * params.size),
            "bic": float(-2.0 * llf + params.size * np.log(reported_n)),
            # MEASURED: e(vce) is "oim" for the default observed-information VCE and
            # "robust" once a sandwich is asked for (which a pweight forces).
            "vce": "opg" if is_opg else ("robust" if robust else "oim"),
        }
        # MEASURED: e(wtype)/e(wexp) are ABSENT (not empty) on an unweighted run, and
        # e(vcetype) is absent unless the VCE is a sandwich. Emitting empty strings makes
        # `e(wtype) != ""` a false positive for downstream code that tests for weighting.
        if weight_type:
            scalars["wtype"] = weight_type
            scalars["wexp"] = getattr(self, "_weight_expression", "") or ""
        if robust or is_opg:
            # Stata posts e(vcetype)="Robust" for opg as well (measured), even though opg is not a
            # sandwich -- the macro names the DISPLAY banner, not the estimator's algebra.
            scalars["vcetype"] = "Robust"
        # MEASURED, and the split is by FAMILY, not by weight type: under a pweight the
        # POISSON truncated commands (ztp/tpoisson) post no e(ll_0) and a MISSING e(r2_p),
        # while tnbreg still posts both (a weighted null is available for it because its
        # null is a refit rather than a closed form at mean(y)). Getting this backwards
        # either hides a statistic Stata prints or prints one it refuses to.
        if weight_type == "pweight" and self._family == "poisson":
            scalars.pop("ll_0", None)
            scalars["r2_p"] = float("nan")
        if groups is not None:
            scalars["N_clust"] = int(np.unique(groups).size)
        if self._family == "nb":
            # STATA RENAMES THE DISPERSION SCALARS WITH THE PARAMETERISATION. MEASURED on
            # StataNow 19.5: `tnbreg ..., dispersion(constant)` posts e(lndelta) and e(delta)
            # (delta = 0.032984637515905066 on the fixture) and does NOT post alpha at all,
            # while the default posts e(lnalpha)/e(alpha). Publishing both names would let a
            # caller read a number under a label Stata never issued.
            dispersion_value = float(params[-1])
            if getattr(self, "_dispersion", "mean") == "constant":
                scalars["lndelta"] = dispersion_value
                scalars["delta"] = float(
                    np.exp(np.clip(dispersion_value, -_ETA_CLIP, _ETA_CLIP))
                )
            else:
                scalars["lnalpha"] = dispersion_value
                scalars["alpha"] = float(
                    np.exp(np.clip(dispersion_value, -_ETA_CLIP, _ETA_CLIP))
                )
            scalars["k_aux"] = 1
        return scalars

    #: ``e(title)`` per command -- the banner Stata prints above the table. Measured from
    #: live runs; NOT derived from the class name, because the two disagree for several
    #: (``TruncatedPoisson.from_formula(..., lower=0)`` is ``tpoisson``, not ``ztp``).
    _COUNT_TITLES: dict[str, str] = {
        "zip": "Zero-inflated Poisson regression",
        "zinb": "Zero-inflated negative binomial regression",
        "ztp": "Zero-truncated Poisson regression",
        "tnbreg": "Truncated negative binomial regression",
        "poisson": "Poisson regression",
        "nbreg": "Negative binomial regression",
    }

    def _extra_scalars(self) -> dict[str, Any]:
        """Model-specific extra ``e()`` scalars, merged in by subclasses."""

        # The title lives here, in the COMMON base, not in the zero-inflated subclass:
        # ztp/tnbreg go through the truncated branch and never saw a title when the map
        # sat in the inflated one.
        name = str(getattr(self, "_stata_command", "") or "").strip().lower()
        scalars: dict[str, Any] = {}
        if name in self._COUNT_TITLES:
            scalars["title"] = self._COUNT_TITLES[name]
        # ``e(depvar)``: the row-name column of the table is headed with the response
        # variable. The counts never stored it, so the column printed blank where Stata
        # prints "ypos".
        _response = str(getattr(self, "_response_name", "") or "")
        if _response:
            scalars["depvar"] = _response
        # ``e(offset)``: ONE macro, not two.  Stata stores an exposure as ``ln(<name>)`` because
        # the log is what enters the predictor, and it leaves the macro ABSENT (not empty) when
        # there is no shift.  MEASURED on StataNow 19.5, 400-row fixture:
        #   `ztp yp x1 x2, offset(off)`    -> e(offset) = "off"
        #   `ztp yp x1 x2, exposure(expo)` -> e(offset) = "ln(expo)"
        #   `ztp yp x1 x2`                 -> the macro does not exist
        if self._offset_values is not None and self._offset_name:
            scalars["offset"] = self._offset_name
        elif self._exposure_values is not None:
            name = str(getattr(self, "_exposure_name", "") or "")
            scalars["offset"] = f"ln({name})" if name else "ln(exposure)"
        return scalars

    # -- fit ---------------------------------------------------------------
    def _optimizer_tolerance(self, tol: float) -> float:
        """Relax ``tol`` for statsmodels' ``newton``.

        ``_DiscreteBase.fit`` forwards ``tol`` as the Newton convergence
        criterion, but statsmodels' Newton stops on the gradient norm, which is
        not on the log-likelihood scale: 1e-10 is below what finite-difference
        Hessians can resolve, so the line search makes no progress and every
        fit burns all ``maxiter`` iterations while still being flagged
        non-converged.  Measured on ``tpoisson`` (upper=4) that meant 2000
        iterations and a spurious ConvergenceError warning at ``tol=1e-10``
        versus 5 iterations and the identical log-likelihood at 1e-8.  The
        estimates are unchanged, so the looser criterion costs nothing.
        """

        return max(float(tol), 1e-8)

    @staticmethod
    def _nb_newton(model, start, maxiter):
        # A negative curvature direction can make the unrestricted Newton
        # step descend. Regularize only that step, never the reported VCE.
        from statsmodels.base.model import LikelihoodModelResults
        from westata.estimators.discrete import _newton_iterations

        def curvature(theta):
            if not model._has_analytic_score(theta):
                raise FloatingPointError("NB2 near the Poisson limit")
            return model.hessian(theta)

        solution = _newton_iterations(
            start, maxiter, model.loglike, model.score, curvature, allow_nonconcave=True
        )
        if solution is None:
            return None
        params, iterations = solution
        info = -model.hessian(params)
        np.linalg.cholesky(info)
        fit = LikelihoodModelResults(model, params, np.linalg.inv(info))
        fit.mle_retvals = {"converged": True, "iterations": iterations}
        return _CountResults(model, fit)

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        maxiter: int = 500,
        tol: float | None = None,
        strict: bool = False,
        irr: bool = False,
        zip: bool = False,
        nolrtest: bool = False,
    ) -> StataResults:
        """Maximise the count likelihood.

        ``_DiscreteBase.fit`` does the estimation, the VCE and the ``e()``
        assembly; this override adjusts the optimiser tolerance, merges the
        model-specific extra ``e()`` scalars, and restates ``df_model`` with
        Stata's ``e(df_m)`` (main-equation slopes only -- the inflation and
        dispersion parameters do not enter it).

        Parameters
        ----------
        cov_type : str or None, optional
            Stata ``vce()``; ``None`` uses the default observed-information
            VCE, promoted to robust under pweights. ``'robust'`` is the ML
            sandwich (not HC0/HC1). Enum source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; count models accept
            a family-specific subset.
        cov_kwds : mapping or None, optional
            Extra VCE keywords (e.g. cluster groups).
        ssc : any, optional
            Small-sample correction override; accepted for interface parity.
        maxiter : int, default=500
            Maximum optimiser iterations.
        tol : float, optional
            Explicit solver tolerance. Zero-truncated Poisson and NB2 default to Stata's ML stopping rule.
        strict : bool, default=False
            Raise on non-convergence instead of warning.
        irr : bool, default=False
            Report incidence-rate ratios (Stata ``irr``).
        zip : bool, default=False
            Add the Vuong test of the count model against a zero-inflated
            alternative (Stata ``zip()`` option of ``nbreg``-family commands).
        nolrtest : bool, default=False
            Suppress the likelihood-ratio test against the Poisson/nested
            model (Stata ``nolrtest``).
        level : float or None, optional
            Confidence level, a fraction in ``(0, 1)`` or a percentage in
            ``(1, 100)`` (Stata ``level(#)``).

        Returns
        -------
        StataResults
            Coefficients, ``bse``, ``e(df_m)`` (main-equation slopes only),
            dispersion/inflation extras and the log-likelihood.

        See Also
        --------
        ZeroInflatedPoisson : Stata ``zip``.
        TruncatedNegativeBinomial : Stata ``tnbreg``.

        Notes
        -----
        Mirrors the Stata count commands (``zip``, ``zinb``, ``ztp``,
        ``tpoisson``, ``tnbreg``). A pweight fit is robust by construction
        (Stata stores ``e(vce)=robust``). Stata's ``e(df_m)`` excludes the
        inflation and dispersion parameters.

        Examples
        --------
        Pseudocode (not executed)::

            res = ZeroInflatedPoisson.from_formula("y ~ x", data, inflate="z").fit(irr=True)
            res.params  # Stata: zip y x, inflate(z) irr
        """

        inflation = getattr(self, "_inflate_exog", None)
        if inflation is not None and np.all(self._y > 0):
            # Without observed zeros an inflation intercept diverges to -infinity.
            if np.any((np.ptp(inflation, axis=0) == 0) & (inflation[0] != 0)):
                raise ConvergenceError(
                    f"{self._stata_command}: no observed zeros, so the inflation "
                    "intercept has no finite maximum likelihood estimate"
                )
        if tol is not None or self._stata_command not in ("ztp", "tnbreg", "zinb"):
            tol = 1e-10 if tol is None else tol
            if self._optimizer == "newton":
                tol = self._optimizer_tolerance(tol)
        if self._weight_type == "pweight" and cov_type is None:
            # PWEIGHT IS ROBUST BY CONSTRUCTION. MEASURED: `ztp y x1 [pw=w]` stores
            # e(vce)="robust" and e(chi2type)="Wald", and `vce(robust)` gives the same
            # numbers as no vce() option. Leaving the default observed-information VCE in
            # place would print a standard error 3.6x too small.
            cov_type = "robust"
        result = super().fit(
            cov_type=cov_type,
            cov_kwds=cov_kwds,
            ssc=ssc,
            maxiter=maxiter,
            tol=tol,
            strict=strict,
        )
        extras = self._extra_scalars()
        df_m = float(self._model_df())
        final = result
        if extras or df_m != result.df_model:
            e = dict(result.e)
            e.update(extras)
            e["df_m"] = df_m
            final = StataResults(
                params=result.params.to_numpy(),
                param_names=result.param_names,
                cov=result.cov_params(),
                resid=result.resid,
                fittedvalues=result.fittedvalues,
                nobs=result.nobs,
                df_resid=result.df_resid,
                df_model=df_m,
                dist=result.dist,
                model_name=result.model_name,
                cov_type=result.cov_type,
                e=e,
                design_matrix=result.design_matrix,
                model_data=result.model_data,
            )
        self._last_params = np.asarray(result.params, dtype=float)
        self._attach_predict_dispatch(final)
        # Stata's `irr` REPORTS INCIDENCE-RATE RATIOS FOR THE FIRST EQUATION ONLY.
        # `zip.sthlp` is explicit: "Estimates are transformed only in the first equation to
        # incidence-rate ratios." MEASURED on StataNow 19.5 (`zip y x1 x2, inflate(x1) irr`):
        # the printed table shows exp(b) and exp()'d limits for the count block while the
        # INFLATE block keeps raw coefficients (0.0929906, not 1.0974). `e(b)` is unchanged by
        # the option, so this is a display transform rather than a different fit.
        if irr:
            # `_inflate_names` EXISTS ONLY ON THE ZERO-INFLATED MODELS. The truncated ones (`ztp`,
            # `tnbreg`) share this `fit` through `_CountBase` but have no inflation equation, so
            # reading the attribute unconditionally raised AttributeError -- which is what
            # `ztp(...).fit(irr=True)` did before this guard.
            _apply_irr_display(final, getattr(self, "_inflate_names", None))
        # `zinb ..., zip` COMPARES THE ZINB FIT WITH A ZIP FIT ON THE SAME DATA.
        # `zinb.sthlp:180-181`: "requests that a likelihood-ratio test comparing the ZINB model
        # with the zero-inflated Poisson model be included in the output". `zinb.ado:310-319` does
        # it by literally refitting `zip ... inflate(...)` and keeping `e(ll)` as `e(ll_cp)`.
        # MEASURED on StataNow 19.5: e(ll) = -506.50129, e(ll_cp) = -506.74433, so
        # LR = 2*(-506.50129 + 506.74433) = 0.48608 and the printed p is chibar2(01) = 0.2428.
        # The `(01)` matters: this is a BOUNDARY test (alpha = 0), so the p-value is HALF the
        # ordinary chi-square(1) tail -- 0.485678 / 2 = 0.242839. Using the ordinary tail
        # doubles it, which is the error this comment exists to prevent.
        if zip:
            _attach_zip_test(final, self)
        # ``tnbreg ..., nolrtest`` SUPPRESSES THE CLOSING LR LINE ONLY. MEASURED on StataNow 19.5: with the
        # option the coefficients, standard errors and alpha row are unchanged and only
        # "LR test of alpha=0: chibar2(01) = ..." disappears. The summary renderer reads e(nolrtest).
        if nolrtest:
            final.e["nolrtest"] = 1.0
        return final

    # -- predict -----------------------------------------------------------
    #: Stata's accepted ``predict`` types for this family (verified on
    #: StataNow 19.5).  Exposed as ``_predict_types`` on the result so the
    #: postestimation dispatcher can list the alternatives in its error message.
    _predict_types: tuple[str, ...] = ("xb", "n", "stdp")

    #: ``e(p)`` uses ``e(rank)-1`` rather than ``e(df_m)`` under the default VCE.
    _two_equation_p = False

    def _attach_predict_dispatch(self, result: StataResults) -> None:
        """Install the prediction hook documented in ``postestimation.predict``.

        ``postestimation.predict`` looks for ``_predict_dispatch`` on the result
        and delegates to it before falling back to the generic implementations;
        returning ``None`` means "use the generic path".  The model owns the
        prediction here because the count families disagree with the generic
        code on two points that are easy to get silently wrong: ``n`` on a
        zero-inflated model is ``(1 - pi) * mu``, not ``mu``, and ``pr`` on
        ``zip``/``zinb`` is the inflation probability ``pi``, not a category
        probability.
        """

        result._predict_dispatch = self.predict_hook
        result._predict_types = tuple(self._predict_types)

    def predict_hook(
        self,
        *,
        kind: str,
        exog: Any,
        lower: Any = None,
        upper: Any = None,
        params: Any = None,
        nooffset: bool = False,
        **_: Any,
    ) -> np.ndarray | None:
        """Return the ``kind`` prediction, or ``None`` to let the generic path run."""

        normalized = str(kind).strip()
        if normalized not in self._predict_types:
            raise UnsupportedError(
                f"{self._stata_command}: predict type {kind!r} is not available; "
                f"Stata accepts {self._predict_types}"
            )
        if normalized == "stdp":
            # ``stdp`` is sqrt(x'Vx): the generic implementation is exactly right,
            # so do not duplicate it here.
            return None
        theta = (
            np.asarray(params, dtype=float)
            if params is not None
            else getattr(self, "_last_params", None)
        )
        if theta is None:  # pragma: no cover - only before a fit
            return None
        return self._predict_kind(
            normalized, np.asarray(exog, dtype=float), theta, nooffset=bool(nooffset)
        )

    def _predict_shift(self, rows: int) -> "np.ndarray | None":
        """The ``eta`` shift contributed by ``offset()`` or ``exposure()``, or ``None``.

        ``predict`` must include this BY DEFAULT -- ``predict.sthlp:57-58`` only describes
        ``nooffset`` as "ignore any offset() or exposure() variable", so the default is to apply it.
        Omitting it was a real defect: MEASURED on StataNow 19.5 (200-row Poisson with an exposure),

            quantity      was (no shift)   Stata default   Stata nooffset
            mean xb       0.27522901       0.3952524       0.27522905
            mean n        1.48898447       1.7800001       1.4889845

        i.e. this package was permanently in ``nooffset`` mode. The ratio between the two columns is
        exp(mean(log(exposure))) = 1.436, which is the shift itself and not some other factor.
        """

        shift = None
        if self._offset_values is not None:
            shift = np.asarray(self._offset_values, dtype=float).reshape(-1)
        if self._exposure_values is not None:
            logged = np.log(np.asarray(self._exposure_values, dtype=float).reshape(-1))
            shift = logged if shift is None else shift + logged
        if shift is None:
            return None
        if shift.size != rows:
            # A prediction at NEW rows has no stored shift to apply; Stata requires the offset to be
            # supplied for out-of-sample work, so refusing beats silently dropping it.
            raise ConsistencyError(
                f"{self._stata_command}: predict needs the offset/exposure values for {rows} rows "
                f"but the model stored {shift.size}; supply them for out-of-sample prediction"
            )
        return shift

    def _predict_kind(
        self,
        kind: str,
        exog: np.ndarray,
        params: np.ndarray,
        *,
        nooffset: bool = False,
    ) -> np.ndarray:
        """Model-specific prediction of ``kind`` at ``params``.

        ``nooffset=True`` reproduces Stata's ``predict ..., nooffset``: the linear index is reported
        WITHOUT the offset/exposure shift.
        """

        linear = exog @ params[: self._X.shape[1]]
        if not nooffset:
            shift = self._predict_shift(linear.size)
            if shift is not None:
                linear = linear + shift
        linear = np.clip(linear, -_ETA_CLIP, _ETA_CLIP)
        if kind == "xb":
            return linear
        return np.exp(linear)

    #: Parameter vector of the last successful fit, used by ``predict_hook``
    #: when the caller does not pass ``params``.
    _last_params: np.ndarray | None = None


_ZeroInflatedBaseT = TypeVar("_ZeroInflatedBaseT", bound="_ZeroInflatedBase")


def _attach_zip_test(result: Any, model: Any) -> None:
    """Attach ``zinb ..., zip``'s likelihood-ratio test against the zero-inflated POISSON fit.

    ``zinb.sthlp:180-181``: "requests that a likelihood-ratio test comparing the ZINB model with the
    zero-inflated Poisson model be included in the output". ``zinb.ado:310-319`` implements it by
    refitting ``zip ... inflate(...)`` on the same variables and keeping that ``e(ll)`` as ``e(ll_cp)``.

    MEASURED (StataNow 19.5, 400 rows): ``e(ll)`` = -506.50129, ``e(ll_cp)`` = -506.74433, so

        LR = 2 * (ll_zinb - ll_zip) = 0.48608

    and the printed line is ``chibar2(01) = 0.49  Pr>=chibar2 = 0.2428``.

    THE ``(01)`` IS A BOUNDARY CORRECTION, NOT DECORATION. This test sits on the edge of the parameter
    space (``alpha = 0`` is the null, which is at the boundary of ``alpha >= 0``), so the p-value is
    HALF the ordinary chi-square(1) tail: 0.485678 / 2 = 0.242839. Reporting the ordinary tail doubles
    it -- a mistake that would look entirely reasonable in a table.
    """

    from westata.estimators.counts import ZeroInflatedPoisson as _Zip

    poisson_model = _Zip(
        endog=np.asarray(model._y, dtype=float),
        exog=np.asarray(model._X, dtype=float),
        inflate_exog=np.asarray(model._inflate_exog, dtype=float),
        inflate_names=list(model._inflate_names),
    )
    poisson_result = poisson_model.fit()
    ll_nb = float(result.llf)
    ll_poisson = float(poisson_result.llf)
    statistic = 2.0 * (ll_nb - ll_poisson)
    # Mixed chi-square: half the mass at zero, so the tail is halved.
    pvalue = 0.5 * float(stats.chi2.sf(max(statistic, 0.0), 1))
    result.zip_ll = ll_poisson
    result.zip_statistic = float(statistic)
    result.zip_pvalue = float(pvalue)
    result.zip_df = 1
    # `e(ll_cp)` is the name Stata stores the comparison fit's log-likelihood under.
    try:
        result.e["ll_cp"] = ll_poisson
    except (AttributeError, TypeError):  # pragma: no cover - always a mapping
        pass


def _apply_irr_display(result: Any, inflate_names: Any) -> None:
    """Attach Stata's ``irr`` view: ``exp()`` on the COUNT equation only.

    ``zip.sthlp`` / ``zinb.sthlp``: "Estimates are transformed only in the first equation to
    incidence-rate ratios." MEASURED (StataNow 19.5, ``zip y x1 x2, inflate(x1) irr``): the count block
    prints ``exp(b)`` with delta-method standard errors ``|exp(b)| * se`` and limits
    ``exp(b +/- z*se)``; the inflation block prints RAW coefficients.

    Two separate facts are recorded rather than one mutated result:

    ``irr_b``/``irr_se``/``irr_ci`` hold the transformed view for the count rows, and the original
    ``params``/``cov_params`` stay untouched -- because ``e(b)`` itself is unchanged by ``irr``
    (measured), so overwriting ``params`` would misreport the model to every later command.
    """

    names = [str(name) for name in result.param_names]
    params = np.asarray(result.params, dtype=float)
    covariance = np.asarray(result.cov_params(), dtype=float)
    standard_errors = np.sqrt(np.diag(covariance))
    count_rows = [
        index
        for index, name in enumerate(names)
        if not any(name.startswith(f"inflate:{suffix}") for suffix in ("",))
        and not name.startswith("inflate:")
        and not name.startswith("/")
    ]
    transformed = np.array(params, dtype=float, copy=True)
    transformed_se = np.array(standard_errors, dtype=float, copy=True)
    for index in count_rows:
        ratio = float(np.exp(params[index]))
        transformed[index] = ratio
        transformed_se[index] = abs(ratio) * float(standard_errors[index])
    # Intervals use the delta method on the log scale, which is what Stata prints.
    level = float(getattr(result, "_level", 0.95) or 0.95)
    critical = float(norm.ppf(0.5 + level / 2.0))
    lower = np.array(params, dtype=float, copy=True)
    upper = np.array(params, dtype=float, copy=True)
    for index in count_rows:
        lower[index] = float(np.exp(params[index] - critical * standard_errors[index]))
        upper[index] = float(np.exp(params[index] + critical * standard_errors[index]))
    result.irr_b = transformed
    result.irr_se = transformed_se
    result.irr_ci = (lower, upper)
    result.irr_rows = count_rows


class _ZeroInflatedBase(_CountBase):
    """Shared ``from_formula`` handling for the two zero-inflated models."""

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        inflate_exog: Any = None,
        inflate_names: list[str] | None = None,
        param_names: list[str] | None = None,
    ) -> None:
        super().__init__(endog, exog, param_names=param_names)
        self._inflate_exog: np.ndarray | None = (
            None if inflate_exog is None else np.asarray(inflate_exog, dtype=float)
        )
        self._inflate_names: list[str] = list(inflate_names or [])
        if (
            self._inflate_exog is not None
            and len(self._inflate_names) != self._inflate_exog.shape[1]
        ):
            self._inflate_names = [f"z{i}" for i in range(self._inflate_exog.shape[1])]

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        inflate: str | None = None,
        subset: Any = None,
        freq_weights: str | None = None,
        # `weight_type` AND `pweight` ARE ACCEPTED BUT NOT USED. The resampling helper forwards
        # the caller's keyword arguments verbatim to a refit, and it always includes these two
        # names -- so without them EVERY replicate raised TypeError, was swallowed by the
        # `except Exception: return None` guard, and `vce(jackknife)` reported "too few usable
        # replicates" after 80 silent failures. MEASURED before this change: 80 of 80
        # leave-one-out refits failed; Stata gives se .094712 against oim .1203982 on the same
        # data.
        weight_type: str | None = None,
        pweight: str | None = None,
        offset: Any = None,
        exposure: Any = None,
        inflate_link: str = "logit",
    ) -> "_ZeroInflatedBaseT":
        """Build the model from a formula (Stata ``zip y x, inflate(z)``).

        ``inflate=None`` leaves the mixture switched off entirely, which is the
        pure Poisson/NB model.  ``inflate="_cons"`` is Stata's spelling for a
        constant-only inflation equation and is translated to ``~ 1`` so patsy
        does not go looking for a column named ``_cons``.

        ``freq_weights`` is accepted only so the rejection is explicit: this model does not implement
        weighting, and fitting unweighted while a caller asked for weights would report valid-looking numbers
        for the wrong sample.

        THAT REFUSAL MATCHES STATA, not a gap here. MEASURED on StataNow 19.5::

            zip y x, inflate(z)                  b 0.482109  0.319356  -0.537139  -15.468797
            zip y x, inflate(z) [fw=w]           r(198) option [ not allowed
            zinb y x, inflate(z) [fw=w]          r(198) option [ not allowed

        ``zip``/``zinb`` take no weights of any kind, so there is nothing to implement. The message says so
        rather than implying the package is behind.

        ``offset``/``exposure`` implement Stata's ``offset(varname)``/``exposure(varname)``: both
        ``zip`` and ``zinb`` accept them (MEASURED).  They apply to the COUNT equation only; the
        inflation equation is a logit and takes no offset.
        """

        if freq_weights is not None:
            raise ConsistencyError(
                f"{cls._stata_command}: weights are not accepted for this model, and Stata refuses them "
                "too -- `zip`/`zinb` take no `[fw=]`/`[aw=]`/`[iw=]`/`[pw=]` (StataNow 19.5 raises r(198) "
                "\"option [ not allowed\"), so this is not a gap in westata. Fitting unweighted and "
                "returning it under a weighted call would report numbers for the wrong sample, which is why "
                "this refuses instead of ignoring the request."
            )

        model = super().from_formula(formula, data, subset=subset)
        # `probit` switches the INFLATION equation's link only. MEASURED (StataNow 19.5, 800 rows,
        # 30% structural zeros): `zinb y x1 x2, inflate(x1)` -> ll -1064.6929328298, and the same
        # call with `probit` -> -1064.6924493636 with a different inflation slope (-0.05787040 vs
        # -0.03569080). The count equation is unaffected, so this is a one-line link swap rather
        # than a second likelihood.
        key = str(inflate_link).strip().lower()
        if key not in ("logit", "probit"):
            raise ConsistencyError(
                f"{cls._stata_command}: inflate_link must be 'logit' or 'probit'; got "
                f"{inflate_link!r}"
            )
        model._inflate_link = key
        if inflate is not None:
            model._set_inflate(formula, str(inflate).strip(), model._model_data)
        # Resolved on the estimation rows, exactly as the shared `_DiscreteBase.from_formula`
        # does for the plain Poisson/NB models.
        frame = model._model_data
        kept = frame.index if frame is not None else None
        if offset is not None or exposure is not None:
            if frame is None:  # pragma: no cover - from_formula always sets it
                raise ConsistencyError(
                    f"{cls._stata_command}: the estimation sample was not retained"
                )
            model._offset_values = _resolve_shift_like(
                offset, frame, kept, cls._stata_command, "offset"
            )
            model._exposure_values = _resolve_shift_like(
                exposure, frame, kept, cls._stata_command, "exposure"
            )
            if model._offset_values is not None and model._exposure_values is not None:
                raise ConsistencyError(
                    f"{cls._stata_command}: offset() and exposure() are alternatives in Stata "
                    "(offset() shifts the index, exposure() scales the mean); pass one"
                )
            model._offset_name = offset if isinstance(offset, str) else ""
            model._exposure_name = exposure if isinstance(exposure, str) else ""
        # THE RESAMPLING KWARGS MUST CARRY `inflate`, or a jackknife/bootstrap refit rebuilds a
        # DIFFERENT model. MEASURED: with inflate='x' the inherited kwargs (which do not include it)
        # produced a 2-parameter refit against a 4-parameter base, so the size check rejected every
        # replicate and vce(jackknife) reported "too few usable replicates".
        model._resampling_kwargs = {
            "subset": subset,
            "freq_weights": freq_weights,
            "weight_type": weight_type,
            "pweight": pweight,
            "exposure": exposure,
            "offset": offset,
            "inflate": inflate,
            "inflate_link": inflate_link,
        }
        return model

    def _set_inflate(
        self, formula: str, inflate: str, frame: pd.DataFrame | None
    ) -> None:
        if frame is None:  # pragma: no cover - from_formula always sets it
            raise ConsistencyError(
                f"{self._stata_command}: the estimation sample was not retained"
            )
        lhs = formula.split("~", 1)[0].strip()
        inflate_formula = f"{lhs} ~ 1" if inflate in ("_cons", "1", "constant") else f"{lhs} ~ {inflate}"
        Z, names, index = build_design(inflate_formula, frame)
        if len(index) != len(frame):
            raise ConsistencyError(
                f"{self._stata_command}: the inflation equation drops "
                f"{len(frame) - len(index)} observations that the count equation "
                "keeps; both equations must describe the same sample"
            )
        self._inflate_exog = Z
        self._inflate_names = list(names)

    def _extra_param_names(self, count: int) -> list[str]:
        names = [f"inflate:{name}" for name in self._inflate_names]
        if self._family == "nb":
            names.append("/lnalpha")
        if len(names) != count:
            names = names[:count]
            names += [f"param{i + 1}" for i in range(count - len(names))]
        return names

    def _extra_scalars(self) -> dict[str, Any]:
        y = self._y
        # Start from the base class, which owns the e(title) map shared by ALL count
        # models -- duplicating the map here is how ztp/tnbreg came to have no title.
        scalars: dict[str, Any] = dict(super()._extra_scalars())
        scalars.update(
            {
                "n_zero": int(np.sum(y == 0.0)),
                "n_nonzero": int(np.sum(y != 0.0)),
            }
        )
        if self._inflate_exog is None:
            scalars["inflate"] = "none"
        else:
            # e(inflate) IS THE LINK, not just "yes". MEASURED on StataNow 19.5:
            # `zip y x, inflate(z)` -> e(inflate) = "logit"; the same with `probit` -> "probit".
            # The package only ever wrote "none" for the uninflated case, so `e(inflate)` was an
            # empty string for every inflated fit and a caller could not tell the two models apart
            # from e() alone.
            scalars["inflate"] = str(getattr(self, "_inflate_link", "logit"))
            # Stata counts inflation and (for ZINB) dispersion in k_eq.
            # Only the count equation enters k_eq_model and the model test.
            scalars["k_eq"] = 3 if self._family == "nb" else 2
            scalars["k_eq_model"] = 1
        return scalars

    # -- predict -----------------------------------------------------------
    #: ``zip``/``zinb`` accept ``n``, ``pr``, ``xb`` and ``stdp``; Stata rejects
    #: ``stdf``/``residuals``/``mu`` with "option ... not allowed" r(198).
    _predict_types = ("xb", "n", "pr", "stdp")

    def _predict_kind(
        self, kind: str, exog: np.ndarray, params: np.ndarray, *, nooffset: bool = False
    ) -> np.ndarray:
        """Stata's zero-inflated predictions.

        ``n`` is the conditional mean of the *observed* count,
        ``(1 - pi) * mu``, and ``pr`` is the inflation probability ``pi`` --
        **not** ``P(y = 0) = pi + (1 - pi) f(0)``.  Both were verified against
        ``predict, n``/``predict, pr`` after ``zip``/``zinb`` on StataNow 19.5:
        ``max|n - (1-pi)mu| = 9.9e-16`` and ``max|pr - pi| = 2.2e-16``.

        ``xb`` is the linear index of the count equation (the inflation
        parameters do not enter it), which is what Stata reports.
        """

        k = self._X.shape[1]
        if kind == "xb":
            return super()._predict_kind(kind, exog, params, nooffset=nooffset)
        mu = super()._predict_kind("n", exog, params, nooffset=nooffset)
        if self._inflate_exog is None:
            if kind == "pr":
                raise UnsupportedError(
                    f"{self._stata_command}: predict, pr needs an inflation "
                    "equation; this model was fitted with inflate=None"
                )
            return mu
        m = self._inflate_exog.shape[1]
        gamma = np.clip(self._inflate_exog @ params[k : k + m], -_ETA_CLIP, _ETA_CLIP)
        link = getattr(self, "_inflate_link", "logit")
        if kind == "pr":
            return _inflation_cdf(gamma, link)
        return _inflation_cdf(-gamma, link) * mu


class ZeroInflatedPoisson(_ZeroInflatedBase):
    """Zero-inflated Poisson (Stata ``zip``).

    With ``inflate is None`` the model is the plain Poisson regression, fit by
    the same likelihood, so its coefficients agree with
    :class:`westata.estimators.discrete.Poisson` to optimiser tolerance.

    Parameters
    ----------
    endog : array-like
        Count response, length ``n``.
    exog : array-like
        Count-equation design matrix ``n x k`` (include a constant).
    inflate_exog : array-like or None, optional
        Inflation-equation design matrix; ``None`` means no mixture (plain
        Poisson). Stata's ``inflate()`` option.
    inflate_names : list of str or None, optional
        Names for the inflation-equation columns.
    param_names : list of str or None, optional
        Names for the count-equation columns.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries both equations' ``params``,
        ``bse``, the log-likelihood and Stata's ``zip`` ``e()`` scalars.

    See Also
    --------
    ZeroInflatedNegativeBinomial : NB2 version (Stata ``zinb``).

    Notes
    -----
    Mirrors Stata's ``zip`` (``[R] zip``). Newton from a Poisson start
    reproduces Stata's coefficients. ``zip`` accepts no weights of any kind
    (Stata raises r(198)); ``offset()``/``exposure()`` apply to the count
    equation only. ``inflate_link='probit'`` swaps the inflation link only.

    Examples
    --------
    Pseudocode (not executed)::

        res = ZeroInflatedPoisson.from_formula("y ~ x", data, inflate="z").fit()
        res.params  # Stata: zip y x, inflate(z)
    """

    _stata_command = "zip"
    _family = "poisson"
    #: Stata's ``ml`` default.  Newton converges in a handful of steps from the
    #: Poisson start and reproduces the Stata coefficients exactly.
    _optimizer = "newton"
    #: ``zip``'s ``e(p)`` uses ``e(rank)-1`` under the default VCE.
    _two_equation_p = True


class ZeroInflatedNegativeBinomial(_ZeroInflatedBase):
    """Zero-inflated negative binomial, NB2 (Stata ``zinb``).

    ``alpha`` is estimated as ``/lnalpha``.  Quasi-Newton is used because the
    dispersion parameter makes the Newton step diverge from the Poisson start,
    the same reason ``nbreg`` uses ``bfgs`` here.

    Parameters
    ----------
    endog : array-like
        Count response, length ``n``.
    exog : array-like
        Count-equation design matrix ``n x k`` (include a constant).
    inflate_exog : array-like or None, optional
        Inflation-equation design matrix (Stata ``inflate()``).
    inflate_names : list of str or None, optional
        Names for the inflation-equation columns.
    param_names : list of str or None, optional
        Names for the count-equation columns.

    Returns
    -------
    StataResults
        Both equations' coefficients, the ``/lnalpha`` dispersion parameter
        and Stata's ``zinb`` ``e()`` scalars.

    See Also
    --------
    ZeroInflatedPoisson : Poisson version (Stata ``zip``).

    Notes
    -----
    Mirrors Stata's ``zinb`` (``[R] zinb``), NB2 with ``alpha`` estimated as
    ``/lnalpha``. Quasi-Newton (BFGS) is used for the same reason ``nbreg`` is;
    ``zinb`` accepts no weights (Stata r(198)).

    Examples
    --------
    Pseudocode (not executed)::

        res = ZeroInflatedNegativeBinomial.from_formula("y ~ x", data, inflate="z").fit()
        res.params  # Stata: zinb y x, inflate(z)
    """

    _stata_command = "zinb"
    _family = "nb"
    _optimizer = "bfgs"
    _two_equation_p = True

    def _fit_default_backend(self, model: _CountLikelihood, maxiter: int) -> Any:
        if model._inflate_exog is not None and model.data.const_idx is not None and maxiter > 0:
            try:
                with np.errstate(over="raise", invalid="raise", divide="raise"):
                    fitted = self._zinb_fit(model, maxiter)
                if fitted is not None:
                    return fitted
            except (np.linalg.LinAlgError, FloatingPointError):
                pass
        return super()._fit_default_backend(model, maxiter)

    def _zinb_fit(self, model, maxiter):
        # Only the count equation drops its slopes in the null model.
        x, y, z = model.exog, model.endog, model._inflate_exog
        null = _CountLikelihood(
            y, np.ones((len(y), 1)), family="nb", inflate_exog=z,
            inflate_link=model._inflate_link, offset=model._offset,
            exposure=model._exposure, weights=model._weights,
        )
        start = np.zeros(z.shape[1] + 2)
        shift = model._shifted_eta(np.zeros_like(y))
        start[0] = np.log(np.average(y, weights=model._weights)) - np.mean(shift)
        base = self._nb_newton(null, start, maxiter)
        if base is None or not np.isfinite(base.llf):
            return None
        const = model.data.const_idx
        start = np.r_[np.zeros(x.shape[1]), base.params[1:]]
        start[const] = base.params[0] / x[0, const]
        fitted = self._nb_newton(model, start, maxiter)
        if fitted is None or not np.isfinite(fitted.llf) or fitted.llf < base.llf:
            return None
        model._null_loglike = base.llf
        return fitted


_TruncatedBaseT = TypeVar("_TruncatedBaseT", bound="_TruncatedBase")


class _TruncatedBase(_CountBase):
    """Shared truncation bookkeeping for ``ztp``/``tpoisson``/``tnbreg``."""

    #: Stata command name used in error messages before the limits are known.
    _base_command = "tpoisson"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        lower: float | None = 1,
        upper: float | None = None,
        param_names: list[str] | None = None,
        dispersion: str = "mean",
    ) -> None:
        super().__init__(endog, exog, param_names=param_names)
        self._set_dispersion(dispersion)
        self._set_limits(lower, upper)

    def _set_dispersion(self, dispersion: str) -> None:
        """``dispersion(mean)`` = NB2 (Stata's default for ``tnbreg``), ``dispersion(constant)`` = NB1.

        MEASURED on StataNow 19.5: ``tnbreg y x1 x2, dispersion(constant)`` names its last
        parameter ``lndelta`` and fits ``Var = mu*(1 + delta)``, while the default (NB2) names it
        ``lnalpha`` and fits ``Var = mu + alpha*mu^2``. ``dispersion(mean)`` is accepted as an
        explicit spelling of the default; Stata does not implement anything else here.
        """

        key = str(dispersion).strip().lower()
        # `constant` is Stata's vocabulary for NB1 in tnbreg/nbreg, but the package already uses
        # "constant"/"mean" for nbreg's dispersion argument -- keep those two names and add the
        # NB1 alias so a caller who read the Stata help is not forced to translate.
        if key in ("constant", "nb1", "linear"):
            self._dispersion = "constant"
        elif key in ("mean", "nb2", "quadratic"):
            self._dispersion = "mean"
        else:
            raise ConsistencyError(
                f"{self._base_command}: dispersion must be 'mean' (NB2) or 'constant' (NB1); "
                f"got {dispersion!r}"
            )
        if self._dispersion == "constant" and self._family != "nb":
            raise ConsistencyError(
                f"{self._base_command}: dispersion() only applies to the negative binomial; "
                "a Poisson model has no dispersion parameter"
            )

    def _set_limits(self, lower: float | None, upper: float | None) -> None:
        if lower is None:
            lower = 1
        if upper is not None and not float(lower) <= float(upper):
            raise ConsistencyError(
                f"{self._base_command}: the lower truncation point ({lower}) must "
                f"not exceed the upper one ({upper})"
            )
        if np.any(self._y < float(lower)):
            raise ConsistencyError(
                f"{self._base_command}: the data violate the truncation: "
                f"{int(np.sum(self._y < float(lower)))} observation(s) fall below "
                f"the lower limit {lower}. Truncation requires every y >= {lower}"
            )
        if upper is not None and np.any(self._y > float(upper)):
            raise ConsistencyError(
                f"{self._base_command}: the data violate the truncation: "
                f"{int(np.sum(self._y > float(upper)))} observation(s) fall above "
                f"the upper limit {upper}"
            )
        if not np.allclose(self._y, np.round(self._y)):
            raise ConsistencyError(
                f"{self._base_command}: truncated count models require integer "
                "outcomes; the data contain non-integer values"
            )
        self._lower = float(lower)
        self._upper = None if upper is None else float(upper)
        # Stata names the zero-truncated case ``ztp`` and the general case
        # ``tpoisson``; ``tnbreg`` already covers both.
        if self._family == "poisson":
            self._stata_command = (
                "ztp"
                if self._lower == 1.0 and self._upper is None
                else "tpoisson"
            )

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        lower: float | None = 1,
        upper: float | None = None,
        subset: Any = None,
        weights: str | None = None,
        weight_type: str | None = None,
        offset: Any = None,
        exposure: Any = None,
        dispersion: str = "mean",
    ) -> "_TruncatedBaseT":
        """Build from a formula (Stata ``ztp y x``, ``tpoisson y x, ll(1)``).

        This mirrors :meth:`westata.estimators.discrete._DiscreteBase.from_formula`
        but passes the truncation limits into ``__init__``, where the data are
        validated: the design construction itself is the shared
        :func:`westata.formula.factor.build_design`.

        ``weights``/``weight_type`` implement Stata's ``[fw=]``/``[iw=]``/``[pw=]``.
        MEASURED on StataNow 19.5: all three are accepted by ``ztp``, ``tpoisson``
        and ``tnbreg``; ``[aw=]`` is refused with r(101) "aweights not allowed".

        ``offset``/``exposure`` implement Stata's ``offset(varname)``/``exposure(varname)``,
        both of which all three commands accept (MEASURED; ``offset(off)`` on the 400-row
        fixture moves ``ztp``'s ll from -486.4008 to -456.1478).
        """

        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            data = data.loc[subset]
        data = data.reset_index(drop=True)

        X, names, kept_index = build_design(formula, data)
        lhs = formula.split("~", 1)[0].strip()
        if lhs not in data.columns:
            raise ConsistencyError(
                f"truncated count model: left-hand side must be a plain column "
                f"name, got {lhs!r}"
            )
        y = data.loc[kept_index, lhs].to_numpy(dtype=float)
        resolved = _truncation_weight_type(weight_type, weights, cls._base_command)
        values = _truncation_weight_values(
            weights, resolved, data, kept_index, cls._base_command
        )
        model = cls(
            y, X, lower=lower, upper=upper, param_names=names, dispersion=dispersion
        )
        model._model_data = data.loc[kept_index].reset_index(drop=True)
        # This override builds the design itself, so it must record the response name too:
        # the base class does it for the ordinary count models, and without it e(depvar) is
        # absent and the table's row-name column prints blank.
        model._response_name = lhs
        # Assigned AFTER construction so the subclass constructors need no new parameter --
        # the same pattern as `_DiscreteBase.from_formula`, which the truncated branch
        # cannot reuse because it builds the design itself.
        model._truncation_weights = values
        model._weight_type = resolved
        model._weight_expression = "" if weights is None else f"= {weights}"
        model._offset_values = _resolve_shift_like(
            offset, data, kept_index, cls._base_command, "offset"
        )
        model._exposure_values = _resolve_shift_like(
            exposure, data, kept_index, cls._base_command, "exposure"
        )
        if model._offset_values is not None and model._exposure_values is not None:
            raise ConsistencyError(
                f"{cls._base_command}: offset() and exposure() are alternatives in Stata "
                "(offset() shifts the index, exposure() scales the mean); pass one"
            )
        model._offset_name = offset if isinstance(offset, str) else ""
        model._exposure_name = exposure if isinstance(exposure, str) else ""
        return model

    def _extra_param_names(self, count: int) -> list[str]:
        # STATA RENAMES THE PARAMETER WITH THE DISPERSION, and the name is what `nlcom`/`lincom`
        # expressions and the coefficient table read. MEASURED on StataNow 19.5: `tnbreg ...,
        # dispersion(constant)` posts `/lndelta` while the default posts `/lnalpha`.
        if self._family == "nb":
            names = (
                ["/lndelta"]
                if getattr(self, "_dispersion", "mean") == "constant"
                else ["/lnalpha"]
            )
        else:
            names = []
        return (names + [f"param{i + 1}" for i in range(count)])[:count]

    def _extra_scalars(self) -> dict[str, Any]:
        # Start from the base class's entries (which carry e(title)) and add the
        # truncation bookkeeping. Returning a fresh dict here silently dropped the title.
        scalars = dict(super()._extra_scalars())
        scalars.update(
            {
                "truncation_point": self._lower,
                "lower": self._lower,
                "upper": self._upper,
            }
        )
        return scalars

    # -- predict -----------------------------------------------------------
    #: ``ztp``/``tpoisson``/``tnbreg`` accept only ``n``, ``xb`` and ``stdp``;
    #: Stata rejects ``pr``/``stdf``/``residuals`` with r(198).
    _predict_types = ("xb", "n", "stdp")

    def _predict_kind(
        self, kind: str, exog: np.ndarray, params: np.ndarray, *, nooffset: bool = False
    ) -> np.ndarray:
        """Stata's truncated-count prediction: ``n`` is just ``exp(xb)``.

        The truncation normalisation does **not** enter ``predict, n``: after
        ``ztp y x``, Stata's ``n`` equals ``exp(xb)`` (verified to 1.8e-15), not
        the truncated mean ``mu / (1 - e^-mu)`` that ``fittedvalues`` reports.
        This is a definitional split -- the likelihood is unaffected -- so both
        are available, under their own names.
        """

        linear = exog @ params[: self._X.shape[1]]
        if not nooffset:
            shift = self._predict_shift(linear.size)
            if shift is not None:
                linear = linear + shift
        linear = np.clip(linear, -_ETA_CLIP, _ETA_CLIP)
        if kind == "xb":
            return linear
        return np.exp(linear)


class TruncatedPoisson(_TruncatedBase):
    """Poisson truncated to ``[lower, upper]`` (Stata ``ztp`` / ``tpoisson``).

    ``lower=1`` with no upper limit is the zero-truncated ``ztp``; any other
    limit is Stata's ``tpoisson``, and ``model_name`` follows suit.

    Parameters
    ----------
    endog : array-like
        Count response, length ``n``.
    exog : array-like
        Design matrix ``n x k`` (include a constant).
    lower : float or None, default=1
        Lower truncation limit (``ztp`` when 1, ``tpoisson`` otherwise).
    upper : float or None, optional
        Upper truncation limit; ``None`` means unbounded above.
    param_names : list of str or None, optional
        Names for the design columns.
    dispersion : {'mean', 'constant'}, default='mean'
        Accepted for interface parity (Poisson has no dispersion parameter).
        Enum source: ``westata.estimators.counts`` (Stata tpoisson spelling).

    Returns
    -------
    StataResults
        Coefficients, standard errors and Stata's ``ztp``/``tpoisson`` ``e()``
        scalars.

    Notes
    -----
    Mirrors Stata's ``ztp``/``tpoisson``. ``fweight``, ``iweight`` and
    ``pweight`` are accepted; ``aweight`` is refused by Stata (r(101)).

    Examples
    --------
    Pseudocode (not executed)::

        res = TruncatedPoisson.from_formula("y ~ x", data, lower=1).fit()
        res.params  # Stata: ztp y x
    """

    _family = "poisson"
    _base_command = "ztp"
    _stata_command = "ztp"
    _optimizer = "newton"

    def _fit_default_backend(self, model: _CountLikelihood, maxiter: int) -> Any:
        if model.lower == 1 and model.upper is None and maxiter > 0:
            try:
                with np.errstate(over="raise", invalid="raise", divide="raise"):
                    shift = model._shifted_eta(np.zeros_like(model.endog))
                    fitted = _poisson_newton(
                        model, maxiter, shift=shift, weights=model._weights,
                        results_class=_CountResults,
                    )
                if fitted is not None:
                    return fitted
            except (np.linalg.LinAlgError, FloatingPointError):
                pass
        return self._fit_backend(model, maxiter, self._optimizer_tolerance(1e-10))


class TruncatedNegativeBinomial(_TruncatedBase):
    """Negative binomial truncated to ``[lower, upper]`` (Stata ``tnbreg``).

    ``dispersion='mean'`` is NB2 (Stata's default, parameter ``/lnalpha``);
    ``dispersion='constant'`` is NB1 (parameter ``/lndelta``).

    Parameters
    ----------
    endog : array-like
        Count response, length ``n``.
    exog : array-like
        Design matrix ``n x k`` (include a constant).
    lower : float or None, default=1
        Lower truncation limit.
    upper : float or None, optional
        Upper truncation limit; ``None`` means unbounded above.
    param_names : list of str or None, optional
        Names for the design columns.
    dispersion : {'mean', 'constant'}, default='mean'
        ``'mean'`` selects NB2 (``Var = mu + alpha*mu^2``, ``/lnalpha``);
        ``'constant'`` selects NB1 (``Var = mu*(1 + delta)``, ``/lndelta``).
        Enum source: ``westata.estimators.counts`` (Stata ``dispersion()``
        spelling; this command accepts only those two).

    Returns
    -------
    StataResults
        Coefficients, dispersion parameter and Stata's ``tnbreg`` ``e()``
        scalars, obtained from :meth:`fit`.

    See Also
    --------
    TruncatedPoisson : Truncated Poisson (Stata ``ztp``/``tpoisson``).

    Notes
    -----
    Mirrors Stata's ``tnbreg``. Both dispersion spellings were measured on
    StataNow 19.5 (``dispersion(constant)`` names ``lndelta`` and fits NB1).
    ``fweight``, ``iweight`` and ``pweight`` are accepted; ``aweight`` is r(101).

    Examples
    --------
    Pseudocode (not executed)::

        res = TruncatedNegativeBinomial.from_formula("y ~ x", data).fit()
        res.params  # Stata: tnbreg y x
    """

    _family = "nb"
    _base_command = "tnbreg"
    _stata_command = "tnbreg"
    _optimizer = "bfgs"

    def _fit_default_backend(self, model: _CountLikelihood, maxiter: int) -> Any:
        if self._lower == 1 and self._upper is None and self._dispersion == "mean" and maxiter > 0:
            try:
                with np.errstate(over="raise", invalid="raise", divide="raise"):
                    fitted = self._positive_nb_fit(model, maxiter)
                if fitted is not None:
                    return fitted
            except (np.linalg.LinAlgError, FloatingPointError):
                pass
        return super()._fit_default_backend(model, maxiter)

    def _positive_nb_fit(self, model, maxiter):
        """Seed the full likelihood from truncated Poisson and intercept-only NB2."""
        x, y, w = model.exog, model.endog, model._weights
        options = dict(lower=1, weights=w, offset=model._offset, exposure=model._exposure)
        shift = model._shifted_eta(np.zeros_like(y))
        poisson = _CountLikelihood(y, x, family="poisson", **options)
        initial = _poisson_newton(
            poisson, maxiter, shift=shift, weights=w, results_class=_CountResults
        )
        if initial is None:
            return None
        start = np.r_[initial.params, 0.0]
        const = model.data.const_idx
        if const is not None:
            null = _CountLikelihood(y, np.ones((len(y), 1)), family="nb", **options)
            intercept = np.log(np.average(y, weights=w) / np.average(np.exp(shift), weights=w))
            base = self._nb_newton(null, np.array([intercept, 0.0]), maxiter)
            if base is None:
                # The intercept/dispersion likelihood can be locally nonconcave.
                # Recover its optimum without discarding the full-model start.
                base = null.fit(
                    method="bfgs", start_params=np.array([intercept, 0.0]),
                    maxiter=maxiter, gtol=1e-9, disp=0,
                )
            if not null._has_analytic_score(base.params) or not np.isfinite(base.llf):
                return None
            start[const] += (base.params[0] - np.average(x @ initial.params, weights=w)) / x[0, const]
            start[-1] = base.params[-1]
            expanded = self._weight_type == "fweight" and w is not None and w.sum() != np.count_nonzero(w)
            if expanded or model.loglike(start) <= base.llf:
                start[:-1] = 0.0
                start[const] = base.params[0] / x[0, const]

        fitted = self._nb_newton(model, start, maxiter)
        if fitted is None or not model._has_analytic_score(fitted.params) or fitted.llf <= initial.llf:
            return None
        if const is not None:
            model._null_loglike = base.llf
        return fitted

    @property
    def _bfgs_gtol(self) -> float:
        if self._lower == 1 and self._upper is None and self._dispersion == "mean":
            return 1e-9
        return super()._bfgs_gtol
