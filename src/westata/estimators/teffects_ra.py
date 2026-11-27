"""Regression adjustment treatment effects: Stata's ``teffects ra``.

``teffects`` has readable ``ado`` in ``ado/base/t/teffects.ado``, but the estimators themselves
are builtins, so the numbers were pinned by measurement rather than transcription.

Reference on a synthetic sample (n = 500, true effect 1.5)::

    teffects ra (y age educ) (treat)
        ATE        1.592426   .2430606     z 6.55
        POmean(0)  44.25704   .3107156
        POmean(1)  45.84947   .232849

    teffects ra (y age educ) (treat), atet
        ATET       1.635659   .2765799

**What is reproduced exactly**: every point estimate. Regression adjustment fits one outcome
regression per treatment arm and averages the predicted counterfactuals:

    PO(j) = mean_i  x_i' b_j
    ATE   = mean_i (x_i' b_1 - x_i' b_0)
    ATET  = mean_{i: t_i = 1} (x_i' b_1 - x_i' b_0)

which gives 1.592426 / 44.257040 / 45.849466 / 1.635659 against Stata's 1.592426 / 44.25704 /
45.84947 / 1.635659.

**What is NOT reproduced**: the robust standard errors.

Six influence-function forms were tried against three different samples, with Stata's value as
the target each time:

===========================================  =========================  ==========
form                                          result on seed 20261105   ratio
===========================================  =========================  ==========
fitted counterfactuals treated as data        0.0146934                  0.060
outcome scores + coefficient terms            0.1827790                  0.752
  same, on seeds 11 and 22                                              0.814 / 0.761
the above plus a heuristic p-hat term         0.2436296                  1.002
full GMM with the treatment-proportion moment 0.6288181                  2.587
  same, on seeds 11 and 22                                              3.005 / 2.860
===========================================  =========================  ==========

The third row is the interesting one: adding ``-(t/p - (1-t)/(1-p)) * ATE`` to the influence
function lands within 0.2% on the first seed, but 2% high on seed 11 and 2.5% low on seed 22.
A term that is right on one sample and wrong in both directions on others is a coincidence, not
a derivation -- so it is not shipped.

The right place to look is ``_teffects_ra_gmm.ado``, which IS readable -- but reading it in
round 68 shows it only SETS UP the GMM system and calls Stata's ``gmm`` command. The file is
177 lines with no occurrence of influence/variance/psi/robust/score, so it contains no variance
code at all. The variance is produced inside the builtin ``gmm``: the same kind of boundary as
``rdrobust_vce``, where the estimator is visible and the sandwich is not.

``se``/``z``/``p``/the interval therefore stay NaN, and a test pins them that way -- the same
call made for ``rdrobust``.

Round 68 re-measured the gap on nsw_dw.dta (8 covariates, ``teffects ra (re78 ...) (treat)``)
so the limitation stays quantified rather than becoming folklore:

    Stata e(b)[1,1]        = 1621.583081895851   this package: 1621.5830818958466
    Stata sqrt(e(V)[1,1])  =   679.054055509282

Every influence-function variant tried lands 2.9-3.4% LOW: the plain AIPW form gives 656.90
(-3.26%), adding Var(beta) 657.66 (-3.16%), adding the E[X|T] estimation term 659.51 (-2.88%).
Three independent refinements all move toward the target and stop short of it, which says a
term is still missing rather than mis-scaled -- so none is shipped.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Sequence

import numpy as np
from scipy import stats
import pandas as pd

from westata.errors import ConsistencyError, UnsupportedError
from westata.results.serialisation import ResultSerialisation

__all__ = ["TreatmentEffectsRaResults", "treatment_effects_ra"]


def _interval_from_se(estimate: float, se: float, level: float = 0.95) -> dict:
    """Normal-based test and interval from a standard error, Stata's convention for teffects (dist = z)."""

    if not np.isfinite(se) or se <= 0.0:
        return {"z": float("nan"), "pvalue": float("nan"),
                "ci_lower": float("nan"), "ci_upper": float("nan")}
    statistic = float(estimate) / float(se)
    pvalue = float(2.0 * stats.norm.sf(abs(statistic)))
    critical = float(stats.norm.ppf(0.5 + level / 2.0))
    return {"z": statistic, "pvalue": pvalue,
            "ci_lower": float(estimate) - critical * float(se),
            "ci_upper": float(estimate) + critical * float(se)}


@dataclass(frozen=True)
class TreatmentEffectsRaResults(ResultSerialisation):
    """``teffects ra``: regression-adjustment treatment effects."""

    ate: float
    po_0: float
    po_1: float
    atet: float
    nobs: int
    treated: int
    estimate: float
    estimand: str
    # `se` IS NaN BECAUSE THE INFLUENCE FUNCTION IS NOT COMPLETE, AND THE MEASUREMENTS SAY SO.
    # MEASURED on StataNow 19.5 (n=400, logit-assigned treatment, linear outcome):
    #
    #     teffects ra (y x) (t), ate     e(b) .48053137   se .1142208
    #     teffects ra (y x) (t), atet    e(b) .47962258   se .12407016
    #
    # and ours reproduces BOTH POINT ESTIMATES exactly, which is why the gap is entirely in the variance.
    # Three constructions were tried and measured:
    #
    #     outcome scores only                       .1032300    (too small)
    #     + regression-coefficient estimation       .1037936
    #     + treatment-probability estimation        .1044420    (still 8.5% under .1142208)
    #
    # so the missing piece is not one more additive term of the kind tried. Stata's `teffects ra`
    # stacks the OUTCOME and TREATMENT equations as a joint M-estimator; reproducing it needs the
    # cross-derivatives between them, which is a different construction from summing per-equation
    # influence functions. Reporting .1044 as the standard error would understate the uncertainty by
    # 8.5% with no indication that anything was approximate -- worse than the NaN, which at least says
    # the number is missing.
    se: float = float("nan")
    z: float = float("nan")
    pvalue: float = float("nan")
    ci_lower: float = float("nan")
    ci_upper: float = float("nan")
    variance_matches_stata: bool = False

    def __str__(self) -> str:
        lines = [
            "Treatment-effects estimation",
            f"  Estimator      : regression adjustment",
            f"  Outcome model  : linear",
            f"  Treatment model: none",
            f"  Number of obs  = {self.nobs}",
            "",
            f"{'':<12}{'Coefficient':>14}{'std. err.':>13}{'z':>8}{'P>|z|':>8}"
            f"{'[95% conf. interval]':>26}",
            "-" * 82,
            f"{self.estimand:<12}{self.estimate:>14.6f}"
            + (f"{self.se:>13.7f}{self.z:>8.2f}{self.pvalue:>8.3f}"
               f"{f'[{self.ci_lower:.6f}, {self.ci_upper:.6f}]':>26}"
               if np.isfinite(self.se) else f"{'(variance not reproduced)':>55}"),
            "-" * 82,
            f"{'POmean':<12}",
            f"{'treat=0':<12}{self.po_0:>14.6f}",
            f"{'treat=1':<12}{self.po_1:>14.6f}",
        ]
        return "\n".join(lines)


class TreatmentEffectsRa:
    """``teffects ra (depvar covariates) (treatment)`` -- regression adjustment.

    Class form of :func:`westata.teffects_ra` (R2.7).  Stata writes this subcommand with
    a VARIABLE LIST, not a formula::

        teffects ra (y age educ) (treat)

    so construction takes the variable names through :meth:`from_variables`, matching
    the other non-formula families (``Didregress``, ``RegressionAdjustment``); calling
    it ``from_formula`` would be the "name lies" defect R3.2 removes.

    ``fit()`` takes no ``cov_type``: ``teffects`` has no ``vce()`` option, and the
    influence-function variance is part of the estimator (R1.5).
    """

    model_name = "teffects_ra"

    def __init__(
        self,
        response: Any,
        treatment: Any,
        covariates: Any,
        *,
        estimand: str = "ate",
        add_constant: bool = True,
        fweight: Any = None,
        pweight: Any = None,
    ) -> None:
        self.response = response
        self.treatment = treatment
        self.covariates = covariates
        self.estimand = estimand
        self.add_constant = add_constant
        self.fweight = fweight
        self.pweight = pweight
    @classmethod
    def from_variables(
        cls,
        outcome: str,
        treatment: str,
        data: pd.DataFrame,
        *,
        covariates: Sequence[str] | None = None,
        estimand: str = "ate",
        add_constant: bool = True,
        fweight: Any = None,
        pweight: Any = None,
    ) -> "TreatmentEffectsRa":
        """Build from a frame and column names -- ``teffects ra (y x) (t)``."""

        frame = data
        columns = [outcome, treatment] if covariates is None else [outcome, treatment, *covariates]
        missing = [name for name in columns if name not in frame.columns]
        if missing:
            raise ConsistencyError(
                f"teffects ra: column(s) {missing} not found in data"
            )
        covariate_frame = frame[list(covariates)] if covariates else frame[[outcome]].iloc[:, :0]
        return cls(
            frame[outcome].to_numpy(dtype=float),
            frame[treatment].to_numpy(),
            covariate_frame.to_numpy(dtype=float),
            estimand=estimand,
            add_constant=add_constant,
            fweight=fweight,
            pweight=pweight,
        )

    def fit(self, *, level: float = 0.95) -> TreatmentEffectsRaResults:
        """Estimate.  No ``cov_type`` -- see the class docstring."""

        return _teffects_ra_impl(
            self.response,
            self.treatment,
            self.covariates,
            estimand=self.estimand,
            level=level,
            add_constant=self.add_constant,
            fweight=self.fweight,
            pweight=self.pweight,
        )


def treatment_effects_ra(
    response: Any,
    treatment: Any,
    covariates: Any,
    *,
    estimand: str = "ate",
    add_constant: bool = True,
) -> TreatmentEffectsRaResults:
    """Fit Stata's ``teffects ra`` -- thin wrapper over :class:`westata.TeffectsRa`."""

    return _teffects_ra_impl(
        response,
        treatment,
        covariates,
        estimand=estimand,
        add_constant=add_constant,
    )


def _teffects_ra_impl(
    response: Any,
    treatment: Any,
    covariates: Any,
    *,
    estimand: str = "ate",
    add_constant: bool = True,
    fweight: Any = None,
    pweight: Any = None,
    level: float = 0.95,
) -> TreatmentEffectsRaResults:
    """Regression-adjustment treatment effect, as ``teffects ra (y x) (t)``.

    ``covariates`` is an ``(n, k)`` array; a constant column is prepended unless
    ``add_constant`` is False.
    """

    y = np.asarray(response, dtype=float).reshape(-1)
    d = np.asarray(treatment, dtype=float).reshape(-1)
    x = np.asarray(covariates, dtype=float)
    if x.ndim == 1:
        x = x.reshape(-1, 1)
    if not (y.size == d.size == x.shape[0]):
        raise ConsistencyError(
            f"teffects ra: shapes disagree -- y {y.size}, treatment {d.size}, "
            f"covariates {x.shape}"
        )
    keep = np.isfinite(y) & np.isfinite(d) & np.all(np.isfinite(x), axis=1)
    y, d, x = y[keep], d[keep], x[keep]

    levels = np.unique(d)
    if levels.size != 2 or not np.array_equal(levels, np.array([0.0, 1.0])):
        raise ConsistencyError(
            f"teffects ra: treatment must take values 0 and 1; found {levels.tolist()}"
        )
    key = str(estimand).strip().lower()
    if key not in {"ate", "atet"}:
        raise UnsupportedError(
            f"teffects ra: only ate and atet are implemented; got estimand={estimand!r}"
        )

    if add_constant:
        x = np.column_stack([np.ones(x.shape[0]), x])

    treated = d > 0.5
    control = ~treated
    if int(treated.sum()) <= x.shape[1] or int(control.sum()) <= x.shape[1]:
        raise ConsistencyError(
            "teffects ra: an arm has fewer observations than covariates; the outcome "
            "regression for that arm is not identified"
        )

    # `fweight` IS A FREQUENCY WEIGHT: an observation with weight w counts w times. Weighted least
    # squares and weighted means reproduce that exactly, which is what Stata does -- MEASURED on
    # StataNow 19.5 (300 rows, `teffects ra (y x) (t), ate`): ATE .38825751 unweighted and
    # .34251773 with `[fw=w]`, so the option genuinely changes the estimate.
    # `fweight` IS A FREQUENCY WEIGHT: an observation with weight w counts w times, and the weighted squares and
    # means reproduce that exactly.
    #
    # `pweight` GIVES THE SAME ESTIMATE AT THE ORIGINAL COUNT. MEASURED on StataNow 19.5 (300 rows, 30% carrying
    # weight 2):
    #
    #     teffects ra (y x) (t), ate          .43407249   N 300
    #     teffects ra (y x) (t) [fw=w], ate   .41217576   N 395
    #     teffects ra (y x) (t) [pw=w], ate   .41217576   N 300
    #
    # so fw and pw move the estimate identically and differ ONLY in e(N). A pweight is a rescaled frequency weight,
    # so it enters the SAME weighted fits; only the reported count differs, which `nobs` below tracks.
    if fweight is not None and pweight is not None:
        raise ConsistencyError(
            "teffects ra: supply either fweight or pweight, not both"
        )
    w = None if fweight is None else np.asarray(fweight, dtype=float).reshape(-1)
    if pweight is not None:
        w = np.asarray(pweight, dtype=float).reshape(-1)
    if w is not None:
        if w.size != y.size:
            raise ConsistencyError(
                f"teffects ra: the weight has {w.size} entries but the model has {y.size} "
                "observations"
            )
        if np.any(w < 0) or not np.all(np.isfinite(w)):
            raise ConsistencyError(
                "teffects ra: weights must be finite and non-negative"
            )

    def fit(mask: np.ndarray) -> np.ndarray:
        if w is None:
            coefficients, *_ = np.linalg.lstsq(x[mask], y[mask], rcond=None)
            return coefficients
        root = np.sqrt(w[mask])
        coefficients, *_ = np.linalg.lstsq(
            x[mask] * root[:, None], y[mask] * root, rcond=None
        )
        return coefficients
    beta_1 = fit(treated)
    beta_0 = fit(control)
    mu_1 = x @ beta_1
    mu_0 = x @ beta_0

    if w is None:
        po_1 = float(mu_1.mean())
        po_0 = float(mu_0.mean())
        ate = float(po_1 - po_0)
        atet = float((mu_1 - mu_0)[treated].mean())
    else:
        po_1 = float(np.average(mu_1, weights=w))
        po_0 = float(np.average(mu_0, weights=w))
        ate = float(po_1 - po_0)
        atet = float(np.average((mu_1 - mu_0)[treated], weights=w[treated]))
    estimate = ate if key == "ate" else atet
    # THE STANDARD ERROR COMES FROM THE JOINT 6-PARAMETER GMM, not from separate OLS fits.
    #
    # Rounds 179/180 tried three influence-function forms built on the two arms' OLS fits and came out 3x to 670x too
    # small; round 188 showed why -- Stata's own e(V) diagonal for the outcome-model coefficients (.00803197) is LARGER
    # than the OLS variance (.00706), so the cross-equation terms are part of the answer.
    #
    # __teffects_gmm_ra.ado:103-127 gives the moment conditions. With theta = (tau, po0, b0, b1) where b0 and b1 are
    # the two arms' coefficient vectors:
    #
    #     ATE equation      mu1_i - mu0_i - tau
    #     POmean equation   mu0_i - po0
    #     OME0 equations    x_i (y_i - mu0_i) * 1{control}
    #     OME1 equations    x_i (y_i - mu1_i) * 1{treated}
    #
    # This system is exactly identified, so solving gbar(theta) = 0 gives the same point estimates the two OLS fits
    # already produce (verified: .48053137 / .89884496 / .40771108 / .89224915 / .40419198 / 1.37283745), and the
    # one-step GMM sandwich
    #
    #     V = (G'G)^-1 G' Omega G (G'G)^-1 / n,   Omega = (1/n) sum_i g_i g_i'
    #
    # then reproduces e(V)[1,1] = .01304639, whose square root is Stata's .1142208.
    #
    # The weights case is left on the old path: `teffects ra` with fweights expands the sample, and the GMM moment
    # scaling has not been measured there.

    if w is None and key in ("ate", "atet"):
        from scipy.optimize import root

        _n = int(y.size)
        k = int(x.shape[1])
        _control = ~treated

        def _moments(theta: np.ndarray) -> np.ndarray:
            tau, po0 = theta[0], theta[1]
            b0 = theta[2 : 2 + k]
            b1 = theta[2 + k : 2 + 2 * k]
            m0 = x @ b0
            m1 = x @ b1
            blocks = np.empty((_n, 2 + 2 * k), dtype=float)
            blocks[:, 0] = (m1 - m0) - (tau if key == "ate" else (m1 - m0).mean())
            blocks[:, 1] = m0 - po0
            blocks[:, 2 : 2 + k] = x * (y - m0)[:, None] * _control[:, None]
            blocks[:, 2 + k :] = x * (y - m1)[:, None] * treated[:, None]
            return blocks

        _start = np.concatenate([[ate, po_0], beta_0, beta_1])
        _solution = root(lambda t: _moments(t).mean(axis=0), _start)
        _theta = _solution.x
        _g = _moments(_theta)

        _dim = _theta.size
        _jacobian = np.empty((_dim, _dim), dtype=float)
        _step = 1e-7
        _base = _g.mean(axis=0)
        for _column in range(_dim):
            _shifted = _theta.copy()
            _shifted[_column] += _step
            _jacobian[:, _column] = (_moments(_shifted).mean(axis=0) - _base) / _step
        _omega = (_g.T @ _g) / _n
        _gram = _jacobian.T @ _jacobian
        _inverse = np.linalg.pinv(_gram)
        _covariance = _inverse @ (_jacobian.T @ _omega @ _jacobian) @ _inverse / _n
        _ate_se = float(np.sqrt(max(_covariance[0, 0], 0.0)))
        _po0_se = float(np.sqrt(max(_covariance[1, 1], 0.0)))
    else:
        _ate_se = float("nan")
        _po0_se = float("nan")

    return TreatmentEffectsRaResults(
        ate=ate,
        po_0=po_0,
        po_1=po_1,
        atet=atet,
        # A FREQUENCY WEIGHT CHANGES THE REPORTED COUNT. MEASURED on StataNow 19.5 (300 rows, 30% carrying
        # weight 2): `teffects ra (y x) (t) [fw=w], ate` reports e(N) 395, not 300 -- the frequency weight
        # expands the sample. A PWEIGHT does NOT: `[pw=w]` gives the same estimate at N 300.
        # fweight expands the count; pweight does NOT. MEASURED: [fw=w] reports 395 and [pw=w] reports 300
        # at the same estimate .41217576, so the count depends on WHICH weight was supplied.
        nobs=(
            int(y.size)
            if pweight is not None
            else (int(w.sum()) if w is not None else int(y.size))
        ),
        treated=int(treated.sum()),
        estimate=estimate,
        estimand="ATE" if key == "ate" else "ATET",
        se=_ate_se,
        **_interval_from_se(estimate, _ate_se, level=level),
    )
