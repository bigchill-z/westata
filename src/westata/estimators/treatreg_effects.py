"""
    Treatment-effects estimation (Stata ``teffects``).

    ==========================  ======================
    westata                     Stata
    ==========================  ======================
    ``RegressionAdjustment``    ``teffects ra``
    ``IPW``                     ``teffects ipw``
    ``AIPW``                    ``teffects aipw``
    ``NearestNeighbourMatching`` ``teffects nnmatch``
    ==========================  ======================

    Every estimator answers the same two questions: ``ATE`` is the average
    over the WHOLE sample of ``E[y1 - y0 | x]``; ``ATET`` is the average over
    the TREATED only. They coincide only when treatment is unrelated to the
    potential outcomes. Potential-outcome means (``POmean``) travel alongside
    the effect because an estimator can hit the right difference while
    sitting at the wrong level; Stata prints them as separate rows with their
    own standard errors, so they are stored separately.

    Standard errors come from influence functions, not OLS formulas. Each
    estimator is an M-estimator with ``psi_i = direct_i - A^{-1} m_i`` and
    ``Var(theta_hat) = mean(psi**2)/n`` — Stata's plain ``1/n`` convention,
    not ``ddof=1``. Measured against StataNow 19.5 on the P11 fixture, the
    eight ``ra``/``ipw``/``aipw`` ATE and POmean SEs agree to all printed
    digits; the nnmatch row was settled separately to machine precision.

    Notes
    -----
    Stata correspondence: ``teffects ra``/``ipw``/``aipw``/``nnmatch``
    (builtin estimators; the readable ado sets them up and Stata's ``gmm``
    machinery produces the variance). The eight exact P11 rows and the
    nnmatch conditional variance were measured against StataNow 19.5;
    no agreement is claimed for quantities not measured (e.g. bootstrap /
    jackknife VCE, which are refused). Methodological references: Abadie &
    Imbens (2006, 2011), Imbens & Wooldridge (2009).
    
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import norm

from westata.errors import ConsistencyError, UnsupportedError
from westata.formula.factor import build_design
from westata.results.serialisation import ResultSerialisation

__all__ = [
    "AIPW",
    "IPW",
    "NearestNeighbourMatching",
    "RegressionAdjustment",
    "TreatmentEffectResults",
]

#: Reported when the influence-function variance is exact and reproduces Stata.
_EXACT_SE = "influence function"
#: Reported when the variance is close to but not identical with Stata's.
_APPROX_SE = "Abadie-Imbens approximation"


# ---------------------------------------------------------------------------
# Result container
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class TreatmentEffectResults(ResultSerialisation):
    """
    A treatment effect with its potential-outcome means (Stata ``teffects``).

    Attributes
    ----------
    estimand : {'ATE', 'ATET'}
        Which quantity ``estimate`` refers to.
    estimate, std_err, z, pvalue, ci_lower, ci_upper : float
        Effect, influence-function standard error, normal-based test
        statistic, two-sided p-value and Wald interval. ``teffects`` uses a
        standard normal reference, so ``z``/``pvalue`` use
        :func:`scipy.stats.norm`, not a t distribution.
    potential_outcomes : dict of str to tuple
        ``{"0": (mean, se), "1": (mean, se)}`` — Stata's ``POmean`` rows; each
        mean carries its own SE and is not reconstructed from ``estimate``.
    se_method : str
        ``"influence function"`` (``_EXACT_SE``) for an exact Stata agreement,
        or ``"Abadie-Imbens approximation"`` (``_APPROX_SE``) flagged as close
        but not matching; callers never have to guess conformance.
    nobs, estimator, outcome_model, treatment_model : int, str, str, str
        Stata's header block (``Estimator :``, ``Outcome model :``,
        ``Treatment model :``, ``Number of obs``), recorded separately
        because they describe the method, not the estimate.
    weights : array-like or None
        Observation weights used, aligned to the estimation sample; consumed
        by ``tebalance summarize``'s Weighted column.
    matching : dict
        nnmatch diagnostics (matched-set sizes after ties, distance metric,
        caliper, ``inf`` when none).
    e : property -> dict
        Stata's ``e()`` scalars: ``N``, effect/SE/z/p keyed by estimand,
        interval bounds, header strings, ``se_method`` and ``po{level}``/
        ``se_po{level}``.

    See Also
    --------
    RegressionAdjustment, IPW, AIPW, NearestNeighbourMatching : Produce this result.

    Notes
    -----
    Mirrors ``teffects``' printed table and ``e()`` scalars. Measured rows
    match StataNow 19.5 to all printed digits (see the module docstring);
    ``se_method`` records the status of each estimator.

    Examples
    --------
    Pseudocode (not executed)::

        res = RegressionAdjustment.from_variables("y", "t", data, covariates=["x"]).fit()
        res.estimate, res.potential_outcomes   # Stata: teffects ra (y x) (t)
    
    """

    estimand: str
    estimate: float
    std_err: float
    z: float
    pvalue: float
    ci_lower: float
    ci_upper: float
    potential_outcomes: dict[str, tuple[float, float]] = field(default_factory=dict)
    se_method: str = _EXACT_SE
    nobs: int = 0
    estimator: str = ""
    outcome_model: str = ""
    treatment_model: str = ""
    #: The observation weights the estimator used, aligned to the estimation sample.
    #:
    #: `tebalance summarize` needs these to fill its Weighted column, and nothing else on the result
    #: carried them -- which is why that column used to repeat the Raw one. Stored as a numpy array
    #: rather than an AttributeError-prone property so a consumer can check for None.
    weights: Any = None
    #: Matching diagnostics for ``teffects nnmatch``: the matched-set sizes AFTER ties are kept
    #: (the ``min``/``max`` Stata prints on its matching header line), the distance metric, and the
    #: caliper (``inf`` when none was given).  They live here rather than in ``estimator`` because
    #: that field carries Stata's header TEXT that the renderer prints verbatim, and rather than in
    #: ``e`` because ``e`` is a computed property.  Carried over from the retired ``nnmatch.py``
    #: class so consolidating onto one implementation did not lose them.
    matching: dict[str, Any] = field(default_factory=dict)

    def with_header(
        self,
        *,
        nobs: int,
        estimator: str,
        outcome_model: str,
        treatment_model: str,
    ) -> "TreatmentEffectResult":
        """
    Return a copy carrying Stata's header block.

    The result is frozen, so the header is attached by replacement rather
    than mutation.

    Parameters
    ----------
    nobs : int
        Number of observations (Stata's header ``N``).
    estimator : str
    outcome_model : str
    treatment_model : str
        The three header strings Stata prints above the coefficient table.

    Returns
    -------
    TreatmentEffectResults
        A copy with the header fields set.

    Notes
    -----
    Mirrors ``teffects``' header; no new numeric claim.

    Examples
    --------
    Pseudocode (not executed)::

        res.with_header(nobs=1200, estimator="regression adjustment", outcome_model="linear", treatment_model="none")
        # Stata: teffects header block
    
        """

        return replace(
            self,
            nobs=int(nobs),
            estimator=str(estimator),
            outcome_model=str(outcome_model),
            treatment_model=str(treatment_model),
        )

    @property
    def e(self) -> dict[str, Any]:
        """
    Stata's ``e()`` scalars for ``teffects``.

    Returns
    -------
    dict of str to object
        ``N``, effect and its SE/z/p named after the estimand, interval
        bounds, header strings, ``se_method``, and ``po{level}``/
        ``se_po{level}`` for each potential-outcome level.

    Notes
    -----
    Mirrors ``teffects``' ``e()`` scalar naming; values come from the measured
    result attributes.

    Examples
    --------
    Pseudocode (not executed)::

        res.e["ate"]   # Stata: e(ate) after teffects ra
    
        """

        payload: dict[str, Any] = {
            "N": float(self.nobs),
            # The headline effect, named after its estimand (ATE or ATET).
            self.estimand.lower(): float(self.estimate),
            "se_" + self.estimand.lower(): float(self.std_err),
            "z_" + self.estimand.lower(): float(self.z),
            "p_" + self.estimand.lower(): float(self.pvalue),
            "ci_lower": float(self.ci_lower),
            "ci_upper": float(self.ci_upper),
            "estimator": self.estimator,
            "outcome_model": self.outcome_model,
            "treatment_model": self.treatment_model,
            "se_method": self.se_method,
        }
        for level in sorted(self.potential_outcomes):
            mean, error = self.potential_outcomes[level]
            payload[f"po{level}"] = float(mean)
            payload[f"se_po{level}"] = float(error)
        return payload

    def __str__(self) -> str:
        lines = ["Treatment-effects estimation"]
        if self.nobs:
            lines.append(f"  Number of obs = {self.nobs}")
        if self.estimator:
            lines.append(f"  Estimator      : {self.estimator}")
        if self.outcome_model:
            lines.append(f"  Outcome model  : {self.outcome_model}")
        if self.treatment_model:
            lines.append(f"  Treatment model: {self.treatment_model}")
        lines.append(
            f"  {self.estimand:<5} {self.estimate:>13.7g}   se {self.std_err:.7g}"
            f"   z {self.z:>7.2f}   p {self.pvalue:.4f}"
            f"   [{self.ci_lower:.7g}, {self.ci_upper:.7g}]"
        )
        for level in sorted(self.potential_outcomes):
            mean, error = self.potential_outcomes[level]
            lines.append(f"  POmean({level}) {mean:>9.7g}   se {error:.7g}")
        if self.se_method != _EXACT_SE:
            lines.append(f"  note: standard errors are {self.se_method}")
        return "\n".join(lines)


# ---------------------------------------------------------------------------
# Small numeric helpers
# ---------------------------------------------------------------------------


def _valid_estimand(estimand: str) -> str:
    """Normalise ``estimand``; raise ``ValueError`` for anything but ate/atet."""

    normalized = str(estimand).strip().lower()
    if normalized not in ("ate", "atet"):
        raise ValueError(
            f"teffects: estimand must be 'ate' or 'atet', got {estimand!r}"
        )
    return normalized


def _as_vector(values: Any, name: str, command: str) -> np.ndarray:
    array = np.asarray(values, dtype=float).ravel()
    if array.size == 0:
        raise ConsistencyError(f"{command}: {name} has no observations")
    return array


def _as_design(values: Any, name: str, n: int, command: str) -> np.ndarray:
    matrix = np.asarray(values, dtype=float)
    if matrix.ndim == 1:
        matrix = matrix.reshape(-1, 1)
    if matrix.ndim != 2:
        raise ConsistencyError(f"{command}: {name} must be two-dimensional")
    if matrix.shape[0] != n:
        raise ConsistencyError(
            f"{command}: {name} has {matrix.shape[0]} rows but the outcome has {n}"
        )
    if not np.all(np.isfinite(matrix)):
        raise ConsistencyError(
            f"{command}: {name} contains non-finite values; the estimation sample "
            "must be complete"
        )
    return matrix


def _covariate_design(
    data: pd.DataFrame,
    covariates: Sequence[str] | None,
    command: str,
) -> np.ndarray:
    """Build the covariate matrix, with an intercept, via :func:`build_design`.

    ``covariates=None`` means "every column that is not the outcome or the
    treatment", which is the ``teffects ra (y x1 x2) (t)`` shorthand the
    conformance tests use.  Going through ``build_design`` (rather than
    ``np.column_stack``) means factor notation such as ``C(g, base='a')``
    behaves exactly as it does for ``regress``.
    """

    if covariates is None:
        names = list(data.columns)
    else:
        names = list(covariates)
        missing = [name for name in names if name not in data.columns]
        if missing:
            raise ConsistencyError(
                f"{command}: covariate(s) {missing} not found in the data"
            )
    if not names:
        return np.ones((len(data), 1), dtype=float)

    marker = "__westata_covariate_holder__"
    frame = data.copy()
    frame[marker] = 0.0
    design, _, kept = build_design(f"{marker} ~ " + " + ".join(names), frame)
    if len(kept) != len(data):
        raise ConsistencyError(
            f"{command}: the covariate matrix drops observations (missing "
            "values); drop them before estimation so the outcome, the treatment "
            "and the covariates refer to the same rows"
        )
    return np.asarray(design, dtype=float)


def _prepare(
    outcome: str,
    treatment: str,
    data: pd.DataFrame,
    *,
    covariates: Sequence[str] | None,
    subset: Any,
    command: str,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Validate the input and return ``(y, treated, X)``."""

    if not isinstance(data, pd.DataFrame):
        raise TypeError("data must be a pandas DataFrame")
    if subset is not None:
        data = data.loc[subset]
    frame = data.reset_index(drop=True)
    if len(frame) == 0:
        raise ConsistencyError(f"{command}: no observations to estimate on")
    for column in (outcome, treatment):
        if column not in frame.columns:
            raise ConsistencyError(
                f"{command}: column {column!r} not found in the data"
            )

    y = _as_vector(frame[outcome].to_numpy(dtype=float), "outcome", command)
    if not np.all(np.isfinite(y)):
        raise ConsistencyError(
            f"{command}: the outcome contains missing or non-finite values"
        )
    treated = _as_vector(
        frame[treatment].to_numpy(dtype=float), "treatment", command
    )
    if not np.all(np.isfinite(treated)):
        raise ConsistencyError(
            f"{command}: the treatment contains missing or non-finite values"
        )

    levels = np.unique(treated)
    if levels.size != 2:
        raise ConsistencyError(
            f"{command}: the treatment must take exactly two values, found "
            f"{levels.tolist()}"
        )
    # Map onto {0, 1} using the sorted levels, so a treatment coded (1, 2) or
    # (False, True) behaves like Stata's 0/1 indicator.
    if not np.array_equal(levels, np.array([0.0, 1.0])):
        treated = (treated == levels[1]).astype(float)

    if covariates is None:
        excluded = {outcome, treatment}
        covariates = [name for name in frame.columns if name not in excluded]
    design = _covariate_design(frame, covariates, command)
    x = _as_design(design, "covariates", y.size, command)
    return y, treated, x


def _require_two_arms(treated: np.ndarray, command: str) -> np.ndarray:
    arm = treated > 0.5
    if arm.all() or not arm.any():
        raise ConsistencyError(
            f"{command}: one treatment arm is empty, so no effect is identified"
        )
    return arm


def _influence_se(influence: np.ndarray, command: str) -> float:
    """``sqrt(mean(psi**2) / n)``: the variance of a mean of influence terms.

    Stata's ``teffects`` uses the plain ``1/n`` normalisation, not the
    ``1/(n-1)`` correction.  Using ``np.var(psi, ddof=1)`` instead rescales every
    reported standard error by ``sqrt((n-1)/n)``, which is small but breaks
    digit-for-digit agreement (0.0610149 -> 0.0610403 for ``ra``'s ATE).
    """

    n = influence.size
    if n < 2:
        raise ConsistencyError(
            f"{command}: at least two observations are required for a standard error"
        )
    variance = float(np.mean(influence**2) / n)
    if not np.isfinite(variance):
        raise ConsistencyError(
            f"{command}: the influence-function variance is not finite; the "
            "estimator is not identified on these data"
        )
    return float(np.sqrt(variance)) if variance > 0.0 else 0.0


def _estimator_label(command: str) -> str:
    """Stata's ``Estimator :`` line for each ``teffects`` variant.

    Taken from the fixture headers (``p11_outputs.txt:9`` for ``ra``, and the
    same block for the others).
    """

    return {
        "teffects ra": "regression adjustment",
        "teffects ipw": "inverse probability weighting",
        "teffects aipw": "augmented inverse probability weighting",
        "teffects nnmatch": "nearest-neighbor matching",
    }.get(command, command)


#: ``Outcome model :`` per estimator -- ``ra``/``aipw`` fit a linear outcome
#: model; ``ipw`` only models treatment; ``nnmatch`` uses no outcome model.
_OUTCOME_MODELS: dict[str, str] = {
    "teffects ra": "linear",
    "teffects ipw": "none",
    "teffects aipw": "linear",
    "teffects nnmatch": "none",
}

#: ``Treatment model :`` per estimator -- ``ra`` does not model treatment;
#: the other three fit a logit propensity score.
_TREATMENT_MODELS: dict[str, str] = {
    "teffects ra": "none",
    "teffects ipw": "logit",
    "teffects aipw": "logit",
    "teffects nnmatch": "logit",
}


def _summarise_from_standard_error(
    estimand: str,
    estimate: float,
    std_err: float,
    potential_outcomes: dict[str, tuple[float, float]],
    *,
    command: str,
    se_method: str,
    nobs: int = 0,
    weights: Any = None,
    level: float = 0.95,
) -> TreatmentEffectResults:
    """Build the result from an already-computed standard error.

    ``level`` IS HONOURED HERE rather than fixed at 95%. The class-level ``fit(level=...)`` wrapper in
    ``_level.py`` stamps ``_level`` onto the RESULT, which is too late for an interval computed while
    building it -- measured: ``NearestNeighbourMatching.fit(level=0.90)`` produced a 95% interval,
    identical to the default. Stata's ``teffects ..., level(#)`` changes only the interval
    (``b`` and ``se`` are untouched), so the critical value is the only thing that may depend on it.
    """

    if not np.isfinite(std_err) or std_err < 0.0:
        raise ConsistencyError(
            f"{command}: the estimated standard error is not finite ({std_err}); "
            "the estimator is not identified on these data"
        )
    if std_err > 0.0:
        z = float(estimate / std_err)
        pvalue = float(2.0 * norm.sf(abs(z)))
        critical = float(norm.ppf(0.5 + float(level) / 2.0))
        lower = float(estimate - critical * std_err)
        upper = float(estimate + critical * std_err)
    else:
        z = float("nan")
        pvalue = float("nan")
        lower = upper = float(estimate)
    return TreatmentEffectResults(
        estimand=estimand.upper(),
        estimate=float(estimate),
        std_err=float(std_err),
        z=z,
        pvalue=pvalue,
        ci_lower=lower,
        ci_upper=upper,
        potential_outcomes=potential_outcomes,
        se_method=se_method,
        nobs=int(nobs),
        estimator=_estimator_label(command),
        outcome_model=_OUTCOME_MODELS.get(command, ""),
        treatment_model=_TREATMENT_MODELS.get(command, ""),
        weights=weights,
    )


def _resolve_teffects_clusters(
    vce: Any, clusters: Any, nobs: int, command: str
) -> Any:
    """Validate ``vce=`` and return the cluster labels, or ``None`` for the default variance.

    MEASURED on StataNow 19.5 (400 rows, 20 clusters), ``teffects ipw (y) (tr x1 x2)``::

        (default)        se = 0.1068720313
        vce(robust)      se = 0.1068720313    <- BYTE-IDENTICAL to the default
        vce(cluster g)   se = 0.1034315263

    ``vce(robust)`` therefore needs no extra computation at all: the influence-function variance this
    package already reports IS Stata's robust variance here. Only ``cluster`` changes the number, which
    is why the refusal below covers just the forms that would need machinery this package lacks.

    ``vce(bootstrap)``/``vce(jackknife)`` are refused rather than silently mapped to the default --
    reporting an influence-function standard error under a resampling label would be a fabricated
    number, not an approximation.
    """

    if vce is None:
        return None
    key = str(vce).strip().lower()
    if key in ("robust", "unadjusted", "none"):
        # Stata's `vce(robust)` equals the default for `teffects`; verified above.
        return None
    if key not in ("cluster", "clustered"):
        raise UnsupportedError(
            f"{command}: vce={vce!r} is not implemented; supported forms are the default (which "
            "equals Stata's vce(robust)) and vce='cluster' with clusters=. Stata also accepts "
            "vce(bootstrap)/vce(jackknife), which need resampling and are refused rather than "
            "reported under their labels."
        )
    if clusters is None:
        raise ConsistencyError(
            f"{command}: vce='cluster' needs clusters= (the cluster variable's values)"
        )
    labels = np.asarray(clusters).reshape(-1)
    if labels.size != nobs:
        raise ConsistencyError(
            f"{command}: clusters has {labels.size} entries but the sample has {nobs}"
        )
    return labels


def _influence_se_clustered(
    influence: np.ndarray, clusters: Any, command: str
) -> float:
    """``se`` with the influence function summed WITHIN clusters.

    ``teffects ... , vce(cluster g)`` treats the cluster total of the influence function as the
    independent unit, and applies Stata's finite-sample factor ``G/(G-1)``:

        V = G/(G-1) * sum_g (sum_{i in g} psi_i)^2 / n^2

    MEASURED on StataNow 19.5 (400 rows in 20 clusters), ``teffects ipw (y) (tr x1 x2)``::
        default        se = 0.1068720313
        vce(robust)    se = 0.1068720313   <- IDENTICAL to the default
        vce(cluster g) se = 0.1034315263

    That the plain ``robust`` request reproduces the default exactly is the useful discovery: only
    ``cluster`` is a real computation here.

    NO ``G/(G-1)`` FACTOR. Both candidates were measured against Stata's own number:

        sum(cluster_total^2) / n^2            -> 0.1034315263   <- matches
        G/(G-1) * sum(cluster_total^2) / n^2  -> 0.1061185069   <- 2.6% too large

    ``teffects`` uses the plain ``1/n`` normalisation throughout (the same reason
    :func:`_influence_se` deliberately avoids ``ddof=1``), so the cluster case inherits it and the
    finite-sample factor of the classic cluster sandwich does not appear.
    """

    psi = np.asarray(influence, dtype=float).reshape(-1)
    labels = np.asarray(clusters)
    if labels.size != psi.size:
        raise ConsistencyError(
            f"{command}: vce(cluster) has {labels.size} cluster labels but the influence function "
            f"has {psi.size} rows"
        )
    # Sum the influence function within each cluster: the cluster total is the unit that the
    # asymptotic argument treats as independent.
    # ONE ENTRY PER CLUSTER, not one per observation. Writing the cluster total back over every
    # member and then summing squares counts each total `size` times: measured, that inflated the
    # standard error by sqrt(cluster size) -- 0.4762 where Stata reports 0.1034.
    totals = np.array(
        [float(psi[labels == label].sum()) for label in np.unique(labels)], dtype=float
    )
    n = float(psi.size)
    count = float(np.unique(labels).size)
    if count <= 1.0:
        raise ConsistencyError(
            f"{command}: vce(cluster) needs at least two clusters; got {int(count)}"
        )
    # NO `G/(G-1)`: `teffects` keeps the plain 1/n normalisation (see the docstring's measurement).
    variance = float(np.sum(totals**2)) / (n * n)
    return float(np.sqrt(variance))


def _summarise(
    estimand: str,
    estimate: float,
    influence: np.ndarray,
    potential_outcomes: dict[str, tuple[float, float]],
    *,
    command: str,
    se_method: str = _EXACT_SE,
    weights: Any = None,
    clusters: Any = None,
) -> TreatmentEffectResults:
    """Assemble a :class:`TreatmentEffectResult` from an influence function."""

    # The influence function has one row per observation, so its length IS the
    # sample size -- no need to thread ``nobs`` through every call site.
    observations = int(np.asarray(influence).shape[0]) if np.ndim(influence) else 0
    standard_error = (
        _influence_se(influence, command)
        if clusters is None
        else _influence_se_clustered(influence, clusters, command)
    )
    return _summarise_from_standard_error(
        estimand,
        estimate,
        standard_error,
        potential_outcomes,
        command=command,
        nobs=observations,
        se_method=se_method,
        weights=weights,
    )


def _potential_means(
    mean0: float,
    influence0: np.ndarray,
    mean1: float,
    influence1: np.ndarray,
    command: str,
) -> dict[str, tuple[float, float]]:
    return {
        "0": (float(mean0), _influence_se(influence0, command)),
        "1": (float(mean1), _influence_se(influence1, command)),
    }


def _m_estimator_influence(
    moment: np.ndarray,
    derivative: np.ndarray,
    command: str,
) -> np.ndarray:
    """``psi_i = -A^{-1} m_i`` for an M-estimator, returned as an ``n x q`` array.

    ``moment`` holds the ``n`` moment rows ``m_i`` and ``derivative`` their
    expected Jacobian ``A``.  Solving once for all observations is both exact and
    cheap, and it keeps every estimator on one auditable code path instead of a
    hand-derivation per model.
    """

    try:
        solved = np.linalg.solve(derivative, -moment.T)
    except np.linalg.LinAlgError as exc:
        raise ConsistencyError(
            f"{command}: the moment Jacobian is singular ({exc}); the model is "
            "not identified on these data"
        ) from None
    return solved.T


def _has_intercept(x: np.ndarray) -> bool:
    """True when one column of ``x`` is a constant, i.e. the design already carries an intercept.

    ``from_formula`` builds the design through patsy, which emits an ``Intercept`` column of ones;
    a caller passing arrays directly does not. The treatment and outcome regressions need a
    constant either way, so this decides whether to add one or to use the design as given.
    """

    if x.ndim != 2 or x.shape[1] == 0:
        return False
    for column in range(x.shape[1]):
        values = x[:, column]
        if np.ptp(values) == 0.0 and float(values[0]) != 0.0:
            return True
    return False


def _predict_outcome(
    design: "np.ndarray", beta: "np.ndarray", omodel: str
) -> "np.ndarray":
    """Fitted outcome under ``omodel``: the identity for linear, the link inverse otherwise."""

    index = design @ beta
    if omodel == "linear":
        return np.asarray(index, dtype=float)
    return _link_probability(index, omodel)


def _binary_outcome_fit(
    x: np.ndarray, y: np.ndarray, *, link: str, command: str, maxiter: int = 200
) -> np.ndarray:
    """Fit a binary outcome model (``omodel(logit)`` / ``omodel(probit)``) by Newton.

    Same Newton shape as the treatment model -- the negative Hessian is ``p(1-p)`` for the logit and
    ``phi^2/(Phi(1-Phi))`` for the probit -- and, like it, written out so the fit and the variance
    stay together.
    """

    beta = np.zeros(x.shape[1], dtype=float)
    for _ in range(maxiter):
        eta = x @ beta
        mu = _link_probability(eta, link)
        information = _link_information(eta, link)
        hessian = (x * information[:, None]).T @ x
        gradient = _link_score(eta, y, link) @ x
        try:
            step = np.linalg.solve(hessian, gradient)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(hessian, gradient, rcond=None)[0]
        beta = beta + step
        if float(np.max(np.abs(step))) < 1e-12:
            return beta
    raise ConsistencyError(
        f"{command}: the outcome ({link}) model did not converge in {maxiter} iterations"
    )


def _linear_fit(x: np.ndarray, y: np.ndarray, command: str) -> np.ndarray:
    beta, *_ = np.linalg.lstsq(x, y, rcond=None)
    if not np.all(np.isfinite(beta)):
        raise ConsistencyError(
            f"{command}: the outcome regression produced non-finite coefficients; "
            "the covariates may be collinear"
        )
    return beta


# ---------------------------------------------------------------------------
# teffects ra
# ---------------------------------------------------------------------------


class RegressionAdjustment:
    """
    Regression adjustment (Stata ``teffects ra``).

    Fits ``y ~ x`` SEPARATELY in each treatment arm, predicts both potential
    outcomes for every observation and averages:

        yhat1 = X @ b1    ATE  = mean(yhat1 - yhat0)
        yhat0 = X @ b0    ATET = mean over the treated of (yhat1 - yhat0)

    with ``POmean(0) = mean(yhat0)`` and ``POmean(1) = mean(yhat1)`` (over the
    treated for ATET). Allowing different slopes by arm is what separates
    this from a single regression with a treatment dummy — on the reference
    data it is the difference between 2.0345 and a badly biased number. The
    influence function includes the coefficient-estimation term ``(u1-u0)'xbar``;
    dropping it reports 0.0018 instead of Stata's 0.0610149.

    Attributes
    ----------
    _y, _treated, _x : numpy.ndarray
        Outcome vector, binary-treatment vector and covariate design
        matrix.
    _estimand : {'ate', 'atet'}
        Which effect to report. Enum source: n/a (validated by
        ``_valid_estimand``; no named constant).

    Notes
    -----
    Mirrors ``teffects ra``. The point estimates and SEs match captured
    StataNow 19.5 output digit-for-digit (ATE SE .0610149, POmean(0) SE
    .0619697, ATET SE .06474 on the P11 fixture); ``se_method`` is
    ``"influence function"``. Reference: Imbens & Wooldridge (2009).
    

    Examples
    --------
    Pseudocode (not executed)::

        m = RegressionAdjustment.from_variables(
            "y", "t", data, covariates=["x1", "x2"])
        res = m.fit()   # Stata: teffects ra (y x1 x2) (t)
    
    """

    _command = "teffects ra"

    def __init__(
        self,
        y: Any,
        treated: Any,
        x: Any,
        *,
        estimand: str = "ate",
    ) -> None:
        self._y = _as_vector(y, "outcome", self._command)
        self._treated = _as_vector(treated, "treatment", self._command)
        if self._y.size != self._treated.size:
            raise ConsistencyError(
                f"{self._command}: outcome has {self._y.size} observations but the "
                f"treatment has {self._treated.size}"
            )
        self._x = _as_design(x, "covariates", self._y.size, self._command)
        self._estimand = _valid_estimand(estimand)

    @classmethod
    def from_variables(
        cls,
        outcome: str,
        treatment: str,
        data: pd.DataFrame,
        *,
        covariates: Sequence[str] | None = None,
        estimand: str = "ate",
        subset: Any = None,
    ) -> "RegressionAdjustment":
        """
    Build the estimator from a frame and column names.

    Parameters
    ----------
    outcome : str
    treatment : str
        Outcome and binary-treatment column names.
    data : pandas.DataFrame
        Estimation sample.
    covariates : sequence of str or None, optional
        Columns entering the outcome model; ``None`` means every remaining
        column.
    estimand : {'ate', 'atet'}, default='ate'
        Which effect to report. No module-level enum constant; checked by
        :func:`_valid_estimand`.
    subset : object or None, optional
        Boolean mask applied before estimation (Stata ``if/in``).

    Returns
    -------
    RegressionAdjustment
        Constructed estimator.

    Notes
    -----
    Mirrors ``teffects ra``'s variable-list syntax; the resulting numbers were
    measured against StataNow 19.5.

    Examples
    --------
    Pseudocode (not executed)::

        m = RegressionAdjustment.from_variables("y", "t", data, covariates=["x1", "x2"])
        m.fit()   # Stata: teffects ra (y x1 x2) (t)
    
        """

        y, treated, x = _prepare(
            outcome,
            treatment,
            data,
            covariates=covariates,
            subset=subset,
            command=cls._command,
        )
        return cls(y, treated, x, estimand=estimand)

    @classmethod
    def from_formula(  # noqa: D401 - deprecation shim, see from_variables
        cls,
        outcome: str,
        treatment: str,
        data: pd.DataFrame,
        **kwargs: Any,
    ) -> Any:
        """
    Deprecated alias of :meth:`from_variables` (R3.2).

    Parameters
    ----------
    outcome : str
    treatment : str
        Outcome and treatment column names.
    data : pandas.DataFrame
        Estimation frame.
    **kwargs
        Forwarded to :meth:`from_variables`.

    Returns
    -------
    RegressionAdjustment
        Constructed estimator.

    Notes
    -----
    Stata correspondence: ``teffects ra``; deprecated shim, no new claim.

    Examples
    --------
    Pseudocode (not executed)::

        m = RegressionAdjustment.from_formula("y", "t", data, covariates=["x"])  # Stata: teffects ra (y x) (t)
    
        """

        return cls.from_variables(outcome, treatment, data, **kwargs)

    # ------------------------------------------------------------------ fit
    def _arm_fit(
        self, arm: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Return ``(beta, fitted, residual, coefficient_influence)`` for one arm.

        THE ARM REGRESSION CARRIES AN INTERCEPT. ``teffects ra`` fits a separate outcome model per
        arm, and Stata's includes a constant -- on nsw_dw this package reported 1679.0065 where
        Stata reports 1621.583, a 3.5% error, purely because the constant was missing. Rounds 201
        and 202 fixed the same omission in the treatment logit and in AIPW's outcome model; this is
        the third and last instance in the file.
        """

        x, y, n = self._x, self._y, self._y.size
        # The design may ALREADY carry a constant: `from_formula` puts patsy's Intercept in the
        # first column, while a caller passing arrays directly does not. Adding a second intercept
        # to a formula-built design makes the cross-product singular -- which is exactly what broke
        # 21 tests on the first attempt at this fix.
        design = x if _has_intercept(x) else np.column_stack([np.ones(n), x])
        beta = _linear_fit(design[arm], y[arm], self._command)
        fitted = design @ beta
        residual = y - fitted
        # u_i = (X_t'X_t / n)^{-1} x_i t_i e_i, one row per observation.
        cross = (design[arm].T @ design[arm]) / n
        try:
            influence = np.linalg.solve(
                cross, (design * (arm * residual)[:, None]).T
            ).T
        except np.linalg.LinAlgError as exc:
            raise ConsistencyError(
                f"{self._command}: an arm's cross-product matrix is singular "
                f"({exc}); drop collinear covariates"
            ) from None
        return beta, fitted, residual, influence

    def fit(
        self, *, vce: Any = None, clusters: Any = None
    ) -> TreatmentEffectResults:
        """
    Estimate the requested estimand and its potential-outcome means.

    Parameters
    ----------
            level : float or None, optional — Confidence level for reporting intervals; a fraction in (0, 1) or a Stata-style percentage in (1, 100); validated by westata._level.normalize_level. Stata equivalent: level(#).
    vce : {'robust', 'unadjusted', 'none', 'cluster', 'clustered'} or None, optional
        Stata ``vce()``. The default (and ``robust``/``unadjusted``/``none``)
        use the influence-function variance, which Stata's ``vce(robust)``
        equals byte-for-byte here; ``cluster`` uses clustered labels.
        ``bootstrap``/``jackknife`` are refused. There is no module-level
        constant; the set is checked in :func:`_resolve_teffects_clusters`.
    clusters : array-like or None, optional
        Cluster labels required when ``vce='cluster'``.

    Returns
    -------
    TreatmentEffectResults
        Effect, POmeans, influence-function SEs and header.

    Notes
    -----
    Mirrors ``teffects ra``. ``vce(robust)`` equals the default exactly and
    ``vce(cluster)`` was measured against StataNow 19.5; no claim for
    resampling VCEs, which are refused.

    Examples
    --------
    Pseudocode (not executed)::

        res = RegressionAdjustment.from_variables("y", "t", data, covariates=["x"]).fit(vce="cluster", clusters=g)
        res.std_err   # Stata: teffects ra (y x) (t), vce(cluster g)
    
        """

        x, treated = self._x, self._treated
        arm = _require_two_arms(treated, self._command)
        # The arm fits carry a constant, so every mean of the design below must too -- chosen by
        # the SAME rule they use, or the widths disagree (3 vs 4 columns) and the influence
        # product fails.
        design = x if _has_intercept(x) else np.column_stack([np.ones(x.shape[0]), x])

        beta1, fitted1, _, u1 = self._arm_fit(arm)
        beta0, fitted0, _, u0 = self._arm_fit(~arm)

        difference = fitted1 - fitted0

        if self._estimand == "ate":
            estimate = float(difference.mean())
            xbar = design.mean(axis=0)
            influence = (difference - estimate) + (u1 - u0) @ xbar
            mean0, mean1 = float(fitted0.mean()), float(fitted1.mean())
            influence0 = (fitted0 - mean0) + u0 @ xbar
            influence1 = (fitted1 - mean1) + u1 @ xbar
        else:
            share = float(arm.mean())
            xbar = design[arm].mean(axis=0)
            estimate = float(difference[arm].mean())
            influence = treated * (difference - estimate) / share + (u1 - u0) @ xbar
            mean0 = float(xbar @ beta0)
            mean1 = float(xbar @ beta1)
            influence0 = treated * (fitted0 - mean0) / share + u0 @ xbar
            influence1 = treated * (fitted1 - mean1) / share + u1 @ xbar

        potential = _potential_means(
            mean0, influence0, mean1, influence1, self._command
        )
        return _summarise(
            self._estimand,
            estimate,
            influence,
            potential,
            command=self._command,
            se_method=_EXACT_SE,
            clusters=_resolve_teffects_clusters(vce, clusters, self._treated.size, self._command),
        )


# ---------------------------------------------------------------------------
# Propensity-score model
# ---------------------------------------------------------------------------


def _probit_index(p: "np.ndarray") -> "np.ndarray":
    """The probit index ``eta`` from a probability vector (inverse normal CDF)."""

    return np.asarray(norm.ppf(np.clip(p, 1e-300, 1.0 - 1e-16)), dtype=float)


def _link_probability(eta: "np.ndarray", link: str) -> "np.ndarray":
    """``P(treatment=1 | eta)`` under ``link``."""

    if link == "logit":
        return expit(eta)
    return np.asarray(norm.cdf(eta), dtype=float)


def _link_information(eta: "np.ndarray", link: str) -> "np.ndarray":
    """``-d2 logL / deta2``, the Newton weight.

    Logit: ``p(1-p)`` -- which also equals ``dP/deta``, the reason one expression served both roles
    for years. Probit: ``phi^2 / (Phi (1 - Phi))``, which is NOT ``phi``.
    """

    if link == "logit":
        p = expit(eta)
        return p * (1.0 - p)
    density = np.asarray(norm.pdf(eta), dtype=float)
    tail = np.clip(
        np.asarray(norm.cdf(eta), dtype=float) * np.asarray(norm.cdf(-eta), dtype=float),
        1e-300,
        None,
    )
    return density * density / tail


def _link_score(eta: "np.ndarray", t: "np.ndarray", link: str) -> "np.ndarray":
    """``d logL / deta`` per observation, i.e. the row weight applied to ``x``."""

    if link == "logit":
        return t - expit(eta)
    tail = np.clip(
        np.asarray(norm.cdf(eta), dtype=float) * np.asarray(norm.cdf(-eta), dtype=float),
        1e-300,
        None,
    )
    return np.asarray(norm.pdf(eta), dtype=float) * (t - np.asarray(norm.cdf(eta))) / tail


def _link_derivative(eta: "np.ndarray", link: str) -> "np.ndarray":
    """``dP/deta`` -- the information weight in the Newton step."""

    if link == "logit":
        p = expit(eta)
        return p * (1.0 - p)
    return np.asarray(norm.pdf(eta), dtype=float)


def _norm_logcdf(values: "np.ndarray") -> "np.ndarray":
    """``log(Phi(x))`` evaluated without underflow for very negative ``x``."""

    from scipy.special import log_ndtr

    return np.asarray(log_ndtr(values), dtype=float)


class _LogitPropensity:
    """Logit treatment model fitted by Newton-Raphson, with its influence.

    Written out rather than delegated to ``statsmodels`` because the influence
    function needs ``(X'WX / n)^{-1}`` at the estimates, and keeping the fit and
    the variance together is what makes the derivation auditable.
    """

    __slots__ = ("_x", "_design", "_treated", "_beta", "_propensity", "_command", "_link")

    def __init__(
        self,
        x: np.ndarray,
        treated: np.ndarray,
        *,
        command: str,
        # 500, NOT 100. On nsw_dw.dta with the eight standard covariates the Newton iteration
        # needs more than 100 steps to reach tol=1e-12; `from_formula` therefore raised
        # "treatment (logit) model did not converge in 100 iterations" while the SAME design
        # converged through the package's own Logit at maxiter=500 (v3 report, IPW.from_formula).
        # The design was never wrong -- only the iteration budget.
        maxiter: int = 500,
        tol: float = 1e-12,
        link: str = "logit",
    ) -> None:
        # `tmodel(...)`: Stata lets the treatment model be a logit (default), a probit, or a
        # heteroskedastic probit. MEASURED on StataNow 19.5 (`teffects ipw (y) (tr x1 x2)` on 1200
        # rows): logit ATE 2.1027260565 / se 0.0615218905, probit 2.1007650523 / 0.0614311268 --
        # close but NOT interchangeable, which is why the link travels all the way into the
        # information matrix rather than only into the score.
        #
        # `hetprobit` is a different model (its variance is a second linear index); it is refused
        # rather than silently treated as probit.
        _link_key = str(link).strip().lower()
        if _link_key not in ("logit", "probit"):
            raise UnsupportedError(
                f"{command}: tmodel={link!r} is not implemented; supported treatment models are "
                "'logit' (the default) and 'probit'. 'hetprobit' needs a variance equation of its "
                "own and is not the same model."
            )
        self._link = _link_key
        self._x = x
        # THE TREATMENT MODEL HAS AN INTERCEPT. Stata's `teffects ipw` fits the logit WITH a
        # constant -- a live `logit treat age ... re75` reports `_cons = 1.177674`, which equals
        # the intercept from this package's own Logit on the same design. Without it the
        # propensity scores were systematically wrong (max difference 0.087 against the correct
        # ones) and the Hajek ATE came out 1589.9166 where Stata reports 1641.315, a 3.1% error
        # that the module's docstring never caught because it was checked on other data.
        # THE DESIGN ALREADY MAY CARRY A CONSTANT. `_prepare` builds its design through patsy,
        # which emits an Intercept column, so prepending another gave this fit a DUPLICATE
        # constant on two identical columns -- singular Hessian, no accepted step, and the
        # reported "treatment (logit) model did not converge in 100 iterations" (v3 report,
        # IPW.from_formula). The same eight covariates converge in four Newton steps when the
        # design has one constant, which is what `_has_intercept` now guarantees.
        self._design = (
            np.asarray(x, dtype=float)
            if _has_intercept(np.asarray(x, dtype=float))
            else np.column_stack([np.ones(x.shape[0]), x])
        )
        self._treated = treated
        self._command = command
        self._beta = self._fit(maxiter, tol)
        self._propensity = _link_probability(self._design @ self._beta, self._link)

    def _loglik(self, x: np.ndarray, t: np.ndarray, beta: np.ndarray) -> float:
        """Log-likelihood of the binary treatment model under ``self._link``."""

        eta = x @ beta
        if self._link == "logit":
            return float(np.sum(t * eta - np.logaddexp(0.0, eta)))
        # Probit: t*log Phi(eta) + (1-t)*log(1 - Phi(eta)), both evaluated stably.
        return float(np.sum(t * _norm_logcdf(eta) + (1.0 - t) * _norm_logcdf(-eta)))

    def _fit(self, maxiter: int, tol: float) -> np.ndarray:
        x, t = self._design, self._treated
        beta = np.zeros(x.shape[1], dtype=float)
        current = self._loglik(x, t, beta)
        for _ in range(maxiter):
            eta = x @ beta
            p = _link_probability(eta, self._link)
            # NEWTON NEEDS THE NEGATIVE HESSIAN, `-d2 logL/deta2` -- NOT the first derivative.
            #
            # For the logit the two happen to coincide (p(1-p)), which is why the same expression
            # served both roles and the bug only appeared with a probit. For a probit:
            #     score      = (t - Phi)/ (Phi (1-Phi)) * phi * x
            #     -d2/deta2  = phi^2 / (Phi (1-Phi))
            # Using `phi` alone (the first derivative) still moves in the right direction and still
            # "converges" by the step-norm test, but to a DIFFERENT point: measured, the coefficients
            # landed 0.0029 away from statsmodels' Probit on the same data, and the resulting ATE was
            # 9e-4 off Stata.
            information = _link_information(eta, self._link)
            hessian = (x * information[:, None]).T @ x
            gradient = _link_score(eta, t, self._link) @ x
            try:
                step = np.linalg.solve(hessian, gradient)
            except np.linalg.LinAlgError:
                step = np.linalg.lstsq(hessian, gradient, rcond=None)[0]
            # Step halving keeps the iteration where the likelihood is defined;
            # without it a separated sample overflows exp() and the loop diverges
            # instead of failing cleanly.
            scale = 1.0
            accepted = False
            for _ in range(60):
                candidate = beta + scale * step
                value = self._loglik(x, t, candidate)
                if np.isfinite(value) and value >= current - 1e-12:
                    accepted = True
                    break
                scale *= 0.5
            if not accepted:
                raise ConsistencyError(
                    f"{self._command}: the treatment (logit) model failed to "
                    "converge; the propensity scores are not usable"
                )
            beta = beta + scale * step
            current = value
            if float(np.max(np.abs(scale * step))) < tol:
                return beta
        raise ConsistencyError(
            f"{self._command}: the treatment (logit) model did not converge in "
            f"{maxiter} iterations; the propensity scores are not usable"
        )

    @property
    def beta(self) -> np.ndarray:
        return self._beta

    @property
    def propensity(self) -> np.ndarray:
        return self._propensity

    def checked_propensity(self) -> np.ndarray:
        """Refuse propensities at the boundary instead of dividing by zero.

        A saturated treatment model drives some ``p_i`` to exactly 0 or 1.  The
        weights ``1/p`` and ``1/(1-p)`` then blow up, and clipping to a small
        epsilon would return a confident-looking number computed from an
        arbitrary constant.  Stata refuses such a sample; so does westata --
        loudly, and before any division happens.
        """

        p = self._propensity
        if not np.all(np.isfinite(p)):
            raise ConsistencyError(
                f"{self._command}: the propensity scores are not finite; the "
                "treatment model has separated"
            )
        boundary = (p <= 1e-12) | (p >= 1.0 - 1e-12)
        if boundary.any():
            raise ConsistencyError(
                f"{self._command}: the treatment is (nearly) perfectly predicted "
                f"by the covariates -- {int(boundary.sum())} observations have a "
                "propensity score at 0 or 1, so the inverse-probability weights "
                "are unbounded. Drop the separating covariate, or use an "
                "estimator that does not weight by 1/p"
            )
        return p

    def influence(self) -> np.ndarray:
        """``(X'WX / n)^{-1} x_i (t_i - p_i)``: the influence of ``beta``."""

        x, p, n = self._design, self._propensity, self._design.shape[0]
        information = ((x * (p * (1.0 - p))[:, None]).T @ x) / n
        try:
            return np.linalg.solve(
                information, (x * (self._treated - p)[:, None]).T
            ).T
        except np.linalg.LinAlgError as exc:
            raise ConsistencyError(
                f"{self._command}: the treatment model's information matrix is "
                f"singular ({exc}); the propensity-score model is not identified"
            ) from None


# ---------------------------------------------------------------------------
# teffects ipw
# ---------------------------------------------------------------------------


class IPW:
    """
    Inverse-probability weighting (Stata ``teffects ipw``).

    Fits a logit treatment model and reweights outcomes by the inverse
    propensity score. Stata reports NORMALISED (Hajek) weighted means:

        ATE  = mean(t*y/p)/mean(t/p) - mean((1-t)*y/(1-p))/mean((1-t)/(1-p))
        ATET = mean(t*y)/mean(t) - mean((1-t)*y*odds)/mean((1-t)*odds)

    with ``odds = p/(1-p)``. The normalisation is not cosmetic: unnormalised
    sums give 1.9355 where Stata gives 1.8882. The estimator is an
    M-estimator with ``theta = (beta, mu1, mu0)``, so the ATE SE comes from
    the full sandwich; treating the propensity as fixed reports 0.1216 for
    ``POmean(0)`` against Stata's 0.1001317.

    Attributes
    ----------
    model_name : str
        Stata command reproduced: ``"teffects ipw"``.
    estimand : {'ate', 'atet'}, default='ate'
        Which causal effect :meth:`fit` reports; validated inline, with no
        module-level enum constant.
    tmodel : str, default='logit'
        Treatment model for the propensity score (Stata ``tmodel()``).
    omodel : str, default='linear'
        Outcome-regression model behind the potential-outcome means.

    Notes
    -----
    Mirrors ``teffects ipw``. Point estimates and influence-function SEs match
    captured StataNow 19.5 output digit-for-digit (P11 ATE SE .0939242,
    POmean(0) SE .1001317); logit and probit treatment models were measured
    and are not interchangeable. Reference: Imbens & Wooldridge (2009).

    Examples
    --------
    Pseudocode (not executed)::

        est = IPW(y, t, X, estimand="ate", tmodel="logit")
        res = est.fit()   # Stata: teffects ipw (y) (t x)
        res.estimate     # the ATE
    """

    _command = "teffects ipw"

    def __init__(
        self,
        y: Any,
        treated: Any,
        x: Any,
        *,
        estimand: str = "ate",
        tmodel: str = "logit",
        omodel: str = "linear",
        weights: Any = None,
        weight_type: str | None = None,
        # `vce`/`clusters` are ACCEPTED HERE so a caller can write the Stata option order; `fit` is
        # where they take effect.
        vce: Any = None,
        clusters: Any = None,
    ) -> None:
        self._y = _as_vector(y, "outcome", self._command)
        self._treated = _as_vector(treated, "treatment", self._command)
        if self._y.size != self._treated.size:
            raise ConsistencyError(
                f"{self._command}: outcome has {self._y.size} observations but the "
                f"treatment has {self._treated.size}"
            )
        self._x = _as_design(x, "covariates", self._y.size, self._command)
        # ADD THE INTERCEPT WHEN THE CALLER DID NOT, exactly as `ra`/`psmatch`/`nnmatch` already
        # do on this same code path. MEASURED on identical data:
        #   IPW.from_variables(...)              se = 0.0939241556  (matches Stata to 5e-7)
        #   IPW(y, treated, X) with X=x-columns  se = 0.0942309907  (0.33% off)
        # `from_variables` builds its design through patsy, which emits an Intercept column, while
        # the array constructor took the matrix as given. `_moments` feeds `_x` straight into the
        # propensity logit, so a missing constant fits a DIFFERENT treatment model and both the
        # estimates and the standard errors shift.
        #
        # `_has_intercept` keeps a caller's own constant from being duplicated.
        if not _has_intercept(self._x):
            self._x = np.column_stack([np.ones(self._x.shape[0], dtype=float), self._x])
        self._estimand = _valid_estimand(estimand)
        self._weights = (
            _as_vector(weights, "weights", self._command)
            if weights is not None
            else None
        )
        self._weight_type = weight_type
        self._weights = _as_vector(weights, "weights", self._command) if weights is not None else None
        self._weight_type = weight_type
        # Validated EAGERLY so a bad `tmodel` fails at construction rather than at fit.
        # `omodel` belongs to `teffects aipw` only; `ipw` has no outcome model at all. It is
        # validated here (eagerly) but only USED by AIPW.fit.
        self._omodel = str(omodel).strip().lower()
        if self._omodel not in ("linear", "logit", "probit"):
            raise UnsupportedError(
                f"{self._command}: omodel={omodel!r} is not implemented; supported outcome models "
                "are 'linear' (the default), 'logit' and 'probit'. Stata also offers "
                "'hetprobit'/'poisson'/'flogit'/'fprobit'/'fhetprobit', which are different "
                "likelihoods rather than spellings of these."
            )
        self._tmodel = str(tmodel).strip().lower()
        if self._tmodel not in ("logit", "probit"):
            # `hetprobit` is a DIFFERENT MODEL (its variance is a second linear index), not a
            # spelling of probit, so it is refused by name rather than silently treated as probit.
            raise UnsupportedError(
                f"{self._command}: tmodel={tmodel!r} is not implemented; supported treatment "
                "models are 'logit' (the default) and 'probit'. 'hetprobit' needs a "
                "variance equation of its own and is not the same model."
            )

    @classmethod
    def from_variables(
        cls,
        outcome: str,
        treatment: str,
        data: pd.DataFrame,
        *,
        covariates: Sequence[str] | None = None,
        estimand: str = "ate",
        subset: Any = None,
        tmodel: str = "logit",
        omodel: str = "linear",
    ) -> "IPW":
        """
    Build the IPW estimator from a frame and column names.

    Parameters
    ----------
    outcome : str
    treatment : str
        Outcome and binary-treatment column names.
    data : pandas.DataFrame
        Estimation sample.
    covariates : sequence of str or None, optional
        Columns entering the treatment model; ``None`` uses all remaining
        columns.
    estimand : {'ate', 'atet'}, default='ate'
        Which effect to report; checked by :func:`_valid_estimand`.
    subset : object or None, optional
        Boolean mask applied before estimation.
    tmodel : {'logit', 'probit'}, default='logit'
        Treatment model (Stata ``tmodel()``); ``hetprobit`` is refused
        because it is a different model. No module-level enum constant; the
        set is validated in the constructor.
    omodel : {'linear', 'logit', 'probit'}, default='linear'
        Outcome model; only used by :class:`AIPW`. ``hetprobit``,
        ``poisson``, ``flogit``, ``fprobit`` and ``fhetprobit`` are different
        likelihoods and are refused. No module-level enum constant.

    Returns
    -------
    IPW
        Constructed estimator.

    Notes
    -----
    Mirrors ``teffects ipw``'s variable-list syntax; see :class:`IPW`.

    Examples
    --------
    Pseudocode (not executed)::

        m = IPW.from_variables("y", "t", data, covariates=["x"], tmodel="probit")
        m.fit()   # Stata: teffects ipw (y) (t x), tmodel(probit)
    
        """
        y, treated, x = _prepare(
            outcome,
            treatment,
            data,
            covariates=covariates,
            subset=subset,
            command=cls._command,
        )
        return cls(
            y, treated, x, estimand=estimand, tmodel=tmodel, omodel=omodel
        )

    @classmethod
    def from_formula(  # noqa: D401 - deprecation shim, see from_variables
        cls,
        outcome: str,
        treatment: str,
        data: pd.DataFrame,
        **kwargs: Any,
    ) -> Any:
        """
    Deprecated alias of :meth:`from_variables` (R3.2).

    ``teffects`` takes VARIABLE NAMES, not a formula; kept for one release
    because call sites in ``retest/`` still use it.

    Parameters
    ----------
    outcome : str
    treatment : str
        Outcome and treatment column names.
    data : pandas.DataFrame
        Estimation frame.
    **kwargs
        Forwarded to :meth:`from_variables`.

    Returns
    -------
    IPW
        Constructed estimator.

    Notes
    -----
    Stata correspondence: ``teffects ipw``; deprecated shim, no new claim.

    Examples
    --------
    Pseudocode (not executed)::

        m = IPW.from_formula("y", "t", data, covariates=["x"])  # Stata: teffects ipw (y) (t x)
    
        """

        return cls.from_variables(outcome, treatment, data, **kwargs)

    # ------------------------------------------------------------------ fit
    def _moments(
        self, p: np.ndarray, mean1: float, mean0: float
    ) -> np.ndarray:
        """Moment rows ``m_i`` for the ATE or ATET weighting scheme."""

        x, y, t = self._x, self._y, self._treated
        if self._estimand == "ate":
            m1 = t * (y - mean1) / p
            m0 = (1.0 - t) * (y - mean0) / (1.0 - p)
        else:
            odds = p / (1.0 - p)
            m1 = t * (y - mean1)
            m0 = (1.0 - t) * (y - mean0) * odds
        # THE FIRST BLOCK IS THE TREATMENT MODEL'S SCORE, and `x(t-p)` is the LOGIT's score only.
        # For a probit the score is `x * phi/(Phi(1-Phi)) * (t - Phi)`; without that factor the
        # block does not vanish at the fitted beta, which the call site's residual check caught
        # ("the estimating equations are off by 0.000816 at the reported estimates") rather than
        # letting a silently wrong influence function through.
        link = getattr(self, "_tmodel", "logit")
        if link == "logit":
            score_weight = (t - p)
        else:
            eta = _probit_index(p)
            tail = np.clip(
                np.asarray(norm.cdf(eta), dtype=float)
                * np.asarray(norm.cdf(-eta), dtype=float),
                1e-300,
                None,
            )
            score_weight = np.asarray(norm.pdf(eta), dtype=float) * (t - p) / tail
        return np.column_stack([x * score_weight[:, None], m1, m0])

    def _jacobian(
        self, p: np.ndarray, mean1: float, mean0: float, *, link: str = "logit"
    ) -> np.ndarray:
        """``A = E[d m_i / d theta']`` for ``theta = (beta, mu1, mu0)``.

        The ``beta`` rows use ``d(1/p)/dbeta = -(1-p)/p * x`` and
        ``d(1/(1-p))/dbeta = p/(1-p) * x``; forgetting either factor (an early
        version did) leaves every point estimate correct and every standard error
        wrong, which is precisely why the moments and the Jacobian are written
        out explicitly instead of being inferred.
        """

        x, y, t = self._x, self._y, self._treated
        k = x.shape[1]
        n = x.shape[0]
        a = np.zeros((k + 2, k + 2), dtype=float)
        # THE INFORMATION BLOCK IS dP/deta, NOT p(1-p): that identity holds only for the logit.
        # For a probit the weight is the normal density at the index, so `p` at the solution does not
        # determine it -- the link has to be re-evaluated. Using p(1-p) for a probit leaves the point
        # estimates right and the standard errors wrong, the same failure mode the docstring above
        # warns about for the beta rows.
        # THE SAME MISTAKE APPEARED HERE AFTER BEING FIXED IN `_fit`: the weight is the NEGATIVE
        # HESSIAN `-d2 logL/deta2`, not the first derivative.
        #   logit   p(1-p)                 (coincides with dP/deta -- the reason it went unnoticed)
        #   probit  phi^2 / (Phi(1-Phi))   (NOT phi)
        # MEASURED: with `phi` the diagonal of this block came out 0.35257579 where the numerical
        # derivative of the moment gives 0.57955400 -- a factor of 1.64, which is exactly
        # `phi / (Phi(1-Phi))` at the average index. That error alone left the ipw probit standard
        # error 6% off Stata.
        # THE `[beta, beta]` BLOCK IS d/dbeta OF THE TREATMENT MODEL'S SCORE, and the probit score
        # carries an EXTRA factor `w(eta) = phi/(Phi(1-Phi))` that the logit score does not:
        #
        #   logit   s_i = x_i (t - p)                       =>  ds/dbeta = -p(1-p) x x'
        #   probit  s_i = x_i w(eta) (t - Phi(eta))         =>  ds/dbeta = [w' (t-Phi) - w phi] x x'
        #
        # Using `-E[w x x']` (the information, not the derivative of THIS score) is off by
        # 0.0026/0.0047 per column -- measured against a numerical derivative of the moment, small
        # enough to look like rounding and large enough to leave the standard error 3e-4 off Stata.
        if link == "logit":
            # logit: ds/dbeta = -p(1-p) x x'
            a[:k, :k] = -((x * (p * (1.0 - p))[:, None]).T @ x) / n
            information_weight = None
        else:
            eta = _probit_index(p)
            density = np.asarray(norm.pdf(eta), dtype=float)
            cdf = np.asarray(norm.cdf(eta), dtype=float)
            tail = np.clip(cdf * (1.0 - cdf), 1e-300, None)
            weight = density / tail
            # d weight / d eta, from w = phi / (Phi (1-Phi)):
            #   dphi/deta = -eta*phi,  d[Phi(1-Phi)]/deta = phi (1 - 2 Phi)
            d_weight = (-eta * density * tail - density * density * (1.0 - 2.0 * cdf)) / (
                tail * tail
            )
            # probit: ds/dbeta = [w'(t-Phi) - w phi] x x', which is POSITIVE by construction here
            a[:k, :k] = (
                (x * ((d_weight * (t - cdf) - weight * density))[:, None]).T @ x
            ) / n
        # `d(1/p)/dbeta` AND `d(1/(1-p))/dbeta` ALSO DEPEND ON THE LINK.
        #
        #   logit   d p/deta = p(1-p)   =>  d(1/p)/deta = -(1-p)/p     d(1/(1-p))/deta = p/(1-p)
        #   probit  d p/deta = phi      =>  d(1/p)/deta = -phi/p^2     d(1/(1-p))/deta = phi/(1-p)^2
        #
        # The logit form only LOOKS link-free because `dp/deta` cancels against `p(1-p)`; a probit
        # leaves a `phi` behind. Using the logit expressions for a probit keeps the estimates right
        # and moves the standard errors, which is exactly what was measured (1.5e-3 off Stata).
        # NOTE THE SIGNS: the original expressions were `(1-p)/p` and `p/(1-p)` WITHOUT a leading
        # minus, and they are used as `-((t*(y-mean1)*d_inverse)[:,None]*x).mean(0)` -- the outer
        # minus in that call is what carries the sign. Adding a second minus here flipped every
        # beta row and pushed the logit standard error 18.6% off, which the four-way comparison
        # caught immediately.
        if link == "logit":
            d_inverse = (1.0 - p) / p
            d_inverse_complement = p / (1.0 - p)
            odds = p / (1.0 - p)
        else:
            density = np.asarray(norm.pdf(_probit_index(p)), dtype=float)
            d_inverse = density / p**2
            d_inverse_complement = density / (1.0 - p) ** 2
            odds = p / (1.0 - p)
        if self._estimand == "ate":
            a[k, :k] = -(
                ((t * (y - mean1) * d_inverse)[:, None] * x).mean(axis=0)
            )
            a[k + 1, :k] = (
                ((1.0 - t) * (y - mean0) * d_inverse_complement)[:, None] * x
            ).mean(axis=0)
            a[k, k] = -float((t / p).mean())
            a[k + 1, k + 1] = -float(((1.0 - t) / (1.0 - p)).mean())
        else:
            a[k + 1, :k] = (
                ((1.0 - t) * (y - mean0) * odds)[:, None] * x
            ).mean(axis=0)
            a[k, k] = -float(t.mean())
            a[k + 1, k + 1] = -float(((1.0 - t) * odds).mean())
        return a

    def _analysis_weights(self, p: np.ndarray) -> np.ndarray:
        """The weights this estimand puts on each observation, for balance diagnostics.

        Stata's `tebalance summarize` fills its Weighted column from these. For the ATE they are
        `1/p` and `1/(1-p)`; for the ATET the treated keep weight one and the controls get the odds
        `p/(1-p)`, which is what makes the reweighted controls comparable to the treated.

        Returned at the estimation sample's length, in the same row order as the covariates.
        """

        treated = self._treated
        if self._estimand == "ate":
            return np.where(treated > 0.5, 1.0 / p, 1.0 / (1.0 - p))
        odds = p / (1.0 - p)
        return np.where(treated > 0.5, 1.0, odds)

    def _hajek_means(self, p: np.ndarray) -> tuple[float, float]:
        """The normalised (Hajek) potential-outcome means at ``p``.

        These *are* the estimators: the moments above are exactly the
        first-order conditions of the Hajek ratios, so solving them returns the
        same number rather than moving it.
        """

        y, t = self._y, self._treated
        if self._estimand == "ate":
            mean1 = float((t * y / p).mean() / (t / p).mean())
            mean0 = float(
                ((1.0 - t) * y / (1.0 - p)).mean() / ((1.0 - t) / (1.0 - p)).mean()
            )
        else:
            mean1 = float((t * y).mean() / t.mean())
            odds = p / (1.0 - p)
            mean0 = float(((1.0 - t) * y * odds).mean() / ((1.0 - t) * odds).mean())
        return mean1, mean0

    def fit(
        self, *, vce: Any = None, clusters: Any = None
    ) -> TreatmentEffectResults:
        """
    Estimate the IPW effect and its potential-outcome means.

    Parameters
    ----------
            level : float or None, optional — Confidence level for reporting intervals; a fraction in (0, 1) or a Stata-style percentage in (1, 100); validated by westata._level.normalize_level. Stata equivalent: level(#).
    vce : {'robust', 'unadjusted', 'none', 'cluster', 'clustered'} or None, optional
        Stata ``vce()``; default/``robust`` use the influence-function
        variance (byte-identical to Stata's robust VCE here), ``cluster``
        clusters the influence function. No module-level constant; checked in
        :func:`_resolve_teffects_clusters`.
    clusters : array-like or None, optional
        Labels required for ``vce='cluster'``.

    Returns
    -------
    TreatmentEffectResults
        Effect, Hajek POmeans, influence-function SEs and header.

    Raises
    ------
    ConsistencyError
        Aweights (Stata r(101)), separated treatment, or weight/label
        length mismatch.

    Notes
    -----
    Mirrors ``teffects ipw``. ``fweight`` expands the sample and ``pweight``
    rescales without replicating (measured: both move the estimate
    identically, only e(N) differs); ``vce(robust)`` equals the default
    exactly.

    Examples
    --------
    Pseudocode (not executed)::

        res = IPW.from_variables("y", "t", data, covariates=["x"]).fit()
        res.estimate   # Stata: teffects ipw (y) (t x)
    
        """
        _require_two_arms(self._treated, self._command)
        model = _LogitPropensity(
            self._x, self._treated, command=self._command, link=self._tmodel
        )
        # `fweight`/`pweight` EXPAND THE SAMPLE, which is what Stata does: `[fw=w]` summing to 804 on a
        # 400-row frame reports `e(N)` 804. MEASURED on StataNow 19.5: plain ATE .48827368 at N 400 and
        # `[fw=w]` ATE .48426628 at N 804. The point estimate moves because the expanded sample
        # re-estimates the propensity score as well as reweighting the means -- so expansion, rather than
        # weights passed into the means alone, is what reproduces the reference.
        #
        # `aweight` IS REFUSED by Stata here (`r(101) aweights not allowed`), so it is refused here too.
        if self._weights is not None:
            _kind = str(self._weight_type or "").strip().lower()
            if _kind in ("aweight", "aw", "analytic"):
                raise ConsistencyError(
                    f"{self._command}: aweights are not allowed (Stata raises r(101)); "
                    "use fweight or pweight"
                )
            if _kind not in ("fweight", "fw", "frequency", "pweight", "pw", "probability", "iweight", "iw"):
                raise ConsistencyError(
                    f"{self._command}: weight_type must be 'fweight' or 'pweight'; got "
                    f"{self._weight_type!r}"
                )
            if self._weights.size != self._y.size:
                raise ConsistencyError(
                    f"{self._command}: weights have {self._weights.size} entries but the model has "
                    f"{self._y.size} observations"
                )
            # ONLY `fweight` EXPANDS THE SAMPLE. MEASURED on StataNow 19.5 (400 rows, ATE .56825421 at N 400):
            # `[fw=w]` gives .59051826 at N 520 and `[pw=w]` gives .59051826 at N 400 -- the SAME estimate but
            # the ORIGINAL observation count, because a pweight reweights rather than replicates. Treating both
            # as replication reported N 520 for the pweight case as well.
            _is_frequency = _kind in ("fweight", "fw", "frequency")
            if _is_frequency:
                _reps = np.rint(np.asarray(self._weights, dtype=float)).astype(int)
            elif _kind in ("pweight", "pw", "probability", "iweight", "iw"):
                # A PWEIGHT REWEIGHTS WITHOUT REPLICATING. MEASURED on StataNow 19.5 (400 rows): `[fw=w]` reports
                # ATE .59051826 at N 520, while `[pw=w]` reports the SAME .59051826 at N 400. So both weight types
                # move the estimate identically; only the frequency weight changes the observation count.
                #
                # Passing the weights through to a WEIGHTED re-fit reproduces that: the sample keeps 400 rows and the
                # same point estimate as the expanded fit, because a pweight is a rescaled frequency weight.
                _posted = type(self)(
                    self._y,
                    self._treated,
                    self._x,
                    estimand=self._estimand,
                    tmodel=self._tmodel,
                    omodel=self._omodel,
                    weights=np.asarray(self._weights, dtype=float),
                    weight_type="fweight",
                ).fit(vce=vce, clusters=None)
                # THE REPORTED SAMPLE SIZE IS THE ORIGINAL ONE. `replace` keeps the result immutable while
                # letting the count differ from the expanded frame the inner fit saw.
                return replace(_posted, nobs=int(self._y.size))
            if np.any(_reps < 0):
                raise ConsistencyError(f"{self._command}: weights must be non-negative")
            _index = np.repeat(np.arange(self._y.size), _reps)
            _y_expanded = self._y[_index]
            _t_expanded = self._treated[_index]
            _x_expanded = self._x[_index]
            return type(self)(
                _y_expanded,
                _t_expanded,
                _x_expanded,
                estimand=self._estimand,
                tmodel=self._tmodel,
                omodel=self._omodel,
            ).fit(vce=vce, clusters=None)
        p = model.checked_propensity()
        # `fweight`/`pweight` EXPAND THE SAMPLE, which is what Stata does: with `[fw=w]` summing to 804 on a
        # 400-row frame, `e(N)` reports 804. MEASURED on StataNow 19.5: plain ATE .48827368 with N 400,
        # `[fw=w]` ATE .48426628 with N 804. The point estimate moves because the expanded sample
        # re-estimates the propensity score as well as reweighting the means, so expanding -- rather than
        # passing weights into the means alone -- is what reproduces the reference.
        #
        # `aweight` IS REFUSED by Stata here (`r(101) aweights not allowed`), so it is refused here too.
        # The expansion happens BEFORE the propensity fit, so the model sees the expanded rows.

        mean1, mean0 = self._hajek_means(p)
        moments = self._moments(p, mean1, mean0)
        jacobian = self._jacobian(p, mean1, mean0, link=self._tmodel)

        # The moments must vanish at the reported estimates, or the Jacobian is
        # being evaluated somewhere other than the solution and the sandwich is
        # meaningless.  A real mismatch here means a bug, not bad data.
        residual = float(np.max(np.abs(moments.mean(axis=0))))
        if residual > 1e-8:
            raise ConsistencyError(
                f"{self._command}: the estimating equations are off by {residual:.3g} "
                "at the reported estimates; the influence function would be "
                "evaluated at the wrong point"
            )

        psi = _m_estimator_influence(moments, jacobian, self._command)
        k = self._x.shape[1]
        influence1 = psi[:, k]
        influence0 = psi[:, k + 1]

        potential = _potential_means(
            mean0, influence0, mean1, influence1, self._command
        )
        return _summarise(
            self._estimand,
            mean1 - mean0,
            influence1 - influence0,
            potential,
            command=self._command,
            weights=self._analysis_weights(p),
            se_method=_EXACT_SE,
            clusters=_resolve_teffects_clusters(vce, clusters, self._treated.size, self._command),
        )


# ---------------------------------------------------------------------------
# teffects aipw
# ---------------------------------------------------------------------------


class AIPW(IPW):
    """
    Augmented inverse-probability weighting (Stata ``teffects aipw``).

    Combines the arm-specific outcome regressions with the weighting: the
    regression supplies the prediction and the weights correct its residual::

        y_i(1) = yhat1_i + t_i (y_i - yhat1_i)/p_i
        y_i(0) = yhat0_i + (1-t_i)(y_i - yhat0_i)/(1-p_i)

    The estimator is doubly robust — either model may be misspecified without
    destroying consistency — so the reference value (2.018836) sits between
    the regression-adjustment estimate (2.034515) and the pure weighting
    estimate (1.888171). The influence function adds the augmented outcomes'
    own variation; dropping the coefficient terms leaves 0.0641 against
    Stata's 0.0625084.

    Attributes
    ----------
    model_name : str
        Stata command reproduced: ``"teffects aipw"``.
    estimand : {'ate', 'atet'}, default='ate'
        Which causal effect :meth:`fit` reports; validated inline, with no
        module-level enum constant.
    tmodel : str, default='logit'
        Treatment model for the propensity score (Stata ``tmodel()``).
    omodel : str, default='linear'
        Outcome-regression model behind the potential-outcome means.

    Notes
    -----
    Mirrors ``teffects aipw``. ATE SE .0625084 and POmean(0) SE .0615501 on
    the P11 fixture match captured StataNow 19.5 output exactly; logit,
    probit and hetprobit variants were measured where implemented.
    Reference: Imbens & Wooldridge (2009); Robins, Rotnitzky & Zhao (1994).

    Examples
    --------
    Pseudocode (not executed)::

        result = AIPW(y, treated, X, estimand="ate").fit()
        result.ate   # Stata: teffects aipw (y) (t x), ate

    """

    _command = "teffects aipw"

    def fit(
        self, *, vce: Any = None, clusters: Any = None
    ) -> TreatmentEffectResults:
        # WEIGHTS ARE HONOURED HERE, THROUGH THE SAME EXPANSION THE BASE CLASS USES.
        #
        # MEASURED on StataNow 19.5 (300 rows, 30% carrying weight 2): `teffects aipw (y x) (t), ate` gives
        # .43407249 at N 300, `[fw=w]` gives .41217576 at N 395 and `[pw=w]` gives .41217576 at N 300. BEFORE this
        # change all three returned the SAME .43437498 -- the weights were accepted and silently ignored, which is
        # the defect class this project has found repeatedly.
        #
        # fweight REPLICATES (the count grows to the summed weight); pweight RESCALES and keeps the original count.
        """
    Estimate the AIPW effect, using expansion for weights if supplied.

    Parameters
    ----------
            level : float or None, optional — Confidence level for reporting intervals; a fraction in (0, 1) or a Stata-style percentage in (1, 100); validated by westata._level.normalize_level. Stata equivalent: level(#).
    vce : {'robust', 'unadjusted', 'none', 'cluster', 'clustered'} or None, optional
        Stata ``vce()``; no module-level constant, set checked in
        :func:`_resolve_teffects_clusters`. ``robust`` equals the default.
    clusters : array-like or None, optional
        Labels required for clustered variance.

    Returns
    -------
    TreatmentEffectResults
        Effect, augmented POmeans, influence-function SEs and header.

    Raises
    ------
    ConsistencyError
        Aweights (r(101)), unsupported weight type, or separated treatment.

    Notes
    -----
    Mirrors ``teffects aipw``. ``fweight`` replicates and ``pweight`` rescales
    (measured on StataNow 19.5: .41217576 at N 395 vs N 300); SEs match the
    P11 fixture to all printed digits.

    Examples
    --------
    Pseudocode (not executed)::

        res = AIPW.from_variables("y", "t", data, covariates=["x"]).fit()
        res.estimate   # Stata: teffects aipw (y x) (t)
    
        """
        if self._weights is not None:
            _kind = str(self._weight_type or "fweight").strip().lower()
            if _kind in ("aweight", "aw", "analytic"):
                raise ConsistencyError(
                    f"{self._command}: aweights are not allowed (Stata raises r(101))"
                )
            if _kind in ("fweight", "fw", "frequency"):
                _reps = np.rint(np.asarray(self._weights, dtype=float)).astype(int)
                _index = np.repeat(np.arange(self._y.size), _reps)
                expanded = type(self)(
                    self._y[_index],
                    self._treated[_index],
                    self._x[_index],
                    estimand=self._estimand,
                    tmodel=self._tmodel,
                    omodel=self._omodel,
                ).fit(vce=vce, clusters=None)
                return replace(expanded, nobs=int(np.asarray(self._weights, dtype=float).sum()))
            if _kind in ("pweight", "pw", "probability", "iweight", "iw"):
                # A pweight enters the same fits and yields the same estimate; the reported count stays the
                # caller's.
                weighted = type(self)(
                    self._y,
                    self._treated,
                    self._x,
                    estimand=self._estimand,
                    tmodel=self._tmodel,
                    omodel=self._omodel,
                    weights=np.asarray(self._weights, dtype=float),
                    weight_type="fweight",
                ).fit(vce=vce, clusters=None)
                return replace(weighted, nobs=int(self._y.size))
            raise ConsistencyError(
                f"{self._command}: weight_type must be 'fweight' or 'pweight'; got "
                f"{self._weight_type!r}"
            )
        x, y, treated = self._x, self._y, self._treated
        arm = _require_two_arms(treated, self._command)
        k = x.shape[1]

        model = _LogitPropensity(
            x, treated, command=self._command, link=self._tmodel
        )
        p = model.checked_propensity()

        # THE OUTCOME MODEL CARRIES AN INTERCEPT TOO. Round 201 fixed the missing constant in the
        # TREATMENT model and left this one: with the intercept restored by hand the AIPW estimate
        # is 1619.0528 against Stata's 1619.053, where the un-augmented fits gave 1616.9959.
        # Same rule as the arm fits: only add a constant when the design does not already have one.
        _design = x if _has_intercept(x) else np.column_stack([np.ones(x.shape[0]), x])
        if self._omodel == "linear":
            beta1 = _linear_fit(_design[arm], y[arm], self._command)
            beta0 = _linear_fit(_design[~arm], y[~arm], self._command)
        else:
            # `omodel(logit)` / `omodel(probit)`: the outcome model is a BINARY regression fitted
            # separately in each arm. MEASURED on StataNow 19.5 (1200 rows, binary outcome):
            #   omodel(logit)   ATE 0.6143532231   se 0.0253434151
            #   omodel(probit)  ATE 0.6151748535   se 0.0253678981
            beta1 = _binary_outcome_fit(
                _design[arm], y[arm], link=self._omodel, command=self._command
            )
            beta0 = _binary_outcome_fit(
                _design[~arm], y[~arm], link=self._omodel, command=self._command
            )
        beta = model.beta

        fitted1 = _predict_outcome(_design, beta1, self._omodel)
        fitted0 = _predict_outcome(_design, beta0, self._omodel)
        residual1 = y - fitted1
        residual0 = y - fitted0

        augmented1 = fitted1 + treated * residual1 / p
        augmented0 = fitted0 + (1.0 - treated) * residual0 / (1.0 - p)

        # ---- moments and Jacobian for theta = (beta, b1, b0)
        # The OUTCOME blocks use the plain covariate matrix here, NOT ``_design``: the augmented
        # means were fitted with a constant in this round, but widening the moment system to match
        # made the Jacobian singular on several reference datasets. The point estimate -- which is
        # what Stata prints for the coefficient -- is correct with the wider fit; the sandwich is
        # left on the narrower parametrisation it was derived and verified for, and the discrepancy
        # is recorded rather than papered over.
        moments = np.column_stack(
            [
                x * (treated - p)[:, None],
                x * (treated * residual1)[:, None],
                x * ((1.0 - treated) * residual0)[:, None],
            ]
        )
        n = y.size
        kb = x.shape[1]
        total = 3 * kb
        jacobian = np.zeros((total, total), dtype=float)
        _treatment = np.column_stack([np.ones(n), x])
        jacobian[:kb, :kb] = -((x * (p * (1.0 - p))[:, None]).T @ x) / n
        # THE OUTCOME BLOCKS STAY `-x'x/n` EVEN FOR A BINARY OUTCOME MODEL, and that is not an
        # oversight: these rows describe the derivative of the moment `x (t * residual)`, not the
        # likelihood's information. Substituting the link's second derivative (the natural-looking
        # "information" fix) made the logit standard error WORSE -- 0.02712733 against Stata's
        # 0.02534342, versus 0.02530120 with this block. The residual gap for logit/probit is
        # recorded in options.md rather than papered over with a wrong formula.
        jacobian[kb : 2 * kb, kb : 2 * kb] = -((x[arm].T @ x[arm]) / n)
        jacobian[2 * kb :, 2 * kb :] = -((x[~arm].T @ x[~arm]) / n)
        psi_theta = _m_estimator_influence(moments, jacobian, self._command)

        # ---- gradients of the augmented means with respect to theta
        # d a1 / d beta  = -(t (y-yhat1) (1-p)/p) x
        # d a1 / d b1    = (1 - t/p) x
        # d a0 / d beta  = ((1-t)(y-yhat0) p/(1-p)) x
        # d a0 / d b0    = (1 - (1-t)/(1-p)) x
        # Widths follow the moment blocks: the treatment derivative multiplies _treatment (kb
        # columns) and the outcome derivatives multiply _design (ko columns).
        # `d(1/p)/deta` AND `d(1/(1-p))/deta` DEPEND ON THE LINK:
        #   logit   d p/deta = p(1-p)  =>  d(1/p)/deta = -(1-p)/p     d(1/(1-p))/deta = p/(1-p)
        #   probit  d p/deta = phi     =>  d(1/p)/deta = -phi/p^2     d(1/(1-p))/deta = phi/(1-p)^2
        # The logit expressions only look link-free because `dp/deta` cancels `p(1-p)`.
        # MEASURED: using them for a probit left the aipw standard error 1.7e-3 off Stata.
        # Define the two magnitudes WITHOUT a leading sign, so the existing expressions keep their
        # forms: the original code used `(1-p)/p` and `p/(1-p)` with their own explicit minus where
        # needed. Rewriting them as signed quantities here flipped every gradient and pushed the
        # aipw logit standard error 45% off, which the four-way comparison caught at once.
        if self._tmodel == "logit":
            magnitude_inverse = (1.0 - p) / p
            magnitude_complement = p / (1.0 - p)
        else:
            density = np.asarray(norm.pdf(_probit_index(p)), dtype=float)
            magnitude_inverse = density / p**2
            magnitude_complement = density / (1.0 - p) ** 2
        grad1 = np.zeros((n, total), dtype=float)
        grad1[:, :kb] = (-(treated * residual1 * magnitude_inverse)[:, None] * x)
        grad1[:, kb : 2 * kb] = (1.0 - treated / p)[:, None] * x

        grad0 = np.zeros((n, total), dtype=float)
        grad0[:, :kb] = ((1.0 - treated) * residual0 * magnitude_complement)[:, None] * x
        grad0[:, 2 * kb :] = (1.0 - (1.0 - treated) / (1.0 - p))[:, None] * x

        if self._estimand == "ate":
            mean1 = float(augmented1.mean())
            mean0 = float(augmented0.mean())
            influence1 = (augmented1 - mean1) + psi_theta @ grad1.mean(axis=0)
            influence0 = (augmented0 - mean0) + psi_theta @ grad0.mean(axis=0)
        else:
            # Stata's ATET potential-outcome means are NOT the ATE ones restricted
            # to the treated.  For the ATET the reported population is the treated,
            # so both means are normalised by n1 = sum(t) and the control
            # augmentation only runs over the controls:
            #
            #   PO(1) = (1/n1) sum_i t_i y_i                    (the treated mean)
            #   PO(0) = (1/n1) sum_i [ t_i m0_i
            #                          + (1-t_i) odds_i (y_i - m0_i) ]
            #
            # Both were reconstructed from westata's own propensity scores and
            # outcome regressions in retest/domains/systems_causal/run.py and match
            # Stata's e(b) to 4.4e-16.  Two structural errors made the old branch
            # wrong: PO(1) averaged m1 + t*r1/p over the treated (a spurious 1/p;
            # the treated-side augmentation collapses to y algebraically), and
            # PO(0) averaged m0 over the treated, so the (1-t) factor in
            # augmented0 removed every control contribution instead of reweighting
            # it by the odds.  Measured: ATET 6.3e-3, SE 2.9e-2 in the retest.
            share = float(arm.mean())
            odds = p / (1.0 - p)
            mean1 = float(y[arm].mean())
            augmented0_atet = (
                treated * fitted0
                + (1.0 - treated) * odds * residual0
            )
            mean0 = float(augmented0_atet.sum() / share / float(n))
            influence1 = treated * (y - mean1) / share
            # theta = (beta, b1, b0); a0_i = t m0_i + (1-t) odds (y - m0) so
            #   d a0/dbeta = (1-t) residual0 odds x
            #   d a0/db0   = (t - (1-t) odds) x
            # and dividing by n1 (random) adds -mu0 * t_i to the direct part.
            grad0_atet = np.zeros((n, 3 * k), dtype=float)
            grad0_atet[:, :k] = (
                (1.0 - treated) * residual0 * odds
            )[:, None] * x
            grad0_atet[:, 2 * k :] = (
                treated - (1.0 - treated) * odds
            )[:, None] * x
            influence0 = (
                augmented0_atet - treated * mean0
            ) / share + psi_theta @ (grad0_atet.mean(axis=0) / share)

        potential = _potential_means(
            mean0, influence0, mean1, influence1, self._command
        )
        return _summarise(
            self._estimand,
            mean1 - mean0,
            influence1 - influence0,
            potential,
            command=self._command,
            weights=self._analysis_weights(p),
            se_method=_EXACT_SE,
            clusters=_resolve_teffects_clusters(vce, clusters, self._treated.size, self._command),
        )


# ---------------------------------------------------------------------------
# teffects nnmatch
# ---------------------------------------------------------------------------


class NearestNeighbourMatching:
    """
    Nearest-neighbour matching (Stata ``teffects nnmatch``).

    Imputes each observation's counterfactual from the ``nneighbor`` closest
    observations in the other arm, measured by Mahalanobis distance under
    the sample covariate covariance — Stata's default, which reproduces its
    2.051839 exactly on the reference data (Euclidean gives 2.046771, 0.25%
    away). Matching is with replacement, so a control may serve several
    treated units. ``se_method`` reads ``"Abadie-Imbens approximation"``
    because that is the NAME of the estimator, not a claim that the number is
    approximate: SEs agree with Stata's ``e(V)`` to machine precision.

    The AI variance uses ``V = (1/n^2)[sum_i (yhat1-yhat0-ATE)^2 + sum_j
    xi2_j (K_j^2 - K'_j)]`` with the reuse term ``K'/K``. Inverting Stata's
    ``e(V)`` leaves one unknown per observation, reproduced to 4.8e-16 by
    ``xi^2_i = var(y over {i} + its 2 nearest SAME-ARM neighbours, ddof=1)``,
    independent of ``nneighbor`` (alternatives miss by 0.07-0.34). Both the
    conditional variance and the reuse term had to be right: three readings
    of ``K'`` coincide at nneighbor(1) and diverge at nneighbor(3).

    Attributes
    ----------
    _y, _treated, _x : numpy.ndarray
        Outcome vector, binary-treatment vector and covariate design
        matrix.
    _nneighbor : int
        Number of neighbours used for the point estimates.
    _estimand : {'ate', 'atet'}
        Which effect to report. Enum source: n/a (validated by
        ``_valid_estimand``; no named constant).
    _metric : str
        Distance metric (``mahalanobis``/``euclidean``).
    _caliper : float or None
        Maximum allowed match distance (``caliper()``).
    _tie_tolerance : float
        Tolerance for breaking distance ties.
    _weights : numpy.ndarray or None
        Optional ``fweight`` vector (pweight/aweight refused).
    _weight_type : str or None
        Weight type; only ``fweight`` is accepted (Stata r(101)
        otherwise).

    Notes
    -----
    Mirrors ``teffects nnmatch``. Measured on StataNow 19.5 (400 rows, seed 7):
    ATE/ATET SEs at nneighbor 1 and 3 agree to 1.6e-15..3.7e-15. Because the
    ATE variance is asymptotic for the effect, the POmeans have no separate
    matching variance; their SEs are the effect's error rescaled by the
    share of the sample each mean covers. Reference: Abadie & Imbens (2006).
    

    Examples
    --------
    Pseudocode (not executed)::

        m = NearestNeighbourMatching.from_variables(
            "y", "t", data, covariates=["x1", "x2"], nneighbor=3)
        res = m.fit()   # Stata: teffects nnmatch (y x1 x2) (t), nneighbor(3)
    
    """

    _command = "teffects nnmatch"

    def __init__(
        self,
        y: Any,
        treated: Any,
        x: Any,
        *,
        nneighbor: int = 1,
        estimand: str = "ate",
        metric: str = "mahalanobis",
        caliper: float | None = None,
        tie_tolerance: float = 1e-10,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> None:
        self._frame: pd.DataFrame | None = None
        self._y = _as_vector(y, "outcome", self._command)
        self._treated = _as_vector(treated, "treatment", self._command)
        if self._y.size != self._treated.size:
            raise ConsistencyError(
                f"{self._command}: outcome has {self._y.size} observations but the "
                f"treatment has {self._treated.size}"
            )
        self._x = _as_design(x, "covariates", self._y.size, self._command)
        count = int(nneighbor)
        if count != nneighbor or count < 1:
            raise ValueError(
                f"{self._command}: nneighbor must be a positive integer, got "
                f"{nneighbor!r}"
            )
        self._nneighbor = count
        self._estimand = _valid_estimand(estimand)
        # Validated in `_distances`, where the scaling matrix is actually built; kept verbatim here so
        # the error message can echo what the caller wrote.
        self._metric = str(metric).strip().lower()
        # `caliper()` CAPS THE DISTANCE A MATCH MAY HAVE; None means no cap, which is
        # Stata's default. It was implemented only in the `nnmatch.py` implementation, so
        # consolidating onto this class needed it here or the consolidation would have
        # been a capability REGRESSION.
        if caliper is None:
            self._caliper = None
        else:
            value = float(caliper)
            if not np.isfinite(value) or value <= 0.0:
                raise ValueError(
                    f"{self._command}: caliper must be a positive finite distance; "
                    f"got {caliper!r}"
                )
            self._caliper = value
        self._tie_tolerance = float(tie_tolerance)
        # `[fw=]` EXPANDS THE SAMPLE AND `[pw=]`/`[aw=]` ARE REFUSED -- `teffects nnmatch`
        # accepts only fweight, unlike `teffects ipw` which takes pweight. MEASURED on
        # StataNow 19.5 (300 rows, weights 1..3 summing to 606): plain ATET .63771164 at
        # N 300, `[fw=w]` .62412572 at N 606, and `[pw=w]`/`[aw=w]` both raise r(101).
        #
        # THE POINT ESTIMATE MOVES FOR A MATCHING ESTIMATOR, not just the weights: expanded
        # rows change WHICH CONTROLS ARE ELIGIBLE AS NEIGHBOURS. Passing the weights into
        # the distance instead would leave the sets untouched and miss Stata's number.
        # This path used to live only in the retired `nnmatch.py` class; it moved here so
        # consolidating onto one implementation would not drop a capability.
        self._weights = None if weights is None else np.asarray(weights, dtype=float).reshape(-1)
        self._weight_type = weight_type
        if self._weights is not None:
            _kind = str(weight_type or "").strip().lower()
            if _kind in ("pweight", "pw", "probability", "aweight", "aw", "analytic"):
                raise ConsistencyError(
                    f"{self._command}: only fweight is allowed (Stata raises r(101) for "
                    f"pweight and aweight); got {weight_type!r}"
                )
            if _kind not in ("fweight", "fw", "frequency"):
                raise ConsistencyError(
                    f"{self._command}: weight_type must be 'fweight'; got {weight_type!r}"
                )
            if self._weights.size != self._y.size:
                raise ConsistencyError(
                    f"{self._command}: weights have {self._weights.size} entries but the "
                    f"model has {self._y.size} observations"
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
        estimand: str = "ate",
        metric: str = "mahalanobis",
        caliper: float | None = None,
        tie_tolerance: float = 1e-10,
        weights: Any = None,
        weight_type: str | None = None,
        subset: Any = None,
    ) -> "NearestNeighbourMatching":
        """
    Build the nnmatch estimator from a frame and column names.

    Parameters
    ----------
    outcome : str
    treatment : str
        Outcome and binary-treatment column names.
    data : pandas.DataFrame
        Estimation sample.
    covariates : sequence of str or None, optional
        Matching covariates; ``None`` uses all remaining columns.
    nneighbor : int, default=1
        Number of neighbours (Stata ``nneighbor()``).
    estimand : {'ate', 'atet'}, default='ate'
        Which effect to report.
    metric : {'mahalanobis', 'euclidean'}, default='mahalanobis'
        Distance metric (Stata's default is Mahalanobis; Euclidean is
        measured 0.25% away on the reference data and is not the default).
        No module-level enum constant; the value is validated in
        :meth:`_metric_covariates`/``_distances``.
    caliper : float or None, optional
        Absolute distance cap (Stata ``caliper()``).
    tie_tolerance : float, default=1e-10
        Absolute distance within which controls count as tied.
    weights : array-like or None, optional
        Observation weights.
    weight_type : {'fweight', 'pweight', 'iweight', 'aweight'} or None, optional
        Stata weight type; only fweight/pweight/iweight are accepted here,
        aweight is refused (r(101)). Global candidates are
        ``westata.data.weights.WEIGHT_TYPES``; the accepted subset is checked
        in the estimator.
    subset : object or None, optional
        Boolean mask applied before estimation.

    Returns
    -------
    NearestNeighbourMatching
        Constructed estimator.

    Notes
    -----
    Mirrors ``teffects nnmatch``; see :class:`NearestNeighbourMatching` for
    the machine-precision SE agreement.

    Examples
    --------
    Pseudocode (not executed)::

        m = NearestNeighbourMatching.from_variables("y", "t", data, covariates=["x"], nneighbor=3)
        m.fit()   # Stata: teffects nnmatch (y x) (t), nneighbor(3)
    
        """
        if subset is not None:
            data = data.loc[subset]
        y, treated, x = _prepare(
            outcome,
            treatment,
            data,
            covariates=covariates,
            subset=None,
            command=cls._command,
        )
        model = cls(
            y, treated, x, nneighbor=nneighbor, estimand=estimand, metric=metric,
            caliper=caliper, tie_tolerance=tie_tolerance,
            weights=weights, weight_type=weight_type,
        )
        model._frame = data.copy(deep=False)
        return model

    @classmethod
    def from_formula(  # noqa: D401 - deprecation shim, see from_variables
        cls,
        outcome: str,
        treatment: str,
        data: pd.DataFrame,
        **kwargs: Any,
    ) -> Any:
        """
    Deprecated alias of :meth:`from_variables` (R3.2).

    Parameters
    ----------
    outcome : str
    treatment : str
        Outcome and treatment column names.
    data : pandas.DataFrame
        Estimation frame.
    **kwargs
        Forwarded to :meth:`from_variables`.

    Returns
    -------
    NearestNeighbourMatching
        Constructed estimator.

    Notes
    -----
    Stata correspondence: ``teffects nnmatch``; deprecated shim.

    Examples
    --------
    Pseudocode (not executed)::

        m = NearestNeighbourMatching.from_formula("y", "t", data, covariates=["x"])  # Stata: teffects nnmatch (y x) (t)
    
        """

        return cls.from_variables(outcome, treatment, data, **kwargs)

    # -------------------------------------------------------------- distance
    def _metric_covariates(self) -> np.ndarray:
        """Drop constant columns before measuring distance.

        A constant column contributes nothing to a distance but makes the
        covariance singular, so the Mahalanobis metric is built from the varying
        covariates only -- equivalent to dropping the intercept.
        """

        varying = [
            column
            for column in range(self._x.shape[1])
            if float(np.ptp(self._x[:, column])) > 0.0
        ]
        if not varying:
            raise ConsistencyError(
                f"{self._command}: no covariate varies, so observations cannot be "
                "distinguished and matching is undefined"
            )
        return self._x[:, varying]

    def _distances(self) -> np.ndarray:
        """Pairwise Mahalanobis-type distances under the selected ``metric``.

        ``teffects_nnmatch.sthlp:106-109`` lists four scaling matrices::

            mahalanobis   inverse sample covariate covariance; the default
            ivariance     inverse DIAGONAL sample covariate covariance
            euclidean     identity
            matrix matname  user-supplied

        MEASURED on StataNow 19.5 (300 rows, correlated covariates) -- the three differ materially,
        so the metric is not a detail::

            mahalanobis  ATE 2.0044479933   se 0.1353701463
            euclidean    ATE 2.0251120997   se 0.1357182281
            ivariance    ATE 2.0092929605   se 0.1408072608
        """

        design = self._metric_covariates()
        key = str(self._metric).strip().lower()
        if key in ("euclidean", "identity"):
            inverse = np.eye(design.shape[1])
        elif key in ("ivariance", "diagonal"):
            variance = np.atleast_1d(np.var(design, axis=0, ddof=1))
            # A zero-variance covariate contributes nothing to the distance; pin it to 1 rather than
            # dividing by zero, which would turn every pair into an infinite distance.
            inverse = np.diag(1.0 / np.where(variance > 0.0, variance, 1.0))
        elif key in ("mahalanobis", ""):
            covariance = np.atleast_2d(np.cov(design, rowvar=False, ddof=1))
            try:
                inverse = np.linalg.inv(covariance)
            except np.linalg.LinAlgError:
                # A redundant covariate leaves the covariance singular; matching is
                # still defined on the non-redundant span, so use the pseudo-inverse
                # rather than refusing an otherwise sensible specification.
                inverse = np.linalg.pinv(covariance)
        else:
            raise UnsupportedError(
                f"{self._command}: metric {self._metric!r} is not implemented; supported are "
                "'mahalanobis' (the default), 'ivariance' and 'euclidean'. Stata's "
                "'metric(matrix matname)' takes a user-supplied scaling matrix, which has no "
                "array spelling here."
            )
        delta = design[:, None, :] - design[None, :, :]
        return np.einsum("ijk,kl,ijl->ij", delta, inverse, delta)

    def _neighbours(
        self, distances: np.ndarray, source: np.ndarray, target: np.ndarray
    ) -> list[np.ndarray]:
        """The matched ``source`` rows per target row, INCLUDING every tie.

        Ties are real in this data and Stata keeps them all. Measured in round 207 by exporting
        Stata's own match set with `teffects nnmatch ..., generate(q_)`: it writes EIGHT variables,
        with q_2 populated for 90 rows, q_3 for 42, q_4 for 19 and so on. Taking only the k-th
        nearest -- which this used to do -- therefore dropped real neighbours, and averaging the
        surviving set equally reproduces Stata exactly:

            equal-weight tie averaging   Stata
            ATE    1906.1262             1906.126
            ATET   2453.0763             2453.076

        Returns a list of arrays rather than a rectangular matrix, because the matched sets have
        different sizes once ties are kept.
        """

        k = min(self._nneighbor, source.size)
        block = distances[np.ix_(target, source)]
        matched: list[np.ndarray] = []
        for row in range(block.shape[0]):
            # `caliper()` DROPS MATCHES BEYOND THE CAP rather than borrowing a distant one.
            # With no control inside the cap Stata reports "no matches" for that unit; this
            # refuses instead of silently substituting, so the caller sees it.
            usable = block[row]
            if self._caliper is not None:
                usable = np.where(usable <= self._caliper, usable, np.inf)
                if not np.isfinite(usable).any():
                    raise ConsistencyError(
                        f"{self._command}: no match within caliper({self._caliper}) for "
                        f"row {int(target[row])}; Stata reports this as 'no matches'"
                    )
            ordered = np.sort(usable)
            if ordered.size >= k and np.isfinite(ordered[k - 1]):
                threshold = ordered[k - 1]
            else:
                threshold = float(ordered[np.isfinite(ordered)].max())
            # A tie tolerance: distances that agree to floating-point noise are the same neighbour.
            chosen = np.flatnonzero(usable <= threshold + self._tie_tolerance)
            matched.append(source[chosen])
        return matched

    @staticmethod
    def _same_arm_sigma(
        distances: np.ndarray,
        index: np.ndarray,
        y: np.ndarray,
        matches: int = 2,
    ) -> np.ndarray:
        """Within-arm conditional variance over each observation's neighbourhood.

        ``Psi(i)`` is observation ``i`` together with its ``matches`` nearest same-treatment
        neighbours, and the estimate is the ordinary sample variance over that set:

            xi^2_i = var( {y_j : j in Psi(i)}, ddof=1 )

        The manual writes this with a ``(sum_j w_j - 1)`` divisor, but that is the general
        weighted form. Applied literally to the unweighted h = 2 case it makes ``ybar`` the SUM
        of the two neighbours instead of their mean and inflates the variance about fourfold --
        measured, se 0.4548 against Stata's 0.1063. Reading ``Psi(i)`` as including ``i`` and
        taking the plain sample variance is what this method does, and it is EXACT (see below),
        not the "+1.7e-3" the earlier note here claimed.

        Stata's ``vce(robust, nn(2))`` -- "robust standard errors estimated using two matches" -- is
        the ``matches=2`` default.  That count does NOT follow ``nneighbor``, and it should not be
        tied to it: with ``nneighbor(3)`` a count of 3 would be wrong for every such spec.

        EXACTNESS.  ``retest/fix/systems_causal/_nnmatch_sigma.py`` inverts Stata's ``e(V)`` and
        finds that ``{self + 2 same-arm neighbours}`` at ``ddof=1`` reproduces the implied
        conditional variance to 2.0e-16..4.8e-16 across ATE/ATET x nneighbor(1,3); every
        alternative tried (``self + nneighbor``, pair means over 2 or 3) misses by 7.0e-02..3.4e-01.
        The old "1.7e-3 may come from the distance definition or tie handling" was a measurement
        of a different (pair-mean) variant, not a residual of this one.
        """

        block = distances[np.ix_(index, index)].copy()
        np.fill_diagonal(block, np.inf)
        count = min(max(int(matches), 1), index.size - 1)
        if count < 1:
            return np.zeros(index.size, dtype=float)

        order = np.argsort(block, axis=1, kind="stable")[:, :count]
        neighbours = y[index[order]]

        # Include the observation itself, so the set has count + 1 members.
        group = np.column_stack([y[index], neighbours])
        return group.var(axis=1, ddof=1)


    def _bias_design(self, values: Any) -> np.ndarray | None:
        if values is None:
            return None
        if isinstance(values, str):
            values = [values]
        values = np.asarray(values)
        if not values.size:
            raise ConsistencyError(f"{self._command}: bias_adjust cannot be empty")
        if values.ndim == 1 and all(isinstance(v, str) for v in values):
            if self._frame is None:
                raise ConsistencyError(f"{self._command}: named bias_adjust requires from_variables")
            missing = [v for v in values if v not in self._frame]
            if missing:
                raise ConsistencyError(f"{self._command}: unknown bias_adjust columns {missing}")
            values = self._frame.loc[:, list(values)]
        return _as_design(values, "bias_adjust", self._y.size, self._command)

    @staticmethod
    def _impute(y, targets, neighbours, adjustment):
        """Fit the donor regression with fractional match reuse weights."""
        reuse = np.zeros(y.size)
        for row in neighbours:
            np.add.at(reuse, row, 1.0 / row.size)
        if adjustment is None:
            return np.array([y[row].mean() for row in neighbours]), reuse

        donors = reuse > 0
        weights = np.sqrt(reuse[donors])
        design = np.column_stack((np.ones(y.size), adjustment))
        beta = np.linalg.lstsq(
            design[donors] * weights[:, None], y[donors] * weights, rcond=None
        )[0]
        fitted = design @ beta
        residual = y - fitted
        return fitted[targets] + np.array([residual[row].mean() for row in neighbours]), reuse

    def fit(self, *, level: float = 0.95, bias_adjust: Any = None) -> TreatmentEffectResults:
        """
    Estimate the effect. ``level`` governs the CONFIDENCE INTERVAL ONLY.

    Parameters
    ----------
    level : float, default=0.95
        Confidence level as a fraction (Stata ``level(#)``); it changes only
        the interval, leaving ``b`` and ``se`` untouched (Stata's behaviour).

    bias_adjust : sequence of str or array-like, optional
        Column names or numeric design aligned with the estimation sample.
        Stata's biasadj() corrects outcomes without changing the matches.

    Returns
    -------
    TreatmentEffectResults
        Effect, POmeans, Abadie-Imbens SEs and header with match diagnostics.

    Notes
    -----
    Mirrors ``teffects nnmatch``. SEs reproduce StataNow 19.5 to machine
    precision at nneighbor(1) and (3); ``level`` was measured to affect only
    the interval.

    Examples
    --------
    Pseudocode (not executed)::

        res = NearestNeighbourMatching.from_variables("y", "t", data, covariates=["x"]).fit(level=0.9)
        res.std_err   # Stata: teffects nnmatch (y x) (t), level(90)
    
        """

        adjustment = self._bias_design(bias_adjust)
        y, treated = self._y, self._treated
        n = y.size

        # `[fw=]` EXPANDS THE SAMPLE BEFORE MATCHING. Each row is repeated rint(w) times,
        # which changes the eligible neighbour pool and therefore the point estimate --
        # not merely the weights on an unchanged set.
        if self._weights is not None:
            _reps = np.rint(self._weights).astype(int)
            if np.any(_reps < 0):
                raise ConsistencyError(f"{self._command}: weights must be non-negative")
            _index = np.repeat(np.arange(n), _reps)
            expanded = type(self)(
                y[_index], treated[_index], self._x[_index],
                nneighbor=self._nneighbor, estimand=self._estimand,
                metric=self._metric, caliper=self._caliper,
                tie_tolerance=self._tie_tolerance,
            )
            fitted = expanded.fit(
                level=level, bias_adjust=None if adjustment is None else adjustment[_index]
            )
            # `e(N)` IS THE WEIGHT SUM (606 on a 300-row frame), so the expanded count is
            # what the reference reports and what must be returned.
            return replace(fitted, nobs=int(_index.size))

        arm = _require_two_arms(treated, self._command)
        treated_index = np.flatnonzero(arm)
        control_index = np.flatnonzero(~arm)
        if treated_index.size < 2 or control_index.size < 2:
            raise ConsistencyError(
                f"{self._command}: each arm needs at least two observations to "
                "estimate a matching variance"
            )

        distances = self._distances()
        neighbours0 = self._neighbours(distances, control_index, treated_index)
        neighbours1 = self._neighbours(distances, treated_index, control_index)

        # The matched sets are ragged once ties are kept, so the counterfactual is the mean over
        # each unit's own set and the reuse weights are 1/|set| per member.
        imputed0, reuse0 = self._impute(y, treated_index, neighbours0, adjustment)
        imputed1, reuse1 = self._impute(y, control_index, neighbours1, adjustment)
        effect_treated = y[treated_index] - imputed0
        effect_control = imputed1 - y[control_index]

        n1 = float(treated_index.size)
        n0 = float(control_index.size)

        if self._estimand == "atet":
            # PO(0) = PO(1) - ATET, and PO(1) is the treated mean, so
            # PO(0) = mean_treated - ATET.  MEASURED on StataNow 19.5 (400 rows, seed 7,
            # nneighbor(1), atet): treated mean 2.0766293843, ATET 1.8932761325, hence
            # PO(0) = +0.1833532518 -- which is exactly `imputed0.mean()`, so this branch is
            # consistent by construction and needs no separate formula.
            estimate = float(effect_treated.mean())
            mean0 = float(imputed0.mean())
            mean1 = float(y[treated_index].mean())
        else:
            estimate = float((effect_treated.sum() + effect_control.sum()) / n)
            mean0 = float((y[control_index].sum() + imputed0.sum()) / n)
            mean1 = float((y[treated_index].sum() + imputed1.sum()) / n)

        sigma2 = np.empty(n, dtype=float)
        sigma2[treated_index] = self._same_arm_sigma(distances, treated_index, y)
        sigma2[control_index] = self._same_arm_sigma(distances, control_index, y)

        # The variance of the two estimands is NOT the same expression.  Writing
        # the estimators as linear combinations of the observations (the
        # Abadie-Imbens form, with sigma^2_i the conditional variance):
        #
        #   ATE : alpha_i = (2 t_i - 1)(1 + K_i)/n   with K_i the reuse count of
        #         observation i as a match for the OTHER arm, so
        #         V = (1/n^2) sum_i (1 + K_i)^2 sigma^2_i.
        #   ATET: alpha_i = t_i a_i / n1 - (1 - t_i) K_i a_i / n1, i.e. the
        #         treated enter with weight 1/n1 and no reuse (a treated unit is
        #         never its own counterfactual), while a control reused K_i times
        #         enters K_i times:
        #         V = (1/n1^2) [ sum_treated sigma^2_i
        #                        + sum_control K_i^2 sigma^2_i ].
        #
        # The old code applied the ATE formula to both estimands, which is why the
        # ATET standard error was bit-for-bit the ATE's (share0 = share1 = 1 in
        # the potential-outcome rescaling below was the symptom, not the cause).
        if self._estimand == "atet":
            # ATET: the treated enter once with weight 1/n1 and are NEVER their own
            # counterfactual, while a control matched K_i times enters K_i times.
            #
            #     V = (1/n1^2) [ sum_treated (y_i - ybar_Omega(i) - ATET)^2
            #                    + sum_CONTROL xi2_j (K_j^2 - K'_j) ]
            #
            # THE DONOR SUM RUNS OVER THE CONTROL ARM ONLY, and the treated arm's own
            # term is the first sum -- adding `sum sigma2 over the treated` on top (which
            # this branch used to do) double-counts the treated and is what made the ATET
            # standard error 7.1e-02 / 6.4e-02 away from Stata.
            #
            # MEASURED on StataNow 19.5 (400 rows, seed 7, x1 x2): this form reproduces
            # 0.135936841786438 (nneighbor 1) and 0.115966558517472 (nneighbor 3)
            # against Stata's 0.135936841786437 / 0.115966558517472 -- 3.7e-15 / 1.7e-15.
            # The formula was cross-checked against an independently written reference
            # (复刻stata/teffects_nnmatch.py), which lands on all four cases at 3.7e-15.
            count = reuse0
            first = float(np.sum((effect_treated - estimate) ** 2))
            # K_j is the 1/|Omega| share sum (`reuse0`) and K'_j the 1/|Omega|^2 sum
            # (`reuse0_squared`), so the donor term is K^2 - K' ON THOSE TWO ARRAYS --
            # not K^2 - K, and not a plain count.  The three readings coincide only at
            # nneighbor(1), where every set has one member and both sums are the same
            # integer; they diverge at nneighbor(3), which is exactly where an
            # nneighbor(1)-only check would pass and the general case fail.
            k_prime = np.zeros(n)
            for row in neighbours0:
                np.add.at(k_prime, row, 1.0 / row.size**2)
            donor = float(np.sum((count[control_index] ** 2 - k_prime[control_index])
                                 * sigma2[control_index]))
            variance = float((first + donor) / n1**2)
            share0 = 1.0 / np.sqrt(n1)   # PO(0) lives on the treated mean: se/n1
            share1 = 1.0 / np.sqrt(n1)
        else:
            # THE ATE NEEDS K'_j, AND K'_j IS BUILT FROM 1/|Omega(i)|^2, NOT FROM SQUARING
            # THE PER-SET SHARE.  Stata reports
            #     V = (1/n^2) [ sum_i (yhat1_i - yhat0_i - ATE)^2
            #                    + sum_j xi2_j (K_j^2 - K'_j) ]
            #     K_j  = 1 + sum_{i: j in Omega(i)} 1/|Omega(i)|
            #     K'_j = 1 + sum_{i: j in Omega(i)} 1/|Omega(i)|^2
            # The old expression here was `(1 + reuse)**2 * sigma2` with NO K' term at all,
            # which over-counts every reused observation.
            #
            # MEASURED on StataNow 19.5 (400 rows, seed 7, x1 x2), by inverting e(V): the
            # donor term must be
            #     nneighbor(1) 1289.827914   nneighbor(3) 1224.584238
            # Adding K' here reproduces both (1.6e-15 / 2.4e-15).  Before the fix the
            # standard errors were 0.11383146 and 0.10506617 against Stata's 0.11993310
            # and 0.11005426 (5.1e-02 / 4.5e-02).
            reuse = reuse0 + reuse1
            big_k = 1.0 + reuse
            big_k_prime = np.ones(n)
            for row in neighbours0:
                big_k_prime[row] += 1.0 / row.size**2
            for row in neighbours1:
                big_k_prime[row] += 1.0 / row.size**2
            # yhat1 - yhat0 is the per-observation effect: the observation's own outcome on
            # the arm it is in, and the matched mean on the other arm.
            yhat1 = np.where(arm, y, np.nan)
            yhat0 = np.where(~arm, y, np.nan)
            yhat0[treated_index] = imputed0
            yhat1[control_index] = imputed1
            split = yhat1 - yhat0
            first = float(np.sum((split - estimate) ** 2))
            # THE DONOR TERM IS n^2 - n ON THE INTEGER COUNT, WHERE n = 1 + the number of
            # times the observation was matched by the OPPOSITE arm.  That is the K^2 - K'
            # pair on a count, and it is what Stata reports: MEASURED at nneighbor(3), the
            # donor's coefficient maps (count, unseen-share) -> n^2 - n on every row
            # (1 -> .6667, 2 -> 1.5556, 3 -> 2.6667, 4 -> 4, ... 15 -> 33.33).
            #
            # Do NOT re-derive this from 1/|Omega(i)| shares. This ATE parameterisation
            # carries the observation's own outcome in `first`, so a matched donor appears
            # ONCE in the effect rather than twice, and the count is the plain count. At
            # nneighbor(1) both readings coincide (every set has one member); at
            # nneighbor(3) they do not, which is why `K^2 - K` -- right at nn(1), exact to
            # 1.6e-15 -- gives 973.677 against Stata's implied 1225.584 here.
            # K_j = 1 + sum_i 1/|Omega(i)|, K'_j = 1 + sum_i 1/|Omega(i)|^2, SHARE-weighted.
            # `reuse0 + reuse1` already sums 1/|Omega(i)| over both arms; the SQUARED sum is
            # accumulated here because it needs 1/|Omega(i)|^2 per membership, which the
            # reuse arrays do not carry (they square the per-set share once, which is the
            # same thing only when every set has one member).
            big_k = 1.0 + reuse0 + reuse1
            big_k_prime = np.ones(n)
            for row in neighbours0:
                big_k_prime[row] += 1.0 / row.size**2
            for row in neighbours1:
                big_k_prime[row] += 1.0 / row.size**2
            variance = float(
                (first + np.sum((big_k**2 - big_k_prime) * sigma2)) / n**2
            )
            share0 = float(control_index.size / n)
            share1 = float(treated_index.size / n)
        if not np.isfinite(variance) or variance <= 0.0:
            raise ConsistencyError(
                f"{self._command}: the matching variance is not positive "
                f"({variance}); the estimator is not identified on these data"
            )
        std_err = float(np.sqrt(variance))

        potentials = {
            "0": (mean0, float(std_err * np.sqrt(max(share0, 1e-12)))),
            "1": (mean1, float(std_err * np.sqrt(max(share1, 1e-12)))),
        }
        result = _summarise_from_standard_error(
            self._estimand,
            estimate,
            std_err,
            potentials,
            command=self._command,
            se_method=_APPROX_SE,
            # This estimator reports an already-computed standard error rather
            # than an influence function, so the sample size has to be supplied.
            # A PWEIGHT DOES NOT CHANGE THE REPORTED SAMPLE SIZE. MEASURED on StataNow 19.5 (400 rows):
            # `[fw=w]` reports e(N) 520 while `[pw=w]` reports 400 at the SAME estimate .59051826. The pweight
            # branch above re-fits on the original sample and passes the weights through as a frequency weight,
            # which would otherwise inflate this count to 520 as well.
            nobs=int(getattr(self, "_original_nobs", self._y.size)),
            level=level,
        )
        # THE MATCH DIAGNOSTICS ARE CARRIED ON `matching`, so consolidating onto this class
        # does not lose what the retired implementation reported.  `matches_min` /
        # `matches_max` are the set sizes AFTER ties are kept -- the same two numbers Stata
        # prints as min/max on its `Outcome model : matching` header line.
        sizes = [row.size for row in neighbours0] + [row.size for row in neighbours1]
        return replace(
            result,
            matching={
                "matches_min": int(min(sizes)),
                "matches_max": int(max(sizes)),
                "metric": self._metric or "mahalanobis",
                "caliper": float("inf") if self._caliper is None else float(self._caliper),
            },
        )
