"""Discrete-choice and count estimators targeting Stata's ML commands.

=======================  ==================
westata                  Stata
=======================  ==================
``Logit``                ``logit``
``Probit``               ``probit``
``Poisson``              ``poisson``
``NegativeBinomial``     ``nbreg``
``OrderedLogit``         ``ologit``
``OrderedProbit``        ``oprobit``
=======================  ==================

Conformance notes
-----------------
* All of these report **z** statistics in Stata (``P>|z|``), unlike ``regress``,
  so ``StataResults`` is built with ``dist="z"`` and the summary prints
  ``Wald chi2`` rather than an F test.
* ``e(ll)`` is the log-likelihood at the estimates.
* ``e(r2_p)`` is McFadden's pseudo R-squared, which is what Stata prints as
  ``Pseudo R2``.
* ``e(df_m)`` counts only the *structural* regressors beyond the constant.
  Auxiliary parameters -- ``/lnalpha`` for ``nbreg``, ``/cut1``... for
  ``ologit``/``oprobit`` -- are not regressors; Stata reports them separately
  through ``e(k_aux)``.  ``nbreg y x1 x2`` therefore prints ``LR chi2(2)`` with
  ``e(rank) = 4`` and ``e(k_aux) = 1``, and ``ologit`` with three cut points
  reports ``df_m = 2``, ``rank = 5``, ``k_aux = 3``.
* ``e(chi2)``/``e(chi2type)`` follow the VCE.  Stata reports the
  likelihood-ratio statistic against the constant-only model under the default
  observed information, and switches to a **slope-block Wald**
  ``b_s' V_ss^-1 b_s`` (constant and auxiliary parameters excluded) as soon as
  ``vce(robust)`` or ``vce(cluster g)`` is requested.  Verified against
  StataNow 19.5 to ~1e-16 by recomputing the statistic from the ``e(V)`` that
  Stata itself reported.

VCE semantics (the part that used to be wrong)
----------------------------------------------
Stata's ``ml`` estimator has its **own** small-sample conventions, and they are
*not* the ones ``regress`` uses:

===============  ==================================================================
``cov_type``      meaning here
===============  ==================================================================
``nonrobust``     observed information ``(-H)^-1``; Stata's default.
``robust``        Stata's ``vce(robust)``: ``(N/(N-1)) * B M B`` with
                  ``B = (-H)^-1`` and ``M = sum_i s_i s_i'``.
``cluster``       Stata's ``vce(cluster g)``: ``(G/(G-1)) * B M_g B`` with
                  ``M_g = sum_g (sum_{i in g} s_i)(...)'`` -- note there is **no**
                  ``(N-1)/(N-K)`` factor, unlike ``regress``'s CR1.
``HC0``           statsmodels' convention: ``B M B``, *no* small-sample factor.
                  **This is not Stata's ``vce(robust)``.**
``HC1``           statsmodels' convention: ``(N/(N-K)) * B M B``.  **Also not
                  Stata's ``vce(robust)``**; it coincides with Stata only for
                  linear models, where it is ``regress, vce(robust)``.
===============  ==================================================================

``HC0``/``HC1`` are kept because they are statsmodels-compatible and other
tests rely on them, but "Stata's robust" is ``cov_type="robust"``.  Both are
computed here rather than delegated because statsmodels 0.15 returns *the same
matrix* for the two on these models: its discrete results take the HC score
through ``cov_white_simple(use_correction=False)`` and drop ``cov_kwds``, so no
``N/(N-K)`` factor ever reaches the matrix.  Silently answering ``HC0`` to an
``HC1`` request is exactly the failure mode this module refuses.

Every formula above was checked against a live StataNow 19.5 session by
computing the sandwich at Stata's own estimates: ``logit``/``probit``/
``poisson``/``ologit``/``oprobit`` reproduce ``e(V)`` to ~1e-15 and ``nbreg`` to
~7e-12 (its ``e(V)`` is the only place where the 1e-9 target is missed, because
statsmodels' ``NegativeBinomial`` Hessian is finite-difference-free but the
score is not bit-identical to Stata's -- see ``retest/fix/discrete/FIXES.md``).

``NegativeBinomialNB1`` (Stata ``nbreg, dispersion(constant)``) is the one family that does not run
through ``_DiscreteBase.fit`` -- it owns its Newton likelihood -- so it carries its own sandwich in
``_nb1_robust_covariance``. Measured on a 600-observation sample with an interior dispersion optimum,
it reproduces Stata's ``vce(robust)``, ``vce(cluster g)``, ``LR chi2`` and both ``Wald chi2``
statistics to about 1e-9 (SEs) and 1e-10 (the tests). A fit whose dispersion sits at the delta -> 0
boundary cannot be checked this way: Stata prints a dot for ``/lndelta``'s standard error there and
the information matrix is numerically singular (cond ~ 1e13), so ``auto.csv`` is NOT a usable
reference for NB1 -- see ``tests/test_nb1_robust_vce.py``.
"""

from __future__ import annotations

from typing import Any, Mapping, TypeVar

import numpy as np
import pandas as pd

from westata.errors import ConsistencyError, ConvergenceError, UnsupportedError
from westata.formula.factor import build_design
from westata.results.base import StataResults
from westata.estimators.least_squares import slope_positions

__all__ = [
    "Logit",
    "Probit",
    "Poisson",
    "NegativeBinomial",
    "OrderedLogit",
    "OrderedProbit",
]

#: Accepted ``cov_type`` values.  ``robust``/``cluster`` are Stata's VCEs;
#: ``HC0``/``HC1`` are statsmodels' (kept for API compatibility).
_SUPPORTED_COV = ("nonrobust", "robust", "HC0", "HC1", "cluster", "opg")

#: Stata's spelling for the default VCE of the ML families, mapped onto this package's canonical name.
#:
#: ``logit y x1 x2, vce(oim)`` is ACCEPTED by Stata and returns the same b and bse as the bare command --
#: MEASURED on StataNow 19.5 (500 rows): both give se 0.11214436 / 0.09917744 / 0.09673762.  ``oim`` is the
#: observed-information matrix, which is exactly what ``nonrobust`` already computes here, so this is an alias
#: rather than a new estimator.
#:
#: NOT universal: ``tobit y x, vce(ols)`` is r(198), and ``oim`` is the ML spelling while ``ols`` is the
#: least-squares one.  ``tests/test_ml_vce_oim_alias.py`` pins both directions.
_COV_ALIASES = {"oim": "nonrobust"}

#: The same set lowercased, for the membership tests that run on a canonicalised request.
#: Derived rather than written out, so a value added to ``_SUPPORTED_COV`` cannot be accepted by
#: one family and rejected by another (that is exactly how ``mlogit`` came to refuse ``cluster``
#: while every sibling accepted it).
_SUPPORTED_COV_LOWER = frozenset(value.lower() for value in _SUPPORTED_COV)

#: What ``results.cov_type`` reports for each accepted value (R3.7.2).
#:
#: Stata's ``vce(robust)`` for the ML families is its OWN estimator: the sandwich is
#: scaled by ``n/(n-1)``, not by ``n/(n-k)`` (HC1) and not left unscaled (HC0).  Storing
#: the raw string ``"robust"`` made ``Logit(...).cov_type`` read the same as
#: ``OLS(...).cov_type`` for a fit whose numbers differ, so the label now names the
#: estimator that was actually computed.
#:
#: Keyed by LOWERCASE, because `_canonical_cov` lowercases before returning.  Keying it
#: with ``"HC1"`` made the lookup miss for every caller (the canonical value arrives as
#: ``"hc1"``), so the label fell through as the lowercase string -- ``Logit(...,
#: cov_type="HC1").cov_type`` read ``'hc1'`` while every other family reported
#: ``'HC1'``.  Caught by comparing the echo across families rather than by looking at
#: one of them.
_COV_TYPE_LABELS = {
    "nonrobust": "nonrobust",
    "robust": "ML_ROBUST",
    "hc0": "HC0",
    "hc1": "HC1",
    "cluster": "cluster",
}


def _cov_type_label(canonical: str) -> str:
    """The canonical value to store on the result object (R3.7.2)."""

    return _COV_TYPE_LABELS.get(str(canonical).strip().lower(), canonical)



def _check_offset_like(values: Any, observations: int, label: str) -> "np.ndarray | None":
    """Validate an ``exposure``/``offset`` vector.

    An exposure must be strictly positive because it enters the predictor inside a logarithm; an
    offset may take any finite value. Checked differently rather than sharing one loose test.
    """

    if values is None:
        return None
    array = np.asarray(values, dtype=float).reshape(-1)
    if array.size != observations:
        raise ConsistencyError(
            f"{label} has {array.size} entries but the model has {observations} observations"
        )
    if not np.all(np.isfinite(array)):
        raise ConsistencyError(f"{label} contains non-finite values")
    if label == "exposure" and np.any(array <= 0.0):
        raise ConsistencyError(
            "exposure must be strictly positive: it enters the linear predictor as ln(exposure)"
        )
    return array


def _offset_macro(estimator: Any) -> dict[str, Any]:
    """Stata's single ``e(offset)`` macro, or ``{}`` when the model has no offset.

    An exposure is reported as ``ln(<name>)`` because the log is what enters the predictor; a
    plain offset keeps its own name.  MEASURED on StataNow 19.5 (see the call site).

    Takes the ESTIMATOR, not the backend result: the name is recorded on the westata model in
    ``from_formula`` and the statsmodels results object never carries it.
    """

    name = getattr(estimator, "_westata_offset_name", "")
    if not name:
        return {}
    return {"offset": name}


def _weight_macros(estimator: Any) -> dict[str, Any]:
    """Stata's ``e(wtype)``/``e(wexp)`` pair, or ``{}`` when nothing was weighted.

    ABSENT, not empty. MEASURED on StataNow 19.5: `logit y x` posts NEITHER macro, while
    `logit y x [fw=w]` posts e(wtype)="fweight" and e(wexp)="= w" (the same for iweight/pweight).
    Publishing ``""`` instead makes ``"wtype" in result.e`` answer True for an unweighted fit.

    Takes the ESTIMATOR: both values are recorded on the westata model in ``from_formula``.
    """

    weight_type = getattr(estimator, "_weight_type", None)
    expression = getattr(estimator, "_weight_expression", "")
    if weight_type:
        return {"wtype": weight_type, "wexp": expression}
    if getattr(estimator, "_pweight", None) is not None:
        return {"wtype": "pweight", "wexp": expression}
    return {}


def _resolve_offset_like(
    value: Any, data: Any, kept_index: Any, label: str
) -> "np.ndarray | None":
    """A column name or array -> the vector for the ESTIMATION rows."""

    if value is None:
        return None
    if isinstance(value, str):
        if value not in data.columns:
            raise ConsistencyError(
                f"{label}: column {value!r} is not in the data; available: {list(data.columns)}"
            )
        return np.asarray(data.loc[kept_index, value], dtype=float)
    array = np.asarray(value, dtype=float).reshape(-1)
    if array.size == len(data):
        return array[np.asarray(kept_index)]
    return array



def _mlogit_free_scores(
    result: Any,
    design: "np.ndarray",
    codes: "np.ndarray",
    free_count: int,
    predictors: int,
) -> "np.ndarray":
    """Stata's per-observation score for ``mlogit``, outcome-major over the FREE outcomes.

        ``s_{i, o*k+p} = x_ip * (1{y_i = o} - p_io)``

    The probabilities are formed with the BASE OUTCOME'S UTILITY PINNED AT ZERO
    (``p_io = exp(x_i b_o) / (1 + sum_l exp(x_i b_l))``), which is Stata's parametrisation and the
    one statsmodels uses internally for its ``(levels - 1)`` blocks.  It is NOT a reparameterisation
    that can be applied after the fact: subtracting the row maximum from every utility (the usual
    overflow guard) leaves the base at zero and therefore CHANGES THE MODEL.  Doing that in the
    measurement probe produced an "implied factor" that varied from 0.64 to 1.26 across the eight
    coefficients -- the varying answer is the diagnostic that the probabilities, not the factor,
    were wrong.

    Both the robust and the cluster sandwich are built from this one score matrix so the two cannot
    drift apart.
    """

    params = np.asarray(result.params, dtype=float)
    exponential = np.exp(design @ params)
    probabilities = exponential / (1.0 + exponential.sum(axis=1, keepdims=True))
    observations, _ = design.shape

    scores = np.zeros((observations, free_count * predictors))
    for outcome in range(free_count):
        residual = (codes == outcome).astype(float) - probabilities[:, outcome]
        for predictor in range(predictors):
            scores[:, outcome * predictors + predictor] = design[:, predictor] * residual
    return scores


def _mlogit_opg_covariance(
    result: Any,
    design: "np.ndarray",
    codes: "np.ndarray",
    free_count: int,
    blocked: "np.ndarray",
    index_map: list[int],
    predictors: int,
    level_count: int,
) -> "np.ndarray":
    """Stata's ``vce(opg)`` for ``mlogit``: the INVERSE of the outer product, not a sandwich.

    Every other VCE in this module wraps ``meat`` in ``bread @ ... @ bread``; OPG does NOT. The
    inverse of ``sum_i s_i s_i'`` IS the variance estimate, which is why the file-wide
    ``_vce_from_derivatives`` returns ``inv(score.T @ score)`` for it too.

    MEASURED on StataNow 19.5 (`mlogit cat3 x`, 400 rows, Stata's order)::

        oim     se = 0.20123,  0.17005,  0.148284, 0.121888, 0.0, 0.0
        opg     se = 0.20982,  0.170788, 0.146199, 0.123058, 0.0, 0.0

    The base outcome keeps a STRUCTURALLY ZERO row and column, exactly as under the other VCEs.
    """

    scores = _mlogit_free_scores(result, design, codes, free_count, predictors)
    try:
        opg = np.linalg.inv(scores.T @ scores)
    except np.linalg.LinAlgError:
        raise ConsistencyError(
            "mlogit: vce(opg) needs the inverse of the outer product of gradients, and that "
            "matrix is singular here; a predictor is probably collinear or perfectly predicts an "
            "outcome"
        ) from None
    free_positions = [row for row in range(level_count * predictors) if index_map[row] >= 0]
    full = np.zeros_like(blocked)
    full[np.ix_(free_positions, free_positions)] = opg
    return full


def _mlogit_embed(
    blocked: "np.ndarray",
    index_map: list[int],
    level_count: int,
    predictors: int,
    meat: "np.ndarray",
    factor: float,
) -> "np.ndarray":
    """``factor * B M B`` on the free block, wrapped back into Stata's full zero-based layout.

    ``blocked`` is the full-size covariance with the base row/column already zeroed, so the
    multiplication runs through the free sub-matrix only and the base stays STRUCTURALLY zero
    rather than numerically near-zero.
    """

    free_positions = [row for row in range(level_count * predictors) if index_map[row] >= 0]
    free_block = blocked[np.ix_(free_positions, free_positions)]
    sandwich = free_block @ meat @ free_block * factor

    full = np.zeros_like(blocked)
    full[np.ix_(free_positions, free_positions)] = sandwich
    return full


def _mlogit_robust_covariance(
    result: Any,
    design: "np.ndarray",
    codes: "np.ndarray",
    free_count: int,
    blocked: "np.ndarray",
    index_map: list[int],
    predictors: int,
    level_count: int,
) -> "np.ndarray":
    """Stata's ``vce(robust)`` for ``mlogit``, in the full Stata layout.

    MEASURED against ``mlogit rep78 price, vce(robust)``: all eight free standard errors match when
    the score is built against Stata's base (rep78 = 3) and the factor is ``n/(n-1)``. Using
    statsmodels' default base produced one matching block and three wrong ones, which is what
    pinpointed the base as the culprit rather than the factor.
    """

    observations = design.shape[0]
    scores = _mlogit_free_scores(result, design, codes, free_count, predictors)
    meat = scores.T @ scores
    return _mlogit_embed(
        blocked,
        index_map,
        level_count,
        predictors,
        meat,
        # MEASURED: n/(n-1), not n/(n-k).
        observations / (observations - 1.0),
    )


def _mlogit_cluster_covariance(
    result: Any,
    design: "np.ndarray",
    codes: "np.ndarray",
    free_count: int,
    blocked: "np.ndarray",
    index_map: list[int],
    predictors: int,
    level_count: int,
    groups: "np.ndarray",
) -> "np.ndarray":
    """Stata's ``vce(cluster g)`` for ``mlogit``, in the full Stata layout.

        ``meat = sum_g S_g S_g'``,  ``S_g = sum_{i in g} s_i``
        ``V    = B meat B * G/(G-1)``

    THE FACTOR IS MEASURED, NOT ASSUMED (this repo's error.md #37/#38 discipline: a factor that is
    plausible on paper still has to be solved for).  Method: rebuild the raw sandwich
    ``B meat B`` at Stata's OWN ``e(b)`` and solve for the scalar each PRINTED standard error
    implies, ``implied = (se_stata / se_raw)**2``.

    ``mlogit rep78 price, vce(cluster g)`` on the 69-row ``auto`` sample (rep78 has levels 1..5,
    base 3, and 8 free coefficients), three different groupings:

    ======  =================================================  ===============
    groups  implied factor, one entry per free SE               equals
    ======  =================================================  ===============
    ``g5``  ``1.25 1.25 1.25 1.25 1.25 1.25 1.25 1.25``         ``G/(G-1)=5/4``
    ``g7``  ``1.166666667`` x 8                                 ``G/(G-1)=7/6``
    ``g3``  ``1.5`` x 8                                         ``G/(G-1)=3/2``
    ======  =================================================  ===============

    Two things make that a measurement rather than a fit to one point: the implied factor is
    CONSTANT across all eight coefficients (a formula error would make it vary, as it did when the
    probe's probabilities were wrong), and it TRACKS G, which no n-based factor can.

    The rejected candidates, as RELATIVE ERRORS in the standard errors they produce:

    ==========================  =========  =========  =========
    factor                      G=5        G=7        G=3
    ==========================  =========  =========  =========
    ``G/(G-1)``                 ~1e-12     ~1e-12     ~1e-12
    ``G/(G-1) * n/(n-1)``       +0.7%      +0.7%      +0.7%
    ``n/(n-1)``                 -9.9%      -6.7%      -17.8%
    ``n/(n-k)``                 -4.9%      -1.5%      -13.2%
    ==========================  =========  =========  =========

    So there is **no** ``n/(n-1)`` on top, unlike ``vce(robust)`` above -- the same asymmetry
    NB1's ``_nb1_robust_covariance`` documents, and the reason the textbook ``(N-1)/(N-K)`` CR1
    factor must not be reused here.

    The FULL ``e(V)`` (not only its diagonal) was compared elementwise on a 35-cluster grouping:
    the free block agrees with Stata's ``e(V)`` to 7.2e-08 relative, and Stata's printed
    ``Wald chi2(4) = 4.551735140885328`` comes back as 4.551734795697691 (7.6e-08 low).  That
    residual is the INPUT, not the formula: substituting Stata's own ``b`` and ``e(V)`` into the
    same ``b_s' V_ss^-1 b_s`` reproduces 4.551735140885327 exactly, and our ``b`` alone moves the
    statistic by 7.6e-08 -- the same size as the covariance discrepancy.  The two rejected factors
    are 9.9% and 0.7% out, so the residual cannot be hiding a factor error.
    """

    observations = design.shape[0]
    if groups.size != observations:
        raise ConsistencyError(
            f"mlogit: cov_kwds['groups'] has {groups.size} entries but the model has "
            f"{observations} observations"
        )
    scores = _mlogit_free_scores(result, design, codes, free_count, predictors)
    meat, n_groups = _cluster_meat(scores, groups)
    if n_groups < 2:
        # A single cluster leaves nothing to estimate the variance FROM: G/(G-1) is a division by
        # zero and the meat is rank one. Refused explicitly instead of producing inf/NaN SEs.
        raise ConsistencyError(
            "mlogit: cov_type='cluster' needs at least two clusters; the grouping variable has "
            f"{n_groups}. Stata refuses `vce(cluster g)` in the same situation."
        )
    return _mlogit_embed(
        blocked,
        index_map,
        level_count,
        predictors,
        meat,
        # MEASURED: G/(G-1) ALONE -- see this function's docstring for the numbers.
        n_groups / float(n_groups - 1.0),
    )


# --------------------------------------------------------------- VCE helpers
def _cluster_groups(cov_kwds: Mapping[str, Any]) -> np.ndarray:
    """Pull the cluster id out of ``cov_kwds`` or explain how to pass it.

    Delegates the LOOKUP to the shared accessor, which accepts ``groups``/``clusters``/``cluster``.
    Reading ``dict.get("groups")`` here meant this family rejected the other two spellings even
    though the rest of the package accepted them (``tests/test_cluster_key_is_uniform.py`` is the
    regression test for exactly that inconsistency: a caller passing ``clusters`` got a working
    VCE from ``IV2SLS`` and an error from every ML family).

    The error still names the documented spelling FIRST, because that is what the docs and the
    other estimators use; the aliases are mentioned so a caller who wrote one of them is not left
    wondering whether the option exists at all.
    """

    from westata.vce.dispatch import cluster_labels_from_kwds

    groups = cluster_labels_from_kwds(dict(cov_kwds or {}))
    if groups is None:
        # The message answers the two questions a caller actually has: HOW to supply the id
        # (with the aliases, so a caller who wrote `clusters` is not left guessing), and WHAT
        # to do if there is no grouping at all -- "fall back to the unclustered VCEs". Naming
        # the fallbacks makes this actionable rather than merely a refusal.
        raise ValueError(
            "cov_type='cluster' requires the cluster id in cov_kwds, e.g. "
            "cov_kwds={'groups': <cluster id>} ('clusters'/'cluster' are accepted aliases). "
            "Without a grouping, use cov_type='nonrobust' or cov_type='robust'."
        )
    values = np.asarray(groups).reshape(-1)
    if values.size == 0:
        raise ValueError("cov_kwds['groups'] is empty")
    return values


def _cluster_label_name_from_kwds(cov_kwds: Mapping[str, Any]) -> str:
    """The cluster VARIABLE's name, for Stata's "(adjusted for G clusters in <var>)" note.

    Read from the object the caller passed, before ``_cluster_groups`` flattens it: a DataFrame
    column keeps its name in ``Series.name`` and a one-column DataFrame in ``columns``. A bare
    array has no name, so the empty string comes back and the renderer prints the count-only
    form -- better than inventing a variable name the caller never wrote.
    """

    for key in ("groups", "clusters", "cluster"):
        value = dict(cov_kwds or {}).get(key)
        if value is None:
            continue
        if isinstance(value, pd.DataFrame):
            if value.shape[1] == 1:
                return str(value.columns[0])
            return ""
        name = getattr(value, "name", None)
        if name is not None:
            return str(name)
        return ""
    return ""


def _sandwich(bread: np.ndarray, meat: np.ndarray, factor: float) -> np.ndarray:
    """``factor * bread @ meat @ bread``, symmetrised for downstream use."""

    value = factor * (bread @ meat @ bread)
    return (value + value.T) / 2.0


def _cluster_meat(score: np.ndarray, groups: np.ndarray) -> tuple[np.ndarray, int]:
    """``sum_g (sum_{i in g} s_i)(sum_{i in g} s_i)'`` together with ``G``."""

    labels = np.unique(groups)
    meat = np.zeros((score.shape[1], score.shape[1]))
    for value in labels:
        total = score[groups == value].sum(axis=0)
        meat += np.outer(total, total)
    return meat, int(labels.size)


def _observed_information(model: Any, params: np.ndarray) -> np.ndarray:
    return -np.asarray(model.hessian(params), dtype=float)


def _vce_from_derivatives(
    bread: np.ndarray,
    score: np.ndarray,
    kind: str,
    groups: np.ndarray | None,
) -> np.ndarray:
    """Assemble the covariance matrix from ``bread`` and the score.

    ``kind`` is one of ``nonrobust``, ``robust``, ``HC0``, ``HC1``, ``cluster``.
    """

    kind = kind.lower()
    if kind == "nonrobust":
        return (bread + bread.T) / 2.0

    n_obs, n_params = score.shape
    if kind in ("hc0", "hc1"):
        factor = 1.0 if kind == "hc0" else n_obs / float(n_obs - n_params)
        return _sandwich(bread, score.T @ score, factor)
    if kind == "robust":
        return _sandwich(bread, score.T @ score, n_obs / float(n_obs - 1.0))
    if kind == "opg":
        # OPG IS THE INVERSE OF THE OUTER PRODUCT OF GRADIENTS -- NOT a sandwich around it.
        #
        # This is the whole difference, and it is easy to miss because "outer product of gradients"
        # names the MEAT in every other VCE. Here the matrix IS the variance estimate:
        #
        #       V_opg = (sum_i s_i s_i')^{-1}
        #
        # MEASURED on StataNow 19.5 (`logit y x`, 400 rows, Stata's order is (x, _cons)):
        #   oim     se = 0.1228859964,   0.1068823169
        #   robust  se = 0.1308673578,   0.1061954349
        #   OPG     se = 0.1159618909,   0.1080107371
        # and `inv(S'S)` reproduces the OPG column to 1e-10: 0.1159618909, 0.1080107372.
        #
        # The SANDWICH form `B (S'S) B` -- what a textbook calls the OPG estimator -- gives
        # 0.13070367 for the slope and 0.10606261 for the constant: LARGER on one, SMALLER on the
        # other. That opposite-direction signature is what proved it was not a scaling factor and
        # pointed at the structure being different rather than the constant.
        #
        # Note `bread` is deliberately unused here: Stata does not sandwich this one.
        try:
            return np.linalg.inv(score.T @ score)
        except np.linalg.LinAlgError:
            raise ConsistencyError(
                "vce(opg): the outer product of gradients is singular, so it has no inverse and "
                "the OPG variance does not exist; a regressor is probably collinear or perfectly "
                "predicted"
            ) from None
    if kind == "cluster":
        if groups is None:  # pragma: no cover - callers validate first
            raise ValueError("cov_type='cluster' requires cov_kwds={'groups': ...}")
        meat, n_groups = _cluster_meat(score, groups)
        if n_groups < 2:
            raise ConsistencyError(
                "cov_type='cluster' needs at least two clusters; the grouping "
                f"variable has {n_groups}"
            )
        # Stata's ml vce(cluster g) carries G/(G-1) only -- deliberately no
        # (N-1)/(N-K), which is what regress's CR1 adds.
        return _sandwich(bread, meat, n_groups / float(n_groups - 1.0))
    raise ValueError(f"unsupported cov_type {kind!r}")  # pragma: no cover


def _inverse_information(information: np.ndarray, command: str) -> np.ndarray:
    try:
        return np.linalg.inv(information)
    except np.linalg.LinAlgError:
        raise ConvergenceError(
            f"{command}: the observed information matrix is singular, so the "
            "covariance matrix is not defined; this normally means the model is "
            "not identified (perfect separation, a collinear regressor, or "
            "unidentified cut points)"
        ) from None


# --------------------------------------------------------------- Wald helpers
def _wald_statistic(
    params: np.ndarray, cov: np.ndarray, positions: list[int]
) -> float:
    """``b_s' V_ss^-1 b_s`` over ``positions`` (NaN when empty)."""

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


def _slope_positions(names: list[str]) -> list[int]:
    """Delegate to the shared rule (R6.1); pass only the family differences."""

    return slope_positions(names)


def _ml_vce_label(cov_type: Any) -> str:
    """``e(vce)`` for the ML families -- the lowercase token.

    Delegates to the shared helper in ``linear`` with ``ml=True`` so the ML default is
    ``oim`` rather than ``ols``.  Imported locally because ``linear`` imports from this
    module's siblings.
    """

    from westata.estimators.linear import _stata_vce_label

    return _stata_vce_label(cov_type, ml=True)


def _ml_vcetype_label(cov_type: Any) -> str:
    """``e(vcetype)`` for the ML families -- the capitalised display title (``"OIM"``)."""

    from westata.estimators.linear import _stata_vcetype_label

    return _stata_vcetype_label(cov_type, ml=True)


def _command_predict_program(command: str) -> str:
    """``e(predict)`` -- the program that answers ``predict`` for this command.

    Transcribed from each ado.  Note two names are TRUNCATED to Stata's 8-character
    limit for program names, which is easy to get wrong by guessing:

    ============  ===============  ===============================
    command       ``e(predict)``   ado line
    ============  ===============  ===============================
    ``logit``     ``logit_p``      ``logit.ado:266``
    ``probit``    ``probit_p``     ``probit.ado:258``
    ``poisson``   ``poisso_p``     ``poisson.ado`` (NOT poisson_p)
    ``nbreg``     ``nbreg_p``      ``nbreg.ado``
    ``ologit``    ``ologit_p``     ``ologit.ado``
    ``oprobit``   ``oprobi_p``     ``oprobit.ado`` (NOT oprobit_p)
    ============  ===============  ===============================

    An unknown command gets the empty string rather than a name built by appending ``_p``,
    because that construction produces the wrong answer for exactly the two commands above.
    """

    programs = {
        "logit": "logit_p",
        "logistic": "logit_p",
        "probit": "probit_p",
        "dprobit": "probit_p",
        "poisson": "poisso_p",
        "nbreg": "nbreg_p",
        "ologit": "ologit_p",
        "oprobit": "oprobi_p",
    }
    return programs.get(command.strip().lower(), "")


def _command_title(command: str) -> str:
    """``e(title)`` per command, from whichever route its ado uses.

    ``logit.ado:253`` / ``probit.ado:252`` set it with a literal ``ereturn local title``;
    ``poisson.ado:241`` hands it to ``ml`` as ``title(Poisson regression)``.  Either way
    Stata ends up with the same macro, and ``*.sthlp`` documents ``e(title)`` for all
    three -- so the value is recorded here regardless of how the ado supplies it.

    An unknown command gets the empty string, which is Stata's "set but blank" form rather
    than a guess.
    """

    titles = {
        "logit": "Logistic regression",
        "logistic": "Logistic regression",
        "probit": "Probit regression",
        "dprobit": "Probit regression",
        "poisson": "Poisson regression",
        # ``nbreg.ado:71``: ``local title "Negative binomial regression"``, handed to
        # ``ml`` as ``title(`title')`` at ``nbreg.ado:352`` -- the same indirect route
        # poisson uses, so its ado has no ``ereturn local title`` either.
        "nbreg": "Negative binomial regression",
        # ``ologit.ado:270`` / ``oprobit.ado:267`` -- set DIRECTLY with
        # ``ereturn local title``, unlike the two above.
        "ologit": "Ordered logistic regression",
        "oprobit": "Ordered probit regression",
        # ``zip.sthlp:25``, ``zinb.sthlp:25``, ``ztp.sthlp``: the banner each command
        # prints. Verified against the help files rather than inferred from the name --
        # ``zinb`` has no ``ereturn local title`` in its ado, so the sthlp header is the
        # authority.
        "zip": "Zero-inflated Poisson regression",
        "zinb": "Zero-inflated negative binomial regression",
        "ztp": "Zero-truncated Poisson regression",
        "tnbreg": "Truncated negative binomial regression",
    }
    return titles.get(command.strip().lower(), "")


def _iteration_count(result: Any) -> float:
    """``e(ic)`` -- the number of iterations the optimizer took (``logit.sthlp:257``).

    Stata counts iterations, not parameters.  The backend records how many it ran in
    ``mle_retvals["iterations"]``; where that is unavailable the value is missing rather
    than invented, because a wrong iteration count is worse than an absent one.
    """

    retvals = getattr(result, "mle_retvals", None)
    if isinstance(retvals, dict) and "iterations" in retvals:
        try:
            return float(retvals["iterations"])
        except (TypeError, ValueError):
            return float("nan")
    return float("nan")


def _gradient_vector_removed() -> None:  # pragma: no cover
    """``e(gradient)`` was attempted and withdrawn -- see this module's notes.

    ``logit.sthlp:291`` documents ``e(gradient)`` as "gradient vector".  The obvious
    construction is the score summed over observations, i.e. ``sum_i (y_i - mu_i) x_i``,
    which is zero at the reported estimate.

    An implementation was written and produced values of order 100 instead of 0, which
    means the arrays it reached (``fittedvalues``/``endog`` on the backend result) are not
    the estimation-sample probability and response in the order assumed.  Rather than ship
    a key whose values cannot be checked, it was withdrawn; ``e(offset)`` is the part of
    that block that could be added safely.
    """

    return None


def _chi2_pvalue(statistic: float, df: int) -> float:
    from scipy import stats

    if not np.isfinite(statistic) or df <= 0:
        return float("nan")
    return float(stats.chi2.sf(statistic, df))


def _richardson_hessian(
    loglike: Any, params: np.ndarray, *, step: float = 4e-4, ratio: float = 2.0
) -> np.ndarray:
    """Hessian of ``loglike`` by one Richardson extrapolation of central differences.

    Plain finite differences here are the accuracy floor.  The statsmodels
    ``GenericLikelihoodModel`` used by :mod:`westata.estimators.counts` has no
    analytic Hessian, and ``approx_hess``'s single central difference leaves the
    count model's ``e(V)`` about 2e-4 (zip), 4e-7 (ztp) away from Stata --
    C tier, on a quantity the BRIEF wants at 1e-9.  Cancelling the leading
    ``h^2`` term::

        H(h) = H + c h^2 + O(h^4)
        H    = (ratio^2 H(h/ratio) - H(h)) / (ratio^2 - 1)

    takes zip to ~1e-7 and ztp to ~2e-8.  The step is deliberately *large*
    (4e-4): the truncation error falls with h while the round-off error grows as
    eps/h^2, and at 1e-4 the round-off already dominates (measured: 6e-6 vs
    1e-7).  This is a numerical fallback, not a claim of analytic accuracy --
    see ``FIXES.md`` for the residual and its cause.
    """

    from statsmodels.tools.numdiff import approx_hess

    coarse = approx_hess(params, loglike, epsilon=step)
    fine = approx_hess(params, loglike, epsilon=step / ratio)
    squared = ratio**2
    hessian = (squared * fine - coarse) / (squared - 1.0)
    return (hessian + hessian.T) / 2.0


def _model_test(
    params: np.ndarray,
    cov: np.ndarray,
    names: list[str],
    llf: float,
    ll_null: float,
    robust: bool,
) -> tuple[str, float, int]:
    """Return ``(chi2type, statistic, df)`` for Stata's printed model test.

    ``robust`` stands for "not the observed information", which is exactly when
    Stata switches the printed test from ``LR chi2`` to ``Wald chi2``.
    """

    positions = _slope_positions(names)
    if robust:
        return "Wald", _wald_statistic(params, cov, positions), len(positions)
    if not np.isfinite(ll_null):
        return "LR", float("nan"), len(positions)
    statistic = 2.0 * (llf - ll_null)
    # A likelihood-ratio statistic cannot be negative: it would mean the
    # restricted model fits better than the unrestricted one, which only happens
    # when the numerical optimum is not the true maximum.  Stata clamps this
    # rather than printing a negative chi-square -- ``nbreg.ado:378-384``
    # reports ``chi2_c = 0`` when ``e(ll) < e(ll_c)``.  The same guard belongs
    # here, and it is what catches a non-converged backend instead of letting a
    # negative statistic through to ``e(chi2)``.
    if statistic < 0.0:
        return "LR", 0.0, len(positions)
    return "LR", statistic, len(positions)


_DiscreteT = TypeVar("_DiscreteT", bound="_DiscreteBase")


#: Resampling cov_types Stata accepts for these commands but this package cannot provide: they need the
#: ESTIMATION FRAME to refit from, and a nonlinear fit works from a design matrix.
_RESAMPLING_COV = {"jackknife", "bootstrap"}


class _DiscreteBase:
    """Shared plumbing for statsmodels-backed ML estimators."""

    _stata_command = ""
    _model_name = ""
    #: statsmodels optimiser.  ``newton`` matches Stata's ml default and is
    #: fastest for logit/probit, but ``nbreg`` needs a quasi-Newton method
    #: because its alpha parameter makes the Newton step diverge from a
    #: Poisson start.
    _optimizer = "newton"
    _bfgs_gtol = 1e-7
    #: Number of auxiliary (non-regressor) parameters, reported as ``e(k_aux)``
    #: and excluded from ``e(df_m)``.
    _aux_count = 0
    #: Whether ``freq_weights`` is implemented. False unless a subclass opts in, so an unsupported model
    #: refuses a weighted call instead of quietly fitting unweighted.
    _supports_freq_weights = False
    #: Whether Stata accepts ``aweight`` for this command. False for the whole family except
    #: ologit/oprobit: MEASURED on StataNow 19.5, `logit y x [aw=w]` raises r(101) while
    #: `ologit y x [aw=w]` fits (e(wtype) = "aweight").
    _accepts_aweight = False

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        param_names: list[str] | None = None,
        freq_weights: Any = None,
        exposure: Any = None,
        offset: Any = None,
    ) -> None:
        self._y = np.asarray(endog, dtype=float).reshape(-1)
        X = np.asarray(exog, dtype=float)
        if X.ndim == 1:
            X = X.reshape(-1, 1)
        self._X = X
        self._param_names = (
            list(param_names)
            if param_names is not None
            else [f"x{i}" for i in range(X.shape[1])]
        )
        if len(self._param_names) != X.shape[1]:
            raise ValueError(
                f"param_names has {len(self._param_names)} entries but exog has "
                f"{X.shape[1]} columns"
            )
        #: Estimation-sample covariates, retained for margins(over=...).
        # Stata's `exposure(varname)` / `offset(varname)`. An exposure contributes
        # ln(exposure) to the linear predictor, which is statsmodels' `exposure=` argument.
        # These stay as ATTRIBUTES rather than constructor-only state so a subclass with its own
        # `__init__` still supports them: `from_formula` sets them after construction.
        self._exposure = _check_offset_like(exposure, self._y.size, "exposure")
        self._offset = _check_offset_like(offset, self._y.size, "offset")
        if self._exposure is not None and self._offset is not None:
            raise ConsistencyError(
                f"{self._stata_command}: exposure() and offset() are alternatives in Stata "
                "and cannot be given together"
            )
        self._model_data: pd.DataFrame | None = None
        #: Frequency weights, or None. Stata's fweight for these commands means each observation counts
        #: that many times -- which is the one place in this package where fweight IS replication. Note
        #: the contrast with `qreg`, whose fweight is scale-invariant and does NOT correspond to row
        #: expansion (GAP_REGISTER 8.18); assuming otherwise there cost a whole bootstrap.
        self._freq_weights = (
            None if freq_weights is None else np.asarray(freq_weights, dtype=float).reshape(-1)
        )

    def _count_data_notes(self) -> list[str]:
        """Stata's deterministic notes when a COUNT model gets a non-count response.

        Unlike the ML iteration log these are DATA-DRIVEN, so they reproduce exactly. Measured on
        StataNow 19.5 with a uniform(1,5) dependent variable:

            poisson y x
              note: noncount dependent variable encountered; if you are fitting an
                    exponential-mean model, consider using robust standard errors.

            nbreg y x
              note: you are responsible for interpretation of non-count dep. variable

        Stata's check is ``capture assert y == int(y)`` (nbreg.ado:178, poisson.ado), i.e. any
        non-integer value in the estimation sample triggers it. The poisson second line is indented
        six spaces. Only the two count commands emit one; logit/probit and zip/zinb do not.
        """

        command = str(self._stata_command or "").lower()
        if command not in ("poisson", "nbreg"):
            return []
        values = np.asarray(self._y, dtype=float).reshape(-1)
        finite = values[np.isfinite(values)]
        if not finite.size or np.all(finite == np.floor(finite)):
            return []
        if command == "poisson":
            return [
                "note: noncount dependent variable encountered; if you are fitting an",
                "      exponential-mean model, consider using robust standard errors.",
            ]
        return ["note: you are responsible for interpretation of non-count dep. variable"]

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        subset: Any = None,
        freq_weights: str | None = None,
        weight_type: str | None = None,
        pweight: str | None = None,
        exposure: Any = None,
        offset: Any = None,
        baseoutcome: Any = None,
    ) -> "_DiscreteT":
        """Build a discrete-choice model from a patsy formula (Stata syntax).

        Parameters
        ----------
        formula : str
            patsy formula such as ``"y ~ x1 + x2"``; a constant is added.
        data : pandas.DataFrame
            Estimation data; the full frame survives ``subset`` for Stata's
            ``estat classification, all``.
        subset : any, optional
            Row selector restricting fitting only (Stata ``if``/``in``).
        freq_weights : str or None, optional
            Name of a frequency, importance or analytic weight column
            (Stata ``[fw]``/``[iw]``/``[aw]``).
        weight_type : {'fweight', 'iweight', 'aweight'} or None, optional
            Kind of ``freq_weights``. Enum source:
            ``westata.data.weights.WEIGHT_TYPES``; the supported subset
            depends on the model (e.g. ordered models accept fweight).
        pweight : str or None, optional
            Name of a sampling-weight column (Stata ``[pw]``).
        exposure : any, optional
            Log-exposure variable (Stata ``exposure()``).
        offset : any, optional
            Known linear-index offset (Stata ``offset()``).
        baseoutcome : any, optional
            Base outcome for ``mlogit`` (Stata ``base()``).

        Returns
        -------
        _DiscreteT
            A model ready for :meth:`fit`.

        Notes
        -----
        Mirrors the Stata discrete-command syntax. ``subset`` restricts
        fitting only, matching Stata's ``if``: ``estat classification`` and
        ``, all`` differ as measured on StataNow 19.5 (66.539924 vs 66.296296).

        Examples
        --------
        Pseudocode (not executed)::

            model = Logit.from_formula("y ~ x1 + x2", data)
            model.fit()  # Stata: logit y x1 x2
        """
        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            # THE FULL FRAME MUST SURVIVE `subset`. Stata's `if` restricts FITTING only; the
            # dataset itself stays whole, which is what `estat classification, all` scores.
            # MEASURED on StataNow 19.5 with `if x2 > -2` (246 of 270 usable rows):
            #   estat classification         P_corr 66.539924
            #   estat classification, all    P_corr 66.296296
            # Keeping only the filtered rows made the two identical, so the option could not
            # work at all.
            _source_data = data
            data = data.loc[subset]
        # THE CALLER'S LABELS ARE KEPT ASIDE BEFORE THE RESET. Resetting is required for the positional indexing that
        # build_design returns, but it renumbers the rows and destroys the link from a residual back to its source row --
        # which is what Stata's e(sample) preserves. Used when the estimation frame is recorded below.
        _original_index = data.index
        data = data.reset_index(drop=True)

        X, names, kept_index = build_design(formula, data)
        lhs = formula.split("~", 1)[0].strip()
        if lhs not in data.columns:
            raise ConsistencyError(
                f"{cls._stata_command}: left-hand side must be a plain column "
                f"name, got {lhs!r}"
            )
        y = data.loc[kept_index, lhs].to_numpy(dtype=float)
        weights = None
        if freq_weights is not None:
            if not cls._supports_freq_weights:
                raise ConsistencyError(
                    f"{cls._stata_command}: frequency weights are not implemented for this model. "
                    "Fitting unweighted and returning it under a weighted call would report numbers for "
                    "the wrong sample."
                )
            # ``freq_weights`` is a COLUMN NAME here, not an array. Passing the array is a
            # natural mistake -- the array-based constructor takes one -- and without this check
            # it surfaced as `TypeError: unhashable type: 'numpy.ndarray'` from a dict lookup
            # three lines down, which names neither the argument nor the expected type. That
            # error is how a fit came to be silently run on 24 unweighted rows in round 116
            # while a formula that looked correct was reported.
            if not isinstance(freq_weights, str):
                raise ConsistencyError(
                    f"{cls._stata_command}: freq_weights must be the NAME of a column, not a "
                    f"{type(freq_weights).__name__}. The formula interface looks the column up in "
                    "the data it was given; pass e.g. freq_weights='freq'. (The array-based "
                    f"constructor '{cls.__name__}(...)' is the one that takes the values.)"
                )
            if freq_weights not in data.columns:
                raise ConsistencyError(
                    f"{cls._stata_command}: freq_weights names {freq_weights!r}, which is not a column"
                )
            weights = data.loc[kept_index, freq_weights].to_numpy(dtype=float)
            if np.any(weights < 0):
                raise ConsistencyError(
                    f"{cls._stata_command}: frequency weights must be non-negative"
                )
        # `exposure`/`offset` are column NAMES (Stata's `varname`) or arrays; a name is resolved on
        # the rows the design kept, so a dropped row cannot shift it.
        _exposure = _resolve_offset_like(exposure, data, kept_index, "exposure")
        _offset = _resolve_offset_like(offset, data, kept_index, "offset")
        if weights is None:
            model = cls(y, X, param_names=names)
        else:
            model = cls(y, X, param_names=names, freq_weights=weights)
        # THE ESTIMATION FRAME, kept for the resampling VCEs. A jackknife or bootstrap has to REFIT the
        # model on resampled data, which needs the formula and the frame rather than the design matrix.
        # Stored here rather than reconstructed, because reconstructing it from X would lose the factor
        # expansion and the row correspondence.
        model._resampling_frame = data
        model._resampling_formula = formula
        model._resampling_kwargs = {
            "subset": subset,
            "freq_weights": freq_weights,
            "weight_type": weight_type,
            "pweight": pweight,
            "exposure": exposure,
            "offset": offset,
        }
        # Assigned AFTER construction so a subclass with its own `__init__` needs no new parameter.
        # Every estimator shares this from_formula, so the option reaches all of them at once.
        # `baseoutcome(#)` -- mlogit only. Stata's default base is the MODE of the outcome
        # (MEASURED: `mlogit rep78 price` picks level 3 on the auto data, the most frequent one), and
        # the option simply overrides which level is normalised to zero. MEASURED on StataNow 19.5:
        # `mlogit y x1 x2, baseoutcome(2)` moves the base to 2, the 2-block becomes the all-zero
        # block, `e(baseoutcome)` reports 2, and every other coefficient is re-expressed RELATIVE to
        # 2 -- so the estimates are not the default ones relabelled, they are a different
        # parameterisation of the same likelihood (same e(ll), different e(b)).
        if baseoutcome is not None:
            if not getattr(cls, "_is_multinomial", False):
                raise ConsistencyError(
                    f"{cls._stata_command}: baseoutcome() selects which level of the outcome is "
                    "normalised to zero, which only mlogit does; it is not an option of this command"
                )
            present = np.unique(model._y)
            requested = float(baseoutcome)
            if not np.any(np.isclose(present, requested)):
                raise ConsistencyError(
                    f"{cls._stata_command}: baseoutcome({baseoutcome}) names a level the outcome "
                    f"does not take; the levels are {sorted(float(value) for value in present)}"
                )
            model._base_category = requested
        model._exposure = _check_offset_like(_exposure, model._y.size, "exposure")
        model._offset = _check_offset_like(_offset, model._y.size, "offset")
        if model._exposure is not None and model._offset is not None:
            raise ConsistencyError(
                f"{cls._stata_command}: exposure() and offset() are alternatives in Stata "
                "and cannot be given together"
            )
        # ``e(offset)`` is ONE macro covering both options, and an exposure is stored as
        # ``ln(<name>)`` because the log is what enters the predictor.  MEASURED on StataNow 19.5:
        #   `poisson y x, offset(off)`    -> e(offset) = "off"
        #   `poisson y x, exposure(expo)` -> e(offset) = "ln(expo)"
        #   `poisson y x`                 -> the macro is ABSENT
        model._westata_offset_name = ""
        if model._offset is not None and isinstance(offset, str):
            model._westata_offset_name = offset
        elif model._exposure is not None and isinstance(exposure, str):
            model._westata_offset_name = f"ln({exposure})"
        # IWEIGHT REPORTS THE ORIGINAL ROW COUNT. MEASURED: `logit foreign price [iw=w]` and
        # `[fw=w]` give IDENTICAL estimates and standard errors, but iweight stores e(N) = 74 (the
        # rows supplied) while fweight stores 147 (the weight total). So the expansion is right for
        # the arithmetic and only the reported N differs.
        model._weight_type = None
        model._unexpanded_nobs = None
        model._aweight = None
        if weights is not None:
            requested = "fweight" if weight_type is None else str(weight_type).strip().lower()
            if requested in ("aweight", "analytic"):
                # ologit/oprobit are the ONLY discrete models here that take an aweight; MEASURED
                # on StataNow 19.5, `ologit y x [aw=w]` succeeds (N = 300, e(wtype) = "aweight")
                # while `logit y x [aw=w]` raises r(101). See `_accepts_aweight`.
                if not cls._accepts_aweight:
                    raise ConsistencyError(
                        f"{cls._stata_command}: Stata rejects aweight here (r(101) 'aweights not "
                        "allowed'), so it is not offered."
                    )
                # AWEIGHT = FREQUENCY WEIGHT SCALED TO MEAN ONE. MEASURED (300 rows, w summing to
                # 900 so mean(w) = 3): the coefficients are identical to `[fw=w]`, the
                # log-likelihood is ll_fw / mean(w) to the last bit (-837.1967048337597 / 3 =
                # -279.0655682779199), and e(V) is V_fw * mean(w) (ratio exactly 3.0 on every
                # diagonal entry) -- while e(N) stays at the ROW count, 300, not the weight total.
                # So the scaled weights multiply the likelihood and e(N) is not touched.
                total = float(np.sum(weights))
                if total <= 0.0:
                    raise ConsistencyError(
                        f"{cls._stata_command}: aweights sum to zero, so the mean-one scaling "
                        "Stata applies cannot be formed"
                    )
                model._aweight = np.asarray(weights, dtype=float) * (
                    float(weights.size) / total
                )
                model._weight_type = "aweight"
                model._unexpanded_nobs = int(np.asarray(y).size)
            elif requested in ("iweight", "importance"):
                model._weight_type = "iweight"
                model._unexpanded_nobs = int(np.asarray(y).size)
            elif requested in ("fweight", "freq"):
                model._weight_type = "fweight"
            else:
                raise ConsistencyError(
                    f"{cls._stata_command}: weight_type must be 'fweight' or 'iweight'; got "
                    f"{weight_type!r}. Stata REJECTS aweight for this command (r(101)), so it is "
                    "not offered."
                )
        # PWEIGHT: sampling weights. MEASURED semantics -- the sample size stays at the rows supplied
        # and the weights enter the LIKELIHOOD, unlike fweight which replicates rows.
        model._pweight = None
        if pweight is not None:
            if freq_weights is not None:
                raise ConsistencyError(
                    f"{cls._stata_command}: fweight and pweight cannot be combined; Stata treats "
                    "them as different estimators"
                )
            if not isinstance(pweight, str):
                raise ConsistencyError(
                    f"{cls._stata_command}: pweight must be the NAME of a column, not "
                    f"{type(pweight).__name__}; pass e.g. pweight='w'"
                )
            if pweight not in data.columns:
                raise ConsistencyError(
                    f"{cls._stata_command}: pweight names {pweight!r}, which is not in the data; "
                    f"columns are {list(data.columns)}"
                )
            values = data.loc[kept_index, pweight].to_numpy(dtype=float)
            if np.any(values <= 0.0):
                raise ConsistencyError(
                    f"{cls._stata_command}: pweight values must be strictly positive"
                )
            model._pweight = values
        # ``e(wexp)`` is the weight EXPRESSION Stata echoes back, column name and all.
        # MEASURED on StataNow 19.5 (`logit y x [fw=w]` / `[iw=w]` / `[pw=w]`): e(wexp) = "= w" for
        # every one of them, and the macro is ABSENT when nothing was weighted. Recorded here
        # because `_stata_scalars` cannot look at a local and the name is only known at this point.
        model._weight_expression = ""
        if weights is not None:
            model._weight_expression = f"= {freq_weights}"
        elif model._pweight is not None:
            model._weight_expression = f"= {pweight}"
        _kept_positions = np.asarray(kept_index, dtype=int)
        _estimation_frame = data.iloc[_kept_positions].copy()
        # PUT THE CALLER'S LABELS BACK so model_data.index names the estimation sample, matching what linear.py does.
        _estimation_frame.index = _original_index[_kept_positions]
        model._model_data = _estimation_frame
        # The UNFILTERED frame, for post-estimation that reaches outside the estimation sample
        # (`estat classification, all`). Set only when a `subset` was actually applied; otherwise the
        # two frames are the same object and keeping a second reference would be misleading.
        model._source_data = (
            _source_data if subset is not None else model._model_data
        )
        #: ``e(depvar)``: ``logit.sthlp:264`` and ``poisson.sthlp:244`` both list
        #: "name of dependent variable".  Also recorded as ``response_name``,
        #: which ``estat summarize`` and ``estat gof`` read (``lfit.ado:120``
        #: prints "Variable: <depvar>").
        model._response_name = lhs
        return model

    # ------------------------------------------------------------------ fit
    def _make_sm_model(self) -> Any:
        raise NotImplementedError

    def _weighted(self, factory: Any) -> Any:
        """Build a statsmodels model on the rows EXPANDED by their frequency weights.

        Stata's ``fweight`` for ``logit``/``probit``/``poisson`` means each observation counts that many
        times, so the faithful implementation is row expansion.

        statsmodels' own ``freq_weights=`` argument is NOT that estimator in this version: measured on the
        same data it gives different coefficients from expansion ([-0.11801, 0.02925] against
        [-0.152591, 0.021677]), and statsmodels warns ``unknown kwargs ['freq_weights']`` through
        ``_check_kwargs``, so it is not a documented path either.

        A helper rather than eight copies of the same call: a subclass that forgot the weights would return
        an UNWEIGHTED estimate under a weighted invocation, with no error to reveal it.
        """

        extra: dict[str, Any] = {}
        exposure_vector = getattr(self, "_exposure", None)
        offset_vector = getattr(self, "_offset", None)
        if exposure_vector is not None:
            extra["exposure"] = exposure_vector
        if offset_vector is not None:
            extra["offset"] = offset_vector

        if self._freq_weights is None:
            return factory(self._y, self._X, **extra)
        rows = self._order_rows()
        # The per-row vectors MUST be repeated too; leaving them full length would pair the wrong
        # exposure with each expanded observation.
        repeated = {key: value[rows] for key, value in extra.items()}
        return factory(self._y[rows], self._X[rows], **repeated)

    def _order_rows(self) -> np.ndarray | None:
        """Row indices for a frequency-weighted fit, or ``None`` when unweighted.

        Stata's ``fweight``/``iweight`` mean "this observation counts that many times", so the
        faithful reproduction is row expansion. One helper for both the backend model and the
        analytic derivatives: an estimator that expanded the model but scored the ORIGINAL rows
        would silently mix a weighted fit with an unweighted likelihood.
        """

        if getattr(self, "_freq_weights", None) is None:
            return None
        values = np.asarray(self._freq_weights, dtype=float)
        if np.any(values < 0.0):
            raise ConsistencyError(
                f"{self._stata_command}: frequency weights must be non-negative"
            )
        counts = np.rint(values).astype(int)
        if np.any(np.abs(values - counts) > 1e-9):
            # ROW EXPANSION CANNOT REPRESENT A FRACTIONAL FREQUENCY WEIGHT, and rounding one would
            # quietly answer a different question. MEASURED on StataNow 19.5: `ologit ord x
            # [fw=w+0.5]` raises r(401) "may not use noninteger frequency weights". Rounding the
            # fixture weights gave N = 1080 and a slope of 1.3949 instead of Stata's refusal.
            # NOTE: an IWEIGHT is NOT validated here -- Stata accepts fractional iweights and does
            # not round them, so that route must go through the weighted likelihood instead
            # (`_fit_with_pweight`), which keeps the fractions intact.
            raise ConsistencyError(
                f"{self._stata_command}: may not use noninteger frequency weights "
                "(Stata raises r(401)); use an iweight or a pweight for fractional weights"
            )
        return np.repeat(np.arange(self._y.size), counts)

    def _expand_groups(self, groups: np.ndarray | None) -> np.ndarray | None:
        """Repeat the cluster labels alongside the frequency-weight row expansion.

        The score is computed on the EXPANDED rows, so the cluster labels must be expanded to
        match or the meat product cannot be formed at all -- MEASURED failure:
        ``IndexError: boolean index did not match indexed array along axis 0; size of axis is 900
        but size of corresponding boolean axis is 300`` on `logit y x [fw=w], vce(cluster g)`.
        Stata's reported ``e(N_clust)`` does not change (the label SET is identical); only each
        row's copies carry their own label. MEASURED (StataNow 19.5): the fweight and iweight
        spellings both store N_clust = 7 while e(N) is 900 and 300.
        """

        if groups is None:
            return None
        rows = self._order_rows()
        if rows is None:
            return groups
        return np.asarray(groups)[rows]

    def _extra_param_names(self, count: int) -> list[str]:
        """Names for backend parameters beyond the regressors.

        Stata ``nbreg`` calls its dispersion parameter ``/lnalpha``; other
        models should override this rather than emit anonymous names.
        """

        return [f"param{i + 1}" for i in range(count)]

    def _rescale_extra_params(
        self,
        params: np.ndarray,
        cov: np.ndarray,
        names: list[str],
    ) -> tuple[np.ndarray, np.ndarray]:
        """Optionally transform backend parameters into Stata's parameterisation.

        The default is the identity.  Subclasses override this when the backend
        estimates the same quantity on a different scale, so that the reported
        *name* and *value* agree.
        """

        return params, cov

    def _fit_default_backend(self, model: Any, maxiter: int) -> Any:
        return self._fit_backend(model, maxiter, 1e-10)

    def _fit_backend(
        self, model: Any, maxiter: int, tol: float
    ) -> Any:
        fit_kwargs: dict[str, Any] = {
            "method": self._optimizer,
            "maxiter": maxiter,
            "disp": 0,
            # The VCE is assembled here, in Stata's conventions: statsmodels'
            # HC0/HC1 factors are not Stata's, and its discrete results reject
            # the cov_kwds that would adjust them.
            "cov_type": "nonrobust",
            "use_t": False,
        }
        if self._optimizer == "newton":
            # Every other optimiser rejects ``tol`` (statsmodels warns, and the
            # keyword is ignored).
            fit_kwargs["tol"] = tol
        else:
            # BFGS stops on the mean score. Numerical derivatives need a
            # looser threshold than models with analytic derivatives.
            fit_kwargs["gtol"] = self._bfgs_gtol
        try:
            return model.fit(**fit_kwargs)
        except np.linalg.LinAlgError:
            # statsmodels 0.15 raises ``LinAlgError("Singular matrix")`` out of
            # the Newton iteration when the Hessian stops being invertible.
            # 0.14 surfaced the same situation as a ``HessianInversionWarning``
            # plus a fitted-but-unconverged result, which `_check_convergence`
            # then turned into the actionable "optimiser did not converge"
            # warning.  Letting the raw numpy exception escape is WORSE than
            # either: it names no command, no parameters and no remedy, and it
            # turned three `zip` tests red on CI only (the failure depends on the
            # installed statsmodels version, not on our data).
            #
            # Retrying with a quasi-Newton optimiser keeps the old contract --
            # always return a result, and let `_check_convergence` decide whether
            # to warn or, under ``strict=True``, raise ``ConvergenceError``.
            # ``bfgs`` is used rather than ``nm`` because it needs no Hessian at
            # all and is the optimiser most count models are already fitted with.
            if self._optimizer != "newton":  # pragma: no cover - defensive
                raise
            fallback = dict(fit_kwargs)
            fallback.pop("tol", None)
            fallback["method"] = "bfgs"
            fallback["gtol"] = 1e-7
            return model.fit(**fallback)

    def _check_convergence(self, result: Any, strict: bool) -> None:
        converged = bool(getattr(result, "mle_retvals", {}).get("converged", True))
        if converged:
            return
        import warnings

        message = (
            f"{self._stata_command}: optimiser did not converge after "
            f"{getattr(result, 'mle_retvals', {}).get('iterations', '?')} "
            "iterations; estimates may be unreliable"
        )
        if strict:
            raise ConvergenceError(message)
        warnings.warn(message, RuntimeWarning, stacklevel=3)

    def _information(self, model: Any, params: np.ndarray) -> np.ndarray:
        """Observed information ``-H`` at ``params``; override for a better one."""

        return _observed_information(model, params)

    def _backend_cov(
        self,
        model: Any,
        params: np.ndarray,
        canonical: str,
        cov_kwds: Mapping[str, Any],
    ) -> np.ndarray:
        """Covariance of the *backend* parameters under ``canonical``.

        Subclasses that estimate in a different parameterisation override this
        and transform the result themselves.
        """

        groups = _cluster_groups(cov_kwds) if canonical == "cluster" else None
        bread = _inverse_information(
            self._information(model, params), self._stata_command
        )
        if canonical == "nonrobust":
            return _vce_from_derivatives(bread, np.empty((0, 0)), canonical, groups)
        score = np.asarray(model.score_obs(params), dtype=float)
        return _vce_from_derivatives(bread, score, canonical, groups)

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        maxiter: int = 500,
        tol: float | None = None,
        strict: bool = False,
        level: float | None = None,
        constraints: Any = None,
        eform: bool = False,
        nolrtest: bool = False,
    ) -> StataResults:
        """Estimate by maximum likelihood.

        Stata option mapping: ``vce(robust)`` resolves to a dedicated ML
        sandwich reported as ``ML_ROBUST`` (scaled by ``n/(n-1)``), NOT HC0/HC1;
        ``vce(oim)`` aliases the default ``nonrobust``; ``eform`` maps ``, eform``
        and ``nolrtest`` suppresses the likelihood-ratio test.

        Parameters
        ----------
        cov_type : {'nonrobust', 'robust', 'HC0', 'HC1', 'cluster', 'opg'} or None, optional
            ``"nonrobust"`` (default), ``"robust"`` (Stata ``vce(robust)``),
            ``"cluster"`` (Stata ``vce(cluster g)``, needs
            ``cov_kwds={"groups": ...}``), or the statsmodels-compatible
            ``"HC0"``/``"HC1"``. ``"oim"`` is an alias of ``"nonrobust"``.
            ``"robust"`` is the ML sandwich (``ML_ROBUST``), not HC0/HC1.
            Enum source: ``westata.estimators.discrete._SUPPORTED_COV``;
            these are the values this family accepts (a narrower set than
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``).
        cov_kwds : mapping or None, optional
            Extra VCE keywords; for ``cov_type='cluster'`` supply ``groups``.
        ssc : any, optional
            Small-sample correction override; accepted for interface parity.
        maxiter : int, default=500
            Maximum optimiser iterations.
        tol : float, optional
            Explicit Newton tolerance. By default binary and Poisson fits follow Stata's
            ML stopping rules. Other Newton fits use 1e-10.
        strict : bool, default=False
            Raise :class:`ConvergenceError` instead of only warning when the
            optimiser fails to converge.
        level : float or None, optional
            Confidence level as a FRACTION (0.95 default), Stata's ``level(#)``. It changes
            only the reported interval; the point estimates and standard errors do not move.
            Per R3.3 it is ``0.95``/``0.99`` where Stata writes ``level(95)``/``level(99)``.
        constraints : any, optional
            Stata's ``constraints()``: expression(s) such as ``["price = 0"]`` or
            ``["a = b", "c = 2"]``. The model is RE-ESTIMATED subject to them, which is what Stata
            does -- it is not a post-hoc Wald test. MEASURED: `logit foreign price,
            constraints(price = 0)` reproduces the intercept-only logit to every printed digit
            (b -0.8602012652, se 0.2543330782, ll -45.0332095570), and stores a zero covariance
            row/column for the constrained coefficient, exactly as Stata prints ``0  (omitted)``.
        eform : bool, default=False
            Report exponentiated coefficients (Stata ``eform``).
        nolrtest : bool, default=False
            Suppress the likelihood-ratio test against the intercept-only model.

        Returns
        -------
        StataResults
            Coefficients, ``bse``, log-likelihood and Stata ``e()`` scalars;
            ``cov_type`` reports the ML label (``ML_ROBUST`` for robust fits).

        Raises
        ------
        ConvergenceError
            On non-convergence when ``strict=True``.

        See Also
        --------
        from_formula : Build the model from a patsy formula.

        Notes
        -----
        Mirrors the Stata discrete ML commands (``logit``, ``probit``,
        ``poisson``, ``nbreg``, ``ologit``, ``mlogit``). ``vce(robust)`` is a
        dedicated ML sandwich, not HC0/HC1; ``vce(oim)`` was measured to give
        the same b/bse as the default. Coefficient-match values above were
        measured against StataNow 19.5.

        Examples
        --------
        Pseudocode (not executed)::

            res = Logit.from_formula("y ~ x", data).fit(cov_type="robust")
            res.params  # Stata: logit y x, vce(robust)
        """

        requested = "nonrobust" if cov_type is None else str(cov_type).strip()
        canonical = self._canonical_cov(requested)
        cov_kwds = dict(cov_kwds or {})
        groups = _cluster_groups(cov_kwds) if canonical == "cluster" else None
        if groups is not None and groups.size != self._y.size:
            raise ConsistencyError(
                f"{self._stata_command}: cov_kwds['groups'] has {groups.size} "
                f"entries but the model has {self._y.size} observations"
            )

        if getattr(self, "_pweight", None) is not None:
            # PWEIGHT: weighted ML with a robust sandwich, NOT row replication. Verified against Stata
            # for logit, probit and poisson to every printed digit in
            # `westata.estimators.weighted`. Refused for any other link so an unsupported family
            # cannot quietly return an unweighted answer.
            return self._fit_with_pweight(requested, maxiter, tol, canonical, cov_kwds)

        if (
            getattr(self, "_weight_type", None) == "iweight"
            and getattr(self, "_pweight_link", None) is not None
        ):
            # IWEIGHT IS NOT ROW REPLICATION EITHER. An iweight reweights observations, so Stata's
            # robust meat is `sum w^2 s s'` with the n/(n-1) factor, while expanding a row w times can
            # only produce `sum w s s'` with the sum(w)/(sum(w)-1) factor. MEASURED on StataNow 19.5
            # (300 rows, w = arange%5+1 so sum(w) = 900):
            #   logit y x [fw=w], vce(robust)  se 0.0775884086 / 0.0686391582
            #   logit y x [iw=w], vce(robust)  se 0.1463074451 / 0.1326067492
            # Expansion returned the fweight numbers for both (1.89x too small on the iweight), and
            # `_order_rows` also ROUNDED a fractional iweight, which Stata accepts unrounded.
            #
            # GATED ON `_pweight_link` because the count extensions (`ztp`/`tpoisson`/`tnbreg`) weight
            # by MULTIPLYING THE LIKELIHOOD through their own `_CountLikelihood`, and that route
            # already reproduces Stata's iweight exactly -- including a variance that does NOT move
            # between fweight and iweight. Sending them here would demand a weighted-likelihood link
            # they do not have and break a correct answer.
            return self._fit_with_pweight(requested, maxiter, tol, canonical, cov_kwds)

        if groups is not None:
            # The score is summed over the frequency-weight EXPANDED rows, so the cluster labels
            # have to be expanded with them. Without this a weighted cluster fit died outright:
            # `IndexError: boolean index did not match indexed array along axis 0; size of axis is
            # 900 but size of corresponding boolean axis is 300` (MEASURED on
            # `logit y x [fw=w], vce(cluster g)`). The label SET is unchanged, so e(N_clust) is
            # unaffected -- Stata stores N_clust = 7 for both the fweight and iweight spellings.
            groups = self._expand_groups(groups)
            if groups is not None:
                cov_kwds["groups"] = groups

        model = self._make_sm_model()
        if tol is None:
            result = self._fit_default_backend(model, maxiter)
            tol = 1e-10  # constrained refits use the generic solver
        else:
            result = self._fit_backend(model, maxiter, tol)
        self._check_convergence(result, strict)

        backend_params = np.asarray(result.params, dtype=float)
        # RESAMPLING VCEs REPLACE THE ANALYTIC MATRIX ENTIRELY, and re-fit the model on resampled
        # frames. `_canonical_cov` has already recorded which kind was asked for.
        _resampling = getattr(self, "_resampling_kind", None)
        if _resampling:
            cov = self._resampling_covariance(_resampling, backend_params)
            self._backend_cov_skipped = True
        cov = (
            cov
            if getattr(self, "_backend_cov_skipped", False)
            else self._backend_cov(model, backend_params, canonical, cov_kwds)
        )
        # Keep the design-matrix names from ``from_formula``; statsmodels'
        # ``exog_names`` is ``const``/``x1``/``x2`` for array-built models and
        # would break ``results.test("mpg")``.
        names = list(self._param_names)
        if len(names) != backend_params.size:
            extras = self._extra_param_names(backend_params.size - len(names))
            names = names + extras
        # THE DELTA-METHOD RESCALING APPLIES ONLY TO THE BACKEND'S COVARIANCE. A resampling VCE
        # (jackknife/bootstrap) is computed from REPLICATES OF THE REPORTED PARAMETERS, which are
        # already on Stata's lnalpha scale -- so it must not be divided by alpha a second time.
        # MEASURED on StataNow 19.5 (`nbreg yc x, vce(jackknife)`, 150 rows): se_x .086416 (exact
        # both ways) but se_lnalpha 1.794458 against 17.14144 here, a ratio of 1/alpha = exp(2.2567)
        # = 9.55. The replicates themselves were CORRECT (their own jackknife SE is 1.7946).
        if getattr(self, "_backend_cov_skipped", False):
            # THE BACKEND'S DISPERSION PARAMETER IS NOT ALWAYS ON THE SAME SCALE. `NegativeBinomial`
            # (statsmodels) estimates ALPHA, so the reported parameter is ln(alpha); the zero-inflated
            # models in counts.py carry `lnalpha` DIRECTLY. MEASURED: nbreg backend -2.2567 needs
            # log() to become -2.2567's reported value ... no: it ESTIMATES alpha .1047 and reports
            # ln(.1047) = -2.2567, while zinb's backend already stores -1.17697719.
            #
            # So the transform is applied only when the value could be an alpha, i.e. when it is
            # POSITIVE and the class is the statsmodels-backed one. A blanket log() clamped zinb's
            # legitimately negative lnalpha to 1e-300 and produced -690.78.
            params = np.asarray(backend_params, dtype=float).copy()
            if "/lnalpha" in names and getattr(self, "_dispersion_is_alpha", False):
                _position = names.index("/lnalpha")
                _value = float(backend_params[_position])
                if _value > 0.0:
                    params[_position] = float(np.log(_value))
        else:
            params, cov = self._rescale_extra_params(backend_params, cov, names)

        if constraints is not None:
            # RESTRICTED RE-ESTIMATION. Stata's constraints() refits subject to Rb = r; it is not a
            # post-hoc test. Measured: `logit foreign price, constraints(price = 0)` reproduces the
            # intercept-only logit exactly (b -0.8602012652, se 0.2543330782, ll -45.0332095570)
            # and stores a zero row/column for the constrained coefficient.
            params, cov, llf = self._fit_with_constraints(
                constraints, backend_params, names, maxiter, tol
            )
        else:
            llf = float(result.llf)
        nobs = int(result.nobs)
        # IWEIGHT reports the ORIGINAL row count as e(N), NOT the weight total: measured,
        # `logit foreign price [iw=w]` stores e(N) = 74 while `[fw=w]` stores 147, with identical
        # estimates. The internal `nobs` must stay at the expanded size because `StataResults`
        # validates the residual length against it, so only the REPORTED e(N) is overridden below.
        _weight_type = getattr(self, "_weight_type", None)
        _reported_n = nobs
        if _weight_type == "iweight" and getattr(self, "_unexpanded_nobs", None):
            _reported_n = int(self._unexpanded_nobs)
        # Published for `_stata_scalars`, which assembles e() and cannot see a local.
        self._reported_nobs = _reported_n

        e = self._stata_scalars(
            result, params, cov, names, llf, nobs, canonical, groups
        )
        if getattr(self, "_dispersion_is_alpha", False) and not _resampling and constraints is None:
            self._adjust_poisson_limit(result, e, cov, names, llf)

        # ``logit.sthlp:264``/``poisson.sthlp:244``: e(depvar) is part of the
        # documented surface, and ``lfit.ado:120`` prints it as "Variable: ...".
        response = getattr(self, "_response_name", None)
        if response:
            e["depvar"] = str(response)

        # VALIDATE `level` THROUGH THE SHARED NORMALISER. This path declares `level` itself, so
        # `_level.add_level_option` deliberately skips wrapping it (its own guard returns the class untouched
        # when the signature already takes `level`). Without this call the value went straight into StataResults,
        # and `level=1.5` was accepted as a 1.5% interval -- a near-zero-width one that Stata rejects with
        # r(198) "level() must be between 10 and 99.99 inclusive". MEASURED on StataNow 19.5.
        from westata._level import normalize_level as _normalize_level

        _level_fraction = _normalize_level(level)
        results = StataResults(
            params=params,
            param_names=names,
            cov=cov,
            level=_level_fraction,
            resid=np.asarray(result.resid_response, dtype=float).reshape(-1),
            fittedvalues=np.asarray(result.predict(), dtype=float).reshape(-1),
            nobs=nobs,
            df_resid=float(nobs),
            df_model=float(e["df_m"]),
            dist="z",
            model_name=self._stata_command,
            cov_type=_cov_type_label(canonical),
            e=e,
            design_matrix=(self._X, list(names)),
            model_data=self._model_data,
        )
        # Stata's `or` / `eform`: report exp(b) under an "Odds ratio" column. MEASURED on StataNow 19.5
        # (`logit yb x, or`): the header becomes "Odds ratio", the estimate AND its standard error are
        # exponentiated while z and P>|z| are unchanged, and the endpoints are exp(b +/- z*se) rather than
        # rebuilt from the transformed centre. `e(b)` itself is unchanged by the option.
        #
        # The renderer already implements that transform behind `result._odds_ratio`; this flag is all it needs.
        # THE HEADER WORD DEPENDS ON THE MODEL, not just on the transform. MEASURED on StataNow 19.5:
        #
        #   logit y x, or      "Odds ratio"   + "Note: _cons estimates baseline odds."
        #   poisson y x, irr   "IRR"          + "Note: _cons estimates baseline incidence rate."
        #   mlogit y x, rr     "RRR"          + "Note: _cons estimates baseline relative risk for each outcome."
        #
        # All three exponentiate the estimate, its standard error and both endpoints and leave z/p alone, so the
        # numbers cannot tell them apart -- only the word and the note can.
        if eform and str(self._stata_command) in ("probit", "oprobit"):
            # STATA REFUSES `or`/`eform` FOR THE PROBIT LINK. MEASURED on StataNow 19.5:
            #   probit ybin x, or      r(198) "option or not allowed"
            #   probit ybin x, eform   r(198) "option eform not allowed"
            # An odds ratio is defined by the logit link; a probit model has none, so there is no quantity to
            # report. Rendering "Odds ratio" on it would name something that does not exist.
            raise UnsupportedError(
                f"{self._stata_command}: `eform` is not available; Stata rejects it for the probit "
                "link (r(198) 'option eform not allowed'). Odds ratios are defined for the logit "
                "link only -- use logit, or report the probit coefficients."
            )
        if eform:
            # `nbreg`/`xtnbreg` ARE COUNT MODELS TOO and Stata labels them `IRR` as well. MEASURED on StataNow 19.5
            # (`nbreg yn x, irr`): header "IRR", closing notes "Estimates are transformed only in the first
            # equation to incidence-rate ratios." and "_cons estimates baseline incidence rate." -- note the
            # HYPHEN in "incidence-rate" there, which differs from the poisson model's unhyphenated wording.
            _command = str(self._stata_command)
            if _command.startswith(("poisson", "nbreg", "xtnbreg", "ztp", "ztnb")):
                results._eform_label = "IRR"
                results._eform_note = "Note: _cons estimates baseline incidence rate."
                if _command.startswith(("nbreg", "xtnbreg", "ztnb")):
                    # The dispersion row is NOT transformed, and Stata says so before the baseline note.
                    results._eform_note = (
                        "Note: Estimates are transformed only in the first equation to "
                        "incidence-rate\n      ratios." + "\n" + results._eform_note
                    )
            elif str(self._stata_command).startswith(("mlogit", "mprobit")):
                results._eform_label = "RRR"
                results._eform_note = (
                    "Note: _cons estimates baseline relative risk for each outcome."
                )
            else:
                results._odds_ratio = True
        if response:
            results.response_name = str(response)
        # The pre-`subset` frame, so `estat classification, all` can score rows outside the
        # estimation sample -- the distinction Stata draws between "the data" and "the sample".
        _source = getattr(self, "_source_data", None)
        if _source is not None:
            results.source_data = _source
        # Post-estimation commands that average over the SAMPLE must expand frequency
        # weights: Stata's ``margins``/``estat clas`` work on the fweight-expanded
        # observation set, not the collapsed rows. Without this the titanic logit was
        # averaged over 24 rows while Stata averaged over 2201, putting every marginal
        # effect 4-5% off (C11-03 in the 0.0.6 gap report).
        if getattr(self, "_freq_weights", None) is not None:
            results.freq_weights = np.asarray(
                self._freq_weights, dtype=float
            ).reshape(-1)
        # THE OFFSET/EXPOSURE VALUES MUST SURVIVE THE FIT. `e(offset)` carries only a NAME
        # ("ln(expo)") and `predict` cannot rebuild the numbers from it, so the default
        # prediction silently omitted the shift -- behaving as `nooffset` always. MEASURED on
        # StataNow 19.5 (200-row Poisson with an exposure): mean(xb) was 0.27522901 where Stata
        # reports 0.3952524, and 0.27522905 in Stata's own nooffset column.
        # Attached as a private attribute rather than an e() macro: Stata publishes the NAME, not
        # the array.
        _shift_parts = []
        if getattr(self, "_offset", None) is not None:
            _shift_parts.append(np.asarray(self._offset, dtype=float).reshape(-1))
        if getattr(self, "_exposure", None) is not None:
            _shift_parts.append(np.log(np.asarray(self._exposure, dtype=float).reshape(-1)))
        if _shift_parts:
            results.offset_values = (
                _shift_parts[0] if len(_shift_parts) == 1 else np.sum(_shift_parts, axis=0)
            )
        _notes = self._count_data_notes()
        if _notes:
            results._stata_notes = _notes
        # ``nbreg ..., nolrtest`` SUPPRESSES THE CLOSING LR LINE ONLY. MEASURED on StataNow 19.5: with the
        # option the coefficients, standard errors and alpha row are byte-identical and only
        # "LR test of alpha=0: chibar2(01) = ..." disappears. The flag rides on e() so the summary renderer reads
        # it the same way it reads every other macro.
        if nolrtest:
            results.e["nolrtest"] = 1.0
        return results

    # ------------------------------------------------------------ housekeeping
    def _weighted_weights(self) -> "np.ndarray":
        """The weights a weighted ML fit should use, whichever parameter carried them."""

        if getattr(self, "_pweight", None) is not None:
            return np.asarray(self._pweight, dtype=float)
        if getattr(self, "_weight_type", None) == "aweight":
            return np.asarray(self._aweight, dtype=float)
        return np.asarray(self._freq_weights, dtype=float)

    def _fit_with_pweight(
        self,
        requested: str,
        maxiter: int,
        tol: float | None,
        canonical: str = "robust",
        cov_kwds: Mapping[str, Any] | None = None,
    ) -> StataResults:
        """Weighted ML for a sampling-weight fit, with Stata's robust VCE.

        MEASURED: `logit foreign price [pw=w]` stores e(vce)="robust", so a pweight fit is robust by
        construction -- `vce(robust)` and no vce() option give identical numbers.
        """

        from westata.estimators.weighted import (
            weighted_binary,
            weighted_count,
            weighted_negative_binomial,
        )

        link = getattr(self, "_pweight_link", None)
        if link is None:
            raise ConsistencyError(
                f"{self._stata_command}: pweight is implemented for logit, probit and poisson only. "
                "Weighting this model would need its own weighted likelihood, and reporting an "
                "unweighted fit under a weighted call would be a silently wrong answer."
            )

        # A PWEIGHT IS ROBUST BY CONSTRUCTION. Stata stores e(vce)="robust" for `[pw=w]` without being
        # asked and REFUSES an explicit `vce(conventional)` with r(198) "pweights are not allowed with
        # vce(conventional)". Passing the requested token straight through made a pweight report the
        # plain inverse information, which cut the intercept's standard error from 0.6284837 to
        # 0.3642293 on the 69-row fixture -- an unweighted-looking answer under a weighted call.
        weight_type_for_vce = getattr(self, "_weight_type", None) or "pweight"
        canonical = str(canonical).strip().lower()
        if weight_type_for_vce == "pweight":
            if canonical in ("nonrobust", "hc0", "hc1"):
                if canonical != "nonrobust":
                    raise ConsistencyError(
                        f"{self._stata_command}: pweights are not allowed with "
                        f"vce({canonical}); a pweight implies the robust variance "
                        "(Stata raises r(198))"
                    )
                canonical = "robust"

        y = np.asarray(self._y, dtype=float)
        design = np.asarray(self._X, dtype=float)
        weights = self._weighted_weights()
        # The meat exponent depends on the weight type, and `pweight=` reaches this method without
        # setting `_weight_type`, so the default has to be spelled out here.
        weight_type = weight_type_for_vce
        groups = _cluster_groups(dict(cov_kwds or {})) if canonical == "cluster" else None

        if link == "poisson":
            params, covariance = weighted_count(
                y,
                design,
                weights,
                weight_type=weight_type,
                cov_type=canonical,
                groups=groups,
            )
        elif link in ("nb1", "nb2"):
            params, covariance = weighted_negative_binomial(
                y,
                design,
                weights,
                dispersion="constant" if link == "nb1" else "mean",
                weight_type=weight_type,
                cov_type=canonical,
                groups=groups,
            )
        else:
            params, covariance = weighted_binary(
                y,
                design,
                weights,
                link=link,
                newton_iterations=maxiter if tol is None else 0,
                weight_type=weight_type,
                cov_type=canonical,
                groups=groups,
            )

        names = list(self._param_names)
        if link in ("nb1", "nb2"):
            # The weighted NB fits carry a dispersion parameter the design does not cover, so it needs
            # a name of its own or the result would report 3 names for 4 parameters.
            names = names + ["/lndelta" if link == "nb1" else "/lnalpha"]
        llf = self._weighted_loglike(link, y, design, weights, params)
        return self._assemble_weighted(
            params,
            covariance,
            names,
            llf,
            int(y.size),
            link,
            weight_type=weight_type,
            canonical=canonical,
            cov_kwds=cov_kwds,
        )

    def _weighted_loglike(
        self,
        link: str,
        y: "np.ndarray",
        design: "np.ndarray",
        weights: "np.ndarray",
        params: "np.ndarray",
    ) -> float:
        from scipy import stats as _stats

        # `eta` is only defined for the SINGLE-INDEX families: the NB parameter vector carries an
        # extra dispersion parameter, so `design @ params` would be a shape error. Each branch builds
        # its own linear predictor from the slope block.
        if link == "logit":
            eta = design @ params
            term = y * eta - np.logaddexp(0.0, eta)
        elif link == "probit":
            eta = design @ params
            term = y * _stats.norm.logcdf(eta) + (1.0 - y) * _stats.norm.logcdf(-eta)
        elif link in ("nb1", "nb2"):
            from scipy import special as _special

            extra = float(params[-1])
            slopes = params[:-1]
            eta = design @ slopes
            mu = np.exp(np.clip(eta, -30.0, 30.0))
            if link == "nb2":
                alpha = float(np.exp(extra))
                term = (
                    _special.gammaln(y + 1.0 / alpha)
                    - _special.gammaln(y + 1.0)
                    - _special.gammaln(1.0 / alpha)
                    + y * np.log(alpha * mu)
                    - (y + 1.0 / alpha) * np.log1p(alpha * mu)
                )
            else:
                lndelta = extra
                m = np.exp(np.clip(eta - lndelta, -30.0, 30.0))
                term = (
                    _special.gammaln(y + m)
                    - _special.gammaln(y + 1.0)
                    - _special.gammaln(m)
                    + lndelta * y
                    - (y + m) * np.log1p(np.exp(np.clip(lndelta, -30.0, 30.0)))
                )
        else:
            eta = design @ params
            mu = np.exp(np.clip(eta, -30.0, 30.0))
            term = y * eta - mu
        return float((weights * term).sum())

    def _assemble_weighted(
        self,
        params: "np.ndarray",
        covariance: "np.ndarray",
        names: list[str],
        llf: float,
        nobs: int,
        link: str,
        *,
        weight_type: str = "pweight",
        canonical: str = "robust",
        cov_kwds: Mapping[str, Any] | None = None,
    ) -> StataResults:
        """Build a StataResults for the weighted path, with Stata's e() surface."""

        # Use the SLOPE block: the NB parameter vectors carry a dispersion parameter that the design
        # does not multiply. `design.shape[1]` is exactly the number of slopes.
        _design = np.asarray(self._X, dtype=float)
        fitted = np.asarray(_design @ np.asarray(params, dtype=float)[: _design.shape[1]], dtype=float)
        has_constant = any(name in ("Intercept", "_cons", "const") for name in names)
        # e(vce)/e(vcetype) follow what was actually requested: MEASURED on StataNow 19.5,
        # `ologit ord x [pw=w]` stores e(vce)="robust" (a pweight implies it), `[aw=w]` stores "oim",
        # and either with `vce(cluster g)` stores "cluster"/"Robust".
        normalized = str(canonical).strip().lower()
        if normalized == "cluster":
            vce_label, vcetype_label = "cluster", "Robust"
        elif normalized in ("robust", "hc0", "hc1"):
            vce_label, vcetype_label = "robust", "Robust"
        else:
            vce_label = "robust" if weight_type == "pweight" else "oim"
            vcetype_label = "Robust" if weight_type == "pweight" else ""
        e: dict[str, Any] = {
            "N": nobs,
            # e(wtype)/e(wexp) come from `_weight_macros` so the absent/empty contract stays in one
            # place; the weighted path always HAS one, so the fallbacks are only for safety.
            **_weight_macros(self),
            "vce": vce_label,
            "ll": llf,
            "df_m": float(len(names) - (1 if has_constant else 0)),
            "df_r": float(nobs - len(names)),
            "k": int(len(names)),
            "k_eq": 1,
            "k_dv": 1,
            "converged": 1,
            "method": link,
            "aic": float(-2.0 * llf + 2.0 * len(names)),
            "bic": float(-2.0 * llf + np.log(max(nobs, 1)) * len(names)),
        }
        if vcetype_label:
            e["vcetype"] = vcetype_label
        groups = _cluster_groups(cov_kwds) if normalized == "cluster" else None
        if groups is not None:
            # Stata's header prints "(Std. err. adjusted for G clusters in g)"; the renderer reads
            # e(N_clust) for the count and e(_cluster_names) for the "in g" part.
            e["N_clust"] = float(np.unique(groups).size)
            label = _cluster_label_name_from_kwds(cov_kwds or {})
            if label:
                e["_cluster_names"] = [label]
        response = getattr(self, "_response_name", None)
        if response:
            e["depvar"] = str(response)
        # THE OFFSET/EXPOSURE VALUES MUST SURVIVE THE FIT. `e(offset)` is only a NAME
        # ("ln(expo)"), and `predict` cannot reconstruct the numbers from it. Without these the
        # default prediction silently omitted the shift, i.e. behaved as `nooffset` -- MEASURED
        # against Stata: mean(xb) 0.27522901 where Stata reports 0.3952524 (and 0.27522905 under
        # nooffset). Attached as a private attribute, not an e() macro: Stata does not publish
        # the array, only its name.
        _shift_parts = []
        if getattr(self, "_offset", None) is not None:
            _shift_parts.append(np.asarray(self._offset, dtype=float).reshape(-1))
        if getattr(self, "_exposure", None) is not None:
            _shift_parts.append(np.log(np.asarray(self._exposure, dtype=float).reshape(-1)))
        _result = StataResults(
            params=params,
            param_names=names,
            cov=covariance,
            resid=np.asarray(self._y, dtype=float) - fitted,
            fittedvalues=fitted,
            nobs=nobs,
            df_resid=float(nobs - len(names)),
            df_model=float(len(names) - (1 if has_constant else 0)),
            dist="z",
            model_name=self._stata_command,
            cov_type=normalized,
            e=e,
        )
        if _shift_parts:
            _result.offset_values = (
                _shift_parts[0]
                if len(_shift_parts) == 1
                else np.sum(_shift_parts, axis=0)
            )
        return _result

    def _fit_with_constraints(
        self,
        constraints: Any,
        unrestricted: "np.ndarray",
        names: list[str],
        maxiter: int,
        tol: float,
    ) -> tuple["np.ndarray", "np.ndarray", float]:
        """Re-estimate subject to ``Rb = r``; return (params, covariance, log-likelihood).

        The unrestricted fit supplies the start point; the restriction is imposed through a
        null-space reparameterisation, so the constrained directions come out with EXACTLY zero
        covariance -- which is what Stata prints for a fixed coefficient (``0  (omitted)``).
        """

        from westata.estimators._constraints import build_constraint, restricted_fit

        matrix, rhs = build_constraint(constraints, names)
        backend = np.asarray(unrestricted, dtype=float).reshape(-1)
        if matrix.shape[1] != backend.size:
            raise ConsistencyError(
                f"{self._stata_command}: constraints() addresses {matrix.shape[1]} parameter(s) "
                f"but the fitted model has {backend.size}"
            )

        # Use the SAME backend model `_make_sm_model()` built, so the objective and its Hessian are
        # on the identical parameterisation the constraint matrix addresses. `loglike` is maximised
        # here as a negative, and `hessian` returns the observed information of the log-likelihood
        # with a negative sign, hence the negation.
        backend_model = self._make_sm_model()

        def objective(vector: "np.ndarray") -> float:
            value = float(backend_model.loglike(np.asarray(vector, dtype=float)))
            return -value if np.isfinite(value) else 1e12

        def information(vector: "np.ndarray") -> "np.ndarray":
            return -np.asarray(backend_model.hessian(np.asarray(vector, dtype=float)), dtype=float)

        estimate, covariance = restricted_fit(
            objective, backend, matrix, rhs, information
        )
        reported_params, reported_cov = self._rescale_extra_params(
            estimate, covariance, list(names)
        )
        return reported_params, reported_cov, float(-objective(estimate))

    def _resampling_covariance(self, kind: str, params: "np.ndarray") -> "np.ndarray":
        """Jackknife or bootstrap covariance, by REFITTING on resampled frames.

        MEASURED on StataNow 19.5 (``logit y x``, 300 rows), where the analytic standard error is
        ``.1483016``::

            vce(jackknife)              .1475543
            vce(bootstrap)              .1545244

        and the point estimate is ``.8427309`` in all three -- so these are variance estimators, not
        different fits. Stata's own numbers depend on the resampling seed and replication count, so a
        bit-for-bit match is neither expected nor asserted; what the tests check is that the value is
        close to the analytic one, differs from it, and is stable under a fixed seed.

        ``kind`` is ``"jackknife"`` (leave-one-out) or ``"bootstrap"`` (resample rows with replacement).
        """

        frame = getattr(self, "_resampling_frame", None)
        formula = getattr(self, "_resampling_formula", None)
        if frame is None or formula is None:
            raise ValueError(
                f"{self._stata_command}: vce({kind}) needs the estimation frame; build the model with "
                "from_formula(...) rather than from a design matrix"
            )

        base = np.asarray(params, dtype=float)
        size = base.size
        replicates: "list[np.ndarray]" = []

        def refit(reindexed: Any) -> "np.ndarray | None":
            try:
                rebuilt = type(self).from_formula(
                    formula, reindexed, **getattr(self, "_resampling_kwargs", {})
                )
                fitted = rebuilt.fit()
                values = np.asarray(fitted.params, dtype=float)
            except Exception:
                return None
            if values.size != size or not np.all(np.isfinite(values)):
                return None
            return values

        if kind == "jackknife":
            # Leave-one-out. Stata's VCE(jackknife) uses the (n-1)/n scaling on the centred replicates.
            for drop in range(len(frame)):
                reduced = frame.drop(index=frame.index[drop]).reset_index(drop=True)
                values = refit(reduced)
                if values is not None:
                    replicates.append(values)
            if len(replicates) < 2:
                raise ValueError(
                    f"{self._stata_command}: vce(jackknife) produced too few usable replicates"
                )
            matrix = np.vstack(replicates)
            mean = matrix.mean(axis=0)
            centred = matrix - mean
            # Stata's jackknife: ((n-1)/n) * sum of squared centred replicates
            count = matrix.shape[0]
            return ((count - 1.0) / count) * (centred.T @ centred)

        # Bootstrap: resample rows with replacement. A fixed seed keeps the result reproducible, which
        # is what a caller needs for a VCE; Stata's default is to use the current seed, so an exact match
        # is not a meaningful target.
        generator = np.random.default_rng(20240601)
        replicates_count = 200
        for _ in range(replicates_count):
            positions = generator.integers(0, len(frame), size=len(frame))
            sample = frame.iloc[positions].reset_index(drop=True)
            values = refit(sample)
            if values is not None:
                replicates.append(values)
        if len(replicates) < 10:
            raise ValueError(
                f"{self._stata_command}: vce(bootstrap) produced too few usable replicates"
            )
        matrix = np.vstack(replicates)
        mean = matrix.mean(axis=0)
        centred = matrix - mean
        count = matrix.shape[0]
        return (centred.T @ centred) / (count - 1.0)

    def _canonical_cov(self, requested: str) -> str:
        canonical = str(requested).lower()
        # Stata's `vce(oim)` is this family's default VCE -- see `_COV_ALIASES`.
        canonical = _COV_ALIASES.get(canonical, canonical)
        if canonical in _RESAMPLING_COV:
            # THE RESAMPLING VCEs ARE IMPLEMENTED -- see `_resampling_covariance`. They need the
            # ESTIMATION FRAME to refit from, which `from_formula` stores on the instance; a model
            # built from an ARRAY of design columns has no frame, and only then is it refused.
            #
            # MEASURED on StataNow 19.5 (`logit y x`, 300 rows): analytic .1483016, vce(jackknife)
            # .1475543, vce(bootstrap) .1545244 -- the POINT ESTIMATE is identical in all three,
            # which is what makes these VCE options rather than different estimators.
            if getattr(self, "_resampling_frame", None) is None:
                raise ValueError(
                    f"{self._stata_command}: vce({canonical}) needs the estimation frame to "
                    "refit from, and this model was built from a design matrix rather than a "
                    "formula. Use from_formula(...) so the frame is available, or vce(robust) "
                    "for large-sample inference."
                )
            self._resampling_kind = canonical
            return canonical
        if canonical not in {value.lower() for value in _SUPPORTED_COV}:
            raise ValueError(
                f"{self._stata_command}: unsupported cov_type {requested!r}; "
                f"supported: {', '.join(_SUPPORTED_COV)}"
            )
        return canonical

    # ------------------------------------------------------------- e() scalars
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
        if np.isfinite(ll_null) and ll_null != 0:
            pseudo_r2 = 1.0 - llf / ll_null
        else:
            pseudo_r2 = float("nan")
        chi2type, statistic, df_m = _model_test(
            params, cov, names, llf, ll_null, canonical != "nonrobust"
        )
        # _model_test already excludes the constant and auxiliary parameters.
        # A rank loss at the NB2 Poisson limit is handled after the comparison fit.
        scalars: dict[str, Any] = {
            "N": getattr(self, "_reported_nobs", None) or nobs,
            "df_m": df_m,
            "rank": params.size,
            "ll": llf,
            "ll_0": ll_null,
            "chi2": statistic,
            "chi2type": chi2type,
            "p": _chi2_pvalue(statistic, df_m),
            "r2_p": pseudo_r2,
            # ``logit.sthlp:262`` / ``probit.sthlp`` / ``poisson.sthlp:247`` all document
            # ``e(title)`` -- "title in estimation output".  For logit/probit the value
            # comes from a literal ``ereturn local title`` (``logit.ado:253``); for
            # poisson the ado passes it to ``ml`` instead (``poisson.ado:241``:
            # ``title(Poisson regression)``), which is why grepping that ado for
            # ``ereturn local title`` finds nothing while the help file still lists the
            # key.  Both routes end with the same macro, so both are recorded here.
            "title": _command_title(str(getattr(self, "_stata_command", "") or "")),
            # ``poisson.ado:255``: ``est local estat_cmd "poisson_estat"``, and that
            # program exists (``poisson_estat.ado``).  ``poisson.sthlp`` documents the key.
            # ``logit``/``probit`` record theirs further down via ``_RETURN_LOCALS``; the
            # other families (nbreg/ologit/oprobit) document NO estat_cmd, so the key stays
            # absent there rather than being copied over for symmetry.
            **(
                {"estat_cmd": "poisson_estat"}
                if str(getattr(self, "_stata_command", "")).strip().lower() == "poisson"
                else {}
            ),
            # ``e(predict)``: the program answering ``predict``.  ``logit``/``probit`` get
            # theirs from ``_RETURN_LOCALS`` below; the rest are supplied here so every ML
            # family that publishes the macro records it.  Two names are TRUNCATED to
            # Stata's 8-character program-name limit -- ``poisso_p`` and ``oprobi_p`` --
            # which a naive ``command + "_p"`` gets wrong.
            **(
                {
                    "predict": _command_predict_program(
                        str(getattr(self, "_stata_command", "") or "")
                    )
                }
                if _command_predict_program(
                    str(getattr(self, "_stata_command", "") or "")
                )
                else {}
            ),
            # ``logit.sthlp:271-272`` / ``poisson.sthlp`` / ``ologit`` / ``nbreg`` all
            # document the pair:
            #   e(vce)      vcetype specified in vce()
            #   e(vcetype)  title used to label Std. err.
            # The ML non-robust default is ``oim`` / ``"OIM"``, NOT ``ols``/``"Ols"`` --
            # ``arch.ado:1474`` and ``arima.ado:741`` both write
            # ``est local vcetype "OIM"``, and ``arch.ado:1470`` shows the two branches
            # side by side.
            "vce": _ml_vce_label(canonical),
            "vcetype": _ml_vcetype_label(canonical),
            "aic": float(getattr(result, "aic", float("nan"))),
            "bic": float(getattr(result, "bic", float("nan"))),
            # ``logit.sthlp:257``: "``e(ic)`` **number of iterations**".
            #
            # This used to be recorded as ``params.size + 1`` on the belief that it was
            # the AIC/BIC penalty term.  The fixtures refute that outright: ``poisson_sim``
            # has ``ic = 1.0`` with TWO parameters, while ``logit_sim`` has ``ic = 4.0``
            # with three -- a ``k + 1`` formula cannot produce both, whereas "iterations"
            # describes both (the Poisson fit converged in one step, the logit took four).
            # The help file names the quantity directly, so the value now comes from the
            # backend's own iteration count.
            "ic": _iteration_count(result),
            # ``logit.sthlp:269``: "the linear offset variable".  There is ONE macro, not two:
            # exposure() is stored as ``ln(<name>)`` because that is what enters the predictor.
            # MEASURED on StataNow 19.5:
            #   `poisson y x, offset(off)`    -> e(offset) = "off"
            #   `poisson y x, exposure(expo)` -> e(offset) = "ln(expo)"
            #   `poisson y x`                 -> the macro is ABSENT (not an empty string)
            # The absent/empty distinction matters: `"offset" in e` is how callers test for it,
            # and an empty string that looks present sends them to the wrong branch.
            **_offset_macro(self),
            # ``e(wtype)``/``e(wexp)`` exist ONLY when a weight was supplied. MEASURED on
            # StataNow 19.5: `logit y x` leaves BOTH macros absent, while `[fw=w]`, `[iw=w]` and
            # `[pw=w]` store e(wtype) = "fweight"/"iweight"/"pweight" together with
            # e(wexp) = "= w". This used to publish wtype as an EMPTY STRING when unweighted, which
            # is a different fact: `"wtype" in e` then answered True for an unweighted fit and
            # callers taking the weighted branch read a blank type.
            **_weight_macros(self),
        }
        # ``LR test of alpha=0`` COMPARES AGAINST THE POISSON FIT, not against the constant-only
        # model. Measured on `nbreg mpg weight fgn`: Stata prints "chibar2(01) = 0.00", and
        # 2*(ll_nb - ll_poisson) = 2*(-196.130285 + 196.129885) = -0.0008, which Stata clamps to
        # zero. Using e(ll_0) -- the constant-only model that belongs to the header's MODEL test --
        # produced 69.88 and put a model test where the dispersion test belongs.
        #
        # The Poisson likelihood is the negative binomial's alpha -> 0 limit, so it is evaluated
        # from the SAME coefficients with the dispersion dropped. `result.model` carries the
        # backend model, which is where endog/exog live; the scalar block only receives `result`.
        if int(getattr(self, "_aux_count", 0) or 0):
            try:
                from scipy import special as _special

                _backend = getattr(result, "model", None)
                _endog = np.asarray(_backend.endog, dtype=float).reshape(-1)
                _exog = np.asarray(_backend.exog, dtype=float)
                _beta = np.asarray(params, dtype=float)[: _exog.shape[1]]
                _mu = np.exp(np.clip(_exog @ _beta, -700.0, 700.0))
                scalars["ll_poisson_only"] = float(
                    np.sum(
                        _endog * np.log(np.maximum(_mu, 1e-300))
                        - _mu
                        - _special.gammaln(_endog + 1.0)
                    )
                )
            except Exception:  # pragma: no cover - a backend without a plain Poisson form
                pass
        # The ``ereturn local`` block each command writes verbatim.  Values are
        # transcribed from the ado rather than invented:
        #   logit.ado:253-267    title / marginsnotok / marginsok / predict / estat_cmd
        #   probit.ado:252-259   the same five, with its own spellings
        # Popping them in makes ``e("predict")`` and ``e("estat_cmd")`` -- which a
        # ported Stata script reads to discover what the estimator supports -- resolve
        # instead of returning None.
        _RETURN_LOCALS = {
            "logit": {
                "title": "Logistic regression",
                "predict": "logit_p",
                "estat_cmd": "logit_estat",
                "marginsok": "default Pr",
                "marginsnotok": "stdp DBeta DEviance DX2 DDeviance Hat Number "
                "Residuals RStandard SCore",
            },
            "probit": {
                "title": "Probit regression",
                "predict": "probit_p",
                "estat_cmd": "probit_estat",
                "marginsok": "default Pr",
                "marginsnotok": "stdp DBeta DEviance DX2 DDeviance Hat Number "
                "Residuals RStandard SCore",
            },
        }
        command = str(getattr(self, "_stata_command", "") or "").strip().lower()
        for key, value in _RETURN_LOCALS.get(command, {}).items():
            scalars[key] = value
        # Stata's parameter-count block.  ``e(k)`` counts every estimated
        # parameter including auxiliary ones, ``e(k_dv)`` the dependent
        # variables. nbreg counts the auxiliary dispersion equation in k_eq
        # but not k_eq_model. Its null model fits an intercept and dispersion.
        scalars["k"] = int(params.size)
        scalars["k_dv"] = 1
        scalars["k_eq"] = 2 if command == "nbreg" else 1
        if command == "nbreg":
            scalars["rank0"] = 2
        # Only the main equation enters the model test, even for ZIP/ZINB.
        scalars["k_eq_model"] = 1
        # ``consonly``, ``k_autoCns`` and ``noconstant`` ARE real Stata macros on
        # this family -- they simply are not listed in the command's own help file.
        # They come from the shared estimation machinery: ``tests/conformance/
        # stata_fixtures/logit_sim.json`` (captured from a real Stata run) records
        # ``consonly=0``, ``k_autoCns=0`` and ``noconstant=0``, and ``nbreg.json`` /
        # ``ologit.json`` carry the same five keys.
        #
        # Removing them on the strength of "not in logit.sthlp" would have been
        # wrong: the FIXTURES are the authority, and they say Stata stores them.
        intercept_present = any(
            str(name).strip().lower() in ("_cons", "intercept", "const")
            for name in self._param_names
        )
        scalars["noconstant"] = 0 if intercept_present else 1
        n_slopes = len(
            [
                name
                for name in self._param_names
                if str(name).strip().lower() not in ("_cons", "intercept", "const")
            ]
        )
        scalars["consonly"] = 1 if n_slopes == 0 else 0
        # ``k_autoCns``: automatically generated constraints; 0 unless a parameter
        # was dropped.  ``rc`` is Stata's return code, 0 for a completed fit.
        scalars["k_autoCns"] = 0
        scalars["rc"] = 0
        # ``converged``: the optimiser's own verdict, read from the same place
        # ``_check_convergence`` does rather than inferred from the estimates.
        scalars["converged"] = (
            1
            if bool(getattr(result, "mle_retvals", {}).get("converged", True))
            else 0
        )

        # ``e(alpha)``: the dispersion on its natural scale.  ``nbreg`` reports
        # ``/lnalpha`` as the coefficient, and Stata additionally stores the
        # exponentiated value as ``e(alpha)`` -- ``nbreg.json`` has
        # ``alpha = 0.4202832...`` alongside ``/lnalpha``.  ``zinb``/``tnbreg``
        # already do this via their own ``_extra_scalars``; ``nbreg`` did not.
        if "/lnalpha" in self._param_names:
            position = list(self._param_names).index("/lnalpha")
            if position < len(params):
                scalars["alpha"] = float(np.exp(float(params[position])))
        elif "lnalpha" in self._param_names:
            position = list(self._param_names).index("lnalpha")
            if position < len(params):
                scalars["alpha"] = float(np.exp(float(params[position])))
        else:
            # ``_param_names`` holds the regressors only for models whose
            # dispersion is appended after the fit (``nbreg``), so fall back to
            # the reported names and their trailing parameter.
            reported = [str(name) for name in names]
            for marker in ("/lnalpha", "lnalpha"):
                if marker in reported:
                    position = reported.index(marker)
                    if position < len(params):
                        scalars["alpha"] = float(np.exp(float(params[position])))
                    break
        # ``k_aux`` is the number of auxiliary parameters -- the ones that are
        # not a regression slope.  ``nbreg`` has exactly one (``/lnalpha``);
        # ``logit``/``probit``/``poisson`` have none and Stata stores no
        # ``k_aux`` for them, so it is written only when the count is positive.
        if self._aux_count:
            scalars["k_aux"] = int(self._aux_count)
        else:
            n_aux = sum(
                1
                for name in names
                if str(name).startswith("/") or str(name).startswith("cut")
            )
            if n_aux:
                scalars["k_aux"] = n_aux
        # ``N_cds`` / ``N_cdf``: observations in covariate patterns whose outcomes
        # are ALL successes (``N_cds``) or ALL failures (``N_cdf``).
        # ``logit.sthlp:243-244`` names them "number of completely determined
        # successes / failures"; ``frac_154.ado:679`` uses the identity
        # ``e(N) == e(N_cds) + e(N_cdf)`` to detect perfect prediction.
        #
        # Both fixtures report 0.0, which is the correct answer for data whose
        # covariate patterns all contain variation -- so a hardcoded zero would
        # also "pass".  Computing it means the value is right on data where
        # patterns *are* homogeneous, which the tests cover explicitly.
        #
        # ONLY the binary-outcome commands publish them: ``logit.sthlp:243-244`` and
        # ``probit.sthlp:265-266`` do, while ``poisson.sthlp`` has no such entry.  The
        # keys were previously added for every ML family, so ``poisson`` reported
        # ``N_cds = 179`` for a count model -- a quantity with no meaning there ("all
        # successes" of a count requires a target value).
        if str(getattr(self, "_stata_command", "")).strip().lower() in (
            "logit",
            "logistic",
            "probit",
            "dprobit",
        ):
            cds, cdf = self._completely_determined(result)
            if cds is not None:
                scalars["N_cds"] = cds
                scalars["N_cdf"] = cdf

        # ``ll_c`` / ``chi2_c`` / ``rank0``: the LR test against a *comparison*
        # model, which for ``nbreg`` is the Poisson fit of the same regressors
        # (``nbreg.ado:215-228`` fits ``poisson y xvars`` and stores its e(ll) as
        # ``llp``, then ``nbreg.ado:377`` sets ``e(ll_c) = llp``).
        # ``e(rank0)`` is the rank of e(V) in the constant-only model.
        comparison = self._comparison_loglik(llf)
        if comparison is not None:
            scalars["ll_c"] = float(comparison)
            # ``nbreg.ado:378-384``: report 0 rather than a negative statistic
            # when the comparison model fits at least as well.
            if llf >= comparison:
                scalars["chi2_c"] = float(2.0 * (llf - comparison))
            else:
                scalars["chi2_c"] = 0.0
        if groups is not None:
            scalars["N_clust"] = int(np.unique(groups).size)
        return scalars

    def _comparison_loglik(self, llf: float) -> float | None:
        """Log-likelihood of the model ``e(ll_c)`` is measured against.

        ``None`` means the estimator has no comparison model, so the caller omits
        ``ll_c``/``chi2_c``/``rank0`` entirely.  ``NegativeBinomial`` overrides
        this with the Poisson fit of the same regressors.
        """

        return None

    def _completely_determined(self, result: Any) -> tuple[float, float] | tuple[None, None]:
        """Count observations in all-success / all-failure covariate patterns.

        A "covariate pattern" is a distinct combination of the estimation-sample
        regressors.  Returns ``(None, None)`` when the design or response is not
        available, so the caller omits the keys rather than reporting zeros.
        """

        # The statsmodels result does not carry westata's ``design_matrix``; the
        # estimator holds the design and the response it actually fitted.
        design = getattr(self, "_X", None)
        if design is None:
            return None, None
        matrix = np.asarray(design, dtype=float)
        if matrix.ndim != 2:
            return None, None
        # Drop the constant column: it is identical everywhere and would not
        # distinguish patterns anyway.
        keep = [j for j in range(matrix.shape[1]) if np.ptp(matrix[:, j]) > 0.0]
        keys = matrix[:, keep] if keep else np.zeros((matrix.shape[0], 1))

        observed = np.asarray(getattr(self, "_y", None), dtype=float).reshape(-1)
        if observed.size != keys.shape[0]:
            # Fall back to fitted + residual, which is the response on its own
            # scale for the binary models.
            try:
                fitted = np.asarray(result.predict(), dtype=float).reshape(-1)
                residual = np.asarray(result.resid_response, dtype=float).reshape(-1)
            except (AttributeError, TypeError, ValueError):
                return None, None
            if fitted.size != keys.shape[0] or residual.size != keys.shape[0]:
                return None, None
            observed = fitted + residual

        cds = 0.0
        cdf = 0.0
        # Group rows by their covariate pattern.
        order = np.lexsort(keys.T[::-1]) if keys.shape[1] > 1 else np.argsort(keys[:, 0])
        ordered_keys = keys[order]
        ordered_observed = observed[order]
        start = 0
        total = ordered_keys.shape[0]
        while start < total:
            end = start + 1
            while end < total and np.array_equal(ordered_keys[end], ordered_keys[start]):
                end += 1
            block = ordered_observed[start:end]
            if block.size and np.all(block == block[0]):
                if block[0] != 0:
                    cds += float(block.size)
                else:
                    cdf += float(block.size)
            start = end
        return cds, cdf


def _binary_newton(model: Any, maxiter: int, weights=None) -> Any:
    """Start at the constant-only fit, or zero for a model without a constant."""
    from scipy.special import logit, ndtri
    from statsmodels.discrete.discrete_model import Logit as SMLogit, LogitResults, ProbitResults

    share = np.average(model.endog, weights=weights)
    if not 0 < share < 1 or maxiter <= 0 or getattr(model, "offset", None) is not None:
        return None
    link, results_class = (
        (logit, LogitResults) if isinstance(model, SMLogit) else (ndtri, ProbitResults)
    )
    beta = np.zeros(model.exog.shape[1])
    const = model.data.const_idx
    if const is not None:
        beta[const] = link(share) / model.exog[0, const]
    try:
        with np.errstate(over="raise", divide="raise", invalid="raise"):
            fit = _ml_newton(model, beta, maxiter, results_class, weights=weights)
            if fit is not None and not np.allclose(fit.predict(), model.endog):
                return fit
    except (np.linalg.LinAlgError, FloatingPointError):
        pass
    return None


class _BinaryBase(_DiscreteBase):
    def _fit_default_backend(self, model: Any, maxiter: int) -> Any:
        fit = _binary_newton(model, maxiter)
        return fit if fit is not None else super()._fit_default_backend(model, maxiter)


class Logit(_BinaryBase):
    """Logistic regression (Stata ``logit``).

    NO INTERCEPT IS ADDED. The design matrix passed to ``Logit(y, X, ...)`` is taken as COMPLETE,
    exactly as statsmodels treats it. Stata's ``logit y x1 x2`` adds a constant for you, so the two
    calls are not equivalent:

        ws.Logit(y, X, param_names=["x1", "x2"])            # no constant -> different model
        ws.Logit.from_formula("y ~ x1 + x2", frame)         # constant included, matches Stata

    Getting this wrong does not raise: it returns a well-formed fit with plausible coefficients
    that disagree with Stata, which reads as a numerical defect rather than a missing column.
    Measured on grilic.dta with a median split of lnw:

        array interface, no constant   coef [.002219, -.000498, .052896]
        Stata `logit hi s expr tenure`  coef [.459083, .158881, .153049], _cons -6.691539

    To keep the array interface and still match Stata, pass a column of ones yourself:

        X = np.column_stack([np.ones(len(frame)), frame[["s", "expr", "tenure"]]])
        ws.Logit(y, X, param_names=["_cons", "s", "expr", "tenure"])

    Parameters
    ----------
    endog : array-like
        Binary response, length ``n``.
    exog : array-like
        Design matrix ``n x k``; NO intercept is added -- pass a column of
        ones yourself, or use ``from_formula`` which adds one.
    param_names : list of str or None, optional
        Names for the ``k`` design columns.
    freq_weights : array-like or None, optional
        Frequency weights (Stata ``[fw]``).
    exposure : array-like or None, optional
        Log-exposure offset entered with coefficient fixed at 1.
    offset : array-like or None, optional
        Known offset in the linear index.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries ``params``, ``bse``, the log-
        likelihood and Stata's ``logit`` ``e()`` scalars.

    Raises
    ------
    ValueError
        If ``param_names`` does not match ``exog``'s column count.

    See Also
    --------
    from_formula : Construct with a patsy formula (adds the intercept).

    Notes
    -----
    Mirrors Stata's ``logit``. ``cov_type='robust'`` resolves to a dedicated
    ML sandwich (reported as ``ML_ROBUST``), scaled by ``n/(n-1)`` -- not HC0
    or HC1. Measured on grilic.dta: the array interface without a constant
    gives coefficients that disagree with Stata (the default VCE labels and
    margin follow ``tests/test_ml_vce_oim_alias.py``; ``vce(oim)`` is an alias
    of the default).

    Examples
    --------
    Pseudocode (not executed)::

        res = Logit.from_formula("y ~ x1 + x2", data).fit()
        res.params  # Stata: logit y x1 x2
    """

    _stata_command = "logit"
    #: pweight link for `westata.estimators.weighted`; unset classes refuse pweight.
    _pweight_link = "logit"
    _supports_freq_weights = True

    def _make_sm_model(self) -> Any:
        import statsmodels.api as sm

        return self._weighted(sm.Logit)


class Probit(_BinaryBase):
    """Probit regression (Stata ``probit``).

    NO INTERCEPT IS ADDED -- see :class:`Logit` for why the array interface treats the design
    matrix as complete and what to pass instead.

    Parameters
    ----------
    endog : array-like
        Binary response, length ``n``.
    exog : array-like
        Design matrix ``n x k`` (no intercept added; use ``from_formula``).
    param_names : list of str or None, optional
        Names for the ``k`` design columns.
    freq_weights : array-like or None, optional
        Frequency weights (Stata ``[fw]``).
    exposure : array-like or None, optional
        Log-exposure offset with coefficient fixed at 1.
    offset : array-like or None, optional
        Known offset in the linear index.

    Returns
    -------
    StataResults
        Probit coefficients, standard errors and Stata ``e()`` scalars.

    See Also
    --------
    Logit : Logistic alternative (Stata ``logit``).

    Notes
    -----
    Mirrors Stata's ``probit``. ``cov_type='robust'`` is the dedicated ML
    sandwich (``ML_ROBUST``), not HC0/HC1; ``vce(oim)`` aliases the default.
    No specific coefficient-match claim is made beyond the shared family tests.

    Examples
    --------
    Pseudocode (not executed)::

        res = Probit.from_formula("y ~ x1", data).fit()
        res.params  # Stata: probit y x1
    """

    _stata_command = "probit"
    #: pweight link for `westata.estimators.weighted`; unset classes refuse pweight.
    _pweight_link = "probit"
    _supports_freq_weights = True

    def _make_sm_model(self) -> Any:
        import statsmodels.api as sm

        return self._weighted(sm.Probit)


class Poisson(_DiscreteBase):
    """Poisson regression (Stata ``poisson``).

    NO INTERCEPT IS ADDED -- see :class:`Logit` for why the array interface treats the design
    matrix as complete and what to pass instead.

    Parameters
    ----------
    endog : array-like
        Count response, length ``n``.
    exog : array-like
        Design matrix ``n x k`` (no intercept added; use ``from_formula``).
    param_names : list of str or None, optional
        Names for the ``k`` design columns.
    freq_weights : array-like or None, optional
        Frequency weights (Stata ``[fw]``).
    exposure : array-like or None, optional
        Log-exposure offset with coefficient fixed at 1.
    offset : array-like or None, optional
        Known offset in the linear index.

    Returns
    -------
    StataResults
        Poisson coefficients, standard errors and Stata ``e()`` scalars.

    See Also
    --------
    NegativeBinomial : NB2 alternative for overdispersed counts (Stata ``nbreg``).

    Notes
    -----
    Mirrors Stata's ``poisson``. ``cov_type='robust'`` is the dedicated ML
    sandwich (``ML_ROBUST``), not HC0/HC1; ``vce(oim)`` aliases the default.
    ``e(N)`` and VCE under weights follow Stata's ML conventions.

    Examples
    --------
    Pseudocode (not executed)::

        res = Poisson.from_formula("y ~ x1", data).fit()
        res.params  # Stata: poisson y x1
    """

    _stata_command = "poisson"
    #: pweight link for `westata.estimators.weighted`; unset classes refuse pweight.
    _pweight_link = "poisson"
    _supports_freq_weights = True

    def _make_sm_model(self) -> Any:
        import statsmodels.api as sm

        return self._weighted(sm.Poisson)

    def _fit_default_backend(self, model: Any, maxiter: int) -> Any:
        # Retain the generic solver's diagnostics for unsafe Newton steps.
        if maxiter > 0:
            try:
                with np.errstate(over="raise", invalid="raise", divide="raise"):
                    fitted = _poisson_newton(model, maxiter)
                if fitted is not None:
                    return fitted
            except (np.linalg.LinAlgError, FloatingPointError):
                pass
        return super()._fit_default_backend(model, maxiter)


def _count_shift(model):
    """statsmodels stores exposure on the log scale, separately from offset."""
    return getattr(model, "offset", 0.0) + getattr(model, "exposure", 0.0)


def _poisson_newton(
    model: Any, maxiter: int, *, shift=None, weights=None, results_class=None
) -> Any:
    """Match poisson's Ipois initial estimates and default ML stopping rule."""
    from statsmodels.discrete.discrete_model import PoissonResults

    x, y = model.exog, model.endog
    mean = np.average(y, weights=weights)
    if mean <= 0:
        return None
    if shift is None:
        shift = _count_shift(model)
    root = np.sqrt(weights) if weights is not None else np.ones_like(y)
    beta, _, rank, _ = np.linalg.lstsq(
        x * root[:, None], (y / mean - shift) * root, rcond=None
    )
    if rank < x.shape[1]:
        return None
    candidates = [beta]
    const = model.data.const_idx
    mu = np.exp(x @ beta + shift)
    if const is not None:
        beta = beta.copy()
        ratio = mean / np.average(mu, weights=weights)
        beta[const] += np.log(ratio) / x[0, const]
        mu *= ratio
        candidates.append(beta)

    # Both poisson and ztp start with one ordinary Poisson IRLS step.
    # Only the choice among candidates uses the fitted model's likelihood.
    weighted_x = x.T if weights is None else x.T * weights
    candidates.append(beta + np.linalg.solve((weighted_x * mu) @ x, weighted_x @ (y - mu)))
    beta = max(candidates, key=model.loglike)

    return _ml_newton(model, beta, maxiter, results_class or PoissonResults)


def _ml_newton(
    model: Any, beta: np.ndarray, maxiter: int, results_class: Any, *, weights=None
) -> Any:
    """Fit from a model-specific start, returning None for unsafe Newton steps."""
    from statsmodels.base.model import LikelihoodModelResults

    if weights is None:
        loglike, score, hessian = model.loglike, model.score, model.hessian
    else:
        # Binary iweights and pweights multiply individual contributions.
        def loglike(b):
            return weights @ model.loglikeobs(b)

        def score(b):
            return weights @ model.score_obs(b)

        def hessian(b):
            return (model.exog.T * (weights * model.hessian_factor(b))) @ model.exog

    solution = _newton_iterations(beta, maxiter, loglike, score, hessian)
    if solution is None:
        return None
    beta, iteration = solution
    fit = LikelihoodModelResults(model, beta, np.linalg.inv(-hessian(beta)))
    fit.mle_retvals = {"converged": True, "iterations": iteration}
    return results_class(model, fit)


def _newton_iterations(beta, maxiter, loglike, score, hessian, *, allow_nonconcave=False):
    """Return Stata's ML stopping point, or None when a safe step is unavailable."""
    def step(b, ll):
        gradient = score(b)
        info = -hessian(b)
        if allow_nonconcave:
            try:
                np.linalg.cholesky(info)
            except np.linalg.LinAlgError:
                # Stata's tnbreg showstep trace: diagonal inflation of 1.1
                # and a first-order gain of 1% of the absolute log likelihood.
                adjusted = info + 1.1 * np.diag(np.abs(info.diagonal()))
                # A negative diagonal can leave the first correction
                # indefinite. Increase diagonal damping until it is usable.
                for _ in range(20):
                    try:
                        np.linalg.cholesky(adjusted)
                        break
                    except np.linalg.LinAlgError:
                        adjusted[np.diag_indices_from(adjusted)] *= 1.2
                else:
                    raise np.linalg.LinAlgError("Indefinite information")
                direction = np.linalg.solve(adjusted, gradient)
                gain = gradient @ direction
                if gain <= 0:
                    raise np.linalg.LinAlgError("No ascent direction")
                return direction * (0.01 * abs(ll) / gain), np.inf, True
        delta = np.linalg.solve(info, gradient)
        return delta, gradient @ delta, False

    ll = loglike(beta)
    delta, _, modified = step(beta, ll)
    for iteration in range(1, maxiter + 1):
        updated = beta + delta
        value = loglike(updated)
        shortened = False
        for _ in range(20):
            if value >= ll - 1e-12 * (1 + abs(ll)):
                break
            shortened = True
            delta *= 0.5
            updated = beta + delta
            value = loglike(updated)
        else:
            return None
        # Stata's ML step expansion tries cumulative lengths 1.125,
        # 1.375, 1.875, ... while the likelihood strictly improves.
        if not shortened and value - ll > 1e-12 * (1 + abs(ll)):
            increment = delta.copy() if modified else delta / 8
            for _ in range(8):
                trial = updated + increment
                trial_ll = loglike(trial)
                if trial_ll <= value:
                    break
                updated, value = trial, trial_ll
                increment *= 2
        small_change = (
            abs(value - ll) <= 1e-7 * (1 + abs(ll))
            or np.max(np.abs(updated - beta) / (1 + np.abs(beta))) <= 1e-6
        )
        beta, ll = updated, value
        delta, decrement, modified = step(beta, ll)
        if small_change and 0 <= decrement <= 1e-5:
            return beta, iteration
    return None


def _nb1_loglike(theta: np.ndarray, y: np.ndarray, X: np.ndarray) -> float:
    """NB1 log likelihood with size exp(xb) / delta and probability 1 / (1 + delta)."""

    from scipy import special

    k = X.shape[1]
    lndelta = float(theta[k])
    # nbreg_al.ado: mu = exp(xb); m = exp(xb - lndelta) = mu/delta. It is `m` that enters the gamma terms.
    m = np.exp(X @ theta[:k] - lndelta)
    delta = np.exp(lndelta)
    ln_one_plus = np.log1p(delta)
    return float(
        np.sum(
            special.gammaln(y + m)
            - special.gammaln(y + 1.0)
            - special.gammaln(m)
            + lndelta * y
            - (y + m) * ln_one_plus
        )
    )


def _nb1_score(theta: np.ndarray, y: np.ndarray, X: np.ndarray) -> np.ndarray:
    """Derivative of the NB1 log likelihood in slopes and log delta."""

    from scipy import special

    k = X.shape[1]
    lndelta = float(theta[k])
    eta = X @ theta[:k]
    m = np.exp(eta - lndelta)
    delta = np.exp(lndelta)
    ln_one_plus = np.log1p(delta)

    # nbreg_al.ado lines 47-52, term for term:
    #   g1 = m * (digamma(y+m) - digamma(m) - lnoned)
    #   g2 = y - (y+m) * delta/(1+delta) - g1
    g1 = m * (special.digamma(y + m) - special.digamma(m) - ln_one_plus)
    g2 = y - (y + m) * delta / (1.0 + delta) - g1

    out = np.empty(k + 1)
    out[:k] = X.T @ g1
    out[k] = float(np.sum(g2))
    return out


def _nb1_information(theta: np.ndarray, y: np.ndarray, X: np.ndarray) -> np.ndarray:
    """Negative Hessian in the slope and log-delta coordinates."""
    from scipy import special

    delta = np.exp(theta[-1])
    if delta > 1e-5:
        m = np.exp(X @ theta[:-1] - theta[-1])
        p = delta / (1 + delta)
        g = m * (special.digamma(y + m) - special.digamma(m) - np.log1p(delta))
        curvature = g + m**2 * (special.polygamma(1, y + m) - special.polygamma(1, m))
        cross = -curvature - m * p
        h = np.empty((theta.size, theta.size))
        h[:-1, :-1] = (X.T * curvature) @ X
        h[-1, :-1] = h[:-1, -1] = X.T @ cross
        h[-1, -1] = (m * p - (y + m) * p * (1 - p) - cross).sum()
        return -h

    # The large-size trigamma subtraction loses precision near delta=0.
    size = theta.size
    step = 1e-6 * np.maximum(np.abs(theta), 1.0)
    jacobian = np.zeros((size, size))
    for column in range(size):
        plus = theta.copy()
        minus = theta.copy()
        plus[column] += step[column]
        minus[column] -= step[column]
        jacobian[:, column] = (
            _nb1_score(plus, y, X) - _nb1_score(minus, y, X)
        ) / (2.0 * step[column])
    return -(jacobian + jacobian.T) / 2.0


def _nb1_per_observation_score(
    theta: np.ndarray, y: np.ndarray, X: np.ndarray
) -> np.ndarray:
    """The score contribution of EACH observation, shape ``(n, k+1)``.

    ``_nb1_score`` returns the SUM over observations; the robust and cluster VCEs are built from the
    individual terms, so the same arithmetic is applied row-wise here -- ``g1_i`` multiplies the row of
    ``X`` and ``g2_i`` is the ``/lndelta`` entry. Keeping it a separate function means the two stay in
    step: a test asserts that summing these rows reproduces ``_nb1_score`` exactly.
    """

    from scipy import special

    k = X.shape[1]
    lndelta = float(theta[k])
    eta = X @ theta[:k]
    mu = np.exp(eta)
    m = np.exp(eta - lndelta)
    delta = np.exp(lndelta)
    ln_one_plus = np.log1p(delta)

    g1 = m * (special.digamma(y + m) - special.digamma(m) - ln_one_plus)
    g2 = y - (y + m) * delta / (1.0 + delta) - g1

    rows = np.empty((y.size, k + 1), dtype=float)
    rows[:, :k] = X * g1[:, None]
    rows[:, k] = g2
    return rows


def _nb1_default_fit(y, x, poisson, maxiter, expanded):
    """Use the constant fit and Stata's LLdelta candidate comparison."""
    def solve(design, initial):
        return _newton_iterations(
            initial, maxiter, lambda t: _nb1_loglike(t, y, design),
            lambda t: _nb1_score(t, y, design),
            lambda t: -_nb1_information(t, y, design),
        )

    start = np.r_[poisson, 0.0]
    constants = np.flatnonzero((np.ptp(x, axis=0) == 0) & (x[0] != 0))
    if constants.size:
        idx = constants[0]
        null = solve(np.ones((len(y), 1)), np.array([np.log(y.mean()), 0.0]))
        if null is None:
            return None
        (intercept, log_delta), _ = null
        start[idx] += (intercept - np.mean(x @ poisson)) / x[0, idx]
        start[-1] = log_delta
        base = np.zeros_like(start)
        base[idx], base[-1] = intercept / x[0, idx], log_delta
        # LLdelta evaluates size=exp(xb) when ranking starts. In the
        # fitted model size=exp(xb-log_delta), so shift only this comparison.
        candidate = start.copy()
        candidate[idx] += log_delta / x[0, idx]
        if expanded or _nb1_loglike(candidate, y, x) <= _nb1_loglike(base, y, x):
            start = base
    solution = solve(x, start)
    if solution is None or solution[0][-1] <= np.log(1e-5):
        return None
    return solution


def _nb1_newton_maximise(
    start: np.ndarray,
    y: np.ndarray,
    X: np.ndarray,
    *,
    maxiter: int = 200,
    tol: float = 1e-12,
) -> tuple[np.ndarray, bool]:
    """Maximise the NB1 likelihood by damped Newton on the analytic score and information.

    Returns ``(theta_hat, converged)``. Shared by the full fit and the constant-only fit, so the
    model test is computed at a point obtained the same way as the estimates themselves.
    """

    theta = np.asarray(start, dtype=float).copy()
    for _iteration in range(maxiter):
        score = _nb1_score(theta, y, X)
        information = _nb1_information(theta, y, X)
        try:
            step = np.linalg.solve(information, score)
        except np.linalg.LinAlgError:
            step = np.linalg.pinv(information) @ score
        size = 1.0
        current = _nb1_loglike(theta, y, X)
        while size > 1e-12:
            candidate = theta + size * step
            value = _nb1_loglike(candidate, y, X)
            if np.isfinite(value) and value >= current:
                break
            size /= 2.0
        else:
            break
        theta = candidate
        if np.max(np.abs(score)) < tol * max(1.0, np.max(np.abs(theta))):
            return theta, True
        if np.max(np.abs(size * step)) < 1e-14:
            return theta, True
    return theta, False


def _nb1_constant_only_loglike(y: np.ndarray) -> float:
    """The maximised log-likelihood of the NB1 model with an intercept only.

    This is the likelihood Stata reports as the restricted one behind ``LR chi2``:
    ``nbreg.ado`` runs "Fitting constant-only model" as a full ``ml`` fit of the intercept TOGETHER
    WITH ``/lndelta``. Evaluating the constrained model at ``b = log(mean(y))`` with the full model's
    dispersion instead is not a fit at all, and put the statistic 24.7 units out on the
    600-observation sample (171.858 against Stata's 147.182).

    Started from ``log(mean(y))`` and ``lndelta = 0`` -- the same two starts the full model uses, with
    the slope block removed -- and falling back to the capped value if Newton does not settle, so a
    failed restricted fit cannot report a negative chi-square.
    """

    design = np.ones((y.size, 1))
    start = np.array([np.log(max(float(y.mean()), 1e-12)), 0.0])
    theta, converged = _nb1_newton_maximise(start, y, design)
    value = _nb1_loglike(theta, y, design)
    if not converged or not np.isfinite(value):
        return float("nan")
    return float(value)


def _nb1_robust_covariance(
    theta: np.ndarray,
    y: np.ndarray,
    X: np.ndarray,
    cov_type: str,
    cov_kwds: Mapping[str, Any],
) -> np.ndarray:
    """The sandwich covariance for NB1 under ``vce(robust)`` or ``vce(cluster g)``.

        V = A^-1 (sum_i s_i s_i') A^-1 * n/(n-1)          robust
        V = A^-1 (sum_g S_g S_g') A^-1 * G/(G-1)          cluster

    with ``A`` the observed information ``-_nb1_information`` and ``s_i`` the per-observation score.

    THE TWO FACTORS WERE MEASURED against a live StataNow 19.5, not assumed. On the 600-observation
    negative-binomial sample (``n = 600``, ``k = 3`` parameters plus ``/lndelta``) Stata prints
    robust SEs ``[.047140531621813, .04634853742577, .048005756177577, .160330734297026]`` and
    cluster SEs (7 clusters) ``[.04719729361871, .042622974791355, .028080801858186,
    .213611708649032]``. Rebuilding the sandwich at Stata's OWN estimates and solving for the scalar
    each SE implies gives:

    * robust: ``1.00166811, 1.00166783, 1.00167128, 1.00166902`` -- all four equal
      ``n/(n-1) = 1.00166945`` to 1e-6;
    * cluster: ``1.16666698, 1.16666805, 1.16666651, 1.16666657`` -- all four equal
      ``G/(G-1) = 7/6 = 1.16666667``, and there is NO additional ``n/(n-1)``.

    The rejected candidates, stated in the units that make the size of the error clear: as FACTORS,
    ``1`` is 0.17% below ``n/(n-1)`` and ``n/(n-k) = 1.006711`` 0.50% above it, while on the cluster
    side ``1`` is 16.7% below ``G/(G-1)`` and ``G/(G-1) * n/(n-1)`` 0.17% above. In the SEs those
    factors produce, that reads: robust SEs 0.08% low with no factor and 0.25% high with
    ``n/(n-k)``; cluster SEs 7.4% low with no factor and 0.08% high with the extra ``n/(n-1)``.
    Checking the candidates end to end rather than by ratio agrees: ``n/(n-1)`` reproduces all four
    Stata robust SEs to 9e-07 relative, and ``G/(G-1)`` alone all four cluster SEs to 6e-07.

    ``HC0``/``HC1`` keep the statsmodels conventions: no factor, and ``n/(n-k)`` respectively. They
    are the only kinds that use ``n/(n-k)``; ``robust`` is Stata's ``vce(robust)``.
    """

    kind = str(cov_type).strip().lower()
    scores = _nb1_per_observation_score(theta, y, X)
    observations = scores.shape[0]
    parameters = scores.shape[1]
    information = _nb1_information(theta, y, X)
    # Same inversion policy as the nonrobust path in this class (inv, then pinv): a dispersion driven
    # to the boundary makes the information singular, and raising here where the default VCE merely
    # reports nan would make the robust request fail on fits the nonrobust request accepts.
    try:
        bread = np.linalg.inv(information)
    except np.linalg.LinAlgError:
        bread = np.linalg.pinv(information)

    if kind in ("robust", "hc0", "hc1"):
        meat = scores.T @ scores
        if kind == "robust":
            factor = observations / (observations - 1.0)
        elif kind == "hc0":
            factor = 1.0
        else:
            factor = observations / float(observations - parameters)
        return _sandwich(bread, meat, factor)

    groups = _cluster_groups(cov_kwds)
    if groups.size != observations:
        raise ConsistencyError(
            "nbreg (dispersion(constant)): cov_kwds['groups'] has "
            f"{groups.size} entries but the model has {observations} observations"
        )
    meat, n_groups = _cluster_meat(scores, groups)
    if n_groups < 2:
        raise ConsistencyError(
            "nbreg (dispersion(constant)): cov_type='cluster' needs at least two "
            f"clusters; the grouping variable has {n_groups}"
        )
    # MEASURED: G/(G-1) alone; adding n/(n-1) or (n-1)/(n-k) overshoots by ~0.1-0.2%.
    factor = n_groups / float(n_groups - 1.0)
    return _sandwich(bread, meat, factor)


def _nb2_newton(model, start, maxiter):
    """Optimize in ln(alpha), converting back to alpha for statsmodels."""
    model._transparams = False
    shift = _count_shift(model)

    def unpack(theta):
        params = theta.copy()
        params[-1] = np.exp(theta[-1])
        if params[-1] <= 1e-5:
            raise FloatingPointError("NB2 near the Poisson limit")
        return params

    def score(theta):
        params = unpack(theta)
        gradient = model.score(params)
        gradient[-1] *= params[-1]
        return gradient

    def hessian(theta):
        params = unpack(theta)
        h = -_nb2_analytic_information(params, model.endog, model.exog, shift)
        h[-1, :] *= params[-1]
        h[:, -1] *= params[-1]
        return h

    solution = _newton_iterations(
        start, maxiter, lambda t: model.loglike(unpack(t)), score, hessian
    )
    if solution is None:
        return None
    theta, iterations = solution
    return unpack(theta), iterations


def _nb2_analytic_information(
    backend_params: np.ndarray, endog: np.ndarray, exog: np.ndarray, offset=0.0
) -> np.ndarray:
    """Observed curvature in log dispersion, rescaled for the backend's alpha VCE."""
    from scipy import special

    k = exog.shape[1]
    beta = np.asarray(backend_params[:k], dtype=float)
    alpha = float(backend_params[k])
    if not np.isfinite(alpha) or alpha <= 0.0:
        raise ValueError("alpha must be positive")
    lnalpha = float(np.log(alpha))
    a = alpha
    mu = np.exp(exog @ beta + offset)
    responses = np.asarray(endog, dtype=float).reshape(-1)
    D = 1.0 + a * mu

    size = k + 1
    hessian = np.zeros((size, size))

    weight_bb = -mu * (1.0 + a * responses) / D**2
    hessian[:k, :k] = (exog * weight_bb[:, None]).T @ exog

    cross = exog.T @ (-a * mu * (responses - mu) / D**2)
    hessian[:k, k] = cross
    hessian[k, :k] = cross

    def score_phi(value: float) -> float:
        aa = float(np.exp(value))
        dd = 1.0 + aa * mu
        return float(
            np.sum(
                -(1.0 / aa)
                * (special.digamma(responses + 1.0 / aa) - special.digamma(1.0 / aa))
                + (1.0 / aa) * np.log(dd)
                - mu / dd
                + responses
                - responses * aa * mu / dd
            )
        )

    if a > 1e-5:
        r = 1.0 / a
        psi = special.digamma(responses + r) - special.digamma(r)
        trigamma = special.polygamma(1, responses + r) - special.polygamma(1, r)
        hessian[k, k] = np.sum(
            -a * mu * (responses - mu) / D**2 + mu / D
            + r * (psi - np.log1p(a * mu)) + r**2 * trigamma
        )
    else:
        # Keep the boundary path separate from interior log-alpha curvature.
        step = 1e-6
        hessian[k, k] = (score_phi(lnalpha + step) - score_phi(lnalpha - step)) / (2 * step)
    hessian = (hessian + hessian.T) / 2.0

    jacobian = np.ones(size)
    jacobian[-1] = 1.0 / a
    return -hessian * jacobian[:, None] * jacobian[None, :]


class NegativeBinomialNB1(_DiscreteBase):
    """Negative binomial regression with a CONSTANT dispersion (Stata ``nbreg, dispersion(constant)``).

    NB1 has ``Var = mu (1 + delta)``, so the variance is linear in the mean; Stata's default NB2 has
    ``Var = mu + alpha mu^2``. They are different models with different likelihoods, which is why this is a
    separate class rather than a flag on :class:`NegativeBinomial`.

    The likelihood and score are transcribed from ``nbreg_al.ado`` (lines 19-52), including the
    parameterisation that is easy to miss: the gamma terms involve

        m = exp(xb - lndelta) = mu / delta

    not ``mu``. Using ``mu`` there still converges and reports plausible coefficients -- it just fits a
    different model, and the mismatch only shows up when the likelihood is compared at STAT'S estimates.

    Verified on the sweep's own data against a live Stata: coefficients 5.8e-10, ``delta`` 6.0e-10,
    log-likelihood 2.3e-14.

    Parameters
    ----------
    endog : array-like
        Count response, length ``n``.
    exog : array-like
        Design matrix ``n x k`` (no intercept added; use ``from_formula``).
    param_names : list of str or None, optional
        Names for the ``k`` design columns.
    freq_weights : array-like or None, optional
        Frequency weights (Stata ``[fw]``); accepted for NB1 as measured.
    exposure : array-like or None, optional
        Log-exposure offset with coefficient fixed at 1.
    offset : array-like or None, optional
        Known offset in the linear index.

    Returns
    -------
    StataResults
        Coefficients, the ``/lndelta`` dispersion parameter and Stata ``nbreg,
        dispersion(constant)`` ``e()`` scalars.

    See Also
    --------
    NegativeBinomial : NB2 alternative (Stata ``nbreg`` default).

    Notes
    -----
    Mirrors Stata's ``nbreg, dispersion(constant)`` (``nbreg_al.ado``). The
    likelihood uses ``m = mu / delta`` in the gamma terms, not ``mu``.
    Verified against live Stata: coefficients 5.8e-10, delta 6.0e-10,
    log-likelihood 2.3e-14. ``cov_type='robust'`` is the ML sandwich
    (``ML_ROBUST``), not HC0/HC1.

    Examples
    --------
    Pseudocode (not executed)::

        res = NegativeBinomialNB1.from_formula("y ~ x", data).fit()
        res.params  # Stata: nbreg y x, dispersion(constant)
    """

    _stata_command = "nbreg"
    #: pweight dispatch token for `westata.estimators.weighted`.
    _pweight_link = "nb1"
    #: STATA ACCEPTS fweight FOR THE NB1 VARIANT TOO -- MEASURED on StataNow 19.5:
    #: `nbreg ynb x [fw=w], dispersion(constant)` reports e(N)=1000 and
    #: b = 0.50465672, 0.26345704, -0.03857148 against 0.49682972, 0.26855255, -0.14051723 unweighted.
    _supports_freq_weights = True
    _aux_count = 1

    def _extra_param_names(self, count: int) -> list[str]:
        # Stata reports NB1's dispersion as /lndelta, and also e(delta).
        if count == 1:
            return ["/lndelta"]
        return super()._extra_param_names(count)

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Any = None,
        ssc: Any = None,
        *,
        maxiter: int = 200,
        tol: float | None = None,
        strict: bool = False,
    ) -> StataResults:
        """Maximum likelihood by Newton on the analytic score and information.

        ``cov_type`` accepts the same five values as the other ML families:
        ``"nonrobust"`` (default, observed information), ``"robust"`` (Stata's ``vce(robust)``),
        ``"cluster"`` (Stata's ``vce(cluster g)``, which needs ``cov_kwds={"groups": ...}``), and the
        statsmodels-compatible ``"HC0"``/``"HC1"``. See ``_nb1_robust_covariance`` for the measured
        small-sample factors.
        """

        if getattr(self, "_pweight", None) is not None:
            # The base class's weighted branch is unreachable from here because THIS class overrides
            # `fit`; without this dispatch a pweight call returned an unweighted answer with
            # e(vce)="oim" (measured). Same lesson as error.md #36: an override shadows the base.
            requested = "nonrobust" if cov_type is None else str(cov_type).strip()
            canonical = self._canonical_cov(requested)
            return self._fit_with_pweight(
                requested, maxiter, tol, canonical, dict(cov_kwds or {})
            )

        if getattr(self, "_weight_type", None) == "iweight":
            # Same reason as the base class: an iweight needs the w**2 meat and cannot be replaced by
            # expanding rows. `_fit_with_pweight` reads `_freq_weights` for it.
            requested = "nonrobust" if cov_type is None else str(cov_type).strip()
            canonical = self._canonical_cov(requested)
            return self._fit_with_pweight(
                requested, maxiter, tol, canonical, dict(cov_kwds or {})
            )

        requested = "nonrobust" if cov_type is None else str(cov_type).strip()
        canonical = self._canonical_cov(requested)
        cov_kwds = dict(cov_kwds or {})
        groups = _cluster_groups(cov_kwds) if canonical == "cluster" else None
        del ssc

        y = np.asarray(self._y, dtype=float)
        X = np.asarray(self._X, dtype=float)
        # FREQUENCY WEIGHTS EXPAND THE ROWS, the same convention `_weighted` uses for the binary
        # family and for NB2. MEASURED on StataNow 19.5: `nbreg ynb x [fw=w], dispersion(constant)`
        # reports e(N)=1000 on a 400-row sample with weights 1..4 and b = 0.50465672, 0.26345704,
        # -0.03857148, against 0.49682972, 0.26855255, -0.14051723 unweighted. Without the expansion
        # the flag let the call through and this method fitted the UNWEIGHTED sample.
        if getattr(self, "_freq_weights", None) is not None:
            rows = self._order_rows()
            if rows is not None:
                if groups is not None and groups.size == y.size:
                    groups = groups[rows]
                    cov_kwds["groups"] = groups
                y = y[rows]
                X = X[rows]
        k = X.shape[1]

        if groups is not None and groups.size != y.size:
            raise ConsistencyError(
                "nbreg (dispersion(constant)): cov_kwds['groups'] has "
                f"{groups.size} entries but the model has {y.size} observations"
            )

        # Start from the Poisson fit for b, and delta = 1 for the dispersion, which is where Stata starts.
        from westata.estimators.discrete import Poisson as _Poisson

        poisson = _Poisson(y, X, param_names=list(self._param_names)).fit()
        theta = np.concatenate(
            [np.asarray(poisson.params, dtype=float)[:k], [np.log(1.0)]]
        )

        solution = None
        if tol is None and maxiter > 0:
            expanded = self._freq_weights is not None and len(y) != np.count_nonzero(self._freq_weights)
            try:
                with np.errstate(over="raise", divide="raise", invalid="raise"):
                    solution = _nb1_default_fit(y, X, theta[:-1], maxiter, expanded)
            except (np.linalg.LinAlgError, FloatingPointError):
                pass
        if solution is None:
            theta, converged = _nb1_newton_maximise(
                theta, y, X, maxiter=maxiter, tol=1e-12 if tol is None else tol
            )
        else:
            theta, iterations = solution
            converged = True

        if not converged:
            message = "nbreg (dispersion(constant)): the optimiser did not converge"
            if strict:
                from westata.errors import ConvergenceError

                raise ConvergenceError(message)
            import warnings

            warnings.warn(message, RuntimeWarning, stacklevel=2)

        llf = _nb1_loglike(theta, y, X)
        if canonical == "nonrobust":
            information = _nb1_information(theta, y, X)
            try:
                covariance = np.linalg.inv(information)
            except np.linalg.LinAlgError:
                covariance = np.linalg.pinv(information)
        else:
            covariance = _nb1_robust_covariance(
                theta, y, X, canonical, cov_kwds
            )

        # `e(V)` is on the /lndelta scale, so its standard error is the plain diagonal: Stata prints
        # /lndelta -.2037068 with SE .1614197, which is the untransformed one. `e(delta)` is displayed as a
        # SEPARATE quantity with its own delta-method SE (.1316703). Transforming `e(V)` here conflated the
        # two and put delta's SE under the /lndelta name -- 18.4% wrong.
        lndelta = float(theta[k])
        delta = float(np.exp(lndelta))
        scaled_covariance = covariance

        names = list(self._param_names) + ["/lndelta"]
        params = theta.copy()

        # Model test against the constant-only fit, as Stata reports LR chi2.
        #
        # THE CONSTANT-ONLY MODEL IS A FIT, NOT A FORMULA. It was previously evaluated at
        # b = log(mean(y)) with the dispersion held at the full-model estimate, which is neither the
        # maximiser nor what `nbreg.ado` does: Stata runs "Fitting constant-only model" as a full ml
        # fit of the intercept AND /lndelta. The two differ by 10.7 log-likelihood units on the
        # 600-observation sample, and the reported LR chi2 came out 171.858 against Stata's 147.182.
        # Maximising reproduces 147.1816575709349 versus Stata's 147.181657570935613 (1e-13). The
        # Poisson constant-only likelihood that `e(ll_c)` holds is a DIFFERENT quantity -- 101.21 here
        # -- so it cannot stand in for this one.
        constant_only = _nb1_constant_only_loglike(y)
        # The shared rule (R6.1) rather than a local ``name != "Intercept"``: array-built models name
        # their constant ``_cons``/``const`` (or anything, when the caller passes no names), and the
        # hand-rolled test kept such a constant in the slope block -- which put nonsense in ``df_m``
        # and in the Wald statistic, since the intercept was then tested like a regressor.
        slopes = _slope_positions(names)
        hascons = 1 if len(slopes) < len(names) - 1 else 0
        # Stata's model test follows the VCE, like every other ML command here: the default observed
        # information reports the likelihood ratio against the constant-only fit, and asking for a
        # robust or clustered VCE switches the header to a slope-block Wald chi2. Measured on the
        # 600-observation sample: `vce(robust)` prints "Wald chi2(2) = 150.437458" and
        # `vce(cluster g)` "Wald chi2(2) = 147.768861", both with e(chi2type) = "Wald", against
        # "LR chi2(2) = 147.181658" for the default. Unlike `_model_test`, df here stays the slope
        # count either way -- `nbreg` does not deduct k_aux from a Wald statistic.
        robust = canonical != "nonrobust"
        if robust:
            chi2type = "Wald"
            chi2 = _wald_statistic(params, covariance, slopes)
        else:
            chi2type = "LR"
            chi2 = 2.0 * (llf - constant_only) if np.isfinite(constant_only) else float("nan")
        from scipy import stats as _stats

        p_chi2 = float(_stats.chi2.sf(chi2, len(slopes))) if slopes else float("nan")

        e: dict[str, Any] = {
            "N": int(y.size),
            "ll": llf,
            "ll_0": constant_only,
            "chi2": chi2,
            "chi2type": chi2type,
            "p": p_chi2,
            "df_m": len(slopes),
            "rank": params.size,
            # ``k_aux`` is the count of non-regressor parameters -- nbreg.ado stores it because
            # `ml` reports the auxiliary parameters separately from the coefficients.
            "k_aux": int(params.size - len(slopes) - (1 if hascons else 0)),
            "ic": iterations if solution is not None else float("nan"),
            "converged": int(converged),
            "lndelta": lndelta,
            "delta": delta,
            # Stata's e(delta) SE is the delta-method one, displayed next to delta rather than in e(V).
            "sedelta": float(abs(delta) * np.sqrt(max(covariance[k, k], 0.0))),
            "dispersion": "constant",
            # ``nbreg.sthlp`` documents e(vce)/e(vcetype); measured with a live Stata:
            #   dispersion(constant)          -> e(vce)="oim",    e(vcetype)=""
            #   ... vce(robust)               -> e(vce)="robust", e(vcetype)="Robust"
            #   ... vce(cluster g)            -> e(vce)="cluster", e(vcetype)="Robust"
            "vce": _ml_vce_label(canonical),
            "vcetype": _ml_vcetype_label(canonical),
        }
        # e(wtype)/e(wexp): this method overrides `fit`, so the shared `_weight_macros` call the
        # base path makes never runs here. MEASURED: `nbreg ynb x [fw=w], dispersion(constant)`
        # stores e(wtype)="fweight" and e(wexp)="= w" on StataNow 19.5; without this the fit
        # honoured the weights but reported NEITHER macro, which reads as an unweighted fit.
        e.update(_weight_macros(self))
        if groups is not None:
            # ``xtreg``/``regress`` record the cluster count; Stata's own header prints
            # "(Std. err. adjusted for 7 clusters in g)" for nbreg too, so the count is part of the
            # documented surface even though the macro name is generic.
            e["N_clust"] = int(np.unique(groups).size)

        fittedvalues = np.exp(X @ theta[:k])
        residual = y - fittedvalues

        return StataResults(
            params=params,
            param_names=names,
            cov=scaled_covariance,
            resid=residual,
            fittedvalues=fittedvalues,
            nobs=int(y.size),
            df_resid=float(y.size - params.size),
            df_model=float(len(slopes)),
            dist="z",
            model_name=self._model_name or "Negative binomial (NB1)",
            cov_type=_cov_type_label(canonical),
            e=e,
            design_matrix=(X, list(self._param_names)),
            model_data=self._model_data,
        )


class NegativeBinomial(_DiscreteBase):
    """Negative binomial regression (Stata ``nbreg``).

    statsmodels parameterises the dispersion as ``alpha`` (``Var = mu +
    alpha*mu^2``), the same as Stata's default ``nbreg`` output.  ``bfgs`` is
    used rather than Newton: the alpha parameter makes the Newton step diverge
    when started from the Poisson fit, which is statsmodels' own
    ``NegativeBinomial.fit`` default for this reason.

    Parameters
    ----------
    endog : array-like
        Count response, length ``n``.
    exog : array-like
        Design matrix ``n x k`` (no intercept added; use ``from_formula``).
    param_names : list of str or None, optional
        Names for the ``k`` design columns.
    freq_weights : array-like or None, optional
        Frequency weights (Stata ``[fw]``).
    exposure : array-like or None, optional
        Log-exposure offset with coefficient fixed at 1.
    offset : array-like or None, optional
        Known offset in the linear index.

    Returns
    -------
    StataResults
        Coefficients, the ``/lnalpha`` dispersion parameter and Stata ``nbreg``
        ``e()`` scalars.

    See Also
    --------
    NegativeBinomialNB1 : NB1 alternative (Stata ``dispersion(constant)``).

    Notes
    -----
    Mirrors Stata's ``nbreg`` (NB2, ``Var = mu + alpha*mu^2``). BFGS is used
    with multiple starts. A stalled interior fit is retried with Newton. ``cov_type='robust'``
    is the dedicated ML sandwich (``ML_ROBUST``), not HC0/HC1.

    Examples
    --------
    Pseudocode (not executed)::

        res = NegativeBinomial.from_formula("y ~ x", data).fit()
        res.params  # Stata: nbreg y x
    """

    #: statsmodels estimates ALPHA, so the reported dispersion is its log; the resampling path has to
    #: convert it, while the zero-inflated models (which carry lnalpha directly) must not be touched.
    _dispersion_is_alpha = True

    @staticmethod
    def _adjust_poisson_limit(result, e, cov, names, llf):
        """Estimate NB2 ranks at the Poisson boundary for unconstrained fits."""
        if not any(name in ("Intercept", "_cons", "const") for name in names):
            return
        model = result.model
        y = np.asarray(model.endog)
        # At alpha=0 twice the dispersion score is sum((y-mu)^2-y).
        # statsmodels stores log exposure and expands frequency weights.
        offset = np.broadcast_to(np.asarray(_count_shift(model)), y.shape)
        scale = np.exp(offset - offset.max())
        mu0 = scale * (y.sum() / scale.sum())
        if np.sum((y - mu0) ** 2 - y) <= 0:
            e["rank0"] = 1

        if not (e.get("alpha", np.inf) < 1e-5 and llf <= e.get("ll_c", -np.inf)):
            return
        if np.sum((y - result.predict()) ** 2 - y) > 0:
            return
        rank = len(names) - 1
        # A small alpha alone is ambiguous. Keep the fitted covariance when
        # dropping dispersion would leave no LR dimension for a slope.
        if rank > 1 and rank <= e["rank0"]:
            return
        dispersion = names.index("/lnalpha")
        cov[dispersion, :] = cov[:, dispersion] = 0.0
        e["rank"] = rank
        if e["chi2type"] == "LR" and rank > e["rank0"]:
            e["df_m"] = rank - e["rank0"]
            e["p"] = _chi2_pvalue(e["chi2"], e["df_m"])

    def _information(self, model: Any, params: np.ndarray) -> np.ndarray:
        """Evaluate NB2 curvature at the same shifted predictor used for estimation."""

        try:
            endog = np.asarray(model.endog, dtype=float).reshape(-1)
            exog = np.asarray(model.exog, dtype=float)
            values = np.asarray(params, dtype=float).copy()
            if bool(getattr(model, "_transparams", False)):
                # The backend is on a log scale; the analytic form expects alpha itself.
                values[-1] = float(np.exp(values[-1]))
            return _nb2_analytic_information(
                values, endog, exog, _count_shift(model)
            )
        except Exception:  # noqa: BLE001
            return super()._information(model, params)

    _stata_command = "nbreg"
    #: pweight dispatch token for `westata.estimators.weighted`.
    _pweight_link = "nb2"
    #: STATA ACCEPTS fweight FOR nbreg -- MEASURED on StataNow 19.5 (400 rows, weights 1..4):
    #: `nbreg ynb x [fw=w]` reports e(N)=1000 and b = 0.55579908, 0.23517676, -0.48556033, against
    #: 0.53847032, 0.24501431, -0.59849447 for the unweighted fit. iweight and pweight are accepted
    #: too (both e(N)=400, the ROW count), while aweight is refused with r(101). This flag only turns
    #: on the fweight path; `aweight` stays refused by the shared validation.
    _supports_freq_weights = True
    _optimizer = "bfgs"
    _aux_count = 1

    def _fit_default_backend(self, model: Any, maxiter: int) -> Any:
        try:
            with np.errstate(over="raise", invalid="raise", divide="raise"):
                fit = self._interior_fit(model, maxiter)
            if fit is not None:
                return fit
        except (ValueError, FloatingPointError, np.linalg.LinAlgError, OverflowError):
            pass
        return super()._fit_default_backend(model, maxiter)

    def _interior_fit(self, model: Any, maxiter: int) -> Any:
        """Initialize from Poisson and the constant-only NB2 likelihood."""
        from statsmodels.base.model import LikelihoodModelResults
        from statsmodels.discrete.discrete_model import NegativeBinomialResults, Poisson

        y, x = model.endog, model.exog
        const = model.data.const_idx
        if maxiter < 1 or y.mean() <= 0:
            return None
        poisson = _poisson_newton(self._weighted(Poisson), maxiter)
        if poisson is None or np.sum((y - poisson.predict()) ** 2 - y) <= 0:
            return None
        start = np.r_[poisson.params, 0.0]
        ll0 = None
        shift = _count_shift(model)
        if const is not None:
            null = type(model)(y, np.ones((len(y), 1)), offset=np.broadcast_to(shift, y.shape))
            intercept = np.log(y.mean() / np.mean(np.exp(shift)))
            solution = _nb2_newton(null, np.array([intercept, 0.0]), maxiter)
            if solution is None:
                return None
            base, _ = solution
            ll0 = null.loglike(base)
            start[const] += (base[0] - np.mean(x @ start[:-1])) / x[0, const]
            start[-1] = np.log(base[-1])
            model._transparams = False
            # nbreg compares the frequency-expanded count with the number
            # of positive-weight rows before accepting the Poisson start.
            expanded = self._freq_weights is not None and len(y) != np.count_nonzero(self._freq_weights)
            if expanded or model.loglike(np.r_[start[:-1], base[-1]]) <= ll0:
                start[:-1] = 0.0
                start[const] = base[0] / x[0, const]

        solution = _nb2_newton(model, start, maxiter)
        if solution is None:
            return None
        params, iterations = solution
        if model.loglike(params) <= poisson.llf:
            return None
        info = self._information(model, params)
        np.linalg.cholesky(info)
        fit = LikelihoodModelResults(model, params, np.linalg.inv(info))
        fit.mle_retvals = {"converged": True, "iterations": iterations}
        result = NegativeBinomialResults(model, fit)
        if ll0 is not None:
            result.set_null_options(llnull=ll0)
        return result

    def _fit_backend(self, model: Any, maxiter: int, tol: float) -> Any:
        """Multi-start fit: a single BFGS run lands in a POOR local optimum for NB2.

        Measured on `nbreg mpg weight foreign` over auto.dta: the default start stops at
        alpha = 1.0513 with log likelihood -302.329467, while the likelihood at alpha -> 0 is
        -196.1299 -- which is what Stata reports (-196.12988). The likelihood itself is right (the
        probe agrees to 1e-4 at alpha = 1e-9); BFGS simply never walks toward the boundary.

        So the fit is restarted from several dispersions and the run with the HIGHEST likelihood
        wins. That is not a guess: the objective is the same every time and only the starting point
        changes, so the selected optimum is the best of the ones actually reached.
        """

        best = super()._fit_backend(model, maxiter, tol)
        best_ll = float(getattr(best, "llf", -np.inf))
        # The start list stops at 1e-9, NOT lower, and 1e-9 is where Stata's own answer sits
        # (alpha = 1.03e-09). Below it the gamma terms in the NB2 likelihood suffer catastrophic
        # cancellation: with the coefficients held fixed, the computed likelihood reads -196.1290
        # at 1e-10, a SPURIOUSLY HIGHER -195.9622 at 1e-12, then collapses to -206.9264 at 1e-14.
        # Selecting the maximum without that bound therefore reports a boundary artefact as the
        # best fit, which is worse than the local optimum it replaced.
        #
        # THE COMPARISON NEEDS A GENEROUS TOLERANCE, because near alpha -> 0 the computed
        # likelihood stops being trustworthy. Measured on the reference count data (true
        # alpha = 6.1e-06, Stata ll = -569.0777629): the default start gives -569.07782106, the
        # 1e-6 start -569.07775974, and the 1e-9 start -569.07729352 -- a gap of 5.3e-04 that is
        # entirely numerical, since the likelihood there is flat in alpha.
        #
        # The auto.dta case that motivated this work gains SIXTY units (-302 -> -196), so a
        # threshold of 1e-3 separates a real improvement from boundary noise by five orders of
        # magnitude in each direction.
        _IMPROVEMENT = 1e-3
        # The coefficients are held at the FIRST fit's values, not at whatever `best` currently is:
        # seeding from `best.params` would carry a boundary dispersion forward and every restart
        # would begin at the boundary it is meant to test.
        _base_params = np.asarray(best.params, dtype=float).copy()
        for start_alpha in (1e-1, 1e-3, 1e-6, 1e-9):
            try:
                start = _base_params.copy()
                start[-1] = start_alpha
                candidate = model.fit(
                    method=self._optimizer,
                    maxiter=maxiter,
                    disp=0,
                    cov_type="nonrobust",
                    use_t=False,
                    start_params=start,
                    gtol=1e-7,
                )
            except Exception:  # pragma: no cover - a start that will not fit
                continue
            candidate_ll = float(getattr(candidate, "llf", -np.inf))
            if np.isfinite(candidate_ll) and candidate_ll > best_ll + _IMPROVEMENT:
                best, best_ll = candidate, candidate_ll
        # With badly scaled regressors BFGS can return the starting dispersion
        # unchanged (auto.dta, price ~ weight + foreign). Newton uses the curvature
        # in the original alpha coordinates. Never trade a usable fit for a failed
        # step or for cancellation near the Poisson limit.
        if not best.mle_retvals.get("converged", False) and best.params[-1] > 1e-5:
            try:
                candidate = model.fit(
                    start_params=np.asarray(best.params, dtype=float).copy(),
                    method="newton", maxiter=maxiter, tol=tol, disp=0, use_t=False,
                )
                if (
                    candidate.mle_retvals.get("converged", False)
                    and np.isfinite(candidate.params).all()
                    and candidate.params[-1] > 1e-5
                    and np.isfinite(candidate.llf)
                    and candidate.llf > best_ll
                ):
                    return candidate
            except (np.linalg.LinAlgError, ValueError, FloatingPointError, OverflowError):
                pass
        return best

    def _extra_param_names(self, count: int) -> list[str]:
        # Stata reports nbreg's dispersion as /lnalpha.
        if count == 1:
            return ["/lnalpha"]


    def _rescale_extra_params(
        self,
        params: np.ndarray,
        cov: np.ndarray,
        names: list[str],
    ) -> tuple[np.ndarray, np.ndarray]:
        """Convert statsmodels' ``alpha`` to Stata's ``lnalpha``.

        The likelihood is identical (the dispersion enters as ``1/alpha``), but
        statsmodels estimates ``alpha`` while ``nbreg`` reports ``ln(alpha)``.
        Reporting alpha under a ``/lnalpha`` label would be a units mismatch, so
        the value and its variance are transformed by the delta method.
        """

        if "/lnalpha" not in names:
            return params, cov

        position = names.index("/lnalpha")
        alpha = float(params[position])
        if alpha <= 0:
            return params, cov

        adjusted_params = np.asarray(params, dtype=float).copy()
        adjusted_cov = np.asarray(cov, dtype=float).copy()
        adjusted_params[position] = float(np.log(alpha))

        # delta method: d ln(a)/da = 1/a
        jacobian = 1.0 / alpha
        adjusted_cov[position, :] *= jacobian
        adjusted_cov[:, position] *= jacobian
        return adjusted_params, adjusted_cov

    def _make_sm_model(self) -> Any:
        import statsmodels.api as sm

        # THROUGH `_weighted`, like Poisson and the binary family. Building the model directly was
        # silently wrong once fweights were enabled for NB2: the flag let the call through but this
        # line ignored the weights, so `nbreg y x [fw=w]` returned e(N)=400 and the UNWEIGHTED
        # coefficients -- a weighted invocation reporting an unweighted answer, with no error.
        return self._weighted(sm.NegativeBinomial)

    def _comparison_loglik(self, llf: float) -> float | None:
        """``e(ll_c)``: the Poisson fit of the same regressors.

        ``nbreg.ado:215-228`` fits ``poisson y xvars`` before the negative
        binomial and stores that log-likelihood as ``llp``; ``nbreg.ado:377``
        then sets ``e(ll_c) = llp``.  The Poisson model is the ``alpha = 0``
        special case, so it is the natural comparison for the LR test that
        ``e(chi2_c)`` reports -- a test of whether the dispersion is needed at
        all.

        Verified against ``nbreg.json``: its ``chi2_c`` = 96.45036022672957
        equals ``2*(ll - ll_c)`` = ``2*(-976.791299423244 + 1025.0164795366088)``
        exactly.
        """

        try:
            import statsmodels.api as sm

            poisson = self._weighted(sm.Poisson).fit(disp=False, maxiter=200)
            candidate = float(poisson.llf)
        except Exception:  # noqa: BLE001 - omitting the keys is better than guessing
            return None
        return candidate if np.isfinite(candidate) else None

    def _backend_cov(
        self,
        model: Any,
        params: np.ndarray,
        canonical: str,
        cov_kwds: Mapping[str, Any],
    ) -> np.ndarray:
        """Sandwich in ``alpha`` space; the caller delta-transforms it.

        statsmodels' ``NegativeBinomial`` carries a ``_transparams`` flag: when
        true the last parameter is ``ln(alpha)``, and both ``score_obs`` and
        ``hessian`` are written for that scale; when false they expect ``alpha``
        itself.  ``fit`` flips the flag to false and reports ``alpha``, and
        :meth:`_rescale_extra_params` then converts to ``lnalpha``.  The VCE has
        to be taken on the *same* scale the backend reports, so the flag is
        normalised to false here and the delta transform happens exactly once,
        in ``_rescale_extra_params``.
        """

        model._transparams = False
        return super()._backend_cov(model, params, canonical, cov_kwds)


# ------------------------------------------------------------- ordered models
def _to_cut_points(
    params: np.ndarray, cov: np.ndarray, n_cuts: int
) -> tuple[np.ndarray, np.ndarray]:
    """Convert statsmodels' threshold parameterisation into cut points.

    statsmodels stores ``[c1, log(c2 - c1), log(c3 - c2), ...]`` so the
    thresholds stay monotone without constraints; Stata reports
    ``c1, c2, c3, ...`` directly.

    Two separate bugs used to live here, and both are fixed:

    1. ``theta = params[n_slopes:]`` used to be a numpy **view**, so
       ``params[n_slopes:] = cuts`` silently overwrote ``theta`` too and the
       ``exp()`` below was applied to *cut points* rather than log-gaps.
    2. Only the ``(cut, cut)`` block was transformed.  The slope-by-cut
       cross-block ``cov[:ns, ns:]`` was left in the old parameterisation, so
       every ``lincom``/``test`` mixing a slope with a cut was wrong even when
       the cut variances happened to look plausible.

    The Jacobian follows from ``cut_k = theta_0 + sum_{j<=k} exp(theta_j)``
    (``theta_0`` *is* ``c1`` in statsmodels' parameterisation)::

        J[k, 0] = 1
        J[k, j] = exp(theta_j)   for 1 <= j <= k
        J[k, j] = 0              otherwise

    so every cut inherits all of ``theta_0`` but only the earlier increments.
    Verified against StataNow 19.5: with this Jacobian the whole ``e(V)`` --
    slopes, cuts, and both cross-blocks -- reproduces Stata's to ~1e-9.
    """

    params = np.asarray(params, dtype=float).copy()
    cov = np.asarray(cov, dtype=float).copy()
    n_slopes = params.size - n_cuts
    theta = params[n_slopes:].copy()  # copy: ``params`` is overwritten below

    cuts = np.empty(n_cuts, dtype=float)
    cuts[0] = theta[0]
    for k in range(1, n_cuts):
        cuts[k] = cuts[k - 1] + np.exp(theta[k])
    params[n_slopes:] = cuts

    jacobian = np.zeros((n_cuts, n_cuts), dtype=float)
    jacobian[:, 0] = 1.0
    for k in range(1, n_cuts):
        jacobian[k, 1 : k + 1] = np.exp(theta[1 : k + 1])

    transform = np.zeros_like(cov)
    transform[:n_slopes, :n_slopes] = np.eye(n_slopes)
    transform[n_slopes:, n_slopes:] = jacobian
    transformed = transform @ cov @ transform.T
    return params, (transformed + transformed.T) / 2.0


def _density(kind: str, value: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """``(f, f')`` of the standard logistic or standard normal distribution."""

    from scipy import stats

    if kind == "logit":
        cdf = 1.0 / (1.0 + np.exp(-value))
        density = cdf * (1.0 - cdf)
        return density, density * (1.0 - 2.0 * cdf)
    density = stats.norm.pdf(value)
    # ``-value * density`` warns "invalid value encountered in multiply" when ``value``
    # holds +-inf: ``pdf(inf)`` is 0 and ``inf * 0`` is nan. The correct derivative at
    # infinity is 0, and the identity ``phi'(z) = -z phi(z)`` holds in the limit, so the
    # product is computed where it is finite and zeroed elsewhere. This reproduced for any
    # ordered-PROBIT outcome (ologit's logistic branch does not hit it) and is what made a
    # clean run emit a warning on correct numbers.
    with np.errstate(invalid="ignore"):
        derivative = -value * density
    derivative = np.where(np.isfinite(derivative), derivative, 0.0)
    return density, derivative


def _cdf(kind: str, value: np.ndarray) -> np.ndarray:
    from scipy import stats

    limit = np.where(np.isneginf(value), -np.inf, value)
    if kind == "logit":
        out = 1.0 / (1.0 + np.exp(-np.clip(limit, -700.0, 700.0)))
    else:
        out = stats.norm.cdf(limit)
    return np.asarray(out, dtype=float)



def _ordered_row_loglike_for_weights(
    y: "np.ndarray",
    design: "np.ndarray",
    theta: "np.ndarray",
    codes: "np.ndarray",
    n_cuts: int,
    link: str,
) -> "np.ndarray":
    """Per-observation ordered log-likelihood; thin wrapper so `discrete` need not import scipy.stats."""

    from westata.estimators.weighted import _ordered_row_loglike

    return _ordered_row_loglike(y, design, theta, codes, n_cuts, link=link)



def _multinomial_weighted_loglike(
    codes: "np.ndarray",
    design: "np.ndarray",
    theta: "np.ndarray",
    n_outcomes: int,
) -> "np.ndarray":
    """Per-observation weighted-mlogit log-likelihood; re-exported for the pweight path."""

    from westata.estimators.weighted import _multinomial_row_loglike

    return _multinomial_row_loglike(codes, design, theta, n_outcomes)


class _OrderedInterval:
    """Per-observation quantities of the ordered likelihood at ``params``.

    ``params`` is ``[beta, cut1, cut2, ...]``: already on Stata's scale, which
    is what lets the derivatives below be used directly for Stata's ``e(V)``.
    """

    def __init__(
        self,
        kind: str,
        codes: np.ndarray,
        exog: np.ndarray,
        params: np.ndarray,
        offset: "np.ndarray | None" = None,
    ) -> None:
        self.kind = kind
        self.exog = exog
        #: ``ologit ..., offset()`` shifts the latent index. It must be added HERE -- the one place the
        #: ordered likelihood, its score and its Hessian all take their linear predictor from -- because a
        #: shift present in only some of them leaves the Newton polish optimising a different function
        #: than the one BFGS started on. That is exactly what happened before this parameter existed:
        #: `_newton_polish` recomputed the optimum without the shift and the option silently had no effect.
        self.offset = offset
        n_obs, n_slopes = exog.shape
        self.n_slopes = n_slopes
        self.beta = params[:n_slopes]
        self.cuts = params[n_slopes:]
        n_cuts = self.cuts.size
        # ``codes`` are already 0-based (see ``_category_codes``); the ordered
        # likelihood does not care what the labels are, only their order.
        self.index = np.asarray(codes, dtype=int)
        if self.index.size != n_obs:
            raise ConsistencyError(
                "ordered model: the category codes and the design matrix "
                f"describe different samples ({self.index.size} vs {n_obs})"
            )
        if np.any(self.index < 0) or np.any(self.index > n_cuts):
            raise ConsistencyError(
                "ordered model: the outcome has values outside the fitted "
                "category range"
            )
        self.linear = exog @ self.beta
        if self.offset is not None:
            shift = np.asarray(self.offset, dtype=float).reshape(-1)
            if shift.size != n_obs:
                raise ConsistencyError(
                    "ordered model: the offset has "
                    f"{shift.size} entries but the design has {n_obs} rows"
                )
            self.linear = self.linear + shift

        self.has_lower = self.index > 0
        self.has_upper = self.index < n_cuts
        lower = np.where(self.has_lower, self.cuts[np.maximum(self.index - 1, 0)], -np.inf)
        upper = np.where(self.has_upper, self.cuts[np.minimum(self.index, n_cuts - 1)], np.inf)
        self.lower = lower
        self.upper = upper

        self.upper_density, self.upper_deriv = _density(kind, upper - self.linear)
        self.lower_density, self.lower_deriv = _density(kind, lower - self.linear)
        self.upper_density[~self.has_upper] = 0.0
        self.upper_deriv[~self.has_upper] = 0.0
        self.lower_density[~self.has_lower] = 0.0
        self.lower_deriv[~self.has_lower] = 0.0

        upper_cdf = _cdf(kind, upper - self.linear)
        lower_cdf = _cdf(kind, lower - self.linear)
        upper_cdf[~self.has_upper] = 1.0
        lower_cdf[~self.has_lower] = 0.0
        self.mass = np.maximum(upper_cdf - lower_cdf, 1e-300)

    @property
    def density_gap(self) -> np.ndarray:
        return self.upper_density - self.lower_density

    @property
    def deriv_gap(self) -> np.ndarray:
        return self.upper_deriv - self.lower_deriv


def _category_codes(endog: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Map ordered labels onto ``0..K-1`` by their sorted order.

    Stata orders categories by value, and so does statsmodels'
    ``OrderedModel``; the labels themselves (``0..3``, ``1..4``, ``"low"``...)
    never enter the likelihood.
    """

    values = np.asarray(endog, dtype=float).reshape(-1)
    categories = np.unique(values)
    codes = np.searchsorted(categories, values)
    return codes, categories


def _ordered_loglike(
    kind: str,
    codes: np.ndarray,
    exog: np.ndarray,
    params: np.ndarray,
    offset: "np.ndarray | None" = None,
) -> np.ndarray:
    return np.log(_OrderedInterval(kind, codes, exog, params, offset).mass)


def _ordered_score(
    kind: str,
    codes: np.ndarray,
    exog: np.ndarray,
    params: np.ndarray,
    offset: "np.ndarray | None" = None,
) -> np.ndarray:
    """Observation-wise score of the ordered likelihood at ``params``."""

    parts = _OrderedInterval(kind, codes, exog, params, offset)
    n_obs = exog.shape[0]
    score = np.zeros((n_obs, params.size), dtype=float)
    factor = parts.density_gap / parts.mass
    score[:, : parts.n_slopes] = -factor[:, None] * exog
    rows = np.arange(n_obs)
    upper_rows = rows[parts.has_upper]
    score[upper_rows, parts.n_slopes + parts.index[parts.has_upper]] += (
        parts.upper_density[parts.has_upper] / parts.mass[parts.has_upper]
    )
    lower_rows = rows[parts.has_lower]
    score[lower_rows, parts.n_slopes + parts.index[parts.has_lower] - 1] -= (
        parts.lower_density[parts.has_lower] / parts.mass[parts.has_lower]
    )
    return score


def _ordered_hessian(
    kind: str,
    codes: np.ndarray,
    exog: np.ndarray,
    params: np.ndarray,
    offset: "np.ndarray | None" = None,
) -> np.ndarray:
    """Analytic **observed** Hessian of the ordered likelihood.

    statsmodels' ``OrderedModel`` only supplies a numerical Hessian, and on the
    slope-by-cut cross-blocks that is the accuracy-limiting step: at
    ``epsilon=1e-4`` its ``e(V)`` is 4e-6 away from Stata and the error grows as
    the step shrinks (2.6e-4 at 1e-6).  Writing the Hessian out analytically
    reproduces Stata's ``e(V)`` to ~1e-13 *at Stata's own estimates*, which is
    what makes the 1e-9 target reachable at all.
    """

    parts = _OrderedInterval(kind, codes, exog, params, offset)
    n_obs, n_slopes = exog.shape
    hessian = np.zeros((params.size, params.size), dtype=float)

    weight = (
        parts.deriv_gap * parts.mass - parts.density_gap**2
    ) / parts.mass**2
    hessian[:n_slopes, :n_slopes] = (exog * weight[:, None]).T @ exog

    d_upper = -(
        (parts.upper_deriv * parts.mass - parts.density_gap * parts.upper_density)
        / parts.mass**2
    )
    # The lower bound is ``cut_{j-1} - xb``, so moving that cut *up* shrinks
    # the interval from below: dA/dcut_{j-1} = -f'(l) rather than +f'(l).
    d_lower = (
        parts.lower_deriv * parts.mass - parts.density_gap * parts.lower_density
    ) / parts.mass**2

    rows = np.arange(n_obs)
    for i in rows[parts.has_upper]:
        column = n_slopes + parts.index[i]
        hessian[:n_slopes, column] += d_upper[i] * exog[i]
        hessian[column, :n_slopes] += d_upper[i] * exog[i]
        hessian[column, column] += (
            parts.upper_deriv[i] * parts.mass[i] - parts.upper_density[i] ** 2
        ) / parts.mass[i] ** 2
    for i in rows[parts.has_lower]:
        column = n_slopes + parts.index[i] - 1
        hessian[:n_slopes, column] += d_lower[i] * exog[i]
        hessian[column, :n_slopes] += d_lower[i] * exog[i]
        hessian[column, column] += (
            -(parts.lower_deriv[i] * parts.mass[i] + parts.lower_density[i] ** 2)
            / parts.mass[i] ** 2
        )
    for i in rows[parts.has_upper & parts.has_lower]:
        upper_column = n_slopes + parts.index[i]
        lower_column = upper_column - 1
        value = parts.upper_density[i] * parts.lower_density[i] / parts.mass[i] ** 2
        hessian[upper_column, lower_column] += value
        hessian[lower_column, upper_column] += value
    return hessian


def _apply_ordered_or_display(result: "Any", level: float = 0.95) -> None:
    """Stata's ``ologit ..., or`` view: exponentiate the REGRESSORS and leave the cut points alone.

    MEASURED on StataNow 19.5 (400 rows, 3 categories). Stata prints

        y      | Odds ratio   Std. err.      z    P>|z|     [95% conf. interval]
        x      |   3.048036   .3640147     9.33   0.000     2.411929    3.851906
        /cut1  |  -1.010919   .1212976                     -1.248658     -.77318
        /cut2  |   .7566103   .1165029                      .5282689    .9849518

        Note: Estimates are transformed only in the first equation to odds ratios.

    Three facts the numbers confirm:

    * ``x`` becomes ``exp(b) = 3.048036`` with ``se = |exp(b)| * se_b = .3640147``;
    * ``/cut1`` and ``/cut2`` keep their RAW values and raw standard errors -- only their intervals are
      re-expressed, and at 95% rather than the ``level(99)`` run's 99%;
    * ``e(b)`` is unchanged by the option.

    The cut intervals are therefore ``b +/- z(0.975) * se`` even though the regressor's interval is the
    exp-transformed one. A reader who assumed the whole table was exponentiated would mis-report them.
    """

    names = [str(name) for name in result.param_names]
    params = np.asarray(result.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    transformed = np.array(params, dtype=float, copy=True)
    transformed_se = np.array(errors, dtype=float, copy=True)
    lower = np.empty(params.size, dtype=float)
    upper = np.empty(params.size, dtype=float)
    regressor_rows: list[int] = []
    cut_rows: list[int] = []
    from scipy import stats as _stats

    slope_critical = float(_stats.norm.ppf(0.5 + 0.95 / 2.0))
    cut_critical = float(_stats.norm.ppf(0.5 + level / 2.0))
    for index, name in enumerate(names):
        if name.startswith("/cut") or name.startswith("/"):
            # Cut points are NOT transformed; only their interval is reported.
            cut_rows.append(index)
            lower[index] = params[index] - cut_critical * errors[index]
            upper[index] = params[index] + cut_critical * errors[index]
            continue
        regressor_rows.append(index)
        ratio = float(np.exp(params[index]))
        transformed[index] = ratio
        transformed_se[index] = abs(ratio) * float(errors[index])
        lower[index] = float(np.exp(params[index] - slope_critical * errors[index]))
        upper[index] = float(np.exp(params[index] + slope_critical * errors[index]))
    result.or_b = transformed
    result.or_se = transformed_se
    result.or_ci = (lower, upper)
    result.or_rows = regressor_rows
    result.cut_rows = cut_rows
    # THE RENDERER READS THESE TWO FLAGS, NOT THE ARRAYS ABOVE. `or_b`/`or_se`/`or_ci` were computed and then
    # never consulted, so `ologit ..., or` produced a table identical to the plain fit -- the values existed and
    # nothing printed them. `_odds_ratio` selects the "Odds ratio" header and the exp() transform for the
    # regressor rows only; `_ordered_or_note` adds Stata's closing note about the cut points.
    result._odds_ratio = True
    result._ordered_or_note = (
        "Note: Estimates are transformed only in the first equation to odds ratios."
    )


class _Ordered(_DiscreteBase):
    """Shared implementation for ``ologit`` / ``oprobit``.

    The ordered model identifies location through its cut points, so
    statsmodels refuses a design matrix containing a constant.  Stata behaves
    equivalently: ``ologit`` reports no ``_cons``, only ``/cut1``, ``/cut2``,
    ...

    Both the point estimates and the VCE are handled here rather than through
    statsmodels' ``OrderedModel.fit`` covariance: the cut points are
    reparameterised (see :func:`_to_cut_points`) and the Hessian is the analytic
    one, because the numerical alternative cannot reach 1e-9.
    """

    _distribution = "probit"
    _optimizer = "bfgs"
    #: ologit/oprobit are the only discrete models that take an aweight; MEASURED on StataNow 19.5
    #: (`ologit y x [aw=w]` fits with e(wtype) = "aweight", `logit y x [aw=w]` raises r(101)).
    _accepts_aweight = True

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        param_names: list[str] | None = None,
        freq_weights: Any = None,
        exposure: Any = None,
        offset: Any = None,
    ) -> None:
        super().__init__(
            endog, exog, param_names=param_names, freq_weights=freq_weights
        )
        self._codes, self._categories = _category_codes(self._y)
        n_cuts = int(self._categories.size) - 1
        if n_cuts < 1:
            raise ConsistencyError(
                f"{self._stata_command}: the outcome needs at least two "
                "distinct ordered values"
            )
        self._n_cuts = n_cuts
        self._aux_count = n_cuts

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        subset: Any = None,
        freq_weights: str | None = None,
        weight_type: str | None = None,
        pweight: str | None = None,
        exposure: Any = None,
        offset: Any = None,
    ) -> "_DiscreteT":
        # EVERY keyword the base accepts must be forwarded: this override exists only to strip the
        # intercept afterwards, and silently dropping an option would make it unavailable for
        # ologit/oprobit alone (the same defect class as a dropped `fit` override).
        model = super().from_formula(
            formula,
            data,
            subset=subset,
            freq_weights=freq_weights,
            weight_type=weight_type,
            pweight=pweight,
            exposure=exposure,
            offset=offset,
        )
        names = model._param_names
        if "Intercept" in names:
            position = names.index("Intercept")
            model._X = np.delete(model._X, position, axis=1)
            model._param_names = [n for n in names if n != "Intercept"]
        return model

    def _make_sm_model(self) -> Any:
        from statsmodels.miscmodels.ordinal_model import OrderedModel

        # FWEIGHT/IWEIGHT USED TO BE DROPPED HERE.  OrderedModel takes no weights argument, so
        # the original code built it straight from `self._y`/`self._X` and a weighted call
        # returned the UNWEIGHTED estimate with no warning.  MEASURED (StataNow 19.5,
        # `ologit ord x [fw=w]` vs `ologit ord x`): Stata's coefficients move from
        # [1.474205, -1.3775, 0.771106] to [1.330349, -1.403942, 0.769374] while the unweighted
        # call returned the former.  Row expansion is Stata's own semantics for both types --
        # only e(N) differs (fweight counts the weight total, iweight the rows) -- so the same
        # `_weighted` helper the binary models use is the faithful reproduction here too.
        return self._weighted(
            # THE OFFSET AND EXPOSURE GOD THROUGH TO OrderedModel, WHICH ACCEPTS THEM.
            # Before this, `_weighted` passed `offset=` into a lambda that took only (y, x), so
            # `ologit` ACCEPTED the option and then died: "got an unexpected keyword argument
            # 'offset'". The option was in the signature long before it could run, which is why the
            # audit table recorded it as implemented.
            lambda y, x, **kw: OrderedModel(
                y, x, distr=self._distribution, **kw
            )
        )

    def _fit_arrays(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """``(codes, exog, endog)`` on the rows the likelihood is summed over.

        Frequency weights expand the sample (see ``_weighted``), so every analytic derivative has
        to see the SAME expanded rows the backend was fitted on. Scoring the original rows while
        the optimiser saw the expanded ones yields a covariance that is quietly inconsistent with
        the estimate -- the failure mode this helper exists to rule out.
        """

        rows = self._order_rows()
        if rows is None:
            return self._codes, self._X, self._y
        return self._codes[rows], self._X[rows], self._y[rows]

    def _original_rows(self) -> np.ndarray:
        """Index into the expanded rows of the FIRST copy of each original observation.

        Row expansion repeats an observation ``counts[i]`` times consecutively, so every copy
        carries the same prediction; taking the first copy folds the fitted values back to the
        reported sample size without recomputing them.
        """

        rows = self._order_rows()
        if rows is None:
            return np.arange(self._y.size)
        return np.searchsorted(rows, np.arange(self._y.size), side="left")

    # ------------------------------------------------------------ derivatives
    def _stata_params(self, backend_params: np.ndarray) -> np.ndarray:
        """Backend thresholds -> Stata cut points."""

        params, _ = _to_cut_points(
            backend_params, np.eye(backend_params.size), self._n_cuts
        )
        return params

    def _fit_offset(self) -> "np.ndarray | None":
        """The offset on the EXPANDED rows, or ``None``.

        Frequency weights repeat rows (see ``_weighted``), and the derivatives are summed over those same
        expanded rows -- so the shift has to be repeated with them or it pairs the wrong value with each
        observation.
        """

        offset = getattr(self, "_offset", None)
        if offset is None:
            return None
        values = np.asarray(offset, dtype=float).reshape(-1)
        rows = self._order_rows()
        return values if rows is None else values[rows]

    def _backend_score(self, model: Any, params: np.ndarray) -> np.ndarray:
        codes, exog, _ = self._fit_arrays()
        return _ordered_score(
            self._distribution,
            codes,
            exog,
            self._stata_params(params),
            self._fit_offset(),
        )

    def _backend_information(self, model: Any, params: np.ndarray) -> np.ndarray:
        codes, exog, _ = self._fit_arrays()
        return -_ordered_hessian(
            self._distribution,
            codes,
            exog,
            self._stata_params(params),
            self._fit_offset(),
        )

    def _ordered_newton(self, model, maxiter):
        # Stata optimizes in cut points, whereas statsmodels works in log gaps.
        codes, exog, _ = self._fit_arrays()
        args = self._distribution, codes, exog
        shift = self._fit_offset()

        def loglike(params):
            if np.any(np.diff(params[exog.shape[1]:]) <= 0):
                return -np.inf
            return _ordered_loglike(*args, params, shift).sum()

        try:
            with np.errstate(over="raise", divide="raise", invalid="raise"):
                return _newton_iterations(
                    self._stata_params(model.start_params), maxiter, loglike,
                    lambda p: _ordered_score(*args, p, shift).sum(axis=0),
                    lambda p: _ordered_hessian(*args, p, shift),
                )
        except (np.linalg.LinAlgError, FloatingPointError):
            return None

    def _newton_polish(
        self, backend_params: np.ndarray, *, max_steps: int = 50, tol: float = 1e-13
    ) -> np.ndarray:
        """Sharpen a quasi-Newton solution with exact Newton steps.

        ``bfgs`` stops on the gradient norm, and on these likelihoods that
        leaves the threshold parameters a few times 1e-5 away from the maximum
        Stata reaches with ``ml``'s Newton-Raphson.  The reported coefficients
        would then be C tier and, because ``e(V)`` is evaluated at the estimate,
        the covariance would inherit the gap.  The analytic gradient and Hessian
        are available here anyway, so a handful of Newton steps (there is
        normally exactly one) puts us on Stata's point: measured on three
        independent samples the coefficient gap drops from 1e-5/1e-7 to
        3e-12..1e-7 and ``e(V)`` from 2e-4 to 1e-10..2e-7.

        Steps are backtracked on the likelihood and rejected outright if the cut
        points would cross, so a degenerate surface degrades to the optimizer's
        answer rather than to nonsense.
        """

        params = np.asarray(backend_params, dtype=float).copy()
        # The polish must optimise the SAME (possibly weight-expanded) sample the backend was
        # fitted on; otherwise a weighted ologit would be polished back toward the unweighted
        # optimum and the reported estimate would drift away from Stata's.
        codes, exog, _ = self._fit_arrays()
        # THE OFFSET HAS TO BE HERE, NOT ONLY IN THE BACKEND SCORE. `_newton_polish` calls the ordered
        # helpers DIRECTLY instead of going through `_backend_score`/`_backend_information`, so a shift
        # threaded into those two alone still left the polish optimising the unshifted likelihood --
        # which is why `ologit ..., offset()` accepted the option, fitted the shifted start, and then
        # polished the answer back to the no-offset optimum.
        shift = self._fit_offset()
        stata = self._stata_params(params)
        current = float(
            _ordered_loglike(self._distribution, codes, exog, stata, shift).sum()
        )
        for _ in range(max_steps):
            gradient = _ordered_score(
                self._distribution, codes, exog, stata, shift
            ).sum(axis=0)
            information = -_ordered_hessian(
                self._distribution, codes, exog, stata, shift
            )
            try:
                step = np.linalg.solve(information, gradient)
            except np.linalg.LinAlgError:
                return params
            size = 1.0
            accepted = False
            while size > 1e-12:
                candidate = stata + size * step
                if np.all(np.diff(candidate[exog.shape[1] :]) > 0):
                    value = float(
                        _ordered_loglike(
                            self._distribution, codes, exog, candidate
                        ).sum()
                    )
                    if np.isfinite(value) and value >= current:
                        accepted = True
                        break
                size /= 2.0
            if not accepted:
                return params
            stata = candidate
            current = value
            if np.max(np.abs(size * step)) < tol * max(1.0, np.max(np.abs(stata))):
                break
        # Back to statsmodels' parameterisation so the rest of ``fit`` sees the
        # scale it expects.
        return self._backend_from_stata(stata)

    def _backend_from_stata(self, params: np.ndarray) -> np.ndarray:
        """Stata cut points -> statsmodels ``[c1, log-gap, ...]``."""

        n_slopes = params.size - self._n_cuts
        theta = np.empty(self._n_cuts, dtype=float)
        theta[0] = params[n_slopes]
        for k in range(1, self._n_cuts):
            gap = params[n_slopes + k] - params[n_slopes + k - 1]
            theta[k] = np.log(max(gap, 1e-300))
        return np.concatenate([params[:n_slopes], theta])

    def _backend_cov(
        self,
        model: Any,
        params: np.ndarray,
        canonical: str,
        cov_kwds: Mapping[str, Any],
    ) -> np.ndarray:
        """VCE in Stata's cut-point parameterisation, not statsmodels'.

        The derivatives are taken with respect to ``[beta, cut1, cut2, ...]``
        directly, so no delta transform is needed afterwards and the
        slope-by-cut cross-block is automatically consistent.
        """

        groups = _cluster_groups(cov_kwds) if canonical == "cluster" else None
        bread = _inverse_information(
            self._backend_information(model, params), self._stata_command
        )
        score = (
            np.empty((0, params.size))
            if canonical == "nonrobust"
            else self._backend_score(model, params)
        )
        return _vce_from_derivatives(bread, score, canonical, groups)

    def _fit_ordered_weighted(
        self,
        maxiter: int,
        canonical: str = "robust",
        cov_kwds: Mapping[str, Any] | None = None,
    ) -> StataResults:
        """Weighted ML for ologit/oprobit: pweight and aweight share one routine.

        PARAMETERISATION: the fit works on `[beta..., cut1..cutK]`, the same layout Stata reports, so
        the standard errors need no transformation. The reported names come from the class's own
        parameter list plus the cut labels.

        THE TWO WEIGHT TYPES DIFFER ONLY IN THE VCE AND e(N), and both differences are MEASURED on
        StataNow 19.5 with a 300-row fixture whose weights sum to 900 (mean 3):

        * aweight -- e(N) is the ROW count, e(V) is the plain inverse information, and ll is
          ``ll_fweight / mean(w)``. With the mean-one scaling applied to the weights this falls out
          of the same objective, so no extra factor appears anywhere.
        * pweight -- e(N) is the row count too, but the variance is the robust sandwich and Stata
          stores ``e(vce) = "robust"`` without being asked. ``vce(cluster g)`` replaces it with the
          clustered sandwich, which shares the G/(G-1) factor with every other clustered fit here.
        """

        from westata.estimators.weighted import weighted_ordered, weighted_ordered_null

        y = np.asarray(self._y, dtype=float)
        design = np.asarray(self._X, dtype=float)
        codes = np.asarray(self._codes, dtype=int)
        weight_type = getattr(self, "_weight_type", None)
        if weight_type is None and getattr(self, "_pweight", None) is not None:
            # `pweight=` sets only `_pweight`; without this the weights array below would be read
            # from a `_pweight` that the aweight branch never fills, and e(wtype) would be missing.
            weight_type = "pweight"
        if weight_type == "aweight":
            weights = np.asarray(self._aweight, dtype=float)
        elif weight_type in ("fweight", "iweight"):
            # Both live in `_freq_weights`; only the VCE exponent and e(N) tell them apart.
            weights = np.asarray(self._freq_weights, dtype=float)
        else:
            weights = np.asarray(self._pweight, dtype=float)
        # The code range IS the cut count: codes run 0..n_cuts, so max(code) == n_cuts.
        n_cuts = int(codes.max())
        # `_distribution` holds "logit"/"probit"; the weighted routine wants the command spelling.
        link = "ologit" if str(self._distribution) == "logit" else "oprobit"

        groups = _cluster_groups(cov_kwds) if canonical == "cluster" else None
        if groups is not None and groups.size != y.size:
            raise ConsistencyError(
                f"{self._stata_command}: cov_kwds['groups'] has {groups.size} entries but the "
                f"model has {y.size} observations"
            )

        params, covariance = weighted_ordered(
            y,
            design,
            weights,
            codes,
            n_cuts,
            link=link,
            cov_type=canonical,
            groups=groups,
            weight_type=weight_type,
        )

        names = list(self._param_names) + [f"/cut{i}" for i in range(1, n_cuts + 1)]
        llf = float(
            (
                weights
                * _ordered_row_loglike_for_weights(
                    y, design, params, codes, n_cuts, link
                )
            ).sum()
        )
        # EVERY WEIGHT TYPE CARRIES THE SAME NULL MODEL, scaled like the fitted one. MEASURED on
        # StataNow 19.5: `[fw=w]` -> -971.5522089605761, `[aw=w]` -> -323.850736320192 (exactly the
        # fweight value / mean(w) = /3), unweighted -> -325.431998983407. The unweighted path read
        # this from statsmodels' `llnull`, which the weighted route never builds.
        ll_null = weighted_ordered_null(codes, n_cuts, weights, link=link)
        # e(N): MEASURED -- `ologit ord x [aw=w]` and `[pw=w]` both store the ROW count (300), while
        # `[fw=w]` stores the weight total (900). Only fweight counts weights for this command.
        result = self._assemble_weighted(
            params,
            covariance,
            names,
            llf,
            int(y.size),
            link,
            weight_type=weight_type,
            canonical=canonical,
            cov_kwds=cov_kwds,
        )
        # The ordered models build their OWN e() surface in `_Ordered.fit`; `_assemble_weighted` is
        # shared with logit/probit/poisson/mlogit and must not grow ordered-only scalars, so the
        # ordered block is added here. Stata's ordered e() posts NONE of `df_r` -- the weighted
        # container had been writing `df_r = N - k`, which Stata never stores.
        chi2type, statistic, df_m = _model_test(
            np.asarray(params, dtype=float),
            np.asarray(covariance, dtype=float),
            names,
            llf,
            ll_null,
            canonical != "nonrobust",
        )
        e = result.e
        e.pop("df_r", None)
        e.update(
            {
                "ll_0": float(ll_null),
                "r2_p": (
                    1.0 - llf / ll_null
                    if np.isfinite(ll_null) and ll_null
                    else float("nan")
                ),
                "chi2": statistic,
                "chi2type": chi2type,
                "p": _chi2_pvalue(statistic, df_m),
                "df_m": df_m,
                # Stata separates the AUXILIARY parameters from the model degrees of freedom:
                # e(df_m) = 1 (the single slope) beside e(k_aux) = 2 (the two cut points).
                "k_aux": int(n_cuts),
                "k_eq": 1 + int(n_cuts),
                "k_eq_model": 1,
                "k_cat": int(n_cuts) + 1,
                "rank": int(np.asarray(params, dtype=float).size),
                "title": _command_title(str(getattr(self, "_stata_command", "") or "")),
                "N_cd": 0,
                "version": 3,
                "noconstant": 0 if any(
                    str(name).strip().lower() in ("_cons", "intercept", "const")
                    for name in names
                ) else 1,
                "consonly": 0 if design.shape[1] else 1,
            }
        )
        predict_program = _command_predict_program(
            str(getattr(self, "_stata_command", "") or "")
        )
        if predict_program:
            e["predict"] = predict_program
        response = getattr(self, "_response_name", None)
        if response:
            e["depvar"] = str(response)
        return result

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        maxiter: int = 500,
        tol: float | None = None,
        strict: bool = False,
        or_: bool = False,
    ) -> StataResults:
        weight_type = getattr(self, "_weight_type", None)
        if getattr(self, "_pweight", None) is not None:
            # `pweight=` is a SEPARATE argument from `freq_weights=`/`weight_type=`, so `_weight_type`
            # stays None on the pweight route. Reading only `_weight_type` made a pweight fit fall
            # through to the nonrobust default and report the OIM standard errors while Stata reports
            # the robust ones.
            weight_type = "pweight"
        if weight_type in ("pweight", "aweight", "iweight"):
            # IWEIGHT CANNOT RIDE THE FREQUENCY-WEIGHT ROW EXPANSION. An iweight reweights the
            # OBSERVATIONS, so Stata's robust meat is `sum w^2 s s'` with the n/(n-1) factor, while
            # row expansion can only ever produce `sum w s s'` with the sum(w)/(sum(w)-1) factor.
            # MEASURED on StataNow 19.5 (300 rows, w = arange%5+1 so sum(w) = 900):
            #   ologit ord x [fw=w], vce(robust)  se 0.1011628 / 0.0870822 / 0.0801830
            #   ologit ord x [iw=w], vce(robust)  se 0.1990739 / 0.1673357 / 0.1568674
            # Routing an iweight through the expansion gave the fweight answer (1.97x too small).
            # The weighted likelihood also keeps FRACTIONAL iweights intact; `_order_rows` has to
            # round for an fweight, and Stata accepts fractional iweights without rounding.
            # Both weighted routes share one routine. Stata's VCE rules differ by weight type and
            # are MEASURED on StataNow 19.5: `[pw=w], vce(oim)` raises r(198) "pweights are not
            # allowed with vce(oim)" while the default is robust, and `[aw=w]` defaults to oim but
            # accepts `vce(robust)`/`vce(cluster g)`.
            requested = None if cov_type is None else str(cov_type).strip()
            if requested is None:
                canonical = "robust" if weight_type == "pweight" else "nonrobust"
            else:
                canonical = self._canonical_cov(requested)
                if weight_type == "pweight" and canonical in ("nonrobust", "hc0", "hc1"):
                    raise ConsistencyError(
                        f"{self._stata_command}: pweights are not allowed with vce(oim); a pweight "
                        "implies the robust variance (Stata raises r(198))"
                    )
            return self._fit_ordered_weighted(
                maxiter, canonical, dict(cov_kwds or {})
            )
        requested = "nonrobust" if cov_type is None else str(cov_type).strip()
        canonical = self._canonical_cov(requested)
        cov_kwds = dict(cov_kwds or {})
        groups = _cluster_groups(cov_kwds) if canonical == "cluster" else None
        if groups is not None and groups.size != self._y.size:
            raise ConsistencyError(
                f"{self._stata_command}: cov_kwds['groups'] has {groups.size} "
                f"entries but the model has {self._y.size} observations"
            )
        if groups is not None:
            # The ordered score is summed over the frequency-weight EXPANDED rows too, so the
            # cluster labels must expand with them (same fix as `_DiscreteBase.fit`).
            groups = self._expand_groups(groups)
            if groups is not None:
                cov_kwds["groups"] = groups

        model = self._make_sm_model()
        solution = self._ordered_newton(model, maxiter) if tol is None else None
        if solution is None:
            result = self._fit_backend(model, maxiter, 1e-10 if tol is None else tol)
            self._check_convergence(result, strict)
            backend_params = self._newton_polish(np.asarray(result.params, dtype=float))
            iterations = _iteration_count(result)
            converged = bool(getattr(result, "mle_retvals", {}).get("converged", True))
        else:
            cuts, iterations = solution
            backend_params = self._backend_from_stata(cuts)
            converged = True

        # statsmodels orders the slope parameters first, then the cut points.
        # Its threshold parameterisation is NOT the cut points themselves, so
        # recovering them is required for the values to mean the same thing.
        names = list(self._param_names)
        extra = backend_params.size - len(names)
        if extra < 0:
            raise ConsistencyError(
                f"{self._stata_command}: backend returned fewer parameters "
                f"({backend_params.size}) than regressors ({len(names)})"
            )
        if extra != self._n_cuts:
            raise ConsistencyError(
                f"{self._stata_command}: expected {self._n_cuts} cut point(s) "
                f"for {self._n_cuts + 1} ordered categories, the backend "
                f"returned {extra}"
            )
        names = names + [f"/cut{i + 1}" for i in range(extra)]

        params = self._stata_params(backend_params) if extra else backend_params
        cov = self._backend_cov(model, backend_params, canonical, cov_kwds)
        codes, exog, _ = self._fit_arrays()
        shift = self._fit_offset()
        llf = float(_ordered_loglike(self._distribution, codes, exog, params, shift).sum())
        # ``nobs`` is the CONTAINER length, which must equal the residual/fitted-value length, so a
        # frequency-weighted fit keeps the expanded size here. The REPORTED e(N) differs for an
        # iweight (see ``reported_n`` below) but the container never does.
        nobs = int(codes.size)
        # e(N): Stata counts the weight TOTAL for fweight (measured: `ologit ord x [fw=w]` stores
        # 900 where the sample has 300 rows) and the ROW COUNT for iweight
        # (`ologit ord x [iw=w]` stores 300), with identical estimates. Only the reported scalar
        # differs, exactly as in `_DiscreteBase.fit`.
        weight_type = getattr(self, "_weight_type", None)
        reported_n = nobs
        if weight_type == "iweight" and getattr(self, "_unexpanded_nobs", None):
            reported_n = int(self._unexpanded_nobs)

        ll0 = model.loglike(model.start_params) if shift is None else None
        ll_null = float(ll0) if ll0 is not None else float("nan")
        # ``OrderedModel.predict()`` returns a (n_obs, n_categories) matrix of
        # category probabilities; the results container needs one value per
        # observation, so report the expected category index.
        predicted = np.asarray(model.predict(backend_params), dtype=float)
        if predicted.ndim == 2 and predicted.shape[0] == nobs:
            categories = np.asarray(self._categories, dtype=float)
            predicted = predicted @ categories
        else:
            predicted = predicted.reshape(-1)

        e: dict[str, Any] = {
            "N": reported_n,
            "df_m": len(_slope_positions(names)),
            "k_aux": extra,
            "rank": params.size,
            "ll": llf,
            "ll_0": ll_null,
            "r2_p": (
                1.0 - llf / ll_null
                if np.isfinite(ll_null) and ll_null
                else float("nan")
            ),
            # These were the only ML models in the package without an
            # information criterion under *any* name: ``ll``, ``rank`` and
            # ``N`` are all in hand here, so AIC/BIC (and Stata's ``e(ic)``
            # penalty term) are a two-line addition rather than a computation.
            "aic": float(-2.0 * llf + 2.0 * params.size)
            if np.isfinite(llf)
            else float("nan"),
            "bic": float(-2.0 * llf + np.log(max(reported_n, 1)) * params.size)
            if np.isfinite(llf)
            else float("nan"),
            # ``e(ic)`` counts ITERATIONS (``logit.sthlp:257``), not parameters; see
            # ``_iteration_count`` for the fixture evidence that refuted the old formula.
            "ic": iterations,
            # ``ologit.ado:270``: ``ereturn local title "Ordered logistic regression"``;
            # ``oprobit.ado:267``: ``"Ordered probit regression"``.  Both use the DIRECT
            # route, unlike poisson/nbreg which pass a ``title()`` option to ``ml``.
            "title": _command_title(str(getattr(self, "_stata_command", "") or "")),
            # ``ologit.sthlp``/``oprobit.sthlp`` document the vce pair too; the ML
            # non-robust default is ``oim`` / ``"OIM"``.  Use the REAL canonical VCE so a
            # robust request is reflected rather than always reporting the default.
            "vce": _ml_vce_label(canonical),
            "vcetype": _ml_vcetype_label(canonical),
            # e(wtype)/e(wexp) are ABSENT for an unweighted ologit/oprobit and carry
            # "fweight"/"iweight"/"pweight" plus "= w" otherwise; MEASURED on StataNow 19.5.
            **_weight_macros(self),
            # ``ologit.ado``/``oprobit.ado``: ``ereturn local predict ologit_p`` and
            # ``oprobi_p`` (truncated to 8 characters -- NOT ``oprobit_p``).
            **(
                {
                    "predict": _command_predict_program(
                        str(getattr(self, "_stata_command", "") or "")
                    )
                }
                if _command_predict_program(
                    str(getattr(self, "_stata_command", "") or "")
                )
                else {}
            ),
            # ``k_cat`` is the number of outcome categories Stata prints.
            "k": int(params.size),
            "k_dv": 1,
            "k_eq": 1 + int(extra),
            "k_cat": int(extra) + 1,
            # ``N_cd`` counts observations where the outcome is a "current
            # dependant" censoring pattern; for the ordered models Stata records
            # 0 (``ologit.json``/``oprobit.json`` both have N_cd = 0.0).
            "N_cd": 0,
            # ``version`` is the estimator's internal version stamp; the ordered
            # fixtures carry 3.0.
            "version": 3,
            # The shared parameter-count block, which the ordered models build
            # their own ``e`` dict and so did not inherit from
            # ``_stata_scalars``.
            "k_eq_model": 1,
            "k_autoCns": 0,
            "rc": 0,
            # The real optimiser verdict, not an inference from the estimates:
            # ``_check_convergence`` above already reads it for its warning.
            "converged": int(converged),
        }
        # With offset(), Stata omits the null fit and reports a Wald test.
        if shift is not None:
            e.pop("ll_0")
            e.pop("r2_p")
            e.update(_offset_macro(self))
        chi2type, statistic, df_m = _model_test(
            params, cov, names, llf, ll_null, shift is not None or canonical != "nonrobust"
        )
        e["chi2"] = statistic
        e["chi2type"] = chi2type
        e["p"] = _chi2_pvalue(statistic, df_m)
        e["df_m"] = df_m
        # ``noconstant`` / ``consonly`` from the reported parameter names, the
        # same derivation ``_stata_scalars`` uses.  Both are real Stata macros even
        # though ``ologit.sthlp`` does not list them -- ``ologit.json`` (captured
        # from Stata) carries them.
        intercept_present = any(
            str(name).strip().lower() in ("_cons", "intercept", "const")
            for name in names
        )
        e["noconstant"] = 0 if intercept_present else 1
        n_slopes = len(_slope_positions(names))
        e["consonly"] = 1 if n_slopes == 0 else 0
        if groups is not None:
            e["N_clust"] = int(np.unique(groups).size)

        #: ``e(depvar)`` (``ologit.sthlp``): ``_Ordered.fit`` builds its own
        #: ``StataResults`` rather than going through ``_DiscreteBase.fit``, so the
        #: wiring there does not reach it.
        response = getattr(self, "_response_name", None)
        if response:
            e["depvar"] = str(response)

        results = StataResults(
            params=params,
            param_names=names,
            cov=cov,
            resid=np.zeros(nobs),
            fittedvalues=predicted,
            nobs=nobs,
            df_resid=float(nobs),
            df_model=float(df_m),
            dist="z",
            model_name=self._stata_command,
            cov_type=_cov_type_label(canonical),
            e=e,
            design_matrix=(self._X, list(self._param_names)),
            model_data=self._model_data,
        )
        if response:
            results.response_name = str(response)
        if shift is not None:
            # The retained prediction design has one row per original observation.
            results.offset_values = np.asarray(self._offset, dtype=float).reshape(-1)
        # Post-estimation commands that average over the SAMPLE must expand frequency weights, the
        # same wiring `_DiscreteBase.fit` does -- `margins`/`estat` work on Stata's expanded
        # observation set, not the collapsed rows.
        if getattr(self, "_freq_weights", None) is not None:
            results.freq_weights = np.asarray(
                self._freq_weights, dtype=float
            ).reshape(-1)
        if or_:
            # STATA'S `oprobit` DOES NOT TAKE `or`. MEASURED on StataNow 19.5:
            #   ologit yo x, or       ACCEPTED
            #   oprobit yo x, or      r(198) "option or not allowed"
            #   oprobit yo x, eform   r(198) "option eform not allowed"
            # The odds ratio is the logit link's own scale; a probit model has none, so Stata refuses rather than
            # printing a label that would not mean anything. Without this guard the shared `_Ordered.fit` happily
            # rendered an "Odds ratio" header on a probit -- an option the reference implementation rejects.
            if getattr(self, "_stata_command", "") == "oprobit":
                raise UnsupportedError(
                    "oprobit: `or` is not available; Stata rejects it for the probit link "
                    "(r(198) 'option or not allowed'). Odds ratios are defined for the logit "
                    "link only -- use ologit, or report the probit coefficients."
                )
            # `ologit ..., or` transforms ONLY the regressors; the cut points keep their raw
            # values and their intervals use the requested level. See the helper's measurement.
            _apply_ordered_or_display(
                results, float(getattr(results, "_level", 0.95) or 0.95)
            )
        return results


class OrderedLogit(_Ordered):
    """Ordered logistic regression (Stata ``ologit``).

    Parameters
    ----------
    endog : array-like
        Ordered categorical response.
    exog : array-like
        Design matrix ``n x k`` (no intercept added; use ``from_formula``).
    param_names : list of str or None, optional
        Names for the ``k`` design columns.
    freq_weights : array-like or None, optional
        Frequency weights (Stata ``[fw]``).
    exposure : array-like or None, optional
        Log-exposure offset with coefficient fixed at 1.
    offset : array-like or None, optional
        Known offset in the linear index.

    Returns
    -------
    StataResults
        Coefficients, cut points and Stata ``ologit`` ``e()`` scalars.

    See Also
    --------
    OrderedProbit : Ordered probit alternative (Stata ``oprobit``).

    Notes
    -----
    Mirrors Stata's ``ologit``. The cut points are stored as ancillary
    parameters; ``cov_type='robust'`` is the ML sandwich (``ML_ROBUST``),
    not HC0/HC1. ``vce(oim)`` aliases the default.

    Examples
    --------
    Pseudocode (not executed)::

        res = OrderedLogit.from_formula("y ~ x", data).fit()
        res.params  # Stata: ologit y x
    """

    _stata_command = "ologit"
    _supports_freq_weights = True
    _distribution = "logit"


class OrderedProbit(_Ordered):
    """Ordered probit regression (Stata ``oprobit``).

    Parameters
    ----------
    endog : array-like
        Ordered categorical response.
    exog : array-like
        Design matrix ``n x k`` (no intercept added; use ``from_formula``).
    param_names : list of str or None, optional
        Names for the ``k`` design columns.
    freq_weights : array-like or None, optional
        Frequency weights (Stata ``[fw]``).
    exposure : array-like or None, optional
        Log-exposure offset with coefficient fixed at 1.
    offset : array-like or None, optional
        Known offset in the linear index.

    Returns
    -------
    StataResults
        Coefficients, cut points and Stata ``oprobit`` ``e()`` scalars.

    See Also
    --------
    OrderedLogit : Ordered logit alternative (Stata ``ologit``).

    Notes
    -----
    Mirrors Stata's ``oprobit``. ``cov_type='robust'`` is the ML sandwich
    (``ML_ROBUST``), not HC0/HC1; ``vce(oim)`` aliases the default.

    Examples
    --------
    Pseudocode (not executed)::

        res = OrderedProbit.from_formula("y ~ x", data).fit()
        res.params  # Stata: oprobit y x
    """

    _stata_command = "oprobit"
    _supports_freq_weights = True
    _distribution = "probit"


class MultinomialLogit(_DiscreteBase):
    """Multinomial logistic regression (Stata ``mlogit``).

    The base outcome's coefficients are normalised to zero and Stata still PRINTS them, as a
    row of zeros in ``e(b)``. That detail matters for matching ``e(b)`` exactly and is why the
    parameter vector here has ``levels * predictors`` entries rather than
    ``(levels - 1) * predictors``.

    Reference from a live ``mlogit y land mci, base(1)`` on a 504-observation sample with three
    outcome levels (see tests/test_mlogit.py for the exact fixture and every coefficient), with
    ``e(ll) = -491.487956370835`` and the coefficient vector

        1:land 1:mci 1:_cons | 2:land 2:mci 2:_cons | 3:land 3:mci 3:_cons
           0     0      0    | .00001555 -1.3655805 1.1794885 | ...

    Parameters
    ----------
    endog : array-like
        Unordered categorical response.
    exog : array-like
        Design matrix ``n x k`` (no intercept added; use ``from_formula``).
    param_names : list of str or None, optional
        Names for the ``k`` design columns.
    freq_weights : array-like or None, optional
        Frequency weights (Stata ``[fw]``).
    exposure : array-like or None, optional
        Log-exposure offset with coefficient fixed at 1.
    offset : array-like or None, optional
        Known offset in the linear index.

    Returns
    -------
    StataResults
        Coefficients for every outcome level (including zero rows for the base
        outcome) and Stata ``mlogit`` ``e()`` scalars.

    See Also
    --------
    OrderedLogit : Ordered alternative (Stata ``ologit``).

    Notes
    -----
    Mirrors Stata's ``mlogit``. The base outcome's coefficients are
    normalised to zero but Stata PRINTS them, so the parameter vector has
    ``levels * predictors`` entries. Verified on a live ``mlogit y land mci,
    base(1)`` (``e(ll) = -491.487956370835``); ``cov_type='robust'`` is the ML
    sandwich (``ML_ROBUST``), not HC0/HC1.

    Examples
    --------
    Pseudocode (not executed)::

        res = MultinomialLogit.from_formula("y ~ x", data).fit(baseoutcome=1)
        res.params  # Stata: mlogit y x, base(1)
    """

    _stata_command = "mlogit"
    _supports_freq_weights = True
    _is_multinomial = True

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        param_names: list[str] | None = None,
        freq_weights: Any = None,
    ) -> None:
        response = np.asarray(endog, dtype=float).reshape(-1)
        levels = np.unique(response)
        if levels.size < 3:
            raise ConsistencyError(
                f"mlogit: the outcome needs at least three levels; found {levels.size}. "
                "Use Logit for a binary outcome."
            )
        super().__init__(
            endog, exog, param_names=param_names, freq_weights=freq_weights
        )
        self._levels = levels

    def _fit_multinomial_pweight(self, maxiter: int) -> StataResults:
        """Weighted ML for mlogit, keeping the package's full parameter layout.

        The base category's slots stay exactly zero -- the same `0  (omitted)` convention the unweighted
        path uses -- so anything indexing by parameter name keeps working.
        """

        from westata.estimators.weighted import weighted_multinomial

        y = np.asarray(self._y, dtype=float)
        design = np.asarray(self._X, dtype=float)
        weights = np.asarray(self._pweight, dtype=float)
        levels = np.unique(y)
        counts = np.array([(y == value).sum() for value in levels])
        # `baseoutcome(#)` must reach this route too: the weighted fit rebuilds the same full
        # layout, so ignoring `_base_category` here produced `e(baseoutcome)` 3 -- the DEFAULT mode
        # -- while the caller had asked for 2, and silently returned the default parameterisation.
        base = getattr(self, "_base_category", None)
        if base is None:
            base = levels[int(np.argmax(counts))]
        base = float(base)
        free = [value for value in levels if value != base]
        codes = np.array(
            [free.index(value) if value in free else -1 for value in y]
        )

        theta, covariance = weighted_multinomial(codes, design, weights, len(free))

        # Rebuild the FULL 10-slot layout with the base block zeroed.
        predictors = design.shape[1]
        params = np.zeros(predictors * levels.size)
        covariance_full = np.zeros(
            (predictors * levels.size, predictors * levels.size), dtype=float
        )
        free_positions: list[int] = []
        for level_index, value in enumerate(levels):
            if value == base:
                continue
            column = free.index(value)
            block = theta.reshape(len(free), predictors)[column]
            for predictor in range(predictors):
                position = level_index * predictors + predictor
                params[position] = block[predictor]
                free_positions.append(position)

        # Map the free-block covariance back into the same positions.
        for row, full_row in enumerate(free_positions):
            for column_index, full_column in enumerate(free_positions):
                covariance_full[full_row, full_column] = covariance[row, column_index]

        names = [
            f"{int(level)}:{name}"
            for level in levels
            for name in self._param_names
        ]
        rows = _multinomial_weighted_loglike(
            codes, design, theta, len(free)
        )
        llf = float((weights * rows).sum())
        result = self._assemble_weighted(
            params, covariance_full, names, llf, int(y.size), "mlogit"
        )
        # The summary and several result methods read `e(baseoutcome)`; the unweighted path stores it, so
        # leaving it out made a weighted mlogit render differently from an unweighted one.
        result.e["baseoutcome"] = float(base)
        return result

    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Any = None,
        *,
        maxiter: int = 200,
        strict: bool = False,
        constraints: Any = None,
        eform: bool = False,
        baseoutcome: float | None = None,
    ) -> Any:
        # `baseoutcome(#)` IS A COMMAND OPTION IN STATA, so it belongs on `fit()` as well as on `from_formula`.
        # MEASURED on StataNow 19.5: `mlogit yo x, baseoutcome(2)` moves the base to 2 and re-expresses every
        # other coefficient RELATIVE to 2 -- the same likelihood, a different parameterisation. This route was
        # `from_formula`-only, so `fit(baseoutcome=...)` raised TypeError.
        if baseoutcome is not None:
            _levels = np.unique(np.asarray(self._y, dtype=float))
            if not np.any(np.isclose(_levels, float(baseoutcome))):
                raise ConsistencyError(
                    f"mlogit: baseoutcome({baseoutcome}) names a level the outcome does not take; "
                    f"the levels are {sorted(float(value) for value in _levels)}"
                )
            self._base_category = float(baseoutcome)

        if getattr(self, "_pweight", None) is not None:
            if constraints is not None:
                raise ConsistencyError(
                    "mlogit: constraints() is not supported together with pweight"
                )
            # Stata accepts pweight for mlogit and stores e(vce)="robust". Verified: the estimates match
            # to 1e-6 and the standard errors to 5e-5, the residual being the numerically differenced
            # information matrix.
            return self._fit_multinomial_pweight(maxiter)
        # FREQUENCY WEIGHTS EXPAND THE ROWS. `_supports_freq_weights = True` was declared here but
        # this method never looked at `_freq_weights`, so `mlogit y x [fw=w]` fitted the UNWEIGHTED
        # sample and reported e(vce)="oim" with no error at all -- a flag that claimed a capability
        # the code did not have.
        #
        # MEASURED on StataNow 19.5 (400 rows, weights 1..4 summing to 1000):
        #   mlogit cat x            b0 = -0.97767908   e(N) = 400
        #   mlogit cat x [fw=w]     b0 = -0.9167749    e(N) = 1000, e(wtype) = "fweight"
        #   mlogit cat x [iw=w]     b0 = -0.9167749    e(N) = 400
        #   mlogit cat x [pw=w]     b0 = -0.9167749    e(N) = 400
        #
        # Expansion is done by feeding the expanded arrays to a THROWAWAY model of the same class,
        # because the estimation below reads `self._y`/`self._X` rather than taking them as
        # arguments. That keeps the unweighted code path (and its `baseoutcome` / `constraints`
        # handling) exactly as it was, so nothing else can drift.
        rows = self._order_rows()
        if rows is not None:
            expanded = type(self)(
                np.asarray(self._y, dtype=float)[rows],
                np.asarray(self._X, dtype=float)[rows],
                param_names=list(self._param_names),
            )
            # `_param_names` holds the DESIGN columns; carry the rest of the per-instance state the
            # unweighted path relies on, so `baseoutcome` and the weighted-dispatch attributes behave
            # identically on the expanded copy.
            # `_base_category` is NOT carried over: expansion pads each row in place, so the
            # observed levels and their mode are unchanged and the expanded model picks the same
            # base. Passing the attribute through as well was what produced
            # `IndexError: index 2 is out of bounds for axis 1 with size 2` -- the copy took the
            # base from the parent while recomputing `free_levels` from its own `levels`.
            expanded._pweight = None
            expanded._freq_weights = None
            # DO NOT set `_base_category` here, even to None. The unweighted path reads
            # `getattr(self, "_base_category", _default_base)`, so an attribute holding None
            # SHADOWS the default and `free_levels` keeps every level -- which surfaced as
            # `IndexError: index 2 is out of bounds for axis 1 with size 2`. Setting the attribute
            # only when this instance actually has one keeps the default intact.
            if hasattr(self, "_base_category"):
                expanded._base_category = self._base_category
            result = expanded.fit(
                cov_type, cov_kwds, maxiter=maxiter, strict=strict, constraints=constraints
            )
            # Stata's own macros for the weighted call: the weight total, the type, and the count.
            result.e["N"] = int(np.rint(np.asarray(self._freq_weights, dtype=float).sum()))
            # MEASURED on StataNow 19.5: `mlogit cat x [fw=w]` posts e(wtype)="fweight" AND
            # e(wexp)="= w", like every other command in the family.
            result.e.update(_weight_macros(self))
            result.e["N_obs"] = float(self._y.size)
            return result
        """Fit by Newton-Raphson (``mlogit``).

        This used to end in ``**kwargs``, which was accepted and never read (R2.6):
        ``fit(tol=1e-4)``, ``fit(strict=True)`` and ``fit(start_params=...)`` all
        returned a fit that honoured none of them.  ``strict`` in particular is
        implemented on every other ML family here, so a caller could reasonably pass
        it; silently ignoring a convergence guard is the worst version of this defect.
        ``strict`` is now real -- the same ``_check_convergence`` every other ML family
        uses -- and unknown options raise ``TypeError``.

        ``cov_type="cluster"`` is Stata's ``vce(cluster g)`` and needs the cluster id:

            fit(cov_type="cluster", cov_kwds={"groups": frame["g"]})

        ``groups`` is expected on the ESTIMATION rows, matching what the other ML
        families do; a wrong-length vector is refused rather than sliced.
        """

        from statsmodels.discrete.discrete_model import MNLogit as _MNLogit

        requested = "nonrobust" if cov_type is None else str(cov_type).strip()
        if requested.lower() not in _SUPPORTED_COV_LOWER:
            raise ValueError(
                f"mlogit: cov_type must be one of {', '.join(_SUPPORTED_COV)}; got "
                f"{cov_type!r}"
            )
        # One canonical token for everything below, so `"Cluster"`, `"cluster"` and `"CLUSTER"`
        # cannot take three different branches (they did while this compared `requested.lower()`
        # against a tuple in one place and used the raw string in another).
        canonical = requested.lower()
        # Read the cluster id through the shared accessor so `groups`/`clusters`/`cluster` all
        # work, and keep the ORIGINAL object: a pandas Series carries its column NAME, which is
        # what puts the "in g" into Stata's "(Std. err. adjusted for 5 clusters in g)" note.
        _cluster_kwds = dict(cov_kwds or {})
        groups = _cluster_groups(_cluster_kwds) if canonical == "cluster" else None
        if groups is not None and groups.size != np.asarray(self._y).size:
            # Refused rather than padded/sliced: a mis-aligned cluster id silently clusters the
            # WRONG observations and still returns a plausible-looking matrix.
            raise ConsistencyError(
                f"mlogit: cov_kwds['groups'] has {groups.size} entries but the model has "
                f"{np.asarray(self._y).size} observations"
            )
        design = np.asarray(self._X, dtype=float)
        response = np.asarray(self._y, dtype=float).reshape(-1)
        levels = np.unique(response)

        # STATA'S BASE IS NOT THE FIRST LEVEL. `mlogit rep78 price` prints "3 (base outcome)", so the
        # parametrisation -- and therefore the robust VCE -- uses rep78 == 3 as the reference. Built
        # against statsmodels' default (the first level) only one block of the sandwich matched
        # Stata; against 3 all four did. `self._base_category` lets a caller say which.
        # STATA'S BASE IS THE MOST FREQUENT LEVEL -- measured, not assumed. rep78 has counts
        # {1:2, 2:8, 3:30, 4:18, 5:11} and Stata chose 3; reversing the codes kept 3, ruling out
        # "first" and "last"; trimming level 3 so level 4 became the mode moved the base to 4.
        # A caller may override it with _base_category.
        _counts = np.array([(response == value).sum() for value in levels])
        _default_base = levels[int(np.argmax(_counts))]
        base_value = getattr(self, "_base_category", _default_base)
        free_levels = [value for value in levels if value != base_value]
        codes = np.array(
            [free_levels.index(value) if value in free_levels else -1 for value in response]
        )
        model = _MNLogit(codes, design)
        result = model.fit(
            method="newton", maxiter=maxiter, disp=False
        )
        # Every other ML family here honours `strict`; ignoring it only on `mlogit`
        # would make the same argument mean different things per command (R2.6).
        self._check_convergence(result, strict)

        # statsmodels estimates (levels - 1) rows; Stata stores `levels` rows with the base
        # row fixed at zero. Rebuild the full vector in Stata's order.
        base_params = np.asarray(result.params, dtype=float)  # (k, levels-1)
        predictors = design.shape[1]
        # The base block stays ZERO wherever the base sits; the fitted blocks fill the rest in
        # `free_levels` order, which is what statsmodels used.
        full = np.zeros((predictors, levels.size))
        for column, value in enumerate(free_levels):
            position = list(levels).index(value)
            full[:, position] = base_params[:, column]
        params = full.T.reshape(-1)  # row-major over levels, as Stata stacks them

        names: list[str] = []
        base_names = (
            list(self._param_names)
            if getattr(self, "_param_names", None) is not None
            else [f"x{index + 1}" for index in range(predictors)]
        )
        for level in levels:
            for name in base_names:
                names.append(f"{int(level)}:{name}")

        # Covariance: statsmodels reports (levels-1)*k; block it the same way.
        base_cov = np.asarray(result.cov_params(), dtype=float)
        size = predictors * levels.size
        covariance = np.zeros((size, size))
        # THE BASE ROW IS WHEREVER Stata PUT IT, not row 0. Hard-coding `level_index == 0` zeroed the
        # wrong block once the base became rep78=3: result 1 printed 0 and every later result carried
        # its predecessor's value.
        base_position = list(levels).index(base_value)
        index_map: list[int] = []
        for level_index in range(levels.size):
            for predictor in range(predictors):
                if level_index == base_position:
                    index_map.append(-1)
                else:
                    # statsmodels orders its free blocks by the non-base levels in ascending order,
                    # which is the same order `free_levels` uses.
                    position = level_index if level_index < base_position else level_index - 1
                    index_map.append(position * predictors + predictor)
        for row in range(size):
            if index_map[row] < 0:
                continue
            for column in range(size):
                if index_map[column] < 0:
                    continue
                covariance[row, column] = base_cov[index_map[row], index_map[column]]

        if requested.lower() in ("robust", "hc0", "hc1"):
            covariance = _mlogit_robust_covariance(
                result, design, codes, len(free_levels), covariance, index_map, predictors,
                len(levels),
            )
        elif canonical == "cluster":
            covariance = _mlogit_cluster_covariance(
                result, design, codes, len(free_levels), covariance, index_map, predictors,
                len(levels), groups,
            )
        elif canonical == "opg":
            covariance = _mlogit_opg_covariance(
                result, design, codes, len(free_levels), covariance, index_map, predictors,
                len(levels),
            )

        llf = float(result.llf)

        if constraints is not None:
            # RESTRICTED RE-ESTIMATION IN STATTA'S FULL LAYOUT. `mlogit` stores one block per outcome
            # with the base block fixed at zero, so the constraint addresses the FULL vector and the
            # base rows must be excluded before the null-space fit (they are not parameters).
            from westata.estimators._constraints import build_constraint, restricted_fit

            names = [
                f"{int(level)}:{name}" for level in levels for name in base_names
            ]
            matrix, rhs = build_constraint(constraints, names)
            if matrix.shape[1] != params.size:
                raise ConsistencyError(
                    "mlogit: constraints() addresses "
                    f"{matrix.shape[1]} parameter(s) but the fitted model has {params.size}"
                )
            free_positions = [index for index, position in enumerate(index_map) if position >= 0]
            # Drop the base block from both the design of the constraint and the parameter vector.
            restricted_matrix = matrix[:, free_positions]
            free_parameter = params[free_positions]

            # The likelihood wants ONLY the free blocks, in outcome-major order -- the same
            # (levels-1, k) layout statsmodels estimates. Pull them out of Stata's full vector.
            free_rows = [
                position for position, slot in enumerate(index_map) if slot >= 0
            ]

            def objective(vector: "np.ndarray") -> float:
                full = np.zeros(params.size, dtype=float)
                full[free_positions] = np.asarray(vector, dtype=float)
                theta = full[free_rows]
                rows = _multinomial_weighted_loglike(
                    codes, design, theta, len(free_levels)
                )
                if not np.all(np.isfinite(rows)):
                    return 1e12
                return -float(rows.sum())

            def information(vector: "np.ndarray") -> "np.ndarray":
                """Observed information of the RESTRICTED objective, by central differences.

                ``restricted_fit`` needs it to build the covariance in the null-space
                parameterisation; deriving it numerically keeps the likelihood the only thing this
                method has to get right.
                """

                point = np.asarray(vector, dtype=float)
                size = point.size
                steps = 1e-4 * np.maximum(np.abs(point), 1.0)
                out = np.zeros((size, size))
                for i in range(size):
                    for j in range(i, size):
                        a = point.copy(); a[i] += steps[i]; a[j] += steps[j]
                        b = point.copy(); b[i] += steps[i]; b[j] -= steps[j]
                        c = point.copy(); c[i] -= steps[i]; c[j] += steps[j]
                        d = point.copy(); d[i] -= steps[i]; d[j] -= steps[j]
                        second = (
                            objective(a) - objective(b) - objective(c) + objective(d)
                        ) / (4.0 * steps[i] * steps[j])
                        out[i, j] = out[j, i] = float(second)
                return out

            estimate, free_covariance = restricted_fit(
                objective, free_parameter, restricted_matrix, rhs, information
            )
            params = np.zeros(params.size, dtype=float)
            params[free_positions] = estimate
            llf = float(-objective(estimate))
            covariance = np.zeros((params.size, params.size), dtype=float)
            covariance[np.ix_(free_positions, free_positions)] = free_covariance
            # The model test becomes the LR statistic of the RESTRICTED fit against the
            # unrestricted optimum, which is what Stata prints for `constraints()`.
            nobs = int(response.size)
            _restricted_llf = llf
        else:
            _restricted_llf = None

        nobs = int(response.size)
        # e(df_m) and the printed model test, MEASURED rather than assumed. Stata prints
        # "LR chi2(4)" for the default fit and "Wald chi2(4)" for vce(robust); the count is the
        # number of SLOPES over the free outcomes -- 4 free outcomes x 1 slope -- NOT the 10
        # parameters in e(b) (the base block's zeros are not estimated).
        #
        # For `vce(cluster g)` the count is capped by the RANK of e(V): the cluster meat is a sum
        # of G outer products of scores that themselves sum to zero at the optimum, so its rank is
        # at most G-1. Measured on the 69-row auto sample, one point per G:
        #
        #   G    3   4   5   6   7   8   10  20  35
        #   rank 2   3   4   5   6   7   8   8   8
        #   df_m 0   0   0   1   2   3   4   4   4
        #
        # i.e. df_m = max(rank(e(V)) - (J-1), 0) with J-1 = 4 the free-outcome slope count minus
        # the base block... reading it directly off the numbers: df_m = max(rank - 4, 0), which is
        # what the last column above shows. Stata then prints a LITERAL dot for the statistic when
        # the degrees of freedom are below the slope count (rank deficient -- the test is not
        # defined), which is recorded as NaN here so the renderer prints ".".
        _levels_free = len(free_levels)
        # Stata's "LR chi2(4)": ONE entry per free-outcome SLOPE, constants excluded. Counted
        # from the design so a model with several regressors counts them all, and the base
        # outcome's structurally-zero block never contributes (it is not estimated).
        _slope_count = _levels_free * (
            predictors - 1 if self._has_constant(design) else predictors
        )

        if canonical == "nonrobust":
            _chi2type = "LR"
            _llnull = getattr(result, "llnull", None)
            _chi2 = (
                float(2.0 * (llf - float(_llnull)))
                if _llnull is not None and np.isfinite(float(_llnull))
                else float("nan")
            )
            _df_m = _slope_count
        else:
            _chi2type = "Wald"
            # rank(e(V)) decides how many constraints the reported covariance can support.
            _rank_v = int(np.linalg.matrix_rank(covariance))
            _df_m = max(_rank_v - _levels_free, 0)
            if _df_m >= _slope_count and _df_m > 0:
                # ONLY THE FREE BLOCKS. `slope_positions` correctly drops the constants, but it
                # cannot know that the BASE outcome's slopes are structurally zero -- and a
                # zero row makes the Wald sub-matrix SINGULAR, so `_wald_statistic` fell back to
                # a pseudo-inverse and returned a number computed from a rank-deficient block.
                # `index_map` is exactly the free/blocked mask, so it is the right filter.
                _positions = [
                    position
                    for position in _slope_positions(names)
                    if index_map[position] >= 0
                ]
                _chi2 = _wald_statistic(params, covariance, _positions)
                _df_m = _slope_count
            else:
                # Rank deficient: fewer identifiable directions than slopes, so Stata prints "."
                # for both the statistic and its p-value. Undefined, not zero.
                _chi2 = float("nan")
        _p_value = _chi2_pvalue(_chi2, _df_m)

        _e: dict[str, Any] = {
            "N": float(nobs),
            "ll": llf,
            "chi2": _chi2,
            "chi2type": _chi2type,
            "p": _p_value,
            "df_m": float(_df_m),
            "rank": float(len(names)),
            "df_r": float(nobs - len(names)),
            "k": float(len(names)),
            "k_eq": float(levels.size),
            "k_dv": float(levels.size),
            "title": "Multinomial logistic regression",
            "converged": 1.0,
            # Stata reports the BASE LEVEL's value here -- measured as the most frequent level.
            "baseoutcome": float(base_value),
            "width": 78.0,
            # ``mlogit.sthlp`` documents ``e(vce)``/``e(vcetype)`` like every other ML command,
            # and this block used to OMIT them -- so a robust mlogit printed "Log likelihood"
            # instead of "Log pseudolikelihood" and showed no "Robust" banner. Measured:
            #   mlogit rep78 price             -> e(vce)="oim",     e(vcetype)=""
            #   ..., vce(robust)               -> e(vce)="robust",  e(vcetype)="Robust"
            #   ..., vce(cluster g)            -> e(vce)="cluster", e(vcetype)="Robust"
            "vce": _ml_vce_label(canonical),
            "vcetype": _ml_vcetype_label(canonical),
        }
        if groups is not None:
            # "(Std. err. adjusted for 5 clusters in g)" -- the renderer reads e(N_clust) for the
            # count and e(_cluster_names) for the "in g" part, which it can only supply when the
            # caller passed a named object (a DataFrame column or a Series). A bare array yields
            # the count-only form rather than an invented variable name.
            _e["N_clust"] = float(np.unique(groups).size)
            _from_kwds = _cluster_label_name_from_kwds(_cluster_kwds)
            if _from_kwds:
                _e["_cluster_names"] = [_from_kwds]

        _results = StataResults(
            params=params,
            param_names=names,
            cov=covariance,
            # MNLogit returns an (n, levels) probability matrix; the shared results object
            # wants one fitted value per observation, so the expected level is used.
            resid=np.asarray(
                response - (result.predict() * levels).sum(axis=1), dtype=float
            ),
            fittedvalues=np.asarray(
                (result.predict() * levels).sum(axis=1), dtype=float
            ),
            nobs=nobs,
            df_resid=float(nobs - len(names)),
            df_model=float(_df_m),
            dist="z",
            model_name=self._stata_command,
            # Was hard-coded to "nonrobust" for EVERY fit, so a robust mlogit reported the same
            # label as a plain one (and the renderer therefore drew neither the pseudo-likelihood
            # header nor the "Robust" banner).
            cov_type=_cov_type_label(canonical),
            e=_e,
        )
        # `mlogit ..., rr`: report exp(b) as a RELATIVE RISK RATIO. MEASURED on StataNow 19.5: the header is
        # "RRR" (not "Odds ratio") and the closing note is
        # "Note: _cons estimates baseline relative risk for each outcome." -- and the BASE OUTCOME row keeps
        # its "(base outcome)" text rather than being exponentiated.
        if eform:
            _results._eform_label = "RRR"
            _results._eform_note = "Note: _cons estimates baseline relative risk for each outcome."
        return _results

    @staticmethod
    def _has_constant(design: "np.ndarray") -> bool:
        """Whether ``design`` carries a constant column (``_cons``).

        Decided from the data rather than from a parameter name, because ``mlogit`` is also
        reachable through the array constructor where the caller may name the column anything.
        A column is a constant when every entry equals that column's first entry.
        """

        if design.size == 0:
            return False
        return bool(np.all(design == design[0, :], axis=0).any())
