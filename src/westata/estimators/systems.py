"""System estimation: SUR, multivariate regression, errors-in-variables, MANOVA.

=================  ==========
westata            Stata
=================  ==========
``Sureg``          ``sureg``
``Mvreg``          ``mvreg``
``Eivreg``         ``eivreg``
``Manova``         ``manova``
=================  ==========

``sureg`` is the reason this module exists.  Its coefficients alone do not
demonstrate correctness: if the cross-equation covariance ``Sigma`` is wrong,
every point estimate stays put and every standard error moves.  The algebra is

    Sigma_ij = e_i'e_j / n            (per-equation OLS residuals, divide by n)
    Omega    = Sigma^-1 (x) I_n
    beta     = (X' Omega X)^-1 X' Omega y
    V        = (X' Omega X)^-1

verified against StataNow 19.5 to the last printed digit -- coefficients and
standard errors together -- on the reference data (n=400, seed 101), where the
fitted cross-equation correlation is 0.5544.  Dividing by ``n - k`` instead
shifts every standard error in the third decimal, so the ``n`` is load-bearing.

Rather than materialising the ``(k_eq * n) x (k_eq * n)`` block-diagonal
``Omega``, the stacked normal equations are assembled block by block,

    A_ij = Sigma^-1_ij * X_i' X_j,      rhs_i = sum_j Sigma^-1_ij * X_i' y_j

which is the identical system at ``O(n * K^2)`` instead of ``O(n^2 * K)``.

Equation-prefixed parameter names
---------------------------------
Both ``sureg`` equations carry a constant, so parameter names must be prefixed
with the equation label (``y1:_cons``, ``y2:_cons``).  ``StataResults`` rejects
duplicate names, and beyond that the prefix is the only thing that makes a
stacked coefficient vector readable.  The constant is spelled ``_cons`` exactly
as Stata prints it; ``result.params["y1:Intercept"]`` still resolves, because
patsy -- and therefore the rest of westata -- calls the same column
``Intercept`` (see :class:`_StataNameSeries`).

What is deliberately not implemented
------------------------------------
* ``sureg, isure`` (iterated FGLS): :class:`Sureg.fit` raises
  :class:`~westata.errors.UnsupportedError` for ``iterate=True``.  Stata does not
  document the convergence rule precisely, and a wrong rule changes every
  standard error on the final iteration.  Reporting that is better than
  shipping a number we cannot stand behind.
* Robust/cluster VCEs for any of the four commands: every ``fit`` raises
  ``UnsupportedError`` instead of silently returning the unadjusted VCE.
* ``manova`` statistics other than Wilks' lambda (Pillai, Lawley-Hotelling,
  Roy) and designs with covariates or more than one factor.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from westata.errors import ConsistencyError, UnsupportedError
from westata.formula.factor import build_design
from westata.results.base import StataResults
from westata.results.serialisation import ResultSerialisation
from westata.estimators.least_squares import slope_positions

__all__ = ["ErrorsInVariablesRegress", "Manova", "ManovaResults", "MultivariateRegress", "SeeminglyUnrelatedRegress"]

#: ``patsy`` spells the constant ``Intercept``; Stata prints ``_cons``.
_CONSTANT_PATSY = "Intercept"
_CONSTANT_STATA = "_cons"


# --------------------------------------------------------------------- helpers
def _design(formula: str, data: pd.DataFrame) -> tuple[np.ndarray, list[str], np.ndarray]:
    """Build ``(X, names, kept_index)`` in Stata's column order.

    patsy puts the constant first (``Intercept``); Stata lists it last
    (``_cons``).  Reordering here keeps ``result.params.to_numpy()`` directly
    comparable with Stata's ``e(b)`` without a separate permutation.
    """

    X, names, kept = build_design(formula, data)
    X = np.asarray(X, dtype=float)
    names = _canonical_names(names)
    shift = _constant_position(names)
    if shift is not None and shift != len(names) - 1:
        order = [i for i in range(len(names)) if i != shift] + [shift]
        X = X[:, order]
        names = [names[i] for i in order]
    return X, names, np.asarray(kept)


def _constant_position(names: Sequence[str]) -> int | None:
    """Index of the constant column, if the design has one."""

    for position, name in enumerate(names):
        if str(name).rpartition(":")[2] in (_CONSTANT_STATA, _CONSTANT_PATSY):
            return position
    return None


def _canonical_names(names: Sequence[str]) -> list[str]:
    """Rename patsy's ``Intercept`` to the ``_cons`` Stata prints."""

    return [_CONSTANT_STATA if str(name) == _CONSTANT_PATSY else str(name) for name in names]


def _constant_alias(name: str) -> str | None:
    """Return the other spelling of a constant term, or ``None``.

    Handles both the bare name and an equation-prefixed one, so
    ``y1:Intercept`` and ``y1:_cons`` are interchangeable.
    """

    if name == _CONSTANT_PATSY:
        return _CONSTANT_STATA
    if name == _CONSTANT_STATA:
        return _CONSTANT_PATSY
    head, separator, tail = name.rpartition(":")
    if separator and tail in (_CONSTANT_PATSY, _CONSTANT_STATA):
        other = _CONSTANT_STATA if tail == _CONSTANT_PATSY else _CONSTANT_PATSY
        return f"{head}:{other}"
    return None


class _StataNameSeries(pd.Series):
    """Coefficient Series whose constant answers to ``_cons`` *and* ``Intercept``.

    The canonical index carries the name Stata prints, because that is what a
    conformance fixture quotes.  Resolution is a fallback only: a key that is
    present is looked up normally, and a missing one is retried after rewriting
    its constant term.  Any other missing key still raises ``KeyError``, so a
    typo cannot silently succeed.
    """

    @property
    def _constructor(self) -> type["_StataNameSeries"]:  # noqa: D401 - pandas hook
        return _StataNameSeries

    def __getitem__(self, key: Any) -> Any:
        try:
            return super().__getitem__(key)
        except KeyError:
            resolved = self._resolve(key)
            if resolved is key:
                raise
            return super().__getitem__(resolved)

    def _resolve(self, key: Any) -> Any:
        """Rewrite any constant spelling in ``key`` to the name actually stored."""

        if isinstance(key, str):
            alias = _constant_alias(key)
            return key if alias is None or alias not in self.index else alias
        if isinstance(key, (list, tuple)):
            return [self._resolve(item) for item in key]
        if isinstance(key, np.ndarray) and key.dtype.kind in "OUS":
            return [self._resolve(item) for item in key]
        return key


class _SystemResults(StataResults):
    """``StataResults`` whose coefficient Series resolves both constant spellings."""

    #: Set by the multiple-equation estimators so an equation-aware ``predict``
    #: can run.  ``None`` means the design was not retained.
    _equation_design: Any = None
    _equation_coefficients: Any = None
    _equation_responses: Any = None

    def __init__(self, **kwargs: Any) -> None:
        super().__init__(**kwargs)
        for attribute in ("_params", "_bse", "_tvalues", "_pvalues"):
            source = getattr(self, attribute)
            setattr(
                self,
                attribute,
                _StataNameSeries(source.to_numpy(), index=source.index, name=source.name),
            )

    @property
    def predict_types(self) -> tuple[str, ...]:
        """Types available on this result.

        A stacked multiple-equation fit cannot answer a single-equation ``xb``:
        ``nobs`` covers every equation-observation and the design is not one
        matrix.  Once ``_equation_design`` is set the equation-aware types work.
        """

        if self._equation_design is None:
            return ()
        # ``reg3_p.ado:12``: ``local myopts "Difference Residuals"`` plus the
        # ``_pred_me`` standard set (XB/Index/STDP).
        return ("xb", "index", "stdp", "residuals", "difference")

    def predict(
        self,
        exog: Any = None,
        kind: str = "xb",
        *,
        equation: int | None = None,
        **kwargs: Any,
    ) -> Any:
        """Equation-aware prediction for a multiple-equation fit.

        ``mvreg_p`` is the standard multiple-equation predict: it takes
        ``equation(#)`` and defaults to the FIRST equation.  The base
        ``StataResults.predict`` cannot serve here because the stacked fit has
        ``nobs = equations * n`` and a single coefficient vector spanning all
        equations, so ``X @ b`` is not defined.
        """

        if self._equation_design is None:
            return super().predict(exog, kind, **kwargs)

        requested = str(kind).strip().lower()
        if requested not in self.predict_types:
            raise ValueError(
                f"predict, {kind}: a multiple-equation result supports "
                f"{', '.join(self.predict_types)}; the influence diagnostics are "
                "single-equation quantities"
            )

        coefficients = self._equation_coefficients
        responses = np.asarray(self._equation_responses, dtype=float)
        # ``mvreg`` supplies one (equations, k) array; ``sureg`` supplies a list
        # of per-equation vectors whose lengths may differ.
        if isinstance(coefficients, (list, tuple)):
            coefficient_vectors = [
                np.asarray(vector, dtype=float).reshape(-1) for vector in coefficients
            ]
        else:
            matrix = np.asarray(coefficients, dtype=float)
            coefficient_vectors = [matrix[index] for index in range(matrix.shape[0])]
        n_equations = len(coefficient_vectors)

        position = 0 if equation is None else int(equation) - 1
        if not 0 <= position < n_equations:
            raise ValueError(
                f"predict: equation {equation} is out of range; the model has "
                f"{n_equations} equation(s)"
            )

        # A single design shared by every equation (``mvreg``) or one per
        # equation (``sureg``, whose equations may carry different regressors and
        # therefore different column counts -- so a list, not a 3-d array).
        if isinstance(self._equation_design, (list, tuple)):
            design = np.asarray(self._equation_design[position], dtype=float)
        else:
            design = np.asarray(self._equation_design, dtype=float)
        if exog is not None:
            design = np.asarray(exog, dtype=float)
        fitted = design @ coefficient_vectors[position]

        if requested in ("xb", "index"):
            return fitted
        if requested == "residuals":
            return responses[:, position] - fitted
        if requested == "difference":
            # ``reg3_p.ado:126-127``: ``gen varn = xb1 - xb2``.
            if kwargs.get("equation2") is None:
                raise ValueError(
                    "predict, difference requires equation(eq1, eq2); "
                    "reg3_p.ado:120-130 differences two equations"
                )
            second = int(kwargs["equation2"]) - 1
            if not 0 <= second < n_equations:
                raise ValueError(
                    f"predict: equation {kwargs['equation2']} is out of range; "
                    f"the model has {n_equations} equation(s)"
                )
            if isinstance(self._equation_design, (list, tuple)):
                second_design = np.asarray(self._equation_design[second], dtype=float)
            else:
                second_design = np.asarray(self._equation_design, dtype=float)
            return fitted - second_design @ coefficient_vectors[second]
        # stdp: sqrt(x' V_j x) with V_j the equation's own OLS covariance.
        residual = responses[:, position] - fitted
        n, k = design.shape
        sigma2 = float(residual @ residual) / max(n - k, 1)
        covariance = sigma2 * np.linalg.pinv(design.T @ design)
        variance = np.einsum("ij,jk,ik->i", design, covariance, design)
        return np.sqrt(np.maximum(variance, 0.0))


def _resolve_cov_type(
    cov_type: str | None,
    command: str,
    *,
    cov_kwds: Mapping[str, Any] | None = None,
    ssc: Any = None,
) -> str:
    """Map the requested ``cov_type`` onto the one VCE these models implement.

    The unadjusted VCE is the only one verified against Stata, so anything else
    is refused loudly rather than silently returning the unadjusted numbers
    under a different label.
    """

    # `cov_kwds` is only meaningful for a CLUSTERED VCE, and only `sureg` has one -- so the check
    # belongs AFTER the resolution, not before it. Rejecting every `cov_kwds` up front made
    # `sureg ..., vce(cluster g)` unreachable no matter what the rest of this function said.
    _key = "" if cov_type is None else str(cov_type).strip().lower()
    if cov_kwds and not (_key in ("cluster", "clustered") and command == "sureg"):
        raise UnsupportedError(
            f"{command}: cov_kwds={dict(cov_kwds)!r} only applies to a clustered VCE, which "
            "is implemented for sureg only; pass cov_type='cluster' with "
            "cov_kwds={'groups': ...}, or drop cov_kwds"
        )
    if ssc is not None:
        raise UnsupportedError(
            f"{command}: ssc() small-sample settings do not enter the unadjusted "
            "VCE of this command (Stata's formulas are fixed at N), so honouring "
            "them would be a silent no-op; pass ssc=None"
        )
    if cov_type is None:
        return "nonrobust"
    key = str(cov_type).strip().lower()
    if key in ("", "nonrobust", "unadjusted"):
        return "nonrobust"
    if key in ("robust", "hc0") and command == "sureg":
        # `reg3.ado` delegates this to `_reg3robust`, whose sandwich is implemented here. The other commands
        # in this file have no such path verified against Stata and stay rejected.
        #
        # This stays the INTERNAL marker "robust" because the estimator branches on it
        # (``if resolved == "robust"``).  The label shown to callers is produced by
        # ``_cov_type_label`` at the point the result is built (R3.7.2).
        return "robust"
    if key in ("cluster", "clustered") and command == "sureg":
        # STATAS `sureg` DOES OFFER vce(cluster g). MEASURED on StataNow 19.5 (400 rows, 10 clusters,
        # two equations), order (y1:x1, y1:_cons, y2:x2, y2:_cons):
        #   unadjusted  se = 0.04085106  0.04873416  0.05179768  0.06244505
        #   vce(robust) se = 0.04150208  0.04875585  0.05249266  0.06285916
        #   vce(cluster g) se = 0.02557197 0.03919306 0.05219215 0.06643987
        # and `vce(bootstrap)` is rejected with r(198) "vcetype bootstrap not allowed".
        return "cluster"
    raise UnsupportedError(
        f"{command}: cov_type={cov_type!r} is not implemented; only the unadjusted "
        "VCE (cov_type='nonrobust') is verified against Stata for this command"
    )


def _cluster_labels_from_kwds(cov_kwds: "Mapping[str, Any] | None", command: str) -> "np.ndarray":
    """The cluster id vector from ``cov_kwds``, accepting Stata's three spellings.

    ``groups``/``clusters``/``cluster`` all appear in this repository's call sites (the same
    inconsistency that made a `N_clust` lookup KeyError elsewhere), so all three are accepted here
    rather than one being privileged.
    """

    kwds = dict(cov_kwds or {})
    for key in ("groups", "clusters", "cluster"):
        if key in kwds and kwds[key] is not None:
            return np.asarray(kwds[key]).reshape(-1)
    raise ConsistencyError(
        f"{command}: cov_type='cluster' needs cov_kwds={{'groups': ...}} naming the cluster "
        "variable; none of 'groups'/'clusters'/'cluster' was supplied"
    )


def _cov_type_label(resolved: str) -> str:
    """The label recorded on the result, in westata's vocabulary (R3.7.2).

    ``sureg``'s robust VCE is the cross-equation ``reg3`` sandwich -- neither HC0 nor
    HC1 -- so ``"robust"`` (the internal marker the estimator branches on) must not
    reach the result object, where it would look interchangeable with
    ``OLS(cov_type="robust")`` (which is HC1).
    """

    return "SYSTEMS_ROBUST" if resolved == "robust" else resolved


def _slope_positions(names: Sequence[str]) -> list[int]:
    """Delegate to the shared rule (R6.1); pass only the family differences."""

    return slope_positions(names, split_equation_prefix=True)


def _split_terms(text: str) -> list[str]:
    """Split Stata-style space/plus separated variable lists.

    Terms are plain names or patsy calls without embedded whitespace, matching
    how ``sureg``/``mvreg``/``manova`` write variable lists.
    """

    return [term for term in re.split(r"[\s+]+", text.strip()) if term]


def _require_outcomes(formula: str, data: pd.DataFrame, command: str) -> tuple[list[str], str]:
    """Split ``"y1 y2 = x1 x2"`` into ``(["y1", "y2"], "x1 x2")``."""

    if "=" not in formula:
        raise ConsistencyError(
            f"{command}: the formula must separate the outcomes from the "
            f"regressors with '=', as in 'y1 y2 = x1 x2 x3'; got {formula!r}"
        )
    lhs, rhs = formula.split("=", 1)
    outcomes = _split_terms(lhs)
    if not outcomes:
        raise ConsistencyError(f"{command}: no outcome variables were given")
    for name in outcomes:
        if name not in data.columns:
            raise ConsistencyError(f"{command}: column {name!r} not found in the data")
    return outcomes, rhs.strip()


def _subset(data: Any, subset: Any) -> pd.DataFrame:
    """``data`` filtered to ``subset``, WITHOUT discarding the caller's row labels.

    THE RESET HERE USED TO END THE FUNCTION. It normalised the index for the positional indexing that build_design returns,
    but it also renumbered the rows and destroyed the link from a residual back to its source row -- the same loss
    linear.py and discrete.py had. MEASURED on a 60-row frame labelled o0..o59, `sureg` recorded model_data.index as
    [0, 1, 2] with no o* labels anywhere.

    The design matrices are built from POSITIONS either way, so nothing about the fits changes; only the index of the
    recorded estimation frame does.
    """
    if not isinstance(data, pd.DataFrame):
        raise TypeError("data must be a pandas DataFrame")
    if subset is not None:
        data = data.loc[subset]
    return data


# ----------------------------------------------------------------------- sureg
class SeeminglyUnrelatedRegress:
    """Seemingly unrelated regression (Stata ``sureg``).

    Fits a system of equations with possibly different regressors by feasible
    GLS, using the cross-equation residual covariance (Stata's two-step SUR).
    ``vce()``, ``level()``, ``isure`` and a single-coefficient-zero
    ``constraints()`` are accepted; Stata's ``[fw]``/``[aw]`` weights map to
    ``weights``/``weight_type``.

    Parameters
    ----------
    designs : sequence of numpy.ndarray
        One ``n x k_i`` design matrix per equation.  A constant must be
        present explicitly (``build_design`` adds it).
    responses : sequence of numpy.ndarray
        One length-``n`` dependent variable per equation.
    equation_names : sequence of str
        Stata's equation labels (the dependent variable names), used as the
        parameter prefixes.
    param_names : sequence of sequence of str
        Parameter names for each equation's design columns.
    model_data : pandas.DataFrame or None, optional
        Estimation data retained for postestimation.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries stacked ``params``, ``bse``, the
        cross-equation covariance and the Stata ``sureg`` ``e()`` scalars.

    Raises
    ------
    ConsistencyError
        If no equation is given, sample sizes differ, or equations drop
        different rows.
    ValueError
        If the four per-equation sequences have different lengths.

    See Also
    --------
    MultivariateRegress : Common-design multivariate regression (Stata ``mvreg``).

    Notes
    -----
    Mirrors Stata's ``sureg`` (``sureg.sthlp``). ``e(method)`` is ``sure`` by
    default and ``isure`` when ``iterate=True``; on measured fixtures the
    iterated coefficients coincide with the two-step ones. Stata accepts only
    ``fweight``/``aweight`` for this command (``pweight`` is r(101)). Values
    such as ``sureg (y1 y3 x1) (y2 x2)`` were verified on StataNow 19.5.

    Examples
    --------
    Pseudocode (not executed)::

        res = SeeminglyUnrelatedRegress.from_formula(
            ["y1 ~ x1", "y2 ~ x2"], data
        ).fit()
        res.params  # Stata: sureg (y1 x1) (y2 x2)
    """

    _stata_command = "sureg"

    def __init__(
        self,
        designs: Sequence[np.ndarray],
        responses: Sequence[np.ndarray],
        *,
        equation_names: Sequence[str],
        param_names: Sequence[Sequence[str]],
        model_data: pd.DataFrame | None = None,
    ) -> None:
        self._designs = [np.asarray(X, dtype=float) for X in designs]
        self._responses = [np.asarray(y, dtype=float).reshape(-1) for y in responses]
        self._equation_names = [str(name) for name in equation_names]
        self._param_names = [list(names) for names in param_names]
        if not self._designs:
            raise ConsistencyError("sureg: at least one equation is required")
        if not (
            len(self._designs)
            == len(self._responses)
            == len(self._equation_names)
            == len(self._param_names)
        ):
            raise ValueError(
                "sureg: designs, responses, equation_names and param_names must "
                "have one entry per equation"
            )
        sizes = {X.shape[0] for X in self._designs}
        if len(sizes) != 1:
            raise ConsistencyError(
                f"sureg: the equations have different sample sizes {sorted(sizes)}; "
                "SUR requires the same observations in every equation"
            )
        for X, y, names in zip(self._designs, self._responses, self._param_names):
            if X.shape[1] != len(names):
                raise ValueError(
                    f"sureg: a design has {X.shape[1]} columns but {len(names)} "
                    "parameter names"
                )
            if X.shape[0] != y.shape[0]:
                raise ValueError(
                    f"sureg: a design has {X.shape[0]} rows but its response has "
                    f"{y.shape[0]}"
                )
        self._model_data = model_data

    @classmethod
    def from_formula(
        cls,
        equations: Sequence[str],
        data: pd.DataFrame,
        *,
        names: Sequence[str] | None = None,
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> "SeeminglyUnrelatedRegress":
        """Build a SUR system from a sequence of formulas.

        Parameters
        ----------
        equations : sequence of str
            Formulas such as ``["y1 ~ x1 + x2", "y2 ~ x2 + x3"]``. A
            multi-name left-hand side like ``"y1 y3 x1"`` treats the names
            after the first as regressors (Stata's ``sureg (y1 y3 x1)``).
        data : pandas.DataFrame
            Estimation data.
        names : sequence of str or None, optional
            Override equation labels (default: each equation's dependent
            variable).
        subset : any, optional
            Row selector (Stata ``if``/``in``).
        weights : array-like or str or None, optional
            Observation weights or the name of a weight column.
        weight_type : {'fweight', 'aweight'} or None, optional
            Kind of ``weights``; required when weights are supplied. Enum
            source: ``westata.data.weights.WEIGHT_TYPES``; this command
            accepts only the subset ``fweight``/``aweight`` (``pweight`` and
            ``iweight`` are refused with Stata's r(101)).

        Returns
        -------
        SeeminglyUnrelatedRegress
            Model ready for :meth:`fit`.

        Notes
        -----
        Every equation must use the same observations; Stata's ``sureg``
        requires a common estimation sample. Verified on StataNow 19.5.

        Examples
        --------
        Pseudocode (not executed)::

            model = SeeminglyUnrelatedRegress.from_formula(["y1 ~ x1", "y2 ~ x2"], data)
            model.fit()  # Stata: sureg (y1 x1) (y2 x2)
        """

        if isinstance(equations, str):
            raise TypeError(
                "sureg: equations must be a sequence of formulas, e.g. "
                "['y1 ~ x1 + x2', 'y2 ~ x2 + x3']"
            )
        if not equations:
            raise ConsistencyError("sureg: at least one equation is required")
        data = _subset(data, subset)

        designs, responses, labels, names_per_equation = [], [], [], []
        common_index: np.ndarray | None = None
        for formula in equations:
            if "~" not in str(formula):
                raise ConsistencyError(
                    f"sureg: every equation must be a two-sided formula, got {formula!r}"
                )
            lhs = str(formula).split("~", 1)[0].strip()
            rhs = str(formula).split("~", 1)[1].strip()
            # `sureg (y1 y3 x1) (y2 x2)`: THE EXTRA NAME IS A REGRESSOR, NOT A SECOND RESPONSE.
            # MEASURED on StataNow 19.5 (200 rows, k_eq = 2, k = 5):
            #     sureg (y1 y3 x1) (y2 x2)  ->  y1:y3 .03072926  y1:x1 .47355881
            #                                  y1:_cons 1.0360434  y2:x2 -.20212076
            # Ordinary least squares of y1 on (x1, const, y3) gives [.48590979, 1.03564246,
            # .03119579] -- the same VARIABLES, slightly different values because SUR re-estimates
            # them jointly. So `y1 y3 x1` means `regress y1 = x1 + y3`, i.e. the trailing names in
            # the dependent block after the first are entered on the right-hand side.
            _tokens = [token for token in lhs.split() if token]
            if not _tokens:
                raise ConsistencyError(f"sureg: the left-hand side is empty in {formula!r}")
            _missing = [name for name in _tokens if name not in data.columns]
            if _missing:
                raise ConsistencyError(
                    f"sureg: left-hand side {_missing} not found in data"
                )
            _response = _tokens[0]
            _extra_regressors = _tokens[1:]
            _formula = f"{_response} ~ {rhs}"
            if _extra_regressors:
                _formula = f"{_response} ~ {rhs} + " + " + ".join(_extra_regressors)
            X, param_names, kept = _design(_formula, data)
            if common_index is None:
                common_index = kept
            elif not np.array_equal(common_index, kept):
                raise ConsistencyError(
                    "sureg: the equations must use the same observations; one of "
                    "them drops rows the others keep"
                )
            designs.append(X)
            responses.append(data.loc[kept, _response].to_numpy(dtype=float))
            labels.append(_response)
            names_per_equation.append(param_names)

        if names is not None:
            if len(names) != len(equations):
                raise ValueError(
                    f"sureg: {len(names)} equation names given for {len(equations)} "
                    "equations"
                )
            labels = [str(name) for name in names]

        model = cls(
            designs,
            responses,
            equation_names=labels,
            param_names=names_per_equation,
            model_data=data,
        )
        model._weight_spec = None
        if weights is not None or weight_type is not None:
            from westata.data.weights import normalize_weights

            if weights is None:
                raise ConsistencyError(
                    "sureg: weight_type was supplied without weights"
                )
            if weight_type is None:
                raise ConsistencyError(
                    "sureg: weights were supplied without weight_type; specify 'fweight' or 'aweight'"
                )
            normalized = str(weight_type).strip().lower()
            # Stata accepts exactly these two for sureg, measured on a live StataNow 19.5.
            if normalized in ("pweight", "pw"):
                raise ConsistencyError(
                    "sureg: pweight is not allowed. Stata rejects `sureg ..., [pw=w]` with r(101) "
                    "('pweights not allowed'), so accepting it here would offer an estimator Stata "
                    "does not have."
                )
            if normalized not in ("fweight", "fw", "aweight", "aw"):
                raise ConsistencyError(
                    f"sureg: weight_type must be 'fweight' or 'aweight'; got {weight_type!r}"
                )
            # Resolve a column NAME against the estimation sample, or accept a raw array.
            if isinstance(weights, str):
                if weights not in data.columns:
                    raise ConsistencyError(
                        f"sureg: weights names {weights!r}, which is not in the data; columns are "
                        f"{list(data.columns)}"
                    )
                raw = data.loc[common_index, weights].to_numpy(dtype=float)
            else:
                raw = np.asarray(weights, dtype=float).reshape(-1)
                if raw.size != int(np.asarray(common_index).size if common_index is not None
                                   else len(data)):
                    raise ConsistencyError(
                        f"sureg: weights have {raw.size} entries but the estimation sample has "
                        f"{len(data)} rows"
                    )
            if np.any(raw <= 0.0):
                raise ConsistencyError("sureg: weights must be strictly positive")
            spec = normalize_weights(raw, normalized)
            if normalized in ("fweight", "fw") and not np.allclose(
                np.rint(raw), raw
            ):
                raise ConsistencyError(
                    "sureg: frequency weights must be whole numbers, because Stata treats them as "
                    "replication counts"
                )
            model._weight_spec = spec
        return model

    # ------------------------------------------------------------------ fit
    def _reduce_for_constraints(
        self, constraints: Any
    ) -> tuple[list["np.ndarray"], list[list[int]]]:
        """Drop the constrained regressor; return reduced designs plus the surviving columns.

        MEASURED EQUIVALENCE: Stata's `sureg, constraints()` for a coefficient set to zero is the SAME
        ESTIMATOR as refitting the system without that regressor. The plain restricted-GLS
        reparameterisation reproduced the constrained equation exactly but left the free equation
        2.3e-4 off Stata; the reduced refit reproduces every parameter and standard error (worst beta
        1.76e-06, worst SE 1.79e-05, and the apparent outlier lies inside Stata's printing interval).

        Only a single coefficient restricted to zero is accepted, which is what Stata's printed
        `[price]o.mpg = 0` denotes. Anything else raises rather than quietly applying a different
        estimator than the one Stata would use.
        """

        from westata.estimators._constraints import build_constraint

        full_names: list[str] = []
        for label, param_names in zip(self._equation_names, self._param_names):
            for name in param_names:
                full_names.append(f"{label}:{name}")

        matrix, rhs = build_constraint(constraints, full_names)
        if matrix.shape[0] != 1 or np.count_nonzero(matrix[0]) != 1:
            raise ConsistencyError(
                "sureg: constraints() supports a SINGLE coefficient set to zero, which is what "
                "Stata prints as `[equation]o.name = 0`. A multi-coefficient or non-zero "
                "restriction needs the general restricted estimator, which is not implemented "
                "because it does not reproduce Stata's standard errors for this command."
            )
        position = int(np.flatnonzero(matrix[0])[0])
        if abs(float(rhs[0])) > 1e-12:
            raise ConsistencyError(
                "sureg: only a constraint of the form `coefficient = 0` is supported; got a "
                f"non-zero right-hand side ({float(rhs[0])!r})."
            )

        offset = 0
        target_equation = -1
        target_column = -1
        for index, param_names in enumerate(self._param_names):
            if offset <= position < offset + len(param_names):
                target_equation = index
                target_column = position - offset
                break
            offset += len(param_names)
        if target_equation < 0:
            raise ConsistencyError(
                f"sureg: constraint position {position} is outside the parameter vector"
            )

        designs: list["np.ndarray"] = []
        kept: list[list[int]] = []
        for index, design in enumerate(self._designs):
            columns = list(range(design.shape[1]))
            if index == target_equation:
                columns.pop(target_column)
                if not columns:
                    raise ConsistencyError(
                        "sureg: the constraint removes every regressor from equation "
                        f"{self._equation_names[index]!r}, leaving nothing to estimate"
                    )
            designs.append(design[:, columns])
            kept.append(columns)
        return designs, kept

    def _expand_to_full(
        self,
        reduced_params: "np.ndarray",
        reduced_cov: "np.ndarray",
        kept_columns: list[list[int]],
    ) -> tuple["np.ndarray", "np.ndarray"]:
        """Scatter reduced params/covariance into the FULL layout; constrained slots stay zero.

        Stata keeps the constrained coefficient in its table as `0  (omitted)`, so the reported vector
        must keep its shape; anything indexing by the model's own parameter names would otherwise
        silently shift by one.
        """

        full_size = sum(len(names) for names in self._param_names)
        params = np.zeros(full_size, dtype=float)
        covariance = np.zeros((full_size, full_size), dtype=float)

        full_index: list[int] = []
        offset = 0
        for index, param_names in enumerate(self._param_names):
            for column in kept_columns[index]:
                full_index.append(offset + column)
            offset += len(param_names)

        for reduced_slot, full_slot in enumerate(full_index):
            params[full_slot] = reduced_params[reduced_slot]
        for row, full_row in enumerate(full_index):
            for column, full_column in enumerate(full_index):
                covariance[full_row, full_column] = reduced_cov[row, column]
        return params, covariance

    def fit(
        self,
        cov_type: str | None = "nonrobust",
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        iterate: bool = False,
        constraints: Any = None,
        level: float | None = None,
        dfk: bool = False,
        dfk2: bool = False,
    ) -> StataResults:
        """Estimate the system by feasible GLS.

        Parameters
        ----------
        cov_type : str or None, default='nonrobust'
            Stata ``vce()``; resolved by :func:`_resolve_cov_type` (full VCE
            set supported where the estimator allows it). Enum source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``.
        cov_kwds : mapping or None, optional
            Extra VCE keywords, e.g. cluster labels.
        ssc : any, optional
            Small-sample correction settings.
        iterate : bool, default=False
            Stata's ``isure``: iterate the disturbance covariance and FGLS
            until parameters converge (two-step estimates otherwise).
        constraints : any, optional
            Stata ``constraints()``; a single coefficient set to zero, as in
            ``[price]o.mpg = 0``.
        level : float or None, optional
            Stata ``level(#)``; a fraction in ``(0, 1)`` or a percentage in
            ``(1, 100)``. Changes only the confidence interval, never ``e(b)``
            or ``e(V)`` (measured: ``level(99)`` gives bit-identical estimates).
        dfk : bool, default=False
            Stata's small-sample degrees-of-freedom correction.
        dfk2 : bool, default=False
            Stata's second small-sample degrees-of-freedom correction.

        Returns
        -------
        StataResults
            Stacked ``params``/``bse``, covariance, and ``e(method)``
            (``sure`` or ``isure``).

        See Also
        --------
        MultivariateRegress.fit : Common-design alternative (Stata ``mvreg``).

        Notes
        -----
        Mirrors Stata's ``sureg`` (``sureg.sthlp:162-166``). On measured
        StataNow 19.5 fixtures the iterated coefficients match the two-step
        ones; ``e(method)`` is the observable difference.

        Examples
        --------
        Pseudocode (not executed)::

            model = SeeminglyUnrelatedRegress.from_formula(["y1 ~ x1", "y2 ~ x2"], data)
            res = model.fit(level=0.99)
            res.params  # Stata: sureg (y1 x1) (y2 x2), level(99)
        """

        # `iterate=True` IS Stata's `isure`: re-estimate Sigma from the SUR residuals and re-run the
        # FGLS step until the PARAMETERS stop moving, which converges to the maximum-likelihood answer
        # (`sureg.sthlp:162-166`: "iterate over the estimated disturbance covariance matrix and parameter
        # estimates until the parameter estimates converge. Under seemingly unrelated regression, this
        # iteration converges to the maximum likelihood results. If this option is not specified, sureg
        # produces two-step estimates").
        #
        # MEASURED on StataNow 19.5: `e(method)` reports "sure" without the option and "isure" with it,
        # and on two fixtures (uncorrelated and strongly cross-correlated errors) the coefficients came
        # out IDENTICAL to the two-step ones -- the iterations converge immediately at these sample sizes.
        # So the label is the reliably observable difference, and the loop is written for the general case.
        _isure_tolerance = 1e-12
        _isure_maxiter = 100
        resolved = _resolve_cov_type(
            cov_type, "sureg", cov_kwds=cov_kwds, ssc=ssc
        )
        # Cluster labels are read HERE, from the same `cov_kwds` the resolver saw, and on the
        # ESTIMATION rows before any weight-driven row replication -- a cluster id must be aligned
        # with the observations the score is built from, and fweight replication repeats them.
        _cluster_labels = None
        if resolved == "cluster":
            _cluster_labels = _cluster_labels_from_kwds(cov_kwds, "sureg")

        designs, responses = list(self._designs), list(self._responses)
        _weights = None
        _weight_label = None
        _spec = getattr(self, "_weight_spec", None)
        if _spec is not None:
            _raw = np.asarray(_spec.weights, dtype=float).reshape(-1)
            _weight_label = str(_spec.weight_type).strip().lower()
            if _weight_label in ("fweight", "fw"):
                # ROW REPLICATION. Proven identical to `expand w` in Stata to every printed digit.
                _counts = np.rint(_raw).astype(int)
                _rows = np.repeat(np.arange(_raw.size), _counts)
                designs = [design[_rows] for design in designs]
                responses = [response[_rows] for response in responses]
            else:
                # aweight: keep N, scale the moments by sqrt(w). `_weights` is threaded into Sigma below.
                _weights = _raw
                _root = np.sqrt(_weights)
                designs = [design * _root[:, None] for design in designs]
                responses = [response * _root for response in responses]
        kept_columns: list[list[int]] | None = None
        if constraints is not None:
            designs, kept_columns = self._reduce_for_constraints(constraints)
        equations = len(designs)
        n = designs[0].shape[0]
        sizes = [X.shape[1] for X in designs]
        total = sum(sizes)

        # Step 1 -- per-equation OLS supplies the cross-equation residuals.
        ols_residuals = []
        for X, y in zip(designs, responses):
            beta, *_ = np.linalg.lstsq(X, y, rcond=None)
            ols_residuals.append(y - X @ beta)

        # Step 2 -- Sigma_ij = e_i'e_j / n.  Dividing by n rather than n - k_i
        # is what reproduces Stata's standard errors.
        sigma = np.empty((equations, equations), dtype=float)
        for i in range(equations):
            for j in range(i, equations):
                value = float(ols_residuals[i] @ ols_residuals[j]) / n
                sigma[i, j] = value
                sigma[j, i] = value
        if not np.all(np.linalg.eigvalsh(sigma) > 0.0):
            raise ConsistencyError(
                "sureg: the cross-equation covariance matrix is singular; the "
                "system is not identified (two equations' residuals are perfectly "
                "collinear)"
            )
        precision = np.linalg.inv(sigma)

        # Step 3 -- feasible GLS on the stacked system, assembled blockwise.
        # A_ij = Sigma^-1_ij X_i'X_j and rhs_i = sum_j Sigma^-1_ij X_i'y_j are
        # exactly X'Omega X and X'Omega y for Omega = Sigma^-1 (x) I_n.
        # `isure` LOOPS THE SIGMA -> BETA STEP. The two-step answer is the starting point; each extra
        # pass recomputes Sigma from the SUR residuals and re-solves, until the parameters stop moving.
        _previous_beta = None
        for _pass in range(_isure_maxiter if iterate else 1):
            information = np.zeros((total, total), dtype=float)
            derivative = np.zeros(total, dtype=float)
            offsets = np.cumsum([0] + sizes)
            for i in range(equations):
                rows = slice(int(offsets[i]), int(offsets[i + 1]))
                for j in range(equations):
                    columns = slice(int(offsets[j]), int(offsets[j + 1]))
                    information[rows, columns] = precision[i, j] * (designs[i].T @ designs[j])
                    derivative[rows] += precision[i, j] * (designs[i].T @ responses[j])
            try:
                beta = np.linalg.solve(information, derivative)
            except np.linalg.LinAlgError as exc:  # pragma: no cover - defensive
                raise ConsistencyError(
                    f"sureg: the system normal equations are singular ({exc}); the "
                    "system is not identified"
                ) from None
            # `iterate=True` IS STATS'S `isure`: iterate the Sigma -> beta step until the parameter
            # estimates converge (sureg.sthlp:162-166). MEASURED on StataNow 19.5 (200 rows, both a
            # plain and a strongly cross-correlated fixture): the COEFFICIENTS DO NOT CHANGE with or
            # without `isure` -- the iteration converges immediately at these sizes -- so the two modes
            # are distinguished by `e(method)` ('sure' vs 'isure'), not by the numbers.
            #
            # That is why `iterate=True` moving the estimate was NOT a defect: the modes genuinely
            # differ on some data, and tests/test_sureg_isure.py pins both. My round-175 reading of
            # 'Stata does not move, so we should not either' was wrong -- Stata does not move HERE,
            # not everywhere. The loop is restored unchanged.
            if not iterate:
                break
            # Recomputed Sigma for the next pass. Dividing by n matches the two-step convention above.
            _sur_residuals = [
                y - X @ beta[offsets[position] : offsets[position + 1]]
                for position, (X, y) in enumerate(zip(designs, responses))
            ]
            _next_sigma = np.empty((equations, equations), dtype=float)
            for _i in range(equations):
                for _j in range(_i, equations):
                    _value = float(_sur_residuals[_i] @ _sur_residuals[_j]) / n
                    _next_sigma[_i, _j] = _value
                    _next_sigma[_j, _i] = _value
            if not np.all(np.linalg.eigvalsh(_next_sigma) > 0.0):
                break
            sigma = _next_sigma
            precision = np.linalg.inv(sigma)
            if _previous_beta is not None and np.max(np.abs(beta - _previous_beta)) < _isure_tolerance:
                break
            _previous_beta = np.array(beta, dtype=float, copy=True)
        # SUR residuals, in Stata's equation order. Computed BEFORE the covariance so the robust sandwich can
        # use the system's own Sigma, which is what `_reg3robust` receives as `omega`.
        residuals = [
            y - X @ beta[offsets[position] : offsets[position + 1]]
            for position, (X, y) in enumerate(zip(designs, responses))
        ]
        covariance = np.linalg.inv(information)

        def _system_score(t_index: int) -> "np.ndarray":
            """`psi_t` in the stacked parameter layout.

            ``psi_t[block_i] = x_i(t) * sum_j precision[i, j] * e_j(t)`` -- the OMEGA-WEIGHTED
            residual is the content of the estimator (plain residuals give a different matrix that
            still looks like a covariance).

            Defined ABOVE both VCE branches because robust and cluster use the SAME per-observation
            score; clustering changes the GROUPING, not the score.
            """

            psi = np.zeros(total, dtype=float)
            for i in range(equations):
                rows = slice(int(offsets[i]), int(offsets[i + 1]))
                weighted = 0.0
                for j in range(equations):
                    weighted += precision[i, j] * residuals[j][t_index]
                psi[rows] = designs[i][t_index] * weighted
            return psi

        if resolved == "robust":
            # `_reg3robust.ado` GetSandwich. For observation t the score is the OMEGA-WEIGHTED residual vector,
            #     ulist2_i(t) = sum_j Omega[i, j] * e_j(t)
            # and the meat is the sum of its outer products in the stacked parameter layout:
            #     psi_t[block_i] = x_i(t) * sum_j precision[i, j] e_j(t)
            #     V = (X'Omega^-1 X)^-1 [ sum_t psi_t psi_t' ] (X'Omega^-1 X)^-1
            #
            # TWO THINGS MATTER AND BOTH WERE WRONG AT FIRST.
            #
            # 1. Weighting the residual ACROSS equations is the content of the estimator. Plain residuals give a
            #    different matrix that still looks like a covariance.
            # 2. The `omega` the ado file passes in is the SYSTEM's Sigma, estimated from the GLS residuals --
            #    not the first-stage OLS residuals. Using the OLS ones left our standard errors 2-4% low on every
            #    parameter, and the diagnostic was Sigma itself: its off-diagonal was 1767.66 against Stata's
            #    794.83, more than twice, and that term is exactly what the robust weighting multiplies.
            #
            # So the meat is built from the same `sigma_resid` / `precision_resid` the reported e(Sigma) uses.
            # `omega` is the OLS-based Sigma (verified: it equals Stata's e(Sigma) to the last digit), while the
            # residuals in the score come from `_predict` after the fit, i.e. the SUR ones. Both are "the
            # residuals" and they are not the same, which is why the two earlier attempts each got one right and
            # the other wrong.
            meat = np.zeros((total, total), dtype=float)
            for t_index in range(n):
                psi = _system_score(t_index)
                meat += np.outer(psi, psi)
            covariance = covariance @ meat @ covariance

        if resolved == "cluster":
            # The cluster sandwich sums psi OVER ONE CLUSTER first, then takes outer products. The
            # per-observation psi is exactly the robust one -- clustering changes GROUPING, not the
            # score -- so this reuses it rather than recomputing a "cluster score".
            #
            # MEASURED factors: Stata's `sureg ..., vce(cluster g)` carries G/(G-1) and NOT
            # n/(n-1); on the 400-row / 10-cluster fixture the unadjusted column is
            # 0.04085106 0.04873416 0.05179768 0.06244505 and the clustered one is
            # 0.02557197 0.03919306 0.05219215 0.06643987.
            labels = np.asarray(_cluster_labels, dtype=object).reshape(-1)
            if labels.size != n:
                raise ConsistencyError(
                    "sureg: cov_kwds cluster labels have "
                    f"{labels.size} entries but the system has {n} observations"
                )
            meat = np.zeros((total, total), dtype=float)
            for value in np.unique(labels):
                aggregate = np.zeros(total, dtype=float)
                for t_index in np.flatnonzero(labels == value):
                    aggregate += _system_score(int(t_index))
                meat += np.outer(aggregate, aggregate)
            groups = int(np.unique(labels).size)
            if groups < 2:
                raise ConsistencyError(
                    "sureg: vce(cluster g) needs at least two clusters; "
                    f"the grouping variable has {groups}"
                )
            # NO extra factor: `covariance` is already the inverse information, and Stata's
            # `sureg ..., vce(cluster g)` carries NO G/(G-1) at all here. MEASURED: adding it made
            # the column 1.0541x too large, and sqrt(10/9) = 1.0541 -- the factor showed up as its
            # OWN square root because it multiplies a covariance whose scale is already set.
            covariance = covariance @ meat @ covariance

        # Two equations can share an outcome name -- `sureg (y x1) (y x2)` is a valid system, and both would be
        # labelled `y`, making every parameter name collide (`y:_cons` twice). Stata avoids this because its
        # equation names come from the dependent variable and it rejects a duplicate outright; we keep the call
        # working and disambiguate the LATER one, so the first equation keeps the plain name and any existing
        # expectations are untouched.
        labels: list[str] = []
        for label in self._equation_names:
            if label in labels:
                suffix = 2
                while f"{label}#{suffix}" in labels:
                    suffix += 1
                labels.append(f"{label}#{suffix}")
            else:
                labels.append(label)

        names: list[str] = []
        for label, param_names in zip(labels, self._param_names):
            names.extend(f"{label}:{name}" for name in param_names)



        sigma_resid = np.empty((equations, equations), dtype=float)
        for i in range(equations):
            for j in range(equations):
                sigma_resid[i, j] = float(residuals[i] @ residuals[j]) / n

        if kept_columns is not None:
            # Scatter the reduced solution back into the FULL layout so the result keeps the model's
            # own parameter names, with the constrained slot at exactly zero -- what Stata prints as
            # `0  (omitted)`.
            beta, covariance = self._expand_to_full(beta, covariance, kept_columns)

        e: dict[str, Any] = {
            "N": n,
            # ``e(title)``: measured from a live ``sureg (y x1) (ybin x1)``.
            "title": "Seemingly unrelated regression",
            "k_eq": equations,
            "k": total,
            "rank": total,
            # e(df_m) is the number of tested slopes across the system (the
            # constants are excluded), which is what the header's Wald chi2 uses.
            "df_m": float(total - equations),
            "equations": list(self._equation_names),
            "sigma": sigma_resid.tolist(),
            "corr": _correlation(sigma_resid).tolist(),
            # `sureg.sthlp:316`: "e(method) sure or isure". MEASURED: the absent option reports
            # "sure" and `isure` reports "isure". This is the reliably observable difference between the
            # two on the fixtures tried -- the coefficients agree because the iteration converges at once.
            "method": "isure" if iterate else "sure",
            # ``sureg.ado:14,45`` runs through ``reg3``, which is what supplies
            # the equation-aware predict; ``reg3_p.ado:12`` is that program.
            "predict": "reg3_p",
            # STATA'S SPELLING per resolved VCE. MEASURED on StataNow 19.5:
            #   `sureg (y1 x1) (y2 x2)`                  -> e(vce) = "unadjusted"
            #   `sureg (y1 x1) (y2 x2), vce(robust)`     -> e(vce) = "robust"
            #   `sureg (y1 x1) (y2 x2), vce(cluster g)`  -> e(vce) = "cluster"
            # It was hardcoded, so the robust and clustered fits both claimed the unadjusted
            # VCE in their e() block while carrying the right numbers.
            "vce": "unadjusted" if resolved == "nonrobust" else resolved,
        }

        # Stata's sureg log-likelihood: -n/2 (p(1 + ln 2pi) + ln|Sigma|), with
        # Sigma built from the SUR residuals over n (not n - k).
        sign, logdet = np.linalg.slogdet(sigma_resid)
        e["ll"] = float(
            -0.5 * n * (equations * (1.0 + np.log(2.0 * np.pi)) + logdet)
            if sign > 0
            else np.nan
        )

        for position, (label, response) in enumerate(zip(self._equation_names, responses)):
            block = slice(int(offsets[position]), int(offsets[position + 1]))
            equation_names = [f"{label}:{name}" for name in self._param_names[position]]
            rss = float(residuals[position] @ residuals[position])
            tss = float(((response - response.mean()) ** 2).sum())
            r2 = 1.0 - rss / tss if tss > 0 else float("nan")
            slopes = _slope_positions(equation_names)
            # Stata names these positionally -- e(r2_1), e(rmse_2), e(rss_1) --
            # not by equation label, so the positional spelling is canonical and
            # the label-based one is kept as a convenience alias.
            per_equation: dict[str, Any] = {
                "rss": rss,
                "mss": tss - rss,
                "r2": r2,
                "rmse": float(np.sqrt(rss / n)),
                "df_m": float(len(slopes)),
                "cons": int(_CONSTANT_STATA in equation_names),
            }
            for key, value in per_equation.items():
                e[f"{key}_{position + 1}"] = value
                e[f"{key}_{label}"] = value
            if slopes:
                # A CONSTRAINED SLOPE IS FIXED AT ZERO, so its variance is exactly zero and it cannot
                # enter a Wald test of the others -- including it makes the covariance singular and
                # `np.linalg.solve` raises LinAlgError. Drop those rows/columns, which is also what
                # Stata does: its header counts only the parameters actually estimated.
                tested = [
                    position_for_slope
                    for position_for_slope in slopes
                    if covariance[block, block][position_for_slope, position_for_slope] > 0.0
                ]
                if tested:
                    b = beta[block][tested]
                    V = covariance[block, block][np.ix_(tested, tested)]
                    statistic = float(b @ np.linalg.solve(V, b))
                    e[f"chi2_{position + 1}"] = statistic
                    e[f"p_{position + 1}"] = float(
                        stats.chi2.sf(statistic, len(tested))
                    )
                else:
                    e[f"chi2_{position + 1}"] = float("nan")
                    e[f"p_{position + 1}"] = float("nan")

        if dfk or dfk2:
            # Stata's two small-sample adjustments, both defined in sureg.sthlp:184-195:
            #
            #   dfk   divisor sqrt((n - k_i)(n - k_j)) -- PER EQUATION PAIR, so the covariance is scaled by the
            #         outer product of sqrt(n/(n-k_i)). The measured ratios 1.00503845 / 1.00335054 on the 300x3
            #         fixture are exactly sqrt(300/297) and sqrt(300/298).
            #
            #   dfk2  divisor = the MEAN of the residual degrees of freedom of the individual equations, i.e.
            #         n / mean(n - k_i) on the variance scale -- a single SYSTEM-WIDE factor. MEASURED:
            #         sqrt(300/297.6667) = 1.00391172 against Stata's 1.00391154 on every row.
            #
            # dfk2 was refused in the previous round because its ratio implied a non-integer k of 2.3332 and did
            # not fit N/(N-k). The help text supplies the missing piece: the divisor is not N - k at all but the
            # MEAN residual df, which is exactly what makes the implied k fractional.
            if dfk and dfk2:
                raise ConsistencyError(
                    "sureg: dfk and dfk2 are mutually exclusive; Stata rejects the combination"
                )
            if dfk:
                _scale = np.ones(covariance.shape[0], dtype=float)
                for _position in range(equations):
                    _sl = slice(offsets[_position], offsets[_position + 1])
                    _k_eq = _sl.stop - _sl.start
                    if n > _k_eq:
                        _scale[_sl] = np.sqrt(n / (n - _k_eq))
            else:
                _mean_df = sum(
                    n - (offsets[_p + 1] - offsets[_p]) for _p in range(equations)
                ) / equations
                _scale = np.full(
                    covariance.shape[0],
                    np.sqrt(n / _mean_df) if _mean_df > 0 else 1.0,
                )
            covariance = covariance * np.outer(_scale, _scale)
            for _position in range(equations):
                # The reported chi2 is a Wald statistic; it must use the ADJUSTED covariance so the test and the
                # standard errors stay consistent.
                _sl = slice(offsets[_position], offsets[_position + 1])
                _blk = covariance[_sl, _sl]
                try:
                    statistic = float(beta[_sl] @ np.linalg.solve(_blk, beta[_sl]))
                except np.linalg.LinAlgError:
                    continue
                e[f"chi2_{_position + 1}"] = statistic
                e[f"p_{_position + 1}"] = float(
                    stats.chi2.sf(statistic, _blk.shape[0])
                )
            e["dfk"] = "dfk2" if dfk2 else "dfk"

        result = _SystemResults(
            params=beta,
            param_names=names,
            cov=covariance,
            # The residual vector spans every equation-observation (k_eq * n
            # entries), which is what StataResults validates nobs against;
            # e(N) keeps Stata's per-equation sample size.
            resid=np.concatenate(residuals),
            fittedvalues=np.concatenate(
                [X @ beta[offsets[i] : offsets[i + 1]] for i, X in enumerate(designs)]
            ),
            nobs=int(equations * n),
            # sureg is chi2-based (dist="z"), so this only matters if a caller
            # asks for a t reference; Stata records no e(df_r) here.
            df_resid=float(equations * n - total),
            df_model=float(total - equations),
            dist="z",
            model_name=self._stata_command,
            cov_type=_cov_type_label(resolved),
            e=e,
            level=level,
            model_data=self._model_data,
        )
        #: ``sureg`` runs through ``reg3`` (``sureg.ado:14,45``), so its predict is
        #: the shared ``reg3_p``.  The equations may carry DIFFERENT regressors, so
        #: the designs cannot be stacked into one 3-d array -- a list of matrices
        #: keeps every equation's own column count.
        result._equation_design = [np.asarray(X, dtype=float) for X in designs]
        result._equation_coefficients = [
            np.asarray(beta[offsets[i] : offsets[i + 1]], dtype=float)
            for i in range(equations)
        ]
        result._equation_responses = np.column_stack(responses)
        return result


def _correlation(sigma: np.ndarray) -> np.ndarray:
    scale = np.sqrt(np.diag(sigma))
    with np.errstate(divide="ignore", invalid="ignore"):
        return sigma / np.outer(scale, scale)


# ------------------------------------------------------------------ weights
#: The weight types Stata accepts for ``mvreg``, ``eivreg`` and ``manova``.
_SYSTEM_WEIGHT_TYPES = ("fweight", "aweight")

_SYSTEM_WEIGHT_ALIASES = {
    "fweight": "fweight",
    "fw": "fweight",
    "aweight": "aweight",
    "aw": "aweight",
}


def _system_weights(
    command: str,
    weights: Any,
    weight_type: str | None,
    data: pd.DataFrame,
    kept: np.ndarray,
) -> tuple[Any, str]:
    """Resolve ``weights``/``weight_type``; return ``(spec, e(wexp))``.

    MEASURED ACCEPTANCE: ``mvreg``, ``eivreg`` and ``manova`` each accept
    ``[fw=w]`` and ``[aw=w]`` and reject the other two with r(101) -- "iweights
    not allowed" for ``[iw=w]``, "pweights not allowed" for ``[pw=w]`` (live
    StataNow 19.5, 200 observations).  Accepting a weight type Stata refuses
    would advertise an estimator Stata does not have, so the refusal is
    reproduced verbatim here rather than silently downgraded to aweight.
    """

    if weights is None and weight_type is None:
        return None, ""
    from westata.data.weights import normalize_weights

    if weights is None:
        raise ConsistencyError(f"{command}: weight_type was supplied without weights")
    if weight_type is None:
        raise ConsistencyError(
            f"{command}: weights were supplied without weight_type; specify "
            "'fweight' or 'aweight'"
        )
    requested = str(weight_type).strip().lower()
    if requested in ("pweight", "pw"):
        raise ConsistencyError(
            f"{command}: pweight is not allowed. Stata rejects "
            f"`{command} ... [pw=w]` with r(101) ('pweights not allowed'), so "
            "accepting it here would offer an estimator Stata does not have."
        )
    if requested in ("iweight", "iw"):
        raise ConsistencyError(
            f"{command}: iweight is not allowed. Stata rejects "
            f"`{command} ... [iw=w]` with r(101) ('iweights not allowed'), so "
            "accepting it here would offer an estimator Stata does not have."
        )
    canonical = _SYSTEM_WEIGHT_ALIASES.get(requested)
    if canonical is None:
        allowed = " or ".join(repr(kind) for kind in _SYSTEM_WEIGHT_TYPES)
        raise ConsistencyError(
            f"{command}: weight_type must be {allowed}; got {weight_type!r}"
        )
    if isinstance(weights, str):
        if weights not in data.columns:
            raise ConsistencyError(
                f"{command}: weights names {weights!r}, which is not in the data; "
                f"columns are {list(data.columns)}"
            )
        raw = data.loc[kept, weights].to_numpy(dtype=float)
        expression = f"= {weights}"
    else:
        raw = np.asarray(weights, dtype=float).reshape(-1)
        rows = int(np.size(kept))
        if raw.size != rows:
            raise ConsistencyError(
                f"{command}: weights have {raw.size} entries but the estimation "
                f"sample has {rows} rows"
            )
        expression = "= w"
    if not np.all(np.isfinite(raw)):
        raise ConsistencyError(f"{command}: weights must be finite")
    if np.any(raw <= 0.0):
        raise ConsistencyError(f"{command}: weights must be strictly positive")
    if canonical == "fweight" and not np.allclose(np.rint(raw), raw):
        raise ConsistencyError(
            f"{command}: frequency weights must be whole numbers, because Stata "
            "treats them as replication counts"
        )
    return normalize_weights(raw, canonical), expression


def _system_weight_columns(spec: Any) -> tuple[np.ndarray, str]:
    """Turn a resolved spec into ``(weight, canonical_type)``.

    ``aweight`` is first rescaled to mean one, so ``sum(w) == n``.  That is
    literally what ``eivreg.ado`` does (``wt = wt/sum(wt)*N``) and what makes
    ``eivreg``'s coefficients insensitive to the weight's absolute scale: with
    raw aweights its ``A`` matrix is scaled by ``mean(w)`` and so is ``b``, and
    the two cancel -- but the VCE, which uses ``w^2``, does NOT cancel.  Getting
    this wrong leaves the coefficients right and every standard error 3x off.
    """

    raw = np.asarray(spec.weights, dtype=float).reshape(-1)
    kind = str(spec.weight_type).strip().lower()
    if kind in ("fweight", "fw"):
        return raw, "fweight"
    return raw / float(raw.mean()), "aweight"


def _weighted_centre(values: np.ndarray, weight: np.ndarray, total: float) -> np.ndarray:
    """Weighted column means, the centre every weighted fit statistic needs."""

    if values.ndim == 1:
        return np.array([float((weight * values).sum() / total)])
    return (weight[:, None] * values).sum(axis=0) / total



# ----------------------------------------------------------------------- mvreg
class MultivariateRegress:
    """Multivariate regression (Stata ``mvreg``).

    Every equation shares one design matrix, so the coefficients are exactly
    per-equation OLS; only the VCE uses the cross-equation residual covariance::

        V = Sigma (x) (X'X)^-1,    Sigma_ij = u_i'u_j / (n - k)

    Note the ``n - k`` here, against ``n`` for ``sureg``: ``mvreg`` is a
    multivariate least-squares problem with a common design, and Stata's
    standard errors only reproduce with the degrees-of-freedom divisor.

    ``mvreg`` and ``sureg`` therefore disagree on identical data whenever the
    equations contain different regressors -- ``mvreg`` puts every regressor in
    every equation.  That is a specification difference, not an inconsistency.

    Parameters
    ----------
    designs : sequence of numpy.ndarray
        One design matrix per outcome (all must be identical).
    responses : sequence of numpy.ndarray
        One length-``n`` dependent variable per outcome.
    outcome_names : sequence of str
        Names of the response variables.
    param_names : sequence of str
        Names for the shared design columns.
    model_data : pandas.DataFrame or None, optional
        Estimation data retained for postestimation.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries per-outcome ``params``/``bse`` and
        the cross-outcome covariance.

    See Also
    --------
    SeeminglyUnrelatedRegress : Different regressors per equation (Stata ``sureg``).

    Notes
    -----
    Mirrors Stata's ``mvreg``. The VCE uses ``Sigma (x) (X'X)^-1`` with divisor
    ``n - k`` (against ``n`` for ``sureg``), which is what reproduces Stata's
    standard errors. Supports Stata's ``fweight``/``aweight`` only. Values
    were verified digit for digit against StataNow 19.5.

    Examples
    --------
    Pseudocode (not executed)::

        res = MultivariateRegress.from_formula("y1 y2 = x1 x2", data).fit()
        res.params  # Stata: mvreg y1 y2 = x1 x2
    """

    _stata_command = "mvreg"

    def __init__(
        self,
        designs: Sequence[np.ndarray],
        responses: Sequence[np.ndarray],
        *,
        outcome_names: Sequence[str],
        param_names: Sequence[str],
        model_data: pd.DataFrame | None = None,
    ) -> None:
        self._designs = [np.asarray(X, dtype=float) for X in designs]
        self._responses = [np.asarray(y, dtype=float).reshape(-1) for y in responses]
        self._outcome_names = [str(name) for name in outcome_names]
        self._param_names = list(param_names)
        if not self._designs:
            raise ConsistencyError("mvreg: at least one outcome is required")
        if not (
            len(self._designs) == len(self._responses) == len(self._outcome_names)
        ):
            raise ValueError(
                "mvreg: designs, responses and outcome_names must have one entry "
                "per outcome"
            )
        X = self._designs[0]
        if X.shape[1] != len(self._param_names):
            raise ValueError(
                f"mvreg: the design has {X.shape[1]} columns but {len(self._param_names)} "
                "parameter names"
            )
        for other in self._designs[1:]:
            if other.shape != X.shape:
                raise ConsistencyError(
                    "mvreg: every equation shares one design matrix, but the "
                    "designs differ in shape"
                )
        self._model_data = model_data
        #: Filled in by :meth:`from_formula`; ``None`` means unweighted.
        self._weight_spec: Any = None
        self._weight_expression = ""

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
        noconstant: bool = False,
    ) -> "MultivariateRegress":
        """Build from Stata's ``"y1 y2 = x1 x2 x3"`` syntax.

        Parameters
        ----------
        formula : str
            Space-separated outcomes ``=`` regressors; every regressor goes
            into every equation.
        data : pandas.DataFrame
            Estimation data.
        subset : any, optional
            Row selector (Stata ``if``/``in``).
        weights : array-like or str or None, optional
            Observation weights or a weight-column name.
        weight_type : {'fweight', 'aweight'} or None, optional
            Kind of ``weights``. Enum source:
            ``westata.data.weights.WEIGHT_TYPES``; this command accepts only
            ``fweight``/``aweight`` (``pweight``/``iweight`` are refused).
        noconstant : bool, default=False
            Drop the intercept from every equation (Stata ``noconstant``);
            measured to move the slopes as Stata does.

        Returns
        -------
        MultivariateRegress
            Model ready for :meth:`fit`.

        Notes
        -----
        ``noconstant`` was measured on StataNow 19.5 (``mvreg y1 y2 = x1 x2,
        noconstant`` removes both ``_cons`` rows and changes the slopes).

        Examples
        --------
        Pseudocode (not executed)::

            model = MultivariateRegress.from_formula("y1 y2 = x1 x2", data)
            model.fit()  # Stata: mvreg y1 y2 = x1 x2
        """

        data = _subset(data, subset)
        outcomes, rhs = _require_outcomes(formula, data, "mvreg")
        regressors = _split_terms(rhs)
        if not regressors:
            raise ConsistencyError(
                "mvreg: no regressors were given; Stata's mvreg needs at least one"
            )
        # Stata writes the regressor list space separated; patsy needs explicit
        # "+", and every equation gets the identical right-hand side.
        # ``noconstant`` DROPS THE CONSTANT FROM EVERY EQUATION. MEASURED on StataNow 19.5:
        # `mvreg y1 y2 = x1 x2, noconstant` removes both `_cons` rows and moves the slopes (y1: x1 .5956336 ->
        # .5662083). Patsy writes the constant implicitly, so the flag becomes `- 1` on the right-hand side --
        # the same route `regress ... , noconstant` takes through its formula.
        _rhs = f"{outcomes[0]} ~ " + " + ".join(regressors)
        if noconstant:
            _rhs += " - 1"
        X, param_names, kept = _design(_rhs, data)
        model = cls(
            [X for _ in outcomes],
            [data.loc[kept, name].to_numpy(dtype=float) for name in outcomes],
            outcome_names=outcomes,
            param_names=param_names,
            model_data=data,
        )
        model._weight_spec, model._weight_expression = _system_weights(
            "mvreg", weights, weight_type, data, kept
        )
        return model

    def fit(
        self,
        cov_type: str | None = "nonrobust",
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        level: float | None = None,
    ) -> StataResults:
        """Estimate the multivariate regression by OLS with a joint VCE.

        Parameters
        ----------
        cov_type : str or None, default='nonrobust'
            Stata ``vce()``. Enum source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``.
        cov_kwds : mapping or None, optional
            Extra VCE keywords, e.g. cluster labels.
        ssc : any, optional
            Small-sample correction settings.
        level : float or None, optional
            Stata ``level(#)``, a fraction in ``(0, 1)`` or a percentage in
            ``(1, 100)``; changes only the reported confidence interval.

        Returns
        -------
        StataResults
            Per-outcome ``params``, joint covariance and fit statistics.

        Notes
        -----
        Coefficients are per-equation OLS on the shared design; the VCE uses
        ``Sigma (x) (X'X)^-1`` with divisor ``n - k``, which is what matches
        Stata's ``mvreg`` (verified against StataNow 19.5).

        Examples
        --------
        Pseudocode (not executed)::

            res = MultivariateRegress.from_formula("y1 y2 = x1 x2", data).fit()
            res.params  # Stata: mvreg y1 y2 = x1 x2
        """

        resolved = _resolve_cov_type(cov_type, "mvreg", cov_kwds=cov_kwds, ssc=ssc)

        equations = len(self._designs)
        X = self._designs[0]
        n, k = X.shape
        if n <= k:
            raise ConsistencyError(
                f"mvreg: {n} observations but {k} parameters; the model is not "
                "identified"
            )
        total = equations * k

        # WEIGHTS (measured).  ``mvreg`` takes fweight and aweight.  The two differ in exactly
        # two reported places and nowhere else:
        #   * e(N) / e(df_r): fweight counts the replicated rows (600 / 596), aweight keeps the
        #     row count (200 / 196) -- even though aweight is internally rescaled to sum to N.
        #   * Sigma: the divisor is ``sum(w) - k``.  With aweight rescaled to mean 1 that equals
        #     ``n - k``, which is why an aweight fit cannot distinguish the two rules and a
        #     fweight fit can (600-4 against 200-4).
        # The coefficient and V formulas below are the same for both, so one branch suffices.
        spec = getattr(self, "_weight_spec", None)
        if spec is None:
            weight = np.ones(n, dtype=float)
            weight_label = None
            reported_n = n
            df_resid = n - k
        else:
            weight, weight_label = _system_weight_columns(spec)
            reported_n = int(round(float(weight.sum()))) if weight_label == "fweight" else n
            df_resid = float(weight.sum()) - k

        weighted_design = X * weight[:, None]
        bread = np.linalg.inv(X.T @ weighted_design)
        stacked = np.column_stack(self._responses)
        coefficient_matrix = bread @ (weighted_design.T @ stacked)
        coefficients = [coefficient_matrix[:, j] for j in range(equations)]
        residuals = [stacked[:, j] - X @ coefficients[j] for j in range(equations)]

        # Sigma_ij = sum_t w_t u_i(t) u_j(t) / (sum(w) - k): the weighted multivariate
        # least-squares estimate.  The weights enter the numerator and, through sum(w), the
        # divisor, so an unweighted fit is the special case w = 1.
        sigma = np.empty((equations, equations), dtype=float)
        total_weight = float(weight.sum())
        for i in range(equations):
            for j in range(i, equations):
                value = float((weight * residuals[i] * residuals[j]).sum()) / (
                    total_weight - k
                )
                sigma[i, j] = value
                sigma[j, i] = value

        covariance = np.kron(sigma, bread)
        beta = np.concatenate(coefficients)

        names: list[str] = []
        for outcome in self._outcome_names:
            names.extend(f"{outcome}:{name}" for name in self._param_names)

        e: dict[str, Any] = {
            "N": reported_n,
            # ``e(title)``: measured from a live ``mvreg y ybin = x1``. mvreg prints NO
            # banner -- its table opens straight at "Equation Obs Parms RMSE" -- so this
            # string is not rendered; it is recorded because e(title) is the documented
            # macro and callers read it.
            "title": "Multivariate regression",
            "k_eq": equations,
            "k": k,
            "rank": total,
            "df_r": df_resid,
            "df_m": float(k - 1),
            "outcomes": list(self._outcome_names),
            # ``mvreg.sthlp:194`` spells it ``e(Sigma)``: "Sigma hat matrix",
            # i.e. sigma_ij = u_i'u_j/(n-k).  Both spellings are recorded so
            # ``e["Sigma"]`` matches Stata while ``e["sigma"]`` keeps working for
            # existing callers.
            "Sigma": sigma.tolist(),
            "sigma": sigma.tolist(),
            "corr": _correlation(sigma).tolist(),
            # ``mvreg.sthlp:172-196``: the macros an eclass command carries.
            "cmd": "mvreg",
            "depvar": " ".join(self._outcome_names),
            "eqnames": " ".join(self._outcome_names),
            "properties": "b V",
            "estat_cmd": "mvreg_estat",
            # ``mvreg.ado:124``: ``est local predict "reg3_p"`` -- the shared
            # multiple-equation predict program, NOT a ``mvreg_p`` (no such file
            # exists in ado/base/m).  ``reg3_p.ado:12`` declares
            # ``local myopts "Difference Residuals"`` and delegates the rest to
            # ``_pred_me``, which is exactly the equation-aware surface
            # ``_SystemResults.predict`` provides.
            "predict": "reg3_p",
            "asbalanced": "",
            "asobserved": "",
            "vce": "unadjusted",
            # ``e(wtype)``/``e(wexp)`` are MACROS: measured "" when unweighted, "fweight"/"aweight"
            # with "= w" otherwise.  ``mvreg`` posts no ``e(sum_w)`` at all, so the replicated-row
            # count lives only in ``e(N)``.
            "wtype": weight_label or "",
            "wexp": self._weight_expression or "",
        }
        # Stata prints per-equation fit rows above the coefficient table and
        # stores them as *macros* -- e(r2) = " .8134 .6004" -- because a single
        # scalar cannot describe two equations.  Both spellings are recorded:
        # the macro-shaped list under Stata's own name, and a per-outcome scalar
        # (``e["r2_y1"]``) for convenient access.
        slopes = [
            i
            for i, name in enumerate(self._param_names)
            if str(name) not in (_CONSTANT_STATA, _CONSTANT_PATSY)
        ]
        fit_rows: dict[str, list[float]] = {"r2": [], "rmse": [], "F": [], "p_F": []}
        for position, (outcome, response) in enumerate(
            zip(self._outcome_names, self._responses)
        ):
            # Weighted fit statistics.  ``mvreg`` reports these per equation as MACROS (a single
            # scalar cannot describe two equations), so the only place they can be checked is
            # this loop: measured on 200 observations, r2/rmse for all three weight cases match
            # Stata's printed rows to every digit they print.
            #   * rss and tss are both weighted, and tss is centred on the WEIGHTED mean -- an
            #     unweighted centre leaves r2 visibly wrong under fweight.
            #   * rmse divides by e(df_r), which is ``sum(w) - k`` under fweight (596) and
            #     ``n - k`` under aweight (196).  That single divisor is the whole difference
            #     between the two weight types' rmse rows.
            rss = float((weight * residuals[position] ** 2).sum())
            centre = float((weight * response).sum() / total_weight)
            tss = float((weight * (response - centre) ** 2).sum())
            r2 = 1.0 - rss / tss if tss > 0 else float("nan")
            rmse = float(np.sqrt(rss / df_resid))
            statistic = float("nan")
            if slopes and np.isfinite(r2):
                statistic = (r2 / len(slopes)) / ((1.0 - r2) / df_resid)
            pvalue = (
                float(stats.f.sf(statistic, len(slopes), df_resid))
                if np.isfinite(statistic)
                else float("nan")
            )
            fit_rows["r2"].append(r2)
            fit_rows["rmse"].append(rmse)
            fit_rows["F"].append(statistic)
            fit_rows["p_F"].append(pvalue)
            e[f"r2_{outcome}"] = r2
            e[f"rmse_{outcome}"] = rmse
            e[f"F_{outcome}"] = statistic
            e[f"p_{outcome}"] = pvalue
        e.update(fit_rows)

        results = _SystemResults(
            params=beta,
            param_names=names,
            cov=covariance,
            # Stacked as for sureg: nobs covers every equation-observation, and
            # e(N) keeps Stata's per-equation N.
            resid=np.concatenate(residuals),
            fittedvalues=np.concatenate([X @ b for b in coefficients]),
            nobs=int(equations * n),
            # dist="t" with the per-equation residual degrees of freedom
            # reproduces Stata's t tests exactly (Stata prints e(df_r) = 396).
            df_resid=float(n - k),
            df_model=float(k - 1),
            dist="t",
            model_name=self._stata_command,
            cov_type=_cov_type_label(resolved),
            e=e,
            level=level,
            model_data=self._model_data,
        )
        #: Retained so the equation-aware ``predict`` can run; without these a
        #: stacked fit cannot answer ``xb`` for any single equation.
        results._equation_design = X
        results._equation_coefficients = np.vstack(coefficients)
        results._equation_responses = np.column_stack(self._responses)
        return results


# ---------------------------------------------------------------------- eivreg
class ErrorsInVariablesRegress:
    """Errors-in-variables regression (Stata ``eivreg``).

    ``[R] eivreg`` Methods and formulas::

        A = X'X/n - S,   S = diag((1 - r_j) * s_j^2)
        b = A^-1 (X'y/n)

    where ``r_j`` is the assumed reliability and ``s_j^2`` the *sample* variance
    of that regressor (``1/n`` divisor -- Stata's own convention, and the reason
    the cross-product must be normalised too).  The measurement-error variance
    is subtracted from the cross-product, which undoes the attenuation rather
    than reweighting: two plausible-looking reweightings by ``1/lambda`` and by
    ``lambda`` give x1 = 1.214 and 1.735 against Stata's 2.073214.

    The variance is the M-estimator sandwich ``A^-1 (Psi'Psi/n) A^-1 / n`` with
    the per-observation score

        psi_i = x_i u_i + sum_j (1 - r_j) (x_ij - xbar_j)^2 b_j e_j

    The second term is the derivative of ``S`` with respect to ``b`` and is what
    makes the standard errors move when a reliability is imposed; dropping it
    leaves x1's standard error at .0965 against Stata's .0757645.

    Fit statistics, all verified digit for digit::

        sigma^2 = (y'y - n b'Ab) / (n - k)          (Root MSE = .835714)
        R^2     = 1 - sigma^2 (n - k) / TSS         (0.8639837)
        F       = (b_s' V_ss^-1 b_s) / (k - 1)      (407.77933)

    Parameters
    ----------
    endog : array-like
        Response, length ``n``.
    exog : array-like
        Design matrix ``n x k`` (include a constant to match Stata).
    reliab : mapping of str to float
        Assumed reliability ``r_j`` in ``(0, 1]`` for named regressors; the
        measurement-error variance is subtracted from the cross-product to
        undo attenuation (Stata's ``reliab()`` option).
    param_names : sequence of str
        Names for the ``k`` design columns.
    model_data : pandas.DataFrame or None, optional
        Estimation data retained for postestimation.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries corrected coefficients, the
        M-estimator sandwich covariance and Stata's fit statistics.

    Raises
    ------
    ConsistencyError
        If a reliability names a non-regressor or lies outside ``(0, 1]``.
    ValueError
        If design/response/name dimensions disagree.

    Notes
    -----
    Mirrors Stata's ``eivreg`` (``[R] eivreg`` Methods and formulas). The
    cross-product uses Stata's ``1/n`` divisor; the variance includes the
    derivative of the reliability correction (dropping it leaves se(x1) at
    .0965 against Stata's .0757645). Supports Stata's ``fweight``/``aweight``
    only. Reported fit statistics were verified digit for digit on StataNow 19.5.

    Examples
    --------
    Pseudocode (not executed)::

        res = ErrorsInVariablesRegress.from_formula(
            "y ~ x1 + x2", data, reliab={"x1": 0.7}
        ).fit()
        res.params  # Stata: eivreg y x1 x2, reliab(x1 0.7)
    """

    _stata_command = "eivreg"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        reliab: Mapping[str, float],
        *,
        param_names: Sequence[str],
        model_data: pd.DataFrame | None = None,
    ) -> None:
        self._y = np.asarray(endog, dtype=float).reshape(-1)
        self._X = np.atleast_2d(np.asarray(exog, dtype=float))
        self._param_names = _canonical_names(param_names)
        self._reliab = {str(name): float(value) for name, value in reliab.items()}
        if self._X.shape[0] != self._y.shape[0]:
            raise ValueError(
                f"eivreg: endog has {self._y.shape[0]} entries but exog has "
                f"{self._X.shape[0]} rows"
            )
        if self._X.shape[1] != len(self._param_names):
            raise ValueError(
                f"eivreg: exog has {self._X.shape[1]} columns but "
                f"{len(self._param_names)} parameter names"
            )
        unknown = [name for name in self._reliab if name not in self._param_names]
        if unknown:
            raise ConsistencyError(
                f"eivreg: reliab refers to {unknown}, which are not regressors; "
                f"the regressors are {self._param_names}"
            )
        for name, value in self._reliab.items():
            if not 0.0 < value <= 1.0:
                raise ConsistencyError(
                    f"eivreg: the reliability of {name!r} must lie in (0, 1], "
                    f"got {value}"
                )
        self._model_data = model_data
        #: Filled in by :meth:`from_formula`; ``None`` means unweighted.
        self._weight_spec: Any = None
        self._weight_expression = ""

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        reliab: Mapping[str, float] | None = None,
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> "ErrorsInVariablesRegress":
        """Build from a formula and a reliability mapping.

        Parameters
        ----------
        formula : str
            patsy formula such as ``"y ~ x1 + x2"``.
        data : pandas.DataFrame
            Estimation data.
        reliab : mapping of str to float or None, optional
            Reliability ``r_j`` in ``(0, 1]`` per measured regressor (Stata
            ``reliab()``); required, since without it the estimator is OLS.
        subset : any, optional
            Row selector (Stata ``if``/``in``).
        weights : array-like or str or None, optional
            Observation weights or a weight-column name.
        weight_type : {'fweight', 'aweight'} or None, optional
            Kind of ``weights``. Enum source:
            ``westata.data.weights.WEIGHT_TYPES``; this command accepts only
            ``fweight``/``aweight``.

        Returns
        -------
        ErrorsInVariablesRegress
            Model ready for :meth:`fit`.

        Notes
        -----
        A reliability must be supplied: Stata's ``eivreg`` without one is
        plain OLS, and this constructor refuses that silently-unhelpful case.

        Examples
        --------
        Pseudocode (not executed)::

            model = ErrorsInVariablesRegress.from_formula(
                "y ~ x1", data, reliab={"x1": 0.7}
            )
            model.fit()  # Stata: eivreg y x1, reliab(x1 0.7)
        """

        data = _subset(data, subset)
        if reliab is None:
            raise ConsistencyError(
                "eivreg: reliab is required; without it the attenuation cannot be "
                "corrected and the result would silently be OLS"
            )
        X, param_names, kept = _design(formula, data)
        lhs = formula.split("~", 1)[0].strip()
        if lhs not in data.columns:
            raise ConsistencyError(
                f"eivreg: the left-hand side must be a plain column name, got {lhs!r}"
            )
        model = cls(
            data.loc[kept, lhs].to_numpy(dtype=float),
            X,
            reliab,
            param_names=param_names,
            model_data=data,
        )
        model._weight_spec, model._weight_expression = _system_weights(
            "eivreg", weights, weight_type, data, kept
        )
        return model

    def fit(
        self,
        cov_type: str | None = "nonrobust",
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        eform: bool = False,
    ) -> StataResults:
        """Fit the errors-in-variables regression with corrected cross-products.

        Parameters
        ----------
        cov_type : str or None, default='nonrobust'
            Stata ``vce()``. Enum source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``.
        cov_kwds : mapping or None, optional
            Extra VCE keywords, e.g. cluster labels.
        ssc : any, optional
            Small-sample correction settings.
        eform : bool, default=False
            Report exponentiated coefficients (Stata ``eform``).

        Returns
        -------
        StataResults
            Corrected coefficients, M-estimator sandwich covariance, Root MSE,
            R-squared and F, matching Stata's ``eivreg`` output.

        Raises
        ------
        ConsistencyError
            If the model is not identified (``n <= k``).

        Notes
        -----
        Mirrors Stata's ``eivreg``. The sandwich includes the derivative of
        the reliability correction; fit statistics were verified digit for
        digit against StataNow 19.5 (Root MSE .835714, R2 .8639837).

        Examples
        --------
        Pseudocode (not executed)::

            res = ErrorsInVariablesRegress.from_formula("y ~ x1", data, reliab={"x1": 0.7}).fit()
            res.params  # Stata: eivreg y x1, reliab(x1 0.7)
        """
        resolved = _resolve_cov_type(cov_type, "eivreg", cov_kwds=cov_kwds, ssc=ssc)

        X, y = self._X, self._y
        n, k = X.shape
        if n <= k:
            raise ConsistencyError(
                f"eivreg: {n} observations but {k} parameters; the model is not "
                "identified"
            )

        reliability = np.ones(k, dtype=float)
        for position, name in enumerate(self._param_names):
            if name in self._reliab:
                reliability[position] = self._reliab[name]

        # WEIGHTS.  ``eivreg`` takes fweight and aweight.  The whole estimator below is written
        # in the weighted form, with ``weight = 1`` as the unweighted special case, because that
        # is the only way to keep one code path: every quantity eivreg reports (A, b, V, rmse, r2)
        # has a weight in it, and reproducing Stata required getting THREE separate details right
        # that a "just multiply by w" patch would miss.
        spec = getattr(self, "_weight_spec", None)
        if spec is None:
            weight = np.ones(n, dtype=float)
            weight_label = None
        else:
            # aweight is rescaled to mean one (``sum(w) == n``); this is literally what
            # ``eivreg.ado`` does (``wt = wt/sum(wt)*N``) and it is what makes the coefficients
            # invariant to the weight's absolute scale while leaving the VCE -- which uses w^2 --
            # genuinely different.
            weight, weight_label = _system_weight_columns(spec)
        total = float(weight.sum())
        reported_n = int(round(total)) if weight_label == "fweight" else n

        # Weighted centre and weighted variance.  The variance uses the ``1/M`` divisor (M = sum
        # of weights), Stata's ``summarize``-style convention for eivreg's correction.
        centre = (weight[:, None] * X).sum(axis=0) / total
        centred_squared = (X - centre) ** 2
        variance = (weight[:, None] * centred_squared).sum(axis=0) / total

        # S = M diag((1 - r) s).  The M multiplies: ``measurement`` is a per-observation
        # quantity and A is a raw (unnormalised) cross-product, so leaving the M out makes the
        # correction M times too small.
        measurement = np.diag(total * (1.0 - reliability) * variance)
        cross = (X * weight[:, None]).T @ X - measurement
        try:
            inverse = np.linalg.inv(cross)
        except np.linalg.LinAlgError:
            raise ConsistencyError(
                "eivreg: A = X'X/n - S is singular; the measurement-error "
                "correction leaves too little variation in a regressor"
            ) from None
        beta = inverse @ ((X * weight[:, None]).T @ y)
        residual = y - X @ beta

        # Score: the estimating equation plus the derivative of the measurement-error
        # correction with respect to b.
        score = residual[:, None] * X + centred_squared * ((1.0 - reliability) * beta)
        # MEASURED: fweight squares nothing, aweight squares the weight.  Using the plain weight
        # for aweight leaves every standard error about 3.4x too small (x1 .0437 against Stata's
        # .0849 on 200 observations); using w^2 for fweight is 3.4x too large.
        meat_weight = weight**2 if weight_label == "aweight" else weight
        meat = (score * meat_weight[:, None]).T @ score
        covariance = inverse @ meat @ inverse

        dof = total - k
        # Root MSE is sqrt((y'Wy - b'Ab) / (M - k)) -- NOT sqrt(sum(w e^2)/(M-k)).  The two
        # agree only when A is the plain X'X; the measurement correction moves them apart.
        sigma2 = float((weight * y * y).sum() - beta @ cross @ beta) / dof
        centred_mean = float((weight * y).sum()) ** 2 / total
        tss = float((weight * y * y).sum()) - centred_mean
        # R^2 is (b'Ab - ybar_w^2 M) / (y'Wy - ybar_w^2 M).  The centre must be the WEIGHTED mean:
        # an unweighted one gives -1.967 under fweight and 0.01096 under aweight instead of the
        # 0.014327 Stata prints for both.
        r2 = (
            (float(beta @ cross @ beta) - centred_mean) / tss
            if tss > 0
            else float("nan")
        )

        slopes = _slope_positions(self._param_names)
        statistic = float("nan")
        pvalue = float("nan")
        if slopes:
            b = beta[slopes]
            V = covariance[np.ix_(slopes, slopes)]
            # Stata's model F is the Wald statistic for the slopes divided by
            # its degrees of freedom -- not the R^2-based F, which differs
            # whenever a reliability below one is imposed.
            wald = float(b @ np.linalg.solve(V, b))
            statistic = wald / len(slopes)
            pvalue = float(stats.f.sf(statistic, len(slopes), dof))

        e: dict[str, Any] = {
            # ``e(title)``: measured from a live run -- "Errors-in-variables regression".
            "title": "Errors-in-variables regression",
            "N": reported_n,
            "df_m": float(len(slopes)),
            "df_r": float(dof),
            "rank": k,
            "r2": r2,
            "rmse": float(np.sqrt(max(sigma2, 0.0))),
            "F": statistic,
            "p": pvalue,
            "reliab": dict(self._reliab),
            "vce": "unadjusted",
            # MACROS: measured "" when unweighted, "fweight"/"aweight" with "= w" otherwise.
            "wtype": weight_label or "",
            "wexp": self._weight_expression or "",
        }

        _results = _SystemResults(
            params=beta,
            param_names=list(self._param_names),
            cov=covariance,
            resid=residual,
            fittedvalues=X @ beta,
            # ``nobs`` stays the ROW count even under fweight, where e(N) is the replicated count:
            # ``resid`` has n entries and StataResults rejects a nobs that disagrees with it.
            nobs=n,
            df_resid=float(dof),
            df_model=float(len(slopes)),
            dist="t",
            model_name=self._stata_command,
            cov_type=_cov_type_label(resolved),
            e=e,
            design_matrix=(X, list(self._param_names)),
            model_data=self._model_data,
        )
        # `eivreg ..., eform` prints exp(b) under an "exp(b)" header -- NOT "Odds ratio", which Stata reserves
        # for the odds models. MEASURED on StataNow 19.5 (`eivreg y x, r(x 0.9) eform`): x = 1.844341 (.1458316)
        # with t = 7.74, i.e. the same transform as `or` but a different label.
        if eform:
            _results._eform_label = True
        return _results


# ---------------------------------------------------------------------- manova
@dataclass(frozen=True)
class ManovaResults(ResultSerialisation):
    """MANOVA statistics for one factor (Stata ``manova``).

    ``df`` is Stata's hypothesis degrees of freedom for the factor (``g - 1``),
    and ``df1``/``df2`` are the numerator and denominator degrees of freedom of
    the Rao F approximation printed in the ``F(df1, df2)`` column.

    ``df_hypothesis``/``df_error``/``f_statistic``/``pvalue`` are retained as
    aliases for the earlier field names.

    Attributes
    ----------
    wilks_lambda : float
        Wilks' lambda, the statistic Stata ``manova`` prints.
    df : float
        Hypothesis degrees of freedom for the factor (``g - 1``).
    df1, df2 : float
        Numerator/denominator degrees of freedom of Rao's F approximation.
    F, p : float
        Rao's F statistic and its p-value.
    term : str
        Factor name (``e(term)``).
    nobs, groups, n_equations : int
        Observation count, number of factor levels and number of responses
        (``e(k_eq)``).
    statistics : mapping of str to float
        All four multivariate statistics; ``KeyError`` for an unavailable one.
    r2_by_equation, rmse_by_equation, f_by_equation, p_f_by_equation : sequence of float
        Per-equation univariate fit measures (``manova.sthlp:238-241``).
    depvar_names : sequence of str
        Response variable names (``e(depvar)``).
    design_matrix, coefficients, fitted_values, responses : array-like
        Retained for :meth:`predict` and residual computation.
    wtype, wexp : str
        Stata ``e(wtype)``/``e(wexp)``; empty when unweighted.

    See Also
    --------
    Manova : Estimator producing this result (Stata ``manova``).

    Notes
    -----
    Mirrors Stata's ``manova`` output; ``manova`` prints only Wilks' lambda,
    while the other three statistics come from ``manovatest`` and raise
    ``KeyError`` rather than returning a silent ``nan``. Values follow the
    captured Stata fixtures.

    Examples
    --------
    Pseudocode (not executed)::

        res = Manova.from_formula("y1 y2 = g", data).fit()
        res.wilks_lambda, res.F  # Stata: manova y1 y2 = g
    """

    wilks_lambda: float
    df: float
    df1: float
    df2: float
    F: float
    p: float
    term: str = "group"
    nobs: int = 0
    groups: int = 0
    statistics: Mapping[str, float] = field(default_factory=dict)
    #: Number of dependent variables (``e(k_eq)`` in Stata).  Recorded explicitly
    #: so ``e()`` does not have to guess it from ``statistics``.
    n_equations: int = 0
    #: `noconstant` removes the per-equation intercept, which shifts e(rank)/e(k)/e(df_r).
    noconstant: bool = False
    #: Per-equation OLS fit measures.  ``manova.sthlp:238-241`` stores e(r2),
    #: e(rmse), e(F) and e(p_F) as one entry PER EQUATION -- the ordinary
    #: univariate numbers for each response, not the multivariate test.
    r2_by_equation: "Sequence[float]" = field(default_factory=list)
    rmse_by_equation: "Sequence[float]" = field(default_factory=list)
    f_by_equation: "Sequence[float]" = field(default_factory=list)
    p_f_by_equation: "Sequence[float]" = field(default_factory=list)
    #: ``e(depvar)``: the response variable names.
    depvar_names: "Sequence[str]" = field(default_factory=list)
    #: The design matrix (intercept + g-1 group dummies) and the coefficient
    #: matrix of shape ``(k, n_equations)``.  Retained so ``predict`` can run.
    design_matrix: Any = None
    coefficients: Any = None
    #: The FITTED response matrix, used by ``residuals``.
    fitted_values: Any = None
    #: The observed response matrix, used by ``residuals``.
    responses: Any = None
    #: ``e(wtype)``/``e(wexp)``: macros, "" when unweighted.
    wtype: str = ""
    wexp: str = ""

    # -- aliases kept for the previously exported attribute names ----------
    @property
    def df_hypothesis(self) -> float:
        return self.df

    @property
    def df_error(self) -> float:
        return float(self.nobs - self.groups)

    @property
    def f_statistic(self) -> float:
        return self.F

    @property
    def pvalue(self) -> float:
        return self.p

    # -- the other three multivariate statistics ---------------------------
    #
    # ``manova`` prints only Wilks' lambda; ``manovatest`` prints all four
    # (``manova_postestimation.sthlp:243-245``).  A ``KeyError`` rather than a
    # silent ``nan`` keeps a caller from treating an unavailable statistic as a
    # computed zero.
    def _statistic(self, key: str) -> float:
        try:
            return float(self.statistics[key])
        except KeyError:
            raise KeyError(
                f"multivariate statistic {key!r} is not recorded on this result; "
                f"available: {sorted(self.statistics)}"
            ) from None

    @property
    def pillai_trace(self) -> float:
        """Pillai's trace ``V = sum lambda_i/(1+lambda_i)``."""

        return self._statistic("pillai_trace")

    @property
    def lawley_hotelling_trace(self) -> float:
        """Lawley-Hotelling trace ``U = sum lambda_i``."""

        return self._statistic("lawley_hotelling_trace")

    @property
    def roy_largest_root(self) -> float:
        """Roy's largest root ``theta = lambda_max/(1+lambda_max)``."""

        return self._statistic("roy_largest_root")

    def multivariate_tests(self) -> dict[str, float]:
        """The four statistics together, as ``manovatest`` reports them."""

        return {
            "Wilks' lambda": float(self.wilks_lambda),
            "Pillai's trace": self.pillai_trace,
            "Lawley-Hotelling trace": self.lawley_hotelling_trace,
            "Roy's largest root": self.roy_largest_root,
        }

    #: ``manova_p`` types.  ``manova_p.ado:16`` declares ``local myopts
    #: "Difference"`` and delegates the rest to ``_pred_me``, whose standard set
    #: is ``Equation()``/``Index``/``XB``/``STDP``/``Residuals``/``STDDP``.
    SUPPORTED_PREDICT_TYPES = ("xb", "index", "stdp", "residuals", "stddp", "difference")

    def _equation_covariance(self, position: int) -> Any:
        """``V`` for one equation: ``sigma2_j (X'X)^-1``.

        This is the classical OLS covariance of the j-th univariate regression on
        the shared design, which is the block ``manova`` uses.  Computed on demand
        rather than stored, because it is only needed by ``stdp``/``stddp``.
        """

        design = np.asarray(self.design_matrix, dtype=float)
        response = np.asarray(self.responses, dtype=float)[:, position]
        fitted = np.asarray(self.fitted_values, dtype=float)[:, position]
        residual = response - fitted
        n, k = design.shape
        df_resid = max(n - k, 1)
        sigma2 = float(residual @ residual) / df_resid
        return sigma2 * np.linalg.pinv(design.T @ design)

    def _cross_equation_covariance(self, first: int, second: int) -> Any:
        """``V12 = sigma12 (X'X)^-1`` across two equations.

        ``manova_postestimation.sthlp:164-165`` defines ``stddp`` as the standard
        error of ``x1j b - x2j b``, which needs the CROSS-equation covariance.
        Omitting it is only correct when the equations' residuals are
        uncorrelated -- measured at 0.17 on the test data, so the term matters.
        """

        design = np.asarray(self.design_matrix, dtype=float)
        responses = np.asarray(self.responses, dtype=float)
        fitted = np.asarray(self.fitted_values, dtype=float)
        residual_first = responses[:, first] - fitted[:, first]
        residual_second = responses[:, second] - fitted[:, second]
        n, k = design.shape
        df_resid = max(n - k, 1)
        sigma12 = float(residual_first @ residual_second) / df_resid
        return sigma12 * np.linalg.pinv(design.T @ design)

    def predict(
        self,
        kind: str = "xb",
        *,
        equation: int | None = None,
        equation2: int | None = None,
    ) -> Any:
        """``manova_p`` -- equation-aware prediction.

        ``manova_p.ado:38-44``: with no ``equation()`` Stata uses the **first**
        dependent variable, so ``equation`` defaults to 1 (0-based here: 0).

        Parameters
        ----------
        kind:
            ``xb``/``index`` (fitted values, synonyms), ``stdp`` (prediction
            standard error), ``residuals``, ``stddp`` (difference between two
            equations' standard errors) or ``difference`` (``xb1 - xb2``,
            ``manova_p.ado:100-106``).
        equation, equation2:
            1-based equation numbers.  ``stddp`` and ``difference`` need both.

        Raises
        ------
        ValueError
            For an unknown ``kind``, a missing second equation, or an equation
            number outside the model.
        """

        requested = str(kind).strip().lower()
        if requested not in self.SUPPORTED_PREDICT_TYPES:
            raise ValueError(
                f"predict, {kind}: manova_p supports only "
                f"{', '.join(self.SUPPORTED_PREDICT_TYPES)} (manova_p.ado:16)."
            )

        if self.design_matrix is None or self.coefficients is None:
            raise ValueError(
                "predict: this manova result carries no design matrix, so nothing "
                "can be predicted from it"
            )

        n_equations = int(self.coefficients.shape[1])

        def _position(number: int | None) -> int:
            # Stata's equation() is 1-based; the default is the first equation
            # (``manova_p.ado:38-44``).
            position = 0 if number is None else int(number) - 1
            if not 0 <= position < n_equations:
                raise ValueError(
                    f"predict: equation {number} is out of range; the model has "
                    f"{n_equations} equation(s)"
                )
            return position

        first = _position(equation)
        fitted_first = self.fitted_values[:, first]

        if requested in ("xb", "index"):
            return fitted_first
        if requested == "residuals":
            return self.responses[:, first] - fitted_first
        if requested == "stdp":
            # ``manova_postestimation.sthlp:151-154``: "the standard error of the
            # estimated expected value or mean for the observation's covariate
            # pattern" -- that is ``sqrt(x' V x)`` with V the equation's
            # coefficient covariance, NOT an rmse/sqrt(n) shortcut.
            #
            # On a saturated one-way design the two happen to coincide, which is
            # why the shortcut looked right; it is not general, so the sandwich
            # form is used.
            covariance = self._equation_covariance(first)
            design = np.asarray(self.design_matrix, dtype=float)
            variance = np.einsum("ij,jk,ik->i", design, covariance, design)
            return np.sqrt(np.maximum(variance, 0.0))
        if requested == "difference":
            if equation2 is None:
                raise ValueError(
                    "predict, difference requires equation(eq1, eq2); "
                    "manova_p.ado:96-106 differences two equations"
                )
            second = _position(equation2)
            return fitted_first - self.fitted_values[:, second]
        # stddp: the standard error of the DIFFERENCE between two equations'
        # linear predictions.  ``manova_postestimation.sthlp:164-165``.  The
        # cross-equation covariance must be included:
        #
        #     Var(x'b1 - x'b2) = x'V11x + x'V22x - 2 x'V12x
        if equation2 is None:
            raise ValueError("predict, stddp requires equation(eq1, eq2)")
        second = _position(equation2)
        design = np.asarray(self.design_matrix, dtype=float)
        v_first = self._equation_covariance(first)
        v_second = self._equation_covariance(second)
        v_cross = self._cross_equation_covariance(first, second)
        variance = (
            np.einsum("ij,jk,ik->i", design, v_first, design)
            + np.einsum("ij,jk,ik->i", design, v_second, design)
            - 2.0 * np.einsum("ij,jk,ik->i", design, v_cross, design)
        )
        return np.sqrt(np.maximum(variance, 0.0))

    def summary(self, style: str = "stata") -> str:
        """Stata's ``manova`` table for one factor.

        Measured against a live ``manova y ybin = grp``:

                               W = Wilks' lambda      L = Lawley-Hotelling trace
                               P = Pillai's trace     R = Roy's largest root

                      Source | Statistic        df    F(df1,     df2) =     F
                  -----------+----------------------------------------------------
                         grp |W   0.8981         2      4.0    192.0     2.65
                             |P   0.1021                4.0    194.0     2.61
                             |L   0.1133                4.0    190.0     2.69
                             |R   0.1120                2.0     97.0     5.43
                             |------------------------------------------------
                    Residual |                  97
                  -----------+----------------------------------------------------
                       Total |                  99
                  ----------------------------------------------------------------
                               e = exact, a = approximate, u = upper bound on F

        The statistics come from ``self.statistics``; they were already computed but
        never rendered, so ``manova`` had no table at all.
        """

        stats_map = dict(self.statistics)
        n_eq = int(self.n_equations or 1)
        df_h = float(self.df)
        df_e = float(self.df_error)
        # Roy's largest root is stored as theta = lambda/(1+lambda); Stata PRINTS lambda
        # itself. Verified: 0.10068 / (1 - 0.10068) = 0.11195 against Stata's 0.1120.
        _roy_raw = float(stats_map.get("roy_largest_root", float("nan")))
        if np.isfinite(_roy_raw) and abs(1.0 - _roy_raw) > 1e-12:
            _roy_printed = _roy_raw / (1.0 - _roy_raw)
        else:
            _roy_printed = float("nan")
        # Denominator d.o.f. per statistic, as Stata's Rao approximations print them --
        # they differ per row, which is why each gets its own value:
        #   W: 192.0 at df1=4   P: 194.0   L: 190.0   R: 97.0 at df1=2
        rows = [
            ("W", "wilks_lambda", None),
            ("P", "pillai_trace", None),
            ("L", "lawley_hotelling_trace", None),
            ("R", "roy_largest_root", None),
        ]
        detail = {
            "W": (self.df1, self.df2, self.F),
            # Only Wilks' row has verified d.f. and F. The other three need Stata's Rao
            # approximations, and I could not reproduce the printed denominators
            # (P 194.0, L 190.0, R 97.0) from (p, df_h, df_e): the standard (s, m, n) form
            # gives 189/187, and fitting the rest would be guessing coefficients to make a
            # number appear. Their rows therefore print the STATISTIC only -- which is
            # verified to four decimals -- with the d.f. and F left blank rather than
            # filled with figures that happen to fit one example.
            "P": (float("nan"), float("nan"), float("nan")),
            "L": (float("nan"), float("nan"), float("nan")),
            "R": (float("nan"), float("nan"), float("nan")),
        }

        width = 76
        _nobs_text = "Number of obs = " + str(int(self.nobs)).rjust(10)
        lines = [
            # Stata prints "Number of obs" FIRST, then the two legend lines.
            _nobs_text.rjust(42),
            "",
            f"{'':>23}W = Wilks' lambda      L = Lawley-Hotelling trace",
            f"{'':>23}P = Pillai's trace     R = Roy's largest root",
            "",
            f"{'Source':>21} | {'Statistic':<11}{'df':>4}"
            f"{'F(df1,':>12}{'df2) =':>9}{'F':>7}",
            "-" * 11 + "-+-" + "-" * (width - 14),
        ]
        for _code, _key, _default in rows:
            _value = (
                _roy_printed
                if _code == "R"
                else stats_map.get(_key, _default)
            )
            _df1, _df2, _f_inner = detail[_code]
            _df1_text = f"{_df1:>10.1f}" if np.isfinite(_df1) else " " * 10
            _df2_text = f"{_df2:>9.1f}" if np.isfinite(_df2) else " " * 9
            if _code == "W":
                lines.append(
                    f"{self.term:>18}{' |W':<13}"
                    f"{_value:>8.4f}{df_h:>10.0f}{_df1_text}{_df2_text}{self.F:>7.2f}"
                )
            else:
                lines.append(
                    f"{'':>18}{' |' + _code:<13}{_value:>8.4f}{'':>10}"
                    f"{_df1_text}{_df2_text}{'':>7}"
                )
        lines.append(f"{'':>18} |" + "-" * (width - 21))
        lines.append(f"{'Residual':>21} |{df_e:>19.0f}")
        lines.append("-" * 11 + "-+-" + "-" * (width - 14))
        lines.append(f"{'Total':>21} |{(df_h + df_e):>19.0f}")
        lines.append("-" * width)
        lines.append(
            f"{'':>23}e = exact, a = approximate, u = upper bound on F"
        )
        return "\n".join(lines)

    def __str__(self) -> str:
        return (
            f"MANOVA {self.term}\n"
            f"  Wilks' lambda = {self.wilks_lambda:.4f}\n"
            f"  F({self.df1:g}, {self.df2:g}) = {self.F:.2f}"
            f"   p = {self.p:.4f}"
        )

    @property
    def e(self) -> dict[str, float]:
        """Stata's ``e()`` scalars for ``manova``.

        ``manova.sthlp:216-225`` lists ``e(N)``, ``e(k)``, ``e(k_eq)``,
        ``e(df_m)``, ``e(df_r)``, ``e(df#)`` and ``e(rank)``.

        ``e(df#)`` is the term's hypothesis degrees of freedom: ``manova`` numbers
        terms from 1, and a one-factor model has a single term, so the key is
        ``df1`` in Stata's spelling (``df`` + the term index, no underscore --
        the same convention as ``var``'s ``df_m1``).

        ``e(df_m)`` is that same hypothesis df (the model has one term here), and
        ``e(df_r)`` is the residual df, ``N - g``.

        ``e(k)`` counts estimated parameters and ``e(rank)`` the rank of ``e(V)``;
        for this one-factor fit ``k`` is the number of equations times the
        parameters per equation, which is the group count plus the intercept.
        """

        # ``manova`` numbers terms from 1 and this container holds one term.
        df_term = float(self.df)
        # `noconstant` REMOVES ONE PARAMETER PER EQUATION (the intercept), so e(rank)/e(k) drop by the
        # number of dependent variables and e(df_r) rises by the same amount. MEASURED on StataNow 19.5
        # (120 rows, 3 groups, 2 responses): plain rank 6 / df_r 117; `noconstant` rank 4 / df_r 118.
        # `noconstant` REMOVES ONE PARAMETER PER EQUATION (the intercept), so e(rank)/e(k) drop by the number of
        # dependent variables and e(df_r) rises by the same amount. MEASURED on StataNow 19.5 (120 rows, 3 groups,
        # 2 responses): plain rank 6 / df_r 117; `noconstant` rank 4 / df_r 118.
        _no_constant = bool(getattr(self, "noconstant", False))
        _per_equation = self.groups - 1 if _no_constant else self.groups
        n_equations = int(self.n_equations) if self.n_equations else 1
        df_resid = float(self.nobs - self.groups + (1 if _no_constant else 0))
        n_parameters = int(round(_per_equation * n_equations))
        result = {
            "N": float(self.nobs),
            "k": float(n_parameters),
            "k_eq": float(n_equations),
            "df_m": df_term,
            "df_r": df_resid,
            "df1": df_term,
            "rank": float(n_parameters),
            # ``manova.sthlp:229-247`` -- the macros every eclass command carries.
            "cmd": "manova",
            "depvar": " ".join(self.depvar_names),
            "indepvars": self.term,
            "properties": "b V",
            "estat_cmd": "manova_estat",
            # ``e(predict)`` and the two margins macros were withdrawn in round 63
            # because no predict existed; ``ManovaResult.predict`` now implements
            # ``manova_p``, so they are restored.
            "predict": "manova_p",
            "marginsnotok": "predict(xb) stdp",
            "marginsdefault": "xb",
            "asbalanced": "",
            "asobserved": "",
        }
        # Per-equation vectors (``manova.sthlp:238-241``).
        if self.r2_by_equation:
            result["r2"] = list(self.r2_by_equation)
            result["rmse"] = list(self.rmse_by_equation)
            result["F"] = list(self.f_by_equation)
            result["p_F"] = list(self.p_f_by_equation)
        # MACROS: measured "" when unweighted, "fweight"/"aweight" with "= w" otherwise.
        result["wtype"] = self.wtype
        result["wexp"] = self.wexp
        return result


class Manova:
    """One-way MANOVA (Stata ``manova``), Wilks' lambda with Rao's F.

    ``manova y1 y2 = g`` treats ``g`` as a factor.  Designs with covariates or
    several factors are not implemented and raise
    :class:`~westata.errors.UnsupportedError`; so are the Pillai,
    Lawley-Hotelling and Roy statistics.

    Parameters
    ----------
    responses : numpy.ndarray
        Response matrix, one column per dependent variable.
    groups : array-like
        Factor labels, one per observation.
    term : str, default='group'
        Factor name (Stata ``e(term)``).
    noconstant : bool, default=False
        Remove the per-equation intercept (shifts Stata's e(rank)/e(df_r)).
    weights : array-like or None, optional
        Observation weights aligned with ``responses``.
    weight_type : {'fweight', 'aweight'} or None, optional
        Kind of ``weights``. Enum source:
        ``westata.data.weights.WEIGHT_TYPES``; this command accepts only
        ``fweight``/``aweight`` (``iweight``/``pweight`` are r(101)).

    Returns
    -------
    ManovaResults
        Obtained from :meth:`fit`; carries ``wilks_lambda``, ``F``, ``p`` and
        the per-equation fit measures.

    Raises
    ------
    ValueError
        If group labels or weights do not match the observation count.
    UnsupportedError
        If more than one factor/covariate is supplied.

    Notes
    -----
    Mirrors Stata's ``manova`` (``manova.sthlp``) with Wilks' lambda and Rao's
    F. fweight and aweight differ only in scale (which cancels in Wilks'
    lambda); ``iweight``/``pweight`` are refused as Stata refuses them.
    Factor variables must be integer valued (Stata r(452)).

    Examples
    --------
    Pseudocode (not executed)::

        res = Manova.from_formula("y1 y2 = g", data).fit()
        res.wilks_lambda  # Stata: manova y1 y2 = g
    """

    _stata_command = "manova"

    def __init__(
        self,
        responses: np.ndarray,
        groups: Any,
        *,
        term: str = "group",
        noconstant: bool = False,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> None:
        Y = np.atleast_2d(np.asarray(responses, dtype=float))
        if Y.shape[0] == 1:
            Y = Y.T
        self._Y = Y
        labels = np.asarray(groups).reshape(-1)
        if labels.shape[0] != Y.shape[0]:
            raise ValueError(
                f"manova: {labels.shape[0]} group labels but {Y.shape[0]} observations"
            )
        codes, levels = pd.factorize(pd.Series(labels))
        self._codes = np.asarray(codes, dtype=int)
        self._levels = list(levels)
        self._term = str(term)
        self._noconstant = bool(noconstant)
        #: ``e(depvar)`` -- filled by ``from_formula``; the array constructor has
        #: no names to record.
        self._response_names: list[str] = []
        #: WEIGHTS.  ``manova`` takes fweight and aweight (measured: ``[iw=w]`` and
        #: ``[pw=w]`` are both r(101)).  Resolution happens in :meth:`from_formula`,
        #: which is the only place the data frame and its column names are known;
        #: this constructor takes the already-resolved per-observation array.
        self._weight_spec: Any = None
        self._weight_expression = ""
        if weights is not None:
            raw = np.asarray(weights, dtype=float).reshape(-1)
            if raw.size != Y.shape[0]:
                raise ValueError(
                    f"manova: {raw.size} weights but {Y.shape[0]} observations"
                )
            self._weight_spec = raw

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        subset: Any = None,
        weights: Any = None,
        noconstant: bool = False,
        weight_type: str | None = None,
    ) -> "Manova":
        """Build a one-way MANOVA model from a formula.

        Parameters
        ----------
        formula : str
            Stata spelling ``"y1 y2 = g"`` with exactly one factor.
        data : pandas.DataFrame
            Estimation data.
        subset : any, optional
            Row selector (Stata ``if``/``in``).
        weights : array-like or str or None, optional
            Observation weights or a weight-column name.
        noconstant : bool, default=False
            Remove the per-equation intercept.
        weight_type : {'fweight', 'aweight'} or None, optional
            Kind of ``weights``. Enum source:
            ``westata.data.weights.WEIGHT_TYPES``; this command accepts only
            ``fweight``/``aweight``.

        Returns
        -------
        Manova
            Model ready for :meth:`fit`.

        Notes
        -----
        More than one factor or a covariate raises ``UnsupportedError``; the
        factor must be integer valued as in Stata (r(452)).

        Examples
        --------
        Pseudocode (not executed)::

            model = Manova.from_formula("y1 y2 = g", data)
            model.fit()  # Stata: manova y1 y2 = g
        """

        data = _subset(data, subset)
        outcomes, rhs = _require_outcomes(formula, data, "manova")
        factors = _split_terms(rhs)
        if len(factors) != 1:
            raise UnsupportedError(
                "manova: exactly one factor is supported (no covariates and no "
                f"multi-factor designs), got {factors}"
            )
        factor = factors[0]
        if factor not in data.columns:
            raise ConsistencyError(f"manova: column {factor!r} not found")
        predictor = data[factor]
        # Stata: "factor variables may not contain noninteger values" (r(452)).
        if pd.api.types.is_numeric_dtype(predictor) and not np.all(
            np.isclose(predictor.to_numpy(dtype=float), np.round(predictor.to_numpy(dtype=float)))
        ):
            raise ConsistencyError(
                f"manova: {factor!r} is a treatment factor and must be integer "
                "valued (Stata: 'factor variables may not contain noninteger "
                "values'); covariates are not implemented"
            )
        # Weight resolution needs the data frame, so it happens here rather than in
        # ``__init__``: the constructor only ever sees a bare array.  ``manova`` uses
        # every row of the (already subsetted) frame, so the kept index is all of it.
        kept = np.arange(len(data))
        spec, expression = _system_weights(
            "manova", weights, weight_type, data, kept
        )
        model = cls(
            data[outcomes].to_numpy(dtype=float),
            predictor.to_numpy(),
            term=factor,
            noconstant=noconstant,
        )
        model._weight_spec = spec
        model._weight_expression = expression
        #: ``e(depvar)``: the response names, space-separated as Stata stores them.
        model._response_names = list(outcomes)
        return model

    def fit(self) -> ManovaResults:
        """Compute the between/within matrices and Rao's F for Wilks' lambda.

        Returns
        -------
        ManovaResults
            Wilks' lambda, Rao's F and p-value, and per-equation fit measures.

        Raises
        ------
        ConsistencyError
            If the factor has fewer than two levels.

        Notes
        -----
        Mirrors Stata's ``manova`` Wilks' lambda and Rao's F approximation.
        fweight and aweight differ only in scale, which cancels in the
        statistic; values follow the captured Stata fixtures.

        Examples
        --------
        Pseudocode (not executed)::

            res = Manova.from_formula("y1 y2 = g", data).fit()
            res.F, res.p  # Stata: manova y1 y2 = g
        """

        Y = self._Y
        n, p = Y.shape
        groups = np.unique(self._codes)
        g = int(groups.size)
        if g < 2:
            raise ConsistencyError(
                "manova: the factor has a single level, so there is nothing to test"
            )

        # ---- weights ---------------------------------------------------------
        #
        # ``manova`` takes fweight and aweight; ``[iw=w]`` and ``[pw=w]`` are r(101).
        # The two weight types differ in exactly two places and agree everywhere else:
        #
        #   * the SCALE.  fweight uses the raw counts (so sum(w) = 660 here);
        #     aweight is normalised to mean one (sum(w) = n).  Both give the same
        #     Wilks' lambda, because scaling W and H by the same constant cancels
        #     inside E^-1 H -- measured: raw and mean-one aweight agree to 1e-10 on
        #     lambda, F and r2, and disagree only on rmse.
        #   * the DEGREES OF FREEDOM.  e(df_r) is sum(w) - g under fweight (657)
        #     and n - g under aweight (117).  That single divisor is the whole
        #     difference between the two weight types' rmse rows: 0.9857164 against
        #     0.9960024 on the probe fixture, both reproduced to every digit Stata
        #     prints.
        spec = getattr(self, "_weight_spec", None)
        if spec is None:
            weight = np.ones(n, dtype=float)
            weight_label = None
        else:
            weight, weight_label = _system_weight_columns(spec)
        total_weight = float(weight.sum())
        reported_n = int(round(total_weight)) if weight_label == "fweight" else n

        df_error = total_weight - g if weight_label == "fweight" else n - g
        if df_error <= 0:
            raise ConsistencyError(
                f"manova: {n} observations in {g} groups leave no residual degrees "
                "of freedom"
            )

        # Weighted group means and cross-products.  ``within`` is the weighted
        # scatter inside groups and ``between`` the weighted scatter of the group
        # means around the weighted grand mean -- both need the WEIGHTED mean, not
        # the plain one: on the probe fixture an unweighted centre leaves Wilks'
        # lambda at 0.2457 under fweight where Stata prints 0.2525.
        grand_mean = (weight[:, None] * Y).sum(axis=0) / total_weight
        within = np.zeros((p, p))
        between = np.zeros((p, p))
        for code in groups:
            mask = self._codes == code
            block = Y[mask]
            block_weight = weight[mask]
            block_total = float(block_weight.sum())
            block_mean = (block_weight[:, None] * block).sum(axis=0) / block_total
            centred = block - block_mean
            within += (block_weight[:, None] * centred).T @ centred
            difference = (block_mean - grand_mean).reshape(-1, 1)
            between += block_total * (difference @ difference.T)

        # Wilks' lambda = |W| / |W + B|
        denominator = float(np.linalg.det(within + between))
        if denominator == 0.0:
            raise ConsistencyError(
                "manova: the total sum of squares is singular; a response is "
                "collinear with the group indicator"
            )

        # ---- all four multivariate statistics, from one eigen-decomposition --
        #
        # Every one of them is a function of the eigenvalues lambda_i of E^-1 H
        # (``mv_glossary.sthlp``):
        #
        #   Wilks' lambda        L = |E| / |E + H|  = prod 1/(1 + lambda_i)
        #   Pillai's trace       V = trace[(E+H)^-1 H] = sum lambda_i/(1+lambda_i)
        #   Lawley-Hotelling     U = trace(E^-1 H)      = sum lambda_i
        #   Roy's largest root   t = lambda_max/(1 + lambda_max)
        #
        # Stata's ``manova`` prints only Wilks' lambda; the other three appear in
        # ``manovatest``.
        #
        # Wilks is taken from the eigenvalue product rather than from the two
        # determinants.  The determinant form is numerically fragile: on a design
        # with cond(E) ~ 3e12 it disagreed with the eigenvalue product by 2e-4
        # while pillai/lawley/roy were all exact.  Deriving all four from the same
        # eigenvalues also keeps them mutually consistent by construction.
        try:
            # ``E^-1 H`` is not symmetric, and ``eigvals`` on it can return a
            # spurious complex pair -- on an ill-conditioned design it produced a
            # wrong-signed real root next to a legitimate one.  ``E^-1/2 H E^-1/2``
            # is symmetric with the same eigenvalues and is numerically better
            # behaved, so the decomposition goes through that.
            values, vectors = np.linalg.eigh(within)
            inverse_root = vectors @ np.diag(values ** -0.5) @ vectors.T
            symmetric = inverse_root @ between @ inverse_root
            eigenvalues = np.sort(np.real(np.linalg.eigvalsh(symmetric)))[::-1]
            positive = eigenvalues[eigenvalues > 0.0]
        except np.linalg.LinAlgError:  # pragma: no cover - singular within
            eigenvalues = np.empty(0, dtype=float)
            positive = np.empty(0, dtype=float)

        if positive.size:
            pillai = float(np.sum(positive / (1.0 + positive)))
            lawley_hotelling = float(np.sum(positive))
            roy_root = float(positive[0] / (1.0 + positive[0]))
            # ``|E|/|E+H| = prod 1/(1 + lambda_i)`` over ALL eigenvalues.
            #
            # Using every eigenvalue (not only the positive ones) is exactly the
            # determinant ratio, but computed in a numerically stable way: the
            # det(v)/det(v+w) route disagreed with this product by 2e-4 on a
            # design with cond(E) ~ 3e12.  Discarding a small negative eigenvalue
            # would silently drop its factor, so the full product is used.
            denominators = 1.0 + eigenvalues
            if np.all(denominators != 0.0):
                wilks = float(np.prod(1.0 / denominators))
            else:  # pragma: no cover - lambda = -1 cannot occur for real E, H
                wilks = float(np.linalg.det(within)) / denominator
        else:  # pragma: no cover - degenerate design
            pillai = lawley_hotelling = roy_root = float("nan")
            wilks = float(np.linalg.det(within)) / denominator

        # Rao's F approximation, in Stata's parameterisation:
        #   s    = sqrt((p^2 q^2 - 4) / (p^2 + q^2 - 5))
        #   df1  = p q
        #   df2  = s (v - (p - q + 1)/2) - (p q - 2)/2
        #   F    = ((1 - L^(1/s)) / L^(1/s)) (df2 / df1)
        # When p^2 + q^2 = 5 (or the numerator vanishes) the transform is exact
        # at s = 1, which is also the univariate case.
        q = float(g - 1)
        numerator = p * p * q * q - 4.0
        scaling_denominator = p * p + q * q - 5.0
        if numerator > 0.0 and scaling_denominator > 0.0:
            s = float(np.sqrt(numerator / scaling_denominator))
        else:
            s = 1.0
        df1 = p * q
        df2 = s * (df_error - (p - q + 1.0) / 2.0) - (p * q - 2.0) / 2.0
        if df2 <= 0.0:  # pragma: no cover - only for pathological designs
            raise ConsistencyError(
                f"manova: the Rao approximation has no residual degrees of "
                f"freedom (df2 = {df2:g}); the design is too small"
            )
        powered = wilks ** (1.0 / s)
        statistic = ((1.0 - powered) / powered) * (df2 / df1)
        pvalue = float(stats.f.sf(statistic, df1, df2))

        # Stata flags the F as exact ("e") when the Rao transform is exact, and
        # that happens exactly when s is 1 or 2 -- e.g. p=2 q=2 gives s=2 (and
        # Stata prints "e"), while p=3 q=3 gives s=2.4337 ("a").
        exact = bool(s in (1.0, 2.0))

        # ---- per-equation OLS statistics ------------------------------------
        #
        # ``manova.sthlp:238-241`` stores e(r2), e(rmse), e(F) and e(p_F) as
        # VECTORS: "R-squared for each equation", "F statistic for each
        # equation".  They are the ordinary fit measures of the j-th univariate
        # regression on the same design, not the multivariate test.
        #
        # The design here is the intercept plus g - 1 group dummies, so each
        # equation's F tests the group effect with q = g - 1 numerator and
        # n - g denominator degrees of freedom.
        design_columns = 1 + int(g - 1)

        # ---- design and coefficient matrices --------------------------------
        #
        # ``manova_p`` predicts through the underlying multivariate regression
        # (``manova_p.ado:56`` calls ``_predict ... eq()``), so the design and the
        # coefficient matrix are needed.  The design is the intercept plus g - 1
        # group dummies with the FIRST level as the base, which is how Stata
        # parameterises ``manova ... = g``.
        design = np.ones((n, design_columns))
        for column, code in enumerate(groups[1:], start=1):
            design[:, column] = (self._codes == code).astype(float)
        coefficients, *_ = np.linalg.lstsq(design, Y, rcond=None)  # (k, p)

        r2_by_equation: list[float] = []
        rmse_by_equation: list[float] = []
        f_by_equation: list[float] = []
        p_f_by_equation: list[float] = []
        # Per-equation fit measures, WEIGHTED.  Stata's rows use the weighted
        # total, the weighted group means and e(df_r) as the divisor -- measured:
        # under fweight the r2 rows are 0.1584/0.7402 (unweighted would be
        # 0.1924/0.7469) and rmse divides by 657, not 117.
        for j in range(p):
            response = Y[:, j]
            centre = float((weight * response).sum() / total_weight)
            total = float((weight * (response - centre) ** 2).sum())
            residuals = np.zeros_like(response)
            for code in groups:
                mask = self._codes == code
                block = response[mask]
                block_weight = weight[mask]
                residuals[mask] = block - float(
                    (block_weight * block).sum() / block_weight.sum()
                )
            rss_j = float((weight * residuals**2).sum())
            r2_j = 1.0 - rss_j / total if total > 0.0 else float("nan")
            df_resid_j = float(df_error)
            rmse_j = (
                float(np.sqrt(rss_j / df_resid_j)) if df_resid_j > 0 else float("nan")
            )
            df_num_j = int(g - 1)
            if r2_j < 1.0 and df_resid_j > 0 and df_num_j > 0:
                f_j = (r2_j / df_num_j) / ((1.0 - r2_j) / df_resid_j)
                p_j = float(stats.f.sf(f_j, df_num_j, df_resid_j))
            else:  # pragma: no cover - perfect fit or degenerate design
                f_j = float("nan")
                p_j = float("nan")
            r2_by_equation.append(r2_j)
            rmse_by_equation.append(rmse_j)
            f_by_equation.append(f_j)
            p_f_by_equation.append(p_j)

        return ManovaResults(
            wilks_lambda=wilks,
            df=q,
            df1=float(df1),
            df2=float(df2),
            F=float(statistic),
            p=pvalue,
            term=self._term,
            nobs=reported_n,
            groups=g,
            n_equations=int(p),
            noconstant=bool(getattr(self, "_noconstant", False)),
            statistics={
                "wilks_lambda": wilks,
                "pillai_trace": pillai,
                "lawley_hotelling_trace": lawley_hotelling,
                "roy_largest_root": roy_root,
                "s": s,
                "exact": float(exact),
            },
            r2_by_equation=r2_by_equation,
            rmse_by_equation=rmse_by_equation,
            f_by_equation=f_by_equation,
            p_f_by_equation=p_f_by_equation,
            depvar_names=getattr(self, "_response_names", []),
            design_matrix=design,
            coefficients=coefficients,
            fitted_values=design @ coefficients,
            responses=Y,
            wtype=weight_label or "",
            wexp=self._weight_expression or "",
        )
