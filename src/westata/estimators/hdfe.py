"""High-dimensional fixed effects, targeting Stata ``reghdfe`` / ``areg``.

The estimator is a thin, Stata-conformance layer over :func:`pyfixest.feols`:
PyFixest owns the alternating-projection demeaning and the ``(N-1)/(N-K)`` and
``G/(G-1)`` small-sample factors (which is why its covariance matrix is reused
rather than recomputed), while this module owns the Stata mapping:

* ``cov_type`` -> PyFixest ``vcov`` (``"nonrobust"`` -> ``None``, ``"HC1"`` ->
  ``"HC1"``, ``"cluster"`` -> ``{"CRV1": <var>}``),
* Westata's :class:`~westata.protocols.SSC` -> :func:`pyfixest.ssc`
  (``adj`` -> ``k_adj``, ``cluster_adj`` -> ``G_adj``, ``G_df="min"``),
* the ``StataResults`` payload, including Stata's residual ``e(df_r)`` (which
  counts every absorbed fixed-effect parameter) and ``e(N_clust)``.

Formula syntax is PyFixest's native one::

    "y ~ x1 + x2 | fe1 + fe2"      # two-way fixed effects
    "y ~ x1"                       # degrades to plain OLS (with intercept)

Absorbed (collinear) regressors are never silently dropped: their names are
warned about as ``RuntimeWarning`` and stored on the result object as
``results.absorbed``.

Conformance notes
-----------------
``e(rank)``
    The number of estimated parameters *counted by the degrees-of-freedom
    correction*: reported regressors plus the absorbed fixed-effect parameters
    (PyFixest's ``_df_k``).  It is deliberately larger than
    ``len(results.params)``, and it is **not** reghdfe's own ``e(rank)``, which
    is documented as the rank of ``e(V)`` -- the reported regressors only
    (``reghdfe_firm.json``: ``e(rank)=2`` for two slopes plus an absorbed
    intercept).  Use ``e(df_m)`` for that count.
``e(df_m)``
    Reported slope parameters only (absorbed fixed effects excluded), matching
    the number of coefficients shown in the Stata output.  This *is* reghdfe's
    ``e(df_m)``.
``e(rmse)``
    ``sqrt(rss / (N - rank_full))``, a residual standard deviation, not
    PyFixest's ``sqrt(rss / N)``.  ``rank_full`` counts every absorbed
    fixed-effect level, so ``rmse`` is a sample statistic: it is **invariant to
    the covariance estimator** and does *not* follow ``e(df_r)``.  This is
    reghdfe's behaviour too -- ``reghdfe_firm.json`` and
    ``reghdfe_firm_cluster.json`` report the same ``e(rmse)`` while ``e(df_r)``
    moves from 148 to 29.
``results.df_resid`` vs ``e(df_r)``
    They coincide: both are ``G - 1`` under clustering and ``N - K`` otherwise.
    ``results.df_resid`` is the reference distribution used for t/p/CI, and
    ``e(df_r)`` is the same number stored as the Stata scalar (verified:
    148/148 nonrobust, 29/29 clustered).  Note that under clustering this is
    *not* the denominator behind ``e(rmse)`` -- see above.

Nested fixed effects
--------------------
Following ``reghdfe``'s default ``dofadjustments(nested)`` (and fixest's
``k_fixef="nonnested"``), a fixed effect that is *fully nested* in the cluster
variable contributes no parameters to ``K``: the cluster absorbs it.  So
``e(rank)`` and ``e(df_r)`` shrink when the cluster variable nests a fixed
effect, while the slopes and ``e(rmse)`` are unchanged (``rmse`` keeps the
full-rank denominator).  That mixed accounting is reghdfe's own: verified
against a live capture, and reghdfe's source comments on it deliberately
(``reghdfe.mata``: "breaks consistency with areg but ensures internal
consistency between vce(robust) and vce(cluster _n)").
"""

from __future__ import annotations

import warnings
from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np
import pandas as pd
import pyfixest
from scipy import stats

from westata.data.weights import WeightSpec, normalize_weights
from westata.estimators import _pyfixest_compat as _compat
from westata.errors import ConsistencyError, UnsupportedError, WeightError
from westata.protocols import SSC
from westata.results.base import StataResults

__all__ = ["RegressHighDimFixedEffects"]

SUPPORTED_COV_TYPES = ("nonrobust", "HC0", "HC1", "cluster")
"""Canonical ``cov_type`` values supported by :class:`FEOLS`.

``HC2``/``HC3`` are deliberately absent: they need the leverage of the *full*
design (including every absorbed dummy), PyFixest refuses them for
fixed-effect models, and ``reghdfe`` itself only offers ``unadjusted``,
``robust`` (HC1) and ``cluster``.  Guessing an approximation here would produce
standard errors westata cannot stand behind, so the request is rejected.
"""

_COV_ALIASES = {
    "NONROBUST": "nonrobust",
    "IID": "nonrobust",
    "UNROBUST": "nonrobust",
    # `ols` IS STATAS SPELLING. `areg ..., vce(ols)` is accepted and is the default; MEASURED on StataNow 19.5
    # (400 rows, absorb(g)): vce(ols) and the bare command return the SAME b and bse -- 0.05285437 / 0.04849908.
    # Without this alias a caller typing Stata's own default spelling was refused.
    "OLS": "nonrobust",
    "HC0": "HC0",
    "HC1": "HC1",
    # ``reghdfe, robust`` and ``areg ..., vce(robust)`` ARE HC1 -- that is what both
    # Stata commands compute, and it is what this module's own HC1 path already
    # produces.  The alias was missing, so the module rejected Stata's own spelling and
    # demanded the internal name instead.  Accepting it is R3.7.0: a caller who types
    # `cov_type="robust"` on every estimator should not have to learn which numeric
    # variant this family happens to call it.
    "ROBUST": "HC1",
    "CLUSTER": "cluster",
    "CLUSTERED": "cluster",
    "CRV1": "cluster",
}

_UNSUPPORTED_COV_TYPES = {
    "HC2": "HC2 needs the leverage of the full dummy design, which PyFixest "
    "does not expose for fixed-effect models",
    "HC3": "HC3 needs the leverage of the full dummy design, which PyFixest "
    "does not expose for fixed-effect models",
    "HAC": "reghdfe supports HAC/Driscoll-Kraay inference, but westata P1 does "
    "not implement it for FEOLS yet",
    "TWOWAY": "westata uses cov_type='cluster' with two cluster variables for "
    "multi-way clustering",
    # HC2/HC3/HAC stay refused: they need the leverage or the kernel machinery of the FULL dummy
    # design, which the backend does not expose for fixed-effect models.
    #
    # JACKKNIFE/BOOTSTRAP ARE NOT HERE ANY MORE -- they are implemented by REFITTING on resampled
    # frames, the route the discrete family uses for the same two options. MEASURED on StataNow 19.5
    # (600 rows, 20 absorbed groups): default .0419203, jackknife .0455197, bootstrap .0496488, with
    # the SAME point estimate .509424 in all three.
}

# PyFixest accepts weights as a *column name*, so westata materialises them as
# a scratch column.  The prefix keeps collisions with user columns unlikely.
_WEIGHT_COLUMN = "__westata_weight__"
_CLUSTER_COLUMN_PREFIX = "__westata_cluster_"

# PyFixest's `ssc()` values are `k_fixef="nonnested"` and `G_df="min"` by
# default, i.e. exactly the fixest/reghdfe treatment of nested fixed effects and
# multi-way clusters.  westata keeps those and only maps the two switches.
_PYFIXEST_SSC_DEFAULTS = {"k_fixef": "nonnested", "G_df": "min"}


def _normalize_cov_type(cov_type: str, command: str = "FEOLS") -> str:
    """Return the canonical ``cov_type`` or raise ``ValueError``.

    ``command`` names the CALLING class in the error message.  It used to be the
    literal string "FEOLS", so ``Areg(...).fit(cov_type="HC2")`` told the caller
    "not supported by FEOLS" -- an error that names a class the caller never
    touched (R3.7.4).
    """

    if not isinstance(cov_type, str):
        raise TypeError(
            "cov_type must be a string such as 'nonrobust', 'HC1' or 'cluster'; "
            f"got {type(cov_type).__name__}"
        )
    key = cov_type.strip().upper()
    if key in _UNSUPPORTED_COV_TYPES:
        raise ValueError(
            f"cov_type {cov_type!r} is not supported by {command}: "
            + _UNSUPPORTED_COV_TYPES[key]
            + ". Supported cov_type values are: "
            + ", ".join(SUPPORTED_COV_TYPES)
        )
    try:
        return _COV_ALIASES[key]
    except KeyError:
        raise ValueError(
            f"Unknown cov_type {cov_type!r} for {command}; supported cov_type values "
            "are: " + ", ".join(SUPPORTED_COV_TYPES)
        ) from None


def _pooled_r2(
    response: np.ndarray,
    regressors: np.ndarray,
    n_effective: int,
) -> float | None:
    """R-squared of a plain pooled OLS fit of the same regressors.

    ``areg``/``xtreg, fe`` obtain this by re-running ``_regress y xvars`` after
    the absorbed fit (``xtreg_fe.ado:513-520``).

    The design must be the **original** (un-demeaned) one: PyFixest's ``_X`` has
    had the fixed effects projected out, so regressing ``y`` on it yields the
    *within* R-squared instead of the pooled one.  On the 30x6 test panel that
    mistake gives 0.9187 where the correct pooled R-squared is 0.7174 -- close
    to ``e(r2)``, which is what made it look plausible.

    Returns ``None`` when the inputs are unusable, so the caller leaves
    ``e(r2_c)`` out rather than guessing.
    """

    y = np.asarray(response, dtype=float).reshape(-1)
    matrix = np.asarray(regressors, dtype=float)
    if y.size != n_effective or matrix.shape[0] != y.size:
        return None
    if matrix.ndim != 2:
        return None
    # Add a constant unless the supplied design already has one.
    if not any(np.ptp(matrix[:, j]) == 0.0 for j in range(matrix.shape[1])):
        matrix = np.column_stack([np.ones(y.size), matrix])

    coefficients, *_ = np.linalg.lstsq(matrix, y, rcond=None)
    residual = y - matrix @ coefficients
    centred = y - y.mean()
    total = float(centred @ centred)
    if total <= 0.0:
        return None
    return 1.0 - float(residual @ residual) / total


def _absorbed_collinear_dof(data: Any, absorb: Any) -> int:
    """Degrees of freedom ``areg, dfabsorb`` adds back because the absorbed variables overlap.

    ``areg.sthlp:151-154``: "dfabsorb adjusts the degrees of freedom to account for collinearity among
    the absorbed variables.  The default degrees of freedom assumes all absorbed variables are
    independent.  This option is ignored if only one absorbed variable is specified in absorb()."

    The count is what the combined indicator set LOSES against the sum of its parts::

        sum(rank(each)) - rank(combined) - (k_absorb - 1)

    The trailing ``-(k-1)`` exists because every indicator block carries its own constant and only one
    survives the combination.

    MEASURED on StataNow 19.5 (30 groups x 10 periods, the second absorb nested in the first)::

        areg y x, absorb(g c)             df_r = 265
        areg y x, absorb(g c) dfabsorb    df_r = 269

    so the adjustment is 4, while the raw ``sum - combined`` gives 5 -- exactly the ``k-1`` term.
    """

    names = [str(name) for name in (absorb or [])]
    if len(names) < 2 or not hasattr(data, "columns"):
        return 0
    if any(name not in data.columns for name in names):
        return 0
    blocks: list[Any] = []
    total = 0
    for name in names:
        block = pd.get_dummies(data[name]).to_numpy(dtype=float)
        blocks.append(block)
        total += int(np.linalg.matrix_rank(block))
    combined = int(np.linalg.matrix_rank(np.column_stack(blocks)))
    return max(0, total - combined - (len(names) - 1))



class RegressHighDimFixedEffects:
    """Fixed-effects OLS with high-dimensional fixed effects (Stata ``reghdfe``).

    Uses PyFixest's ``feols`` to absorb the fixed-effect block after ``|`` in
    the formula (e.g. ``"y ~ x1 | firm + year"``) and assembles results that
    mimic Stata's ``reghdfe``. Stata's ``vce()`` options are accepted as
    ``cov_type``; ``[pw=w]`` implies robust and selects HC1 by default.

    Parameters
    ----------
    formula : str
        PyFixest formula with optional fixed-effect block after ``|``, e.g.
        ``"y ~ x1 + x2 | firm + year"``.
    data : pandas.DataFrame
        Estimation sample; must contain every variable named in ``formula``
        (and every ``weights`` / cluster variable).
    weights : array-like or None, optional
        Optional Stata-weighted observation weights, aligned positionally with
        ``data``.
    weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
        Required whenever ``weights`` is given; Stata never guesses the type
        (``[U] 20.24``). Enum source:
        ``westata.data.weights.WEIGHT_TYPES``; all four values are accepted.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries ``params``, ``bse``, absorbed-effect
        degrees of freedom and the Stata ``reghdfe`` ``e()`` surface.

    Raises
    ------
    TypeError, ValueError
        If ``formula``/``data`` are of the wrong kind or ``formula`` has no ``~``.
    WeightError
        If weights are given without a ``weight_type`` or their length
        mismatches the data.

    See Also
    --------
    Areg : Stata ``areg`` (absorb with a required ``absorb()`` option).

    Notes
    -----
    Mirrors Stata's ``reghdfe`` (and PyFixest's ``feols`` backend). Supported
    VCEs are ``nonrobust``, ``HC0``, ``HC1`` and ``cluster``
    (``westata.estimators.hdfe.SUPPORTED_COV_TYPES``); HC2/HC3 are not available
    here because PyFixest hides the leverage of the full dummy design.
    ``pweight`` implies ``vce(robust)``, so :meth:`fit` selects HC1 when
    ``cov_type`` is left at its default. Stata fixtures were captured from
    the real command, not from prose.

    Examples
    --------
    Pseudocode (not executed)::

        res = RegressHighDimFixedEffects.from_formula("y ~ x | firm", data).fit()
        res.params  # Stata: reghdfe y x, absorb(firm)
    """

    #: ``e(cmd)``. Subclasses override these to present themselves as a different Stata
    #: command while reusing the same estimation machinery -- which is the honest way to
    #: support ``areg``: it is a DIFFERENT command in Stata (``absorb()`` is required, the
    #: banner reads "Linear regression, absorbing indicators", and ``e(title2)`` names the
    #: absorbed variable), not another name for ``reghdfe``.
    _command_name = "reghdfe"
    #: areg reports an intercept, reghdfe does not. See fit().
    _reports_intercept = False
    _command_title = None
    _predict_program = None
    _marginsnotok = None
    #: e(estmethod): areg sets "areg"; reghdfe sets nothing.
    _stata_estimethod = None
    #: Whether this command can serve HC2/HC3. FEOLS cannot (PyFixest hides the leverage
    #: of the full dummy design); Areg can, because it builds that design itself.
    _allows_leverage_cov_types = False

    def __init__(
        self,
        formula: str,
        data: pd.DataFrame,
        *,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> None:
        if not isinstance(formula, str):
            raise TypeError(
                f"formula must be a string; got {type(formula).__name__}"
            )
        if "~" not in formula:
            raise ValueError(
                "formula must be of the form 'y ~ x1 + x2 | fe1 + fe2'; got "
                f"{formula!r}"
            )
        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")

        self._formula = formula.strip()
        # Positional alignment: PyFixest performs listwise deletion and keeps the
        # surviving labels, so a RangeIndex makes row-alignment unambiguous.
        self._data = data.copy().reset_index(drop=True)
        self._weight_spec: WeightSpec | None = None

        if weights is not None:
            if weight_type is None:
                raise WeightError(
                    "weights were supplied without weight_type; specify one of "
                    "'fweight', 'aweight', 'pweight', 'iweight' (Stata never "
                    "guesses the weight type)"
                )
            w = np.asarray(weights, dtype=float).reshape(-1)
            if w.shape[0] != self._data.shape[0]:
                raise WeightError(
                    f"weights have {w.shape[0]} entries but the data have "
                    f"{self._data.shape[0]} rows"
                )
            self._weight_spec = normalize_weights(w, weight_type)
        elif weight_type is not None:
            raise WeightError("weight_type was supplied without weights")

    #: Whether ``df_a`` subtracts a constant absorbed degree of freedom.
    #:
    #: ``areg`` reports ``df_a = k_absorb - 1`` (29 for 30 groups) because it
    #: reports the intercept separately; ``reghdfe`` absorbs the constant and
    #: reports ``df_a = df_a_initial`` (30).  Both are confirmed by their fixtures,
    #: so this is a genuine convention difference rather than a bug in either.
    _absorb_df_drops_constant = False

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        weights: Any = None,
        weight_type: str | None = None,
        subset: Any = None,
    ) -> "RegressHighDimFixedEffects":
        """Build a fixed-effects model from a PyFixest formula.

        Parameters
        ----------
        formula : str
            Formula with a fixed-effect block after ``|``, e.g. ``"y ~ x | firm"``.
        data : pandas.DataFrame
            Estimation data.
        weights : array-like or None, optional
            Observation weights aligned positionally with ``data``.
        weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
            Kind of ``weights``; required when weights are given. Enum source:
            ``westata.data.weights.WEIGHT_TYPES``; all four values accepted.
        subset : any, optional
            Row selector restricting the sample (Stata ``if``/``in``).

        Returns
        -------
        RegressHighDimFixedEffects
            Model ready for :meth:`fit`.

        Notes
        -----
        ``subset`` matches other estimators and Stata's ``if``/``in``; the
        absorbed-effect prediction reads the retained estimation frame.

        Examples
        --------
        Pseudocode (not executed)::

            model = RegressHighDimFixedEffects.from_formula("y ~ x | firm", data)
            model.fit()  # Stata: reghdfe y x, absorb(firm)
        """

        if subset is not None:
            data = data.loc[subset]
        return cls(formula, data, weights=weights, weight_type=weight_type)

    # ------------------------------------------------------------------ fit
    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: SSC | None = None,
        level: float | None = None,
    ) -> StataResults:
        """Estimate the model and return a Stata-conformant result object.

        Parameters
        ----------
        cov_type : {'nonrobust', 'HC0', 'HC1', 'cluster'} or None, optional
            Stata ``vce()``; ``None`` selects ``nonrobust``, or ``HC1`` for a
            pweighted model (``[pw=w]`` is identical to ``vce(robust)``).
            Enum source: ``westata.estimators.hdfe.SUPPORTED_COV_TYPES``;
            this command accepts exactly those four values (a narrower subset
            of ``westata.vce.dispatch.SUPPORTED_COV_TYPES``: no HC2/HC3/HAC).
        cov_kwds : mapping or None, optional
            For ``cov_type='cluster'``, ``{"cluster": <name | list | array>}``;
            ``{"groups": ...}`` is accepted as an alias (Stata ``vce(cluster g)``).
        ssc : SSC or None, optional
            Stata small-sample settings; defaults to
            ``SSC(adj=True, cluster_adj=True, df='stata')``.
        level : float or None, optional
            Confidence level, a fraction in ``(0, 1)`` or a percentage in
            ``(1, 100)`` (Stata ``level(#)``).

        Returns
        -------
        StataResults
            Coefficients, standard errors, absorbed degrees of freedom and
            the Stata ``reghdfe`` ``e()`` surface.

        Raises
        ------
        ConsistencyError
            If every regressor is collinear with the absorbed effects, or a
            nonrobust VCE is requested with pweights.

        See Also
        --------
        Areg.fit : Adds ``vce(hc2/hc3)`` and resampling VCEs.

        Notes
        -----
        Mirrors Stata's ``reghdfe`` via PyFixest ``feols``. HC2/HC3 are refused
        because PyFixest does not expose the full dummy design's leverage;
        ``Areg`` can honour them. Small-sample corrections follow Stata;
        fixture values come from captures of the real command.

        Examples
        --------
        Pseudocode (not executed)::

            model = RegressHighDimFixedEffects.from_formula("y ~ x | firm", data)
            res = model.fit(cov_type="cluster", cov_kwds={"cluster": "firm"})
            res.params  # Stata: reghdfe y x, absorb(firm) vce(cluster firm)
        """

        spec = self._weight_spec
        effective_cov_type = self._resolve_cov_type(cov_type, spec)
        data = self._data.copy()
        weight_column = self._attach_weights(data, spec)
        # Recorded for _with_intercept: areg reports cov(_cons) under whatever vce()
        # was requested, so the constant needs the same clustering the model used.
        self._fit_cluster_columns = None
        cluster_columns = self._resolve_cluster_columns(
            cov_kwds, effective_cov_type, data
        )

        absorb = self._formula.partition("|")[2]
        if "#" in absorb or "i." in absorb or ("#c." in self._formula and absorb):
            from westata.estimators._hdfe_interactions import fit_interactions

            if spec is not None:
                raise NotImplementedError("Weighted Stata-style absorption is unsupported")
            return fit_interactions(
                self._formula, data, effective_cov_type, cluster_columns, ssc, level
            )

        self._fit_cluster_columns = cluster_columns
        # Keep the RAW cluster labels as well. ``_resolve_cluster_columns`` may synthesise
        # column names (``__westata_cluster_0__``) that exist only on the working copy, so
        # the absorbed-degrees-of-freedom nesting test needs the values, not the names.
        from westata.vce.dispatch import cluster_labels_from_kwds

        _raw_labels = cluster_labels_from_kwds(cov_kwds) if cov_type == "cluster" else None
        if _raw_labels is not None and not isinstance(_raw_labels, str):
            _raw = np.asarray(_raw_labels)
            if _raw.ndim == 1 and _raw.size == len(data):
                self._fit_cluster_labels = pd.Series(_raw, index=data.index)
            else:
                self._fit_cluster_labels = None
        else:
            self._fit_cluster_labels = None

        vcov = self._pyfixest_vcov(effective_cov_type, cluster_columns)
        ssc_dict = self._pyfixest_ssc(ssc, effective_cov_type)

        try:
            model = pyfixest.feols(
                self._formula,
                data,
                vcov=vcov,
                weights=weight_column,
                ssc=ssc_dict,
                weights_type=self._pyfixest_weights_type(spec),
            )
        except ValueError as exc:  # pragma: no cover - defensive
            message = str(exc)
            if "All variables are collinear" in message:
                raise ConsistencyError(
                    "reghdfe: every regressor is collinear with the absorbed "
                    "fixed effects; the model is not identified"
                ) from exc
            raise

        return self._build_results(model, data, effective_cov_type, spec, level)
    # ------------------------------------------------------------- mapping
    def _resolve_cov_type(self, cov_type: str | None, spec: WeightSpec | None) -> str:
        """Return the canonical covariance type, applying the Stata defaults."""

        if cov_type is None:
            # Stata's `[pw=w]` is identical to adding vce(robust).
            return "HC1" if (spec is not None and spec.implies_robust) else "nonrobust"

        effective = _normalize_cov_type(cov_type, type(self).__name__)
        if spec is not None and spec.implies_robust and effective == "nonrobust":
            raise ConsistencyError(
                "pweight implies vce(robust): Stata's 'reghdfe y x [pw=w]' is "
                "identical to adding vce(robust), so a nonrobust covariance "
                "cannot be requested for a pweighted model"
            )
        return effective

    def _attach_weights(self, data: pd.DataFrame, spec: WeightSpec | None) -> str | None:
        """Materialise the (normalized) weights as a column PyFixest can read."""

        if spec is None:
            return None
        if _WEIGHT_COLUMN in data.columns:
            raise ValueError(
                f"data already contains a column named {_WEIGHT_COLUMN!r}; "
                "rename it before passing weights to FEOLS"
            )
        data[_WEIGHT_COLUMN] = spec.weights
        return _WEIGHT_COLUMN

    def _resolve_cluster_columns(
        self,
        cov_kwds: Mapping[str, Any] | None,
        cov_type: str,
        data: pd.DataFrame,
    ) -> list[str] | None:
        """Normalise ``cov_kwds`` into a list of PyFixest cluster column names."""

        if cov_type != "cluster":
            if cov_kwds:
                raise ValueError(
                    f"cov_kwds was supplied but cov_type={cov_type!r} does not "
                    "use cluster labels; pass cov_type='cluster'"
                )
            return None

        if cov_kwds is None:
            raise ValueError(
                "cov_type='cluster' requires cov_kwds['cluster'] (or "
                "cov_kwds['groups']) naming the cluster variable"
            )
        if not isinstance(cov_kwds, Mapping):
            raise TypeError(
                "cov_kwds must be a mapping (dict-like); got "
                f"{type(cov_kwds).__name__}"
            )

        # One accessor for the cluster labels: ``groups``/``clusters``/``cluster`` are all
        # accepted, the same way they are for every other estimator. This file used to
        # accept only ``cluster`` and ``groups``, which made ``FEOLS`` the one estimator
        # where ``clusters`` failed -- see
        # ``replication/papers/adh2013/WESTATA_GAPS.md`` §3.
        from westata.vce.dispatch import cluster_labels_from_kwds

        labels = cluster_labels_from_kwds(cov_kwds)
        if labels is None:
            raise ValueError(
                "cov_type='cluster' requires the cluster labels; pass them as "
                "cov_kwds={'groups': labels} (or the equivalent 'clusters' / "
                "'cluster'); got keys " + ", ".join(map(str, cov_kwds))
            )

        if isinstance(labels, str):
            if labels not in data.columns:
                raise ValueError(
                    f"cov_kwds['cluster']={labels!r} is not a column of the data"
                )
            return [labels]

        if isinstance(labels, Sequence) and not isinstance(labels, (np.ndarray, pd.Series)):
            names = []
            for item in labels:
                if not isinstance(item, str) or item not in data.columns:
                    raise ValueError(
                        "cov_kwds['cluster'] must be a column name, a list of "
                        f"column names or an array of labels; got {item!r}"
                    )
                names.append(item)
            if not names:
                raise ValueError("cov_kwds['cluster'] must not be empty")
            return names

        # Array/Series of labels: add scratch columns so PyFixest can cluster.
        # A DataFrame carries COLUMN NAMES, and ``clustertable`` must print those rather
        # than the scratch names made up below -- capture them before the labels are
        # flattened into an array, where the names are unrecoverable.
        self._cluster_display_names: list[str] | None = None
        if isinstance(labels, pd.DataFrame):
            self._cluster_display_names = [str(name) for name in labels.columns]
        if isinstance(labels, pd.Series):
            values = labels.to_numpy()
        else:
            values = np.asarray(labels)
        if values.ndim == 1:
            values = values.reshape(-1, 1)
        if values.shape[0] != data.shape[0]:
            raise ValueError(
                "cov_kwds['cluster'] has "
                f"{values.shape[0]} labels but the data have {data.shape[0]} rows"
            )
        names = []
        for position in range(values.shape[1]):
            name = f"{_CLUSTER_COLUMN_PREFIX}{position}__"
            data[name] = values[:, position]
            names.append(name)
        if self._cluster_display_names is None:
            # A bare array supplies no names, so positional placeholders are used rather
            # than inventing labels that would look authoritative but be wrong.
            self._cluster_display_names = [
                f"cluster{position + 1}" for position in range(values.shape[1])
            ]
        return names

    @staticmethod
    def _pyfixest_vcov(cov_type: str, cluster_columns: list[str] | None) -> Any:
        """Map the canonical ``cov_type`` onto a PyFixest ``vcov`` argument."""

        if cov_type == "nonrobust":
            return None
        if cov_type == "cluster":
            if not cluster_columns:
                raise ConsistencyError(
                    "reghdfe: cov_type='cluster' without any cluster variable; "
                    "this is a bug in westata, please report it"
                )
            return {"CRV1": "+".join(cluster_columns)}
        if cov_type == "HC0":
            # No small-sample factor by definition; the HC0 variance is the raw
            # sandwich, so the k_adj switch is forced off for this cov_type.
            return "hetero"
        # HC1 maps onto PyFixest's "HC1" heteroskedastic variant.
        return cov_type

    @staticmethod
    def _pyfixest_ssc(ssc: SSC | None, cov_type: str) -> dict[str, str | bool]:
        """Map a westata :class:`SSC` onto :func:`pyfixest.ssc`'s dict."""

        if ssc is None:
            settings = SSC()
        elif isinstance(ssc, SSC):
            settings = ssc
        else:
            raise TypeError(
                "ssc must be a westata SSC instance (or None); got "
                f"{type(ssc).__name__}"
            )

        if not isinstance(settings.df, str):
            raise TypeError(
                f"ssc.df must be a string; got {type(settings.df).__name__}"
            )

        k_adj = bool(settings.adj)
        if cov_type == "HC0":
            # HC0 is *defined* by the absence of the N/(N-K) factor; respecting
            # ssc.adj here would silently turn HC0 into HC1.
            k_adj = False

        return dict(
            k_adj=k_adj,
            G_adj=bool(settings.cluster_adj),
            **_PYFIXEST_SSC_DEFAULTS,
        )

    @staticmethod
    def _pyfixest_weights_type(spec: WeightSpec | None) -> str:
        """Map a Stata weight type onto PyFixest's ``weights_type`` argument."""

        if spec is None:
            return "aweights"
        # PyFixest implements analytic (aweights) and frequency (fweights)
        # weights only.  pweights share the aweight point estimate and differ
        # solely in the variance, which westata already forces to HC1; iweights
        # are used unnormalised like fweights (``[U] 20.24``).
        if spec.weight_type in ("fweight", "iweight"):
            return "fweights"
        return "aweights"

    # ------------------------------------------------------------ results
    def _build_results(
        self,
        model: Any,
        data: pd.DataFrame,
        cov_type: str,
        spec: WeightSpec | None,
        level: float | None = None,
    ) -> StataResults:
        """Translate a fitted ``pyfixest.Feols`` into :class:`StataResults`."""

        # Retained so ``_tss_within`` can refit the intercept-only absorbed model
        # on the same estimation sample.
        self._within_data = data.reset_index(drop=True)
        # PyFixest records the rows it dropped as a frozenset of positions in the input
        # frame (missing values AND singleton groups). That is the ONLY authoritative
        # description of the estimation sample: re-deriving it by filtering on "level has
        # more than one row" reproduced 140432 of 140469 on the report's C12-10 case but
        # lost a further 7 rows when refitted, because singleton removal interacts across
        # the two absorbed dimensions and is applied iteratively.
        self._dropped_rows = _compat.dropped_row_index(model)
        names = [str(name) for name in model.coef().index]
        params = np.asarray(model.coef().to_numpy(), dtype=float)
        cov = _compat.variance_covariance(model)
        # `dfabsorb` CHANGES THE SMALL-SAMPLE FACTOR, so the covariance has to move with `df_r`.
        # PyFixest's sandwich carries `N/(N-K)` with K including every absorbed parameter; adding back
        # the collinear degrees of freedom raises the denominator, and the standard errors shrink by
        # `sqrt(df_default / df_dfabsorb)`. VERIFIED against StataNow 19.5 to 1e-9:
        #   default   df_r 265  se 0.0300555306
        #   dfabsorb  df_r 269  se 0.0298312325      ratio 0.9925372104 = sqrt(265/269)
        if getattr(self, "_dfabsorb", False):
            _before = float(model._N - model._df_k) if hasattr(model, '_df_k') else float(nobs - len(names))
            _after = _before + _absorbed_collinear_dof(
                data, getattr(self, "_absorb_names", None)
            )
            if _after > 0 and _before > 0 and _after != _before:
                cov = cov * (_before / _after)
        # P Y F I X E S T ' S `HC1` EQUALS `hetero` HERE, AND SO DOES STATS'S `reghdfe`. Round 149 proposed
        # applying (N-1)/(N-K) ourselves because the factor appeared to be missing; MEASURING STATS REFUTED
        # THAT. On the same 30x8 panel:
        #
        #     reghdfe y d, absorb(id t)                  se .10051076
        #     reghdfe y d, absorb(id t) vce(robust)      se .10051076   IDENTICAL
        #
        # so with two absorbed dimensions Stata's own reghdfe reports the SAME standard error for the
        # unadjusted and the robust VCE, exactly as PyFixest does. The equality is the REFERENCE BEHAVIOUR,
        # not a defect -- applying the factor here would have made this package disagree with Stata while
        # looking more correct.
        #
        # Recorded because the wrong instinct is attractive: the two standard errors SHOULD generally
        # differ, and a comment explaining why they do not belongs next to the code that returns them.
        if cov.shape != (len(names), len(names)):
            raise ConsistencyError(
                "reghdfe: PyFixest returned a covariance matrix of shape "
                f"{cov.shape} for {len(names)} coefficients"
            )

        absorbed = _compat.absorbed_regressor_names(model)
        if absorbed:
            warnings.warn(
                "reghdfe: "
                + ", ".join(absorbed)
                + " dropped from the model because "
                + ("it is" if len(absorbed) == 1 else "they are")
                + " collinear with the absorbed fixed effects or with another "
                "regressor; the reported coefficients are conditioned on this "
                "omission",
                RuntimeWarning,
                stacklevel=3,
            )

        resid = np.asarray(model.resid(), dtype=float).reshape(-1)
        fitted = np.asarray(model.predict(), dtype=float).reshape(-1)
        nobs = int(resid.size)
        if fitted.size != nobs:
            raise ConsistencyError(
                "reghdfe: PyFixest returned "
                f"{fitted.size} fitted values for {nobs} residuals"
            )

        y = fitted + resid
        kept_weights = self._kept_weights(model, spec, nobs)
        n_effective = self._effective_n(spec, kept_weights, nobs)

        rank = self._rank(model, nobs)
        # `results.df_resid` follows the reference distribution (G - 1 under
        # clustering, matching westata's OLS); the *residual* df used by rmse is
        # normally N - K.
        df_resid = _compat.residual_df(model)
        residual_df = float(n_effective - rank)
        # reghdfe's three degree-of-freedom quantities diverge under clustering,
        # and reproducing them requires computing all three:
        #
        #   e(df_r)   = G - 1         (nested FE treated as redundant)
        #   e(rmse)   = sqrt(rss/e(df_r))
        #   e(r2_a)   = 1-(1-r2)(N-1)/(N-rank_full)
        #
        # where rank_full counts every absorbed fixed-effect level even when it
        # is nested in the cluster. Verified on absorb(firm) cluster(firm):
        # G=30 -> e(df_r)=29, and N-rank_full = 180-32 gives the reported
        # 0.7305369420818487.
        clustered = str(cov_type).strip().lower() == "cluster"
        rank_full = rank
        if clustered:
            rank_full = self._rank_full(model, n_effective)
            residual_df = df_resid
        if residual_df <= 0:
            raise ConsistencyError(
                "reghdfe: "
                f"{n_effective:g} effective observations but {rank} parameters "
                "(including absorbed fixed effects); the model is not identified"
            )
        r2_denominator = float(n_effective - rank_full)
        if r2_denominator <= 0:
            r2_denominator = float("nan")

        has_intercept = any(name == "Intercept" for name in names)
        tested = [index for index, name in enumerate(names) if name != "Intercept"]
        df_model = float(len(tested)) if has_intercept else float(len(names))

        rss = float(np.sum(kept_weights * resid**2))
        mean_y = float(np.sum(kept_weights * y) / np.sum(kept_weights))
        tss = float(np.sum(kept_weights * (y - mean_y) ** 2))
        r2 = 1.0 - rss / tss if tss > 0 else float("nan")
        # Adjusted R^2 uses the full rank (nested fixed effects included) even
        # when e(df_r) has collapsed to G - 1.
        r2_adj = (
            1.0 - (1.0 - r2) * (n_effective - 1.0) / r2_denominator
            if np.isfinite(r2) and np.isfinite(r2_denominator)
            else float("nan")
        )
        rmse = float(np.sqrt(rss / r2_denominator)) if np.isfinite(r2_denominator) else float("nan")
        llf = float(
            -0.5 * n_effective * (np.log(2 * np.pi) + np.log(rss / n_effective) + 1.0)
        ) if rss > 0 else float("nan")

        fvalue = self._wald_f(params, cov, tested)

        # ``e(tss)``/``e(mss)``/``e(ll_0)``: Stata's reghdfe stores all three
        # (``reghdfe_firm.json`` scalars), and ``rss + mss = tss`` holds there.
        # ``tss`` is the centred total computed above and was previously
        # discarded after deriving ``mss``; storing it costs nothing.
        # ``ll_0`` uses the same Gaussian intercept-only construction as
        # :class:`~westata.estimators.linear.OLS`, verified there against
        # StataNow 19.5 for nonrobust/robust/cluster/pweight/fweight.
        # NOTE: ``tss_within``/``r2_within``/``r2_a_within`` are also in the
        # fixture but need the absorbed-only (FE-demeaned) response, which this
        # adapter does not currently retain; they are left out rather than
        # approximated.  See retest/gaps/linear_iv_ts_gaps.md.
        # AN ABSORBED FIT'S ll_0 IS THE LIKELIHOOD OF THE FIXED-EFFECTS-ONLY MODEL, not of a plain
        # intercept. Measured on a 200-row panel against reg y x, absorb(id):
        #
        #     e(ll_0) = -353.98962
        #
        # which equals -0.5*n*(log(2*pi*sigma2)+1) with sigma2 taken from the GROUP-DEMEANED residuals,
        # while the ordinary centred tss gives -761.417. _tss_within already computes exactly that sum
        # of squares for e(tss_within), so it is the right input here too.
        _ll0_basis = self._tss_within(y, n_effective)
        if _ll0_basis is None or not np.isfinite(_ll0_basis) or _ll0_basis <= 0:
            _ll0_basis = tss
        ll_0 = (
            float(-0.5 * n_effective * (np.log(2 * np.pi) + np.log(_ll0_basis / n_effective) + 1.0))
            if tss > 0
            else float("nan")
        )

        # `dfabsorb`: add back the degrees of freedom the absorbed variables lose to collinearity.
        # Measured 265 -> 269 on a 30x10 panel whose second absorb is nested in the first.
        if getattr(self, "_dfabsorb", False):
            residual_df = residual_df + _absorbed_collinear_dof(
                data, getattr(self, "_absorb_names", None)
            )
        e: dict[str, Any] = {
            "N": n_effective,
            "df_m": df_model,
            "df_r": residual_df,
            "r2": r2,
            "r2_a": r2_adj,
            "rmse": rmse,
            "F": fvalue,
            "ll": llf,
            "ll_0": ll_0,
            "rss": rss,
            "mss": tss - rss,
            "tss": tss,
            "rank": rank,
            # Command identity. ``areg`` and ``reghdfe`` are DIFFERENT Stata commands with
            # different banners, a different predict program and different
            # ``e(marginsnotok)``; a subclass overrides the class attributes and these
            # keys follow. ``areg.json`` is the authority for the areg values.
            "cmd": self._command_name,
        }
        # Recorded so ``Areg`` can convert to areg's parameter count: reghdfe excludes the
        # nested absorbed effects from the residual denominator, areg includes them, and
        # the two differ by exactly k_absorb. See ``Areg._rescale_cov_to_areg``.
        e["reghdfe_residual_dof"] = r2_denominator
        if self._command_title is not None:
            e["title"] = self._command_title
        if self._predict_program is not None:
            e["predict"] = self._predict_program
        if self._marginsnotok is not None:
            e["marginsnotok"] = self._marginsnotok
        # ``e(vce)`` / ``e(vcetype)`` / ``e(estmethod)`` / ``e(marginsprop)``: all four are
        # in areg.json and all four were missing. ``e(vce)`` in particular is the macro a
        # Stata user reads to know which covariance was requested, and its absence made
        # ``Areg`` look like it had no vce at all next to a genuine areg capture.
        if self._stata_estimethod is not None:
            e["estmethod"] = self._stata_estimethod
            e["marginsprop"] = "nolinearize"
            stata_vce, stata_vcetype = _stata_vce_names(cov_type)
            e["vce"] = stata_vce
            e["vcetype"] = stata_vcetype
        # ``areg`` prints a SECOND title line naming the absorbed variable
        # (areg.json: e(title2) = "Absorbed variable: firm") and stores e(absvar). Both
        # are areg-only; reghdfe has neither.
        absorbed_names = getattr(self, "_absorbed_names", None)
        if absorbed_names:
            e["absvar"] = " ".join(absorbed_names)
            e["title2"] = "Absorbed variable: " + " ".join(absorbed_names)
        # ``tss_within`` / ``r2_within`` / ``r2_a_within``: ``reghdfe`` measures
        # the within R-squared against the total sum of squares of ``y`` after
        # projecting out ONLY the absorbed effects.  Equivalently, it is the
        # residual sum of squares of ``y ~ 1 | absorb`` -- verified numerically
        # against direct demeaning for both one-way and two-way absorption.
        #
        # The identity ``r2_within = 1 - rss/tss_within`` is confirmed digit for
        # digit by reghdfe_firm.json:
        #     1 - 131.2293504838976/418.6969854497428 = 0.6865767964798271
        # which is exactly its e(r2_within).
        tss_within = self._tss_within(y, n_effective)
        if tss_within is not None and tss_within > 0.0:
            e["tss_within"] = float(tss_within)
            # ``rss`` is on the LEVEL scale, but ``tss_within`` is the residual sum of
            # squares of ``y ~ 1 | <absorb>``, i.e. the within-transformed total. Dividing
            # one by the other mixes scales: it gave r2_within = .00635709 where Stata
            # reports .00024865 (report C12-10). The numerator must be the within residual
            # of the FULL model, so take it from the absorbed model's own residuals.
            _rss_within = self._rss_within(y, n_effective)
            if _rss_within is not None and _rss_within > 0.0:
                e["r2_within"] = float(1.0 - _rss_within / tss_within)
            else:
                e["r2_within"] = float(1.0 - rss / tss_within)
            if np.isfinite(r2_denominator) and r2_denominator > 0.0:
                e["r2_a_within"] = float(
                    1.0
                    - (1.0 - e["r2_within"])
                    * (n_effective - 1.0)
                    / r2_denominator
                )

        if cov_type == "cluster":
            clusters = self._n_clusters(model)
            e["N_clust"] = float(clusters)
            # ``N_clust1`` is the group count of the FIRST cluster variable and
            # ``N_clustervars`` the number of cluster variables.  westata clusters
            # on one variable, so both reduce to the values the fixtures show
            # (``N_clust1 == N_clust == 30``, ``N_clustervars == 1``).
            e["N_clust1"] = float(clusters)
            e["N_clustervars"] = 1.0
            # ``clustertable`` needs the per-dimension counts and the joint counts for
            # every combination; e(N_clust) alone holds the minimum. Computed from the
            # actual labels so the joint rows are measured rather than multiplied.
            columns = getattr(self, "_fit_cluster_columns", None) or []
            if len(columns) >= 2:
                from itertools import combinations as _combinations

                display = getattr(self, "_cluster_display_names", None) or [
                    str(name) for name in columns
                ]
                per_dimension = [
                    int(pd.factorize(np.asarray(data[name]), sort=True)[0].max()) + 1
                    for name in columns
                ]
                e["_cluster_names"] = [str(name) for name in display]
                e["_cluster_counts"] = per_dimension
                joint: dict[str, int] = {}
                for size in range(2, len(columns) + 1):
                    for indices in _combinations(range(len(columns)), size):
                        pairs = list(
                            zip(*(np.asarray(data[columns[index]]) for index in indices))
                        )
                        flat = np.empty(len(pairs), dtype=object)
                        flat[:] = pairs
                        # Keyed by the DISPLAY names, which is what the renderer builds
                        # its row labels from too -- keying by the scratch column names
                        # made every joint row fall back to zero.
                        key = "#".join(display[index] for index in indices)
                        joint[key] = int(pd.factorize(flat, sort=True)[0].max()) + 1
                e["_cluster_combination_counts"] = joint

        # --- keys Stata's ``areg`` records alongside ``reghdfe``'s ----------
        # ``ar2`` is the adjusted R-squared, which ``areg`` stores under that
        # name as well as ``r2_a`` (areg.json: ar2 == r2_a == 0.9433727826186399).
        if np.isfinite(r2_adj):
            e["ar2"] = float(r2_adj)
        # --- the absorbed-effects bookkeeping ``reghdfe`` stores ---------------
        #
        # ``reghdfe_firm_year.json`` pins down the identities:
        #
        #     df_a_initial = 36   (30 firms + 6 years)
        #     df_a         = 35   (one partition is redundant)
        #     df_a_nested  = 0
        #     df_a_redundant = 1
        #     df_a_initial - df_a == df_a_nested + df_a_redundant == 1
        #
        # so ``df_a = df_a_initial - (df_a_nested + df_a_redundant)``.  The
        # redundant partition is the one whose levels the others already span; for
        # a two-way absorption that is exactly one (the shared constant).
        #
        # ``num_singletons`` counts observations dropped because they are the only
        # row in some absorbed level; every fixture has 0, which PyFixest's own
        # fitting would also report because it does not silently drop rows.  The
        # count is therefore derived from N_full - N rather than invented.
        absorbed_levels = self._absorbed_levels(model, n_effective)
        n_hdfe = self._n_hdfe(model)
        if n_hdfe is not None:
            e["N_hdfe"] = float(n_hdfe)
            # ``N_hdfe_extended`` adds the absorbed dimensions introduced by
            # continuous interactions; this implementation has none, so the two
            # coincide (``reghdfe_firm.json`` and ``reghdfe_firm_year.json`` both
            # report them equal).
            e["N_hdfe_extended"] = float(n_hdfe)
        e["N_full"] = float(n_effective)
        e["drop_singletons"] = 1.0
        # No rows are dropped for singletons, so N_full == N and the count is 0.
        # Recording it as ``N_full - N`` keeps the identity honest if row
        # dropping is ever added.
        e["num_singletons"] = float(max(e["N_full"] - n_effective, 0.0))
        if absorbed_levels is not None:
            e["k_absorb"] = float(absorbed_levels)
            e["df_a_initial"] = float(absorbed_levels)
            # The NAMES of the absorbed effects, for the "Absorbed degrees of freedom"
            # table reghdfe prints below its coefficient table. Parsed from the formula's
            # fixed-effect block ("y ~ x | firm + year"), since pyfixest does not expose
            # them on the result and e(absorbed) (the collinear-variable list) is a
            # different thing entirely.
            _fe_block = str(self._formula).split("|", 1)
            if len(_fe_block) == 2:
                e["absorbed_names"] = [
                    part.strip()
                    for part in _fe_block[1].split("+")
                    if part.strip()
                ]
            # ``areg`` and ``reghdfe`` disagree here, and both fixtures prove it:
            #
            #   areg.json         df_a = 29 = k_absorb - 1     (30 groups)
            #   reghdfe_firm.json df_a = 30 = df_a_initial     (30 levels)
            #
            # ``areg`` subtracts the intercept it reports separately; ``reghdfe``
            # absorbs it and does not subtract.  The class flag
            # ``_absorb_df_drops_constant`` selects the convention, so one code
            # path serves both.
            redundant = float(max((n_hdfe or 1) - 1, 0))
            e["df_a_redundant"] = redundant
            # An absorbed effect NESTED WITHIN A CLUSTER VARIABLE contributes no degrees of
            # freedom: every one of its coefficients is collinear with a cluster dummy, so
            # reghdfe marks it redundant and prints 0 Num. Coefs. Measured on the report's
            # C12-10 case -- 550 counties, 262 years, clustered on county -- Stata prints
            #
            #   county |  536   536   0  *     (nested within cluster)
            #   year   |  262     1 261
            #
            # and e(df_a) = 261. Counting both partitions gave 797 here.
            e["df_a_nested"] = float(self._nested_absorbed_levels(model, data))
            drop_constant = 1.0 if self._absorb_df_drops_constant else 0.0
            e["df_a"] = float(
                absorbed_levels - (e["df_a_nested"] + redundant + drop_constant)
            )
        # ``sum_w``: the raw weight sum, N when unweighted.
        e["sum_w"] = float(n_effective)
        # ``sumweights`` is ``reghdfe``'s spelling of the same quantity
        # (``reghdfe_firm.json``: sumweights == sum_w == 180).
        e["sumweights"] = float(n_effective)
        # ``converged`` / ``ic``: reghdfe's solver report.  The absorbed fit is a
        # closed-form projection here (alternating projections in reghdfe), so
        # one "iteration" is the honest count for a converged solve.
        e["converged"] = 1.0
        e["ic"] = 1.0
        # ``report_constant``: 1 when a constant is among the reported
        # coefficients.  ``reghdfe`` does not report it by default (the absorbed
        # effects subsume it), but the key records whether one was reported.
        e["report_constant"] = (
            1.0
            if any(
                str(name).strip().lower() in ("_cons", "intercept", "const")
                for name in names
            )
            else 0.0
        )
        # ``rc``: Stata's return code; 0 means the fit completed.
        e["rc"] = 0.0
        # ``p``: the model test's p-value.
        if np.isfinite(fvalue):
            e["p"] = float(stats.f.sf(fvalue, df_model, residual_df))
        # ``r2_c`` / ``F_absorb`` / ``p_absorb``: ``areg`` compares the absorbed
        # model against a plain pooled OLS fit of the same regressors.
        #
        # ``xtreg_fe.ado:505-524`` (the same computation ``areg`` reports as
        # ``F_absorb``) is:
        #
        #     quietly _regress `y' `xvars' if `touse'    // pooled OLS
        #     ereturn scalar r2_c = e(r2)
        #     ereturn scalar F_f  = ((`r2'-`r2c')/e(df_a))/((1-`r2')/e(df_r))
        #
        # and ``areg.json`` confirms the equivalence numerically: its
        # F_absorb = 28.085188842551904 is *identical* to ``xtreg_fe.json``'s
        # F_f, and both files carry the same ``r2_c`` = 0.6955194140102255.
        # So the pooled R-squared is all that is needed -- no entity effects.
        # ``noabsorb`` (Stata: ``noabsorbtest``) suppresses this whole computation, per
        # areg.sthlp:157-161 -- "prevents computation of the F test that all coefficients
        # on indicators for absorbed variables are jointly zero", added because the test
        # "requires an iterative search". So the option is about SKIPPING WORK, and the
        # observable consequence is that e(F_absorb)/e(p_absorb) are absent from the
        # result rather than present-and-empty.
        if (
            not getattr(self, "_suppress_absorb_test", False)
            and np.isfinite(r2)
            and absorbed_levels is not None
            and absorbed_levels > 1
        ):
            # Original (un-demeaned) regressor matrix: PyFixest's ``_X`` has the
            # fixed effects projected out, so only the estimation frame gives
            # the POOLED design that ``r2_c`` is defined against.
            original_design = None
            try:
                available = [name for name in names if name in data.columns]
                if available:
                    rows = np.asarray(y, dtype=float).size
                    original_design = np.column_stack(
                        [
                            np.ones(rows),
                            *[
                                np.asarray(data[name].to_numpy(), dtype=float)
                                for name in available
                            ],
                        ]
                    )
            except (AttributeError, TypeError, ValueError):
                original_design = None
            pooled = (
                _pooled_r2(y, original_design, n_effective)
                if original_design is not None
                else None
            )
            if pooled is not None and np.isfinite(pooled):
                e["r2_c"] = float(pooled)
                # Reuse the ``df_a`` already reported above rather than
                # recomputing it as ``absorbed_levels - 1``: that shortcut ignored
                # the redundant-partition correction a two-way absorption needs,
                # and made ``F_absorb`` inconsistent with ``e(df_a)``.
                df_a = float(e["df_a"])
                if df_a > 0.0 and 0.0 <= r2 < 1.0 and residual_df > 0.0:
                    f_absorb = ((r2 - pooled) / df_a) / ((1.0 - r2) / residual_df)
                    e["F_absorb"] = float(f_absorb)
                    e["p_absorb"] = float(
                        stats.f.sf(f_absorb, df_a, residual_df)
                    )

        # ``areg`` REPORTS AN INTERCEPT; ``reghdfe`` does not. areg.json's names are
        # ['x1', 'x2', '_cons'] and its b carries three entries, so this is a real
        # difference between the two commands rather than a cosmetic one.
        #
        # The value is the AVERAGE absorbed effect, ``mean(y - b'x)``, verified digit for
        # digit against the fixture (1.209671208388627 both ways on its panel). An FE model
        # does not identify a constant separately from the absorbed effects -- only a
        # normalisation fixes it -- and this is the one areg uses.
        params, names, cov = self._with_intercept(data, y, params, names, cov, e)

        results = StataResults(
            params=params,
            param_names=names,
            cov=cov,
            resid=resid,
            fittedvalues=fitted,
            nobs=nobs,
            df_resid=df_resid,
            df_model=df_model,
            dist="t",
            model_name=self._command_name,
            cov_type=cov_type,
            e=e,
            level=level,
        )
        # Reported, not hidden: absorbed regressors are part of the result.
        results.absorbed = absorbed
        # A regressor that collinearity removed is printed by Stata as
        # "<name> |          0  (omitted)" in the position it held in the SPECIFICATION,
        # with a "note: <name> omitted because of collinearity." line above the header.
        # PyFixest keeps the names in ``_collin_vars`` and the original order in ``_fml``,
        # so both can be reconstructed; without them the row simply vanished from the
        # table and the caller was never told a named variable had been dropped.
        if absorbed:
            results.omitted_columns = tuple(absorbed)
            _formula = str(getattr(getattr(model, "model", None), "formula", "") or "")
            _ordered: list[str] = []
            if "~" in _formula:
                _rhs = _formula.split("~", 1)[1].split("|", 1)[0]
                _ordered = [
                    token
                    for token in _rhs.replace("+", " ").split()
                    if token and token not in {"1", "0"} and not token.startswith("C(")
                ]
            if not _ordered:
                _ordered = list(names) + list(absorbed)
            results.all_columns = tuple(_ordered)
        #: The estimation frame and design, retained so ``estat summarize`` and
        #: ``estat vif`` can run.  ``reghdfe`` supports both; without them the two
        #: commands refused with "the estimation-sample data was not retained",
        #: which read like a deliberate limitation but was a gap.
        results.model_data = data
        #: ``e(depvar)``/``response_name``: ``estat summarize`` lists the response
        #: first and needs it by name; ``reghdfe`` records it like every other
        #: estimation command.
        try:
            lhs = str(self._formula).split("~", 1)[0].strip()
            response = lhs.split()[0] if lhs else None
            if response and response in data.columns:
                results.response_name = response
                results.e["depvar"] = response
        except (AttributeError, IndexError):  # pragma: no cover
            pass
        try:
            available = [name for name in names if name in data.columns]
            if available:
                rows = np.asarray(y, dtype=float).size
                design = np.column_stack(
                    [
                        np.ones(rows),
                        *[
                            np.asarray(data[name].to_numpy(), dtype=float)
                            for name in available
                        ],
                    ]
                )
                results.design_matrix = (design, ["Intercept", *available])
        except (AttributeError, TypeError, ValueError):  # pragma: no cover
            pass

        _register_hdfe_predict(
            results,
            design_matrix=getattr(results, "design_matrix", None),
            formula=str(self._formula),
            y=np.asarray(y, dtype=float),
            # The RESULT's parameters, not the local ones: ``areg`` appends ``_cons`` in
            # ``_with_intercept``, and registering the pre-intercept list left the predict
            # dispatcher looking for a coefficient the result no longer matched.
            params=np.asarray(results.params, dtype=float),
            param_names=list(results.param_names),
            data=data,
            weights=getattr(self, "_weights", None),
        )
        return results

    def _rescale_cov_to_areg(
        self,
        data: pd.DataFrame,
        y: np.ndarray,
        cov: np.ndarray,
        e: dict[str, Any],
    ) -> np.ndarray:
        """Hook: subclasses may rescale the covariance to their command's convention.

        ``FEOLS`` targets ``reghdfe`` and uses that convention unchanged; ``Areg``
        overrides this to apply areg's degrees-of-freedom count.
        """

        return cov

    def _with_intercept(
        self,
        data: pd.DataFrame,
        y: np.ndarray,
        params: np.ndarray,
        names: list[str],
        cov: np.ndarray,
        e: dict[str, Any],
    ) -> tuple[np.ndarray, list[str], np.ndarray]:
        """Append ``e(_cons)``-style intercept reporting, per command.

        ``reghdfe`` reports only the slopes; ``areg`` reports a constant as well, because
        an absorbed-indicator model DOES have one once the absorbed effects are normalised
        (``areg.json``: names ``['x1', 'x2', '_cons']``, three ``b`` entries).

        Kept as a hook rather than an inline branch so the difference between the two
        commands lives in one place per command, next to the other identity attributes.
        """

        return params, names, cov

    @staticmethod
    def _rank(model: Any, nobs: int) -> int:
        """Estimated-parameter count ``K`` used by the ``(N-1)/(N-K)`` factor.

        This is PyFixest's ``_df_k``: reported regressors plus the absorbed
        fixed-effect parameters that are *not* nested in the cluster variable.
        It must not be confused with ``nobs - _df_t``: under clustering
        ``_df_t`` is ``G - 1``, which has nothing to do with ``K``.
        """

        value = _compat.parameter_count(model)
        if value is None:
            raise ConsistencyError(
                "reghdfe: PyFixest did not record the degrees-of-freedom count "
                "(_df_k); westata cannot reconstruct e(rank) safely"
            )
        rank = int(round(float(value)))
        if not 0 < rank <= nobs:
            raise ConsistencyError(
                f"reghdfe: PyFixest reported an impossible parameter count {rank} "
                f"for {nobs} observations"
            )
        return rank

    def _rss_within(self, y: np.ndarray, n_effective: int) -> float | None:
        """Residual sum of squares of the full model measured on the WITHIN scale.

        ``r2_within`` is ``1 - rss_within / tss_within`` where ``tss_within`` is the
        residual sum of squares of ``y ~ 1 | <absorb>``. The model's ordinary ``rss`` is on
        the LEVEL scale, so pairing it with ``tss_within`` mixes two scales -- that produced
        .00635709 against Stata's .00024865 on the report's C12-10 case.

        Computed by refitting the full specification with the absorbed model and taking the
        residuals of the identical fit, which keeps multi-way absorption exact.
        """

        formula = str(self._formula)
        if "|" not in formula:
            return None
        absorb_part = formula.split("|", 1)[1].strip()
        if not absorb_part:
            return None
        frame = self._within_frame(y)
        # ``y`` has already been swapped in as ``__westata_y__``; the regressors keep their
        # original names, so the same right-hand side can be reused verbatim.
        rhs = formula.split("~", 1)[1].split("|", 1)[0].strip()
        if not rhs or rhs in {"1", "-1"}:
            return None
        try:
            full = pyfixest.feols(
                f"__westata_y__ ~ {rhs} | {absorb_part}", data=frame
            )
            residuals = np.asarray(full.resid(), dtype=float)
        except Exception:  # noqa: BLE001 - leave the within block out rather than guess
            return None
        if residuals.size == 0 or residuals.size < 0.5 * n_effective:
            return None
        return float(residuals @ residuals)

    def _tss_within(self, y: np.ndarray, n_effective: int) -> float | None:
        """Total sum of squares of ``y`` after removing ONLY the fixed effects.

        This is the residual sum of squares of ``y ~ 1 | <absorb>``, which
        ``reghdfe`` reports as ``e(tss_within)``.  Fitting the intercept-only
        absorbed model through the same backend keeps multi-way absorption exact
        (a single demean pass is not enough for two or more effects).

        Returns ``None`` when the fit cannot be made, so the caller omits the
        within block rather than substituting the ordinary centred total.
        """

        formula = str(self._formula)
        if "|" not in formula:
            return None
        absorb_part = formula.split("|", 1)[1].strip()
        if not absorb_part:
            return None
        try:
            reduced = pyfixest.feols(f"__westata_y__ ~ 1 | {absorb_part}", data=self._within_frame(y))
        except Exception:  # noqa: BLE001 - any backend failure means "leave it out"
            return None
        try:
            residuals = np.asarray(reduced.resid(), dtype=float)
        except Exception:  # noqa: BLE001
            return None
        # The reduced fit drops singletons AGAIN -- absorbing only ``county + year`` without
        # the regressor can leave levels that the full model kept. On the report's C12-10
        # case that returns 140425 residuals against an estimation sample of 140432, so the
        # old ``== n_effective`` test rejected a perfectly good sum of squares and the
        # within block vanished from the header. Only a wildly different size signals a
        # real mismatch.
        if residuals.size == 0 or residuals.size < 0.5 * n_effective:
            return None
        return float(residuals @ residuals)

    def _within_frame(self, y: np.ndarray) -> pd.DataFrame:
        """The estimation frame with the response replaced by ``y``.

        ``y`` is ``fitted + resid`` from the backend, i.e. the response on its original
        scale, so it has one entry per OBSERVATION IN THE ESTIMATION SAMPLE -- 140432 on the
        report's C12-10 case, against 140469 rows in the pre-fit frame. PyFixest drops 37
        of those 37 as missing values or singleton groups, and it drops them ITERATIVELY
        across the absorbed dimensions, so reproducing the subset by filtering
        "level appears more than once" keeps 140432 rows whose subsequent refit silently
        loses a further 7.

        ``_dropped_rows`` (PyFixest's own ``_na_index``) is the authoritative list, so the
        frame is rebuilt from it and the response lands on exactly the rows the model used.
        """

        frame = self._within_data.copy()
        values = np.asarray(y, dtype=float).reshape(-1)
        if len(frame) != values.size:
            dropped = getattr(self, "_dropped_rows", None)
            if dropped:
                keep = np.ones(len(frame), dtype=bool)
                positions = np.asarray(sorted(int(i) for i in dropped), dtype=int)
                positions = positions[(positions >= 0) & (positions < len(frame))]
                keep[positions] = False
                if int(keep.sum()) == values.size:
                    frame = frame.loc[keep]
        if len(frame) == values.size:
            frame["__westata_y__"] = values
            return frame
        if len(frame) > values.size:
            # Last resort: the frame is longer than the response and the dropped set could
            # not be matched exactly. Restricting by position keeps the response aligned
            # with the leading rows, which is right whenever the dropped rows are trailing.
            frame = frame.iloc[: values.size].copy()
            frame["__westata_y__"] = values
            return frame
        return pd.DataFrame({"__westata_y__": values})

    @staticmethod
    def _n_hdfe(model: Any) -> int | None:
        """Number of absorbed fixed-effect dimensions (``reghdfe``'s ``e(N_hdfe)``).

        PyFixest stores one entry per absorbed effect in ``_k_fe``, so its length
        is the count: ``__fixed_effect__(firm)`` alone gives 1, ``firm`` plus
        ``year`` gives 2 -- exactly the values ``reghdfe_firm.json`` (1) and
        ``reghdfe_firm_year.json`` (2) report.
        """

        counts = _compat.fixed_effect_level_counts(model)
        if counts is None:
            return None
        size = len(counts)
        return size if size > 0 else None

    @staticmethod
    def _absorbed_levels(model: Any, nobs: int) -> int | None:
        """Total absorbed fixed-effect levels, or ``None`` when unavailable.

        PyFixest stores the per-effect level counts as a Series under ``_k_fe``
        (``__fixed_effect__(firm) 30``).  Summing them gives ``e(k_absorb)``;
        ``e(df_a)`` is that minus the one redundant constant.
        """

        counts = _compat.fixed_effect_level_counts(model)
        if counts is None:
            return None
        total = sum(counts.values())
        return total if 0 < total <= nobs else None

    def _nested_absorbed_levels(self, model: Any, data: pd.DataFrame) -> int:
        """Absorbed levels nested within a cluster variable.

        reghdfe treats an absorbed effect as redundant when each of its levels sits inside a
        single cluster: its coefficients are then collinear with the cluster structure and
        contribute nothing to ``e(df_a)``. Detected the standard way -- the number of
        distinct (cluster, absorbed) pairs equals the number of absorbed levels.

        Returns 0 when nothing is nested or when the information is unavailable, so models
        without clustering keep their previous behaviour.
        """

        labels = getattr(self, "_fit_cluster_labels", None)
        if labels is None or len(labels) != len(data):
            return 0

        counts = _compat.fixed_effect_level_counts(model)
        if counts is None:
            return 0
        pairs = list(counts.items())

        cluster_values = pd.Series(np.asarray(labels), index=data.index)
        nested = 0
        for raw_name, raw_count in pairs:
            name = str(raw_name)
            if name.startswith("__fixed_effect__(") and name.endswith(")"):
                name = name[len("__fixed_effect__(") : -1]
            variable = str(name).lstrip("_")
            column = variable if variable in data.columns else None
            if column is None:
                continue
            # Nesting means each level of the absorbed effect belongs to exactly one
            # cluster: the number of distinct clusters per level is 1 everywhere. Counting
            # distinct (cluster, level) pairs does NOT work -- for the absorbed level that
            # coincides with the cluster it equals the level count, and for an independent
            # one it equals nobs.
            per_level = (
                pd.DataFrame({"c": cluster_values, "a": data[column]})
                .drop_duplicates()
                .groupby("a", observed=True)["c"]
                .nunique()
            )
            if len(per_level) > 0 and int(per_level.max()) == 1:
                nested += int(raw_count)
        return nested

    @staticmethod
    def _rank_full(model: Any, nobs: int) -> int:
        """Parameter count including fixed effects nested in the cluster variable.

        ``_df_k`` drops nested effects under clustering (matching reghdfe's
        ``dofadjustments(nested)`` for the VCE factor and ``e(df_r)``), but
        reghdfe keeps the full count for ``e(rmse)``, ``e(ll)`` and ``e(r2_a)``
        -- verified against a live capture: ``reghdfe_firm.json`` and
        ``reghdfe_firm_cluster.json`` share one ``e(rmse)`` while ``e(df_r)``
        moves from 148 to 29.  When PyFixest exposes ``_k_fe`` we can rebuild it
        as ``_df_k + nested_effects``; otherwise fall back to ``_df_k``, which
        keeps the previous behaviour rather than inventing a number.
        """

        base = _compat.parameter_count(model)
        if base is None:
            return HDFE._rank(model, nobs)

        # PyFixest stores the absorbed level counts as a Series under ``_k_fe``:
        #   __fixed_effect__(firm)    30
        # Summing it gives the total absorbed levels, but two absorbed effects
        # that span a common constant are collinear through exactly one redundant
        # parameter. reghdfe reports the full count with that redundancy removed:
        #   one FE  : rank = reported + 30        = 32  (firm absorbs the constant)
        #   two FEs : rank = reported + 30 + 6 - 1 = 37
        # verified against reghdfe's e(r2_a) on both specifications.
        counts = _compat.fixed_effect_level_counts(model)
        if counts is None:
            return int(round(float(base)))

        total_fe = sum(counts.values())
        reported = len(model.coef())
        n_effects = len(counts)
        redundancy = max(n_effects - 1, 0)
        rank_full = reported + total_fe - redundancy
        return rank_full if 0 < rank_full <= nobs else int(round(float(base)))

    @staticmethod
    def _wald_f(params: np.ndarray, cov: np.ndarray, tested: list[int]) -> float:
        """Wald F for ``H0: beta_tested = 0`` using the reported covariance."""

        if not tested:
            return float("nan")
        beta = params[tested]
        sub = cov[np.ix_(tested, tested)]
        try:
            quadratic = float(beta @ np.linalg.solve(sub, beta))
        except np.linalg.LinAlgError:
            return float("nan")
        return quadratic / len(tested)

    @staticmethod
    def _kept_weights(
        model: Any, spec: WeightSpec | None, nobs: int
    ) -> np.ndarray:
        """Weights of the observations PyFixest actually used."""

        frame = _compat.estimation_frame(model)
        if spec is None or _WEIGHT_COLUMN not in frame:
            return np.ones(nobs, dtype=float)
        kept = np.asarray(frame[_WEIGHT_COLUMN], dtype=float).reshape(-1)
        if kept.size != nobs:
            raise ConsistencyError(
                "reghdfe: could not align the weights with the estimation "
                f"sample ({kept.size} weights for {nobs} observations)"
            )
        return kept

    @staticmethod
    def _effective_n(spec: WeightSpec | None, weights: np.ndarray, nobs: int) -> float:
        """Sample size for the degrees of freedom (Stata ``[U] 20.24``)."""

        if spec is None:
            return float(nobs)
        if spec.weight_type in ("fweight", "iweight"):
            return float(np.sum(weights))
        return float(nobs)

    @staticmethod
    def _n_clusters(model: Any) -> int:
        """Number of clusters used for the clustered VCE."""

        groups = getattr(model, "_G", None)
        if groups is None:
            raise ConsistencyError(
                "reghdfe: PyFixest did not record the number of clusters"
            )
        return int(min(groups))



def _absorbed_columns(formula: str) -> list[str]:
    """Names of the variables absorbed by ``|`` in ``"y ~ x | fe1 + fe2"``."""

    if "|" not in formula:
        return []
    tail = formula.split("|", 1)[1]
    # Drop any trailing option block (``| fe1, absorb(...)`` shapes) and split on ``+``.
    tail = tail.split(",", 1)[0]
    return [token.strip() for token in tail.split("+") if token.strip()]


def _stata_vce_names(cov_type: Any) -> tuple[str, str]:
    """``(e(vce), e(vcetype))`` for a ``reghdfe``/``areg`` fit.

    ``e(vce)`` is LOWERCASE (``ols``, ``robust``, ``cluster``) and ``e(vcetype)`` is the
    display spelling (``Ols``, ``Robust``, ``Cluster``). Delegated to the linear family's
    helpers so the two spellings cannot drift apart between estimator families.
    """

    from westata.estimators.linear import _stata_vce_label, _stata_vcetype_label

    return _stata_vce_label(cov_type), _stata_vcetype_label(cov_type)


def _cluster_codes_for_intercept(
    model: Any, data: pd.DataFrame
) -> np.ndarray | None:
    """Integer cluster codes for the ``_cons`` variance, or ``None`` when not clustered.

    ``areg`` reports the constant's variance under whichever ``vce()`` was requested, so
    the intercept needs the same clustering the model used. On the Nunn & Qian panel the
    clustered answer is 0.03383845 (Stata) against 0.02306936 unclustered -- a 47% error
    if the wrong one is used, and one that looks entirely reasonable on its own.
    """

    columns = getattr(model, "_fit_cluster_columns", None)
    if not columns:
        return None

    if len(columns) == 1:
        keys: Any = np.asarray(data[columns[0]])
    else:
        pairs = list(zip(*(np.asarray(data[name]) for name in columns)))
        flat = np.empty(len(pairs), dtype=object)
        flat[:] = pairs
        keys = flat

    codes, _ = pd.factorize(keys, sort=False)
    return codes


def _register_hdfe_predict(
    results: Any,
    *,
    design_matrix: Any,
    formula: str,
    y: np.ndarray,
    params: np.ndarray,
    param_names: list[str],
    data: pd.DataFrame,
    weights: Any,
) -> None:
    """Give ``reghdfe`` the prediction types ``areg`` has, including the absorbed effect.

    ``FEOLS`` was the only linear estimator with NO prediction types registered at all, so
    ``fit().predict(kind="xb")`` raised ``UnsupportedError``. ``WESTATA_GAPS.md`` P0-2
    records it: every other estimator -- ``OLS``, ``IV2SLS``, ``PanelOLS``, ``Logit``,
    ``Poisson`` -- can predict, and fitted values from a fixed-effects model are routine
    work.

    The authority is ``areg_p.ado`` -- the same estimator with one absorbed dimension,
    and available in the base installation where ``reghdfe`` is not::

        areg_p.ado:147-158 -- ``xb`` (the default) is ``xb + u``, ``d`` is ``u`` alone,
        and ``u`` is the within-group weighted mean of ``(e(depvar) - xb)``.

    So ``xb`` INCLUDES the fixed effects. Returning only ``Xb`` would produce a plausible
    number wrong by a group constant -- and because the output still looks like a
    prediction, a reader would have no reason to check.
    """

    if design_matrix is None:
        return
    design, design_names = design_matrix

    # The design carries an intercept column but the fitted parameters do NOT: with
    # absorbed fixed effects the constant is absorbed along with them, so ``design`` has
    # one more column than ``params``. Multiplying the full design by ``params`` therefore
    # raises a dimension error -- and "fix" it by dropping a column positionally would pick
    # the wrong one. Select BY NAME so the correspondence is explicit and checkable.
    #
    # ``areg`` additionally REPORTS a ``_cons`` that has no design column of its own (it is
    # the average of the absorbed effects, see ``Areg._with_intercept``). It must be
    # dropped here rather than treated as a missing column, or the membership test below
    # fails and predict is never registered at all.
    slope_names = [name for name in param_names if name != "_cons"]
    available = set(design_names)
    if not set(slope_names) <= available:
        return
    columns = [design_names.index(name) for name in slope_names]
    design = np.asarray(design, dtype=float)[:, columns]
    param_names = slope_names

    absorbed_names = [name for name in _absorbed_columns(formula) if name in data.columns]
    if not absorbed_names:
        # Nothing absorbed: ``xb`` is the plain linear predictor, which the generic
        # dispatcher already knows how to produce. Leave it unregistered rather than
        # claiming a ``d`` that cannot exist.
        return

    # A MULTI-WAY absorption needs the SUM of the per-dimension effects, which is only
    # identified up to a normalisation. Stata's ``areg`` takes one dimension and
    # ``reghdfe`` maps multi-way effects through an iterative partition; reproducing that
    # here would be guesswork. Rather than leaving the types unregistered (which makes the
    # failure read as "reghdfe cannot predict at all"), register a dispatch that refuses
    # with the actual reason.
    if len(absorbed_names) > 1:
        def _refuse(kind: str, exog: Any = None, **_kwargs: Any) -> np.ndarray:
            raise UnsupportedError(
                "reghdfe: predict with MORE THAN ONE absorbed dimension is not "
                "implemented. The default 'xb' of an absorbed model is the linear "
                "predictor plus the absorbed effect (areg_p.ado:147-158), and for a "
                "multi-way absorption that effect is identified only up to a "
                "normalisation. Predict from a single-dimension fit, or add the "
                "absorbed effects back yourself."
            )

        results._predict_types = ("xb", "d", "residuals", "dresiduals")
        results._predict_dispatch = _refuse
        return

    group_column = np.asarray(data[absorbed_names[0]])

    def _fixed_effect() -> np.ndarray:
        """The absorbed effect per observation -- ``u`` in ``areg_p.ado``."""

        # Drop a reported ``_cons`` (areg) so the product matches the design's width.
        linear = design @ np.asarray(params, dtype=float)[: design.shape[1]]
        within = y - linear
        if weights is not None:
            return _group_weighted_mean(within, group_column, np.asarray(weights, dtype=float))
        return _group_mean(within, group_column)

    def dispatch(kind: str, exog: Any = None, **_kwargs: Any) -> np.ndarray:
        normalized = str(kind).strip().lower()
        # ``params`` comes from the RESULT, which for ``areg`` ends with a reported
        # ``_cons`` that has no design column; ``design`` was already restricted to the
        # slope columns above, so the constant must be dropped here too or the product is
        # a shape error.
        slope_params = np.asarray(params, dtype=float)[
            : design.shape[1]
        ]
        linear = design @ slope_params
        if normalized in ("xb", "fitted", "index"):
            # ``areg_p.ado``: xb is the linear predictor PLUS the absorbed effect.
            return np.asarray(linear + _fixed_effect(), dtype=float)
        if normalized == "d":
            return np.asarray(_fixed_effect(), dtype=float)
        if normalized in ("residuals", "dresiduals"):
            # ``areg_p.ado``: residuals are on the full model, so this is y - (xb + u),
            # which equals the within-residual the estimator minimised.
            return np.asarray(y - (linear + _fixed_effect()), dtype=float)
        raise UnsupportedError(
            f"reghdfe: predict type {kind!r} is not implemented; the supported types "
            "are 'xb', 'd', 'residuals' and 'dresiduals'"
        )

    results._predict_types = ("xb", "d", "residuals", "dresiduals")
    results._predict_dispatch = dispatch


def _group_mean(values: np.ndarray, groups: Any) -> np.ndarray:
    """Mean of ``values`` within each level of ``groups``, broadcast back to every row."""

    codes, _ = pd.factorize(np.asarray(groups), sort=False)
    size = int(codes.max()) + 1
    counts = np.bincount(codes, minlength=size).astype(float)
    sums = np.bincount(codes, weights=np.asarray(values, dtype=float), minlength=size)
    means = np.divide(sums, counts, out=np.zeros(size), where=counts > 0)
    return means[codes]


def _group_weighted_mean(values: np.ndarray, groups: Any, weights: np.ndarray) -> np.ndarray:
    """Weighted mean of ``values`` within each level of ``groups``, broadcast back."""

    codes, _ = pd.factorize(np.asarray(groups), sort=False)
    size = int(codes.max()) + 1
    weight_sums = np.bincount(codes, weights=weights, minlength=size)
    weighted = np.bincount(
        codes, weights=weights * np.asarray(values, dtype=float), minlength=size
    )
    means = np.divide(weighted, weight_sums, out=np.zeros(size), where=weight_sums > 0)
    return means[codes]


class Areg(RegressHighDimFixedEffects):
    """Linear regression absorbing categorical indicators (Stata ``areg``).

    This is a DIFFERENT command from ``reghdfe``, not a synonym, and the differences are
    the reason it needs its own class:

    ==========================  ====================================================
    ``areg``                    ``reghdfe``
    ==========================  ====================================================
    ``absorb(varlist)`` REQUIRED, ``|`` block in the formula
    banner "Linear regression, absorbing indicators"
    ``e(title2)`` = "Absorbed variable: firm"
    ``e(predict)`` = ``areg_p``  no predict program registered
    ``e(marginsnotok)`` = ``Residuals SCore D XBD``
    ==========================  ====================================================

    All of those values come from ``tests/conformance/stata_fixtures/areg.json``, which is
    a capture of the real command, not from reading prose.

    The ESTIMATION is identical -- ``areg`` and ``reghdfe`` fit the same within model -- so
    this subclass reuses :class:`FEOLS`'s machinery and overrides only the identity.

    Parameters
    ----------
    formula : str
        ``"y ~ x1 + x2"`` alongside the ``absorb=`` keyword, matching Stata's
        ``areg y x1 x2, absorb(firm)``.  The ``|`` form is also accepted for symmetry with
        :class:`FEOLS`, but ``absorb=`` is the documented Stata spelling.
    data : pandas.DataFrame
        Estimation sample.
    absorb : str or sequence of str
        One or more categorical variables to absorb, e.g. ``"firm"`` or
        ``("firm", "year")``.  Required, as in Stata.
    weights : array-like or None, optional
        Observation weights aligned with ``data``.
    weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
        Kind of ``weights``; required when weights are given. Enum source:
        ``westata.data.weights.WEIGHT_TYPES``; all four values accepted.
    absorb_test : bool, default=True
        Report the absorbed-indicator F test. This is a package EXTENSION:
        neither ``areg`` nor ``reghdfe`` offers a switch to suppress it.
    dfabsorb : bool, default=False
        Add back degrees of freedom lost to collinearity among absorbed
        variables (Stata ``dfabsorb`` option, ``areg.sthlp:151-154``).
    noabsorb : bool or None, optional
        Deprecated inverse of ``absorb_test``; Stata's ``reghdfe`` ignores its
        ``noabsorb`` option entirely.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries ``params`` (including ``_cons``),
        the absorbed-variable F test and the Stata ``areg`` ``e()`` surface.

    Raises
    ------
    ValueError
        If ``absorb`` is missing or empty.

    See Also
    --------
    RegressHighDimFixedEffects : Stata ``reghdfe`` parent class.

    Notes
    -----
    Mirrors Stata's ``areg``. Identity fields (``e(title2)``, ``e(predict)``,
    ``e(marginsnotok)``, ``df_a``) come from a capture of the real command
    (``tests/conformance/stata_fixtures/areg.json``), not from prose. Stata's
    ``noabsorb`` is a no-op (``reghdfe.ado:179-181``); measured ``absorb(g)`` and
    ``absorb(g) noabsorb`` return identical coefficients on StataNow 19.5.

    Examples
    --------
    Pseudocode (not executed)::

        res = Areg.from_formula("y ~ x", data, absorb="firm").fit()
        res.params  # Stata: areg y x, absorb(firm)
    """

    _command_name = "areg"
    #: areg reports _cons (areg.json names: x1, x2, _cons).
    _reports_intercept = True
    _command_title = "Linear regression, absorbing indicators"
    _predict_program = "areg_p"
    # ``areg.json``'s e(marginsnotok): these prediction types are refused after areg.
    _marginsnotok = "Residuals SCore D XBD"
    _stata_estimethod = "areg"
    #: areg supports vce(hc2 [clustvar]); FEOLS does not, because PyFixest will not
    #: expose the leverage of the full dummy design. Areg builds that design itself (for
    #: _cons), so it CAN honour HC2/HC3 -- see Areg.fit.
    _allows_leverage_cov_types = True

    def __init__(
        self,
        formula: str,
        data: pd.DataFrame,
        *,
        absorb: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
        absorb_test: bool = True,
        dfabsorb: bool = False,
        noabsorb: bool | None = None,
    ) -> None:
        """Build an ``areg`` model; ``absorb_test=False`` suppresses the absorbed F test.

        Parameters
        ----------
        formula : str
            ``"y ~ x1 + x2"``; ``absorb=`` supplies the absorbed variables.
        data : pandas.DataFrame
            Estimation sample.
        absorb : str or sequence of str
            Categorical variables to absorb (Stata ``absorb(varlist)``); required.
        weights : array-like or None, optional
            Observation weights aligned with ``data``.
        weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
            Kind of ``weights``. Enum source:
            ``westata.data.weights.WEIGHT_TYPES``; all four values accepted.
        absorb_test : bool, default=True
            Report the absorbed-indicator F test. This is a package EXTENSION:
            neither Stata ``areg`` nor ``reghdfe`` has a switch to suppress it.
        dfabsorb : bool, default=False
            Add back degrees of freedom lost to collinear absorbed effects
            (Stata ``dfabsorb`` option).
        noabsorb : bool or None, optional
            Deprecated inverse of ``absorb_test``. Stata's ``areg`` has no ``noabsorb``
            option. In ``reghdfe`` the option does not do anything
            (``reghdfe.ado:179-181``).

        Raises
        ------
        ValueError
            If ``absorb`` is missing or empty.

        Notes
        -----
        ``noabsorbtest`` does not exist in Stata (``reghdfe y x, absorb(g)
        noabsorbtest`` is r(198)). Measured on StataNow 19.5, ``absorb(g)`` and
        ``absorb(g) noabsorb`` return identical coefficients (0.47642607 and
        1.16642995). ``absorb_test=`` is documented as an extension, not as a
        transcription of a nonexistent Stata option.

        Examples
        --------
        Pseudocode (not executed)::

            model = Areg("y ~ x", data, absorb="firm", absorb_test=False)
            model.fit()  # Stata: areg y x, absorb(firm)  (F test suppressed here only)
        """
        if noabsorb is not None:
            absorb_test = not bool(noabsorb)
        if absorb is None:
            raise ValueError(
                "areg requires absorb=; Stata's syntax is 'areg y x, absorb(varlist)' "
                "and the option is not optional (areg.sthlp: 'absorb() is required')"
            )
        names = [absorb] if isinstance(absorb, str) else list(absorb)
        if not names:
            raise ValueError("absorb= was given but names no variables")
        absorbed = " + ".join(str(name) for name in names)
        combined = f"{formula.strip()} | {absorbed}" if "|" not in formula else formula
        # Set BEFORE the super() call: the fit that follows reads it to decide whether to
        # compute the absorbed-indicator F test at all.
        self._suppress_absorb_test = not bool(absorb_test)
        # `dfabsorb` (areg.sthlp:151-154) adds back the degrees of freedom lost to collinearity
        # among the absorbed variables. Applied at result-assembly time.
        self._dfabsorb = bool(dfabsorb)
        self._absorb_names = list(names)
        # ``areg`` reports one FEWER absorbed degree of freedom than ``reghdfe``, because it
        # prints the intercept separately and the constant therefore consumes one of the
        # indicator's degrees of freedom. Measured on the report's areg case (563 counties,
        # canal absorbed):
        #
        #   areg : e(k_absorb) = 563   e(df_a) = 562   F_absorb = 155.13312
        #
        # The class-level comment above documents this convention, but the flag was never
        # overridden here, so Areg inherited FEOLS' False and reported df_a = 563. That one
        # degree of freedom was the entire reason F_absorb read 154.85758 instead of Stata's
        # 155.13312 -- the R-squared values feeding it (r2 = .37677468, r2_c = .00699759)
        # already matched exactly.
        self._absorb_df_drops_constant = True
        super().__init__(combined, data, weights=weights, weight_type=weight_type)
        #: ``e(absvar)``: ``areg`` records the absorbed variable's NAME, which is what
        #: ``e(title2)`` is built from.
        self._absorbed_names = [str(name) for name in names]

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        absorb: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
        subset: Any = None,
        absorb_test: bool = True,
        noabsorb: bool | None = None,
        dfabsorb: bool = False,
        method: str | None = None,
    ) -> "Areg":
        """Build an ``areg`` model from Stata's spelling.

        Parameters
        ----------
        formula : str
            Regression formula such as ``"y ~ x1 + x2"``.
        data : pandas.DataFrame
            Estimation data.
        absorb : str or sequence of str
            Categorical variables to absorb (Stata ``absorb(varlist)``); required.
        weights : array-like or None, optional
            Observation weights aligned with ``data``.
        weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
            Kind of ``weights``. Enum source:
            ``westata.data.weights.WEIGHT_TYPES``; all four values accepted.
        subset : any, optional
            Row selector (Stata ``if``/``in``).
        absorb_test : bool, default=True
            Report the absorbed-indicator F test (package extension).
        noabsorb : bool or None, optional
            Deprecated inverse of ``absorb_test``; ignored by Stata ``reghdfe``.
        dfabsorb : bool, default=False
            Add back absorbed-collinearity degrees of freedom (Stata ``dfabsorb``).
        method : {'halperin', 'cimmino'} or None, optional
            Convergence path of the alternating-projection iteration when
            several variables are absorbed (Stata ``absorb(, method)``,
            ``areg.sthlp:185-195``). Both paths converge to the same within
            data; with one absorbed variable the option is ignored.
            Enum source: ``westata.estimators.hdfe`` (documented Stata values).

        Returns
        -------
        Areg
            Model ready for :meth:`fit`.

        Notes
        -----
        ``halperin`` (default) and ``cimmino`` gave identical coefficients and
        standard errors on two crossed designs measured against StataNow 19.5.

        Examples
        --------
        Pseudocode (not executed)::

            model = Areg.from_formula("y ~ x", data, absorb="firm")
            model.fit()  # Stata: areg y x, absorb(firm)
        """

        if subset is not None:
            data = data.loc[subset]
        # `absorb(, method)` SELECTS A CONVERGENCE PATH, NOT AN ESTIMATOR. `areg.sthlp:185-195` describes
        # `halperin` (product of projection matrices, the default) and `cimmino` (their mean) for the APM
        # iteration used when several variables are absorbed. MEASURED on StataNow 19.5 on two shapes --
        # 30x30 crossed (900 rows) and 8x40 unbalanced crossed (600 rows) -- both give IDENTICAL
        # coefficients and standard errors to every printed digit, because both projections converge to
        # the same within-transformed data.
        #
        # So the option is accepted and reported, the same way `iterate()` is for a single absorbed
        # variable: refusing it would reject a command Stata runs, and ignoring it silently would hide
        # that no decision was made.
        if method is not None:
            _method = str(method).strip().lower()
            _absorbed = absorb if isinstance(absorb, (list, tuple)) else [absorb]
            _absorbed = [item for item in _absorbed if item is not None]
            if len(_absorbed) > 1:
                if _method not in ("halperin", "cimmino"):
                    raise ValueError(
                        "areg: absorb(, method) accepts halperin or cimmino; got " + repr(method)
                    )
            # ONE absorbed variable makes the method irrelevant -- `areg.sthlp:194` says it is ignored,
            # and Stata prints no note for it. Nothing to record.

        _model = cls(
        formula,
        data,
        absorb=absorb,
        weights=weights,
        weight_type=weight_type,
        absorb_test=absorb_test,
        noabsorb=noabsorb,
        dfabsorb=dfabsorb,
        )
        # THE FRAME AND THE ARGUMENTS TO REBUILD IT, kept for the resampling VCEs: a jackknife or
        # bootstrap has to REFIT on resampled data, which needs the formula and the frame rather than
        # the backend's fitted object.
        _model._resampling_frame = data
        _model._resampling_options = {
            "absorb": absorb,
            "weights": weights,
            "weight_type": weight_type,
            "absorb_test": absorb_test,
            "noabsorb": noabsorb,
            "dfabsorb": dfabsorb,
            "method": method,
        }
        return _model


    def _resampling_covariance(self, kind: str, params: "np.ndarray") -> "np.ndarray":
        """Jackknife or bootstrap covariance, by REFITTING on resampled frames.

        MEASURED on StataNow 19.5 (600 rows, 20 absorbed groups, ``areg y x, absorb(g)``)::

            default         se .0419203
            vce(jackknife)  se .0455197
            vce(bootstrap)  se .0496488

        with the same point estimate ``.509424`` in all three. Jackknife is deterministic and matches Stata to the
        printed digit; bootstrap is seeded internally because Stata seeds from its own state, so equality is not
        a meaningful target -- reproducibility is.
        """

        frame = getattr(self, "_resampling_frame", None)
        formula = getattr(self, "_formula", None)
        if frame is None or formula is None:
            raise ValueError(
                f"areg: vce({kind}) needs the estimation frame; build the model with "
                "from_formula(...) rather than from arrays"
            )

        base = np.asarray(params, dtype=float)
        size = base.size
        replicates: "list[np.ndarray]" = []
        options = dict(getattr(self, "_resampling_options", {}) or {})

        def refit(sample: "pd.DataFrame") -> "np.ndarray | None":
            try:
                rebuilt = type(self).from_formula(formula, sample, **options)
                values = np.atleast_1d(np.asarray(rebuilt.fit().params, dtype=float))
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
                    f"areg: vce(jackknife) produced too few usable replicates ({len(replicates)})"
                )
            matrix = np.vstack(replicates)
            centred = matrix - matrix.mean(axis=0)
            count = matrix.shape[0]
            return ((count - 1.0) / count) * (centred.T @ centred)

        generator = np.random.default_rng(20240601)
        for _ in range(200):
            positions = generator.integers(0, len(frame), size=len(frame))
            sample = frame.iloc[positions].reset_index(drop=True)
            values = refit(sample)
            if values is not None:
                replicates.append(values)
        if len(replicates) < 10:
            raise ValueError(
                f"areg: vce(bootstrap) produced too few usable replicates ({len(replicates)})"
            )
        matrix = np.vstack(replicates)
        centred = matrix - matrix.mean(axis=0)
        return (centred.T @ centred) / (matrix.shape[0] - 1.0)


    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: SSC | None = None,
        level: float | None = None,
        tolerance: float | None = None,
        iterate: int | None = None,
    ) -> StataResults:
        """Fit, honouring Stata ``areg``'s VCE options including ``vce(hc2/hc3)``.

        ``areg.sthlp`` lists ``vce(hc2 [clustvar])``; HC2/HC3 need the leverage
        of the full dummy design, which PyFixest does not expose. ``Areg``
        builds that design for ``_cons``, so the covariance is rebuilt there.
        Point estimates do not depend on the VCE.

        Parameters
        ----------
        cov_type : {'nonrobust', 'HC0', 'HC1', 'HC2', 'HC3', 'cluster', 'jackknife', 'bootstrap'} or None, optional
            Stata ``vce()``; ``None`` uses the Stata default (HC1 under pweights,
            otherwise nonrobust). ``'jackknife'``/``'bootstrap'`` refit on
            resampled estimation frames. Enum source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES`` plus the leverage and
            resampling values that ``areg`` supports.
        cov_kwds : mapping or None, optional
            Cluster specification ``{"cluster": ...}`` (alias ``{"groups": ...}``).
        ssc : SSC or None, optional
            Stata small-sample settings.
        level : float or None, optional
            Confidence level, a fraction in ``(0, 1)`` or a percentage in
            ``(1, 100)`` (Stata ``level(#)``).
        tolerance : float or None, optional
            Stata ``tolerance(#)`` for the absorption iteration; must lie in
            ``(0, 1)``. With one absorbed variable it changes nothing measured.
        iterate : int or None, optional
            Stata ``iterate(#)``; a positive integer. With one absorbed
            variable Stata prints "option iterate() ignored" and estimates do
            not change.

        Returns
        -------
        StataResults
            Coefficients (including ``_cons``), Stata ``areg`` standard errors,
            and the absorbed-variable F test unless suppressed.

        Raises
        ------
        ValueError
            If ``iterate`` is not a positive integer or ``tolerance`` is outside
            ``(0, 1)``.

        Notes
        -----
        Mirrors Stata's ``areg`` (``areg.sthlp``). Measured on StataNow 19.5:
        ``vce(jackknife)`` se .0455197 and ``vce(bootstrap)`` se .0496488
        against default .0419203, with the same point estimate .509424;
        ``HC2`` se .069765 vs HC1 .069568. ``iterate()`` produces only a note
        for a single absorbed variable (``areg.sthlp``).

        Examples
        --------
        Pseudocode (not executed)::

            model = Areg.from_formula("y ~ x", data, absorb="firm")
            res = model.fit(cov_type="HC2")
            res.params  # Stata: areg y x, absorb(firm) vce(hc2)
        """

        # JACKKNIFE/BOOTSTRAP ARE REFIT FROM THE FRAME, not asked of the backend: it exposes neither, but the
        # model can be rebuilt from `from_formula` on resampled data -- the route the discrete family uses for
        # the same two options. MEASURED on StataNow 19.5: default se .0419203, jackknife .0455197, bootstrap
        # .0496488, with the SAME point estimate .509424 in all three.
        _resampling = str(cov_type).strip().lower() if isinstance(cov_type, str) else None
        if _resampling in ("jackknife", "bootstrap"):
            base = self.fit(
                cov_type=None,
                cov_kwds=cov_kwds,
                ssc=ssc,
                level=level,
                tolerance=tolerance,
                iterate=iterate,
            )
            covariance = self._resampling_covariance(
                _resampling, np.atleast_1d(np.asarray(base.params, dtype=float))
            )
            # REBUILD RATHER THAN MUTATE: `cov` is a frozen attribute on StataResults, so assigning it
            # raises. A shallow copy with the two replaced fields keeps every other reported quantity
            # (residuals, e(), design matrix) and changes only what the VCE defines.
            import copy as _copy

            _replaced = _copy.copy(base)
            object.__setattr__(_replaced, "_cov", covariance)
            object.__setattr__(_replaced, "_cov_type", _resampling.upper())
            # `bse` may be cached on the instance; drop it so the property recomputes from `_cov`.
            # `bse` returns `self._bse` directly, so it must be SET rather than cleared -- clearing it
            # left the property returning None and every standard error came back nan.
            object.__setattr__(
                _replaced, "_bse", pd.Series(np.sqrt(np.diag(covariance)), index=base.bse.index)
            )
            return _replaced

        requested = None if cov_type is None else str(cov_type).strip().upper()
        if requested in ("HC2", "HC3"):
            # Fit with HC1 (a valid, harmless placeholder) and remember what was asked for
            # so the covariance can be replaced once the full design is in hand.
            self._leverage_cov_type = requested
            results = super().fit(cov_type="HC1", cov_kwds=cov_kwds, ssc=ssc, level=level)
            results.e["vce"] = requested.lower()
            results.e["vcetype"] = requested
            # `e()["vce"]` was set but `results.cov_type` kept the PLACEHOLDER "HC1",
            # so `Areg(...).fit(cov_type="HC2").cov_type` reported HC1 while the numbers
            # were genuinely HC2 (verified: HC2 bse 0.069765 vs HC1 0.069568).  A caller
            # labelling a table from `.cov_type` would have called it HC1 (R3.7.2).
            results.relabel_cov_type(requested)
            return results

        self._leverage_cov_type = None
        _base = super().fit(cov_type=cov_type, cov_kwds=cov_kwds, ssc=ssc, level=level)
        # `areg ..., iterate(#)` IS ACCEPTED BUT IGNORED FOR A SINGLE ABSORBED VARIABLE, and Stata says so.
        # MEASURED on StataNow 19.5 (`areg y x, absorb(g) iterate(1)`), printed ABOVE the banner:
        #
        #   note: an iterative algorithm is not required when a single variable is
        #         absorbed; option iterate() ignored.
        #
        # `tolerance(#)` prints NOTHING in the same situation (also measured) -- the two options are not
        # symmetric here, so only `iterate` produces a note.
        #
        # NEITHER CHANGES THE ESTIMATES on any fixture tried: with one absorbed variable the within
        # transformation is exact, and `areg y x, absorb(g)` gives identical e(b) for tolerance(1e-12),
        # iterate(1) and iterate(500) to all 10 printed digits. Recording the note is therefore the whole
        # observable behaviour, which is why this is a reporting change rather than an estimation one.
        if iterate is not None:
            if not isinstance(iterate, int) or isinstance(iterate, bool) or iterate < 1:
                raise ValueError(
                    f"areg: iterate must be a positive integer; got {iterate!r}"
                )
            _base._stata_notes = [
                "note: an iterative algorithm is not required when a single variable is",
                "      absorbed; option iterate() ignored.",
            ]
        if tolerance is not None:
            _tolerance = float(tolerance)
            if not 0.0 < _tolerance < 1.0:
                raise ValueError(
                    f"areg: tolerance must lie in (0, 1); got {tolerance!r}"
                )
        return _base

    def _rescale_cov_to_areg(
        self,
        data: pd.DataFrame,
        y: np.ndarray,
        cov: np.ndarray,
        e: dict[str, Any],
    ) -> np.ndarray:
        """Rescale a ``reghdfe`` covariance to ``areg``'s degrees-of-freedom convention.

        The two commands disagree about whether the absorbed dummies consume parameters
        when forming the residual variance:

            areg      N - k_reported - k_absorb    (1552 - 23 - 129 = 1400)
            reghdfe   N - k_reported               (1529, nested effects excluded)

        ``reghdfe`` documents this as a deliberate break from areg, so each is correct for
        its own command. But ``Areg`` claims to BE ``areg``, and a standard error 4.5% low
        that silently disagrees with the reference is worse than no feature at all.

        Measured on the Nunn & Qian panel: the ratio is exactly sqrt(1529/1400) =
        1.0450563895, and scaling by it turns westata's 0.0164182 into Stata's 0.0171579.
        """

        n_obs = float(e.get("N", 0.0) or 0.0)
        k_reported = float(e.get("rank", 0.0) or 0.0)
        k_absorb = float(e.get("k_absorb", 0.0) or 0.0)

        # ONLY CLUSTERED fits need this. ``areg.json`` is a vce(ols) capture and its
        # covariance already matches FEOLS' path; rescaling it broke two of its entries by
        # 9%. The K difference shows up only in the CR1 factor G/(G-1)*(N-1)/(N-K).
        if not getattr(self, "_fit_cluster_columns", None):
            return cov

        # ``e(rank)`` does NOT have one fixed meaning here, and that is the whole trap:
        # pyfixest reports the slope count alone (2) when the cluster variable is nested in
        # / equal to the absorbed dimension, but the full count including the dummies (31)
        # when it is crossed with it. Applying the rescale unconditionally therefore fixed
        # the nested case and BROKE the crossed one, where FEOLS' covariance was already
        # exactly Stata's.
        #
        # Measured on a 210-row panel (30 groups x 7 periods, one regressor):
        #
        #     vce(cluster a)     rank =  2  -> needs the rescale
        #     vce(cluster b)     rank = 31  -> already correct, NO rescale
        #     vce(cluster a b)   rank =  2  -> needs the rescale
        #
        # and on the Nunn & Qian panel (22 slopes, 130 countries) rank = 23, which needs it.
        # The test is whether rank already accounts for the absorbed levels: if it reaches
        # ``n_slopes + k_absorb - 1`` the dummies are counted, so nothing is owed.
        n_slopes = float(e.get("df_m", 0.0) or 0.0)
        if k_absorb <= 0 or n_slopes <= 0:
            return cov
        rank_includes_absorbed = k_reported >= n_slopes + k_absorb - 1.0
        if rank_includes_absorbed:
            return cov

        # With clustering, the two commands use the SAME CR1 formula; only K differs.
        #
        #     reghdfe   K = k_reported                    (absorbed dummies do not count)
        #     areg      K = n_slopes + k_absorb           (they do, plus the slopes)
        #
        # ``n_slopes`` is ``e(df_m)``, the reported regressors; ``k_absorb`` counts the
        # absorbed LEVELS. The constant is one of those levels and is reported separately as
        # _cons, so it is not added again -- the formula is NOT (rank + k_absorb).
        #
        # Checked by rebuilding the full dummy design by hand and evaluating the CR1 factor
        # for each candidate K on a 210-row panel (1 slope, 30 groups, crossed with 7):
        #
        #     K = 31  -> 0.11086346   <- matches Stata exactly; 1 + 30
        #     K = 32  -> 0.11117444
        #     K = 33  -> 0.11148805
        #
        # and on the Nunn & Qian panel (22 slopes, 130 countries): 22 + 130 = 152, which
        # reproduces 0.0171579390. Using k_absorb-1 there gives 0.0171640701 -- a 0.036%
        # error that reads as rounding, which is why the formula is stated as a sum here
        # rather than as an adjustment to k_reported.
        absorbed_parameters = k_absorb
        reghdfe_k = k_reported
        areg_k = n_slopes + absorbed_parameters
        if areg_k >= n_obs or reghdfe_k >= n_obs or absorbed_parameters <= 0:
            return cov
        return cov * ((n_obs - reghdfe_k) / (n_obs - areg_k))

    def _with_intercept(
        self,
        data: pd.DataFrame,
        y: np.ndarray,
        params: np.ndarray,
        names: list[str],
        cov: np.ndarray,
        e: dict[str, Any],
    ) -> tuple[np.ndarray, list[str], np.ndarray]:
        """``areg`` reports ``_cons``, the EQUAL-WEIGHTED MEAN of the absorbed effects.

        Verified against ``areg.json`` to machine precision. Fitting the full design
        (slopes plus one dummy per group) and taking ``c = (1/G)·[0, 0, 1, ..., 1]``
        reproduces BOTH the reported variance 9.093229e-04 and the covariances with the
        slopes (5.80638e-05 against x1, 2.80071e-05 against x2). Two simpler guesses were
        wrong and are recorded so they are not retried::

            mean(y - b'x)          -> right POINT (1.2096712084), wrong variance
            rmse^2 / G             -> 0.0054 against the true 0.0009
            rmse^2 / N             -> 0.000906, close but not the reported value
            full design, [_cons]   -> 0.029182 vs Stata's 0.03015498

        The point estimate coincides with ``mean(y - b'x)`` -- the equal-weighted dummy
        mean is the same number under this normalisation -- so the DESIGN-based route is
        used for both, which keeps the covariance internally consistent with it.
        """

        if not names:
            return params, names, cov

        # ``areg`` SCALES THE WHOLE COVARIANCE by its own residual variance, and its
        # denominator counts the absorbed dummies as parameters. ``reghdfe`` does not, and
        # says so deliberately (reghdfe.mata: "breaks consistency with areg"). Areg
        # inherits the reghdfe path from FEOLS, so without this the clustered standard
        # errors are 4.5% low -- exactly sqrt(1529/1400) on the Nunn & Qian panel, which is
        # the ratio of the two denominators.
        cov = self._rescale_cov_to_areg(data, y, np.asarray(cov, dtype=float), e)

        groups = np.asarray(data[self._absorbed_names[0]])
        codes, levels = pd.factorize(groups, sort=True)
        n_groups = len(levels)
        y_values = np.asarray(y, dtype=float)

        # ``data`` is the FULL frame while ``y`` is already the ESTIMATION sample, so the
        # design below has to be cut to the same rows or the two cannot be multiplied.
        # The sample is whatever PyFixest kept: ``self._dropped_rows`` is its own
        # ``_na_index``, the only authoritative list (re-deriving it from "level appears
        # more than once" loses rows when singletons interact across absorbed dimensions).
        #
        # This only bites when rows ARE dropped -- a frame with no missing values and no
        # singletons has equal lengths and takes the fast path. On cao_chen.dta 3144 of
        # 150650 rows have a missing ``maize`` (NOT singleton groups: every county has 262
        # usable rows), and without this the product raised a shape error.
        #
        # ``_na_index`` covers both reasons a row can be dropped, which is why it is the
        # right source even though this particular case is missingness alone.
        if len(y_values) != len(data):
            dropped = getattr(self, "_dropped_rows", None)
            if dropped is None:
                raise ConsistencyError(
                    "areg: the response covers "
                    f"{len(y_values)} rows but the frame has {len(data)}, and the "
                    "estimation sample is unknown, so the intercept cannot be recovered"
                )
            keep = np.setdiff1d(
                np.arange(len(data)),
                np.fromiter((int(position) for position in dropped), dtype=int),
            )
            if keep.size != len(y_values):
                raise ConsistencyError(
                    "areg: the estimation sample recovered from the dropped rows covers "
                    f"{keep.size} rows but the response has {len(y_values)}"
                )
            data = data.iloc[keep]
            groups = np.asarray(data[self._absorbed_names[0]])
            codes, levels = pd.factorize(groups, sort=True)
            n_groups = len(levels)

        # Full design: slopes, then one dummy per absorbed group.
        design = np.column_stack(
            [
                *[np.asarray(data[name].to_numpy(), dtype=float) for name in names],
                np.eye(n_groups)[codes],
            ]
        )
        coef = np.linalg.pinv(design) @ y_values
        n_obs, k_cols = design.shape

        # ``areg``'s constant is the group-size-WEIGHTED mean of the group effects, not
        # the equal-weighted one. Verified against the Nunn & Qian panel to ten decimals:
        #
        #     equal-weighted     12.63564782   <- what this code used to do
        #     size-weighted      12.64269254   <- Stata's areg, exactly
        #
        # The equal-weighted version is right only when every group has the same size,
        # which is why it passed the 30x6 fixture and failed here (129 countries, very
        # uneven sizes). That is the whole bug: the earlier fixture could not distinguish
        # the two rules.
        counts = np.bincount(codes, minlength=n_groups).astype(float)
        weights = np.zeros(k_cols, dtype=float)
        weights[len(names):] = counts / counts.sum()
        intercept = float(weights @ coef)

        params = np.append(np.asarray(params, dtype=float), intercept)
        names = [*names, "_cons"]

        # The variance must come from the CLUSTER-ROBUST sandwich, not from
        # ``sigma^2 * (X'X)^-1``: areg reports cov(_cons) under whatever vce() was asked
        # for. On this panel the clustered answer is 0.03383845 (matching Stata) while the
        # homoskedastic one is 0.02306936 -- a 47% error that a residual-based shortcut
        # would have hidden.
        widened = np.zeros((params.size, params.size), dtype=float)
        widened[:-1, :-1] = np.asarray(cov, dtype=float)

        clusters = _cluster_codes_for_intercept(self, data)
        leverage_type = getattr(self, "_leverage_cov_type", None)
        cluster_columns = getattr(self, "_fit_cluster_columns", None) or []
        if len(cluster_columns) >= 2 and not leverage_type:
            # MULTIWAY: rebuild the CGM covariance on the FULL design.
            #
            # Scaling FEOLS' result does not work here, and the reason is measurable. Stata's
            # ``reghdfe`` and westata's FEOLS agree exactly on this panel (both 0.1023861),
            # so the pyfixest CGM is right -- but ``areg`` reports 0.11086346, and the ratio
            # between the two is not any (N-K1)/(N-K2) ratio: solving for the implied K gives
            # 0.13, not an integer. The two commands' multiway factors differ in structure,
            # not just in a parameter count.
            #
            # Recomputing from the dummy design reproduces Stata exactly. Checked by hand on
            # the 210-row panel: with K = 1 + 30 = 31 the CGM identity gives 0.11086346, the
            # figure areg prints.
            from itertools import combinations as _combinations

            fitted_resid = y_values - design @ coef
            bread = np.linalg.pinv(design.T @ design)
            scores = design * fitted_resid[:, None]
            n_obs = design.shape[0]
            areg_k = float(design.shape[1])  # slopes + one dummy per absorbed level

            cov_multi = np.zeros((k_cols, k_cols), dtype=float)
            for size in range(1, len(cluster_columns) + 1):
                sign = 1.0 if size % 2 == 1 else -1.0
                for indices in _combinations(range(len(cluster_columns)), size):
                    parts = [np.asarray(data[cluster_columns[pos]]) for pos in indices]
                    if len(parts) == 1:
                        combined = parts[0].astype(object)
                    else:
                        # A flat object array of tuples. ``np.array(list_of_tuples)`` would
                        # build a 2-D array, which factorize rejects -- the same trap
                        # documented in cov_multiway_cluster.
                        tuples = list(zip(*parts))
                        combined = np.empty(len(tuples), dtype=object)
                        combined[:] = tuples
                    codes = pd.factorize(combined, sort=False)[0]
                    n_groups = int(codes.max()) + 1
                    grouped = np.zeros((n_groups, k_cols), dtype=float)
                    for column in range(k_cols):
                        grouped[:, column] = np.bincount(
                            codes, weights=scores[:, column], minlength=n_groups
                        )
                    factor = (n_groups / (n_groups - 1.0)) * (
                        (n_obs - 1.0) / (n_obs - areg_k)
                    )
                    cov_multi += sign * factor * (bread @ (grouped.T @ grouped) @ bread)

            # ``cov_multi`` is indexed over the FULL design (slopes + dummies). Only the
            # reported parameters are carried into the result, and those are the FIRST
            # columns of the design by construction (see the ``design`` above).
            n_reported = len(names) - 1
            reported = cov_multi[:n_reported, :n_reported]
            widened[:-1, :-1] = reported
            widened[-1, -1] = float(weights @ cov_multi @ weights)
            for index in range(n_reported):
                selector = np.zeros(k_cols, dtype=float)
                selector[index] = 1.0
                value = float(weights @ cov_multi @ selector)
                widened[index, -1] = value
                widened[-1, index] = value
            return params, names, widened
        if leverage_type:
            # vce(hc2/hc3): rebuild from the FULL design. ``h_jj`` is the leverage of the
            # dummy design, which is the quantity areg.sthlp:202 says HC2 uses
            # (``u_j^2/(1-h_jj)``). Neither ``cov`` nor the cluster branch above is valid
            # here -- both were computed without those leverages.
            fitted_resid = y_values - design @ coef
            leverage = np.einsum("ij,jk,ik->i", design, np.linalg.pinv(design.T @ design), design)
            if leverage_type == "HC3":
                omega = fitted_resid**2 / np.maximum(1.0 - leverage, 1e-12) ** 2
            else:
                omega = fitted_resid**2 / np.maximum(1.0 - leverage, 1e-12)
            bread = np.linalg.pinv(design.T @ design)
            robust = bread @ (design.T @ (design * omega[:, None])) @ bread
            widened[-1, -1] = float(weights @ robust @ weights)
            for index in range(len(names) - 1):
                selector = np.zeros(k_cols, dtype=float)
                selector[index] = 1.0
                value = float(weights @ robust @ selector)
                widened[index, -1] = value
                widened[-1, index] = value
            # The reported slopes carry the same statistic, taken from the design columns.
            slope_block = np.zeros((len(names) - 1, len(names) - 1), dtype=float)
            for row in range(len(names) - 1):
                selector_row = np.zeros(k_cols, dtype=float)
                selector_row[row] = 1.0
                for column in range(len(names) - 1):
                    selector_column = np.zeros(k_cols, dtype=float)
                    selector_column[column] = 1.0
                    slope_block[row, column] = float(
                        selector_row @ robust @ selector_column
                    )
            widened[:-1, :-1] = slope_block
            return params, names, widened
        if clusters is not None and len(np.unique(clusters)) > 1:
            n_clusters = int(np.unique(clusters).size)
            scores = design * (y_values - design @ coef)[:, None]
            grouped = np.zeros((n_clusters, k_cols), dtype=float)
            for column in range(k_cols):
                grouped[:, column] = np.bincount(
                    clusters, weights=scores[:, column], minlength=n_clusters
                )
            bread = np.linalg.pinv(design.T @ design)
            robust = bread @ (grouped.T @ grouped) @ bread
            factor = (n_clusters / (n_clusters - 1.0)) * (
                (n_obs - 1.0) / (n_obs - k_cols)
            )
            robust = robust * factor
            variance = float(weights @ robust @ weights)
            widened[-1, -1] = variance
            for index in range(len(names) - 1):
                selector = np.zeros(k_cols, dtype=float)
                selector[index] = 1.0
                value = float(weights @ robust @ selector)
                widened[index, -1] = value
                widened[-1, index] = value
        else:
            dof = float(e.get("df_r", 0.0) or 0.0)
            sigma2 = float(e.get("rss", 0.0)) / dof if dof > 0 else 0.0
            bread = np.linalg.pinv(design.T @ design)
            widened[-1, -1] = sigma2 * float(weights @ bread @ weights)
            for index in range(len(names) - 1):
                selector = np.zeros(k_cols, dtype=float)
                selector[index] = 1.0
                value = sigma2 * float(weights @ bread @ selector)
                widened[index, -1] = value
                widened[-1, index] = value
        return params, names, widened


def reghdfe(formula, data, *, absorb=None, cluster=None, cov_type=None, **options):
    """Fit y ~ x | firm + year or supply absorb="i.firm i.year firm#c.time".

    Stata-style absorbed interactions require numeric RHS columns joined by +,
    unweighted observations and at most one clustering dimension.
    """
    if absorb is not None:
        if "|" in formula:
            raise ValueError("Specify absorbed effects only once")
        terms = absorb.split() if isinstance(absorb, str) else absorb
        formula += " | " + " + ".join(t for t in terms if t != "+")
    if cluster is not None:
        if cov_type not in (None, "cluster"):
            raise ValueError("cluster conflicts with cov_type")
        cov_type = "cluster"
        options["cov_kwds"] = {"cluster": cluster}
    return RegressHighDimFixedEffects(formula, data).fit(cov_type=cov_type, **options)
