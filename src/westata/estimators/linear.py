"""Ordinary least squares, targeting Stata's ``regress``.

The estimation code only computes the point estimates and passes the residual
vector to :mod:`westata.vce`, which owns every small-sample correction.  This
keeps Stata conformance in one place instead of duplicating it per model.
"""

from __future__ import annotations

from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd

from westata.data.weights import normalize_weights
from westata.errors import ConsistencyError, UnsupportedError, WeightError
from westata.formula.factor import build_design
from westata.protocols import SSC
from westata.results.base import StataResults
from westata.vce.cluster import encode_groups
from westata.vce.dispatch import compute_cov


def _rhs_variable_order(formula: str) -> list[str]:
    """Right-hand-side variable names, in the order the formula writes them.

    ``"mpg ~ weight + foreign"`` returns ``["weight", "foreign"]``.  Only plain
    names are extracted: ``C(g)``, ``I(x**2)``, ``np.log(x)`` and interaction
    terms are skipped, because there is no Stata-side name to match them to and
    guessing one would be worse than leaving them out.

    Stata keeps the written order in ``e(b)`` and appends ``_cons``; patsy
    alphabetises, which is why the order has to be captured here rather than read
    off the design matrix.
    """

    if "~" not in formula:
        return []
    rhs = formula.split("~", 1)[1]
    # Drop the "0"/"1" intercept markers and split on +.
    order: list[str] = []
    for raw in rhs.replace("-", "+").split("+"):
        token = raw.strip()
        if not token or token in ("0", "1"):
            continue
        # Only bare identifiers are usable; anything with parentheses, brackets
        # or operators has a different (or no) Stata name.
        if not token.replace("_", "").isalnum():
            continue
        order.append(token)
    # De-duplicate while keeping order: ``x + x`` is one term.
    seen: set[str] = set()
    unique: list[str] = []
    for token in order:
        if token not in seen:
            seen.add(token)
            unique.append(token)
    return unique


def _stata_vce_label(cov_type: Any, *, ml: bool = False) -> str:
    """Map this package's ``cov_type`` onto Stata's ``e(vce)`` spelling (LOWERCASE).

    ``regress.ado:48-78`` sets the macro from the ``vce()`` request, defaulting to ``ols``::

        local vce = cond("`r(vce)'" != "", "`r(vce)'", "ols")
        local vce cluster

    The internal names differ -- this package uses statsmodels' ``HC1``/``nonrobust`` --
    so the translation is explicit rather than a passthrough, which would put a token
    like ``nonrobust`` where Stata prints ``ols``.

    ``ml=True`` selects the MAXIMUM-LIKELIHOOD default instead: the ML estimators report
    ``oim`` (observed information matrix), not ``ols``.  ``arch.ado:1470-1474`` shows the
    pair together::

        if "`e(vcetype)'" == "Robust" { ... }
        else { ... est local vcetype "OIM" }
    """

    normalized = str(cov_type or "").strip().lower()
    if normalized == "nonrobust":
        return "oim" if ml else "ols"
    mapping = {
        "ols": "ols",
        "oim": "oim",
        "hc0": "hc0",
        # Stata has NO ``vce(hc1)``: the option is ``vce(robust)``, and that is the
        # estimator this package calls HC1. Verified: ``regress, vce(hc1)`` is rejected
        # outright, ``vce(robust)`` sets e(vce)="robust", while ``vce(hc2)`` sets
        # e(vce)="hc2" and e(vcetype)="Robust HC2". Reporting "hc1" put a token in
        # e(vce) that Stata can never produce.
        "hc1": "robust",
        "hc2": "hc2",
        "hc3": "hc3",
        "robust": "robust",
        "cluster": "cluster",
        "hac": "hac",
        "newey": "hac",
    }
    return mapping.get(normalized, normalized)


def _stata_vcetype_label(cov_type: Any, *, ml: bool = False) -> str:
    """Stata's ``e(vcetype)`` -- the DISPLAY title, capitalised and sometimes two words.

    This is a different string from ``e(vce)``, and the difference is load-bearing in
    Stata's own code: ``arch.ado:1470`` and ``archlm.ado:16`` both branch on

        if "`e(vcetype)'" == "Robust" { ... }

    while ``e(vce)`` holds the lowercase option token.  The non-robust case differs by
    family: ``ols`` for linear least squares, ``OIM`` for maximum likelihood
    (``arch.ado:1474``/``arima.ado:741``: ``est local vcetype "OIM"``).

    The HC forms are TWO WORDS, taken verbatim from ``didregress.ado:477`` and
    ``nl.ado:1115-1119``::

        ereturn local vcetype "Robust HC2"

    so a naive ``token.capitalize()`` produces ``"Hc2"`` and would not match.
    """

    token = _stata_vce_label(cov_type, ml=ml)
    if token == "ols":
        # Stata leaves e(vcetype) EMPTY for an ordinary least-squares fit: measured with
        # ``regress y s`` -> e(vce)="ols", e(vcetype)="". Returning "Ols" invented a value
        # Stata never stores, and it is the string Stata's own code compares against
        # ("Robust") when choosing a display path.
        return ""
    if token == "oim":
        # EMPTY, not "OIM". ``logit y x1`` stores e(vce)="oim" and e(vcetype)="" -- the
        # default information-matrix variance gets no display name, exactly like plain
        # ``regress`` leaves it blank. Returning "OIM" made the ML family look like it
        # carried a robust correction it does not have, and (before OIM was excluded from
        # the robust test) re-cased every ML table header.
        return ""
    if token in ("hc0", "hc1", "hc2", "hc3"):
        return f"Robust {token.upper()}"
    if token == "cluster":
        # ``vce(cluster g)`` stores e(vcetype)="Robust", NOT "Cluster". Measured:
        #
        #   regress y s, vce(cluster g)
        #     e(vce)="cluster"  e(vcetype)="Robust"
        #
        # The macro names the ESTIMATOR FAMILY (which table header to draw), not the
        # option: the clustered table is labelled "Robust" above the column header, and
        # the cluster count appears on its own line instead.
        return "Robust"
    return token[:1].upper() + token[1:]


def _cluster_dimension_columns(groups: Any) -> list[Any]:
    """Split cluster labels into per-dimension vectors (one entry for a one-way spec).

    Mirrors ``westata.vce.dispatch._cluster_dimensions`` for the reporting side: a
    two-column DataFrame or an ``(n, 2)`` array is multiway, anything else is a single
    dimension.
    """

    if isinstance(groups, pd.DataFrame):
        if groups.shape[1] >= 2:
            return [groups.iloc[:, index].to_numpy() for index in range(groups.shape[1])]
        return [groups.iloc[:, 0].to_numpy()]
    array = np.asarray(groups)
    if array.ndim == 2 and array.shape[1] >= 2:
        return [array[:, index] for index in range(array.shape[1])]
    return [array]


def _cluster_dimension_labels(groups: Any, n_dimensions: int) -> list[str]:
    """Names for the clustering dimensions, as ``clustertable`` prints them.

    A DataFrame carries its column names and those are what Stata shows (``a``, ``b``).
    A bare array carries none, so positional placeholders are used rather than inventing
    names that would look authoritative but be wrong.
    """

    if isinstance(groups, pd.DataFrame) and groups.shape[1] >= n_dimensions:
        return [str(name) for name in groups.columns[:n_dimensions]]
    # A Series knows its own name -- ``df["g"]`` carries "g". Using it lets the clustered
    # output say "in g", as Stata does; falling back to a placeholder printed "in group",
    # which is a name the caller never wrote.
    if isinstance(groups, pd.Series) and groups.name and n_dimensions == 1:
        return [str(groups.name)]
    if n_dimensions == 1:
        return ["group"]
    return [f"dim{index + 1}" for index in range(n_dimensions)]


def _resolve_weight_column(weights: Any, data: pd.DataFrame) -> Any:
    """Turn ``weights="colname"`` into the column's values; pass anything else through.

    ``statsmodels.formula.api`` accepts a column NAME here, and that is not a convenience
    detail: it is what makes its missing-value handling transparent, because the weights
    become one more column of the frame and are filtered with everything else. An array
    forces the caller to replicate the row-dropping themselves.

    A string that is NOT a column is an error rather than a silent array of one element --
    guessing would produce a confusing length failure later.
    """

    if isinstance(weights, str):
        if weights not in data.columns:
            raise WeightError(
                f"weights={weights!r} looks like a column name but the data have no such "
                f"column; available: {list(data.columns)[:12]}"
            )
        return data[weights].to_numpy(dtype=float)
    return weights


def _slice_weights_to_sample(weights: Any, kept_index: Any, n_rows: int) -> Any:
    """Restrict a weight vector to the rows the formula kept.

    Accepts either a full-length vector aligned with ``data`` (the API's documented form)
    or one already restricted to the estimation sample, so a caller who pre-sliced by hand
    keeps working.

    A length that is neither is refused with BOTH numbers and the reason, because the
    original error ("weights have 722 entries but the data have 675 rows") described a
    symptom while pointing at the caller's data.
    """

    values = np.asarray(weights, dtype=float).reshape(-1)
    kept = np.asarray(kept_index, dtype=int)
    if values.shape[0] == kept.shape[0]:
        return values
    if values.shape[0] == n_rows:
        return values[kept]
    raise WeightError(
        f"weights have {values.shape[0]} entries; expected {n_rows} (one per row of the "
        f"data) or {kept.shape[0]} (one per estimation-sample row). The formula drops rows "
        "with missing values, which is why the estimation sample can be shorter than the "
        "frame."
    )


def _wald_f(params: np.ndarray, cov: np.ndarray, tested: Sequence[int]) -> float:
    """Return ``b' V^-1 b / q`` over the ``tested`` coefficients.

    This is Stata's ``e(F)`` for ``regress``: the Wald statistic built from the
    covariance matrix that the model actually reports, divided by the number of
    tested coefficients (``[R] regress``, "Methods and formulas").  It reduces
    to the textbook ``(R2/q)/((1-R2)/(N-K))`` only when the covariance is the
    nonrobust one; under ``vce(robust)``/``vce(cluster)`` Stata reports the
    robust Wald version instead, so the classic formula would be the wrong
    number there.
    """

    idx = np.asarray(list(tested), dtype=int)
    b = np.asarray(params, dtype=float)[idx]
    V = np.asarray(cov, dtype=float)[np.ix_(idx, idx)]
    df_m = int(idx.size)
    if df_m == 0 or b.size == 0:
        return float("nan")
    try:
        return float(b @ np.linalg.solve(V, b) / df_m)
    except np.linalg.LinAlgError:
        return float("nan")


class Regress:
    """Ordinary least squares (Stata ``regress``).

    Fits ``y = X b + e`` by weighted least squares and delegates the covariance
    matrix to :func:`westata.vce.dispatch.compute_cov`, so every Stata
    small-sample correction lives in one place.  The reported quantities
    (``e(r2)``, ``e(F)``, ``e(rmse)`` and the ``e(vce)``/``e(vcetype)`` labels)
    follow ``regress.ado`` and ``[R] regress``; use :meth:`from_formula` for a
    patsy formula (which adds the constant and handles missing values the way
    Stata does).

    Parameters
    ----------
    endog : array_like
        Dependent variable, length ``n`` (Stata's ``depvar``).
    exog : array_like
        Design matrix, ``n x k``.  An intercept must be included explicitly
        (a column named ``Intercept``), matching statsmodels semantics; Stata's
        ``regress`` adds a constant unless ``noconstant`` is requested, so use
        :meth:`from_formula` for that convenience.
    weights : array_like, optional
        Stata observation weights, one per row (Stata ``[fweight=w]`` etc.).
    weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
        Required whenever ``weights`` is given; Stata never guesses the type.
        Enum source: ``westata.data.weights.WEIGHT_TYPES``.  ``pweight`` implies
        ``vce(robust)`` (Stata ``[U] 20.24``).
    param_names : sequence of str, optional
        Names for the ``k`` columns of ``exog``; defaults to ``x0, x1, ...``.

    Attributes
    ----------
    The following are fields of the :class:`~westata.results.base.StataResults`
    returned by :meth:`fit` (this fitter itself keeps only private state).
    params : ndarray
        Estimated coefficients, in ``exog`` column order.
    bse : ndarray
        Standard errors from the requested covariance estimator.
    pvalues : ndarray
        Two-sided t/F p-values for each coefficient.
    e : dict
        Stata's ``e()`` block, including ``N``, ``r2``, ``F``, ``rmse``, ``vce``,
        ``df_m``/``df_r``; ``pvalues``/``bse`` mirror the coefficient table.
    resid, fittedvalues : ndarray
        Residuals and fitted values on the estimation sample.

    See Also
    --------
    fit : Estimate the model and return the result object.
    from_formula : Build a model from a patsy formula.

    Notes
    -----
    Mirrors Stata's ``regress`` (``regress.ado`` / ``[R] regress``).  Degenerate
    designs are handled as Stata handles them: collinear columns are zeroed and
    reported as "omitted" rather than refused.  All reported statistics and
    ``e()`` scalars were measured against captured StataNow 19.5 output (e.g.
    ``e(r2)``, ``e(F)`` and weighted VCEs agree to the printed digits); see
    ``tests/conformance`` fixtures.  ``e(aic)``/``e(bic)`` are westata
    conveniences on the Gaussian-deviance scale, not Stata values.

    Examples
    --------
    Pseudocode (not executed)::

        model = Regress.from_formula("mpg ~ weight + foreign", auto).fit()
        model.params, model.bse, model.e["r2"]   # Stata: regress mpg weight foreign
    """

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        weights: Any = None,
        weight_type: str | None = None,
        param_names: Sequence[str] | None = None,
    ) -> None:
        self._y = np.asarray(endog, dtype=float).ravel()
        X = np.asarray(exog, dtype=float)
        if X.ndim == 1:
            X = X.reshape(-1, 1)
        self._X = X
        self._param_names = (
            list(param_names) if param_names is not None else [f"x{i}" for i in range(X.shape[1])]
        )
        if len(self._param_names) != X.shape[1]:
            raise ValueError(
                f"param_names has {len(self._param_names)} entries but exog has "
                f"{X.shape[1]} columns"
            )
        if self._X.shape[0] != self._y.shape[0]:
            raise ValueError(
                f"endog has {self._y.shape[0]} rows but exog has {self._X.shape[0]} rows"
            )
        self._weight_spec = None
        #: Raw (un-normalised) ``sum(w)``: Stata's ``e(sum_w)``.  ``aweight`` and
        #: ``pweight`` are normalised to sum to ``N`` for estimation, so the
        #: normalized vector cannot be used to recover this scalar.
        self._raw_weight_sum = float(self._X.shape[0])
        #: Estimation-sample covariates, retained for margins(over=...).
        self._model_data: pd.DataFrame | None = None
        #: Response column name (``e(depvar)``), filled by ``from_formula``.
        self._response_name: str | None = None
        if weights is not None:
            if weight_type is None:
                raise WeightError(
                    "weights were supplied without weight_type; specify one of "
                    "'fweight', 'aweight', 'pweight', 'iweight' (Stata never "
                    "guesses the weight type)"
                )
            spec = normalize_weights(weights, weight_type)
            if spec.weights.shape[0] != self._X.shape[0]:
                raise WeightError(
                    f"weights have {spec.weights.shape[0]} entries but the data "
                    f"have {self._X.shape[0]} rows"
                )
            self._weight_spec = spec
            # ``e(sum_w)`` counts only the SURVIVING weights. Stata prints
            # "(sum of wgt is 100.3892784641447)" for `[aw=1/lntc]` on nerlove.dta; summing the raw
            # vector including the 21 negatives gives -183.19, which is a different number and was
            # being reported.
            _raw = np.asarray(weights, dtype=float)
            if spec.kept is not None and spec.kept.shape[0] == _raw.shape[0]:
                _raw = _raw[spec.kept]
            self._raw_weight_sum = float(_raw.sum())
        elif weight_type is not None:
            raise WeightError("weight_type was supplied without weights")

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        weights: Any = None,
        weight_type: str | None = None,
        subset: Any = None,
    ) -> "Regress":
        """Build a model from a patsy-style formula (Stata ``regress``).

        Stata command: ``regress depvar indepvars [if] [in] [weight]``.  The
        formula's left-hand side is the ``depvar``; the right-hand side names
        the ``indepvars`` (``C(g)``/factor syntax maps to Stata's ``i.g``).
        Option mapping: ``data=`` is the estimation frame; ``weights="col"``
        reads the weight column from that frame (Stata ``[weight=col]``);
        ``subset=`` restricts the sample (Stata ``if``/``in``); ``weight_type=``
        supplies Stata's weight prefix.

        Rows with missing values in ANY variable the formula touches are
        dropped before estimation -- exactly Stata's listwise deletion.  The
        retained rows keep their original index labels so a residual can be
        matched back to its observation (Stata's ``e(sample)``).  ``weights``
        follows that sample: a column name is read from ``data`` and a vector
        aligned with ``data`` is sliced by the rows the formula kept.

        Parameters
        ----------
        formula : str
            Patsy formula, e.g. ``"mpg ~ weight + C(foreign)"``.
        data : pandas.DataFrame
            Frame holding the response, regressors and (optionally) weights.
        weights : str or array_like, optional
            A column name of ``data`` or a vector with one entry per row; it is
            sliced to the estimation sample automatically.
        weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
            Stata weight type; required if ``weights`` is given.  Enum source:
            ``westata.data.weights.WEIGHT_TYPES``.
        subset : array_like of bool, optional
            Rows of ``data`` to retain (Stata ``if``/``in``).

        Returns
        -------
        Regress
            A model whose :meth:`fit` produces a
            :class:`~westata.results.base.StataResults` with ``params``/``bse``/
            ``pvalues`` and the ``e()`` block.

        Raises
        ------
        TypeError
            If ``data`` is not a :class:`pandas.DataFrame`.
        WeightError
            If ``weights`` is a name absent from ``data``, a misaligned vector,
            or supplied without a valid ``weight_type``.
        UnsupportedError
            If the left-hand side of ``formula`` is not a plain column name.

        See Also
        --------
        fit : Estimate the constructed model.

        Notes
        -----
        Mirrors Stata's ``regress`` listwise deletion and ``e(sample)``
        behaviour (``regress.ado`` / ``[R] regress``).  The retained row labels
        are preserved so ``predict``/``estat`` output can be aligned with the
        original observations, as Stata's ``e(sample)`` does.  Coefficient and
        weight handling are measured against captured StataNow 19.5 output.

        Examples
        --------
        Pseudocode (not executed)::

            model = Regress.from_formula(
                "mpg ~ weight + foreign", auto, weights="w", weight_type="aweight"
            )
            model.fit()   # Stata: regress mpg weight foreign [aw=w]
        """

        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if subset is not None:
            data = data.loc[subset]
        # Positional alignment: patsy's kept_index is only safe to use with
        # .loc when the index is unique, so normalise it to a RangeIndex.
        #
        # THE CALLER'S LABELS ARE KEPT ASIDE FIRST. Resetting is necessary for patsy, but it renumbers the rows and
        # destroys the only link from a residual back to the row it came from -- which is what Stata's e(sample) exists
        # to preserve. `_original_index` is used when the estimation frame is recorded below.
        _original_index = data.index
        data = data.reset_index(drop=True)

        # Resolve a weight COLUMN NAME before the design is built, so the name is read from
        # the same frame the formula is evaluated on. Doing it afterwards would read from a
        # frame whose index the caller no longer recognises.
        weights = _resolve_weight_column(weights, data)

        X, names, kept_index = build_design(formula, data)

        lhs = formula.split("~", 1)[0].strip()
        if lhs not in data.columns:
            raise UnsupportedError(
                "P0 only supports a plain column name on the left-hand side; "
                f"got {lhs!r}"
            )
        y = data.loc[kept_index, lhs].to_numpy(dtype=float)

        # THE WEIGHTS FOLLOW THE ESTIMATION SAMPLE. ``kept_index`` are positions in
        # ``data`` (a RangeIndex after the reset above), so the same slice selects the
        # matching weights. Passing the vector through untouched made the constructor's
        # length check fail for every caller whose formula dropped a row -- the single most
        # common situation with real data, and the error pointed at the caller's data
        # rather than at this line.
        if weights is not None:
            weights = _slice_weights_to_sample(weights, kept_index, len(data))

        model = cls(y, X, weights=weights, weight_type=weight_type, param_names=names)
        # KEEP THE CALLER'S INDEX. This used to end with .reset_index(drop=True), which renumbered the retained rows
        # 0..n-1 and destroyed the only link between a residual and the row it came from.
        #
        # MEASURED: a 100-row frame labelled r0..r99 with the response removed on r0/r1/r2 gives nobs = 97, resid length
        # 97, and model_data.index [0, 1, 2] -- so a caller holding that frame could not tell WHICH 97 rows were used.
        # That is the problem Stata's e(sample) exists to solve: a 0/1 vector marking the estimation sample so that
        # predict/estat/outreg2 can line their output up with the original rows.
        #
        # With the index preserved, model_data.index IS that alignment: it names the retained rows directly, and
        # resid[i] corresponds to model_data.index[i]. A non-RangeIndex frame exposes this; a default-index frame looked
        # fine either way, which is why the defect went unnoticed.
        # `kept_index` ARE POSITIONS (see line 394, which indexes the response with them), so .iloc is the correct
        # accessor here: .loc would treat them as LABELS and, on a string-indexed frame, silently select by integer
        # position anyway while dropping the labels. With .iloc the retained rows keep their original index values.
        _kept_positions = np.asarray(kept_index, dtype=int)
        _frame = data.iloc[_kept_positions].copy()
        # PUT THE CALLER'S LABELS BACK, so model_data.index names the retained rows and resid[i] lines up with it.
        _frame.index = _original_index[_kept_positions]
        model._model_data = _frame
        #: The response column's name, which Stata reports as ``e(depvar)`` and
        #: which ``estat summarize`` lists first.  Recorded here because the
        #: result object otherwise has no way to recover it.
        model._response_name = str(lhs)
        #: The right-hand-side variable names in the order the FORMULA listed
        #: them.  patsy alphabetises its design columns, so ``weight + foreign``
        #: becomes ``[Intercept, foreign, weight]``; Stata keeps the written order
        #: and puts ``_cons`` last.  Without this the original order is
        #: unrecoverable, and ``stata_params`` would report the wrong sequence.
        model._formula_rhs_order = _rhs_variable_order(formula)
        return model

    # ------------------------------------------------------------------ fit
    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: SSC | None = None,
        level: float | None = None,
        beta_requested: bool = False,
        tsscons: bool = False,
        mse1: bool = False,
    ) -> StataResults:
        """Estimate an OLS model and return a Stata-conformant result (``regress``).

        Stata command: ``regress depvar indepvars [, vce() level() beta tsscons]``.
        Option mapping: ``cov_type=`` is Stata's ``vce()``; ``ssc=`` carries the
        small-sample corrections; ``level=`` is Stata's ``level()``;
        ``beta_requested=True`` is Stata's ``beta``; ``tsscons=True`` is Stata's
        ``tsscons``; ``mse1=True`` is Stata's ``mse1``; ``cov_kwds`` supplies
        ``vce(cluster id)`` labels (``{'groups': labels}``) and resampling
        options.

        Parameters
        ----------
        cov_type : {'nonrobust', 'HC0', 'HC1', 'HC2', 'HC3', 'cluster', 'HAC', 'robust', 'bootstrap', 'jackknife'} or None, optional
            Stata ``vce()``.  ``None`` selects Stata's default: ``"nonrobust"``
            (``vce(ols)``) for unweighted/aw/fw/iw OLS, ``"HC1"`` when the model
            carries ``pweight`` (Stata ``[pw=w]`` implies ``vce(robust)``).
            ``'robust'`` is an alias resolved to ``HC1`` for ``regress``
            (Stata ``vce(robust)``); ``'bootstrap'``/``'jackknife'`` substitute a
            resampled covariance.  Enum source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES`` (plus the two resampling
            spellings).  Passing ``"nonrobust"`` for a pweighted model raises
            :class:`ConsistencyError`, as Stata cannot express it.
        cov_kwds : mapping, optional
            Estimator keywords: ``{'groups': labels}`` (aliases ``'clusters'``
            and ``'cluster'``) for ``vce(cluster id)``; ``reps``/``seed`` for
            ``vce(bootstrap)``; ``maxlags`` for ``vce(hac)``.
        ssc : SSC or None, optional
            Stata small-sample settings; ``None`` uses Stata's defaults
            (``SSC(adj=True, cluster_adj=True)``).
        level : float or None, optional
            Confidence level for the table (Stata ``level()``); ``None`` uses
            Stata's default of 95.
        beta_requested : bool, default=False
            Stata's ``beta``: also attach standardised coefficients on
            ``result.beta``/``result.beta_names``; ``e(b)`` is unchanged.
        tsscons : bool, default=False
            Stata's ``tsscons``: force the centred total sum of squares for a
            ``noconstant`` model (it has no effect with a constant).
        mse1 : bool, default=False
            Stata's ``mse1``: fix the mean square error (hence ``e(rmse)``) at 1.

        Returns
        -------
        StataResults
            Carries ``params``, ``bse``, ``pvalues``, ``conf_int()``, ``resid``,
            ``fittedvalues``, ``cov_type`` and the Stata ``e()`` block with
            ``N``, ``r2``, ``r2_a``, ``F``, ``rmse``, ``df_m``/``df_r``, ``vce``/
            ``vcetype``, and ``rank`` (``N_clust`` for clustered fits).

        Raises
        ------
        ConsistencyError
            No observations remain after listwise deletion, the model is not
            identified, or a nonrobust VCE is requested for a pweighted fit
            (Stata ``r(2000)``/``r(459)`` equivalents).
        UnsupportedError
            ``vce(bootstrap/jackknife)`` with collinear regressors or without an
            estimation frame.
        WeightError
            Weights were supplied without a valid ``weight_type``.

        See Also
        --------
        Regress : The model constructor and its parameters.
        from_formula : Build the model from a patsy formula.

        Notes
        -----
        Mirrors Stata's ``regress`` (``regress.ado`` / ``[R] regress``).  The
        reported covariance is built by :func:`westata.vce.dispatch.compute_cov`
        so every small-sample correction lives in one place; results (including
        ``e(r2)``, ``e(F)``, ``e(rmse)`` and robust/clustered VCEs) are measured
        against captured StataNow 19.5 output.  Collinear columns are omitted
        rather than refused, as Stata does.

        Examples
        --------
        Pseudocode (not executed)::

            res = Regress.from_formula("mpg ~ weight + foreign", auto).fit(cov_type="HC1")
            res.params, res.bse, res.e["r2"]   # Stata: regress mpg weight foreign, vce(robust)
        """

        X, y = self._X, self._y
        # A NEGATIVE WEIGHT REMOVES ITS OBSERVATION, as Stata does for aweight/pweight -- and the
        # rows must go BEFORE the design is used, so the weight vector and the matrix stay
        # aligned. `[aw=1/lntc]` on nerlove.dta is the motivating case: lntc spans -2.501 to
        # 4.9375, so 21 of 145 observations carry a negative weight and Stata reports e(N) = 124.
        _weight_kept = getattr(self._weight_spec, "kept", None)
        if _weight_kept is not None and _weight_kept.shape[0] == X.shape[0]:
            X, y = X[_weight_kept], y[_weight_kept]
        n, k = X.shape
        if n == 0:
            raise ConsistencyError(
                "regress: no observations remain after listwise deletion"
            )
        if n <= k:
            raise ConsistencyError(
                f"regress: {n} observations but {k} parameters; "
                "the model is not identified"
            )

        rank = int(np.linalg.matrix_rank(X))
        # STATA OMITS COLLINEAR COLUMNS INSTEAD OF REFUSING THE MODEL.  ``regress`` reports
        # "note: <name> omitted because of collinearity", keeps the column in ``e(b)`` with a
        # coefficient of 0, and counts it out of ``e(df_m)``/``e(rank)``:
        #
        #     . regress y a b combo          (combo == a + b exactly)
        #     note: b omitted because of collinearity.
        #     y | Coef. ... a .7984217   /  b 0 (omitted)  /  combo -.3104949
        #     e(df_m) = 2   e(rank) = 3
        #
        # and the SAME column is dropped when the order is reversed, so the choice does not
        # follow the caller's order.  This used to raise ConsistencyError, which made a fit
        # Stata answers happily unusable here -- and, through ``estat ovtest``, turned an
        # ordinary specification into an error instead of a number.
        #
        # Which column goes: the one whose removal leaves the best-conditioned basis, which
        # is what the pivoted QR below ranks for (see ``ovtest._pivoted_dependent`` for the
        # same mechanism inside Stata's sweep).  A single column is dropped at a time and the
        # choice re-evaluated, so a design with several redundancies loses exactly as many
        # columns as Stata's sweep does.
        collinear: list[int] = []
        if rank < k:
            keep = list(range(k))
            while len(keep) > rank:
                block = X[:, keep]
                # Sweep the Gram matrix in COLUMN ORDER, which is Stata's behaviour with its
                # internal reordering turned off (``set tol r 0``, documented by StataCorp's
                # Ken Higbee on Statalist 2004-05/msg00057: "the right most colinear vars will
                # be dropped before those further to the left").  Sweeping in order and
                # dropping the pivot that collapses reproduces that rule exactly -- verified
                # on ``combo == a + b``, where both input orders then agree with Stata's
                # tol-r-0 output.
                #
                # Stata's DEFAULT additionally reorders the columns for numerical stability
                # before sweeping, so it can omit a different member of the same dependency.
                # Reproducing that permuter is not attempted here: the official description
                # says a near tie "may differ from one run to another", so there is no stable
                # target to match.  Any member of the dependency is a valid solution, and the
                # fitted values are identical whichever one is zeroed.
                gram = block.T @ block
                sweep = gram.copy()
                collapsed = -1
                for position in range(len(keep)):
                    pivot = sweep[position, position]
                    if abs(pivot) <= 1e-12 * max(abs(gram[position, position]), 1.0):
                        collapsed = position
                        break
                    sweep = sweep - np.outer(sweep[:, position], sweep[position, :]) / pivot
                    sweep[position, :] = -sweep[position, :] / pivot
                    sweep[:, position] = -sweep[:, position] / pivot
                    sweep[position, position] = 1.0 / pivot
                if collapsed < 0:  # pragma: no cover - rank said otherwise
                    break
                keep.pop(collapsed)
            collinear = [index for index in range(k) if index not in set(keep)]
        if rank < k and not collinear:  # pragma: no cover - defensive
            raise ConsistencyError(
                "regress: design matrix is rank deficient "
                f"(rank {rank} < {k} columns); drop collinear regressors"
            )
        #: Columns Stata would label "note: <name> omitted because of collinearity".
        self._collinear_columns: tuple[int, ...] = tuple(collinear)
        _kept_columns = [index for index in range(k) if index not in set(collinear)]

        spec = self._weight_spec
        if spec is None:
            w = np.ones(n, dtype=float)
            effective_n = float(n)
        else:
            w = np.asarray(spec.weights, dtype=float)
            # The rows were already dropped above, so take the matching entries out of the weight
            # vector -- it still has its ORIGINAL length with negative entries zeroed.
            if _weight_kept is not None and _weight_kept.shape[0] == w.shape[0] and w.shape[0] != n:
                w = w[_weight_kept]
            effective_n = float(spec.effective_n)

        # vce(bootstrap) / vce(jackknife) are handled by SUBSTITUTING the covariance after the fit; they are not
        # rows in the canonical cov_type table, because that table describes analytic VCEs.
        _resample_kind: str | None = None
        _requested_cov = "" if cov_type is None else str(cov_type).strip().lower()
        if _requested_cov in ("bootstrap", "jackknife"):
            _resample_kind = _requested_cov
            effective_cov_type = "nonrobust"
        elif cov_type is None:
            effective_cov_type = "HC1" if (spec is not None and spec.implies_robust) else "nonrobust"
        else:
            # Store the CANONICAL spelling, not the caller's alias: `cov_type="robust"` means
            # HC1 for `regress`, and the result should say so rather than echo a word that other
            # command families map differently.
            #
            # `robust_as="HC1"` is REGRESS's own answer, declared here rather than in the
            # shared alias table.  That table used to carry a global `"ROBUST": "HC1"`, which
            # was right for this family and wrong for the other three (ivregress is HC0, the
            # ML families use n/(n-1), xtreg means cluster) -- so every family had to override
            # it and no single place could answer "what does robust mean here".
            from westata.vce.dispatch import _normalize_cov_type as _canonical

            effective_cov_type = _canonical(str(cov_type), robust_as="HC1")
            if (
                spec is not None
                and spec.implies_robust
                and str(cov_type).strip().lower() == "nonrobust"
            ):
                raise ConsistencyError(
                    "pweight implies vce(robust): Stata's 'regress y x [pw=w]' is "
                    "identical to adding vce(robust), so a nonrobust covariance "
                    "cannot be requested for a pweighted model"
                )

        # Weighted least squares via the square-root transform keeps a single
        # well-conditioned least-squares solve for both weighted and unweighted
        # models and matches Stata's (X'WX)^-1 X'Wy exactly.
        sw = np.sqrt(w)
        Xw = X * sw[:, None]
        yw = y * sw
        # SOLVE ON THE KEPT COLUMNS ONLY and write zeros into the omitted ones, which is what
        # Stata reports ("b | 0 (omitted)").  lstsq on the full rank-deficient design would
        # spread the coefficient across the collinear pair instead of zeroing one of them.
        if _kept_columns and len(_kept_columns) < k:
            kept_beta, *_ = np.linalg.lstsq(Xw[:, _kept_columns], yw, rcond=None)
            beta = np.zeros(k, dtype=float)
            beta[_kept_columns] = kept_beta
        else:
            beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
        resid = y - X @ beta

        # The model's degrees of freedom count the columns actually estimated, as Stata's
        # e(df_m) does: three regressors with one omitted gives e(df_m) = 2.
        _estimated = k - len(collinear)
        # `df_resid` is Stata's e(df_r). For an fweighted fit that counts the EXPANDED sample (220 - 2 = 218
        # on auto.dta), which is also the denominator Stata's nonrobust e(V) uses -- fweight is exactly
        # row expansion, measured: e(V) diag 1126.00/540612.42 equals the `expand w; regress` answer.
        df_resid = effective_n - _estimated
        if df_resid <= 0:
            raise ConsistencyError(
                f"regress: {effective_n:g} effective observations but {k} "
                "parameters; the model is not identified"
            )

        # THE COVARIANCE IS COMPUTED ON THE KEPT COLUMNS ONLY, then placed back into the full
        # k x k shape with zeros for the omitted ones.  Handing compute_cov() the full design
        # would invert a singular X'X through a pseudoinverse and hand the SURVIVING
        # coefficients garbage standard errors -- measured on a two-redundancy design it
        # produced se(a) = nan and se(b) = 4.8e+06 for a fit whose coefficients were right.
        _kept_set = set(_kept_columns)
        _kept_beta_positions = _kept_columns if collinear else list(range(k))
        cov_kept, df_t = compute_cov(
            X[:, _kept_beta_positions] if collinear else X,
            resid,
            cov_type=effective_cov_type,
            cov_kwds=cov_kwds,
            ssc=ssc,
            nobs=n,
            df_resid=df_resid,
            nobs_adj=effective_n,
            weights=None if spec is None else w,
            weight_type=None if spec is None else spec.weight_type,
        )
        if collinear:
            # Zeros for the omitted rows and columns: Stata prints "Std. err. ." for them and
            # they carry no sampling variation.
            cov = np.zeros((k, k), dtype=float)
            cov[np.ix_(_kept_beta_positions, _kept_beta_positions)] = cov_kept
        else:
            cov = cov_kept

        # `vce(bootstrap)` / `vce(jackknife)`: RESAMPLING VCEs. The independent `Bootstrap` and `Jackknife` classes
        # already implement them, so this branch only substitutes the covariance; the coefficients, e() block and
        # summary rendering stay regress's own.
        #
        # MEASURED on StataNow 19.5 (200 rows):
        #
        #   regress y x, vce(jackknife)   se 0.072448 0.071706     (deterministic)
        #   regress y x, vce(bootstrap)   se 0.075365 0.069635     (random -- a second run gave 0.071741 0.075557)
        #
        # Jackknife is deterministic and this package's Jacobknife result matches Stata to every printed digit, so
        # the test can pin it exactly. Bootstrap cannot be pinned (both sides resample), so it is checked for
        # having the right SHAPE and being near the analytic value rather than for exact digits.
        if _resample_kind is not None:
            from westata.estimators.resample import Bootstrap, Jackknife

            _resampler = Bootstrap if _resample_kind == "bootstrap" else Jackknife
            if collinear:
                # The resampler fits its own design and has no concept of an omitted column; refusing keeps the
                # two code paths from silently disagreeing about which parameters exist.
                raise UnsupportedError(
                    f"regress: vce({_resample_kind}) is not supported with collinear regressors; "
                    "drop the redundant column first"
                )
            _frame = self._model_data
            if _frame is None:
                raise UnsupportedError(
                    f"regress: vce({_resample_kind}) needs the estimation frame; fit from "
                    "from_formula() rather than from arrays"
                )
            _resampler_model = _resampler(
                _frame.reset_index(drop=True),
                np.asarray(y, dtype=float),
                np.asarray(X, dtype=float),
                [str(v) for v in self._param_names],
                estimator="regress",
            )
            # `_reps`/`_seed` are set by `from_formula`, not by the constructor. Bootstrap needs both (it resamples
            # and must be reproducible); Jackknife ignores them but reading them is harmless. The defaults match
            # the classes' own documented defaults.
            if _resample_kind == "bootstrap":
                _reps = 1000
                _seed = 0
                if isinstance(cov_kwds, Mapping) and cov_kwds:
                    _reps = int(cov_kwds.get("reps", _reps))
                    _seed = int(cov_kwds.get("seed", _seed))
                _resampler_model._reps = _reps
                _resampler_model._seed = _seed
            _resampled = _resampler_model.fit()
            _resampled_cov = np.asarray(_resampled.cov_params(), dtype=float)
            if _resampled_cov.shape == cov.shape:
                cov = _resampled_cov

        rss = float((w * resid**2).sum())
        ybar = float((w * y).sum() / w.sum())
        has_intercept = any(name == "Intercept" for name in self._param_names)
        if has_intercept:
            # Centred TSS: Stata's e(mss) is the explained sum of squares about
            # the mean, so e(rss) + e(mss) = e(tss) with tss = sum w (y - ybar)^2.
            tss = float((w * (y - ybar) ** 2).sum())
        else:
            # With noconstant Stata does not centre: r2 = 1 - rss/sum(w y^2) and
            # mss = sum(w y^2) - rss.  Verified on auto.dta,
            # ``regress mpg weight foreign, noconstant``: r2 = 0.8576921885397891,
            # mss = 30883.780324940726 (= 36008 - 5124.219675059).
            tss = float((w * y**2).sum())
        # ``tsscons`` FORCES THE CENTRED (deviation) TOTAL SUM OF SQUARES even though the model has no constant.
        # sureg's cousin aside, this is `regress.sthlp:174-178`: "it affects the total sum of squares and all
        # results derived from the total sum of squares", and it "has an effect only when specified with
        # noconstant".
        #
        # MEASURED on StataNow 19.5 (200 rows, y with mean ~5 so the centring is visible):
        #
        #   regress y x, noconstant            rss 5230.7726  mss 76.719669  r2 .01445498  df_m 1  F 2.9187302
        #   regress y x, noconstant tsscons    rss 5230.7726  mss 0          r2 .           df_m 0  F 0
        #
        # WITH NO CONSTANT the model explains nothing about the mean, so the centred explained sum of squares is
        # exactly zero -- which is what makes r2 missing and df_m zero rather than merely small. The coefficients
        # and standard errors are untouched (both rows above share them).
        if tsscons and not has_intercept:
            # ONLY WITH `noconstant`. sureg aside, regress.sthlp:176-177 says it "has an effect only when specified
            # with noconstant" -- and with a constant the TSS is already centred, so forcing it changes nothing.
            # My first version omitted the `not has_intercept` guard and zeroed mss on an ordinary model, which
            # turned `regress y x, tsscons` into a broken fit.
            tss = float((w * (y - ybar) ** 2).sum())
            mss = 0.0
            r2 = float("nan")
        else:
            mss = tss - rss
            r2 = 1.0 - rss / tss if tss > 0 else float("nan")
        # Stata's e(r2_a) = 1 - (1 - r2) * (N - c) / (N - K), where c = 1 when the
        # model has a constant and c = 0 with ``noconstant`` (verified on
        # auto.dta: 0.6532015851691599 and, for ``regress mpg weight foreign,
        # noconstant``, 0.8537391937770055 = 1 - (1-0.8576921885397891)*74/72).
        r2_adj = (
            1.0 - (1.0 - r2) * (effective_n - (1.0 if has_intercept else 0.0)) / df_resid
            if np.isfinite(r2)
            else float("nan")
        )
        sigma2 = rss / df_resid
        rmse = float(np.sqrt(sigma2))
        llf = float(
            -0.5 * effective_n * (np.log(2 * np.pi) + np.log(rss / effective_n) + 1.0)
        )
        # Stata's e(ll_0) is the same Gaussian likelihood for the intercept-only
        # model, i.e. with sigma^2_0 = TSS/N.  Verified on auto.dta for
        # nonrobust, vce(robust), vce(cluster), pweight and fweight (all 0.0
        # relative).  ``noconstant`` models have no e(ll_0) in Stata.
        # NOTE: under aweight Stata's e(ll)/e(ll_0) carry a weight-convention
        # offset that westata does not reproduce (both are ~2.2e-2 off, by the
        # same absolute 4.4044), so ``e(ll) - e(ll_0)`` -- the LR statistic -- is
        # still exact.  See ``retest/fix/linear-iv/FIXES.md``.
        ll_0 = (
            float(-0.5 * effective_n * (np.log(2 * np.pi) + np.log(tss / effective_n) + 1.0))
            if has_intercept and tss > 0
            else None
        )
        # The model degrees of freedom count what was ESTIMATED: Stata reports e(df_m) = 2 for
        # ``regress y a b combo`` with one omitted column, not 3.
        df_model = _estimated - 1 if has_intercept else _estimated
        if tsscons and not has_intercept:
            # WITH THE CENTRED TSS the model explains no variation about the mean, so Stata reports e(df_m) = 0 -- which is
            # what makes the overall F 0 rather than the familiar (mss/df_m)/(rss/df_r). MEASURED on StataNow 19.5:
            # `regress y x, noconstant tsscons` stores df_m 0 with F 0, where the same fit without tsscons stores df_m 1.
            df_model = 0
        # Stata's e(F) is a Wald test of ALL non-constant coefficients using the
        # covariance matrix actually reported, divided by its degrees of freedom
        # ([R] regress, "Methods and formulas"; verified against StataNow 19.5
        # for nonrobust, vce(robust), vce(cluster) and pweight at <= 1e-15).
        # The classic R^2-form F is what this reduces to for the nonrobust VCE,
        # so one definition covers every cov_type instead of only the default.
        # Omitted columns carry a zero coefficient and no variance, so they are not tested.
        tested = [
            i
            for i, name in enumerate(self._param_names)
            if name != "Intercept" and i not in set(collinear)
        ]
        # A RESAMPLING VCE MUST BE LABELLED AS ONE: `effective_cov_type` is "nonrobust" for those (the
        # analytic covariance is computed and then replaced), so leaving the label alone would report an
        # ordinary OLS table under a bootstrap request.
        _cov_label = _resample_kind or str(effective_cov_type or "nonrobust").lower()
        if df_model == 0:
            # Stata reports e(F) = 0 for the intercept-only model (``regress y``).
            fvalue = 0.0
        elif tested and df_t < df_model:
            # Too few residual degrees of freedom for the tested restrictions: the
            # covariance is rank-deficient in exactly the directions being tested, which
            # is what produced F = -1.73e+16 here. Stata prints "." instead. Measured on
            # lin_1992 with 33 province dummies and 28 clusters, ``reg ltvfo ... i.province,
            # vce(cluster province)`` reports "F(6, 27) = ." and "Prob > F = .".
            fvalue = float("nan")
        elif tested:
            # THE CLASSICAL F, AS A RATIO OF THE MEAN SQUARES. `(mss/df_m)/(rss/df_r)` equals
            # b'V^-1 b / df_m algebraically for a non-robust covariance, but not bit for bit, and
            # Stata's e(F) IS the ratio: recomputing it in Stata from e(mss)/e(rss) reproduces
            # e(F) to all sixteen digits (round 253). Measured on two fits -- a plain regressor and
            # a factor model -- the two forms agree to 3e-15 and 6e-14 relative, so the choice
            # only decides the last digit or two, which is exactly what was differing.
            #
            # A robust or clustered covariance keeps the Wald form: there the ratio is not what
            # Stata reports.
            if (
                _cov_label in ("nonrobust", "ols", "unadjusted")
                and np.isfinite(mss)
                and np.isfinite(rss)
                and df_resid > 0
                and df_model > 0
            ):
                fvalue = float((mss / float(df_model)) / (rss / float(df_resid)))
            else:
                fvalue = _wald_f(np.asarray(beta, dtype=float), cov, tested)
        else:
            fvalue = float("nan")
        # ``e(aic)``/``e(bic)`` are westata additions, not Stata values: Stata's
        # ``regress`` stores neither (the three ``regress_auto*.json`` fixtures
        # have no ``aic``/``bic`` key).  They are recorded because
        # ``StataResults.aic``/``.bic`` read them, and they use the Gaussian
        # deviance form ``N log(rss/N) + 2k``.
        #
        # NOTE this is NOT the same number as ``estat ic``'s AIC, which
        # ``estimates.ado:953-1002`` builds as ``-2*e(ll) + 2*e(df)``.  ``e(ll)``
        # here carries the ``N(1 + log 2pi)`` constant that the form above
        # omits, so the two differ by exactly that constant (210.0 on the auto
        # data).  Both are internally consistent; ``result.estat_ic()`` is the
        # Stata-conformant one.
        aic = float(effective_n * np.log(rss / effective_n) + 2 * k)
        bic = float(effective_n * np.log(rss / effective_n) + k * np.log(effective_n))

        # Stata stores the *reference-distribution* degrees of freedom in
        # e(df_r): N - K normally, G - 1 under vce(cluster id) ([R] regress,
        # "Degrees of freedom"; verified on auto.dta: 12 clusters -> e(df_r) =
        # 11 while e(rmse) keeps sqrt(rss/(N-K))).  ``results.df_resid`` already
        # carries that same value, so the two stay in step.
        e: dict[str, Any] = {
            "N": effective_n,
            "sum_w": self._raw_weight_sum,
            # ``regress.ado:174``: ``ereturn local marginsok "XB default"``.  This is the
            # macro ``margins`` consults for which prediction types it may use -- an
            # XB-scale derivative and the command's own default.  ``regress`` sets no
            # ``marginsnotok`` at all, so nothing is forbidden beyond that list.
            "marginsok": "XB default",
            # ``regress.sthlp:437-438``:
            #   e(vce)      vcetype specified in vce()
            #   e(vcetype)  title used to label Std. err.
            # ``regress.ado:48-78`` builds the first from ``vce()``, defaulting to ``ols``:
            #   local vce = cond("`r(vce)'" != "", "`r(vce)'", "ols")
            #   local vce cluster      (for vce(cluster clustvar))
            # The second is the human-readable banner, which is what Stata prints beside
            # the standard errors; ``e(vce)`` supplies it verbatim there.
            "vce": _stata_vce_label(effective_cov_type),
            "vcetype": _stata_vcetype_label(effective_cov_type),
            # ``regress.sthlp:440-441`` lists both macros in the stored-results block:
            #   e(estat_cmd)  program used to implement estat
            #   e(predict)    program used to implement predict
            # and the program ``regress_estat`` exists (``regress_estat.ado:2``), while
            # ``estat.ado:10-11`` dispatches on the macro:
            #   if `"`e(estat_cmd)'"' != "" { `ver' `e(estat_cmd)' `0' }
            # so ``regress_estat`` is the value Stata stores.  ``e(predict)`` is left out
            # on purpose: no ``regress_p.ado`` exists in ado/base and its value could not
            # be confirmed from local evidence, so recording a guess here would be worse
            # than the absent key.
            "estat_cmd": "regress_estat",
            # ``regress.ado:176``: ``ereturn local title "Linear regression"``.
            "title": "Linear regression",
            "df_m": df_model,
            "df_r": df_t,
            "r2": r2,
            "r2_a": r2_adj,
            # `mse1` FIXES THE MEAN SQUARE ERROR AT 1, so e(rmse) becomes exactly 1. MEASURED on StataNow 19.5
            # (100 rows, `regress y x`): the default e(rmse) is .9974439 and `mse1` reports 1.0000000, while
            # e(mss) and e(rss) are unchanged. Stata documents it for models where the residual variance is
            # known a priori, so the reported scale is asserted rather than estimated.
            "rmse": 1.0 if mse1 else rmse,
            # NO `"sigma"` HERE: `regress` does not store one. MEASURED on StataNow 19.5,
            # `display e(sigma)` after `regress y x` prints "." (missing); the scale is
            # e(rmse). This used to duplicate `rmse` under a name Stata does not have, which
            # made an e()-block diff against Stata report a phantom macro.
            "F": fvalue,
            "ll": llf,
            "rss": rss,
            "mss": mss,
            "rank": _estimated,
            # NOT Stata's ``e(aic)`` -- ``regress`` stores no such macro at all (its
            # help file's stored-results block has no aic/bic, verified by grep over
            # ``regress.sthlp``).  These two are this package's convenience values, on
            # the Gaussian-deviance scale ``N log(rss/N) + 2k``; they deliberately omit
            # the ``N (1 + log 2pi)`` constant that ``e(ll)`` carries, which is why they
            # differ from ``estat ic``'s AIC by exactly that amount.
            #
            # They are kept (removing them would break callers and the tests that pin
            # them) but must not be presented as Stata returns.  ``result.estat_ic()`` is
            # the Stata-conformant surface; use ``e(ll)``/``e(rank)`` if a value tied to
            # Stata's likelihood is needed.
            "aic": aic,
            "bic": bic,
            # This command does NOT store information criteria in Stata, so the two values
            # above are this package's convenience numbers.  The flag below (set on the
            # RESULT, not in ``e``) lets the summary renderer leave them out of the table --
            # Stata's own ``regress`` output has no AIC/BIC line, and printing a differently-scaled
            # number there would invite a comparison that cannot succeed. ``result.estat_ic()`` is
            # the Stata route.
            #
            # IT USED TO BE ``e["_aic_is_stata"] = False``, which published an INTERNAL flag as a
            # macro: `regress` then carried a key Stata does not have, visible to anything that
            # iterates ``result.e``. Per-instance state belongs on the instance.
        }
        if ll_0 is not None:
            e["ll_0"] = ll_0
        if str(effective_cov_type).strip().lower() == "cluster":
            # One accessor for the cluster labels, so ``groups``/``clusters``/``cluster``
            # all work here as they do elsewhere. Reading ``groups`` directly meant this
            # line KeyError'd (or silently mis-reported ``N_clust``) when a caller used one
            # of the other two spellings -- the exact inconsistency
            # ``replication/papers/adh2013/WESTATA_GAPS.md`` records.
            from westata.vce.dispatch import cluster_labels_from_kwds

            groups = cluster_labels_from_kwds(cov_kwds)
            if groups is not None:
                # A multiway spec supplies one label column per dimension; e(N_clust) then
                # follows Stata and reports the SMALLEST group count, which is the one that
                # limits inference (and matches the df_t the covariance returns). Encoding
                # the two-column object directly raised "must be one-dimensional", so the
                # covariance worked but the fit failed afterwards -- an ordering surprise
                # worth avoiding by handling both shapes here.
                dimensions = _cluster_dimension_columns(groups)
                counts = [
                    np.unique(encode_groups(column)).size for column in dimensions
                ]
                e["N_clust"] = float(min(counts))
                # ``clustertable`` prints the count for EVERY combination of dimensions,
                # so the per-dimension numbers are kept separately: e(N_clust) holds only
                # the minimum, which is what that particular macro means.
                e["_cluster_counts"] = [int(count) for count in counts]
                e["_cluster_names"] = _cluster_dimension_labels(groups, len(counts))
                # Joint counts for every multi-dimension combination, computed from the
                # actual label tuples -- NOT from the per-dimension numbers. The product
                # would be 30*7=210 here by coincidence, but two crossed dimensions with
                # gaps give far fewer real combinations, and a table of products would be
                # wrong in exactly the cases the table exists to reveal.
                from itertools import combinations as _combinations

                joint: dict[str, int] = {}
                labels = _cluster_dimension_labels(groups, len(counts))
                for size in range(2, len(counts) + 1):
                    for indices in _combinations(range(len(counts)), size):
                        tuples = list(
                            zip(*(dimensions[index] for index in indices))
                        )
                        flat = np.empty(len(tuples), dtype=object)
                        flat[:] = tuples
                        key = "#".join(labels[index] for index in indices)
                        joint[key] = int(np.unique(encode_groups(flat)).size)
                e["_cluster_combination_counts"] = joint

        results = StataResults(
            params=beta,
            param_names=self._param_names,
            cov=cov,
            resid=resid,
            fittedvalues=X @ beta,
            nobs=int(n),
            df_resid=df_t,
            df_model=df_model,
            dist="t",
            model_name="regress",
            cov_type=_cov_label,
            e=e,
            design_matrix=(X, self._param_names),
            model_data=self._model_data,
            level=level,
        )
        #: ``e(depvar)``: ``estat summarize`` lists this variable first.
        results.response_name = self._response_name
        #: Kept on the RESULT so ``stata_params`` can restore Stata's coefficient
        #: order; patsy's column order does not preserve it.
        results._formula_rhs_order = getattr(self, "_formula_rhs_order", None)
        #: The weight specification, retained because ``estat summarize`` applies
        #: the ESTIMATION weights automatically when the caller passes none --
        #: ``estat_summ.ado:208-231`` rebuilds the weight expression and summarises
        #: with it.  Without this the descriptive table silently returns UNWEIGHTED
        #: statistics for a weighted fit.
        results.weight_spec = getattr(self, "_weight_spec", None)
        #: The columns ``regress`` would label "note: <name> omitted because of collinearity",
        #: plus the specification's full column list so the renderer can print each omitted
        #: row in the position it held. Stata keeps them in the table as "0  (omitted)".
        if collinear:
            results.omitted_columns = tuple(
                self._param_names[index] for index in collinear
            )
            results.all_columns = tuple(self._param_names)
        # `regress` stores no information criteria in Stata; the two numbers in `e` are this
        # package's convenience values on the Gaussian-deviance scale. The FLAG lets the summary
        # renderer leave them out, and it is per-instance state -- NOT an `e()` macro, which is
        # what it used to be (`e["_aic_is_stata"]`), putting an internal name into the
        # Stata-conformant block.
        results._aic_is_stata_flag = False
        # `regress ..., beta` PRINTS STANDARDISED COEFFICIENTS; `e(b)` IS UNCHANGED.
        # MEASURED on StataNow 19.5 (`regress y x1 x2, beta`): e(b) is bit-identical to the run
        # without the option, and the printed Beta column is b_j * sd(x_j) / sd(y) with ddof=1
        # standard deviations. The constant prints as "." because that ratio has no meaning for it.
        # Stored as a separate attribute for the same reason the `irr` views are: rewriting `params`
        # would misreport the model to every later command.
        if beta_requested:
            _params = np.asarray(results.params, dtype=float).reshape(-1)
            _names = [str(name) for name in results.param_names]
            _sd_y = float(np.std(np.asarray(self._y, dtype=float).reshape(-1), ddof=1))
            _betas = np.full(_params.size, np.nan, dtype=float)
            _design = self._X
            if _sd_y > 0.0:
                for _index, _name in enumerate(_names):
                    if _name in ("_cons", "Intercept", "const", "constant"):
                        continue
                    if _index < _design.shape[1]:
                        _sd_x = float(np.std(_design[:, _index], ddof=1))
                        _betas[_index] = _params[_index] * _sd_x / _sd_y
            results.beta = _betas
            results.beta_names = tuple(_names)
        return results
