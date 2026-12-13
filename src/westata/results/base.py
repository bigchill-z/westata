"""statsmodels-compatible results container with Stata ``e()`` scalars.

``StataResults`` is the single results object returned by every westata
estimator.  It implements the surface statsmodels downstream code expects
(``params``/``bse``/``tvalues``/``pvalues``/``conf_int``/``cov_params``/...) and
adds the Stata post-estimation scalars via :attr:`StataResults.e`.

The container is intentionally dumb: it renders what it is given.  Degrees of
freedom, which distribution to use for inference, and the ``e()`` scalars are
decided by the estimator (the Stata-conformance layer), not here.
"""

from __future__ import annotations

from typing import Any, Mapping

import numpy as np
import pandas as pd
from scipy import stats

from westata.errors import ConsistencyError
from westata.results.stata_return import EReturn
from westata.results.summary import render_summary

__all__ = ["StataResults"]

_VALID_DISTRIBUTIONS = ("t", "z")


def _as_float(value: Any) -> float:
    if value is None:
        return float("nan")
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def _ereturn_number(value: float) -> str:
    """Stata's scalar rendering inside ``ereturn list``.

    Measured: ``e(N)`` prints as the integer ``758`` while ``e(F)`` prints fifteen significant
    figures -- Stata uses its default display format, which shows integers plainly and floats to
    full precision rather than rounding to a fixed number of decimals.
    """

    import math

    if not math.isfinite(value):
        return "."
    if value == int(value):
        return f"{int(value)}"
    # Stata's display drops the leading zero and shows sixteen significant figures:
    # ".2978896544132554" -- measured in round 249, where that reproduces every scalar whose
    # stored value matches. e(F) comes out one digit shorter in Stata because its stored value
    # differs from this package's in the 12th decimal (3.4e-12, a floating-point difference from
    # the order of the mss/rss operations), NOT because of the format -- so the formatting is
    # left exact for the values that do match rather than tuned to hide that one.
    text = f"{value:.16g}"
    if text.startswith("0."):
        text = text[1:]
    elif text.startswith("-0."):
        text = "-" + text[2:]
    return text


def _ereturn_macro(value: object) -> str:
    """A macro's text, quoted the way ``ereturn list`` prints it."""

    text = str(value)
    return '"' + text + '"'


#: R-N5 compat: 0.3.41 expanded estat_* suffixes; 2026-11-29 reverted them to the
#: Stata short names. The expanded spellings live on as deprecated aliases for one
#: release, bound through __getattr__ so the method set itself stays clean.
_DEPRECATED_ESTAT = {
    "estat_parallel_trends": "estat_ptrends",
    "estat_effect_size": "estat_esize",
    "estat_first_stage": "estat_firststage",
    "estat_heteroskedasticity_test": "estat_hettest",
    "estat_information_matrix_test": "estat_imtest",
    "estat_overidentification": "estat_overid",
    "estat_omitted_variables_test": "estat_ovtest",
    "estat_correlogram": "estat_corrgram",
    "estat_weak_instrument_robust": "estat_weakrobust",
}


def _mark_collinear_rows(text: str) -> str:
    """Rewrite fully-degenerate coefficient rows as ``<name> |          0  (omitted)``.

    MEASURED on StataNow 19.5 (``y = 1 + .5*x1 + e`` with ``x3 = x1 + x2`` in the design):

                  x2 |          0  (omitted)

    A dropped regressor has a zero coefficient AND a zero standard error AND a missing test statistic. The
    renderer's equivalent row was ``0  0  .  .  0  0``, which reads as an estimate of exactly zero rather than as
    a parameter the data could not identify -- the two mean very different things about the model.

    THE TEST IS THE WHOLE ROW BEING DEGENERATE, not the coefficient being zero: a legitimately estimated
    coefficient may be zero to the printed precision, and marking that "(omitted)" would hide a real estimate.
    """

    lines = text.split("\n")
    output: list[str] = []
    for line in lines:
        if "|" in line and not line.startswith("-"):
            name_field, _, values = line.partition("|")
            tokens = values.split()
            # coefficient, standard error, test statistic, p-value, and two interval bounds all
            # collapse for an unidentified parameter.
            if len(tokens) >= 2:
                coefficient = tokens[0]
                error = tokens[1]
                rest = tokens[2:]
                numeric_rest = [token for token in rest if token not in (".",)]
                looks_degenerate = (
                    _is_zero_token(coefficient)
                    and _is_zero_token(error)
                    # Every remaining statistic is either missing or zero.
                    and all(_is_zero_token(token) for token in numeric_rest)
                )
                if looks_degenerate and name_field.strip():
                    output.append(f"{name_field}|{'0':>11}  (omitted)")
                    continue
        output.append(line)
    return "\n".join(output)


def _is_zero_token(token: str) -> bool:
    """Whether a printed cell represents exactly zero (``0``, ``0.0``, ``-.0``, ``0.000``)."""

    text = str(token).strip()
    if not text or text == ".":
        return True
    try:
        return float(text) == 0.0
    except ValueError:
        return False




def _apply_coeflegend(text: str, result: Any) -> str:
    """Rewrite a rendered table so the statistic columns become ``_b[name]`` legends.

    MEASURED on StataNow 19.5 (``regress y x1 x2, coeflegend``):

                   y | Coefficient  Legend
        -------------+----------------------------------------------------------------
                  x1 |   .4964179  _b[x1]
                  x2 |  -.3825814  _b[x2]
               _cons |    1.04945  _b[_cons]

    The coefficient COLUMN is unchanged (same numbers, same width); everything from the standard-error
    column onward is replaced by one legend field. Implemented as a post-process on the rendered text
    because the alternative -- threading a flag through the ~3400-line Stata renderer -- would touch
    every branch that builds a statistic column.

    THE LEGEND NAMES COME FROM THE RENDERED ROW, not from ``param_names``: the table has already
    folded ``Intercept`` into ``_cons`` and applied equation prefixes, so re-deriving them here would
    reintroduce the naming problems the renderer already solved.
    """

    import re as _re

    legend_by_label: dict[str, str] = {}
    for name in getattr(result, "param_names", []):
        text_name = str(name)
        if text_name in ("Intercept",):
            text_name = "_cons"
        legend_by_label[text_name] = f"_b[{text_name}]"

    lines = text.split("\n")
    output: list[str] = []
    in_table = False
    header_done = False
    for line in lines:
        if "|" in line and "Coefficient" in line:
            # Replace the statistic headers with a single "Legend" field. The coefficient header keeps
            # its own width so the numbers below stay aligned.
            head, _, rest = line.partition("|")
            output.append(f"{head}| {'Coefficient':>10}  {'Legend'}")
            header_done = True
            in_table = False
            continue
        if header_done and line.startswith("-"):
            # The rule under the header keeps its full width, as Stata's does.
            output.append(line)
            in_table = True
            continue
        if in_table and "|" in line:
            name_field, _, values = line.partition("|")
            stripped = name_field.strip()
            # A bare group heading ("y            |") has no name; leave it and end this table block.
            if not stripped:
                output.append(line)
                in_table = False
                continue
            coefficient = values.split()[0] if values.split() else ""
            label = _coeflegend_label(stripped, legend_by_label)
            if label is None:
                output.append(line)
                continue
            output.append(f"{name_field}| {coefficient:>10}  {label}")
            continue
        if in_table and "|" not in line and line.strip() == "":
            in_table = False
        output.append(line)
    return "\n".join(output)


def _coeflegend_label(row_name: str, legend_by_label: dict[str, str]) -> "str | None":
    """The ``_b[...]`` label for a rendered row, or ``None`` when the row is not a coefficient."""

    candidate = row_name.strip()
    if candidate in legend_by_label:
        return legend_by_label[candidate]
    # The table may print a TRUNCATED name (``_stata_abbreviated``); match on the prefix in that case.
    for name, legend in legend_by_label.items():
        if candidate and name.startswith(candidate):
            return legend
    return None




class StataResults:
    """Estimation results with a statsmodels-compatible API.

    This is the object every westata estimator returns. It exposes the
    statsmodels coefficient surface (``params``/``bse``/``tvalues``/
    ``pvalues``/``conf_int``/``cov_params``/...) and adds Stata's ``e()``
    post-estimation scalars through :attr:`e`. The layout mirrors what Stata
    stores in ``e()`` after a command such as ``regress``.

    Parameters
    ----------
    params : numpy.ndarray
        Point estimates, length ``k``.
    param_names : list[str]
        Variable names, length ``k``; used as the index of every coefficient
        Series.
    cov : numpy.ndarray
        Covariance matrix (``k x k``) already including all requested
        small-sample corrections.
    resid, fittedvalues : numpy.ndarray
        Observation-level residuals and fitted values, length ``nobs``.
    nobs : int
        Sample size.
    df_resid, df_model : float
        Degrees of freedom. ``df_resid`` is the reference distribution's
        degrees of freedom (for clustered VCE it is ``G - 1``, not necessarily
        ``nobs - k``).
    dist : {'t', 'z'}, default='t'
        ``"t"`` for coefficient t tests / t confidence intervals, ``"z"`` for
        normal tests (logit, probit, Poisson, ...).
    model_name : str, default=""
        Label shown in summaries (``"OLS"``, ``"Logit"``, ...).
    cov_type : {'nonrobust', 'HC0', 'HC1', 'HC2', 'HC3', 'cluster', 'HAC'}, default='nonrobust'
        Covariance estimator label recorded for display and auditing, matching
        Stata's ``e(vcetype)`` spelling. Enum source:
        ``westata.vce.dispatch.SUPPORTED_COV_TYPES``.
    e : Mapping[str, Any] or None, default=None
        Optional Stata ``e()`` scalars. They are merged over the computed
        defaults ``N``, ``df_m`` and ``df_r`` (an explicit ``e()`` value wins).
    design_matrix : tuple[numpy.ndarray, list[str]] or None, default=None
        The retained estimation design ``(X, names)`` used by postestimation.
    model_data : pandas.DataFrame or None, default=None
        Estimation-sample covariates, needed to resolve ``margins(over=...)``
        group labels given as column names.
    level : float or None, default=None
        Confidence level for printed intervals, as a fraction (0.95 for
        Stata's ``level(95)``); a percentage such as 95 is also accepted.

    Attributes
    ----------
    params : pandas.Series
        Point estimates indexed by :attr:`param_names`.
    bse : pandas.Series
        Standard errors (square root of the covariance diagonal).
    tvalues : pandas.Series
        ``params / bse``; Stata's ``z`` for ML fits is available as
        :attr:`zvalues`, numerically identical.
    zvalues : pandas.Series
        Normal statistic, matching Stata's ``z`` for maximum-likelihood fits.
    pvalues : pandas.Series
        Two-sided p-values for each coefficient.
    param_names : list[str]
        Variable names in coefficient order.
    e : westata.results.stata_return.EReturn
        Stata ``e()`` scalars, with both item and attribute access.
    nobs : int
        Sample size (Stata's ``e(N)``).
    df_model : float
        Model degrees of freedom (Stata's ``e(df_m)``).
    df_resid : float
        Residual degrees of freedom (Stata's ``e(df_r)`` when stored).
    cov_type : str
        The covariance estimator label, uppercased as Stata reports it.
    model_name : str
        Label shown in summaries.
    design_matrix : tuple[numpy.ndarray, list[str]] or None
        Retained estimation design; ``None`` when not supplied.
    model_data : pandas.DataFrame or None
        Estimation-sample covariates; ``None`` when not supplied.
    stata_params : pandas.Series
        Coefficients in Stata's ``e(b)`` order, with the constant last.
    stata_cov_params : numpy.ndarray
        Covariance matrix in Stata's ``e(V)`` order.

    See Also
    --------
    westata.results.stata_return.EReturn : The ``e()`` scalar container.
    cov_params : Return the covariance matrix of the estimates.

    Notes
    -----
    The container renders what it is given: degrees of freedom, the inference
    distribution and the ``e()`` scalars are decided by the estimator (the
    Stata-conformance layer), not here.

    Examples
    --------
    >>> import westata as ws
    >>> res = ws.ols("y", "x1 x2", data=df).fit()
    >>> res.params, res.e["N"]
    # Stata: regress y x1 x2
    """

    def __getattr__(self, name: str) -> Any:
        """Deprecated estat_* aliases: old method names still resolve for one release."""

        new_name = _DEPRECATED_ESTAT.get(name)
        if new_name is not None:
            import warnings

            warnings.warn(
                f"StataResults.{name} is deprecated; use {new_name} instead. "
                "The old name will be removed in the next release.",
                DeprecationWarning,
                stacklevel=2,
            )
            return getattr(self, new_name)
        raise AttributeError(f"{type(self).__name__!s} has no attribute {name!r}")

    def __init__(
        self,
        *,
        params: np.ndarray,
        param_names: list[str],
        cov: np.ndarray,
        resid: np.ndarray,
        fittedvalues: np.ndarray,
        nobs: int,
        df_resid: float,
        df_model: float,
        dist: str = "t",
        model_name: str = "",
        cov_type: str = "nonrobust",
        e: Mapping[str, Any] | None = None,
        design_matrix: tuple[np.ndarray, list[str]] | None = None,
        model_data: pd.DataFrame | None = None,
        level: float | None = None,
    ) -> None:
        names = list(param_names)
        params_arr = np.asarray(params, dtype=float).reshape(-1)
        cov_arr = np.asarray(cov, dtype=float)
        resid_arr = np.asarray(resid, dtype=float).reshape(-1)
        fitted_arr = np.asarray(fittedvalues, dtype=float).reshape(-1)

        if params_arr.size != len(names):
            raise ValueError(
                f"params has {params_arr.size} entries but param_names has {len(names)}"
            )
        if len(set(names)) != len(names):
            raise ValueError("param_names must be unique")
        if cov_arr.shape != (len(names), len(names)):
            raise ValueError(
                f"cov must have shape ({len(names)}, {len(names)}), got {cov_arr.shape}"
            )

        nobs_int = int(nobs)
        if nobs_int != nobs or nobs_int < 1:
            raise ValueError(f"nobs must be a positive integer, got {nobs!r}")
        if resid_arr.size != nobs_int:
            raise ValueError(
                f"resid has {resid_arr.size} entries but nobs is {nobs_int}"
            )
        if fitted_arr.size != nobs_int:
            raise ValueError(
                f"fittedvalues has {fitted_arr.size} entries but nobs is {nobs_int}"
            )

        dist_value = str(dist).strip().lower()
        if dist_value not in _VALID_DISTRIBUTIONS:
            raise ValueError(
                f"dist must be one of {_VALID_DISTRIBUTIONS}, got {dist!r}"
            )

        df_resid_value = float(df_resid)
        df_model_value = float(df_model)

        if level is None:
            level_value = 0.95
        else:
            level_value = float(level)
            # Stata's level() takes a PERCENTAGE (level(90)); accept either spelling so a
            # caller cannot accidentally ask for level(0.95) and silently get a 0.95%
            # interval, whose critical value would be absurd and whose symptom (narrower
            # intervals than expected) is easy to miss.
            if 1.0 < level_value <= 100.0:
                level_value = level_value / 100.0
            if not 0.0 < level_value < 1.0:
                raise ValueError(
                    f"level must lie in (0, 1) as a fraction or (1, 100] as a "
                    f"percentage, got {level!r}"
                )
            # STATA'S OWN RANGE IS [10, 99.99]. MEASURED on StataNow 19.5: `regress y x, level(10)` and
            # `level(99.99)` are accepted; `level(9.99)`, `level(100)` and `level(1.5)` are r(198)
            # "level() must be between 10 and 99.99 inclusive".
            #
            # The (0, 1) check above let `level=1.5` through as a 1.5% interval, so a caller who passed a
            # percentage while meaning a fraction got a near-zero-width table instead of an error. Applying
            # Stata's range here covers EVERY caller -- including the estimators that declare `level` in their
            # own signature and therefore never reach `_level.normalize_level`.
            if not 0.10 <= level_value <= 0.9999:
                raise ValueError(
                    "level must lie between 10 and 99.99 (Stata's own range); got "
                    f"{level!r} ({level_value * 100:g}%)"
                )

        self._param_names = names
        self._nobs = nobs_int
        self._df_resid = df_resid_value
        self._df_model = df_model_value
        self._dist = dist_value
        # Confidence level for the printed intervals, as a FRACTION (0.95 for Stata's
        # level(95)). Stata's ``level(#)`` takes a percentage; the models accept the
        # percentage and store the fraction here, so ``conf_int`` and the summary agree on
        # one representation.
        self._level = level_value
        self._model_name = str(model_name)
        # ``cov_type`` IS REPORTED IN UPPERCASE. DECIDED in options.md 之三十七 (option A): the package now
        # reports HC0/HC1/HC2/HC3/HAC, matching Stata's ``e(vcetype)`` spelling, and "nonrobust"/"cluster"/"gmm"
        # are capitalised too. The INPUT is still accepted in any case -- only the reported value is normalised.
        self._cov_type = str(cov_type).upper()
        self._cov = cov_arr
        self._resid = resid_arr
        self._fittedvalues = fitted_arr

        merged_e: dict[str, Any] = {
            "N": nobs_int,
            "df_m": df_model_value,
        }
        # ``e(df_r)`` is NOT universal.  ``logit``/``poisson``/``nbreg``/``ologit``
        # do not document it (only ``e(df_m)``), because an ML model's tests are
        # z-tests with no residual degrees of freedom; ``tobit`` DOES document it.
        # Injecting it unconditionally put a fabricated 200.0 in e() for a logit
        # fit, where Stata has no such key at all.
        # ``e(df_r)`` is NOT universal.  ``logit``/``poisson``/``nbreg``/``ologit``
        # do not document it (only ``e(df_m)``), because an ML model's tests are
        # z-tests with no residual degrees of freedom; ``tobit`` DOES document it,
        # and so does ``xtivreg`` -- even though both report z statistics.
        #
        # So the decision cannot be made from ``dist`` alone.  An estimator that
        # passes ``df_r`` in its own e() dict is stating that Stata stores it;
        # only the unconditional injection is suppressed for z-based models.
        explicit_df_r = e is not None and "df_r" in dict(e)
        if explicit_df_r or str(dist_value or "").strip().lower() != "z":
            merged_e["df_r"] = df_resid_value
        if e is not None:
            merged_e.update(dict(e))
        self._e = EReturn(merged_e)
        #: Retained estimation design (X, names) so postestimation can rebuild
        #: predictions, marginal effects and adjusted means without asking the
        #: user to re-supply the data.
        self.design_matrix = design_matrix
        #: Estimation-sample covariates, needed by ``margins(over=...)`` to
        #: resolve group labels given as column names.
        self.model_data = model_data

        index = pd.Index(names, dtype=object)
        self._params = pd.Series(params_arr, index=index, name="params")
        self._bse = pd.Series(np.sqrt(np.diag(cov_arr)), index=index, name="bse")
        with np.errstate(divide="ignore", invalid="ignore"):
            tvalues_arr = params_arr / self._bse.to_numpy()
        self._tvalues = pd.Series(tvalues_arr, index=index, name="tvalues")

        if dist_value == "t":
            pvalues_arr = 2.0 * stats.t.sf(np.abs(tvalues_arr), df_resid_value)
        else:
            pvalues_arr = 2.0 * stats.norm.sf(np.abs(tvalues_arr))
        self._pvalues = pd.Series(pvalues_arr, index=index, name="pvalues")

    # ------------------------------------------------------------------
    # Coefficient surface
    # ------------------------------------------------------------------
    @property
    def param_names(self) -> list[str]:
        """Variable names in coefficient order."""

        return list(self._param_names)

    # ------------------------------------------------------------------
    # Stata's coefficient ordering
    # ------------------------------------------------------------------
    #
    # ``regress mpg weight foreign`` reports ``e(b)`` in the order
    # ``weight foreign _cons`` -- the CONSTANT LAST.  patsy, which builds this
    # package's design matrices, puts the intercept FIRST and spells the factor
    # level ``foreign[T.Foreign]``.
    #
    # The numbers agree exactly once reordered: ``regress_auto.json``'s ``b``
    # matches to 1.6e-12 and its ``V`` to 1.6e-15.  But a caller who compares
    # ``result.params`` against Stata's ``e(b)`` directly sees a difference of
    # ~41.7 in the first element and concludes the fit is wrong.  These accessors
    # remove that trap.
    #
    # ``VARResults`` already had its own ``stata_params``/``stata_cov_params``
    # for the same reason (Stata orders a VAR equation by equation); this is the
    # equivalent for the single-equation results.

    _STATA_CONSTANT_NAMES = frozenset(
        {"intercept", "intercept_", "_cons", "const"}
    )

    def _stata_order(self) -> list[int]:
        """Indices that reorder ``param_names`` into Stata's ``e(b)`` order.

        Stata's layout, in order:

        1. the regressors, in the order the formula wrote them;
        2. ``_cons``, if the model has one;
        3. the auxiliary parameters -- ``cut1``.. (ordinal models) and
           ``lnalpha`` (negative binomial) -- LAST.

        Step 3 is confirmed by ``nbreg.json``, whose names are
        ``['x1', '_cons', 'lnalpha']``: the dispersion follows the constant, it
        does not sit among the regressors.  The ``ologit.json`` names
        ``['x1', 'x2', 'cut1', 'cut2']`` put the cuts after the slopes for the
        same reason.

        patsy alphabetises, so the written order is recovered from the
        estimator's ``_formula_rhs_order`` when available; without it the slope
        order is whatever patsy produced.
        """

        names = [str(name) for name in self._param_names]

        # MULTI-EQUATION models (``zip``, ``zinb``, ``heckman``, ``etregress``) store the
        # second equation's parameters prefixed. Stata prints one BLOCK per equation, each
        # ending with its own constant:
        #
        #     y            |          inflate      |
        #            x1    |                 x1    |
        #          _cons   |               _cons   |
        #
        # Sorting all constants to the very end put the main equation's _cons AFTER the
        # inflate block, which is not Stata's layout. Each equation is sorted on its own.
        #: Stata's equation names for multi-equation models. An interaction term also
        #: contains ``#`` (``weight#length``), so the marker alone cannot decide: only a
        #: KNOWN equation name counts, otherwise ``weight#length`` would be treated as an
        #: equation called "weight" and the constant would be reordered wrongly.
        _EQUATION_NAMES = frozenset({"inflate", "select", "tobit", "y1", "y2", "y3", "y4"})

        def _equation_of(name: str) -> str:
            for marker in ("#", ":"):
                if marker in name:
                    head = name.split(marker, 1)[0]
                    if head in _EQUATION_NAMES:
                        return head
            return ""

        equations = list(dict.fromkeys(_equation_of(name) for name in names))
        if len(equations) > 1:
            ordered_all: list[int] = []
            for equation in equations:
                members = [
                    index
                    for index, name in enumerate(names)
                    if _equation_of(name) == equation
                ]

                def _bare(index: int) -> str:
                    text = names[index]
                    for marker in ("#", ":"):
                        if marker in text:
                            text = text.split(marker, 1)[1]
                    return text.strip().lower()

                ordered_all.extend(
                    index
                    for index in members
                    if _bare(index) not in self._STATA_CONSTANT_NAMES
                )
                ordered_all.extend(
                    index
                    for index in members
                    if _bare(index) in self._STATA_CONSTANT_NAMES
                )
            # AUXILIARY PARAMETERS COME AFTER EVERY EQUATION BLOCK, not inside the first one.
            # This branch returns before the single-equation code below, which is where the
            # auxiliary rule lives -- so `/lnalpha` stayed in the main equation's member list
            # and sorted ahead of `_cons`. Measured on `zinb cnt x, inflate(z)` (n=1000),
            # Stata's row order is:
            #
            #     x, _cons, | inflate: z, _cons, | /lnalpha, alpha
            #
            # while the package produced x, /lnalpha, _cons, ... and put `_cons` inside the
            # inflate block.
            def _is_auxiliary(index: int) -> bool:
                name = names[index].strip()
                return (
                    name.startswith("/")
                    or name.startswith("cut")
                    or name.startswith("var(e.")
                    or name.lower()
                    in ("lnsig2u", "lnalpha", "lnsigma", "sigma_u", "sigma_e")
                )

            _aux = [index for index in ordered_all if _is_auxiliary(index)]
            if _aux:
                ordered_all = [index for index in ordered_all if not _is_auxiliary(index)]
                ordered_all.extend(_aux)
            return ordered_all

        constants = [
            index
            for index, name in enumerate(names)
            if name.strip().lower() in self._STATA_CONSTANT_NAMES
        ]
        # Auxiliary parameters: Stata stores them without the display slash, so
        # recognise the leading "/" of the internal spelling. ``var(e.<depvar>)`` is
        # tobit's scale and carries no slash at all. The variance/dispersion parameters of
        # the random-effects ML commands are stored as ``lnsig2u``/``lnalpha`` and are
        # displayed WITH a slash -- Stata orders them after the constant:
        #
        #   x1 / _cons / /lnsig2u / sigma_u / rho
        #
        # ``xttobit`` reports BARE ``sigma_u``/``sigma_e`` rows in e(b) (they are its two
        # variance components, not the ``xtreg`` decomposition scalars, which never enter
        # e(b) at all), and Stata prints them after the constant too:
        #
        #   x1 / x2 / _cons / /sigma_u / /sigma_e / rho
        #
        # Measured against `retest/stata_output/panel.md:325-330`. Leaving them out of this
        # set sorted them among the REGRESSORS, which printed `x1, x2, sigma_u, sigma_e,
        # _cons` -- every number right, every row in the wrong place.
        auxiliary = [
            index
            for index, name in enumerate(names)
            if name.startswith("/")
            or name.startswith("cut")
            or name.startswith("var(e.")
            or name.strip().lower()
            in ("lnsig2u", "lnalpha", "lnsigma", "sigma_u", "sigma_e")
        ]
        taken = set(constants) | set(auxiliary)
        slopes = [index for index in range(len(names)) if index not in taken]

        written = getattr(self, "_formula_rhs_order", None) or []
        if written:
            def _base(name: str) -> str:
                return str(name).split("[T.", 1)[0]

            ordered: list[int] = []
            remaining = list(slopes)
            for variable in written:
                for index in list(remaining):
                    if _base(names[index]) == variable:
                        ordered.append(index)
                        remaining.remove(index)
                        break
            # Anything the formula did not name plainly (interactions, I(...))
            # keeps patsy's relative order after the named terms.
            slopes = ordered + remaining

        return slopes + constants + auxiliary

    @property
    def stata_factor_terms(self) -> list[str]:
        """Factor terms whose Stata ``e(b)`` spelling cannot be reconstructed.

        Stata expands an explicit factor into one coefficient per LEVEL plus an
        explicit base row, so ``regress mpg weight i.foreign`` reports FOUR
        entries -- ``weight``, ``0b.foreign``, ``1.foreign``, ``_cons`` -- with
        the base recorded as 0 (``regress_auto_factor.json`` shows exactly that:
        ``b = [-0.00659, 0.0, -1.65003, 41.6797]``).

        A plain binary variable is different: ``regress mpg weight foreign``
        reports a single ``foreign`` row naming the level, which maps one-to-one
        onto this package's ``foreign[T.Foreign]`` column. That case is fine and
        is NOT reported here.

        The discriminating question is therefore "is this an explicit factor
        expansion, or a 0/1 variable?"  patsy spells both as ``[T.<level>]``, so
        the check uses the source the caller wrote: a ``C(...)`` term is explicit,
        a bare column whose values are all 0/1 is a dummy.

        Returns
        -------
        list[str]
            Empty when every coefficient has an unambiguous Stata spelling.

        Notes
        -----
        The discriminating question is what the CALLER wrote, not what patsy
        produced: an explicit ``C(...)`` term is a factor expansion, while a bare
        column is a variable Stata would render as one row -- even when the column
        is a string that patsy had to code as a factor (the ``auto.dta``
        ``foreign`` column is ``"Domestic"``/``"Foreign"``, yet
        ``regress_auto.json`` reports a single ``foreign`` row).  So the check is
        purely syntactic on the recorded parameter names.
        """

        offending: list[str] = []
        # Group the factor columns by their base variable and note whether the
        # caller wrote an explicit ``C(...)``.
        levels: dict[str, int] = {}
        explicit: set[str] = set()
        for name in self._param_names:
            text = str(name)
            if "[T." not in text:
                continue
            base = text.split("[T.", 1)[0].replace("C(", "").rstrip(")")
            levels[base] = levels.get(base, 0) + 1
            if text.startswith("C("):
                explicit.add(base)

        for base, count in levels.items():
            # Two independent reasons a term is ambiguous:
            #
            # * it expands into MORE THAN ONE level column.  `y ~ x1 + g` on a
            #   string column with five levels yields `g[T.b]`..`g[T.e]` with no
            #   `C(...)` in sight; treating those as bare dummies made all four
            #   collapse to the name `g`, silently giving four coefficients one
            #   label.
            #
            # * the caller wrote an explicit `C(...)`.  Even a BINARY factor has
            #   this problem: `i.foreign` reports FOUR e(b) rows -- `0b.foreign`,
            #   `1.foreign` and `_cons` plus the other regressor -- with the base
            #   at 0, while this result has one level column.  The single level
            #   count would otherwise pass the test above.
            if count > 1 or base in explicit:
                offending.append(base)
        return sorted(offending)

    @property
    def stata_param_names(self) -> list[str]:
        """Coefficient names as Stata reports them (``_cons`` last).

        Raises
        ------
        NotImplementedError
            When a factor term's Stata spelling is ambiguous -- Stata reports one
            row per level plus a zero base row, while this package has a single
            level column. See :attr:`stata_factor_terms`. Returning an invented
            name would be worse than refusing: it would look like a valid
            correspondence to Stata's ``e(b)`` row when none exists.
        """

        factors = self.stata_factor_terms
        if factors:
            raise NotImplementedError(
                "stata_param_names cannot name these factor terms unambiguously: "
                + ", ".join(factors)
                + ".  Stata reports one e(b) row per factor LEVEL plus an "
                "explicit zero base row (0b.<var>), while this result has a "
                "single level column; there is no one-to-one mapping.  Compare "
                "with `params`/`bse`, or encode the factor as dummies and refit."
            )

        order = self._stata_order()
        names = [str(self._param_names[index]) for index in order]
        renamed = []
        for name in names:
            if name.strip().lower() in self._STATA_CONSTANT_NAMES:
                renamed.append("_cons")
            elif "[T." in name:
                # A bare factor column: Stata names the row after the VARIABLE,
                # not the level -- ``regress_auto.json`` reports ``foreign`` for
                # what patsy spells ``foreign[T.Foreign]``.
                renamed.append(name.split("[T.", 1)[0])
            elif ":" in name:
                # Stata separates interaction terms with ``#``, patsy with ``:``:
                # ``x1 * x2`` yields ``x1:x2`` here and ``x1#x2`` in Stata.  The
                # ORDER is already right, only the separator differs, so swapping
                # it is a rename rather than a guess.
                renamed.append(name.replace(":", "#"))
            elif name.startswith("/"):
                # Auxiliary parameters are DISPLAYED with a leading slash by
                # Stata (``/cut1``, ``/lnalpha``) but stored WITHOUT it in e(b).
                # The fixtures are decisive: ``ologit.json``'s names are
                # ``['x1', 'x2', 'cut1', 'cut2']`` and ``nbreg.json``'s are
                # ``['x1', '_cons', 'lnalpha']`` -- no slashes anywhere.
                renamed.append(name[1:])
            elif (
                name.strip().lower() in ("sigma_u", "sigma_e")
                and self._stata_display_slashed_sigmas()
            ):
                # ``xttobit`` is the exception to the rule above: it stores BARE
                # ``sigma_u``/``sigma_e`` in e(b) (fixture evidence:
                # ``xttobit.json``) but PRINTS them with the slash, because there
                # they are the model's two parameters rather than the ``xtreg``
                # decomposition scalars. Measured against
                # `retest/stata_output/panel.md:329-330`:
                #     /sigma_u |   .9535379   .1375918 ...
                #     /sigma_e |   .5097508   .0342776 ...
                renamed.append("/" + name.strip())
            else:
                renamed.append(name)
        return renamed

    def _stata_display_slashed_sigmas(self) -> bool:
        """Whether ``sigma_u``/``sigma_e`` are printed with a leading slash.

        Only the random-effects Tobit: it reports the variance components as ordinary
        rows of ``e(b)``, and Stata labels those rows ``/sigma_u`` / ``/sigma_e``. Every
        other command that mentions ``sigma_u`` (``xtreg``, ``xtlogit, re``, ...) keeps
        the bare spelling for its derived row beneath the table, and ``xtreg`` never
        puts them in ``e(b)`` at all.
        """

        return str(getattr(self, "model_name", "") or "") == "xttobit"

    @property
    def stata_params(self) -> pd.Series:
        """``b`` in Stata's ``e(b)`` order and spelling.

        Raises
        ------
        NotImplementedError
            For factor terms whose Stata spelling is ambiguous; see
            :attr:`stata_param_names`.
        """

        order = self._stata_order()
        values = np.asarray(self._params.to_numpy(), dtype=float)[order]
        return pd.Series(values, index=self.stata_param_names, name="params")

    @property
    def stata_cov_params(self) -> np.ndarray:
        """``V`` in Stata's ``e(V)`` order (the same permutation as the names).

        Raises
        ------
        NotImplementedError
            For factor terms whose Stata layout has more rows than this result;
            see :attr:`stata_param_names`.
        """

        # Surface the same refusal as the names, so a caller cannot get a matrix
        # whose rows silently do not match Stata's.
        _ = self.stata_param_names
        order = self._stata_order()
        covariance = np.asarray(self.cov_params(), dtype=float)
        return covariance[np.ix_(order, order)]

    @property
    def params(self) -> pd.Series:
        return self._params

    @property
    def bse(self) -> pd.Series:
        return self._bse

    @property
    def tvalues(self) -> pd.Series:
        return self._tvalues

    @property
    def zvalues(self) -> pd.Series:
        """Normal statistic for :math:`H_0: \\beta_j = 0`.

        Stata reports this as ``z`` for models fitted by maximum likelihood.
        It is numerically identical to :attr:`tvalues` (``params / bse``); the
        alias exists so downstream code can branch on the inference
        distribution without computing it again.
        """

        return self._tvalues

    @property
    def pvalues(self) -> pd.Series:
        return self._pvalues

    def cov_params(self) -> np.ndarray:
        """Return the covariance matrix of the parameter estimates."""

        return self._cov

    def estat_vce(
        self,
        *,
        correlation: bool = False,
        equation: int | None = None,
        block: bool = False,
        diag: bool = False,
        format: Any = None,
    ) -> Any:
        """Stata's ``estat vce`` -- print the coefficient covariance matrix.

        ``correlation=True`` gives ``estat vce, correlation``.  Both are pure
        renderings of :meth:`cov_params`; nothing is recomputed.

        Returns
        -------
        VceMatrix
            ``str(...)`` prints the table; ``.to_frame()`` returns the full
            symmetric matrix.
        """

        from westata.postestimation.vce import estat_vce

        return estat_vce(
            self, correlation=correlation, equation=equation, block=block, diag=diag, format=format
        )

    def estat_gof(self, *, y: Any = None, mu: Any = None, group: int | None = None) -> Any:
        """Stata's ``estat gof`` -- Poisson goodness-of-fit tests.

        Only defined for ``poisson``: Stata has no ``estat gof`` after ``nbreg``
        (``nbreg`` sets no ``e(estat_cmd)``), so requesting it there raises
        ``NotImplementedError`` rather than returning an invented statistic.
        """

        from westata.postestimation.gof import estat_gof

        return estat_gof(self, y=y, mu=mu, group=group)

    def estat_vif(self, *, uncentered: bool = False, nosort: bool = False) -> Any:
        """Stata's ``estat vif`` -- variance inflation factors.

        Only defined for linear models: the auxiliary regressions are ordinary
        least squares by construction, and Stata reaches the command through
        ``regress_estat``.
        """

        from westata.postestimation.vif import estat_vif

        return estat_vif(self, uncentered=uncentered, nosort=nosort)

    def estat_hettest(
        self,
        *,
        method: str = 'normal',
        variables: Sequence[str] | None = None,
        rhs: bool = False,
        mtest: str | None = None,
    ) -> Any:
        """Stata's ``estat hettest`` -- Breusch-Pagan / Cook-Weisberg.

        With no ``variables`` the auxiliary regression is on the FITTED VALUES,
        which is Stata's no-varlist behaviour; ``rhs=True`` uses every regressor.
        Refuses, like Stata, after a robust or clustered VCE, on pweighted data
        and after a ``noconstant`` fit.
        """

        from westata.postestimation.hettest import estat_hettest

        return estat_hettest(self, method=method, variables=variables, rhs=rhs, mtest=mtest)

    def suest(
        self,
        *others: Any,
        names: Sequence[str] | None = None,
        cluster: Any = None,
    ) -> Any:
        """Stata's ``suest`` -- stack this fit with others into one covariance.

        Combines the parameter vectors and forms the simultaneous sandwich covariance
        across models (``suest.sthlp:84-88``).  The models must share an estimation
        sample.
        """

        from westata.postestimation.suest import suest

        return suest((self,) + tuple(others), names=names, cluster=cluster)

    def linktest(self) -> Any:
        """Stata's ``linktest`` -- Pregibon's link test for a specification error.

        Refits the same estimator with ``_hat`` and ``_hatsq`` added and reports the t
        statistic of the squared term (``linktest.ado:131-132``).
        """

        from westata.postestimation.linktest import linktest

        return linktest(self)

    def estat_moran(self, errorlag: Any = None, *, weights: Any = None) -> Any:
        """Stata's ``estat moran`` -- Moran's test for spatial correlation in residuals.

        Requires a spatial weighting matrix.  This package has no ``spmatrix`` toolchain,
        so the matrix is passed explicitly; see
        :mod:`westata.postestimation.moran` for the caveat about Stata's own statistic.
        """

        from westata.postestimation.moran import estat_moran

        return estat_moran(self, errorlag, weights=weights)

    def estat_esize(
        self,
        *,
        epsilon: bool = False,
        omega: bool = False,
        level: float = 0.95,
    ) -> Any:
        """Stata's ``estat esize`` -- eta/epsilon/omega-squared effect sizes.

        ``regress_postestimation.sthlp:599-614`` restricts it to linear models; eta-squared
        is ``R^2`` and carries a noncentral-F interval.
        """

        from westata.postestimation.esize import estat_esize

        return estat_esize(self, epsilon=epsilon, omega=omega, level=level)

    def estat_szroeter(
        self,
        variables: Sequence[str] | None = None,
        *,
        rhs: bool = False,
        mtest: str | None = None,
    ) -> Any:
        """Stata's ``estat szroeter`` -- Szroeter's rank test for heteroskedasticity.

        Refuses, like ``szroeter.ado:13-22``, after anything other than ``regress``, and
        on weighted or clustered fits.
        """

        from westata.postestimation.szroeter import estat_szroeter

        return estat_szroeter(self, variables, rhs=rhs, mtest=mtest)

    def estat_ovtest(self, *, rhs: bool = False) -> Any:
        """Stata's ``estat ovtest`` -- Ramsey RESET test for omitted variables."""

        from westata.postestimation.ovtest import estat_ovtest

        return estat_ovtest(self, rhs=rhs)

    def estat_ic(self, *, n: float | None = None, df: float | None = None) -> Any:
        """Stata's ``estat ic`` -- AIC, BIC, AICc and CAIC.

        ``df`` defaults to ``rank(V)``, matching ``estimates.ado:977-978``; ``N``
        is ``e(N_ic)`` when recorded and ``e(N)`` otherwise.
        """

        from westata.postestimation.ic import estat_ic

        return estat_ic(self, n=n, df=df)

    def estat_dwatson(self, *, time: str | Any | None = None, delta: float = 1.0) -> Any:
        """Stata's ``estat dwatson`` -- the Durbin-Watson d statistic.

        ``westata.postestimation.serial.estat_dwatson`` has existed and matched Stata for some
        time, but it was never reachable from a fitted result: the report's chapter 7-9 checks
        call ``result.estat_dwatson()`` and got AttributeError. The implementation was correct,
        the wiring was missing.

        Pass ``time=`` to make the differences follow a ``tsset`` axis; without it they follow
        the row order, which is only the same thing when the sample has no gaps.
        """

        from westata.postestimation.serial import estat_dwatson

        return estat_dwatson(self, time=time, delta=delta)

    def estat_bgodfrey(
        self,
        *,
        lags: int | Sequence[int] = 1,
        nomiss0: bool = False,
        time: str | Sequence[Any] | None = None,
        delta: float = 1.0,
    ) -> Any:
        """Stata's ``estat bgodfrey`` -- the Breusch-Godfrey LM test for autocorrelation.

        The implementation has existed in ``westata.postestimation.bgodfrey`` since round 191
        but was only reachable as ``ws.estat_bgodfrey(result)``; ``estat dwatson`` got its
        wiring in round 93 and this one was left behind, so the two serial-correlation
        commands had different surfaces. Pass ``time=`` for the ``tsset`` axis and
        ``lags=``/``nomiss0=`` as in Stata.
        """

        from westata.postestimation.bgodfrey import estat_bgodfrey

        return estat_bgodfrey(self, lags=lags, nomiss0=nomiss0, time=time, delta=delta)

    def estat_corrgram(
        self,
        *,
        lags: int | None = None,
        time: str | Any | None = None,
        delta: float = 1.0,
    ) -> Any:
        """Stata's ``corrgram`` -- autocorrelations, partial autocorrelations and Q.

        Stata spells it ``corrgram`` rather than ``estat corrgram``; the method name follows
        the ``estat_``-prefixed convention the rest of this object uses so that
        ``ws.estat_corrgram(...)`` and ``result.estat_corrgram()`` stay symmetrical.
        """

        from westata.postestimation.serial import estat_corrgram

        return estat_corrgram(self, lags=lags, time=time, delta=delta)

    def wntestq(
        self,
        *,
        lags: int | None = None,
        time: str | Any | None = None,
        delta: float = 1.0,
    ) -> Any:
        """Stata's ``wntestq`` -- the Ljung-Box portmanteau Q for white noise."""

        from westata.postestimation.serial import wntestq

        return wntestq(self, lags=lags, time=time, delta=delta)

    def estat_firststage(self, *, all: bool = False, forcenonrobust: bool = False) -> Any:
        """Stata's ``estat firststage`` -- IV first-stage diagnostics.

        Reports each endogenous regressor's first-stage R-squared, adjusted
        R-squared, partial R-squared and the joint F of the excluded
        instruments; with more than one endogenous regressor it adds Shea's
        partial R-squared.
        """

        from westata.postestimation.firststage import estat_firststage

        return estat_firststage(self, all=all, forcenonrobust=forcenonrobust)

    def first_stage(self) -> str:
        """Stata's ``ivregress ..., first`` -- the first-stage regression table.

        One block per endogenous regressor, headed "First-stage regressions": the F,
        R-squared, adjusted R-squared and Root MSE of that equation, then its
        coefficient table with the included exogenous variables and the excluded
        instruments.

        This is a different output from :meth:`estat_firststage`, which prints the
        DIAGNOSTICS for the same equations. Stata offers both and they are not
        substitutes, so both are here.
        """

        from westata.estimators.first_stage_table import render_first_stage

        return render_first_stage(self)

    def estat_overid(
        self,
        *,
        lags: int | None = None,
        forcenonrobust: bool = False,
        forceweights: bool = False,
    ) -> Any:
        """Stata's ``estat overid`` -- overidentification restrictions test.

        Reports Sargan (with Basmann's finite-sample variant) for 2SLS/LIML and
        Hansen's J for GMM.
        """

        from westata.postestimation.overid import estat_overid

        return estat_overid(
            self,
            lags=lags,
            forcenonrobust=forcenonrobust,
            forceweights=forceweights,
        )

    def estat_mundlak(
        self,
        *,
        storer: Any = None,
        entity: str | None = None,
        time: str | None = None,
    ) -> Any:
        """Stata's ``estat mundlak`` -- the Mundlak panel specification test.

        Adds the within-group means of the regressors to the random-effects equation and
        tests them jointly to zero: ``xtreg_postestimation.sthlp:366-370``.  A rejection
        means the unobserved effect is correlated with ``x``, so the random-effects
        estimator is inconsistent.
        """

        from westata.postestimation.mundlak import estat_mundlak

        return estat_mundlak(self, storer=storer, entity=entity, time=time)

    def estat_weakrobust(
        self,
        *,
        ar: bool | None = None,
        clr: bool | None = None,
        betanull: Any = None,
        ci: bool = False,
        level: float = 0.95,
    ) -> Any:
        """Stata's ``estat weakrobust`` -- inference robust to weak instruments.

        Reports the Anderson-Rubin test, whose distribution does not depend on instrument
        strength.  The conditional likelihood-ratio test (the overidentified default in
        Stata) is refused with its reason; see
        :func:`westata.postestimation.weakrobust.estat_weakrobust`.
        """

        from westata.postestimation.weakrobust import estat_weakrobust

        return estat_weakrobust(self, ar=ar, clr=clr, betanull=betanull, ci=ci, level=level)

    def estat_endogenous(self, *, lags: int | None = None, forcenonrobust: bool = False) -> Any:
        """Stata's ``estat endogenous`` -- Durbin-Wu endogeneity test."""

        from westata.postestimation.endogenous import estat_endogenous

        return estat_endogenous(self, lags=lags, forcenonrobust=forcenonrobust)

    def estat_classification(
        self,
        *,
        cutoff: float = 0.5,
        y: Any = None,
        probabilities: Any = None,
    ) -> Any:
        """Stata's ``estat classification`` -- the 2x2 classification table."""

        from westata.postestimation.classification import estat_classification

        return estat_classification(self, cutoff=cutoff, y=y, probabilities=probabilities)

    def estat_bootstrap(
        self, *, level: float = 0.95, include_bca: bool = False
    ) -> Any:
        """Stata's ``estat bootstrap, all`` -- the four interval types for a bootstrap result.

        The model has to be reachable from the result because the replicate matrix is far too large to carry in ``e()``;
        :class:`westata.Bootstrap` stores it on the fitted result's model, and this method forwards to
        :func:`westata.estimators.resample.estat_bootstrap`.
        """

        from westata.estimators.resample import estat_bootstrap

        model = getattr(self, "_bootstrap_model", None)
        if model is None:
            raise ConsistencyError(
                "estat bootstrap: this result carries no bootstrap replicates; "
                "request it from a Bootstrap fit"
            )
        return estat_bootstrap(
            model, self, level=level, include_bca=include_bca
        )

    def estat_bdecomp(
        self,
        data: Any = None,
        outcome: str | None = None,
        treatment: str | None = None,
        *,
        group: str | None = None,
        time: str | None = None,
    ) -> Any:
        """Stata's ``estat bdecomp`` -- the ATET decomposition into cohort 2x2 comparisons.

        The decomposition needs the PANEL, which a result does not retain (``did`` keeps the coefficients, not the
        observations), so the frame and its column names are passed in explicitly. See
        :func:`westata.estimators.did.estat_bdecomp`.
        """

        from westata.estimators.did import estat_bdecomp

        if data is None or outcome is None or treatment is None:
            raise ConsistencyError(
                "estat bdecomp: pass data=, outcome= and treatment=; the decomposition "
                "needs the panel, which a didregress result does not retain"
            )
        return estat_bdecomp(
            data,
            outcome,
            treatment,
            group=group if group is not None else "group",
            time=time if time is not None else "time",
        )

    def estat_ptrends(self) -> dict[str, float]:
        """Stata's ``estat ptrends`` -- the parallel-trends test for DiD.

        Only defined after ``didregress``/``xtdidregress``; see
        :func:`westata.estimators.did.estat_ptrends`.
        """

        from westata.estimators.did import estat_ptrends

        return estat_ptrends(self)

    def estat_granger(self) -> dict[str, float]:
        """Stata's ``estat granger`` -- the no-anticipation test for DiD.

        Only defined after ``didregress``/``xtdidregress``; see
        :func:`westata.estimators.did.estat_granger`.
        """

        from westata.estimators.did import estat_granger

        return estat_granger(self)

    def estat_auc(self) -> Any:
        """Stata's ``estat auc`` -- the area under the ROC curve.

        ``logit_estat.ado:19-21`` dispatches the subcommand to ``lroc, nograph``.
        """

        from westata.postestimation.auc import estat_auc

        return estat_auc(self)

    def estat_imtest(self, *, white: bool = False, design: Any = None) -> Any:
        """Stata's ``estat imtest`` -- Cameron & Trivedi's IM-test."""

        from westata.postestimation.imtest import estat_imtest

        return estat_imtest(self, white=white, design=design)

    def estat_summarize(
        self,
        *,
        data: pd.DataFrame | None = None,
        variables: Sequence[str] | None = None,
        weights: Any = None,
        weight_type: str | None = None,
        cluster: Any = None,
        cluster_name: str = '',
        noweights: bool = False,
        noheader: bool = False,
        labels: Mapping[str, str] | None = None,
    ) -> Any:
        """Stata's ``estat summarize`` -- describe the estimation sample."""

        from westata.postestimation.summarize import estat_summarize

        return estat_summarize(self, data=data, variables=variables, weights=weights, weight_type=weight_type, cluster=cluster, cluster_name=cluster_name, noweights=noweights, noheader=noheader, labels=labels)

    @property
    def level(self) -> float:
        """The confidence level as a FRACTION (0.95 unless ``level(#)`` was given)."""

        return 0.95 if self._level is None else float(self._level)

    def conf_int(self, alpha: float | None = None) -> pd.DataFrame:
        """Confidence intervals for the coefficients.

        Uses the Student-t reference distribution for ``dist="t"`` and the
        standard normal for ``dist="z"``.

        ``alpha`` defaults to ``1 - level``: a result estimated with Stata's
        ``level(90)`` reports 90% intervals unless a caller asks for something else
        explicitly. Hard-coding 0.05 here was what made ``level(#)`` unrepresentable --
        the model could not influence the interval even if it recorded a level.
        """

        if alpha is None:
            alpha_value = 1.0 - self.level
        else:
            alpha_value = float(alpha)
        if not 0.0 < alpha_value < 1.0:
            raise ValueError(f"alpha must lie in (0, 1), got {alpha!r}")

        if self._dist == "t":
            critical = float(stats.t.ppf(1.0 - alpha_value / 2.0, self._df_resid))
        else:
            critical = float(stats.norm.ppf(1.0 - alpha_value / 2.0))

        params_arr = self._params.to_numpy()
        bse_arr = self._bse.to_numpy()

        # Some estimators build the interval on a TRANSFORMED scale and map it back --
        # ``svy: proportion`` is one: Stata's interval for a proportion is computed in
        # log-odds and transformed, which is why its table carries a second "Logit"
        # header. The hooks below are optional and default to the identity, so every
        # other estimator keeps the plain linear interval.
        transform = getattr(self, "_ci_transform", None)
        inverse = getattr(self, "_ci_inverse", None)
        if transform is not None and inverse is not None:
            centre = transform(params_arr)
            scale = transform.derivative(params_arr) * bse_arr if hasattr(
                transform, "derivative"
            ) else bse_arr
            lower = inverse(centre - critical * scale)
            upper = inverse(centre + critical * scale)
        else:
            lower = params_arr - critical * bse_arr
            upper = params_arr + critical * bse_arr
        return pd.DataFrame(
            {"lower": lower, "upper": upper},
            index=pd.Index(self._param_names, dtype=object),
        )

    # ------------------------------------------------------------------
    # Sample / model metadata
    # ------------------------------------------------------------------
    @property
    def nobs(self) -> int:
        return self._nobs

    @property
    def df_resid(self) -> float:
        return self._df_resid

    @property
    def df_model(self) -> float:
        return self._df_model

    @property
    def resid(self) -> np.ndarray:
        return self._resid

    @property
    def fittedvalues(self) -> np.ndarray:
        return self._fittedvalues

    @property
    def resid_series(self) -> pd.Series:
        """The residuals with the ESTIMATION SAMPLE's index attached.

        v2 report section 6 wants ``resid`` itself to be a Series, as statsmodels returns it.
        Replacing the attribute would break positional access -- round 19 measured that cost on
        ``beta`` with a KeyError from an existing test -- so the labelled form is a separate
        name, exactly as ``beta_labelled`` is.

        Falls back to a default RangeIndex when the fit did not retain the observation index,
        which is honest: the numbers are still there, and the index says only "row i".
        """

        values = np.asarray(self._resid, dtype=float).reshape(-1)
        index = self._observation_index(values.size)
        return pd.Series(values, index=index, name="resid")

    @property
    def fitted_series(self) -> pd.Series:
        """The fitted values with the estimation sample's index attached; see ``resid_series``."""

        values = np.asarray(self._fittedvalues, dtype=float).reshape(-1)
        index = self._observation_index(values.size)
        return pd.Series(values, index=index, name="fittedvalues")

    def _observation_index(self, size: int) -> Any:
        """The row labels of the estimation sample, or ``range(size)`` when unavailable."""

        data = getattr(self, "model_data", None)
        if isinstance(data, pd.DataFrame) and len(data) == size:
            return data.index
        return pd.RangeIndex(size)

    @property
    def cov(self) -> np.ndarray:
        return self._cov

    @property
    def dist(self) -> str:
        """Inference distribution: ``"t"`` or ``"z"``."""

        return self._dist

    @property
    def model_name(self) -> str:
        return self._model_name

    @property
    def cov_type(self) -> str:
        return self._cov_type

    def relabel_cov_type(self, cov_type: str) -> None:
        """Record the covariance type actually used, after replacing the matrix.

        Needed by estimators that fit with a PLACEHOLDER covariance and then rebuild
        the real one once more information is available: ``Areg`` fits with HC1 to get
        the estimates, then builds the leverage-based HC2/HC3 matrix on the full dummy
        design.  Before this method existed the placeholder label survived, so
        ``Areg(...).fit(cov_type="HC2").cov_type`` reported ``"HC1"`` while the numbers
        were genuinely HC2 (measured: HC2 bse 0.069765 vs HC1 0.069568) -- a caller
        labelling a table from ``.cov_type`` would have printed the wrong VCE name.

        Deliberately a named method rather than a settable property: relabelling must
        be an explicit act of the code that replaced the matrix, not something a caller
        can do to a finished result.
        """

        self._cov_type = str(cov_type).upper()

    # ------------------------------------------------------------------
    # Stata e() scalars
    # ------------------------------------------------------------------
    @property
    def response_name(self) -> str:
        """The dependent variable's name, for titles and column headings.

        SOME ESTIMATORS SET THIS AS AN INSTANCE ATTRIBUTE and others do not; ARIMA and GARCH were in
        the second group, so postestimation code reading it saw None. Falling back to e(depvar), which
        every fit carries, gives them the same answer the formula-based estimators give.

        A subclass that assigns self.response_name keeps winning, because the instance dictionary is
        consulted first.
        """

        stored = self.__dict__.get("response_name")
        if stored:
            return str(stored)
        return str(self._e.get("depvar") or "")

    @response_name.setter
    def response_name(self, value: object) -> None:
        # The formula-based estimators ASSIGN this on the result (`results.response_name = ...`), so the
        # property needs a setter or those fits break. Storing it in the instance dictionary is what the
        # getter already prefers.
        self.__dict__["response_name"] = "" if value is None else str(value)

    @property
    def e(self) -> EReturn:
        """Stata ``e()`` scalars (item and attribute access).

        Two macros are synthesised when the estimator did not record them, because
        every estimation command documents both and a consumer reading ``e()``
        cannot tell "not recorded" from "not applicable":

        * ``e(depvar)`` falls back to ``response_name`` (``logit.sthlp:264`` and
          five other help files list "name of dependent variable");
        * ``e(cmd)`` falls back to ``model_name``, which already holds Stata's
          command name (``regress``, ``logit``, ``reghdfe``, ...).

        ``e(cmdline)`` is deliberately NOT synthesised: it records the command as
        the user TYPED it, including options, and this package has no such string.
        Inventing one would be a fabricated value rather than a recovered one.
        """

        if "depvar" not in self._e:
            response = getattr(self, "response_name", None)
            if response:
                self._e["depvar"] = str(response)
        if "cmd" not in self._e:
            model_name = str(getattr(self, "_model_name", "") or "")
            if model_name:
                # STATA SPLITS THE ESTIMATOR ACROSS TWO KEYS. `xtreg, fe` stores
                # e(cmd)="xtreg" and e(model)="fe"; writing the whole "xtreg, fe" string into
                # e(cmd) left e(model) absent, and code that branches on the pair -- hausman's
                # sigma scaling is the one that surfaced this -- then took the wrong path.
                # Measured with `ereturn list` on `xtreg ltvfo ..., fe`: e(cmd) xtreg /
                # e(model) fe.
                if "," in model_name:
                    head, _, tail = model_name.partition(",")
                    self._e["cmd"] = head.strip()
                    option = tail.strip().split()[0] if tail.strip() else ""
                    if option:
                        self._e.setdefault("model", option)
                else:
                    self._e["cmd"] = model_name
        if "properties" not in self._e:
            # ``regress.sthlp:439`` and ``logit.sthlp:279`` (and the others) all
            # document e(properties) as ``b V`` -- a CONSTANT, not a per-command
            # value -- so it is safe to recover.  e(title) and e(vcetype) are
            # per-command English strings with no derivable source, so they are
            # left absent rather than guessed.
            self._e["properties"] = "b V"
        # ``e(predict)`` is FIXED per command -- it names the prediction routine Stata ships, not
        # anything the user typed. MEASURED on StataNow 19.5, one command at a time:
        #
        #   regress y x     e(predict)="regres_p"   e(model)="ols"
        #   logit yb x      e(predict)="logit_p"    e(model) ABSENT
        #   probit yb x     e(predict)="probit_p"   e(model) ABSENT
        #   poisson yp x    e(predict)="poisso_p"   e(model) ABSENT   <- note "poisso_p"
        #   nbreg yp x      e(predict)="nbreg_p"    e(model) ABSENT
        #
        # The map below used to carry a SECOND column and published `e(model)` for all five, with
        # values ("logistic", "probit", "poisson", "negbin") that Stata never stores. Only `regress`
        # has that macro, so only `regress` gets it.
        #
        # `poisson`'s routine is spelled "poisso_p" (one s from "poisso" + "_p"), not "pois_p";
        # the guessed spelling would have made `e(predict)` point at a routine that does not exist.
        _predict_routines = {
            "regress": "regres_p",
            "logit": "logit_p",
            "probit": "probit_p",
            "poisson": "poisso_p",
            "nbreg": "nbreg_p",
        }
        _model_name_for_macros = str(getattr(self, "_model_name", "") or "")
        if _model_name_for_macros in _predict_routines:
            self._e.setdefault("predict", _predict_routines[_model_name_for_macros])
        if _model_name_for_macros == "regress":
            self._e.setdefault("model", "ols")
        return self._e

    def _e_scalar(self, key: str) -> float:
        value = self._e.get(key)
        if value is None:
            return float("nan")
        return _as_float(value)

    @property
    def llf(self) -> float:
        """Log-likelihood from ``e(ll)``; NaN when not recorded."""

        return self._e_scalar("ll")

    @property
    def rsquared(self) -> float:
        """R-squared from ``e(r2)``; NaN when not recorded."""

        return self._e_scalar("r2")

    @property
    def rsquared_adj(self) -> float:
        """Adjusted R-squared from ``e(r2_a)``; NaN when not recorded."""

        return self._e_scalar("r2_a")

    @property
    def fvalue(self) -> float:
        """Model F statistic from ``e(F)``; NaN when not recorded."""

        return self._e_scalar("F")

    @property
    def aic(self) -> float:
        """AIC on the statsmodels scale: ``-2*llf + 2*k``.

        ``e(aic)`` stores the Gaussian-deviance form ``N log(rss/N) + 2k``, which omits the
        ``N(1 + log 2pi)`` constant that ``e(llf)`` carries. The two differ by exactly that
        constant, and the gap grows with N -- on icecream.dta it is 85.1 (-194.37519 stored
        against -109.23887 from both ``sm.OLS(...).fit().aic`` and ``estat ic``).

        ``result.aic`` was returning the stored number, so a caller consuming it with
        statsmodels semantics got a value 85 too small while ``e["aic"]`` and ``estat_ic``
        stayed self-consistent. The property now follows statsmodels (and Stata's
        ``estat ic``, which agree), and ``e["aic"]`` keeps the package's own convention for
        anyone who reads the raw macro.
        """

        stored = self._e_scalar("aic")
        # Only recompute when the stored number is the package's OWN Gaussian-deviance
        # value. An estimator that stores a genuine ``e(aic)`` -- or a hand-built
        # ``StataResults`` whose caller set it explicitly -- must keep it, since a stored macro
        # always wins over a derived default.
        if self._aic_is_stata:
            return stored
        llf = self._e_scalar("ll")
        if np.isfinite(llf):
            parameters = float(self._e_scalar("df_m")) + 1.0
            if np.isfinite(parameters):
                return float(-2.0 * llf + 2.0 * parameters)
        return stored

    @property
    def _aic_is_stata(self) -> bool:
        """Whether ``e(aic)``/``e(bic)`` are stored on STATAS scale.

        THIS WAS A KEY INSIDE ``e`` (``e["_aic_is_stata"]``), which put an INTERNAL flag into the
        macro surface: ``regress`` published a macro named ``_aic_is_stata`` that Stata does not
        have. Anything iterating ``result.e`` -- a diff against Stata's ``e()`` list, a serialiser,
        a user printing the block -- saw a key that is not part of the contract.

        It is per-INSTANCE state, so it lives on the instance. Both spellings are honoured on read
        (the old key still works for results built before this change), but nothing writes it into
        ``e`` any more.
        """

        stored = getattr(self, "e", {}) or {}
        if "_aic_is_stata" in stored:
            # Backwards compatibility for instances created with the old layout.
            return stored["_aic_is_stata"] is not False
        return bool(getattr(self, "_aic_is_stata_flag", True))

    @property
    def bic(self) -> float:
        """BIC on the statsmodels scale: ``-2*llf + k*log(nobs)``.

        Same reasoning as :attr:`aic`: ``e(bic)`` uses the Gaussian-deviance form.
        """

        stored = self._e_scalar("bic")
        if self._aic_is_stata:
            return stored
        llf = self._e_scalar("ll")
        nobs = float(self.nobs) if np.isfinite(float(self.nobs)) else float("nan")
        if np.isfinite(llf) and np.isfinite(nobs):
            parameters = float(self._e_scalar("df_m")) + 1.0
            if np.isfinite(parameters):
                return float(-2.0 * llf + parameters * np.log(nobs))
        return stored

    @property
    def converged(self) -> bool:
        """Whether the optimizer reported convergence.

        ``design.md:209`` lists ``converged``/``iterations``/``grad_norm`` as part of the
        result surface, and Stata stores the first as ``e(converged)`` (``1`` if it
        converged, ``0`` otherwise -- ``logit.sthlp:259``).  Absent means the estimator
        does not run an iterative optimizer at all, which is reported as ``True`` rather
        than ``False``: a closed-form fit has nothing to fail to converge.
        """

        value = self.e.get("converged")
        if value is None:
            return True
        try:
            return bool(float(value) != 0.0)
        except (TypeError, ValueError):
            return bool(value)

    @property
    def iterations(self) -> float:
        """Number of optimizer iterations, from ``e(ic)`` (``logit.sthlp:257``).

        NaN when the estimator is not iterative or the backend did not report a count.
        """

        return self._e_scalar("ic")

    @property
    def grad_norm(self) -> float:
        """Norm of the gradient at the reported estimate; NaN when not recorded.

        A small value is the numeric counterpart of ``converged``: the optimizer stops
        when this is near zero.  It is exposed as NaN rather than ``0.0`` where the
        backend does not report it, so a caller cannot mistake "unavailable" for "exactly
        converged".
        """

        return self._e_scalar("gradient_norm")

    # ------------------------------------------------------------------
    # Postestimation
    # ------------------------------------------------------------------
    def test(self, *specs: Any, coef: bool = False, mtest: str | None = None, df: int | None = None) -> Any:
        """Wald test of linear hypotheses (Stata ``test``).

        See :meth:`westata.postestimation.tests.run_wald_test`; this thin
        forwarder exists so the results object owns its own postestimation
        surface, like a Stata estimation result.
        """

        from westata.postestimation.api import test_as_stata

        return test_as_stata(self, *specs, coef=coef, mtest=mtest, df=df)

    def lincom(
        self,
        expression: str,
        *,
        level: float = 0.95,
        eform: bool = False,
        or_: bool = False,
        irr: bool = False,
        rr: bool = False,
        hr: bool = False,
        shr: bool = False,
    ) -> Any:
        """Linear combination of parameters (Stata ``lincom``)."""

        from westata.postestimation.api import lincom_as_stata

        # THE RATIO OPTIONS CHOOSE A HEADER WORD, NOT DIFFERENT ARITHMETIC. MEASURED on StataNow 19.5:
        # `or`, `irr`, `rr`, `hr` and `shr` all report the same exponentiated value `eform` does
        # (1.619579 for `lincom x` after `regress y x`). `or_` carries the trailing underscore because
        # `or` is a Python keyword.
        _label = (
            "or" if or_ else "irr" if irr else "rr" if rr else "hr" if hr else "shr" if shr else None
        )
        return lincom_as_stata(self, expression, level=level, eform=eform, ratio_label=_label)

    def lrtest(
        self,
        restricted: Any,
        *,
        df: float | None = None,
        stats: bool = False,
    ) -> Any:
        """Likelihood-ratio test against a nested model (Stata `lrtest`).

        ``df=`` is Stata's ``df(#)``: it overrides the PRINTED degrees of freedom and the p-value without touching
        the statistic. ``stats=True`` is Stata's ``stats``, which appends an ``estat ic`` table for both models.
        """

        from westata.postestimation.modeltests import lrtest

        return lrtest(self, restricted, df=df, show_stats=stats)

    def hausman(
        self,
        efficient: Any,
        *,
        constant: bool = False,
        sigmamore: bool = False,
        sigmaless: bool = False,
        skipeqs: Any = None,
        alleqs: bool = False,
    ) -> Any:
        """Hausman specification test (Stata `hausman`).

        Keyword arguments are forwarded to
        :func:`westata.postestimation.modeltests.hausman`, so the Stata
        ``hausman ..., constant`` option is reachable from a result object too:
        ``fe.hausman(re, constant=True)``.
        """

        from westata.postestimation.modeltests import hausman

        return hausman(
            self,
            efficient,
            constant=constant,
            sigmamore=sigmamore,
            sigmaless=sigmaless,
            skipeqs=skipeqs,
            alleqs=alleqs,
        )

    def contrast(
        self,
        term: str,
        method: str = 'r',
        *,
        level: float = 0.95,
        nowald: bool = False,
    ) -> Any:
        """ANOVA-style contrast of a factor's levels (Stata `contrast`)."""

        from westata.postestimation.contrast import contrast

        return contrast(self, term, method, level=level, nowald=nowald)

    def pairwise_compare(self, term: str, *, level: float = 0.95, adjust: str | None = None) -> Any:
        """All pairwise level differences (Stata `pwcompare`)."""

        from westata.postestimation.contrast import pairwise_compare

        return pairwise_compare(self, term, level=level, adjust=adjust)

    def nlcom(
        self, expression: str, *, level: float = 0.95, eform: bool = False, df: float | None = None
    ) -> Any:
        """Nonlinear combination of parameters (Stata `nlcom`)."""

        from westata.postestimation.nonlinear import nlcom

        return nlcom(self, expression, level=level, eform=eform, df=df)

    def testnl(
        self, expression: str, *, df: float | None = None, mtest: bool | None = None
    ) -> Any:
        """Nonlinear Wald test (Stata `testnl`)."""

        from westata.postestimation.nonlinear import testnl

        return testnl(self, expression, df=df, mtest=mtest)

    def margins(
        self,
        *,
        dydx: Sequence[str] | str | None = None,
        eyex: Sequence[str] | str | None = None,
        dyex: Sequence[str] | str | None = None,
        eydx: Sequence[str] | str | None = None,
        at: Mapping[str, Any] | None = None,
        atmeans: bool = False,
        over: str | None = None,
        exog: np.ndarray | None = None,
        param_names: Sequence[str] | None = None,
        level: float = 0.95,
        predict_kind: str | None = None,
        factor_vars: Sequence[str] | None = None,
        outcome: int | None = None,
    ) -> Any:
        """Marginal effects or predictive margins (Stata ``margins``).

        The design matrix is taken from :attr:`design_matrix` when the
        estimator stored one; otherwise pass ``exog=`` and ``param_names=``.
        """

        from westata.postestimation.margins import margins

        return margins(self, dydx=dydx, eyex=eyex, dyex=dyex, eydx=eydx, at=at, atmeans=atmeans, over=over, exog=exog, param_names=param_names, level=level, predict_kind=predict_kind, factor_vars=factor_vars, outcome=outcome)

    def predict(
        self,
        exog: np.ndarray | None = None,
        kind: str | None = None,
        *,
        lower: float | None = None,
        upper: float | None = None,
        outcome: int | None = None,
        n: int | float | None = None,
        nooffset: bool = False,
    ) -> Any:
        """Typed prediction (Stata ``predict, <type>``).

        Parameters
        ----------
        exog:
            Design matrix; defaults to the stored estimation design.
        kind:
            ``"xb"``, ``"pr"``, ``"n"``, ``"e"``, ``"ystar"``, ``"residuals"``,
            depending on the model.  ``None`` (the default) means "whatever Stata
            assumes", resolved by
            :func:`westata.postestimation.predict.default_predict_kind`: ``xb`` for
            linear models, ``pr`` for logit/probit/ordinal, ``n`` for count models.

            It used to default to ``"xb"`` for every estimator, so a bare
            ``logit_result.predict()`` returned log-odds -- neither Stata's meaning
            (Stata assumes ``pr`` and says so) nor statsmodels' (``sm.Logit.predict``
            returns probabilities). Pass ``kind="xb"`` for the old behaviour.
        """

        # STATA'S SINGULAR SPELLINGS. `predict e1, residual` is what Stata documents and what the
        # reference book uses, but this method's registry stores the plural "residuals" (inherited
        # from statsmodels). The mismatch rejected a documented spelling outright:
        #
        #     predict: 'regress' supports ('xb', 'stdp', 'stdf', 'residuals', ...); got 'residual'
        #
        # Normalising here keeps the registry unchanged while accepting both spellings, which is
        # the same treatment `resid` already gets.
        _STATA_PREDICT_ALIASES = {
            "residual": "residuals",
            "resid": "residuals",
            "leverage": "leverage",
            "hat": "hat",
        }
        if kind is not None:
            kind = _STATA_PREDICT_ALIASES.get(str(kind).strip().lower(), kind)

        from westata.postestimation.predict import default_predict_kind, predict

        if kind is None:
            kind = default_predict_kind(str(getattr(self, "model_name", "")))

        if exog is None:
            stored = getattr(self, "design_matrix", None)
            if stored is None:
                raise ConsistencyError(
                    self._predict_unavailable_message()
                )
            exog = stored[0]
            # Under ``fweight`` the design matrix holds the COLLAPSED rows while ``resid``
            # and ``fittedvalues`` hold the EXPANDED sample -- 24 against 2201 on the
            # titanic logit. That mismatch made ``estat classification`` refuse with
            # "the residual and prediction vectors do not align", and it would silently
            # mis-align any caller that pairs ``predict()`` with the residuals (C11-07).
            #
            # Expanding here restores the invariant that every per-observation vector on
            # the result has the same length.
            _freq = getattr(self, "freq_weights", None)
            if _freq is not None:
                _freq = np.asarray(_freq, dtype=float).reshape(-1)
                _matrix = np.asarray(exog)
                if _freq.size == _matrix.shape[0] and np.all(np.isfinite(_freq)):
                    _repeats = np.rint(_freq).astype(int)
                    if np.all(_repeats >= 0) and int(_repeats.sum()) > 0:
                        exog = np.repeat(_matrix, _repeats, axis=0)
                        # The MODEL was fitted on the expanded sample, so the arithmetic needs
                        # the expansion; the OUTPUT must come back on the caller's rows, which
                        # is what Stata's ``predict`` does. Without collapsing, a 24-row
                        # titanic fit returned 2201 values (v2 report, section 5.2).
                        _starts = np.concatenate(([0], np.cumsum(_repeats)[:-1]))
                        _values = np.asarray(predict(self, exog, kind, lower=lower, upper=upper, outcome=outcome, nooffset=nooffset, n=n))
                        if _values.ndim == 1:
                            return _values[_starts]
                        return _values[_starts]
        else:
            exog = self._as_design_for_predict(exog)
        return predict(self, exog, kind, lower=lower, upper=upper, outcome=outcome, n=n, nooffset=nooffset)

    def _as_design_for_predict(self, exog: Any) -> Any:
        """Turn a caller-supplied ``exog`` into a design matrix, or explain why not.

        A pandas DataFrame is accepted and its columns are SELECTED BY NAME from the stored
        design. Without that, ``predict(exog=df)`` on a frame carrying extra columns -- the
        usual case, since the frame you fitted on has the response and any grouping
        columns in it -- failed deep inside ``np.matmul``:

            ValueError: matmul: Input operand 1 has a mismatch in its core dimension 0

        which says nothing about what was expected and sends the reader looking at their
        data rather than at the shape.

        Any other input is validated against the coefficient count, which is the check that
        turns the same confusing failure into a message naming both numbers.
        """

        import numpy as _np
        import pandas as _pd

        stored = getattr(self, "design_matrix", None)

        if isinstance(exog, _pd.DataFrame):
            if stored is None:
                raise ConsistencyError(
                    "predict(exog=DataFrame) needs the estimation design to know which "
                    "columns the model used, and this result did not retain it. Pass the "
                    "design as an array instead."
                )
            _design, design_names = stored
            wanted = [
                name
                for name in design_names
                if name in exog.columns
            ]
            missing = [
                name
                for name in design_names
                if name not in exog.columns
                and str(name).lower() not in ("intercept", "const", "_cons", "intercept_")
            ]
            if missing:
                raise ValueError(
                    f"predict(exog=DataFrame): the frame is missing the model's "
                    f"regressor column(s) {missing}; it has {list(exog.columns)}"
                )
            built = _np.ones((len(exog), len(design_names)), dtype=float)
            for position, name in enumerate(design_names):
                if name in exog.columns:
                    built[:, position] = _np.asarray(exog[name], dtype=float)
                # An intercept column stays 1.0 by construction.
            return built

        # The array path is deliberately left as it was. Validating its width against the
        # coefficient count looked like an improvement and was not: ordered models and the
        # limited-response estimators carry extra PARAMETERS (cut points, sigma) that are
        # not design columns, so ``exog`` is legitimately narrower than ``params``. A
        # width check there rejected valid internal calls -- three tests caught it -- and
        # the "clearer message" would have been attached to a wrong rule.
        return _np.asarray(exog, dtype=float)

    def _predict_unavailable_message(self) -> str:
        """Explain WHY this result cannot predict, per estimator.

        A single generic message ("the design matrix was not retained") is
        accurate but unhelpful, and it hid a real gap: an audit of the full
        predict matrix showed EVERY type failing for IV2SLS while every per-type
        test passed, because each one was "correctly" refusing.  Naming the
        estimator and the reason makes the gap visible.

        For the absorbed/panel estimators the reason is semantic, not missing
        data: ``predict, xb`` after ``reghdfe``/``xtreg, fe`` must decide whether
        the absorbed effects are added back, and guessing either way would be
        silently wrong for half the callers.
        """

        name = str(getattr(self, "model_name", "") or "").strip().lower()
        if "reghdfe" in name:
            return (
                "predict after reghdfe is not implemented: the fitted value "
                "depends on whether the absorbed effects are included, which "
                "Stata exposes as separate options.  Returning one of the two "
                "without saying which would be silently wrong, so no type is "
                "offered."
            )
        if name.startswith("xtreg"):
            return (
                "predict after xtreg: the design matrix was not retained on this "
                "result, so the linear prediction cannot be formed.  Stata's "
                "default is xb = a + xb (WITHOUT the panel effect, "
                "xtreg_postestimation.sthlp:128); the variant that adds it is "
                "xbu."
            )
        return (
            "predict: the design matrix was not retained on this result; "
            "pass exog=... explicitly"
        )

    # ------------------------------------------------------------------
    # statsmodels ecosystem surface (v2 report section 6)
    # ------------------------------------------------------------------
    @property
    def model(self) -> Any:
        """The fitted model, as statsmodels exposes it.

        ``statsmodels.stats.anova.anova_lm`` reads ``res.model`` and re-fits from it, so its
        absence made ``anova_lm(westata_result)`` raise AttributeError. The object returned
        here carries ``endog``, ``exog``, ``exog_names`` and a ``fit()`` that returns this
        same result -- enough for anova_lm's contract without pretending to BE a
        statsmodels model.
        """

        from westata.results.ecosystem import ResultModel

        return ResultModel(self)

    def t_test(self, r_matrix: Any, cov_p: Any = None, use_t: bool | None = None) -> Any:
        """statsmodels' ``t_test``: a single restriction reported as a t statistic."""

        from westata.results.ecosystem import build_contrast

        return build_contrast(self, r_matrix, use_t=True if use_t is None else use_t)

    def f_test(
        self, r_matrix: Any, cov_p: Any = None, invcov: Any = None
    ) -> Any:
        """statsmodels' ``f_test``: one or more restrictions reported jointly as F."""

        from westata.results.ecosystem import build_contrast

        return build_contrast(self, r_matrix, use_t=False)

    def get_influence(self) -> Any:
        """Influence measures, named as statsmodels' ``OLSInfluence`` names them."""

        from westata.results.ecosystem import influence_measures

        return influence_measures(self)

    def wald_test(self, R: Any, q: Any = None, scalar: bool = True) -> Any:
        """statsmodels-compatible joint Wald test.

        Mirrors ``statsmodels``' ``wald_test(R, q, scalar)``: returns an object with
        ``statistic``, ``df_denom``, ``df_num`` and ``pvalue``. When ``scalar`` is False a
        chi2 test is returned instead of the F test, matching statsmodels' behaviour.

        R MAY BE A CONSTRAINT STRING, as statsmodels allows: ``wald_test("s = 0")``.
        statsmodels accepts a formula-like expression and so does this method -- the parsing
        is delegated to :meth:`test`, which already speaks Stata's constraint syntax. Only the
        return SHAPE differs: ``test`` reports Stata's F statistic with ``df``/``df_denom``,
        which is what a caller of ``wald_test`` is asking for anyway.
        """

        # A string (or a list holding one) is a CONSTRAINT, not a matrix. Feeding it to
        # np.asarray(..., dtype=float) raised 'could not convert string to float' -- the
        # deviation the v3 report records at section 4.
        if isinstance(R, str):
            return self.test(R)
        if isinstance(R, (list, tuple)) and R and all(isinstance(item, str) for item in R):
            return self.test(*R)

        from westata.postestimation.api import statsmodels_wald_test

        return statsmodels_wald_test(self, R, q, scalar)

    # ------------------------------------------------------------------
    # Presentation
    # ------------------------------------------------------------------
    @property
    def odds_ratios(self) -> pd.Series:
        """``exp(params)`` -- the odds ratios ``logit, or`` prints.

        Only meaningful for a model whose link is log-odds; other families raise rather than
        returning a number that has no interpretation. ``conf_int()`` can be exponentiated
        alongside it to get Stata's odds-ratio interval.
        """

        from westata.errors import UnsupportedError

        name = str(getattr(self, "model_name", "") or "").lower()
        if name not in {"logit", "ologit", "mlogit", "clogit", "xtlogit", "exlogistic"}:
            raise UnsupportedError(
                f"odds_ratios exists only for log-odds models; {name!r} is not one"
            )
        return pd.Series(
            np.exp(np.asarray(self.params, dtype=float)),
            index=self.params.index,
            name="odds_ratio",
        )

    def summary(
        self,
        style: str = "stata",
        *,
        odds_ratio: bool = False,
        first: bool = False,
        theta: bool = False,
        coeflegend: bool = False,
    ) -> str:
        """Render a text summary.

        Parameters
        ----------
        style:
            ``"stata"`` (default) or ``"statsmodels"``. The default is Stata's layout because this
            package exists to reproduce it; pass ``style="statsmodels"`` for the statsmodels table.
        odds_ratio:
            Exponentiate the coefficients, their standard errors and both interval
            endpoints, and relabel the column "Odds ratio" -- Stata's ``logit ..., or``.
            z and P>|z| are unaffected, since they come from the untransformed scale.
        first:
            Prepend the first-stage regression, as Stata's ``ivregress ..., first`` does. Only
            available for results that expose ``first_stage()``; the block is the one that method
            already renders, which matches Stata line for line.
        theta:
            Stata's ``xtreg ..., re theta`` reporting option (``xtreg.sthlp:109``, ``:380-383``):
            print the estimated quasi-demeaning factor between the header and the coefficient
            table. A balanced panel shows one line (``theta        = .81012778``); an unbalanced
            one shows the five percentiles of ``e(thta_min)`` ... ``e(thta_max)`` in a ruled box,
            because theta then depends on each entity's own group size.

            Only ``xtreg, re`` accepts it -- Stata answers ``xtreg ..., fe/be/mle theta`` with
            ``option theta not allowed`` (r(198); measured on StataNow 19.5), so the flag is a
            no-op on every other fit rather than printing something Stata would refuse. It is
            also a no-op under ``style="statsmodels"``, which is not Stata's layout.
        """

        # A `fit(eform=True)` FLAG REACHES THE TABLE HERE. Stata's `or` is a reporting option, so the
        # estimator records the request on the result and this renderer applies it; without this the
        # flag was stored and silently ignored, which is the same defect class as `var vce(robust)`.
        if not odds_ratio and getattr(self, "_eform_requested", False):
            odds_ratio = True
        # `xtnbreg ..., irr` PRECOMPUTES THE EXPONENTIATED VIEW AND DROPS `/lnalpha`. Its helper stores
        # `irr_b`/`irr_se`/`irr_ci`/`irr_rows`, and NOTHING READ THEM -- so `fit(irr=True)` was accepted,
        # computed the view, and rendered the plain table. MEASURED on StataNow 19.5: the IRR table shows
        # `x 1.748935 .0801685` and NO `/lnalpha` row.
        if not odds_ratio and getattr(self, "irr_rows", None):
            self._irr_label = "IRR"
            odds_ratio = True

        if first:
            renderer = getattr(self, "first_stage", None)
            if renderer is None:
                raise TypeError(
                    "summary(first=True): this result has no first-stage regression. "
                    "Stata's `first` option exists on ivregress/ivreg2 only."
                )
            body = (
                render_summary(self, style, theta=theta)
                if not odds_ratio
                else self._odds_ratio_summary(style)
            )
            # STATSPACE, measured on `ivregress 2sls ..., r first`:
            #
            #   line 0     blank
            #   line 1..n  the first-stage block
            #   blank, blank
            #   the 2SLS table
            #
            # The body passed in here does NOT carry its own leading blank, so the separator
            # supplies both of the two blanks after the block.
            # The body opens with its OWN blank line (Stata prints one before the 2SLS
            # banner). Strip it so the separator delivers exactly the two blanks measured
            # between the blocks instead of three.
            _body = body[1:] if body.startswith("\n") else body
            return f"\n{renderer()}\n\n\n{_body}"
        if odds_ratio:
            return self._odds_ratio_summary(style)
        # A COLLINEAR REGRESSOR PRINTS AS `<name> |  0  (omitted)` IN STATS, NOT AS A ROW OF ZEROS.
        # MEASURED on StataNow 19.5 with `x3 = x1 + x2` in the design: Stata prints
        #
        #     x2 |          0  (omitted)
        #
        # while a zero coefficient with a zero standard error rendered as `0  0  .  .  0  0`, which
        # reads as an ESTIMATE of zero rather than as a variable the fit could not identify. The row
        # is rewritten here rather than in the ~3400-line renderer, for the same reason `coeflegend`
        # is: one place, and it cannot disagree with itself.
        body = _mark_collinear_rows(render_summary(self, style, theta=theta))
        # `coeflegend` REPLACES the statistic columns with `_b[name]` labels. Implemented as a
        # POST-PROCESS on the rendered table rather than a flag threaded through the ~3400-line
        # renderer: Stata's own output differs only in the columns after the name, and rewriting
        # them here keeps one place to get the column arithmetic right.
        if coeflegend:
            return _apply_coeflegend(body, self)
        return body

    def ereturn_list(self) -> str:
        """Stata's ``ereturn list`` -- the four sections of one estimation result.

        Captured from a live ``quietly regress lnw s expr`` then ``ereturn list`` (round 249):

            (blank)
            scalars:
                              e(N) =  758
                           e(df_m) =  2
                              e(F) =  160.164773596988
            (blank)
            macros:
                        e(cmdline) : "regress lnw s expr"
                          e(title) : "Linear regression"
            (blank)
            matrices:
                              e(b) :  1 x 3
                              e(V) :  3 x 3
            (blank)
            functions:
                         e(sample)

        The three column shapes differ: a scalar is ``<name> = <value>`` with the name
        RIGHT-aligned to column 21; a macro is ``<name> : "<text>"`` with the name right-aligned
        to 21 and the text in double quotes; a matrix is ``<name> :  <r> x <c>`` with TWO spaces
        after the colon (Stata pads to align the dimensions); a function is just the name.
        The whole block opens with a blank line, like every other Stata output block.
        """

        macros = dict(getattr(self, "e", None) or {})
        lines: list[str] = [""]

        scalars: list[tuple[str, float]] = []
        others: dict[str, object] = {}
        # WHICH SCALARS A COMMAND PUBLISHES IS ITS OWN DECISION, and Stata's choice is narrower
        # than this package's e(): `regress` reports thirteen scalars while the result stores
        # e(aic), e(bic) and e(sigma) as well (round 251). Printing everything made the block
        # three lines longer than Stata's.
        #
        # The map holds commands whose published set has been MEASURED against a live run. A
        # command not in it keeps every scalar -- inventing a filter for an unmeasured command
        # would drop rows on a guess, which is worse than printing three extra.
        _published_scalars = {
            "regress": (
                "N", "sum_w", "df_m", "df_r", "F", "r2", "rmse",
                "mss", "rss", "r2_a", "ll", "ll_0", "rank",
            ),
        }
        _published = _published_scalars.get(
            str(getattr(self, "_model_name", "") or ""), None
        )
        for key, value in macros.items():
            if str(key).startswith("_"):
                continue
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                if _published is not None and str(key) not in _published:
                    continue
                scalars.append((str(key), float(value)))
            else:
                others[str(key)] = value
        if scalars:
            # STATA PRINTS SCALARS IN ITS OWN ORDER, not alphabetically and not in insertion
            # order -- measured on `regress lnw s expr` in round 249:
            #   N, sum_w, df_m, df_r, F, r2, rmse, mss, rss, r2_a, ll, ll_0, rank, ic, ...
            # The leading run is the one Stata's own e() machinery defines; anything not in it
            # keeps insertion order after the known names.
            _order = [
                "N", "sum_w", "df_m", "df_r", "F", "chi2", "r2", "r2_w", "r2_b", "r2_o",
                "rmse", "mss", "rss", "r2_a", "ll", "ll_0", "rank",
            ]
            _rank = {name: position for position, name in enumerate(_order)}
            scalars.sort(key=lambda item: _rank.get(item[0], len(_order)))
            lines.append("scalars:")
            for name, value in scalars:
                # Name right-aligned to column 22, then " = " with TWO spaces before the value:
                # '                  e(N) =  758'. Measured in round 249.
                lines.append(f"{('e(' + name + ')'):>22} =  {_ereturn_number(value)}")
            lines.append("")

        if others:
            # AN EMPTY MACRO IS NOT PRINTED. e(vcetype) is "" on an ordinary OLS fit and Stata's
            # ereturn list omits it entirely -- measured in round 250.
            others = {name: value for name, value in others.items() if str(value) != ""}
            # STATA PRINTS MACROS IN ITS OWN ORDER, not alphabetically:
            #   cmdline, title, marginsok, vce, depvar, cmd, properties, predict, model, estat_cmd
            _macro_order = [
                "cmdline", "title", "marginsok", "vce", "depvar", "cmd",
                "properties", "predict", "model", "estat_cmd",
            ]
            _macro_rank = {name: position for position, name in enumerate(_macro_order)}
            ordered_macros = sorted(
                others.items(), key=lambda item: _macro_rank.get(item[0], len(_macro_order))
            )
            lines.append("macros:")
            for name, value in ordered_macros:
                lines.append(f"{('e(' + name + ')'):>22} : {_ereturn_macro(value)}")
            # NO trailing blank here: "matrices:" emits its own separator below, and adding one
            # in both places produced two consecutive blanks (round 250).

        # The coefficient vector and covariance are stored on the result, not in e().
        matrices: list[tuple[str, int, int]] = []
        params = getattr(self, "params", None)
        if params is not None:
            matrices.append(("b", 1, int(params.size)))
        covariance = getattr(self, "cov_params", None)
        if callable(covariance):
            try:
                shape = covariance()
                matrices.append(("V", int(shape.shape[0]), int(shape.shape[1])))
            except Exception:  # pragma: no cover - a result without a covariance
                pass
        # ``e(beta)`` is the STANDARDISED coefficient vector WITHOUT the constant: 1 x (k-1) on a
        # model with an intercept. Measured in round 250 on `regress lnw s expr` (k=3, beta 1x2).
        # Omitted when there is no intercept, since then there is nothing to standardise against.
        try:
            names = [str(name) for name in getattr(params, "index", ())]
            has_constant = any(
                name.lower() in ("_cons", "intercept", "const") for name in names
            )
            if params is not None and has_constant and int(params.size) > 1:
                matrices.append(("beta", 1, int(params.size) - 1))
        except Exception:  # pragma: no cover - a result without coefficient names
            pass
        if matrices:
            # A BLANK line separates the macro block from "matrices:" -- the section headings do
            # not abut the previous section's last row.
            lines.append("")
            lines.append("matrices:")
            for name, rows, columns in matrices:
                lines.append(f"{('e(' + name + ')'):>22} :  {rows} x {columns}")
            lines.append("")

        lines.append("functions:")
        # Stata pads this row to 24 characters -- 'e(sample)' plus three trailing spaces, measured
        # in round 251. An rstripped row is one of the few places the block differs.
        lines.append(f"{'e(sample)':>22}   ")
        return chr(10).join(lines)

    def _odds_ratio_summary(self, style: str) -> str:
        """The ``odds_ratio=True`` path, split out so ``first=`` can reuse it."""

        # A shallow copy carries the flag without mutating the fit, so two summaries of
        # the same result can differ. ``copy.copy`` keeps the shared arrays shared.
        import copy as _copy

        clone = _copy.copy(self)
        clone._odds_ratio = True
        return render_summary(clone, style)

    def __repr__(self) -> str:
        name = self._model_name or "westata"
        return (
            f"<StataResults {name}: nobs={self._nobs}, "
            f"k={len(self._param_names)}, dist={self._dist}, "
            f"cov_type={self._cov_type}>"
        )
