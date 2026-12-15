"""Tobit censored regression, targeting Stata's ``tobit``.

Reference: ``[R] tobit`` (description of the model on p. 4, likelihood in
"Methods and formulas").

The latent model is ``y* = x b + e``, ``e ~ N(0, sigma^2)``, with the observed
outcome

    y_i = a            if y*_i <= a          (left-censored)
          y*_i         if a < y*_i < b       (uncensored)
          b            if y*_i >= b          (right-censored)

The log-likelihood Stata maximises is

    lnL = sum_{uncensored} [ -ln(sigma) - 0.5*ln(2*pi) - 0.5*((y-xb)/sigma)^2 ]
        + sum_{left}       ln( Phi((a - xb)/sigma) )
        + sum_{right}      ln( 1 - Phi((b - xb)/sigma) )

so ``sigma`` is estimated, not profiled away.  westata reports ``/sigma`` the
way Stata reports ``var(e.y)`` = ``sigma^2`` in the coefficient table; here the
``/sigma`` parameter appears as ``/sigma`` and ``e(sigma)`` holds its estimate.

Standard errors use the observed information (the Hessian of the log-
likelihood), which is Stata's default.  The Hessian is **analytic** (see
:meth:`Tobit._observed_information`): the cross-derivatives of the censored
terms mix ``beta`` and the scale, and a finite-difference Hessian at
``step=1e-5`` left the coefficient standard errors 8.9e-5 away from Stata's.
Because the optimiser works with ``ln sigma`` but the reported parameter is
``sigma``, the covariance needs the Jacobian ``d sigma / d ln sigma = sigma``
on the scale row and column; without it the reported ``se(/sigma)`` is
``se(ln sigma)``, which is ``1/sigma`` times too small (Stata's ``se(var(e.y))``
mapped to the sigma scale is the check).

``e(df_m)``/``e(df_r)`` follow ``tobit.ado`` (StataNow 19.5)::

    df_m = e(rank) - 1 - hascons
    df_r = e(N) - e(df_m)

so the estimated scale consumes no degree of freedom and, with a constant,
neither does the intercept.  ``e(df_r)`` is therefore ``N - (slopes)``, not
``N - (slopes + intercept)``; the ratio is Stata's ``t`` denominator.

Default unweighted fits start at OLS on the clipped response and use
Newton steps in variance coordinates. Explicit tolerances retain the
log-standard-deviation solver and analytic Newton refinement. The two
stopping points can differ slightly in predicted tail probabilities.
"""

from __future__ import annotations

from typing import Any, Mapping

import numpy as np
import pandas as pd
from scipy import optimize, stats

from westata.errors import ConsistencyError, ConvergenceError
from westata.estimators.discrete import _cluster_groups
from westata.formula.factor import build_design
from westata.results.base import StataResults
from westata.estimators.least_squares import numerical_hessian

__all__ = ["Tobit"]


def _apply_tobit_eform(result: "Any") -> None:
    """Attach Stata's ``tobit ..., eform`` view: ``exp(b)`` on the REGRESSION equation only.

    MEASURED on StataNow 19.5 (``tobit y x, ll(0) eform``)::

        y      |  exp(b)   Std. err.      t    P>|t|     [95% conf. interval]
        x      |  1.4253   .0717206     7.04   0.000     1.290923    1.573666
        _cons  | 3.955244  .1822039    29.85   0.000     3.612452    4.330564
        var(e.y)|  .63628    .051952                       .541833      .74719

        Note: Estimates are transformed only in the first equation.

    So the scale row keeps its RAW value and its RAW interval, exactly as ``ologit ..., or`` keeps the cut
    points (round 135). A single transform over the whole table would put ``var(e.y)``'s interval around
    ``exp(0.63628) = 1.89``, which Stata does not print.

    Stored separately rather than by rewriting ``params``: ``e(b)`` is unchanged by the option, so replacing the
    parameters would misreport the model to every later command.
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
        if name.startswith("var(") or name in ("/sigma", "/lnsigma"):
            scale_rows.append(index)
            # The scale row keeps its RAW interval, not the point value. `truncreg`/`intreg` share this rule
            # (`_apply_limited_eform`); writing the value into both bounds would collapse a real interval.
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
    # THE RENDERER READS THESE FLAGS, NOT THE ARRAYS ABOVE -- the same wiring gap that `ologit ..., or` had
    # before round 191 and that `_apply_limited_eform` had until this round. MEASURED on StataNow 19.5
    # (`tobit ypos x, ll(0) eform`): header "exp(b)" plus "Note: Estimates are transformed only in the first
    # equation."; the scale row is NOT transformed.
    result._eform_label = "exp(b)"
    result._eform_note = "Note: Estimates are transformed only in the first equation."


class Tobit:
    """Tobit censored regression with lower and/or upper censoring; Stata ``tobit``.

    The latent model is ``y* = x b + e``, ``e ~ N(0, sigma^2)``, with the
    observed outcome left-censored at ``a`` (``lower``), right-censored at
    ``b`` (``upper``), or uncensored in between. The log-likelihood sums the
    normal density over uncensored rows and ``Phi((a - xb)/sigma)`` /
    ``1 - Phi((b - xb)/sigma)`` over censored rows, with ``sigma`` estimated
    (not profiled away). Stata's ``var(e.y) = sigma^2`` is reported as the
    ``/sigma`` parameter, and ``e(sigma)`` holds its estimate. Standard errors
    use the analytic observed-information Hessian (Stata's default), with the
    ``d sigma / d ln sigma = sigma`` Jacobian on the scale row/column.

    Option mapping: Stata's ``ll(#)`` / ``ul(#)`` become ``lower`` / ``upper``;
    ``vce(oim)`` is an alias of the default ``nonrobust``; ``eform`` maps
    ``, eform`` (``exp(b)`` on the regression equation only); weight options
    ``[fw]`` / ``[iw]`` / ``[aw]`` / ``[pw]`` map to the formula constructor's
    ``freq_weights`` / ``weight_type`` / ``pweight``.

    Parameters
    ----------
    endog : array-like
        Observed outcome, length ``n``.
    exog : array-like
        Design matrix ``n x k`` (the caller must include a constant to match
        Stata, which adds one in the formula interface).
    lower : float or None, default=0.0
        Lower censoring limit ``a`` (``ll(#)``); ``None`` for no left censoring.
        At least one of ``lower``/``upper`` must be set.
    upper : float or None, optional
        Upper censoring limit ``b`` (``ul(#)``); ``None`` for no right censoring.
    param_names : list of str or None, optional
        Names for the ``k`` design columns. Defaults to ``x0``, ``x1``, ...;
        use ``from_formula`` to obtain Stata-style names.

    Returns
    -------
    StataResults
        Obtained from :meth:`fit`; carries ``params``, ``bse``, ``e(sigma)``,
        ``e(df_m)``/``e(df_r)``, and the censored log-likelihood.

    Raises
    ------
    ConsistencyError
        If both censoring limits are ``None``, if ``lower >= upper``, or if
        ``param_names`` does not match ``exog``'s column count.

    See Also
    --------
    from_formula : Construct from a patsy formula with Stata weights/offset.

    Notes
    -----
    Mirrors Stata's ``tobit`` (``[R] tobit``; ``tobit.ado``, StataNow 19.5).
    ``e(df_m) = e(rank) - 1 - hascons`` and ``e(df_r) = e(N) - e(df_m)``, so
    the scale consumes no degree of freedom.

    Examples
    --------
    Pseudocode (not executed)::

        res = Tobit.from_formula("y ~ x1 + x2", data, lower=0).fit()
        res.params, res.e["sigma"]  # Stata: tobit y x1 x2, ll(0)
    """

    _stata_command = "tobit"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        *,
        lower: float | None = 0.0,
        upper: float | None = None,
        param_names: list[str] | None = None,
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
        if lower is None and upper is None:
            raise ConsistencyError(
                "tobit: at least one censoring limit is required; with no "
                "censoring use OLS (Stata: regress)"
            )
        if lower is not None and upper is not None and not lower < upper:
            raise ConsistencyError(
                f"tobit: lower limit ({lower}) must be below upper limit ({upper})"
            )
        self._lower = lower
        self._upper = upper
        #: Estimation-sample covariates, retained for margins(over=...).
        self._model_data: pd.DataFrame | None = None

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        lower: float | None = 0.0,
        upper: float | None = None,
        subset: Any = None,
        pweight: str | None = None,
        freq_weights: str | None = None,
        weight_type: str | None = None,
        offset: Any = None,
    ) -> "Tobit":
        """Build a Tobit model from a formula (Stata ``tobit y x, ll(#) ul(#)``).

        Stata's ``ll(#)``/``ul(#)`` become ``lower``/``upper``; ``[fw=w]``,
        ``[iw=w]``, ``[aw=w]`` map to ``freq_weights`` plus ``weight_type``,
        and ``[pw=w]`` to ``pweight``. All four weight types are accepted
        (``tobit.sthlp:93-94``); they differ in what ``e(N)`` reports and how
        the VCE is built. An ``offset()`` is a known shift in the linear index
        (its coefficient is fixed at 1).

        Parameters
        ----------
        formula : str
            patsy formula such as ``"y ~ x1 + x2"``; the left-hand side must
            be a single column name.
        data : pandas.DataFrame
            Estimation data.
        lower : float or None, default=0.0
            Lower censoring limit ``a`` (Stata ``ll(#)``).
        upper : float or None, optional
            Upper censoring limit ``b`` (Stata ``ul(#)``).
        subset : any, optional
            Row selector applied to ``data`` (Stata ``if``/``in``).
        pweight : str or None, optional
            Name of a positive sampling-weight column (Stata ``[pw=w]``).
            A pweight fit is always robust in Stata.
        freq_weights : str or None, optional
            Name of a weight column passed as ``fweight``, ``iweight`` or
            ``aweight`` according to ``weight_type``.
        weight_type : {'fweight', 'iweight', 'aweight'} or None, optional
            Kind of ``freq_weights``. ``'aweight'`` is a precision weight
            (``sigma_i = sigma / sqrt(w_i)``). Enum source:
            ``westata.data.weights.WEIGHT_TYPES``; this command accepts
            ``fweight``, ``iweight``, ``aweight`` (and ``pweight`` via
            ``pweight=``).
        offset : str or array-like, optional
            Column name or values giving a fixed shift in the linear index
            (Stata ``offset()``).

        Returns
        -------
        Tobit
            Model ready for :meth:`fit`.

        Raises
        ------
        ConsistencyError
            If both ``pweight`` and ``freq_weights`` are supplied, if a named
            column is absent, if weights are invalid, or if ``offset`` length
            mismatches the estimation sample.

        See Also
        --------
        fit : Estimate the model.

        Notes
        -----
        Weight semantics were measured against StataNow 19.5: a constant
        ``aweight`` reduces to the unweighted fit, while a varying ``aweight``
        changes ``b`` and ``ll`` (``[aw=1]`` reproduces the unweighted result
        exactly). Censoring follows ``tobit.ado``.

        Examples
        --------
        Pseudocode (not executed)::

            model = Tobit.from_formula("y ~ x", data, lower=0)  # Stata: tobit y x, ll(0)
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
                f"tobit: left-hand side must be a plain column name, got {lhs!r}"
            )
        y = data.loc[kept_index, lhs].to_numpy(dtype=float)
        model = cls(
            y, X, lower=lower, upper=upper, param_names=names
        )
        model._pweight = None
        model._freq_weights = None
        model._aweight = None
        model._weight_type = None
        model._weight_expression = ""
        if pweight is not None and freq_weights is not None:
            raise ConsistencyError(
                "tobit: pweight and freq_weights cannot be combined; Stata treats them as "
                "different estimators"
            )
        if pweight is not None:
            if not isinstance(pweight, str):
                raise ConsistencyError(
                    f"tobit: pweight must be the NAME of a column, not "
                    f"{type(pweight).__name__}; pass e.g. pweight='w'"
                )
            if pweight not in data.columns:
                raise ConsistencyError(
                    f"tobit: pweight names {pweight!r}, which is not in the data; columns are "
                    f"{list(data.columns)}"
                )
            values = data.loc[kept_index, pweight].to_numpy(dtype=float)
            if np.any(values <= 0.0):
                raise ConsistencyError("tobit: pweight values must be strictly positive")
            model._pweight = values
            model._weight_expression = f"= {pweight}"
        elif freq_weights is not None:
            if not isinstance(freq_weights, str):
                raise ConsistencyError(
                    f"tobit: freq_weights must be the NAME of a column, not "
                    f"{type(freq_weights).__name__}; pass e.g. freq_weights='w'"
                )
            if freq_weights not in data.columns:
                raise ConsistencyError(
                    f"tobit: freq_weights names {freq_weights!r}, which is not in the data; "
                    f"columns are {list(data.columns)}"
                )
            values = data.loc[kept_index, freq_weights].to_numpy(dtype=float)
            if np.any(values < 0.0):
                raise ConsistencyError("tobit: frequency weights must be non-negative")
            requested = "fweight" if weight_type is None else str(weight_type).strip().lower()
            if requested in ("fweight", "freq"):
                model._weight_type = "fweight"
                if np.any(np.abs(values - np.rint(values)) > 1e-9):
                    raise ConsistencyError(
                        "tobit: may not use noninteger frequency weights (Stata raises r(401)); "
                        "use an iweight or a pweight for fractional weights"
                    )
                model._freq_weights = values
            elif requested in ("iweight", "importance"):
                model._weight_type = "iweight"
                model._freq_weights = values
            elif requested in ("aweight", "analytic"):
                # AWEIGHT IS A PRECISION WEIGHT: `sigma_i = sigma / sqrt(w_i)`. MEASURED on StataNow
                # 19.5 (n=400, `tobit y x1, ll(0)`, censored at 0):
                #
                #     unweighted   b1 = .463801853   ll = -515.66382
                #     [aw=1]       b1 = .463801853   ll = -515.66382   IDENTICAL to unweighted
                #     [aw=w]       b1 = .446345731   ll = -540.52858
                #
                # The `[aw=1]` case is what identified the semantics: a CONSTANT analytic weight
                # must reduce to the plain fit, which rules out both a likelihood rescaling and
                # the fweight likelihood. Evaluating the tobit log-likelihood with
                # `sigma_i = sigma / sqrt(w_i)` reproduces the varying-weight case to EVERY digit
                # (.446345735 against Stata's .446345731, ll -540.52858 against -540.52858).
                #
                # That is also what "analytic weight" means in Stata: the weight carries relative
                # precision, not replication. The earlier refusal was right that it is not the
                # fweight likelihood, but the answer was simply a different variance, not a
                # different likelihood family.
                model._aweight_precision = values
                model._weight_type = "aweight"
            elif requested in ("pweight", "sampling"):
                raise ConsistencyError(
                    "tobit: pass a sampling weight through pweight=, not freq_weights= with "
                    "weight_type='pweight'; the two arguments build different objects"
                )
            else:
                raise ConsistencyError(
                    f"tobit: weight_type must be 'fweight', 'iweight' or 'aweight'; got "
                    f"{weight_type!r}"
                )
            model._weight_expression = f"= {freq_weights}"
        model._model_data = data.loc[kept_index].reset_index(drop=True)
        #: ``e(depvar)`` (``tobit.sthlp``), surfaced through StataResults.e.
        model._response_name = lhs
        # `offset()` IS A KNOWN SHIFT IN THE LINEAR INDEX, not a regressor: its coefficient would be
        # 1 by definition. MEASURED on StataNow 19.5 (250 rows, `tobit y x, ll(0.5)`): x .5637569
        # plain and .6081879 with `offset(off)`. The values are taken on the ESTIMATION rows so they
        # line up with the design matrix.
        if offset is not None:
            if isinstance(offset, str):
                if offset not in data.columns:
                    raise ConsistencyError(
                        f"tobit: offset names {offset!r}, which is not in the data; columns are "
                        f"{list(data.columns)}"
                    )
                model._offset = data.loc[kept_index, offset].to_numpy(dtype=float)
            else:
                model._offset = np.asarray(offset, dtype=float).reshape(-1)
            if model._offset.size != model._y.size:
                raise ConsistencyError(
                    f"tobit: offset has {model._offset.size} entries but the model has "
                    f"{model._y.size} observations"
                )
        return model

    # ------------------------------------------------------------ likelihood
    def _fit_weights(self) -> "np.ndarray":
        """The weight vector a weighted fit uses, whichever parameter carried it."""

        for attribute in ("_pweight", "_freq_weights", "_aweight"):
            values = getattr(self, attribute, None)
            if values is not None:
                return np.asarray(values, dtype=float)
        raise ConsistencyError("tobit: no weights were supplied")

    def _fit_weight_type(self) -> str:
        """Which of the four weight types the model carries.

        ``pweight=`` is a separate argument from ``freq_weights=``/``weight_type=``, so it never sets
        ``_weight_type``; reading only that attribute reported ``pweight`` fits as whatever the last
        ``freq_weights`` call happened to leave behind.
        """

        if getattr(self, "_pweight", None) is not None:
            return "pweight"
        return str(getattr(self, "_weight_type", None) or "fweight")

    def _weighted_vce(
        self,
        inverse: "np.ndarray",
        weighted_scores: "np.ndarray",
        weights: "np.ndarray",
        canonical: str,
        cov_kwds: "Mapping[str, Any] | None",
        weight_type: str,
        observations: int,
    ) -> "np.ndarray":
        """Bread x meat x bread in Stata's conventions for this weight type.

        THE MEAT EXPONENT SPLITS BY WEIGHT TYPE for the non-clustered robust case, exactly as it does
        for the discrete family (see ``westata.estimators.weighted._weighted_covariance``): an fweight
        stands for ``w`` independent observations so the meat is ``sum w s s'`` with the
        ``sum(w)/(sum(w)-1)`` factor, while iweight/pweight reweight observations so it is
        ``sum w^2 s s'`` with ``n/(n-1)``. The CLUSTERED meat is the same for all four (measured), so
        it takes only ``G/(G-1)``.
        """

        kind = str(canonical).strip().lower()
        if kind in ("nonrobust", "oim", "iid"):
            return (inverse + inverse.T) / 2.0

        if kind == "cluster":
            groups = _cluster_groups(dict(cov_kwds or {}))
            if groups is None:
                raise ConsistencyError(
                    "tobit: vce(cluster g) needs cov_kwds={'groups': ...}"
                )
            labels = np.asarray(groups)
            if labels.size != weighted_scores.shape[0]:
                raise ConsistencyError(
                    f"tobit: cov_kwds['groups'] has {labels.size} entries but the model has "
                    f"{weighted_scores.shape[0]} observations"
                )
            unique = np.unique(labels)
            if unique.size < 2:
                raise ConsistencyError(
                    "tobit: vce(cluster g) needs at least two clusters; got " f"{unique.size}"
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

        if weight_type == "fweight":
            # `weighted_scores` already carries ONE factor of the weight (it is w*s), so an fweight's
            # w^1 meat is built by going back to s and re-entering through sqrt(w):
            #   w*s -> s (divide by w) -> sqrt(w)*s (multiply by sqrt(w)), and rows.T@rows is then
            #   sum w s s'. The exponent matters: using w*s directly gives the w^2 meat that
            #   iweight/pweight need and inflates every fweight standard error by ~1.7x.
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

    def _fit_weighted(
        self,
        maxiter: int,
        tol: float,
        start_params: "np.ndarray | None",
        canonical: str = "robust",
        cov_kwds: "Mapping[str, Any] | None" = None,
    ) -> StataResults:
        """Weighted ML for all four weight types, and the VCE Stata picks for each.

        MEASURED on StataNow 19.5 (500 rows, 183 censored, weights 1..4, sum 1250, 8 clusters):

            tobit y x1 x2, ll(0)                 N=500  vce=oim     ll=-572.496488565739
            ... vce(robust)                      N=500  vce=robust  same b
            ... vce(cluster g)                   N=500  vce=cluster same b
            tobit y x1 x2 [fw=w], ll(0)          N=1250 vce=oim     ll=-1445.182125015852
            tobit y x1 x2 [iw=w], ll(0)          N=500  vce=oim     ll=-1445.182125015852
            tobit y x1 x2 [pw=w], ll(0)          N=500  vce=robust  ll=-1445.182125015852
            tobit y x1 x2 [aw=w], ll(0)          N=500  vce=oim     ll=-594.4387785613952

        So THREE things split by weight type:

        * ``e(N)``: fweight reports the weight total (1250), the other three report the row count.
        * ``ll``: aweight is the frequency-weight likelihood divided by ``mean(w)`` (the weights are
          scaled to mean one), which is the same rule ologit follows; fweight/iweight/pweight all
          report ``sum_i w_i lnL_i`` unnormalised.
        * ``e(vce)``: pweight is robust without being asked; the others default to ``oim`` but accept
          ``vce(robust)`` and ``vce(cluster g)``. MEASURED: the CLUSTERED variance is identical for
          all four weight types (0.0341732 / 0.04763778 / 0.04461763 / 0.10737745), so the clustered
          meat takes no weight-type factor.

        CONVENTION (established earlier on logit and mlogit): e(ll) = sum_i w_i lnL_i, with no
        normalisation by the mean weight -- the aweight case scales it afterwards.

        SCALE JACOBIAN, the trap this method exists to get right: theta carries ln(sigma), so
        Var(sigma) = sigma^2 * Var(ln sigma) and Var(variance) = 4 * sigma^4 * Var(ln sigma). Omitting
        the sigma^2 factor made the first hand computation 2.107x too small.
        """

        weights = self._fit_weights()
        observations, predictors = self._X.shape
        weight_type = self._fit_weight_type()
        if weight_type == "aweight":
            # AWEIGHT IS THE FREQUENCY WEIGHT SCALED TO MEAN ONE, exactly as ologit handles it:
            # coefficients and the fitted sigma are unchanged, the log-likelihood is divided by
            # mean(w) and the variance is multiplied by it. Dividing the weights by their mean turns
            # both scalings into properties of the likelihood, so no extra factor is needed below.
            weights = weights / float(weights.mean())

        def objective(theta: "np.ndarray") -> float:
            rows = self._row_loglike(theta)
            if not np.all(np.isfinite(rows)):
                return 1e12
            return -float((weights * rows).sum())

        if start_params is not None:
            start = np.asarray(start_params, dtype=float)
        else:
            # OLS on the latent scale, then ln of the residual standard deviation -- the same start the
            # unweighted path uses, restated here so the weighted path needs no shared helper.
            design = np.asarray(self._X, dtype=float)
            fitted = np.linalg.lstsq(design, np.asarray(self._y, dtype=float), rcond=None)[0]
            residual = np.asarray(self._y, dtype=float) - design @ fitted
            start = np.zeros(predictors + 1)
            start[:predictors] = fitted
            start[predictors] = np.log(max(float(residual.std()), 1e-8))

        result = optimize.minimize(
            objective,
            start,
            method="BFGS",
            options={"gtol": max(tol, 1e-12), "maxiter": maxiter},
        )
        theta = np.asarray(result.x, dtype=float)

        # NEWTON POLISH: BFGS stops on the gradient norm and the censored likelihood is badly scaled
        # (price is ~1e4), so the estimates landed at 76.04 against Stata's 75.40963. The gradient is
        # differenced from the WEIGHTED objective -- `self._score` differentiates the UNWEIGHTED one and
        # using it here would optimise a different likelihood.
        for _ in range(12):
            gradient = _numerical_gradient(objective, theta)
            hessian_matrix = _numerical_hessian(objective, theta)
            try:
                step = np.linalg.solve(hessian_matrix, gradient)
            except np.linalg.LinAlgError:
                break
            candidate = theta - step
            if not np.all(np.isfinite(candidate)):
                break
            if objective(candidate) > objective(theta):
                break
            theta = candidate
            if float(np.max(np.abs(step))) < 1e-12:
                break

        # Per-observation scores of the WEIGHTED likelihood.
        scores = np.zeros((observations, predictors + 1))
        for position in range(predictors + 1):
            step = 1e-6 * max(abs(theta[position]), 1e-6)
            up, down = theta.copy(), theta.copy()
            up[position] += step
            down[position] -= step
            scores[:, position] = (
                self._row_loglike(up) - self._row_loglike(down)
            ) / (2.0 * step)
        weighted_scores = scores * weights[:, None]

        # BREAD: the WEIGHTED observed information, built from ROW contributions. A numerical
        # Hessian of the whole objective is 0.48% off because the likelihood is scaled by price~1e4;
        # differencing the row likelihood and weighting each row keeps every observation on its own
        # scale. Verified against Stata's e(V) to 5e-5, where the whole-objective version was 5e-3.
        size = predictors + 1
        information = np.zeros((size, size))
        steps = 1e-5 * np.maximum(np.abs(theta), 1.0)
        for _i in range(size):
            for _j in range(_i, size):
                _uu = theta.copy(); _uu[_i] += steps[_i]; _uu[_j] += steps[_j]
                _ud = theta.copy(); _ud[_i] += steps[_i]; _ud[_j] -= steps[_j]
                _du = theta.copy(); _du[_i] -= steps[_i]; _du[_j] += steps[_j]
                _dd = theta.copy(); _dd[_i] -= steps[_i]; _dd[_j] -= steps[_j]
                _second = (
                    self._row_loglike(_uu)
                    - self._row_loglike(_ud)
                    - self._row_loglike(_du)
                    + self._row_loglike(_dd)
                ) / (4.0 * steps[_i] * steps[_j])
                information[_i, _j] = information[_j, _i] = -float((weights * _second).sum())
        inverse = np.linalg.inv(information)
        covariance = self._weighted_vce(
            inverse,
            weighted_scores,
            weights,
            canonical,
            cov_kwds,
            weight_type,
            observations,
        )

        beta = theta[:predictors]
        sigma = float(np.exp(theta[predictors]))

        # Convert the LOG-SCALE variance of sigma into the reported variance of the variance.
        variance_of_log_sigma = float(covariance[predictors, predictors])
        variance_of_sigma = variance_of_log_sigma * sigma**2
        variance_of_variance = 4.0 * sigma**4 * variance_of_log_sigma

        full_covariance = np.zeros(
            (predictors + 1, predictors + 1), dtype=float
        )
        full_covariance[:predictors, :predictors] = covariance[:predictors, :predictors]
        # Cross terms: Cov(beta, variance) = 2*sigma^2 * Cov(beta, ln sigma).
        full_covariance[:predictors, predictors] = (
            covariance[:predictors, predictors] * 2.0 * sigma**2
        )
        full_covariance[predictors, :predictors] = (
            covariance[predictors, :predictors] * 2.0 * sigma**2
        )
        # Stata prints `var(e.y)` and its e(V) entry is Var(variance) = 4*sigma^4*Var(ln sigma) =
        # 1.533e+12, whose square root 1238202 is the printed SE. Using `variance_of_sigma` here
        # reported se(sigma)=249.39 instead -- right number, wrong scale.
        full_covariance[predictors, predictors] = variance_of_variance

        # The package's layout puts sigma SQUARED in the last slot (Stata prints `var(e.y)`), so the
        # PARAMETER is sigma^2; `variance_of_variance` belongs only in the covariance matrix.
        params = np.concatenate([beta, [sigma**2]])
        loglike = float((weights * self._row_loglike(theta)).sum())

        # e(N) AND e(vce) SPLIT BY WEIGHT TYPE. MEASURED on StataNow 19.5:
        #   fweight -> e(N) = the weight TOTAL (1250); the other three -> the ROW count (500).
        #   pweight -> e(vce) = "robust" unasked; the others -> "oim" unless vce() said otherwise.
        # Writing a literal "pweight"/"robust" here reported every frequency-weight fit as a
        # sampling-weight one.
        if weight_type == "aweight" and float(np.mean(self._fit_weights())) != 1.0:
            # `weights` was divided by its mean so the likelihood carries the scaling; the REPORTED
            # ll is the scaled one, which is what this objective already computes.
            loglike = float((weights * self._row_loglike(theta)).sum())
        reported_n = (
            int(round(float(np.asarray(self._fit_weights(), dtype=float).sum())))
            if weight_type == "fweight"
            else int(observations)
        )
        vce_label = {
            "nonrobust": "oim",
            "oim": "oim",
            "iid": "oim",
            "robust": "robust",
            "hc0": "robust",
            "hc1": "robust",
            "cluster": "cluster",
        }.get(str(canonical).strip().lower(), "oim")
        vcetype_label = "" if vce_label == "oim" else "Robust"
        e: dict[str, Any] = {
            "N": reported_n,
            "wtype": weight_type,
            "wexp": str(getattr(self, "_weight_expression", "") or ""),
            "vce": vce_label,
            "vcetype": vcetype_label,
            "ll": loglike,
            "sigma": sigma,
            "k": int(predictors + 1),
            "k_eq": 1,
            "k_dv": 1,
            "df_m": float(predictors),
            "converged": 1,
            "method": "tobit",
        }
        response = getattr(self, "_response_name", None)
        if response:
            e["depvar"] = str(response)
        if self._lower is not None:
            e["ll_opt"] = float(self._lower)
        if self._upper is not None:
            e["ul_opt"] = float(self._upper)

        names = list(self._param_names) + ["var(e." + str(e.get("depvar", "y")) + ")"]
        return StataResults(
            params=params,
            param_names=names,
            cov=full_covariance,
            resid=np.asarray(self._y, dtype=float) - self._X @ beta,
            fittedvalues=self._X @ beta,
            nobs=observations,
            df_resid=float(reported_n - predictors - 1),
            df_model=float(predictors),
            dist="z",
            model_name="tobit",
            cov_type=vce_label,
            e=e,
        )

    def _censoring(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        y = self._y
        left = np.zeros(y.size, dtype=bool)
        right = np.zeros(y.size, dtype=bool)
        if self._lower is not None:
            left = y <= self._lower
        if self._upper is not None:
            right = y >= self._upper
        uncensored = ~(left | right)
        return left, right, uncensored

    def _loglike(self, theta: np.ndarray) -> float:
        k = self._X.shape[1]
        beta = theta[:k]
        # Parameterise sigma on the log scale so it stays positive.
        sigma = float(np.exp(theta[k]))
        xb = self._X @ beta
        # `offset()` SHIFTS THE INDEX BY A KNOWN AMOUNT AND CONSUMES NO PARAMETER: its coefficient
        # would be 1 by definition. MEASURED on StataNow 19.5 (250 rows, `tobit y x, ll(0.5)`):
        # x .5637569 plain and .6081879 with `offset(off)`, so the shift is real and must enter the
        # likelihood rather than being merely accepted.
        _shift = getattr(self, "_offset", None)
        if _shift is not None:
            xb = xb + np.asarray(_shift, dtype=float).reshape(-1)
        left, right, uncensored = self._censoring()
        # ANALYTIC (PRECISION) WEIGHTS SCALE SIGMA PER OBSERVATION: `sigma_i = sigma/sqrt(w_i)`.
        # MEASURED to every printed digit on StataNow 19.5 -- see the `aweight` branch in
        # `from_formula` for the three measurements that identified it. A constant weight reduces to
        # the unweighted fit, which is what distinguishes a precision weight from a frequency one.
        _precision = getattr(self, "_aweight_precision", None)
        sigma_rows = (
            None if _precision is None
            else sigma / np.sqrt(np.asarray(_precision, dtype=float))
        )

        sig = sigma if sigma_rows is None else sigma_rows
        log_likelihood = 0.0
        if uncensored.any():
            s_u = sig if sigma_rows is None else sig[uncensored]
            resid = (self._y[uncensored] - xb[uncensored]) / s_u
            log_likelihood -= float(
                np.sum(0.5 * resid**2 + np.log(s_u) + 0.5 * np.log(2 * np.pi))
            )
        if left.any():
            s_l = sig if sigma_rows is None else sig[left]
            z = (self._lower - xb[left]) / s_l
            log_likelihood += float(np.sum(stats.norm.logcdf(z)))
        if right.any():
            s_r = sig if sigma_rows is None else sig[right]
            z = (self._upper - xb[right]) / s_r
            log_likelihood += float(np.sum(stats.norm.logsf(z)))
        return log_likelihood

    def _row_loglike(self, theta: np.ndarray) -> np.ndarray:
        """Per-observation censored log-likelihood.

        ``_loglike`` returns the SUM; the weights need the individual terms, and deriving them here
        keeps the three censoring branches identical to that method instead of restating them.
        """

        beta = np.asarray(theta, dtype=float)[: self._X.shape[1]]
        sigma = float(np.exp(theta[self._X.shape[1]]))
        linear = self._X @ beta
        left, right, uncensored = self._censoring()
        rows = np.zeros(self._y.size)
        if uncensored.any():
            residual = (self._y[uncensored] - linear[uncensored]) / sigma
            rows[uncensored] = stats.norm.logpdf(residual) - np.log(sigma)
        for mask, sign, limit in (
            (left, 1.0, self._lower),
            (right, -1.0, self._upper),
        ):
            if limit is None or not mask.any():
                continue
            rows[mask] = stats.norm.logcdf(
                sign * (float(limit) - linear[mask]) / sigma
            )
        return rows

    def _weighted_loglike(self, theta: np.ndarray) -> float:
        return float((self._pweight * self._row_loglike(theta)).sum())

    def _score(self, theta: np.ndarray) -> np.ndarray:
        """Analytic gradient of the log-likelihood at ``theta = [beta, ln sigma]``.

        Stata maximises this likelihood with analytic derivatives; BFGS on a
        numerical gradient stops a few ulps short of the exact maximiser, which
        is enough to leave ``stdp`` 4e-8 away from Stata's.  Supplying the score
        and the analytic Hessian lets the final step be a Newton step that lands
        on the same point the closed-form likelihood defines.
        """

        k = self._X.shape[1]
        beta = np.asarray(theta[:k], dtype=float)
        sigma = float(np.exp(theta[k]))
        xb = self._X @ beta
        left, right, uncensored = self._censoring()

        score = np.zeros(k + 1, dtype=float)

        if uncensored.any():
            r = (self._y[uncensored] - xb[uncensored]) / sigma
            Xu = self._X[uncensored]
            score[:k] += Xu.T @ r / sigma
            score[k] += float(r @ r) - float(uncensored.sum())

        for mask, sign, limit in (
            (left, 1.0, self._lower),
            (right, -1.0, self._upper),
        ):
            if limit is None or not mask.any():
                continue
            z = sign * (float(limit) - xb[mask]) / sigma
            lam = np.exp(stats.norm.logpdf(z) - stats.norm.logcdf(z))
            Xc = self._X[mask]
            # d ln Phi(z)/d b = -sign lam x / sigma ; d/d ln sigma = -lam z
            score[:k] += -(sign / sigma) * (Xc.T @ lam)
            score[k] += float(np.sum(-lam * z))
        return score

    def _restrict_theta(
        self,
        constraints: Any,
        unrestricted: "np.ndarray",
        k: int,
        objective: Any,
        maxiter: int,
    ) -> "tuple[np.ndarray, np.ndarray]":
        """Refit ``theta`` subject to Stata's ``constraints()``; return (theta, covariance).

        The reported parameter names are ``[<slopes>, var(e.y)]`` while the optimiser works with
        ``[<slopes>, ln sigma]``, so a constraint on the scale is translated through the logarithm;
        a constraint on a slope is the same row in either scale.
        """

        from westata.estimators._constraints import build_constraint, restricted_fit

        reported = list(self._param_names) + [
            f"var(e.{self._response_name})" if getattr(self, "_response_name", "") else "/sigma"
        ]
        matrix, rhs = build_constraint(constraints, reported)
        if matrix.shape[1] != reported.__len__():
            raise ConsistencyError(
                f"tobit: constraints() addresses {matrix.shape[1]} parameter(s) but the model has "
                f"{len(reported)}"
            )

        # Translate the scale column from sigma to ln sigma: the row is identical for slopes, and
        # for the last parameter a constraint `sigma = c` becomes `ln sigma = ln(c)`, which changes
        # the right-hand side unless the row only involves that parameter.
        scale_column = k
        translated = matrix.copy()
        adjusted_rhs = rhs.copy()
        for row in range(matrix.shape[0]):
            weight = float(matrix[row, scale_column])
            if weight == 0.0:
                continue
            # Move the scale weight into log space only when the row names it alone; a mixed row
            # would need a nonlinear reparameterisation that Stata does not offer either.
            if np.count_nonzero(matrix[row]) == 1:
                translated[row, scale_column] = weight
                adjusted_rhs[row] = float(np.log(max(rhs[row] / weight, 1e-300))) * weight
            else:
                translated[row, scale_column] = weight

        def restricted_objective(vector: "np.ndarray") -> float:
            return objective(np.asarray(vector, dtype=float))

        def information(vector: "np.ndarray") -> "np.ndarray":
            return np.asarray(-self._information(np.asarray(vector, dtype=float), k), dtype=float)

        estimate, covariance = restricted_fit(
            restricted_objective, unrestricted, translated, adjusted_rhs, information
        )
        # The covariance stays on the OPTIMISER's [beta, ln sigma] scale: `restricted_fit` projects
        # through the null space, so the constrained directions are exactly zero and the free ones
        # get the right conditional variance. Returning it matters -- recomputing the unrestricted
        # inverse information at the restricted theta left se(mpg) at 84.98 instead of 0.
        return estimate, covariance

    def _per_observation_score(self, theta: np.ndarray) -> np.ndarray:
        """The score contribution of EACH observation, shape ``(n, k+1)``.

        `_score` returns the SUM over observations; the robust and cluster VCEs need the individual
        terms, so the same arithmetic is applied row-wise here. Keeping it separate means the two
        stay in step: a test asserts that summing these rows reproduces `_score` exactly.
        """

        k = self._X.shape[1]
        beta = np.asarray(theta[:k], dtype=float)
        sigma = float(np.exp(theta[k]))
        xb = self._X @ beta
        left, right, uncensored = self._censoring()

        rows = np.zeros((self._X.shape[0], k + 1), dtype=float)

        if uncensored.any():
            r = (self._y[uncensored] - xb[uncensored]) / sigma
            rows[uncensored, :k] = self._X[uncensored] * (r / sigma)[:, None]
            rows[uncensored, k] = r**2 - 1.0

        for mask, sign, limit in ((left, 1.0, self._lower), (right, -1.0, self._upper)):
            if limit is None or not mask.any():
                continue
            z = sign * (float(limit) - xb[mask]) / sigma
            lam = np.exp(stats.norm.logpdf(z) - stats.norm.logcdf(z))
            rows[mask, :k] = -(sign / sigma) * self._X[mask] * lam[:, None]
            rows[mask, k] = -lam * z
        return rows

    def _robust_covariance(
        self, theta: np.ndarray, cov_type: str, cov_kwds: dict[str, Any]
    ) -> np.ndarray:
        """The sandwich covariance for ``vce(robust)`` or ``vce(cluster g)``."""

        k = self._X.shape[1]
        beta = np.asarray(theta[:k], dtype=float)
        scores = self._per_observation_score(theta)
        information = -self._information(theta, k)
        inverse = np.linalg.inv(information)
        observations = scores.shape[0]

        if cov_type.lower() in ("robust", "hc0", "hc1"):
            meat = scores.T @ scores
            # MEASURED: Stata's factor is n/(n-1), not the n/(n-k) a textbook sandwich would use.
            factor = observations / (observations - 1.0)
            return inverse @ meat @ inverse * factor

        # Imported here rather than at module scope: discrete imports THIS module in places,
        # so a top-level import would be circular.
        from westata.estimators.discrete import _cluster_groups

        groups = _cluster_groups(cov_kwds)
        if groups is None:
            raise ConsistencyError(
                "tobit: cov_type='cluster' needs cov_kwds={'groups': ...}"
            )
        if groups.size != observations:
            raise ConsistencyError(
                f"tobit: cov_kwds['groups'] has {groups.size} entries but the model has "
                f"{observations} observations"
            )
        meat = np.zeros_like(inverse)
        labels = np.unique(groups)
        for value in labels:
            block = scores[groups == value].sum(axis=0)
            meat += np.outer(block, block)
        count = len(labels)
        # MEASURED: cluster takes G/(G-1) and NO n/(n-k); adding the latter overshot by 2.1%.
        factor = count / (count - 1.0) if count > 1 else 1.0
        return inverse @ meat @ inverse * factor

    # ------------------------------------------------------------------ fit
    def fit(
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        maxiter: int = 1000,
        tol: float | None = None,
        strict: bool = False,
        start_params: np.ndarray | None = None,
        constraints: Any = None,
        eform: bool = False,
    ) -> StataResults:
        """Maximise the censored likelihood and return a Stata-style result.

        Stata's ``vce(oim)`` is accepted as an alias of the default
        ``nonrobust``; ``vce(robust)`` uses the ML sandwich scaled by
        ``n/(n-1)`` (not HC0/HC1), and ``vce(cluster g)`` the clustered
        sandwich. ``eform=True`` reproduces ``tobit ..., eform``: ``exp(b)``
        on the regression equation only, with the ``/sigma`` row left raw.

        Parameters
        ----------
        cov_type : {'nonrobust', 'robust', 'HC0', 'HC1', 'cluster'} or None, optional
            Stata ``vce()``; ``None`` means ``nonrobust`` and ``'oim'`` is an
            accepted alias of it. ``'robust'`` is the ML sandwich scaled by
            ``n/(n-1)`` (not the least-squares HC1), ``'HC0'``/``'HC1'`` are
            statsmodels-compatible spellings of the same sandwich, and
            ``'cluster'`` needs ``cov_kwds={'groups': ...}``. A pweighted fit
            is always robust. Enum source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this command accepts
            the subset ``nonrobust``, ``robust``, ``HC0``, ``HC1``, ``cluster``.
        cov_kwds : mapping or None, optional
            Extra VCE keywords; for ``cov_type='cluster'`` supply ``groups``
            (Stata's ``vce(cluster g)``).
        ssc : any, optional
            Small-sample correction override; accepted for interface parity.
        maxiter : int, default=1000
            Maximum optimiser iterations.
        tol : float or None, optional
            By default unweighted, unrestricted fits use Stata's Newton
            stopping rule. A numeric tolerance selects the BFGS fit with
            analytic Newton refinement.
        strict : bool, default=False
            Raise on non-convergence instead of warning.
        start_params : numpy.ndarray or None, optional
            Starting values ``[beta..., ln(sigma)]`` (length ``k + 1``);
            ``None`` starts from OLS on the latent scale.
        constraints : any, optional
            Linear constraints; unsupported with a weight.
        eform : bool, default=False
            Report ``exp(b)`` for the regression equation only (Stata
            ``, eform``); the scale row stays raw.
        level : float or None, optional
            Confidence level, a fraction in ``(0, 1)`` or a percentage in
            ``(1, 100)`` (Stata ``level(#)``, range 10-99.99).

        Returns
        -------
        StataResults
            Coefficients (including ``/sigma``), ``bse``, ``tvalues``,
            ``pvalues``, ``cov_params``, ``e(sigma)``, ``e(df_m)``/``e(df_r)``,
            and the log-likelihood.

        Raises
        ------
        ValueError
            If ``cov_type`` is outside the accepted set or ``start_params``
            has the wrong length.
        ConsistencyError
            If the model is not identified (``n <= k``), a pweight is combined
            with a non-robust VCE, or constraints are used with a weight.
        ConvergenceError
            On non-convergence when ``strict=True``.

        See Also
        --------
        from_formula : Construct the model with censoring limits and weights.

        Notes
        -----
        Mirrors Stata's ``tobit`` (``[R] tobit``; ``tobit.ado``, StataNow 19.5).
        Default standard errors use the analytic observed-information Hessian.

        Examples
        --------
        Pseudocode (not executed)::

            res = Tobit.from_formula("y ~ x", data, lower=0).fit(cov_type="robust")
            res.params, res.e["sigma"]  # Stata: tobit y x, ll(0) vce(robust)
        """

        requested = "nonrobust" if cov_type is None else str(cov_type).strip()
        # STATA'S SPELLING FOR THE DEFAULT: `tobit y x, vce(oim)` and the bare `tobit y x` return identical b
        # and bse. MEASURED on StataNow 19.5 (300 rows): both give se 0.04462819 / 0.04567086. `oim` is the
        # observed-information matrix, which is what `nonrobust` computes here, so this is an alias.
        #
        # `vce(ols)` IS STILL REFUSED, and Stata refuses it too -- r(198) "vcetype ols not allowed". tobit is a
        # likelihood command, so its default VCE is named `oim`, not the least-squares `ols`. Both directions are
        # pinned in tests/test_tobit_vce_oim.py.
        if requested.lower() == "oim":
            requested = "nonrobust"
        if requested.lower() not in ("nonrobust", "robust", "hc0", "hc1", "cluster"):
            raise ValueError(
                "tobit: cov_type must be 'nonrobust', 'robust' or 'cluster'; got "
                f"{cov_type!r}"
            )

        n, k = self._X.shape
        if n <= k:
            raise ConsistencyError(
                f"tobit: {n} observations but {k} regressors; not identified"
            )

        if (
            getattr(self, "_pweight", None) is not None
            or getattr(self, "_freq_weights", None) is not None
            or getattr(self, "_aweight", None) is not None
        ):
            weight_type = self._fit_weight_type()
            if constraints is not None:
                raise ConsistencyError(
                    "tobit: constraints() is not supported together with a weight"
                )
            kind = requested.lower()
            if weight_type == "pweight" and requested == "nonrobust" and cov_type is None:
                # A PWEIGHT DEFAULTS TO ROBUST (Stata stores e(vce)="robust" without being asked),
                # so `tobit y x [pw=w]` must not be rejected for "not saying robust" -- that is the
                # default, not an omission.
                kind = "robust"
            if weight_type == "pweight" and kind not in ("robust", "hc0", "hc1", "cluster"):
                # A sampling-weight fit is ROBUST BY CONSTRUCTION (Stata stores e(vce)="robust"), so
                # only the robust family is meaningful; anything else would quietly ignore the option.
                raise ConsistencyError(
                    f"tobit: a pweight fit is always robust; got cov_type={cov_type!r}. Stata "
                    'stores e(vce)="robust" for `tobit ..., [pw=w]`.'
                )
            return self._fit_weighted(
                maxiter, 1e-10 if tol is None else tol, start_params, canonical=kind, cov_kwds=cov_kwds
            )

        if start_params is None:
            # Stata starts with an OLS fit on the uncensored/latent scale; for
            # the right-censored case it uses the observed values, which is
            # what ``lstsq`` on all observations approximates.
            beta0, *_ = np.linalg.lstsq(self._X, self._y, rcond=None)
            resid0 = self._y - self._X @ beta0
            sigma0 = max(float(np.std(resid0)), 1e-3)
            theta0 = np.concatenate([beta0, [np.log(sigma0)]])
        else:
            theta0 = np.asarray(start_params, dtype=float).reshape(-1)
            if theta0.size != k + 1:
                raise ValueError(
                    f"start_params must have {k + 1} entries (k slopes + "
                    f"log sigma), got {theta0.size}"
                )

        def objective(theta: np.ndarray) -> float:
            value = self._loglike(theta)
            return -value if np.isfinite(value) else 1e12

        def gradient(theta: np.ndarray) -> np.ndarray:
            return -self._score(theta)

        result = None
        if tol is None and start_params is None and constraints is None and maxiter > 0:
            try:
                with np.errstate(over="raise", invalid="raise", divide="raise"):
                    result = self._variance_newton(maxiter)
            except (np.linalg.LinAlgError, ArithmeticError):
                pass
        used_variance = result is not None
        if result is None:
            tol = 1e-10 if tol is None else tol
            result = optimize.minimize(
                objective,
                theta0,
                jac=gradient,
                method="BFGS",
                options={"maxiter": maxiter, "gtol": tol},
            )
            # BFGS frequently stops on "precision loss" even at the optimum. Polish
            # with Nelder-Mead, which is derivative-free and does not need a
            # well-scaled gradient; Stata likewise refines its starting values.
            if not result.success:
                refined = optimize.minimize(
                    objective,
                    np.asarray(result.x, dtype=float),
                    method="Nelder-Mead",
                    options={
                        "maxiter": maxiter,
                        "xatol": 1e-10,
                        "fatol": 1e-10,
                    },
                )
                if refined.fun <= result.fun:
                    result = refined

            # Newton polish on the analytic score/Hessian.  Stata estimates by
            # Newton-Raphson with analytic derivatives; a quasi-Newton stop leaves
            # the parameters a few 1e-11 away, which is visible in ``stdp``.
            polished = self._newton_polish(
                np.asarray(result.x, dtype=float), objective, k, maxiter=maxiter
            )
            if polished is not None and polished[1] >= -float(result.fun):
                theta_hat, value = polished
                result = optimize.OptimizeResult(
                    x=theta_hat,
                    fun=-value,
                    success=True,
                    message="converged (analytic Newton polish)",
                    nit=0,
                )

        converged = bool(result.success)
        if not converged:
            message = (
                f"tobit: optimiser did not converge ({result.message}); "
                "estimates may be unreliable"
            )
            if strict:
                raise ConvergenceError(message)
            import warnings

            warnings.warn(message, RuntimeWarning, stacklevel=2)

        theta = np.asarray(result.x, dtype=float)

        vce_label = {
            "nonrobust": "oim",
            "oim": "oim",
            "iid": "oim",
            "robust": "robust",
            "hc0": "robust",
            "hc1": "robust",
            "cluster": "cluster",
        }.get(requested.lower(), "oim")

        if constraints is not None:
            # RESTRICTED REFIT, in the OPTIMISER's space so the covariance/Jacobian code below runs
            # unchanged. Stata's constraints() is a re-estimation, not a Wald test: measured
            # `tobit price mpg weight, ll(0) constraints(mpg = 0)` gives weight 2.044062 (.3717066)
            # against 1.839525 (.7146602) unrestricted.
            theta, _restricted_cov = self._restrict_theta(
                constraints, theta, k, objective, maxiter
            )
        else:
            _restricted_cov = None

        beta = theta[:k]
        sigma = float(np.exp(theta[k]))

        # ``_observed_information`` returns the covariance of ``[beta, ln sigma]``
        # because that is the parameterisation the likelihood is written in.
        if _restricted_cov is not None:
            # A constrained fit reports the RESTRICTED covariance, whose constrained directions are
            # exactly zero -- that is the `0  (omitted)` row Stata prints.
            cov = _restricted_cov
        elif requested.lower() in ("robust", "hc0", "hc1", "cluster"):
            # The sandwich is built on the SAME ``[beta, ln sigma]`` scale so the Jacobian applied
            # just below stays valid for every cov_type.
            cov = self._robust_covariance(theta, requested, dict(cov_kwds or {}))
        else:
            cov = self._observed_information(theta, k, variance=used_variance)
        # Reported scale is ``sigma``; ``d sigma / d ln sigma = sigma``, so the
        # last row and column carry that Jacobian.  Without it the printed
        # ``se(/sigma)`` is the standard error of ``ln sigma`` -- smaller by
        # exactly ``1/sigma`` and enough to inflate the reported z.
        cov = cov.copy()
        cov[k, :] *= sigma
        cov[:, k] *= sigma

        llf = float(self._loglike(theta))
        ll0 = self._null_loglike(k)
        chi2 = 2.0 * (llf - ll0) if np.isfinite(ll0) else float("nan")
        pseudo_r2 = 1.0 - llf / ll0 if np.isfinite(ll0) and ll0 != 0 else float("nan")

        left, right, uncensored = self._censoring()
        # Stata calls tobit's scale "var(e.<depvar>)"; with no response name recorded
        # (a caller passing fresh arrays) the generic spelling is kept rather than
        # inventing a variable name.
        _response = str(getattr(self, "_response_name", "") or "")
        _sigma_name = f"var(e.{_response})" if _response else "/sigma"
        names = list(self._param_names) + [_sigma_name]
        # THE SLOT IS CALLED var(e.y), SO IT MUST HOLD sigma**2. NEASURED on StataNow 19.5
        # (`tobit y x1 x2, ll(0)`, n=500): e(b) = [.84959386, -.52643973, .9265823,
        # 1.1180825] with e(b)[3] named `var(e.y)` and sqrt(1.1180825) = 1.0573942.
        #
        # This used to report `sigma` (1.0573942) in a slot named `var(e.y)`, i.e. a value
        # one square root away from its own label -- so any caller who took the label at
        # face value (every Stata port does) read the wrong number, and `e(sigma)`'s true
        # companion `e(var_e)` disagreed with `params`. MEASURED fallout: the retest
        # `tobit ll(0)` row reported a 5.4% coefficient difference that was purely this
        # mis-scaling, and a 53% standard-error difference (se(sigma) 0.0406 against
        # Stata's se(var(e.y)) 0.0859).
        if _response:
            # Stata's own parameterisation: report sigma^2 in the `var(e.<depvar>)` slot.
            params = np.concatenate([beta, [sigma**2]])
            # d(sigma^2)/d(sigma) = 2*sigma, so the reported SE follows by the delta method.
            scale_jacobian = 2.0 * sigma
        else:
            # The generic `/sigma` label: the value IS sigma.
            params = np.concatenate([beta, [sigma]])
            scale_jacobian = 1.0
        if scale_jacobian != 1.0:
            cov = cov.copy()
            cov[k, :] *= scale_jacobian
            cov[:, k] *= scale_jacobian
        if cov.shape != (k + 1, k + 1):
            cov = np.full((k + 1, k + 1), np.nan)

        # Stata (tobit.ado, StataNow 19.5):
        #     df_m = e(rank) - 1 - hascons        rank = k + 1
        #     df_r = e(N) - e(df_m)
        # so the estimated scale consumes no degree of freedom and, when there is
        # a constant, neither does the intercept.  Verified on five datasets
        # spanning N/k = 74/3, 200/2, 350/4, 500/6, 120/3 and on `noconstant`.
        hascons = 1 if any(
            name in ("Intercept", "_cons", "const") for name in self._param_names
        ) else 0
        df_m = float(k - hascons)
        df_r = float(n - df_m)

        e: dict[str, Any] = {
            "N": n,
            # ``tobit.sthlp:254-256`` names the censoring counts ``e(N_unc)``,
            # ``e(N_lc)`` and ``e(N_rc)`` -- capital N, abbreviations unc/lc/rc.
            # These used to be spelled ``n_uncensored``/``n_left``/``n_right``,
            # which no Stata consumer would look for.  The misspelled aliases are
            # GONE rather than kept: leaving them in means ``e()`` reports keys
            # Stata does not have, and the whole point of the rename is that the
            # reported surface matches Stata's.
            "N_unc": int(uncensored.sum()),
            "N_lc": int(left.sum()),
            "N_rc": int(right.sum()),
            "df_m": df_m,
            "df_r": df_r,
            "rank": k + 1,
            # ``tobit.ado:153``: ``ereturn scalar k_aux = 1``.  The one auxiliary
            # parameter is ``lnsigma``; Stata uses this to print the LR test with
            # ``df_m`` degrees of freedom while ``rank`` covers the slopes, the
            # intercept AND lnsigma.
            "k_aux": 1,
            # ``tobit.ado:145-149`` sets the pair explicitly:
            #   ereturn local marginsok    default XB Pr(passthru) E(passthru) \
            #                              YStar(passthru)
            #   ereturn local marginsnotok
            # The three ``(passthru)`` entries take an argument (a censoring point), so
            # they are recorded with that suffix exactly as Stata writes them.  The
            # ``marginsnotok`` macro is set EMPTY -- nothing is forbidden, which is why
            # it is recorded as an empty string rather than omitted: ``margins`` uses the
            # key's presence to know the command spoke about this at all.
            "marginsok": "default XB Pr(passthru) E(passthru) YStar(passthru)",
            "marginsnotok": "",
            # ``tobit.ado:127``: ``ereturn local title "Tobit regression"``.
            "title": "Tobit regression",
            "ll": llf,
            "ll_0": ll0,
            "chi2": chi2,
            "chi2type": "LR",
            "p": float(stats.chi2.sf(chi2, df_m)) if df_m > 0 else float("nan"),
            "r2_p": pseudo_r2,
            "sigma": sigma,
            "var_e": sigma**2,
            "converged": int(converged),
            # ``tobit.ado:131-132`` stores the censoring limits as ``e(llopt)`` and
            # ``e(ulopt)`` -- the LOWER and UPPER LIMIT options as typed.  They were
            # previously called ``lower``/``upper`` here, which is descriptive but
            # is not the name Stata uses, so ``e(llopt)`` read as missing.
            "llopt": self._lower,
            "ulopt": self._upper,
            # e(vce): the OBSERVED INFORMATION is Stata's spelling for this, and `vce(robust)` /
            # `vce(cluster g)` each replace it. The macro was simply missing on the unweighted path,
            # so `result.e["vce"]` raised KeyError while the standard errors themselves were right.
            "vce": vce_label,
            "vcetype": "" if vce_label == "oim" else "Robust",
        }

        results = StataResults(
            params=params,
            param_names=names,
            cov=cov,
            resid=self._y - self._X @ beta,
            fittedvalues=self._X @ beta,
            nobs=n,
            df_resid=df_r,
            df_model=df_m,
            dist="t",
            model_name=self._stata_command,
            cov_type=requested,
            e=e,
            design_matrix=(self._X, list(self._param_names)),
            model_data=self._model_data,
        )
        #: ``tobit.sthlp`` documents e(depvar); ``StataResults.e`` falls back to
        #: ``response_name``, so recording it here is what makes that work.
        response = getattr(self, "_response_name", None)
        if response:
            results.response_name = str(response)
            results.e["depvar"] = str(response)
        # `tobit ..., eform` EXPONENTIATES THE REGRESSION EQUATION ONLY.
        # MEASURED on StataNow 19.5 (`tobit y x, ll(0) eform`): x -> 1.4253, _cons -> 3.955244,
        # while `var(e.y)` stays .63628, and Stata prints
        #   'Note: Estimates are transformed only in the first equation.'
        # The scale parameter keeps its raw value and its raw interval, so this is the same
        # per-row rule as `ologit ..., or` (round 135) rather than one transform over the table.
        if eform:
            _apply_tobit_eform(results)
        return results

    # -------------------------------------------------------------- internals
    def _variance_newton(self, maxiter):
        """Stata tobit uses the censored response for OLS and iterates in variance."""
        from .discrete import _newton_iterations

        observed = np.clip(self._y, self._lower, self._upper)
        offset = getattr(self, "_offset", None)
        if offset is not None:
            observed = observed - np.asarray(offset).reshape(-1)
        beta = np.linalg.lstsq(self._X, observed, rcond=None)[0]
        variance = np.mean((observed - self._X @ beta) ** 2)
        if variance <= 0:
            return None

        def log_scale(t):
            return np.r_[t[:-1], 0.5 * np.log(t[-1])]

        def score(t):
            g = self._score(log_scale(t))
            g[-1] /= 2 * t[-1]
            return g

        def hessian(t):
            theta = log_scale(t)
            h = self._information(theta, len(beta))
            h[-1, -1] -= 2 * self._score(theta)[-1]
            h[-1, :] /= 2 * t[-1]
            h[:, -1] /= 2 * t[-1]
            return h

        solution = _newton_iterations(
            np.r_[beta, variance], maxiter,
            lambda t: self._loglike(log_scale(t)) if t[-1] > 0 else -np.inf,
            score, hessian, allow_nonconcave=True,
        )
        if solution is None:
            return None
        params, iterations = solution
        np.linalg.cholesky(-hessian(params))
        theta = log_scale(params)
        return optimize.OptimizeResult(
            x=theta, fun=-self._loglike(theta), success=True, nit=iterations,
            message="converged in variance coordinates",
        )

    def _observed_information(self, theta: np.ndarray, k: int, *, variance=False) -> np.ndarray:
        """Covariance of ``[beta, ln sigma]``: inverse of ``-H`` at ``theta``."""

        hessian = self._information(theta, k)
        if variance:
            # Keep the scale change's second derivative at a nonzero score.
            hessian[-1, -1] -= 2 * self._score(theta)[-1]
        hessian = (hessian + hessian.T) / 2.0
        try:
            cov = np.linalg.inv(-hessian)
        except np.linalg.LinAlgError:
            cov = np.linalg.pinv(-hessian)
        if not np.all(np.isfinite(cov)):
            raise ConvergenceError(
                "tobit: the observed information matrix is not invertible; the "
                "model is likely not identified (check censoring limits and "
                "collinearity)"
            )
        return cov

    def _information(self, theta: np.ndarray, k: int) -> np.ndarray:
        """Analytic Hessian of the log-likelihood at ``[beta, ln sigma]``.

        The likelihood mixes three regimes (uncensored density, left- and
        right-censored normal probabilities), and their cross-derivatives with
        respect to ``beta`` and the scale do not vanish.  A central-difference
        Hessian at the old ``step=1e-5`` lost enough digits on the mixed block
        to leave every coefficient standard error 8.9e-5 away from Stata; the
        analytic form below is exact up to the floating-point sum.

        Write ``ell = ln sigma``, ``z_c`` for the censored index of an
        observation and ``lam = phi(z)/Phi(z)``.  With ``s = +1`` for a left
        censoring limit and ``s = -1`` for a right one, so that the contribution
        is always ``ln Phi(z_c)`` with ``z_c = s (limit - x'b)/sigma``::

            d ln Phi(z_c)/d b   = -s lam x / sigma
            d2/db db'           = -lam (z_c + lam) x x' / sigma^2
            d/d ell             = -lam z_c
            d2/d ell2           = -lam (z_c + lam) z_c^2 + lam z_c
            d2/d b d ell        =  s lam x (1 - z_c (z_c + lam)) / sigma

        and, for an uncensored observation with ``r = (y - x'b)/sigma``::

            d2/db db'  = -x x'/sigma^2,   d2/db d ell = -2 r x/sigma,
            d2/d ell2  = -2 r^2
        """

        beta = np.asarray(theta[:k], dtype=float)
        sigma = float(np.exp(theta[k]))
        xb = self._X @ beta
        left, right, uncensored = self._censoring()

        hessian = np.zeros((k + 1, k + 1), dtype=float)

        # -- uncensored observations: Gaussian density ----------------------
        if uncensored.any():
            r = (self._y[uncensored] - xb[uncensored]) / sigma
            Xu = self._X[uncensored]
            hessian[:k, :k] -= (Xu.T @ Xu) / sigma**2
            hessian[:k, k] -= 2.0 * (Xu.T @ r) / sigma
            hessian[k, :k] = hessian[:k, k]
            hessian[k, k] -= 2.0 * float(r @ r)

        # -- censored observations: ln Phi(+-z) -----------------------------
        for mask, sign, limit in (
            (left, 1.0, self._lower),
            (right, -1.0, self._upper),
        ):
            if limit is None or not mask.any():
                continue
            z = sign * (float(limit) - xb[mask]) / sigma
            lam = np.exp(stats.norm.logpdf(z) - stats.norm.logcdf(z))
            Xc = self._X[mask]
            # -lam (z + lam) multiplies x x' / sigma^2; the sign is folded in.
            weight = -lam * (z + lam)
            hessian[:k, :k] += (Xc.T * weight) @ Xc / sigma**2
            # d2 / d b d ell
            cross = sign * lam * (1.0 - z * (z + lam)) / sigma
            hessian[:k, k] += Xc.T @ cross
            hessian[k, :k] = hessian[:k, k]
            hessian[k, k] += float(
                np.sum(-lam * (z + lam) * z**2 + lam * z)
            )

        return hessian

    def _newton_polish(
        self,
        theta: np.ndarray,
        objective: Any,
        k: int,
        *,
        maxiter: int = 100,
        max_steps: int = 50,
    ) -> tuple[np.ndarray, float] | None:
        """Newton-Raphson on the analytic score, returning ``(theta, loglike)``.

        Returns ``None`` when the iteration cannot be taken (singular
        information, a non-finite value, or no improvement after backtracking);
        the caller then keeps the optimiser's answer, so this can only improve
        the estimate, never break a case that used to fit.
        """

        x = np.asarray(theta, dtype=float).copy()
        value = -objective(x)
        if not np.isfinite(value):
            return None
        for _ in range(min(max_steps, maxiter)):
            score = self._score(x)
            if not np.all(np.isfinite(score)):
                return None
            if float(np.max(np.abs(score))) <= 1e-12:
                break
            hessian = self._information(x, k)
            try:
                # Newton step for a maximum: x+ = x - H^-1 s (H of the
                # log-likelihood is negative definite at the optimum).
                step = -np.linalg.solve(hessian, score)
            except np.linalg.LinAlgError:
                return None
            if not np.all(np.isfinite(step)):
                return None
            # Backtracking: a Newton step on a non-concave region can overshoot.
            scale = 1.0
            improved = False
            for _ in range(40):
                candidate = x + scale * step
                value_candidate = -objective(candidate)
                if np.isfinite(value_candidate) and value_candidate >= value:
                    x, value = candidate, value_candidate
                    improved = True
                    break
                scale *= 0.5
            if not improved:
                break
            if scale * float(np.max(np.abs(step))) <= 1e-14 * max(
                1.0, float(np.max(np.abs(x)))
            ):
                break
        return x, value

    def _null_loglike(self, k: int) -> float:
        """Log-likelihood of the intercept-only model (for LR chi2 / pseudo R2)."""

        ones = np.ones((self._y.size, 1))
        original_X, original_names = self._X, self._param_names
        try:
            self._X = ones
            self._param_names = ["_cons"]
            beta0, *_ = np.linalg.lstsq(ones, self._y, rcond=None)
            sigma0 = max(float(np.std(self._y - ones @ beta0)), 1e-3)
            theta0 = np.array([float(beta0[0]), np.log(sigma0)])

            def objective(theta: np.ndarray) -> float:
                value = self._loglike(theta)
                return -value if np.isfinite(value) else 1e12

            result = optimize.minimize(
                objective, theta0, method="BFGS", options={"maxiter": 1000}
            )
            return float(self._loglike(np.asarray(result.x, dtype=float)))
        finally:
            self._X, self._param_names = original_X, original_names


def _numerical_gradient(func: Any, x: np.ndarray, step: float = 1e-6) -> np.ndarray:
    """Central-difference gradient; used by the weighted path's Newton polish."""

    point = np.asarray(x, dtype=float)
    gradient = np.zeros(point.size)
    for position in range(point.size):
        delta = step * max(abs(point[position]), 1.0)
        up, down = point.copy(), point.copy()
        up[position] += delta
        down[position] -= delta
        gradient[position] = (func(up) - func(down)) / (2.0 * delta)
    return gradient


def _numerical_hessian(func: Any, x: np.ndarray, step: float = 1e-5) -> np.ndarray:
    """Delegate to the shared rule (R6.1); see least_squares.numerical_hessian."""

    return numerical_hessian(func, x, step=step)
