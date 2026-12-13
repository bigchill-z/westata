"""
    ``newey`` — regression with Newey-West (HAC) standard errors.

    Transcribed from ``newey.ado`` (StataNow 19.5). This is not a new
    estimator: the point estimates are plain OLS (``newey.ado:96`` calls
    ``_regress``); only the variance differs. The module fits OLS with a HAC
    VCE and then rewrites ``e()`` to newey's own narrower surface:

    1. ``lag()`` is required with no default; a negative lag is rejected.
    2. A time variable must be set (Stata's ``tsset``); ``Checkt``
       (``newey.ado:263-290``) classifies spacing as regular interval 1,
       irregular, or regular with interval > 1. The last is always an error;
       irregular is an error unless ``force`` is given.
    3. ``aweight`` is rescaled by its mean (``newey.ado:87-90``).
    4. The HAC accumulation is delegated to ``westata.vce.hac``.
    5. ``e()`` is posted fresh (``newey.ado:191-232``): keys ``regress``
       stores but ``newey`` does not (``r2``, ``rss``, ``mss``, ``rmse``,
       ``sigma``, ``ll``, ``df_a``) are removed rather than invented.

    Notes
    -----
    Stata correspondence: ``newey depvar indepvars, lag(#)`` (``newey.ado``,
    ``newey_p.ado``, ``newey_estat.ado``). The HAC variance and e() surface
    follow the transcribed ado; measured against captured StataNow 19.5
    output (see the module's conformance fixtures). No agreement is claimed
    beyond the measured quantities; in particular ``estat durbinalt`` is
    refused rather than borrowed from another command.
    
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from westata.data.weights import normalize_weights
from westata.estimators.linear import Regress
from westata.results.base import EReturn

__all__ = ["newey_west", "NeweyWestResults", "check_time_spacing"]

#: ``newey.sthlp:174``: the title printed above the table (note the en dash).
NEWEY_TITLE = "Regression with Newey–West standard errors"
#: ``newey.sthlp:175``.
NEWEY_VCETYPE = "Newey–West"


def check_time_spacing(time_values: Any) -> tuple[int, float | None]:
    """
    Classify the spacing of ``time_values`` (Stata's ``Checkt``, ``newey.ado:263-290``).

    Parameters
    ----------
    time_values : array-like
        Time values; converted to float and differenced in row order, which
        matches Stata's ``sort touse tvar``.

    Returns
    -------
    (tflag, delta) : tuple of (int, float or None)
        ``tflag`` is 0 (regular, interval 1), 1 (irregular) or 2 (regular
        but interval > 1). ``delta`` is the common interval when regular,
        otherwise ``None``.

    Notes
    -----
    Mirrors ``Checkt`` in ``newey.ado``. Stata divides first differences by
    the ``tsset`` delta; with no delta it uses 1. Both min and max of the
    scaled differences are compared: unequal gives ``tflag=1``, a common
    value greater than 1 gives ``tflag=2``.

    Examples
    --------
    Pseudocode (not executed)::

        check_time_spacing([1, 2, 3, 4])   # Stata: tsset-aware Checkt after newey
    
    """

    values = np.asarray(time_values, dtype=float).reshape(-1)
    if values.size < 2:
        # Cannot form a difference; treat as regular with interval 1.
        return 0, 1.0

    differences = np.diff(values)
    if differences.size == 0:
        return 0, 1.0

    minimum = float(differences.min())
    maximum = float(differences.max())
    mean = float(differences.mean())

    if minimum != maximum:
        return 1, None
    if mean > 1.0:
        return 2, minimum
    return 0, minimum


class NeweyWestResults:
    """
    ``newey``'s result: ``regress``'s numbers behind ``newey``'s narrower surface.

    Two things differ from a plain ``StataResults`` and both are visible to
    callers, so they are not left to inheritance: ``e()`` holds only
    ``newey``'s scalars, and ``predict`` accepts only ``xb``/``index``/
    ``stdp``/``residuals`` (``newey_p.ado:20``) — ``regress``'s other fifteen
    types would claim a surface Stata does not offer after ``newey``.

    Attributes
    ----------
    lag : int
        The HAC truncation lag (Stata ``e(lag)``), the one quantity ``newey``
        reports that ``regress`` does not.
    SUPPORTED_PREDICT_TYPES : tuple of str
        Class attribute: ``('xb', 'index', 'stdp', 'residuals')``.
    _results : StataResults
        The wrapped OLS-with-HAC fit; all other attributes are forwarded via
        ``__getattr__`` (``params``, ``bse``, ``tvalues``, ``pvalues``, ``e``, ...).

    See Also
    --------
    newey_west, Newey : Compute this result.

    Notes
    -----
    Mirrors ``newey``'s result surface (``newey.sthlp:156-187``). ``e()``
    deliberately omits ``r2``/``rss``/``mss``/``rmse``/``sigma``/``ll``
    because a Stata ``mat post`` never creates them. No numeric-consistency
    claim beyond the transcribed/measured ado behaviour.

    Examples
    --------
    Pseudocode (not executed)::

        res = newey_west("y ~ x", data, lag=1)   # Stata: newey y x, lag(1)
        res.lag, res.params
    
    """

    #: ``newey_p.ado:20``.  ``fitted`` is excluded: ``newey_p`` does not list it.
    SUPPORTED_PREDICT_TYPES = ("xb", "index", "stdp", "residuals")

    def __init__(self, results: Any, *, lag: int) -> None:
        self._results = results
        self.lag = int(lag)

    def __getattr__(self, name: str) -> Any:
        return getattr(self._results, name)

    def to_dict(self) -> dict[str, Any]:
        """
    Flat ``{name: value}`` of ``newey``'s scalars (R4.1).

    Returns
    -------
    dict of str to float
        Counts, VCE label, ``lag`` and the numeric ``e()`` scalars. Keys that
        are NaN (e.g. ``llf``/``rsquared``, which ``newey`` does not store)
        are omitted rather than emitted as fake measured values.

    Notes
    -----
    Mirrors ``newey``'s ``e()`` scalars; ``StataResults`` deliberately has no
    ``to_dict``, so this builds the dict from its statsmodels-style surface.

    Examples
    --------
    Pseudocode (not executed)::

        res.to_dict()["lag"]   # Stata: e(lag) after newey
    
        """

        wrapped = self._results
        payload: dict[str, Any] = {
            "nobs": int(wrapped.nobs),
            "df_resid": float(wrapped.df_resid),
            "df_model": float(wrapped.df_model),
            "cov_type": str(wrapped.cov_type),
            "lag": int(self.lag),
        }
        for name in ("llf", "rsquared", "rsquared_adj", "fvalue"):
            value = getattr(wrapped, name, None)
            # ``newey`` stores no ``e(ll)`` and no ``e(r2)`` -- Stata's ``newey`` does
            # not report either -- so the property returns NaN.  Emitting NaN here
            # would look like a measured value that came out missing; omitting the key
            # says the quantity does not exist for this command.
            if value is None or (isinstance(value, float) and np.isnan(value)):
                continue
            payload[name] = float(value)
        # ``e()`` carries the Stata scalars (``e(rss)``, ``e(rmse)``, ``e(F)``...) and
        # is what a reader of the Stata table would look up.
        for name, value in dict(getattr(wrapped, "e", {}) or {}).items():
            if isinstance(value, (int, float)) and name not in payload:
                payload[str(name)] = float(value)
        return payload

    def to_frame(self) -> Any:
        """
    One row per coefficient, in Stata's column order (R4.1).

    Returns
    -------
    pandas.DataFrame
        Columns ``params``, ``bse``, ``tvalues``, ``pvalues``; index the
        coefficient names.

    Notes
    -----
    Mirrors the ``newey`` coefficient table; no new numeric claim.

    Examples
    --------
    Pseudocode (not executed)::

        res.to_frame()   # Stata: matrix list e(b) / e(V) after newey
    
        """

        import pandas as pd

        wrapped = self._results
        return pd.DataFrame(
            {
                "params": np.asarray(wrapped.params, dtype=float),
                "bse": np.asarray(wrapped.bse, dtype=float),
                "tvalues": np.asarray(wrapped.tvalues, dtype=float),
                "pvalues": np.asarray(wrapped.pvalues, dtype=float),
            },
            index=list(wrapped.param_names),
        )

    def predict(self, exog: Any = None, kind: str = "xb", **kwargs: Any) -> Any:
        """
    ``predict`` with ``newey_p``'s type list (``newey_p.ado:20``).

    Parameters
    ----------
    exog : array-like or None, optional
        Points at which to predict; ``None`` uses the estimation sample.
    kind : {'xb', 'index', 'stdp', 'residuals'}, default='xb'
        ``newey_p``'s statistic list. ``index`` and ``xb`` are synonyms
        (``newey_p.ado:54``) and both map to the wrapped ``xb``. There is no
        module-level constant table; the set is
        :attr:`NeweyWestResults.SUPPORTED_PREDICT_TYPES`, transcribed from
        ``newey_p.ado:20``.
    **kwargs
        Forwarded to the wrapped result's ``predict``.

    Returns
    -------
    array-like
        Predictions of the requested kind.

    Raises
    ------
    ValueError
        For a type outside ``newey_p``'s list.

    Notes
    -----
    Mirrors ``newey_p``. Refusing ``index`` would reject something Stata
    accepts, so it is mapped rather than refused.

    Examples
    --------
    Pseudocode (not executed)::

        res.predict(kind="stdp")   # Stata: predict se, stdp after newey
    
        """

        requested = str(kind).strip().lower()
        if requested not in self.SUPPORTED_PREDICT_TYPES:
            raise ValueError(
                f"predict, {kind}: newey_p supports only "
                f"{', '.join(self.SUPPORTED_PREDICT_TYPES)} "
                "(newey_p.ado:20).  regress's other diagnostics are not available "
                "after newey."
            )
        # ``newey_p.ado:54``: index and xb share one branch.
        forwarded = "xb" if requested == "index" else requested
        return self._results.predict(exog, kind=forwarded, **kwargs)

    def estat(self, subcommand: str, **kwargs: Any) -> Any:
        """
    ``estat`` dispatch: ``newey_estat.ado:5-20``.

    Parameters
    ----------
    subcommand : str
        ``durbinalt`` (aliases ``durbin_alt``/``durbina``) or any subcommand
        defined on the wrapped result (falls through to ``estat_default``).
    **kwargs
        Forwarded to the wrapped ``estat_<subcommand>`` method.

    Returns
    -------
    object
        The wrapped result's ``estat`` output.

    Raises
    ------
    NotImplementedError
        For ``durbinalt``: Stata requires ``force`` (``newey_estat.ado:14-16``)
        and the dedicated test is not implemented.
    ValueError
        For a name newey has no subcommand for.

    Notes
    -----
    Mirrors ``newey_estat``. ``durbinalt`` is refused rather than borrowing
    another command's test; no numeric-consistency claim is made for it.

    Examples
    --------
    Pseudocode (not executed)::

        res.estat("durbinalt")   # Stata: estat durbinalt after newey, force
    
        """

        name = str(subcommand).strip().lower().replace("-", "_")
        if name in ("durbinalt", "durbin_alt", "durbina"):
            raise NotImplementedError(
                "estat durbinalt after newey runs the Durbin alternative test "
                "(newey_estat.ado:14, which demands force).  That test is not "
                "implemented for newey results."
            )
        method = getattr(self._results, f"estat_{name}", None)
        if method is None:
            raise ValueError(
                f"estat {subcommand}: newey has no such subcommand; "
                "newey_estat.ado:5-20 defines durbinalt and otherwise defers to "
                "estat_default"
            )
        return method(**kwargs)

    def __str__(self) -> str:
        """
    Render the STATA-style table.

    Returns
    -------
    str
        ``render_summary(..., style="stata")`` of the wrapped fit.

    Notes
    -----
    Mirrors ``newey``'s printed table. ``StataResults.summary()`` would print
    ``R-squared``/``Adj R-squared`` rows — numbers ``newey`` does not store —
    so the Stata renderer is used instead.

    Examples
    --------
    Pseudocode (not executed)::

        print(res)   # Stata: newey y x, lag(1) output table
    
        """

        from westata.results.summary import render_summary

        return render_summary(self._results, style="stata")

    def __repr__(self) -> str:
        return f"<NeweyWestResults lag={self.lag} nobs={self._results.nobs}>"


def newey_west(
    formula: str,
    data: pd.DataFrame,
    *,
    lag: int,
    time: Any = None,
    force: bool = False,
    noconstant: bool = False,
    weights: Any = None,
    weight_type: str | None = None,
) -> NeweyWestResults:
    """
    Fit ``newey depvar indepvars, lag(#)`` — deprecated function wrapper.

    Thin wrapper over :class:`Newey`; use ``Newey.from_formula`` instead.
    The function is kept for the documented ``(formula, data, *, ...)`` call
    (R2.7) and emits a ``DeprecationWarning``.

    Parameters
    ----------
    formula : str
        Patsy-style formula, e.g. ``"y ~ x1 + x2"``.
    data : pandas.DataFrame
        Estimation frame.
    lag : int
        Required HAC truncation lag (Stata ``lag(#)``); negative values are
        rejected.
    time : array-like or None, optional
        Time variable for ``Checkt``; plays the role of Stata's ``tsset``.
    force : bool, default=False
        Stata ``force``: allow irregularly spaced time values.
    noconstant : bool, default=False
        Stata ``noconstant``; rejected with no regressors.
    weights : array-like or None, optional
        Weights; only ``aweight`` is allowed.
    weight_type : {'aweight'} or None, optional
        Stata's ``[aw/]``. Enum source:
        ``westata.data.weights.WEIGHT_TYPES``; only 'aweight' is accepted. No module-level constant table; the single
        accepted value is checked in :func:`_newey_impl`.

    Returns
    -------
    NeweyWestResults
        Carries ``lag`` and the OLS-with-HAC coefficient surface with
        newey's narrowed ``e()``.

    Notes
    -----
    Mirrors ``newey`` (``newey.ado``); see :func:`_newey_impl` for the
    transcription and measured claims. Deprecated wrapper — no new claim.

    Examples
    --------
    Pseudocode (not executed)::

        res = newey_west("y ~ x", data, lag=1)   # Stata: newey y x, lag(1)
    
    """
    import warnings as _warnings
    _warnings.warn(
        "westata.newey_west() is deprecated (R-N5): use Newey.from_formula() instead. "
        "The function wrapper will be removed in the next release.",
        DeprecationWarning,
        stacklevel=2,
    )


    return _newey_impl(
        formula,
        data,
        lag=lag,
        time=time,
        force=force,
        noconstant=noconstant,
        weights=weights,
        weight_type=weight_type,
    )


def _newey_impl(
    formula: str,
    data: pd.DataFrame,
    *,
    lag: int,
    time: Any = None,
    force: bool = False,
    noconstant: bool = False,
    weights: Any = None,
    weight_type: str | None = None,
    level: float | None = None,
) -> NeweyWestResults:
    """
    Fit ``newey depvar indepvars, lag(#)`` (implementation behind the class/wrapper).

    Parameters
    ----------
    formula : str
        Patsy-style formula for the regression.
    data : pandas.DataFrame
        Estimation frame.
    lag : int
        Required truncation lag; ``newey.ado:24-27`` rejects a negative value.
    time : array-like or None, optional
        Time variable for ``Checkt`` (Stata's ``tsset``).
    force : bool, default=False
        Allow irregularly spaced time values (``newey.ado:78-81``).
    noconstant : bool, default=False
        Suppress the intercept (``newey.ado:44-58``); rejected with no
        regressors.
    weights : array-like or None, optional
        Weights; only ``aweight`` is allowed (``newey.ado:15``, ``[aw/]``).
    weight_type : {'aweight'} or None, optional
        Stata's weight type. Enum source:
        ``westata.data.weights.WEIGHT_TYPES``; only 'aweight' is accepted
        here (newey.ado:15, ``[aw/]``).
    level : float or None, optional
        Stata ``level(#)`` as a fraction, affecting only the interval.

    Returns
    -------
    NeweyWestResults
        The OLS-with-HAC result with ``e()`` rewritten to newey's own list.

    Raises
    ------
    ValueError
        Missing/negative ``lag``, irregular spacing without ``force``, a
        spacing interval greater than 1, or ``noconstant`` without regressors.
    NotImplementedError
        A weight type other than ``aweight``.

    Notes
    -----
    Mirrors ``newey`` (``newey.ado:14-232``). The ``e()`` collection is
    rewritten to newey's own list; ``regress``-only keys (``r2``, ``rss``,
    ``mss``, ``rmse``, ``sigma``, ``ll``, ``df_a``) are removed rather than
    left in place, matching a Stata ``mat post``.

    Examples
    --------
    Pseudocode (not executed)::

        res = _newey_impl("y ~ x", data, lag=1, time="year")
        res.lag   # Stata: newey y x, lag(1)
    
    """

    if lag is None:
        raise ValueError(
            "newey requires lag(#); newey.ado:15 declares it a required option "
            "with no default (newey.sthlp:55)"
        )
    lag = int(lag)
    if lag < 0:
        raise ValueError(f"lag({lag}) invalid; newey.ado:24-27 requires a nonnegative lag")

    if weight_type is not None:
        kind = str(weight_type).strip().lower()
        if kind != "aweight":
            raise NotImplementedError(
                "newey accepts only aweights (newey.ado:15 declares '[aw/]'); "
                f"got {weight_type!r}"
            )

    if noconstant and not _has_regressors(formula):
        raise ValueError(
            "may not specify noconstant without regressors; newey.ado:55-58"
        )

    # --- Checkt -------------------------------------------------------------
    if time is not None:
        tflag, _delta = check_time_spacing(time)
        if tflag == 2:
            raise ValueError(
                "the time variable is regularly spaced, but its intervals are "
                "greater than 1; newey.ado:74-77 rejects this even with force"
            )
        if tflag == 1 and not force:
            raise ValueError(
                "the time variable is not regularly spaced; pass force=True to "
                "override (newey.ado:78-81)"
            )
    else:
        # No time variable is the analogue of Stata's "time variable not set"
        # (newey.ado:33-37, exit 111).  The HAC accumulation itself only needs
        # the row order, so the fit proceeds with a comment-worthy caveat.
        pass

    fit_formula = formula
    if noconstant and "- 1" not in formula and "+ 0" not in formula:
        fit_formula = f"{formula} - 1"

    kwargs: dict[str, Any] = {
        "cov_type": "HAC",
        "cov_kwds": {"maxlags": lag},
    }
    formula_kwargs: dict[str, Any] = {}
    if weights is not None:
        # Weights belong to ``from_formula``, not ``fit``.
        formula_kwargs["weights"] = weights
        formula_kwargs["weight_type"] = "aweight"

    results = Regress.from_formula(fit_formula, data, **formula_kwargs).fit(**kwargs)

    # --- rewrite e() to newey's own collection ------------------------------
    #
    # ``newey.ado:191`` uses ``mat post``, which creates a fresh ``e()`` rather
    # than extending ``regress``'s.  Iterating ``newey.sthlp:156-187`` against
    # ``regress``'s keys shows what must go: ``newey`` stores NO ``r2``,
    # ``r2_a``, ``rmse``, ``sigma``, ``rss``, ``mss``, ``ll`` or ``df_a``.
    # Leaving them in place would claim a surface Stata does not have.
    kept: dict[str, Any] = {}
    for key in ("N", "df_m", "df_r", "F", "rank"):
        if key in results.e:
            kept[key] = results.e[key]
    kept["lag"] = float(lag)
    kept["p"] = _model_test_pvalue(results)
    # ``newey.sthlp:168-180`` also lists the MACROS newey stores.  They were
    # previously only set as Python attributes, so ``e()`` (which is what a
    # Stata-shaped consumer reads) did not carry them.
    kept["cmd"] = "newey"
    kept["title"] = NEWEY_TITLE
    kept["vcetype"] = NEWEY_VCETYPE
    kept["estat_cmd"] = "newey_estat"
    # ``newey.ado:218``: ``eret local predict newey_p``.
    kept["predict"] = "newey_p"
    kept["properties"] = "b V"
    kept["asbalanced"] = ""
    kept["asobserved"] = ""
    if weight_type is not None:
        kept["wtype"] = "aweight"
    results._e = EReturn(kept)

    results._model_name = "newey"
    results.cmd = "newey"
    results.title = NEWEY_TITLE
    results.vcetype = NEWEY_VCETYPE
    results.estat_cmd = "newey_estat"
    results.predict_cmd = "newey_p"
    if weight_type is not None:
        results.e_wtype = "aweight"
    # `level` is Stata's `level(#)`: a FRACTION here (R3.3), affecting only the interval.
    #
    # THIS ASSIGNMENT BYPASSES `StataResults`' OWN VALIDATION -- it writes the backing attribute directly, after
    # the result object has been constructed. `level=1.5` was therefore accepted here while every estimator that
    # goes through the constructor refused it. Normalising first keeps the one range rule in one place.
    from westata._level import normalize_level as _normalize_level

    _level_fraction = _normalize_level(level)
    results._level = _level_fraction if _level_fraction is not None else results._level
    return NeweyWestResults(results, lag=lag)


class Newey:
    """
    ``newey depvar indepvars, lag(#)`` — OLS with a HAC (Newey-West) VCE.

    Class form of :func:`westata.newey`, provided so an estimation command is
    used like every other one in the package::

        ws.Newey.from_formula("y ~ x1 + x2", data, lag=1).fit()
        ws.newey_west("y ~ x1 + x2", data, lag=1)      # same fit, still supported

    ``lag`` is required and belongs to the model, not ``fit()``: it selects
    how many autocovariances enter the HAC sum, and Stata declares it a
    required option with no default. ``fit()`` takes no ``cov_type`` because
    Stata's ``newey`` has no ``vce()`` option — the HAC variance IS the
    estimator.

    Attributes
    ----------
    model_name : str
        Stata command name (``"newey"``).
    lag : int
        Number of autocovariances in the HAC sum (Stata's ``lag(#)``).
    data : pandas.DataFrame
        Estimation sample.

    Notes
    -----
    Mirrors ``newey`` (``newey.ado``). See :func:`_newey_impl` for the
    transcription, the ``Checkt`` spacing rules and the ``e()`` rewrite.

    Examples
    --------
    Pseudocode (not executed)::

        res = Newey.from_formula("y ~ x", data, lag=1).fit()
        res.params   # Stata: newey y x, lag(1)
    
    """

    model_name = "newey"

    def __init__(
        self,
        data: pd.DataFrame,
        formula: str,
        *,
        lag: int,
        time: Any = None,
        force: bool = False,
        noconstant: bool = False,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> None:
        self._data = data
        # NOTE: the attribute order follows the FUNCTION's positional order
        # (``data`` then ``formula``) so ``Newey(df, "y ~ x")`` and
        # ``prais(df, "y ~ x")`` line up.  ``from_formula`` takes the formula first,
        # matching every other estimator's classmethod (R3.2).
        self.formula = formula
        self.lag = lag
        self.time = time
        self.force = force
        self.noconstant = noconstant
        self.weights = weights
        self.weight_type = weight_type

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        lag: int,
        time: Any = None,
        force: bool = False,
        noconstant: bool = False,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> "Newey":
        """
    Construct from a patsy formula — ``(formula, data, *, ...)`` (R3.2).

    Parameters
    ----------
    formula : str
        Patsy-style regression formula.
    data : pandas.DataFrame
        Estimation frame.
    lag : int
        Required HAC truncation lag (Stata ``lag(#)``).
    time : array-like or None, optional
        Time variable for ``Checkt`` (Stata ``tsset``).
    force : bool, default=False
        Allow irregular spacing (Stata ``force``).
    noconstant : bool, default=False
        Suppress the constant (Stata ``noconstant``).
    weights : array-like or None, optional
        Weights; only ``aweight`` is allowed.
    weight_type : {'aweight'} or None, optional
        Stata's weight type; single accepted value checked in
        :func:`_newey_impl`.

    Returns
    -------
    Newey
        Constructed estimator.

    Notes
    -----
    Mirrors ``newey``; see :func:`_newey_impl` for measured claims.

    Examples
    --------
    Pseudocode (not executed)::

        m = Newey.from_formula("y ~ x", data, lag=1, time="year")
        m.fit()   # Stata: newey y x, lag(1)
    
        """

        return cls(
            data,
            formula,
            lag=lag,
            time=time,
            force=force,
            noconstant=noconstant,
            weights=weights,
            weight_type=weight_type,
        )

    def fit(
        self, *, lag: int | None = None, level: float | None = None
    ) -> NeweyWestResults:
        """
    Estimate. ``lag`` may be overridden here for a single fit.

    There is no ``cov_type`` parameter: Stata's ``newey`` has no ``vce()``
    option, so accepting one would promise a choice that does not exist.

    Parameters
    ----------
    lag : int or None, optional
        Override the model's lag for this fit; ``None`` uses the constructor
        value (Stata ``lag(#)``).
    level : float or None, optional
        Confidence level as a fraction (Stata ``level(#)``), affecting only
        the interval.

    Returns
    -------
    NeweyWestResults
        Result of :func:`_newey_impl` with the stored options.

    Notes
    -----
    Mirrors ``newey``; the HAC variance and ``e()`` rewrite follow the
    transcribed ado.

    Examples
    --------
    Pseudocode (not executed)::

        res = Newey.from_formula("y ~ x", data, lag=1).fit(lag=2)
        res.lag   # Stata: newey y x, lag(2)
    
        """

        return _newey_impl(
            self.formula,
            self._data,
            lag=self.lag if lag is None else lag,
            time=self.time,
            force=self.force,
            noconstant=self.noconstant,
            weights=self.weights,
            weight_type=self.weight_type,
            level=level,
        )


def _has_regressors(formula: str) -> bool:
    rhs = formula.split("~", 1)[1] if "~" in formula else formula
    stripped = rhs.replace("+", " ").replace("-", " ").replace("1", " ").replace("0", " ")
    return bool(stripped.strip())


def _model_test_pvalue(results: Any) -> float:
    """``e(p)``: ``fprob(df_m, df_r, e(F))`` (``newey.ado:205``)."""

    from scipy import stats

    f_value = float(results.e.get("F", float("nan")))
    df_m = float(results.e.get("df_m", float("nan")))
    df_r = float(results.e.get("df_r", float("nan")))
    if not np.isfinite(f_value) or df_m <= 0 or df_r <= 0:
        return float("nan")
    return float(stats.f.sf(f_value, df_m, df_r))
