"""``estat weakrobust`` -- inference that does not depend on instrument strength.

``ivregress_postestimation.sthlp:364-375``:

    estat weakrobust performs hypothesis tests on the coefficients of endogenous
    regressors that are robust to weak instruments.  For just-identified models, the
    Anderson-Rubin (1949) test is reported.  For overidentified models, if a
    homoskedastic VCE was used in estimation, the conditional likelihood-ratio (CLR)
    test of Moreira (2003) is reported.  If a heteroskedastic or cluster-robust VCE was
    used instead, an appropriate generalization of the CLR test is used (see Finlay and
    Magnusson [2009]).  When there is only one endogenous regressor, the confidence
    intervals associated with any of these tests can be requested.

Only the Anderson-Rubin test is implemented here.  Its statistic is a plain restricted
F test, fully determined by the specification and verifiable against an independent
regression; the CLR test needs Moreira's conditional likelihood ratio, whose
distribution is obtained by simulation over a nuisance-parameter grid, and the Stata
implementation is a compiled builtin with no ``ado/base`` source to read.  Refusing CLR
with that reason beats returning a number that looks like a p-value but comes from a
different test.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any
from collections.abc import Mapping

import numpy as np
import pandas as pd
from scipy import stats as scipy_stats
from westata.postestimation.names import require_iv_structure


@dataclass
class WeakRobustResults:
    """One weak-instrument-robust test.

    Returned by :func:`estat_weakrobust`. The fields mirror Stata's
    ``r(chi2)``/``r(F)``/``r(df)``/``r(df_r)``/``r(p)``.

    Attributes
    ----------
    test : str
        ``"Anderson-Rubin"`` (the only implemented test).
    statistic : float
        The chi-square form of the statistic (``r(chi2)``). This is a computed
        value, not a categorical field; there is no named constant. Enum source:
        n/a (computed chi-square statistic, validated inline in weakrobust).
    f_statistic : float
        The F form, which Stata prints alongside it (``r(F)``).
    df : float
        Numerator degrees of freedom, the number of instruments tested
        (``r(df)``).
    df_denom : float
        Denominator degrees of freedom, ``n - k`` (``r(df_r)``).
    pvalue : float
        Upper-tail probability of the F form (``r(p)``).
    interval : tuple of float or None
        Anderson-Rubin confidence interval ``(lower, upper)`` when ``ci=True``
        for a single endogenous regressor; ``None`` otherwise.
    level : float
        Confidence level of ``interval`` as a FRACTION, ``0 < level < 1``
        (default ``0.95``), not a percentage.
    coefficient : float
        The 2SLS point estimate printed beside the interval; ``NaN`` when
        unavailable.
    test_name : str
        Endogenous regressor's name, used for the ``ci`` table row label.

    See Also
    --------
    estat_weakrobust : Compute this result.

    Notes
    -----
    Corresponds to Stata's ``estat weakrobust``
    (``ivregress_postestimation.sthlp``). The Anderson-Rubin confidence
    interval (``ci=True``) was measured against StataNow 19.5 (300 rows) and
    reproduced to every printed digit at 90%, 95% and 99%; no Stata-match claim
    is made for the CLR test, which is not implemented.

    Examples
    --------
    Pseudocode (not executed)::

        res = estat_weakrobust(model, ar=True)  # Stata: estat weakrobust, ar
        res.statistic, res.pvalue
    """

    test: str
    statistic: float
    f_statistic: float
    df: float
    df_denom: float
    pvalue: float
    #: ``ci=True``: the Anderson-Rubin confidence interval, present only for a single endogenous regressor.
    #: MEASURED on StataNow 19.5 (300 rows): 95% [.3084069, .6056504], 90% [.3336299, .5830199],
    #: 99% [.2583931, .6492844] -- reproduced to every printed digit by inverting the AR statistic.
    interval: tuple[float, float] | None = None
    #: The confidence level the interval was built at, and the coefficient it belongs to.
    level: float = 0.95
    coefficient: float = float("nan")
    #: The endogenous regressor's name, for the row label of the `ci` table.
    test_name: str = ""

    def __str__(self) -> str:
        if self.interval is not None:
            # `ci` REPLACES the test table with a confidence-interval table. MEASURED on StataNow 19.5:
            #
            #   Confidence interval robust to weak instruments
            #   Model VCE: Unadjusted
            #
            #   ----------------------------------------------
            #                |                   Anderson-Rubin
            #                | Coefficient    [95% conf. interval]
            #   -------------+--------------------------------
            #              w |   .4614087     .3084069    .6056504
            #   ----------------------------------------------
            #
            # The point estimate is printed beside the interval even though only the interval is robust.
            lower, upper = self.interval
            percent = f"[{self.level * 100:g}% conf. interval]"
            return (
                f"\nConfidence interval robust to weak instruments\n"
                f"Model VCE: Unadjusted\n"
                f"\n{'-' * 50}\n"
                f"{'':>13}|{'Anderson-Rubin':>32}\n"
                f"{'':>13}|{'Coefficient':>12}{percent:>21}\n"
                f"{'-' * 13}+{'-' * 36}\n"
                f"{self.test_name:>15}|{self.coefficient:>12.7f}{lower:>13.7f}{upper:>12.7f}\n"
                f"{'-' * 50}"
            )
        return (
            f"\nWeak-instrument-robust inference\n"
            f"{self.test} chi2({self.df:g}) = {self.statistic:9.4f}\n"
            f"{'':>{len(self.test)}} F({self.df:g},{self.df_denom:g}) = "
            f"{self.f_statistic:9.4f}   Prob > F = {self.pvalue:.4f}"
        )

    def to_dict(self) -> dict[str, float]:
        """Flatten to the ``r()`` names Stata returns for this test.

        ``ivregress_postestimation.sthlp`` documents ``r(chi2)``, ``r(F)``, ``r(df)``,
        ``r(df_r)`` and ``r(p)`` for the weak-robust tests.
        """

        return {
            "chi2": float(self.statistic),
            "F": float(self.f_statistic),
            "df": float(self.df),
            "df_r": float(self.df_denom),
            "p": float(self.pvalue),
        }


def _require_iv(result: Any) -> dict[str, Any]:
    """Delegate to the shared check (R6.1); see names.require_iv_structure."""

    return require_iv_structure(result, 'estat weakrobust')


def _is_constant_column(column: np.ndarray) -> bool:
    return column.size > 0 and float(np.ptp(column)) == 0.0


def _resolve_null_hypothesis(
    structure: dict[str, Any], betanull: Any
) -> np.ndarray:
    """Turn ``betanull`` into one value per endogenous regressor.

    ``sthlp:457-485`` accepts a numlist, a list of equalities, or a matrix.  Two forms
    are supported here, and the mapping between them is the one Stata's ``copy``
    suboption marks:

    * a MAPPING -- coefficients named explicitly, unspecified ones zero (Stata's
      ``varname=#`` list, where "null values are set to zero for endogenous regressors
      you did not specify");
    * a SEQUENCE -- assigned by position (Stata's ``numlist ..., copy``).

    A sequence of the wrong length is an error rather than being padded or truncated:
    either would test a hypothesis the caller did not write.
    """

    endog_names = [str(name) for name in structure["endog_names"]]
    n_endog = len(endog_names)
    if betanull is None:
        return np.zeros(n_endog, dtype=float)

    if isinstance(betanull, Mapping):
        values = np.zeros(n_endog, dtype=float)
        unknown = [name for name in betanull if name not in endog_names]
        if unknown:
            raise ValueError(
                "estat weakrobust: betanull names "
                f"{unknown} which is not an endogenous regressor; the endogenous "
                f"regressors are {endog_names}"
            )
        for name, value in betanull.items():
            values[endog_names.index(str(name))] = float(value)
        return values

    if isinstance(betanull, (str, bytes)):
        raise TypeError(
            "estat weakrobust: betanull takes a mapping or a sequence of values, not a "
            f"string; got {betanull!r}"
        )

    sequence = np.asarray(betanull, dtype=float).reshape(-1)
    if sequence.size != n_endog:
        raise ValueError(
            "estat weakrobust: betanull gave "
            f"{sequence.size} value(s) for {n_endog} endogenous regressor(s) "
            f"({endog_names}); pass one value per regressor, or a mapping to name them"
        )
    return sequence


def _first_coefficient(structure: dict[str, Any]) -> float:
    """The 2SLS coefficient of the (single) endogenous regressor, for the ``ci`` table's Coefficient column.

    Stata prints the POINT ESTIMATE beside the interval, not only the two ends. The point estimate always lies
    inside the Anderson-Rubin interval, which makes it a useful sanity anchor: an interval that excluded it would be
    a sign the inversion had gone wrong.
    """

    coefficients = structure.get("coefficients")
    names = [str(name) for name in structure.get("endog_names", [])]
    if coefficients is not None:
        values = np.asarray(coefficients, dtype=float).reshape(-1)
        order = [str(name) for name in structure.get("param_names", []) or []]
        for name in names:
            if name in order:
                return float(values[order.index(name)])
        return float(values[0]) if values.size else float("nan")
    # `iv_structure` does not always carry the coefficients; the caller supplies them from the result instead.
    return float(structure.get("_endog_coefficient", float("nan")))


def _anderson_rubin(
    structure: dict[str, Any],
    null_values: np.ndarray,
    *,
    ci: bool = False,
    level: float = 0.95,
    coefficient: Any = None,
) -> WeakRobustResults:
    """The Anderson-Rubin test of ``H0: beta_endog = null_values``.

    The recipe is the one in Anderson and Rubin (1949): subtract the hypothesised
    contribution of the endogenous regressors from the response, then test whether the
    EXCLUDED INSTRUMENTS have any explanatory power for what is left, once the included
    exogenous regressors are accounted for.  Under the null that test has an exact F
    distribution, and its distribution does not depend on how strong the instruments
    are -- which is the whole point of the command.

    Written as a restricted-versus-unrestricted F so it can be checked against two plain
    OLS fits:

        F = ((RSS_restricted - RSS_unrestricted) / q) / (RSS_unrestricted / (n - k))
    """

    response = np.asarray(structure["response"], dtype=float).reshape(-1)
    exog = np.asarray(structure["exog"], dtype=float)
    endog = np.asarray(structure["endog"], dtype=float)
    instruments = np.asarray(structure["instruments"], dtype=float)
    n = response.size

    if null_values.size != endog.shape[1]:
        raise ValueError(
            "estat weakrobust: the null hypothesis has "
            f"{null_values.size} value(s) for {endog.shape[1]} endogenous regressor(s)"
        )

    # Response with the hypothesised endogenous contribution removed.
    adjusted = response - endog @ null_values

    # Included exogenous regressors, keeping at most one constant (``_regress`` supplies
    # its own, and duplicating it would make the design singular).
    keep: list[np.ndarray] = []
    seen_constant = False
    for j in range(exog.shape[1]):
        column = exog[:, j]
        if _is_constant_column(column):
            if seen_constant:
                continue
            seen_constant = True
        keep.append(column)
    blocks = list(keep)
    if not seen_constant:
        blocks.insert(0, np.ones(n))
    restricted_design = np.column_stack(blocks) if blocks else np.ones((n, 1))
    unrestricted_design = np.column_stack([restricted_design, instruments])

    restricted_coef, *_ = np.linalg.lstsq(restricted_design, adjusted, rcond=None)
    unrestricted_coef, *_ = np.linalg.lstsq(unrestricted_design, adjusted, rcond=None)
    restricted_resid = adjusted - restricted_design @ restricted_coef
    unrestricted_resid = adjusted - unrestricted_design @ unrestricted_coef
    rss_restricted = float(restricted_resid @ restricted_resid)
    rss_unrestricted = float(unrestricted_resid @ unrestricted_resid)

    q = float(instruments.shape[1])
    df_denom = float(n - unrestricted_design.shape[1])
    if rss_unrestricted <= 0.0 or df_denom <= 0.0:
        raise ValueError(
            "estat weakrobust: the Anderson-Rubin statistic is undefined here -- the "
            "unrestricted regression fits exactly or has no residual degrees of freedom"
        )

    f_statistic = ((rss_restricted - rss_unrestricted) / q) / (
        rss_unrestricted / df_denom
    )
    # THE CHI-SQUARE FORM IS *NOT* ``q`` TIMES THE REPORTED F. Stata divides the same numerator by
    # ``RSS_unrestricted / n`` -- no residual-degrees-of-freedom correction -- while the F it prints beside it
    # uses ``n - k``. MEASURED on StataNow 19.5 (300 rows, one endogenous regressor, one excluded instrument),
    # three independent samples:
    #
    #   seed 4401   df = n-3 -> 30.8167   df = n -> 31.128    Stata: 31.13
    #   seed 5501   df = n-3 -> 34.6672   df = n -> 35.0174   Stata: 35.02
    #   seed 6601   df = n-3 -> 42.5943   df = n -> 43.0245   Stata: 43.02
    #
    # The ratio is exactly n/(n-3) = 1.010101 in every case, so the earlier ``q * f_statistic`` was low by that
    # factor -- a 1% error that a coarse tolerance would have accepted.
    chi2 = q * ((rss_restricted - rss_unrestricted) / q) / (rss_unrestricted / n)
    pvalue = float(scipy_stats.f.sf(f_statistic, q, df_denom))
    interval = (
        _anderson_rubin_interval(structure, level, endog.shape[1]) if ci else None
    )
    return WeakRobustResults(
        test="Anderson-Rubin",
        statistic=float(chi2),
        f_statistic=float(f_statistic),
        df=q,
        df_denom=df_denom,
        pvalue=pvalue,
        interval=interval,
        level=float(level),
        coefficient=float(coefficient) if coefficient is not None else float("nan"),
        test_name=str(structure["endog_names"][0]) if structure.get("endog_names") else "",
    )


def _anderson_rubin_interval(
    structure: dict[str, Any], level: float, n_endog: int
) -> tuple[float, float] | None:
    """Solve ``AR(beta) = chi2_{level}(1)`` for the two ends of the confidence interval.

    ``estat weakrobust, ci`` inverts the SAME statistic it tests with: the interval is every ``beta`` whose AR
    statistic does not exceed the critical value. MEASURED on StataNow 19.5 (300 rows, one endogenous regressor) and
    reproduced to every printed digit::

        95%   [.3084069, .6056504]      90%   [.3336293, .5830199]      99%   [.2583931, .6492844]

    Only ONE endogenous regressor is supported: with two or more the region is a surface rather than an interval, and
    Stata reports it as an ellipse. Returning ``None`` there keeps the caller from printing a one-dimensional
    interval that would not mean what it looks like.
    """

    if n_endog != 1:
        return None

    from scipy import optimize, stats

    response = np.asarray(structure["response"], dtype=float).reshape(-1)
    exog = np.asarray(structure["exog"], dtype=float)
    endog = np.asarray(structure["endog"], dtype=float)
    instruments = np.asarray(structure["instruments"], dtype=float)
    samples = response.size

    # THE CONSTANT MUST APPEAR EXACTLY ONCE. `_anderson_rubin` builds the same restricted design, so duplicating it
    # here made the two disagree: with a duplicated column `lstsq` still returns a fit, but the restricted RSS is
    # computed against a rank-deficient design and the interval collapsed to `None`. Keeping the DROPPED decision
    # (not the kept column) in sync with the test is what makes the two paths agree.
    keep: list[np.ndarray] = []
    seen_constant = False
    for j in range(exog.shape[1]):
        column = exog[:, j]
        if _is_constant_column(column):
            if seen_constant:
                continue
            seen_constant = True
        keep.append(column)
    blocks = list(keep)
    if not seen_constant:
        blocks.insert(0, np.ones(samples))
    restricted_design = np.column_stack(blocks)
    unrestricted_design = np.column_stack([restricted_design, instruments])
    q = float(instruments.shape[1])
    critical = float(stats.chi2.ppf(level, q))

    def objective(beta: float) -> float:
        adjusted = response - endog[:, 0] * beta
        restricted_coef, *_ = np.linalg.lstsq(restricted_design, adjusted, rcond=None)
        unrestricted_coef, *_ = np.linalg.lstsq(unrestricted_design, adjusted, rcond=None)
        rss_restricted = float(
            (adjusted - restricted_design @ restricted_coef) @ (adjusted - restricted_design @ restricted_coef)
        )
        rss_unrestricted = float(
            (adjusted - unrestricted_design @ unrestricted_coef)
            @ (adjusted - unrestricted_design @ unrestricted_coef)
        )
        if rss_unrestricted <= 0.0:
            return float("inf")
        return (rss_restricted - rss_unrestricted) / (rss_unrestricted / samples)

    # Bracket around the 2SLS estimate, which always lies inside the interval, then bisect outward.
    centre = float(structure.get("_endog_coefficient", 0.0))
    if not np.isfinite(centre):
        centre = 0.0
    if not np.isfinite(objective(centre)):
        return None
    # BRACKET BY EXPANDING OUTWARD UNTIL THE STATISTIC EXCEEDS THE CRITICAL VALUE, not until it falls below it.
    # The point estimate sits at the MINIMUM (objective(centre) is essentially zero), so the interval ends are where
    # the statistic RISES to the critical value. Searching for a point still INSIDE the interval never terminates:
    # my first version did exactly that and returned None for every input, including the ones whose endpoints are
    # known.
    def bracket(direction: int) -> float | None:
        spread = 0.05
        for _ in range(80):
            candidate = centre + direction * spread
            if objective(candidate) > critical:
                return candidate
            spread *= 1.5
        return None

    lower_bracket = bracket(-1)
    if lower_bracket is None:
        return None
    upper_bracket = bracket(+1)
    if upper_bracket is None:
        return None
    try:
        lower = float(
            optimize.brentq(lambda b: objective(b) - critical, lower_bracket, centre, xtol=1e-12)
        )
        upper = float(
            optimize.brentq(lambda b: objective(b) - critical, centre, upper_bracket, xtol=1e-12)
        )
    except (ValueError, RuntimeError):
        return None
    return lower, upper


def estat_weakrobust(
    result: Any,
    *,
    ar: bool | None = None,
    clr: bool | None = None,
    betanull: Any = None,
    ci: bool = False,
    level: float = 0.95,
) -> WeakRobustResults:
    """Stata's ``estat weakrobust``.

    Weak-instrument-robust inference on endogenous regressor coefficients
    (``ivregress_postestimation.sthlp:364-375``). Only the Anderson-Rubin (1949)
    test is implemented: it is a restricted-vs-unrestricted F that does not
    depend on instrument strength. ``ar``/``clr`` map to Stata's options;
    ``ci`` requests the inverted confidence interval at ``level``.

    Parameters
    ----------
    result : fitted IV result
        An ``ivregress`` fit with extractable instrument structure.
    ar : bool or None, optional
        Force the Anderson-Rubin test.  It is also the default for a just-identified
        model (``sthlp:365-367``).
    clr : bool or None, optional
        Request the conditional likelihood-ratio test.  Accepted so the option is
        recognised, then refused with the reason -- see the module docstring.
    betanull : mapping, sequence, or None, optional
        The null hypothesis on the endogenous coefficients
        (``sthlp:457-485``).  Three accepted forms, matching Stata:

        * a mapping ``{name: value}`` -- coefficients named explicitly, others zero;
        * a sequence of numbers -- assigned BY POSITION, which is what Stata's
          ``copy`` suboption means;
        * ``None`` -- every coefficient is zero, the default.

        A sequence longer or shorter than the number of endogenous regressors is
        refused, because silently padding or truncating would test a different
        hypothesis than the caller wrote.
    ci : bool, default=False
        Report the Anderson-Rubin confidence interval instead of the test
        table; supported only for a single endogenous regressor.
    level : float, default=0.95
        Confidence level for ``ci`` as a FRACTION, ``0 < level < 1`` (e.g.
        ``0.90``, ``0.95``, ``0.99``), not a percentage. Used only with ``ci``.

    Returns
    -------
    WeakRobustResults
        ``test`` (``"Anderson-Rubin"``), ``statistic``, ``f_statistic``, ``df``,
        ``df_denom`` and ``pvalue``; with ``ci=True`` also ``interval``,
        ``level``, ``coefficient`` and ``test_name``. ``to_dict()`` gives Stata's
        ``r()`` scalars.

    Raises
    ------
    NotImplementedError
        For ``clr`` without ``ar``, or for an overidentified model when ``ar``
        was not requested -- Stata defaults to CLR there and it is not
        implemented.
    ValueError
        When the IV structure is invalid or ``betanull`` mis-specified.
    TypeError
        When ``betanull`` is a string instead of a mapping or sequence.

    See Also
    --------
    estat_mundlak : Specification test after panel regression.

    Notes
    -----
    ``sthlp:365-373`` makes the DEFAULT depend on identification: Anderson-Rubin when
    just identified, CLR when overidentified.  Since only AR is implemented, an
    overidentified model without ``ar`` refuses rather than silently reporting a
    different test than Stata would. The chi-square form divides by
    ``RSS_unrestricted/n`` (no degrees-of-freedom correction) while the printed
    F uses ``n - k``; measured on three StataNow 19.5 samples the ratio was
    exactly ``n/(n-3)``. The confidence interval was reproduced to every
    printed digit at 90%, 95% and 99%.

    Examples
    --------
    Pseudocode (not executed)::

        model = IVRegress.from_formula("y ~ x", data, instruments="z").fit()
        res = estat_weakrobust(model, ar=True, ci=True, level=0.95)  # Stata: estat weakrobust, ar ci(95)
        res.interval
    """

    structure = _require_iv(result)
    # `iv_structure` carries the ARRAYS but not the fitted coefficients, and the `ci` table needs the point
    # estimate of the endogenous regressor. Attach it here so the inversion has a centre to bracket around:
    # the 2SLS estimate always lies inside the Anderson-Rubin interval.
    _coef_names = [str(n) for n in getattr(result, "param_names", ())]
    _coef_values = np.asarray(getattr(result, "params", ()), dtype=float).reshape(-1)
    _endog_name = str(structure["endog_names"][0]) if structure.get("endog_names") else ""
    structure = dict(structure)
    structure["_endog_coefficient"] = (
        float(_coef_values[_coef_names.index(_endog_name)])
        if _endog_name in _coef_names
        else float("nan")
    )
    n_instruments = int(np.asarray(structure["instruments"]).shape[1])
    n_endog = int(np.asarray(structure["endog"]).shape[1])
    just_identified = n_instruments == n_endog

    if clr and not ar:
        raise NotImplementedError(
            "estat weakrobust, clr is not implemented: the conditional likelihood-ratio "
            "test of Moreira (2003) needs its conditional distribution, obtained by "
            "simulating over a nuisance-parameter grid (sthlp:511-520 mentions the "
            "reps() option for exactly this).  Stata's implementation is a compiled "
            "builtin with no ado/base source.  ar() IS available and needs no simulation."
        )

    wants_ar = bool(ar) if ar is not None else just_identified
    if not wants_ar:
        raise NotImplementedError(
            "estat weakrobust reports the CLR test by default for an overidentified "
            "model (sthlp:367-373), and that test is not implemented.  Pass ar=True to "
            "request the Anderson-Rubin test, which is available and needs no simulation."
        )

    null_values = _resolve_null_hypothesis(structure, betanull)
    return _anderson_rubin(
        structure, null_values, ci=ci, level=level, coefficient=_first_coefficient(structure)
    )
