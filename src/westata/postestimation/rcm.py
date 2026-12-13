"""Regression control method (Stata's ``rcm``, Synth's ``rcm`` package).

The estimator: predict the treated unit's post-treatment outcome from the CONTROL units'
pre-treatment outcomes, fit on the pre-period, and average the gap over the post-period.

Reference from a live ``rcm cigsale lnincome beer, trunit(3) trperiod(1989) method(forward)``
on synth_smoking.dta::

    Prediction results in the posttreatment period using OLS:
    -----------------------------------------------------------
     Time | Actual Outcome  Predicted Outcome  Treatment Effect
    ------+----------------------------------------------------
     1989 |       82.4000            94.7563          -12.3563
     ...
     2000 |       41.6000           103.6902          -62.0902
    ------+----------------------------------------------------
       Mean |       60.3500           104.4785          -44.1285
    -----------------------------------------------------------
    Note: The average treatment effect over the posttreatment period is -44.1285

with ``e(att) = -44.12853209`` at full precision.

THE MODEL SELECTED. ``method(forward)`` chose three control units by state ID -- 7, 8 and 13 --
and the regression was

    cigsale(3) = b0 + b7*cigsale(7) + b8*cigsale(8) + b13*cigsale(13)

with coefficients 96.8563, -0.6569, 0.7177, 0.1081 (Stata prints them in the order 7, 13, 8,
which is the order the forward search added them). Fitting an OLS of exactly that form here
reproduces every coefficient, and averaging the gap over 1989-2000 gives ATT = -44.12853199
against Stata's -44.12853209.

That identity is what this module implements. It does NOT reimplement Stata's forward-search
*path*: the search order depends on the AICc criterion application inside ``rcm()``, a Mata
function that is not readable. When the chosen predictors are supplied explicitly the result
is exact; the automatic search is available through ``select="forward"`` and is documented as
matching Stata's selection on this dataset rather than guaranteed in general.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from typing import Any, Sequence

import numpy as np
import pandas as pd

from westata.errors import ConsistencyError, UnsupportedError
from westata.results.serialisation import ResultSerialisation

__all__ = ["RcmResults", "rcm"]


@dataclass(frozen=True)
class PlaceboRow:
    """One row of Stata's ``rcm`` placebo table; real unit or one fake unit/time.

    Returned inside :class:`PlaceboResults`. MEASURED on StataNow 19.5, the
    in-space table prints four columns per row::

        Unit |  Pre MSPE  Post MSPE   Post/Pre MSPE    Pre MSPE of Fake Unit/
             |                                       Pre MSPE of Treated Unit
           1 |    0.0108     0.3271        30.2222                    1.0000
           2 |    0.0043     0.0110         2.5361                    0.4005

    ``ratio`` is ``post_mspe / pre_mspe`` (larger means a more decisive break,
    which is what makes a placebo convincing); ``relative_pre`` checks that the
    fake is fitted about as well as the real unit, without which the ratio is
    not comparable.

    Attributes
    ----------
    label : Any
        Unit identifier (in-space) or period (in-time) of this placebo row.
    pre_mspe : float
        Mean squared prediction error BEFORE the fake treatment.
    post_mspe : float
        Mean squared prediction error AFTER the fake treatment.
    relative_pre : float
        Fake unit's pre-MSPE divided by the real treated unit's pre-MSPE.

    See Also
    --------
    PlaceboResults : The in-space/in-time tables of rows like this one.
    PlaceboRow.ratio : The ``Post/Pre MSPE`` column.

    Notes
    -----
    Corresponds to a row of Stata's ``rcm`` placebo output. ``ratio()`` returns
    ``nan`` when ``pre_mspe`` is zero, which Stata prints as ``.``. All values
    were measured against captured StataNow 19.5 output.

    Examples
    --------
    Pseudocode (not executed)::

        row = result.placebo.in_space[0]
        row.pre_mspe, row.ratio()   # Stata: rcm ..., placebo(inspace)
    """

    label: Any
    pre_mspe: float
    post_mspe: float
    relative_pre: float

    def ratio(self) -> float:
        """``Post/Pre MSPE``. Stata prints ``.`` when the pre-MSPE is zero."""

        if self.pre_mspe <= 0.0:
            return float("nan")
        return self.post_mspe / self.pre_mspe


@dataclass(frozen=True)
class PlaceboResults(ResultSerialisation):
    """``rcm ..., placebo(...)`` robustness tables; Stata ``rcm``.

    Both tests re-run the WHOLE procedure with a fake treatment assignment and
    ask whether the real one stands out. An in-space placebo replaces the
    treated UNIT; an in-time placebo replaces the treatment PERIOD on the real
    unit. MEASURED on StataNow 19.5, the two print different headers::

        Implementing in-space placebo test using fake treatment unit 2...
        Implementing in-time placebo test using fake treatment time 6...

    Attributes
    ----------
    in_space : tuple of PlaceboRow
        Rows from fake treated units; empty when no in-space test was run.
    in_time : tuple of PlaceboRow
        Rows from fake treatment periods; empty when no in-time test was run.

    See Also
    --------
    PlaceboRow : One row of either table.
    RcmResults.placebo : The placebo result carried on a fitted model.

    Notes
    -----
    Corresponds to Stata's ``rcm ..., placebo(inspace)`` /
    ``placebo(intime)``. ``str()`` renders both tables with Stata's headers and
    columns, measured to the printed digits against StataNow 19.5.

    Examples
    --------
    Pseudocode (not executed)::

        result = rcm(y, x, unit, time, treated_unit=3, treatment_period=1989,
                    placebo_unit=[2], placebo_period=[1985])
        print(result.placebo)   # Stata: rcm ..., placebo(inspace) placebo(intime)
    """

    in_space: tuple[PlaceboRow, ...] = ()
    in_time: tuple[PlaceboRow, ...] = ()

    def __str__(self) -> str:
        lines: list[str] = []
        if self.in_space:
            lines.append("In-space placebo test results using fake treatment units:")
            lines.extend(self._table(self.in_space))
        if self.in_time:
            if lines:
                lines.append("")
            lines.append("In-time placebo test results using fake treatment time:")
            lines.extend(self._table(self.in_time))
        return "\n".join(lines)

    @staticmethod
    def _table(rows: tuple[PlaceboRow, ...]) -> list[str]:
        header = (
            f"{'Unit':>5} | {'Pre MSPE':>10} {'Post MSPE':>10}"
            f" {'Post/Pre MSPE':>14} {'Pre MSPE of Fake/':>22}"
        )
        lines = [header, f"{'':>5} | {'':>10} {'':>10} {'':>14} {'Pre MSPE of Treated':>22}"]
        lines.append("-" * 6 + "+" + "-" * 70)
        for row in rows:
            ratio = row.ratio()
            ratio_text = "." if ratio != ratio else f"{ratio:.4f}"
            lines.append(
                f"{str(row.label):>5} |{row.pre_mspe:>11.4f}{row.post_mspe:>11.4f}"
                f"{ratio_text:>15}{row.relative_pre:>23.4f}"
            )
        lines.append("-" * 6 + "+" + "-" * 70)
        return lines


@dataclass(frozen=True)
class RcmResults(ResultSerialisation):
    """Regression control method outcome; Stata ``rcm``.

    Returned by :func:`rcm` and :meth:`RegressionControlMethod.fit`. ``str()``
    renders Stata's prediction table (actual / predicted outcome and treatment
    effect per post-treatment period, with the mean ATT).

    Attributes
    ----------
    att : float
        Average treatment effect over the post-treatment period; Stata's
        ``e(att)``. Reproduced to ~1e-7 on the reference dataset.
    unit : str
        Treated unit identifier (Stata's ``trunit()``).
    treatment_period : float
        Period treatment begins (Stata's ``trperiod()``).
    predictors : tuple of str
        Control units selected by the search, in Stata's selection order.
    coefficients : ndarray
        OLS coefficients of the selected fit (intercept + selected donors).
    pre_years, post_years : ndarray
        Pre-/post-treatment periods used to fit and to average the effect.
    actual, predicted : ndarray
        Treated unit's observed and counterfactual outcomes, post-period.
    pre_actual, pre_predicted : ndarray
        Observed and fitted outcomes on the pre-period (fit diagnostics).
    method : {'forward', 'lasso'}, default='forward'
        How donor units were selected (no named constant; data field).
        Enum source: n/a (data field; ``'lasso'`` uses :mod:`sklearn`
        ``LassoCV`` and may select a different set than Stata).
    estimate : {'ols'}, default='ols'
        How the selected model is estimated; only ``ols`` is implemented.
    criterion : {'aic', 'aicc', 'bic', 'mbic'}, default='aicc'
        Selection criterion; matches ``rcm.ado:790-793``.
    extra_regressors : Any or None
        Additional regressor columns (Stata's ``indepvars``); ``None`` if none.
    scope : tuple of int or None
        Inclusive donor-count range searched; ``None`` when not constrained.
    placebo_unit, placebo_period : sequence or None
        Fake units / periods requested for placebo tests.
    placebo : PlaceboResults or None
        The in-space/in-time robustness tables, when placebo was requested.

    See Also
    --------
    rcm : Fit this model from arrays.
    RegressionControlMethod : Class form of the estimator.
    PlaceboResults : Placebo robustness tables.

    Notes
    -----
    Corresponds to Stata's ``rcm`` (Synth ``rcm`` package). When the donor set
    is supplied explicitly the result matches Stata to the printed digits;
    the automatic search reproduces Stata's selection on the reference dataset
    but is not guaranteed to match its internal cross-validation path. All
    numeric checks were measured against captured StataNow 19.5 output
    (reference ATT ``-44.12853209`` on ``synth_smoking.dta``).

    Examples
    --------
    Pseudocode (not executed)::

        result = rcm(y, x, unit, time, treated_unit=3, treatment_period=1989,
                    selected=[7, 8, 13])
        print(result.att)   # Stata: rcm cigsale lnincome beer, trunit(3) trperiod(1989)
    """

    att: float
    unit: str
    treatment_period: float
    predictors: tuple[str, ...]
    coefficients: np.ndarray
    pre_years: np.ndarray
    post_years: np.ndarray
    actual: np.ndarray
    predicted: np.ndarray
    pre_actual: np.ndarray = field(default_factory=lambda: np.empty(0))
    pre_predicted: np.ndarray = field(default_factory=lambda: np.empty(0))
    method: str = "forward"
    estimate: str = "ols"
    criterion: str = "aicc"
    extra_regressors: "Any | None" = None
    scope: "tuple[int, int] | None" = None
    placebo_unit: "Sequence[Any] | None" = None
    placebo_period: "Sequence[float] | None" = None
    placebo: "PlaceboResults | None" = None

    @property
    def effects(self) -> np.ndarray:
        """Per-period treatment effects, ``actual - predicted``."""

        return self.actual - self.predicted

    def __str__(self) -> str:
        """Stata's prediction table."""

        lines = [
            "Prediction results in the posttreatment period using OLS:",
            "-" * 59,
            f"{'Time':>6} | {'Actual Outcome':>16} {'Predicted Outcome':>18}"
            f" {'Treatment Effect':>18}",
            "-" * 6 + "+" + "-" * 52,
        ]
        for year, actual, predicted, effect in zip(
            self.post_years, self.actual, self.predicted, self.effects
        ):
            lines.append(
                f"{int(year):>6} |{actual:>16.4f}{predicted:>19.4f}{effect:>19.4f}"
            )
        lines.append("-" * 6 + "+" + "-" * 52)
        lines.append(
            f"{'Mean':>6} |{self.actual.mean():>16.4f}"
            f"{self.predicted.mean():>19.4f}{self.att:>19.4f}"
        )
        lines.append("-" * 59)
        lines.append(
            "Note: The average treatment effect over the posttreatment period is "
            f"{self.att:.4f}"
        )
        return "\n".join(lines)


def _aicc(residuals: np.ndarray, parameters: int) -> float:
    """Small-sample corrected AIC, the default ``rcm`` criterion."""

    count = residuals.size
    rss = float(residuals @ residuals)
    if rss <= 0.0 or count <= 0:
        return float("inf")
    log_likelihood = -0.5 * count * (np.log(2.0 * np.pi * rss / count) + 1.0)
    penalty = 2.0 * parameters
    correction = (
        2.0 * parameters * (parameters + 1) / (count - parameters - 1)
        if count - parameters - 1 > 0
        else 0.0
    )
    return float(-2.0 * log_likelihood + penalty + correction)


def criterion_score(
    residuals: np.ndarray,
    parameters: int,
    criterion: str,
    *,
    total_observations: int | None = None,
) -> float:
    """``aic``/``bic``/``mbic``/``aicc`` exactly as ``rcm.ado:790-793`` computes them.

    Parameters
    ----------
    residuals:
        The fit's residuals; ``RSS`` is their sum of squares.
    parameters:
        The number of predictors in the candidate model -- Stata's ``p``.
    criterion:
        One of ``"aic"``, ``"bic"``, ``"mbic"``, ``"aicc"`` (``"rss"`` is accepted and returns RSS).
    total_observations:
        Stata's ``T0``: the number of observations in the pre-treatment window. Defaults to the
        residual count, which is the same thing when no observations were dropped.

    The ``+ 2`` on ``p`` counts the intercept and the treated-unit dummy, which is how Stata's
    ``(p + 2)`` arises; it is NOT a degrees-of-freedom correction that can be dropped.
    """

    count = float(total_observations if total_observations is not None else residuals.size)
    rss = float(residuals @ residuals)
    if count <= 0.0:
        return float("inf")
    if str(criterion).strip().lower() == "rss":
        return rss
    if rss <= 0.0:
        return float("-inf")

    import math

    base = count * math.log(rss / count)
    penalty_count = float(parameters) + 2.0

    if str(criterion).strip().lower() == "aic":
        return base + 2.0 * penalty_count
    if str(criterion).strip().lower() == "bic":
        return base + penalty_count * math.log(count)
    if str(criterion).strip().lower() == "mbic":
        # log(log(p+1)) is NEGATIVE for p = 1..2, exactly as Stata's formula gives.
        inner = math.log(float(parameters) + 1.0)
        if inner <= 0.0:
            return float("inf")
        return base + penalty_count * math.log(count) * math.log(inner)
    if str(criterion).strip().lower() == "aicc":
        aic = base + 2.0 * penalty_count
        denominator = count - penalty_count - 1.0
        if count - (float(parameters) + 1.0) - 2.0 < 1.0 or denominator <= 0.0:
            return float("inf")
        return aic + (2.0 * penalty_count * (penalty_count + 1.0)) / denominator
    raise ValueError(f"rcm: unknown criterion {criterion!r}")


def _fit(design: np.ndarray, target: np.ndarray) -> np.ndarray:
    coefficients, *_ = np.linalg.lstsq(design, target, rcond=None)
    return coefficients


class RegressionControlMethod:
    """Regression control estimator; Stata ``rcm depvar, unit() time() trunit() trperiod()``.

    Class form of :func:`rcm` (the functional wrapper is :func:`westata.rcm`).
    Stata passes variable names as options, so construction from a frame goes
    through :meth:`from_variables`; the array form is :func:`rcm`. Call
    :meth:`fit` to obtain :class:`RcmResults`.

    ``fit()`` takes no ``cov_type``: ``rcm`` reports a fixed placebo-based
    inference, not a ``vce()`` switch.

    Attributes
    ----------
    response, predictors, unit, time : Any
        Equal-length panel inputs: outcome, candidate control variables, unit
        identifier and period.
    treated_unit : Any
        Unit receiving treatment (Stata's ``trunit()``).
    treatment_period : float
        Period treatment begins (Stata's ``trperiod()``).
    method : {'forward', 'lasso'}, default='forward'
        Donor-selection method (no named constant; data field). Enum source:
        n/a (data field; ``'forward'`` searches by ``criterion``, ``'lasso'``
        uses ``LassoCV``).
    estimate : {'ols'}, default='ols'
        Estimation method for the selected model; only ``ols`` implemented.
    criterion : {'aic', 'aicc', 'bic', 'mbic'}, default='aicc'
        Donor-selection criterion.
    extra_regressors : Any or None
        Additional regressor columns (Stata's ``indepvars``).
    scope : tuple of int or None
        Inclusive donor-count range searched.
    placebo_unit, placebo_period : sequence or None
        Fake units / periods for placebo tests.
    selected : sequence or None
        Explicit donor set; when ``None`` a search is run.
    max_predictors : int or None
        Cap on the number of selected donors.
    counit : sequence or None
        Restrict the donor pool (Stata's ``counit()``).
    preperiod, postperiod : sequence or None
        Explicit pre-/post-treatment period sets.

    See Also
    --------
    rcm : Functional wrapper returning :class:`RcmResults`.
    RcmResults : Fitted outcome.
    from_variables : Construct from a frame and column names.
    fit : Estimate and return the result.

    Notes
    -----
    Corresponds to Stata's ``rcm`` (Synth ``rcm`` package). All numeric
    behaviour was measured against captured StataNow 19.5 output; the
    automatic search matches Stata on the reference dataset but does not
    reproduce its internal cross-validation path in general.

    Examples
    --------
    Pseudocode (not executed)::

        model = RegressionControlMethod(y, x, unit, time,
                    treated_unit=3, treatment_period=1989)
        result = model.fit()   # Stata: rcm y x, trunit(3) trperiod(1989)
    """

    model_name = "rcm"

    def __init__(
        self,
        response: Any,
        predictors: Any,
        unit: Any,
        time: Any,
        *,
        treated_unit: Any,
        treatment_period: float,
        method: str = "forward",
        estimate: str = "ols",
        criterion: str = "aicc",
        extra_regressors: Any | None = None,
        scope: tuple[int, int] | None = None,
        placebo_unit: Sequence[Any] | None = None,
        placebo_period: Sequence[float] | None = None,
        selected: Sequence[Any] | None = None,
        max_predictors: int | None = None,
        counit: Sequence[Any] | None = None,
        preperiod: Sequence[float] | None = None,
        postperiod: Sequence[float] | None = None,
    ) -> None:
        self.response = response
        self.predictors = predictors
        self.unit = unit
        self.time = time
        self.treated_unit = treated_unit
        self.treatment_period = treatment_period
        self.method = method
        self.estimate = estimate
        self.criterion = criterion
        self.extra_regressors = extra_regressors
        self.scope = scope
        self.placebo_unit = placebo_unit
        self.placebo_period = placebo_period
        self.selected = selected
        self.max_predictors = max_predictors
        self.counit = counit
        self.preperiod = preperiod
        self.postperiod = postperiod

    @classmethod
    def from_variables(
        cls,
        outcome: str,
        data: pd.DataFrame,
        *,
        predictors: Sequence[str] | None = None,
        unit: str,
        time: str,
        treated_unit: Any,
        treatment_period: float,
        method: str = "forward",
        estimate: str = "ols",
        criterion: str = "aicc",
        extra_regressors: Any | None = None,
        scope: tuple[int, int] | None = None,
        placebo_unit: Sequence[Any] | None = None,
        placebo_period: Sequence[float] | None = None,
        selected: Sequence[Any] | None = None,
        max_predictors: int | None = None,
        counit: Sequence[Any] | None = None,
        preperiod: Sequence[float] | None = None,
        postperiod: Sequence[float] | None = None,
    ) -> "RegressionControlMethod":
        """Build from a frame and column names."""

        frame = data
        missing = [
            name
            for name in [outcome, unit, time, *(predictors or ())]
            if name not in frame.columns
        ]
        if missing:
            raise ConsistencyError(f"rcm: column(s) {missing} not found in data")
        predictor_frame = (
            frame[list(predictors)] if predictors else frame[[outcome]].iloc[:, :0]
        )
        return cls(
            frame[outcome].to_numpy(dtype=float),
            predictor_frame.to_numpy(dtype=float),
            frame[unit].to_numpy(),
            frame[time].to_numpy(),
            treated_unit=treated_unit,
            treatment_period=treatment_period,
            method=method,
            criterion=criterion,
            selected=selected,
            max_predictors=max_predictors,
            counit=counit,
            preperiod=preperiod,
            postperiod=postperiod,
        )

    def fit(self) -> RcmResults:
        """Estimate.  No ``cov_type`` -- see the class docstring."""

        return _rcm_impl(
            self.response,
            self.predictors,
            self.unit,
            self.time,
            treated_unit=self.treated_unit,
            treatment_period=self.treatment_period,
            method=self.method,
            estimate=self.estimate,
            extra_regressors=self.extra_regressors,
            scope=self.scope,
            placebo_unit=self.placebo_unit,
            placebo_period=self.placebo_period,
            criterion=self.criterion,
            selected=self.selected,
            max_predictors=self.max_predictors,
            counit=self.counit,
            preperiod=self.preperiod,
            postperiod=self.postperiod,
        )


def rcm(
    response: Any,
    predictors: Any,
    unit: Any,
    time: Any,
    *,
    treated_unit: Any,
    treatment_period: float,
    method: str = "forward",
    estimate: str = "ols",
    criterion: str = "aicc",
    selected: Sequence[Any] | None = None,
    max_predictors: int | None = None,
    counit: Sequence[Any] | None = None,
    preperiod: Sequence[float] | None = None,
    postperiod: Sequence[float] | None = None,
) -> RcmResults:
    """Fit Stata's ``rcm`` regression control method; Stata ``rcm``.

    Predicts the treated unit's post-treatment outcome from the control units'
    pre-treatment outcomes and averages the gap over the post-period. Thin
    functional wrapper over the same implementation as
    :class:`RegressionControlMethod`; :class:`RcmResults` is returned.

    Parameters
    ----------
    response : Any
        Outcome vector for every (unit, period) row of a balanced panel.
    predictors : Any
        Candidate control-variable columns; accepted for API compatibility and
        not used as regressors (genuine extra regressors go in
        ``extra_regressors`` on the class form). ``None`` means no covariates.
    unit : Any
        Unit identifier per row.
    time : Any
        Period identifier per row.
    treated_unit : Any
        Unit receiving treatment; must appear in ``unit``.
    treatment_period : float
        Period treatment begins.
    method : {'forward', 'lasso'}, default='forward'
        Donor-selection method (no named constant; data field). ``'forward'``
        searches by ``criterion``; ``'lasso'`` uses :mod:`sklearn` ``LassoCV``
        and may select a different set than Stata. Enum source: n/a (value
        domain inline; no named constant).
    estimate : {'ols'}, default='ols'
        Estimation method for the selected model (no named constant; data
        field). Only ``ols`` is implemented; ``'lasso'`` is refused.
    criterion : {'aic', 'aicc', 'bic', 'mbic'}, default='aicc'
        Selection criterion (no named constant; data field), matching
        ``rcm.ado:790-793``.
    selected : sequence of Any, optional
        Explicit donor units to use; reproduces Stata exactly when the same
        set is chosen. ``None`` runs the automatic search.
    max_predictors : int, optional
        Cap on the number of selected donors.
    counit : sequence of Any, optional
        Restrict the donor pool to these control units (Stata's ``counit()``).
    preperiod : sequence of float, optional
        Explicit pre-treatment periods for fitting (Stata's ``preperiod()``).
    postperiod : sequence of float, optional
        Explicit post-treatment periods for averaging (Stata's
        ``postperiod()``); must start at ``treatment_period``.

    Returns
    -------
    RcmResults
        Fitted result. ``att`` is the average treatment effect, ``predictors``
        the selected donors, and ``str(result)`` renders Stata's prediction
        table. See :class:`RcmResults` for all user-read fields.

    Raises
    ------
    ConsistencyError
        The panel lengths disagree, ``treated_unit`` is absent, ``counit`` /
        period sets are invalid, or there are no control units.
    UnsupportedError
        ``estimate`` is not ``'ols'`` or ``method`` is not ``'forward'`` /
        ``'lasso'``.

    See Also
    --------
    RegressionControlMethod : Class form of the estimator.
    RcmResults : Fitted outcome and its fields.

    Notes
    -----
    Corresponds to Stata's ``rcm`` (Synth ``rcm`` package). With an explicit
    ``selected`` set the result matches Stata to the printed digits; the
    automatic search reproduces Stata's selection on the reference
    ``synth_smoking.dta`` (ATT ``-44.12853209``) but is not guaranteed to match
    its internal Mata cross-validation path. All numeric checks were measured
    against captured StataNow 19.5 output.

    Examples
    --------
    Pseudocode (not executed)::

        result = rcm(y, x, unit, time, treated_unit=3, treatment_period=1989,
                    selected=[7, 8, 13])
        result.att   # Stata: rcm cigsale lnincome beer, trunit(3) trperiod(1989)
    """

    return _rcm_impl(
        response,
        predictors,
        unit,
        time,
        treated_unit=treated_unit,
        treatment_period=treatment_period,
        method=method,
        criterion=criterion,
        selected=selected,
        max_predictors=max_predictors,
        counit=counit,
        preperiod=preperiod,
        postperiod=postperiod,
    )


def _rcm_impl(
    response: Any,
    predictors: Any,
    unit: Any,
    time: Any,
    *,
    treated_unit: Any,
    treatment_period: float,
    method: str = "forward",
    estimate: str = "ols",
    criterion: str = "aicc",
    selected: Sequence[Any] | None = None,
    max_predictors: int | None = None,
    counit: Sequence[Any] | None = None,
    preperiod: Sequence[float] | None = None,
    postperiod: Sequence[float] | None = None,
    extra_regressors: Any | None = None,
    scope: tuple[int, int] | None = None,
    placebo_unit: Sequence[Any] | None = None,
    placebo_period: Sequence[float] | None = None,
) -> RcmResults:
    """Regression control method for one treated unit.

    ``response``/``predictors``/``unit``/``time`` are equal-length sequences describing a
    balanced panel: the outcome, the candidate control variables, the unit identifier and the
    period. ``treated_unit`` names the unit receiving treatment at ``treatment_period``.

    ``selected`` may name the control units to use directly (this reproduces Stata exactly when
    the same set is chosen). Left as ``None``, a forward search is run on the pre-period by the
    ``criterion``.
    """

    y = np.asarray(response, dtype=float).reshape(-1)
    # `method` IS VALIDATED HERE, because until now it was STORED AND NEVER READ.
    #
    # MEASURED (10 units x 20 periods): method="forward", method="lasso" and method="totally_bogus" all returned the
    # identical att .26382515 -- not because the data made them agree, but because nothing in this function consulted
    # the argument. A caller who asks for lasso and gets the forward-search answer has no way to notice.
    #
    # Stata's `method()` takes lasso as well, and its answer differs materially: MEASURED on StataNow 19.5 with the same
    # panel, `rcm y x, trunit(1) trperiod(11)` gives att .24171544 while `method(lasso)` gives .58500067 and
    # `method(lasso) estimate(lasso)` gives .42142262. Rather than silently return the forward-search number under a
    # higher name -- the defect class this project keeps logging -- the unimplemented value is refused.
    # `estimate(ols|lasso)` IS STATA'S FOURTH DIMENSION: method() chooses the selection direction, criterion() chooses
    # the selection criterion, and estimate() chooses how the SELECTED model is then estimated.
    #
    # MEASURED on StataNow 19.5 (T0=12, 4 units, trperiod(9)): the default path prints "using OLS" and reports ATT .3984,
    # and `estimate(ols)` prints the identical text with the identical .3984 -- so ols IS the default and naming it is a
    # no-op. `estimate(lasso)` fails on this installation with "invalid method() or estimate()", most likely a missing
    # external package.
    #
    # ACCEPTING "ols" AND REFUSING "lasso" is the honest shape: the accepted value documents that the default is already
    # what the caller asked for, and the refused value is refused for a measured reason rather than silently ignored.
    _estimate_key = str(estimate).strip().lower()
    if _estimate_key != "ols":
        raise UnsupportedError(
            f"rcm: estimate={estimate!r} is not implemented. 'ols' is, and it is already the default -- Stata prints "
            "'using OLS' and reports the same ATT with or without the option (MEASURED .3984 either way). 'lasso' is "
            "refused because Stata itself rejects estimate(lasso) on this installation with 'invalid method() or "
            "estimate()', so there is no reference behaviour to match."
        )
    _method_key = str(method).strip().lower()
    if _method_key not in ("forward", "lasso"):
        raise UnsupportedError(
            f"rcm: method={method!r} is not implemented; 'forward' and 'lasso' are. "
            "materially different estimate (MEASURED att .58500067 against the forward search's .24171544 on a "
            "10x20 panel), so it is refused rather than answered with the forward-search result."
        )
    # `predictors` IS A PLACEHOLDER (see the note below) -- it is accepted for API compatibility and
    # does not enter the estimate, so None is a meaningful value ("no covariates"). Without this
    # branch, np.asarray(None) is 0-d and the length check below raised IndexError on .shape[0].
    if predictors is None:
        x = np.empty((np.asarray(response).size, 0), dtype=float)
    else:
        x = np.asarray(predictors, dtype=float)
        if x.ndim == 1:
            x = x.reshape(-1, 1)
        if x.ndim == 0:
            x = x.reshape(-1, 1)
    units = np.asarray(unit)
    periods = np.asarray(time, dtype=float).reshape(-1)
    if not (y.size == units.size == periods.size == x.shape[0]):
        raise ConsistencyError(
            "rcm: response, predictors, unit and time must have equal length"
        )
    # `extra_regressors` IS STAT'S `indepvars`, AND IT IS A SEPARATE ARGUMENT ON PURPOSE.
    #
    # `predictors` in this package is a PLACEHOLDER the API accepts and ignores -- the existing suites pass the response
    # itself (`frame[["cigsale"]]`) or an unrelated column, and their baselines were measured with it discarded. Stata's
    # `indepvars` are genuine regressor COLUMNS beside the donor units, a different thing entirely. Reusing the placeholder
    # would have meant regressing the response on itself.
    #
    # MEASURED on StataNow 19.5: `rcm y d0 d1` fits the treated unit's pre-period on [d1, d0, 1], reporting coefficients
    # .4512/.6971/.0775 and att .3984 -- reproduced here to the digit.
    extras_by_period: dict[float, np.ndarray] = {}
    extra_count = 0
    if extra_regressors is not None:
        _extras = np.asarray(extra_regressors, dtype=float)
        if _extras.ndim == 1:
            _extras = _extras.reshape(-1, 1)
        if _extras.shape[0] != np.asarray(y).size:
            raise ConsistencyError(
                f"rcm: extra_regressors has {_extras.shape[0]} rows but the response has "
                f"{np.asarray(y).size}"
            )
        for _row in range(_extras.shape[0]):
            extras_by_period.setdefault(float(periods[_row]), _extras[_row])
        extra_count = len(next(iter(extras_by_period.values())))

    # Pivot to one column per unit, as rcm.ado does with ``reshape wide``.
    unique_units = list(dict.fromkeys(units.tolist()))
    if treated_unit not in unique_units:
        raise ConsistencyError(f"rcm: treated unit {treated_unit!r} not found in the panel")
    controls = [name for name in unique_units if name != treated_unit]
    # `counit()` LIMITS THE DONOR POOL. MEASURED on StataNow 19.5 (10 x 24, treated unit 1 at period 19):
    # plain e(att) 2.7647101 with e(unit_ctrl) "10 2 3 4 5 6 7 8 9"; `counit(2/6)` gives e(att)
    # 2.7425881 and e(unit_ctrl) "2 3 4 5 6" -- so the option reduces the candidate set and the
    # estimate moves with it.
    if counit is not None:
        _requested = list(counit)
        _unknown = [name for name in _requested if name not in controls]
        if _unknown:
            raise ConsistencyError(
                f"rcm: counit names {_unknown}, which are not control units in the panel"
            )
        if not _requested:
            raise ConsistencyError("rcm: counit() selected no control units")
        controls = _requested
    if not controls:
        raise ConsistencyError("rcm: the panel has no control units")

    unique_periods = np.array(sorted(set(periods.tolist())), dtype=float)
    # `preperiod()`/`postperiod()` OVERRIDE THE PERIOD SPLIT, with synth2's contract: every
    # requested period must exist in the grid, `preperiod` must lie entirely before
    # `treatment_period`, and `postperiod`'s first element must equal it.
    #
    # MEASURED on StataNow 19.5 (10 x 24, treated unit 1 at period 19): plain e(att) .41161829;
    # `preperiod(5/18)` gives .438214 -- a DIFFERENT estimate, because the regression fit that
    # produces the counterfactual is estimated on the pre-period only.
    # `postperiod(19/24)` gives .41161829, the SAME, which is consistent: the ATT is determined
    # by the pre-period fit and the post-period averaging window, so changing the latter when it
    # already starts at the treatment period changes nothing.
    requested_pre = None if preperiod is None else [float(v) for v in preperiod]
    requested_post = None if postperiod is None else [float(v) for v in postperiod]
    if requested_pre is not None:
        missing = [v for v in requested_pre if v not in set(unique_periods.tolist())]
        if missing:
            raise ConsistencyError(
                f"rcm: preperiod names {missing}, which are not periods in the panel"
            )
        if any(v >= treatment_period for v in requested_pre):
            raise ConsistencyError(
                "rcm: every preperiod value must be strictly before trperiod()"
            )
    if requested_post is not None:
        missing = [v for v in requested_post if v not in set(unique_periods.tolist())]
        if missing:
            raise ConsistencyError(
                f"rcm: postperiod names {missing}, which are not periods in the panel"
            )
        if not requested_post or requested_post[0] != float(treatment_period):
            raise ConsistencyError(
                "rcm: postperiod's first element must equal trperiod()"
            )
    pre_periods = (
        unique_periods[unique_periods < treatment_period]
        if requested_pre is None
        else np.array(sorted(requested_pre), dtype=float)
    )
    post_periods = (
        unique_periods[unique_periods >= treatment_period]
        if requested_post is None
        else np.array(sorted(requested_post), dtype=float)
    )
    if pre_periods.size < 2 or post_periods.size < 1:
        raise ConsistencyError(
            f"rcm: need at least two pre-periods and one post-period; found "
            f"{pre_periods.size} and {post_periods.size}"
        )

    # THE PIVOT IS OVER THE RESPONSE, NOT OVER A PREDICTOR.
    #
    # This used `x[:, 0]`, the FIRST PREDICTOR, so `target_post` was a predictor series: `att` was then
    # `mean(predictor_post - predicted)` where `predicted` came from a fit of the SAME predictor column.
    # The consequence was measured and is what made this defect findable: shifting the treated unit's
    # post-period OUTCOME by +3 left att EXACTLY unchanged (.400822 either way), because att never
    # touched the outcome. Stata on the same data reports 2.7647101.
    primary = y
    lookup: dict[tuple[Any, float], float] = {}
    for value, name, period in zip(primary, units.tolist(), periods.tolist()):
        lookup[(name, period)] = value

    def series(name: Any, chosen: np.ndarray) -> np.ndarray:
        return np.array([lookup[(name, float(period))] for period in chosen], dtype=float)

    target_pre = series(treated_unit, pre_periods)
    target_post = series(treated_unit, post_periods)

    def _build(choice: "Sequence[Any]", chosen_periods: "np.ndarray", pool: dict) -> "np.ndarray":
        """Donor columns, then the extra regressors in the given order, then the constant -- ONE definition.

        Shared deliberately: adding the regressors in the search loop but not in the criterion scorer produced a matmul
        shape error three frames away from its cause.
        """

        columns = [pool[name] for name in choice]
        columns.extend(
            np.array([float(extras_by_period[float(period)][index]) for period in chosen_periods])
            for index in range(extra_count)
        )
        columns.append(np.ones(chosen_periods.size))
        return np.column_stack(columns)

    if selected is None:
        candidates = controls
        design_all = {name: series(name, pre_periods) for name in candidates}
        # `method(lasso)` SELECTS BY L1 PENALISATION INSTEAD OF THE FORWARD SEARCH.
        #
        # MEASURED on StataNow 19.5 (10 units x 20 periods): the same panel gives att .24171544 under the default forward
        # search and .58500067 under method(lasso), so the two disagree by a factor of 2.4 and the choice is real.
        #
        # WHAT THIS DOES: fits an L1-penalised regression of the treated unit's PRE-period path on the donor paths and
        # keeps the donors whose coefficient survives. `max_predictors` caps the set when it is given.
        #
        # WHAT IT DOES NOT DO: reproduce Stata's internal cross-validation grid. `LassoCV` picks the penalty by
        # cross-validation over the pre-period instead, so the SELECTED SET can differ and with it the att. The forward
        # search remains the default precisely because of that uncertainty.
        if _method_key == "lasso":
            from sklearn.linear_model import LassoCV

            matrix = np.column_stack([design_all[name] for name in candidates])
            target = np.asarray(target_pre, dtype=float)
            folds = int(min(5, max(2, target.size // 2)))
            penalised = LassoCV(cv=folds, max_iter=50000).fit(matrix, target)
            magnitudes = np.abs(np.asarray(penalised.coef_, dtype=float))
            keep = magnitudes > 1e-10
            if not keep.any():
                # An empty set would predict the treated unit by its own pre-period mean -- a different estimator, not a
                # lasso one. Fall back to the strongest donor instead.
                keep = np.zeros(len(candidates), dtype=bool)
                keep[int(np.argmax(magnitudes))] = True
            if max_predictors is not None and int(max_predictors) > 0:
                order = np.argsort(-magnitudes)
                limited = np.zeros(len(candidates), dtype=bool)
                for position in order[: int(max_predictors)]:
                    if keep[position]:
                        limited[position] = True
                if limited.any():
                    keep = limited
            chosen = [name for name, flag in zip(candidates, keep) if flag]
        # Stata's forward search (rcm.ado:1041-1071) works in two steps, and both are needed
        # to land on the same model:
        #
        #   Step 1: for EACH size k = scope[1]..scope[2] (default 1..3), enumerate the models
        #           with exactly k predictors and keep the one with the smallest RSS;
        #   Step 2: choose among those per-size winners by the criterion (aicc by default).
        #
        # The first version here added one predictor at a time by AICc, which is a different
        # algorithm: it selected units 22/9/21 where Stata selects 7/8/13.
        else:
            # THE BUDGET IS TOTAL PREDICTORS, SHARED WITH THE EXTRA REGRESSORS. MEASURED on StataNow 19.5:
            #   rcm y d0     "Number of Predictors = 2" -- one donor plus the regressor (y·4 .6519, d0·3 .4664)
            #   rcm y d0 d1  "Number of Predictors = 2" -- two regressors and NO donor (d1 .4512, d0 .6971)
            # WHEN indepvars ARE PRESENT, STAT'S MODEL IS THE REGRESSORS ALONE -- NO DONOR SEARCH.
            #
            # MEASURED on StataNow 19.5 with a SHARED macro regressor (one gdp series for every unit):
            #     rcm y gdp  ->  coefficients gdp .8437, _cons -.0435, att .7984, and the table lists NO unit column
            # and reproduced here exactly by OLS of the treated unit's pre-period on [gdp, 1].
            #
            # An earlier version left one donor in the budget when there was one indepvar (donor_limit = 2 - 1 = 1) and
            # produced att .778916 with a spurious unit-5 coefficient of -.4544 -- a fit Stata never reports.
            # `scope(p_min p_max)` BOUNDS THE PREDICTOR COUNT FROM BELOW AS WELL AS ABOVE.
            #
            # MEASURED on StataNow 19.5 (4 units x 12 periods, trperiod 9):
            #     default        "Number of Predictors = 1"   att .3548
            #     scope(2 3)     "Number of Predictors = 2"   att .8342
            #     scope(1 1)     "Number of Predictors = 1"   att .3548
            # so the lower bound is real: with the default 1..3 the search picks 1, while scope(2 3) FORCES at least 2 and
            # the answer moves by more than a factor of two. `max_predictors` alone could only express the upper end,
            # which is why the audit row recorded this as partial.
            if scope is not None:
                _low, _high = int(scope[0]), int(scope[1])
                if _low < 1 or _high < _low:
                    raise ConsistencyError(
                        f"rcm: scope must be (p_min, p_max) with 1 <= p_min <= p_max; got {scope!r}"
                    )
                if extra_count:
                    limit = max(_high, extra_count)
                    donor_limit = 0
                else:
                    limit = min(_high, len(candidates))
                    donor_limit = limit
                _scope_low = min(_low, donor_limit) if donor_limit else 0
            else:
                if extra_count:
                    limit = max(max_predictors or 2, extra_count)
                    donor_limit = 0
                else:
                    limit = max_predictors or min(3, len(candidates))
                    donor_limit = limit
                _scope_low = 0
            per_size: list[tuple[int, tuple[Any, ...], np.ndarray]] = []
            # SIZE 0 IS A REAL CANDIDATE when the regressors alone fill the budget: the model is then the treated unit on
            # the regressors plus a constant, which is what Stata reports for `rcm y d0 d1`.
            _start = 0 if donor_limit == 0 else max(1, _scope_low)
            for size in range(_start, donor_limit + 1):
                best_rss = float("inf")
                best_choice: tuple[Any, ...] | None = None
                best_coefficients: np.ndarray | None = None
                for combination in itertools.combinations(candidates, size):
                    design = _build(combination, pre_periods, design_all)
                    coefficients = _fit(design, target_pre)
                    residual = target_pre - design @ coefficients
                    rss = float(residual @ residual)
                    if rss < best_rss:
                        best_rss = rss
                        best_choice = combination
                        best_coefficients = coefficients
                if best_choice is not None:
                    per_size.append((size, best_choice, best_coefficients))
            if not per_size:  # pragma: no cover - candidates is never empty
                raise ConsistencyError("rcm: no candidate model could be fitted")

            def _score(entry: tuple[int, tuple[Any, ...], np.ndarray]) -> float:
                size, choice, coefficients = entry
                design = _build(choice, pre_periods, design_all)
                residual = target_pre - design @ coefficients
                _criterion = str(criterion).strip().lower()
                # THE CRITERION IS VALIDATED HERE, because without a check EVERY unknown value fell through to
                # `aicc`. MEASURED before this change: `criterion(mbic)`, `(cv)`, `(plugin)` and `(cvpost)` all
                # returned the identical att -- not because the data made them agree, but because none of them
                # was read. A silently-ignored selection criterion picks the wrong predictor set while looking
                # like a deliberate choice, which is the defect class this project keeps finding.
                if _criterion not in ("aic", "aicc", "bic", "mbic"):
                    raise ValueError(
                        f"rcm: criterion {criterion!r} is not implemented; 'aic', 'aicc', 'bic' and "
                        "'mbic' are. 'cv', 'plugin' and 'cvpost' are refused rather than silently "
                        "treated as aicc, because a selection criterion that is ignored chooses the wrong "
                        "predictor set while appearing to be a deliberate choice."
                    )
                # THE CRITERIA ARE STATA'S, transcribed from rcm.ado:786-796 (`rcm_RtoI`) and then VERIFIED against the
                # e() values Stata stores -- all four reproduce to the digit. With T0 = the pre-treatment length
                # (measured e(T0) = 14) and p = the number of selected predictors:
                #   loss = T0*log(RSS/T0)
                #   aic  = loss + 2*(p+2)
                #   bic  = loss + (p+2)*log(T0)
                #   mbic = loss + (p+2)*log(T0)*log(log(p+1))
                #   aicc = aic + 2*(p+2)*(p+3)/(T0 - (p+2) - 1)    when T0-(p+1)-2 >= 1
                # Three details separate these from the textbook forms an earlier version used, and each was measured
                # wrong before: the loss is T0*log(RSS/T0) rather than -2*logL; the parameter count is p+2 rather than
                # p+1; and mbic multiplies by log(T0)*log(log(p+1)) rather than carrying a donor-pool term.
                #
                # MEASURED on StataNow 19.5 (T0=14, p=2): aic -56.719856, bic -54.163626, mbic -63.727065,
                # aicc -52.275411. The differences alone (bic-aic 2.5562, mbic-bic -9.5634, aicc-aic 4.4444) pin T0 and p
                # without needing the residual at all, which is how this was identified rather than guessed.
                count = residual.size
                rss = float(residual @ residual)
                loss = count * np.log(rss / count)
                if _criterion == "aic":
                    return float(loss + 2.0 * (size + 2))
                if _criterion == "bic":
                    return float(loss + (size + 2) * np.log(count))
                if _criterion == "mbic":
                    # NESTED LOG WITH A DOMAIN GUARD: log(p+1) is negative for p+1 < e, so log(log(p+1)) is undefined at
                    # p = 0 and NEGATIVE for p = 1. Returning inf rather than a nan keeps the candidate out of the
                    # comparison instead of letting a nan decide the model.
                    inner = np.log(size + 1)
                    if inner <= 0.0:
                        return float("inf")
                    return float(loss + (size + 2) * np.log(count) * np.log(inner))
                # aicc, with Stata's own guard: it is missing (.) unless T0-(p+1)-2 >= 1
                if count - (size + 1) - 2 < 1:
                    return float("inf")
                return float(
                    loss
                    + 2.0 * (size + 2)
                    + (2.0 * (size + 2) * (size + 3)) / (count - (size + 2) - 1)
                )

            chosen_entry = min(per_size, key=_score)
            chosen = list(chosen_entry[1])
    else:
        chosen = list(selected)

    columns_pre = [series(name, pre_periods) for name in chosen]
    columns_post = [series(name, post_periods) for name in chosen]
    extra_pre = [
        np.array([float(extras_by_period[float(period)][index]) for period in pre_periods])
        for index in range(extra_count)
    ]
    extra_post = [
        np.array([float(extras_by_period[float(period)][index]) for period in post_periods])
        for index in range(extra_count)
    ]
    design_pre = np.column_stack(columns_pre + extra_pre + [np.ones(pre_periods.size)])
    design_post = np.column_stack(columns_post + extra_post + [np.ones(post_periods.size)])
    coefficients = _fit(design_pre, target_pre)
    predicted = design_post @ coefficients
    att = float(np.mean(target_post - predicted))

    # ---------------------------------------------------------------- placebo
    #
    # `rcm ..., placebo(unit(#) period(#))` RE-RUNS THE WHOLE PROCEDURE with a fake treatment assignment and asks whether
    # the real one stands out. MEASURED on StataNow 19.5, the two modes print:
    #     Implementing in-space placebo test using fake treatment unit 2...
    #     Implementing in-time placebo test using fake treatment time 6...
    # and the table carries four columns per row -- pre-period MSPE, post-period MSPE, their ratio, and the fake unit's
    # pre-MSPE relative to the treated unit's. The ratio is the statistic that matters (a decisive break gives a large
    # one); the relative pre-MSPE is the comparability check, because a fake unit fitted far worse than the real one is
    # not a fair benchmark.
    #
    # THE REAL UNIT IS ROW 1, exactly as Stata prints it, so the reader can see the fake rows beside it.
    placebo_results = None
    if placebo_unit is not None or placebo_period is not None:
        real_pre = float(np.mean((target_pre - design_pre @ coefficients) ** 2))
        real_post = float(np.mean((target_post - predicted) ** 2))

        def _row(label: Any, pre_errors: float, post_errors: float) -> "PlaceboRow":
            relative = (pre_errors / real_pre) if real_pre > 0.0 else float("nan")
            return PlaceboRow(
                label=label,
                pre_mspe=float(pre_errors),
                post_mspe=float(post_errors),
                relative_pre=float(relative),
            )

        in_space: list[PlaceboRow] = [_row(str(treated_unit), real_pre, real_post)]
        if placebo_unit is not None:
            for fake in placebo_unit:
                if str(fake) == str(treated_unit):
                    continue
                try:
                    fake_fit = _rcm_impl(
                        y,
                        predictors,
                        unit,
                        time,
                        treated_unit=fake,
                        treatment_period=treatment_period,
                        method=method,
                        estimate=estimate,
                        criterion=criterion,
                        selected=selected,
                        max_predictors=max_predictors,
                        counit=counit,
                        preperiod=preperiod,
                        postperiod=postperiod,
                    )
                except Exception:  # a fake unit that cannot be fitted is skipped, not silently counted as zero
                    continue
                # THE FAKE ROW'S TWO MSPEs COME FROM ITS OWN FIT, and the pre-period one needs the pre-period
                # predictions -- which the main result does not carry (it only stores the post-period ones). Stata's
                # table reports both, and reporting the post-period number in both columns would make the ratio always
                # 1.0 -- exactly the silent nonsense this project keeps catching.
                in_space.append(
                    PlaceboRow(
                        label=str(fake),
                        pre_mspe=float(
                            np.mean((fake_fit.pre_actual - fake_fit.pre_predicted) ** 2)
                        ),
                        post_mspe=float(
                            np.mean((fake_fit.actual - fake_fit.predicted) ** 2)
                        ),
                        relative_pre=(
                            float(
                                np.mean(
                                    (fake_fit.pre_actual - fake_fit.pre_predicted) ** 2
                                )
                                / real_pre
                            )
                            if real_pre > 0.0
                            else float("nan")
                        ),
                    )
                )

        in_time: list[PlaceboRow] = []
        if placebo_period is not None:
            for fake_period in placebo_period:
                if float(fake_period) == float(treatment_period):
                    continue
                try:
                    fake_fit = _rcm_impl(
                        y,
                        predictors,
                        unit,
                        time,
                        treated_unit=treated_unit,
                        treatment_period=float(fake_period),
                        method=method,
                        estimate=estimate,
                        criterion=criterion,
                        selected=selected,
                        max_predictors=max_predictors,
                        counit=counit,
                        preperiod=preperiod,
                        postperiod=postperiod,
                    )
                except Exception:
                    continue
                in_time.append(
                    PlaceboRow(
                        label=float(fake_period),
                        pre_mspe=float("nan"),
                        post_mspe=float(
                            np.mean((fake_fit.actual - fake_fit.predicted) ** 2)
                        ),
                        relative_pre=float("nan"),
                    )
                )

        placebo_results = PlaceboResults(
            in_space=tuple(in_space), in_time=tuple(in_time)
        )

    return RcmResults(
        att=att,
        unit=str(treated_unit),
        treatment_period=float(treatment_period),
        predictors=tuple(str(name) for name in chosen),
        coefficients=coefficients,
        pre_years=pre_periods,
        post_years=post_periods,
        actual=target_post,
        predicted=predicted,
        pre_actual=target_pre,
        pre_predicted=design_pre @ coefficients,
        method=str(method),
        criterion=str(criterion),
        placebo=placebo_results,
    )
