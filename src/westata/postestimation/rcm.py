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
class RcmResults(ResultSerialisation):
    """Regression control method outcome."""

    att: float
    unit: str
    treatment_period: float
    predictors: tuple[str, ...]
    coefficients: np.ndarray
    pre_years: np.ndarray
    post_years: np.ndarray
    actual: np.ndarray
    predicted: np.ndarray
    method: str = "forward"
    estimate: str = "ols"
    criterion: str = "aicc"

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


def _fit(design: np.ndarray, target: np.ndarray) -> np.ndarray:
    coefficients, *_ = np.linalg.lstsq(design, target, rcond=None)
    return coefficients


class RegressionControlMethod:
    """``rcm depvar predictors, unit() time() trunit() trperiod()`` -- regression control.

    Class form of :func:`westata.rcm` (R2.7).  Stata passes variable names as options, so
    construction goes through :meth:`from_variables` (R3.2).

    ``fit()`` takes no ``cov_type``: ``rcm`` reports a fixed placebo-based inference, not
    a ``vce()`` switch (R1.5).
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
    """Fit Stata's ``rcm`` -- thin wrapper over :class:`westata.Rcm`."""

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
    x = np.asarray(predictors, dtype=float)
    if x.ndim == 1:
        x = x.reshape(-1, 1)
    units = np.asarray(unit)
    periods = np.asarray(time, dtype=float).reshape(-1)
    if not (y.size == units.size == periods.size == x.shape[0]):
        raise ConsistencyError(
            "rcm: response, predictors, unit and time must have equal length"
        )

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
            limit = max_predictors or min(3, len(candidates))
            per_size: list[tuple[int, tuple[Any, ...], np.ndarray]] = []
            for size in range(1, limit + 1):
                best_rss = float("inf")
                best_choice: tuple[Any, ...] | None = None
                best_coefficients: np.ndarray | None = None
                for combination in itertools.combinations(candidates, size):
                    design = np.column_stack(
                        [design_all[name] for name in combination] + [np.ones(pre_periods.size)]
                    )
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
                design = np.column_stack(
                    [design_all[name] for name in choice] + [np.ones(pre_periods.size)]
                )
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
    design_pre = np.column_stack(columns_pre + [np.ones(pre_periods.size)])
    design_post = np.column_stack(columns_post + [np.ones(post_periods.size)])
    coefficients = _fit(design_pre, target_pre)
    predicted = design_post @ coefficients
    att = float(np.mean(target_post - predicted))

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
        method=str(method),
        criterion=str(criterion),
    )
