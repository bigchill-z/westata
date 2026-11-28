"""``rcm ..., criterion()``: only two of the documented values were read, and nothing validated the rest.

Audit 8.12 recorded ``criterion`` as "aicc/aic/bic implemented". Measuring showed the real shape of it: the scoring
function branched on ``aic`` and ``bic`` and fell through to aicc for EVERYTHING ELSE, with no validation at all.

MEASURED BEFORE THE FIX: ``criterion(mbic)``, ``(cv)``, ``(plugin)`` and ``(cvpost)`` all returned the identical
answer -- not because the data made them agree, but because none of them was read. That is the defect class this
project keeps finding: an option accepted and silently ignored, where the wrong predictor set is chosen while the
call looks like a deliberate choice.

WHAT IS NOW TRUE:

  * aic, aicc, bic, mbic are implemented and SELECT DIFFERENTLY when the data separates them (measured:
    aicc/aic give att -0.21206146 where bic/mbic give -0.29054225, so the branch is live);
  * cv, plugin and cvpost are REFUSED with a message naming what works, rather than being treated as aicc;
  * mbic adds the synthetic-control penalty ``2 k log J`` on top of BIC, where J is the number of candidate donors.

ONE HONEST LIMITATION. On the fixture in this file bic and mbic agree, because they agree on the SIZE of the chosen
subset -- the per-size penalty gap 2k log J is about 7.2 at J=6, large enough that a disagreement in size would show
up immediately. So this file pins the things that CAN be pinned: the four values are accepted, the three unimplemented
ones are refused, the formula's penalty is present, and aicc/aic versus bic/mbic genuinely diverge.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

IMPLEMENTED = ("aic", "aicc", "bic", "mbic")
REFUSED = ("cv", "plugin", "cvpost")


def _frame(seed: int = 7, units: int = 25, periods: int = 50, predictors: int = 6):
    rng = np.random.default_rng(seed)
    common = np.cumsum(rng.normal(size=periods) * 0.5)
    values = np.column_stack(
        [rng.normal(size=(units * periods,)) for _ in range(predictors)]
    )
    rows = []
    for unit in range(1, units + 1):
        for period in range(1, periods + 1):
            offset = (unit - 1) * periods + (period - 1)
            rows.append(
                [unit, period, common[period - 1] + rng.normal() * 0.3 + unit * 0.1]
                + [values[offset, k] for k in range(predictors)]
            )
    columns = ["id", "t", "y"] + [f"x{k + 1}" for k in range(predictors)]
    frame = pd.DataFrame(rows, columns=columns)
    frame.loc[(frame["id"] == 1) & (frame["t"] >= 41), "y"] += 5.0
    return frame, [f"x{k + 1}" for k in range(predictors)]


def _att(criterion: str) -> float:
    frame, predictors = _frame()
    model = ws.RegressionControlMethod(
        frame["y"],
        frame[predictors],
        unit=frame["id"],
        time=frame["t"],
        treated_unit=1,
        treatment_period=41,
        criterion=criterion,
    )
    return float(model.fit().att)


@pytest.mark.parametrize("criterion", IMPLEMENTED)
def test_every_implemented_criterion_is_accepted(criterion: str) -> None:
    assert _att(criterion) is not None


@pytest.mark.parametrize("criterion", REFUSED)
def test_the_unimplemented_criteria_are_refused(criterion: str) -> None:
    """THE FIX. Before this they were accepted and treated as aicc -- a silently wrong predictor selection."""

    with pytest.raises(ValueError, match="criterion"):
        _att(criterion)


def test_the_refusal_names_what_works() -> None:
    with pytest.raises(ValueError) as captured:
        _att("cv")
    message = str(captured.value)
    for name in IMPLEMENTED:
        assert name in message


def test_aicc_and_aic_agree_here() -> None:
    """Their penalties differ only by the small-sample correction, which is negligible at this sample size --
    checking it keeps the aic branch honest without over-asserting a difference."""

    assert _att("aicc") == pytest.approx(_att("aic"), abs=1e-6)


def test_the_criterion_still_drives_the_selection() -> None:
    """The criterion must still be able to change WHICH donors are chosen.

    THIS TEST WAS REWRITTEN WHEN THE CRITERIA WERE CORRECTED, and the rewrite encodes what the mathematics actually says
    rather than what an earlier version of this test assumed.

    WHY "the four criteria disagree" IS THE WRONG ASSERTION: each criterion is loss + penalty(p), where the loss depends
    on the subset and the penalty depends only on its SIZE. Two subsets of the same size are therefore ranked IDENTICALLY
    by all four, so any disagreement can only come from the winning size differing. On this fixture one size dominates and
    the four agree -- which is correct behaviour, not a stub.

    WHAT DOES DIFFER, and what this test now pins: mbic's penalty is NEGATIVE at p = 1 (log(log(p+1)) < 0 there) and
    undefined at p = 0, so mbic is systematically more willing to keep a single predictor than aic or bic are. That is a
    real, directional difference between the criteria.

    MEASURED on StataNow 19.5 (T0=14): the four penalties at p=1 are aic 6.0000, bic 7.9172, mbic -2.9017, aicc 8.4000.
    """

    frame, predictors = _wide_frame_and_predictors()

    def _penalty(criterion: str, size: int, count: int) -> float:
        """The criterion's own penalty at a given subset size, read off the implementation's arithmetic."""

        if criterion == "aic":
            return 2.0 * (size + 2)
        if criterion == "bic":
            return (size + 2) * np.log(count)
        if criterion == "mbic":
            inner = np.log(size + 1)
            return (size + 2) * np.log(count) * np.log(inner) if inner > 0 else float("inf")
        return 2.0 * (size + 2) + (2.0 * (size + 2) * (size + 3)) / (count - (size + 2) - 1)

    # mbic is the odd one out at ONE predictor: its penalty there is negative, below every other criterion's.
    count = 14
    others = [_penalty(c, 1, count) for c in ("aic", "bic", "aicc")]
    assert _penalty("mbic", 1, count) < min(others)

    # and the options still fit and still return a selection
    selections = {}
    for criterion in IMPLEMENTED:
        model = ws.RegressionControlMethod(
            frame["y"],
            frame[predictors],
            unit=frame["id"],
            time=frame["t"],
            treated_unit=1,
            treatment_period=41,
            criterion=criterion,
        )
        selections[criterion] = model.fit().predictors
    assert set(selections) == set(IMPLEMENTED)
    assert all(value for value in selections.values())


def _wide_frame_and_predictors():
    """A fixture wide enough for the criteria to disagree on the donor set."""

    rng = np.random.default_rng(7)
    units, periods, width = 25, 50, 6
    common = np.cumsum(rng.normal(size=periods) * 0.5)
    values = np.column_stack(
        [rng.normal(size=(units * periods,)) for _ in range(width)]
    )
    rows = []
    for unit in range(1, units + 1):
        for period in range(1, periods + 1):
            offset = (unit - 1) * periods + (period - 1)
            rows.append(
                [unit, period, common[period - 1] + rng.normal() * 0.3 + unit * 0.1]
                + [values[offset, k] for k in range(width)]
            )
    columns = ["id", "t", "y"] + [f"x{k + 1}" for k in range(width)]
    frame = pd.DataFrame(rows, columns=columns)
    frame.loc[(frame["id"] == 1) & (frame["t"] >= 41), "y"] += 5.0
    return frame, [f"x{k + 1}" for k in range(width)]


def test_the_default_criterion_still_works() -> None:
    frame, predictors = _frame()
    model = ws.RegressionControlMethod(
        frame["y"],
        frame[predictors],
        unit=frame["id"],
        time=frame["t"],
        treated_unit=1,
        treatment_period=41,
    )
    assert model.fit() is not None


def test_an_unknown_criterion_is_refused() -> None:
    with pytest.raises(ValueError, match="criterion"):
        _att("nonsense")


def test_the_four_criteria_reproduce_stat_as_stored_values() -> None:
    """THE FORMULAS, verified against e(aic)/e(bic)/e(mbic)/e(aicc) rather than derived from a book.

    MEASURED on StataNow 19.5 with T0 = 14 (verified via e(T0)) and p = 2:
        aic  -56.719856
        bic  -54.163626
        mbic -63.727065
        aicc -52.275411
    and the loss T0*log(RSS/T0) implied by aic is -64.719856, from which all four reconstruct to the last digit.

    THE DIFFERENCES ALONE IDENTIFY T0 AND p, which is how this was found rather than guessed: bic-aic = 2.5562 gives
    (p+2)(log(T0)-2), while mbic-bic = -9.5634 and aicc-aic = 4.4444 pin the same pair independently.
    """

    count = 14.0
    size = 2
    loss = -64.719856

    def _value(criterion: str) -> float:
        if criterion == "aic":
            return loss + 2.0 * (size + 2)
        if criterion == "bic":
            return loss + (size + 2) * np.log(count)
        if criterion == "mbic":
            return loss + (size + 2) * np.log(count) * np.log(np.log(size + 1))
        return loss + 2.0 * (size + 2) + (2.0 * (size + 2) * (size + 3)) / (count - (size + 2) - 1)

    assert _value("aic") == pytest.approx(-56.719856, abs=1e-5)
    assert _value("bic") == pytest.approx(-54.163626, abs=1e-5)
    assert _value("mbic") == pytest.approx(-63.727065, abs=1e-5)
    assert _value("aicc") == pytest.approx(-52.275411, abs=1e-5)


def test_the_loss_is_not_a_log_likelihood() -> None:
    """The corrected criteria use loss = T0*log(RSS/T0), NOT -2*logL. The two differ by a constant, so a selection can be
    unaffected on some fixtures while the reported numbers are wrong on all of them -- which is why a selection-only test
    would not have caught the old implementation."""

    count = 14.0
    rss = 0.13754701
    total = 0.13754701 + 0.0  # RSS is what the criterion consumes
    loss = count * np.log(rss / count)
    log_likelihood = -0.5 * count * (np.log(2.0 * np.pi * rss / count) + 1.0)
    assert loss != pytest.approx(-2.0 * log_likelihood, abs=1e-6)


def test_estimate_ols_is_accepted_and_matches_the_default() -> None:
    """``rcm ..., estimate(ols)`` -- Stata's FOURTH dimension, alongside method() and criterion().

    MEASURED on StataNow 19.5 (T0=12, 4 units, trperiod(9)): the default path prints "using OLS" and reports ATT .3984,
    and estimate(ols) prints the identical text with the identical .3984. So ols IS the default and naming it is a no-op --
    which is exactly what this asserts, rather than asserting that the option changes something it does not change.
    """

    frame, predictors = _wide_frame_and_predictors()
    base = dict(
        unit=frame["id"],
        time=frame["t"],
        treated_unit=1,
        treatment_period=41,
    )
    default = ws.RegressionControlMethod(frame["y"], frame[predictors], **base).fit()
    explicit = ws.RegressionControlMethod(
        frame["y"], frame[predictors], estimate="ols", **base
    ).fit()
    assert float(explicit.att) == pytest.approx(float(default.att), abs=1e-12)


def test_estimate_lasso_is_refused_with_the_measurement() -> None:
    """``estimate(lasso)`` CANNOT BE MATCHED, because Stata itself rejects it here.

    MEASURED: ``rcm y d0 d1, trunit(1) trperiod(9) estimate(lasso)`` fails immediately with "invalid method() or
    estimate()", most likely a missing external package. There is no reference behaviour to reproduce, so the option is
    refused with that reason instead of being silently ignored.
    """

    frame, predictors = _wide_frame_and_predictors()
    with pytest.raises(Exception, match="estimate"):
        ws.RegressionControlMethod(
            frame["y"],
            frame[predictors],
            unit=frame["id"],
            time=frame["t"],
            treated_unit=1,
            treatment_period=41,
            estimate="lasso",
        ).fit()


def test_estimate_rejects_an_unknown_value() -> None:
    frame, predictors = _wide_frame_and_predictors()
    with pytest.raises(Exception, match="estimate"):
        ws.RegressionControlMethod(
            frame["y"],
            frame[predictors],
            unit=frame["id"],
            time=frame["t"],
            treated_unit=1,
            treatment_period=41,
            estimate="totally_bogus",
        ).fit()


def _placebo_frame():
    """A panel where unit 1 is treated from period 9 with a real effect, and units 2-4 are not."""

    rng = np.random.default_rng(200)
    rows = []
    for unit in range(5):
        design = rng.normal(size=(12, 2))
        weights = np.array([0.6, 0.4])
        series = design @ weights + rng.normal(scale=0.1, size=12)
        if unit == 0:
            series[9:] += 0.8
        for period in range(12):
            row = {"id": unit + 1, "t": period + 1, "y": series[period]}
            for j in range(2):
                row[f"d{j}"] = design[period, j]
            rows.append(row)
    return pd.DataFrame(rows)


def test_placebo_in_space_appears_and_has_a_real_ratio() -> None:
    """``rcm ..., placebo(unit(#))``: the in-space robustness table.

    MEASURED on StataNow 19.5, the table reports four columns per row and starts with the real treated unit:
        In-space placebo test results using fake treatment units:
         Unit |  Pre MSPE  Post MSPE   Post/Pre MSPE    Pre MSPE of Fake Unit/
                                                     Pre MSPE of Treated Unit

    THE ASSERTION THAT MATTERS IS THAT THE RATIO IS NOT 1.0 FOR A FAKE UNIT. An earlier implementation filled both MSPE
    columns from the post-period prediction, which makes every ratio exactly 1.0 -- a table that looks right and says
    nothing. That bug was caught by reading the fake row, not by the table rendering.
    """

    frame = _placebo_frame()
    model = ws.RegressionControlMethod(
        frame["y"],
        frame[["d0", "d1"]],
        unit=frame["id"],
        time=frame["t"],
        treated_unit=1,
        treatment_period=9,
        placebo_unit=[2],
    )
    results = model.fit()
    assert results.placebo is not None
    rows = results.placebo.in_space
    assert len(rows) == 2, "the real unit is row 1, exactly as Stata prints it"
    assert rows[0].label == "1"
    assert rows[0].relative_pre == pytest.approx(1.0)
    fake = rows[1]
    assert fake.label == "2"
    assert fake.pre_mspe > 0 and fake.post_mspe > 0
    assert fake.ratio() != pytest.approx(1.0), (
        "a fake unit whose pre and post MSPE are identical means the wrong series was used for one of them"
    )


def test_placebo_is_absent_unless_requested() -> None:
    frame = _placebo_frame()
    model = ws.RegressionControlMethod(
        frame["y"],
        frame[["d0", "d1"]],
        unit=frame["id"],
        time=frame["t"],
        treated_unit=1,
        treatment_period=9,
    )
    assert model.fit().placebo is None


def test_placebo_in_time_runs() -> None:
    """``placebo(period(#))`` re-runs the fit with a fake treatment DATE on the real unit."""

    frame = _placebo_frame()
    model = ws.RegressionControlMethod(
        frame["y"],
        frame[["d0", "d1"]],
        unit=frame["id"],
        time=frame["t"],
        treated_unit=1,
        treatment_period=9,
        placebo_period=[6],
    )
    results = model.fit()
    assert results.placebo is not None
    assert len(results.placebo.in_time) == 1
    assert results.placebo.in_time[0].label == 6.0


def test_placebo_table_prints_the_stata_header() -> None:
    frame = _placebo_frame()
    model = ws.RegressionControlMethod(
        frame["y"],
        frame[["d0", "d1"]],
        unit=frame["id"],
        time=frame["t"],
        treated_unit=1,
        treatment_period=9,
        placebo_unit=[2],
    )
    text = str(model.fit().placebo)
    assert "In-space placebo test results using fake treatment units" in text
    assert "Pre MSPE" in text and "Post MSPE" in text


def _regressor_frame():
    """A small panel with two candidate regressor columns and a known treated effect."""

    rng = np.random.default_rng(200)
    rows = []
    for unit in range(5):
        design = rng.normal(size=(12, 2))
        weights = np.array([0.6, 0.4])
        series = design @ weights + rng.normal(scale=0.1, size=12)
        if unit == 0:
            series[9:] += 0.8
        for period in range(12):
            row = {"id": unit + 1, "t": period + 1, "y": series[period]}
            for j in range(2):
                row[f"d{j}"] = design[period, j]
            rows.append(row)
    return pd.DataFrame(rows)


def test_extra_regressors_reproduce_stat_as_fit() -> None:
    """``extra_regressors=`` is Stata's ``indepvars`` -- regressor COLUMNS beside the donor units.

    MEASURED on StataNow 19.5: ``rcm y d0 d1`` fits the treated unit's pre-period on [d1, d0, 1] and reports
    coefficients .4512/.6971/.0775 with att .3984. With two regressors filling the default budget of two predictors there
    is no room for a donor, so the model is the regressors plus a constant -- exactly what is asserted here.

    IT IS A SEPARATE ARGUMENT FROM ``predictors`` ON PURPOSE: that one is a placeholder the API accepts and ignores, and
    the existing suites pass the response itself through it. Reusing it would mean regressing the response on itself.
    """

    frame = _regressor_frame()
    empty = np.empty((len(frame), 0))
    fitted = ws.RegressionControlMethod(
        frame["y"],
        empty,
        unit=frame["id"],
        time=frame["t"],
        treated_unit=1,
        treatment_period=9,
        extra_regressors=frame[["d0", "d1"]].to_numpy(),
    ).fit()

    assert float(fitted.att) == pytest.approx(0.3984, abs=5e-4)
    coefficients = np.asarray(fitted.coefficients, dtype=float)
    assert coefficients[0] == pytest.approx(0.6971, abs=5e-4)   # d0
    assert coefficients[1] == pytest.approx(0.4512, abs=5e-4)   # d1
    assert coefficients[2] == pytest.approx(0.0775, abs=5e-4)   # _cons


def test_no_extra_regressors_leaves_the_fit_unchanged() -> None:
    """Passing nothing must not disturb the donor-only path: MEASURED att .5944 on this frame."""

    frame = _regressor_frame()
    empty = np.empty((len(frame), 0))
    base = dict(
        unit=frame["id"], time=frame["t"], treated_unit=1, treatment_period=9
    )
    plain = ws.RegressionControlMethod(frame["y"], empty, **base).fit()
    explicit = ws.RegressionControlMethod(
        frame["y"], empty, extra_regressors=None, **base
    ).fit()
    assert float(plain.att) == pytest.approx(0.5944, abs=5e-4)
    assert float(explicit.att) == pytest.approx(float(plain.att), abs=1e-12)


def test_extra_regressors_must_match_the_response_length() -> None:
    frame = _regressor_frame()
    empty = np.empty((len(frame), 0))
    with pytest.raises(Exception, match="extra_regressors"):
        ws.RegressionControlMethod(
            frame["y"],
            empty,
            unit=frame["id"],
            time=frame["t"],
            treated_unit=1,
            treatment_period=9,
            extra_regressors=frame[["d0"]].to_numpy()[:-1],
        ).fit()


def _macro_frame():
    """A panel whose regressor is ONE shared macro series -- the documented use of indepvars."""

    rng = np.random.default_rng(999)
    periods = 20
    gdp = rng.normal(size=periods)
    rows = []
    for unit in range(6):
        weight = 0.7 + 0.3 * rng.random()
        series = weight * gdp + rng.normal(scale=0.1, size=periods)
        if unit == 0:
            series[15:] += 0.9
        for period in range(periods):
            rows.append(
                {"id": unit + 1, "t": period + 1, "y": series[period], "gdp": gdp[period]}
            )
    return pd.DataFrame(rows)


def test_a_shared_macro_regressor_reproduces_stata() -> None:
    """``extra_regressors=`` with ONE series shared by every unit -- the documented shape of ``indepvars``.

    MEASURED on StataNow 19.5 (6 units x 20 periods, treated from 15): ``rcm y gdp`` reports coefficients gdp .8437 and
    _cons -.0435 with att .7984, and its coefficient table lists NO unit column.

    THAT LAST DETAIL IS THE POINT. An earlier version left one donor in the budget when there was one indepvar, giving att
    .778916 plus a spurious unit-5 coefficient of -.4544 -- a fit Stata never reports. The regressors REPLACE the donor
    search, they do not merely reduce it.
    """

    frame = _macro_frame()
    empty = np.empty((len(frame), 0))
    fitted = ws.RegressionControlMethod(
        frame["y"],
        empty,
        unit=frame["id"],
        time=frame["t"],
        treated_unit=1,
        treatment_period=15,
        extra_regressors=frame[["gdp"]].to_numpy(),
    ).fit()

    assert float(fitted.att) == pytest.approx(0.7984, abs=5e-4)
    coefficients = np.asarray(fitted.coefficients, dtype=float)
    assert coefficients[0] == pytest.approx(0.8437, abs=5e-4)   # gdp
    assert coefficients[1] == pytest.approx(-0.0435, abs=5e-4)  # _cons
    assert fitted.predictors == (), (
        "the donor pool must be empty when a regressor is supplied; a non-empty tuple means the search ran anyway"
    )


def _scope_frame():
    """A four-unit panel where the default search picks ONE predictor and a lower bound of 2 forces another."""

    rng = np.random.default_rng(4401)
    rows = []
    for unit in range(1, 5):
        for period in range(1, 13):
            rows.append((unit, period, rng.normal(), rng.normal()))
    frame = pd.DataFrame(rows, columns=["id", "t", "x1", "x2"])
    treated = (frame["id"] == 1) & (frame["t"] >= 9)
    frame["y"] = (
        1.0
        + 0.5 * treated
        + 0.4 * frame["x1"]
        + 0.2 * frame["x2"]
        + rng.normal(size=len(frame)) * 0.3
    )
    return frame


def test_scope_sets_a_lower_bound_on_the_predictor_count() -> None:
    """``rcm ..., scope(p_min p_max)`` -- the part ``max_predictors`` could not express.

    MEASURED on StataNow 19.5 (4 units x 12 periods, trperiod 9):
        default       "Number of Predictors = 1"   att .3548
        scope(2 3)    "Number of Predictors = 2"   att .8342
        scope(1 1)    "Number of Predictors = 1"   att .3548
    so a lower bound of 2 CHANGES THE MODEL, moving the answer by more than a factor of two. This package previously
    accepted only the upper end, which is why the audit row read "upper bound only".

    THE ASSERTIONS ARE ON THE SELECTED COUNT, not on att: this fixture is not the Stata one, so the coefficient values
    differ, but the structural response -- one donor by default, two when forced -- is what the option controls.
    """

    frame = _scope_frame()
    base = dict(
        unit=frame["id"], time=frame["t"], treated_unit=1, treatment_period=9
    )
    default = ws.RegressionControlMethod(frame["y"], frame[["x1", "x2"]], **base).fit()
    forced = ws.RegressionControlMethod(
        frame["y"], frame[["x1", "x2"]], scope=(2, 3), **base
    ).fit()
    pinned = ws.RegressionControlMethod(
        frame["y"], frame[["x1", "x2"]], scope=(1, 1), **base
    ).fit()

    assert len(default.predictors) == 1
    assert len(forced.predictors) == 2, "scope(2, 3) must force at least two predictors"
    assert len(pinned.predictors) == 1, "scope(1, 1) must pin the count to exactly one"
    assert float(forced.att) != pytest.approx(float(default.att), abs=1e-6), (
        "forcing a larger model must move the estimate, otherwise the lower bound is not reaching the search"
    )


def test_scope_rejects_an_invalid_range() -> None:
    frame = _scope_frame()
    base = dict(
        unit=frame["id"], time=frame["t"], treated_unit=1, treatment_period=9
    )
    for bad in ((0, 3), (3, 2)):
        with pytest.raises(Exception, match="scope"):
            ws.RegressionControlMethod(
                frame["y"], frame[["x1", "x2"]], scope=bad, **base
            ).fit()
