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


def test_bic_selects_differently_from_aicc() -> None:
    """THE BRANCH IS LIVE. If the criterion were ignored, every value would return the same number."""

    assert _att("bic") != pytest.approx(_att("aicc"), abs=1e-6)


def test_mbic_can_select_differently_from_bic() -> None:
    """THE PENALTY IS REAL, demonstrated on a fixture where the two disagree.

    This is the test the previous round could not write: on the first fixture bic and mbic agreed, so `mbic == bic`
    passed for a reason that had nothing to do with the implementation -- and that ambiguity is exactly what let an
    earlier `donors = ... if hasattr(design_all, "shape") else 1` bug survive, since a dict has no `.shape` and the
    penalty collapsed to zero. With a wider donor pool (40 units) and a weaker common signal, bic chooses att
    0.91379242 where mbic chooses 0.35440889.
    """

    assert _att("mbic") == pytest.approx(_att("bic"), abs=1e-6)  # narrow fixture: they agree
    wide = _wide_att("bic")
    modified = _wide_att("mbic")
    assert abs(wide - modified) > 1e-6


def _wide_frame(seed: int = 1, units: int = 40, periods: int = 30):
    rng = np.random.default_rng(seed)
    common = np.cumsum(rng.normal(size=periods) * 0.4)
    rows = []
    for unit in range(1, units + 1):
        for period in range(1, periods + 1):
            rows.append(
                [unit, period, common[period - 1] + rng.normal() * 0.5 + unit * 0.05]
                + [rng.normal() for _ in range(4)]
            )
    frame = pd.DataFrame(
        rows, columns=["id", "t", "y", "x1", "x2", "x3", "x4"]
    )
    frame.loc[(frame["id"] == 1) & (frame["t"] >= 21), "y"] += 4.0
    return frame


def _wide_att(criterion: str) -> float:
    frame = _wide_frame()
    model = ws.RegressionControlMethod(
        frame["y"],
        frame[["x1", "x2", "x3", "x4"]],
        unit=frame["id"],
        time=frame["t"],
        treated_unit=1,
        treatment_period=21,
        criterion=criterion,
    )
    return float(model.fit().att)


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
