"""``teffects ra ..., fweight()``: a frequency weight, exact against Stata.

Audit 8.4 recorded ``fweight`` as missing on the treatment-effects family. For ``ra`` it is now implemented.

MEASURED on StataNow 19.5 (300 rows, ``teffects ra (y x) (t), ate``):

    plain      ATE .38825751
    [fw=w]     ATE .34251773

Ours reproduces both to every printed digit.

WHAT A FREQUENCY WEIGHT MEANS HERE: an observation with weight w counts w times. That is exactly weighted least
squares plus weighted means, which is what this does -- the estimator never has to materialise the expanded sample.

WHY THE OPTION HAD TO CHANGE THE ANSWER, not merely be accepted: the two ATEs differ by 12%. A version that stored the
weight and fitted unweighted would return .38825751 under a weighted command, and only someone holding the reference
value would notice. The test asserts the DIFFERENCE, not just that the argument is accepted.

WHAT IS NOT DONE: ``nnmatch`` and ``psmatch`` still take no weights. Their estimators build explicit matches, so a
frequency weight changes which observations are eligible as neighbours rather than simply reweighting a regression;
that is a different piece of work and stays recorded.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"plain": 0.38825751, "fweight": 0.34251773}


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    t = (rng.random(n) < 1.0 / (1.0 + np.exp(-(0.2 + 0.6 * x)))).astype(float)
    y = 1.0 + 0.5 * t + 0.4 * x + rng.normal(size=n)
    w = np.round(rng.uniform(1, 3, n))
    return pd.DataFrame({"y": y, "x": x, "t": t, "w": w})


def _ate(**kwargs) -> float:
    frame = _frame()
    return float(
        ws.TreatmentEffectsRa(
            frame["y"], frame["t"], frame[["x"]], **kwargs
        ).fit().ate
    )


def test_the_unweighted_ate_matches_stata() -> None:
    assert _ate() == pytest.approx(STATA["plain"], abs=1e-7)


def test_fweight_is_accepted() -> None:
    """THE FEATURE: the constructor had no weight argument."""

    frame = _frame()
    assert (
        ws.TreatmentEffectsRa(
            frame["y"], frame["t"], frame[["x"]], fweight=frame["w"]
        ).fit()
        is not None
    )


def test_the_weighted_ate_matches_stata() -> None:
    frame = _frame()
    fitted = ws.TreatmentEffectsRa(
        frame["y"], frame["t"], frame[["x"]], fweight=frame["w"]
    ).fit()
    assert float(fitted.ate) == pytest.approx(STATA["fweight"], abs=1e-7)


def test_the_weight_changes_the_estimate() -> None:
    """THE ASSERTION THAT CATCHES AN ACCEPTED-BUT-IGNORED OPTION: the two ATEs differ by 12%."""

    frame = _frame()
    weighted = ws.TreatmentEffectsRa(
        frame["y"], frame["t"], frame[["x"]], fweight=frame["w"]
    ).fit()
    assert abs(float(weighted.ate) - STATA["plain"]) > 1e-3


def test_a_mis_sized_weight_vector_is_refused() -> None:
    """A wrong-length weight would pair each observation with another row's frequency, which no shape check
    downstream could see."""

    frame = _frame()
    with pytest.raises(Exception, match="fweight|observations"):
        ws.TreatmentEffectsRa(
            frame["y"], frame["t"], frame[["x"]], fweight=np.ones(10)
        ).fit()


def test_a_negative_weight_is_refused() -> None:
    """A frequency weight counts repetitions; a negative one is meaningless rather than merely unusual."""

    frame = _frame()
    weights = np.ones(len(frame))
    weights[0] = -1.0
    with pytest.raises(Exception, match="fweight|non-negative"):
        ws.TreatmentEffectsRa(
            frame["y"], frame["t"], frame[["x"]], fweight=weights
        ).fit()


def test_unit_weights_reproduce_the_unweighted_fit() -> None:
    """The degenerate case: all-ones is a frequency of one, so the answer must be identical to no weights at all."""

    assert _ate(fweight=np.ones(len(_frame()))) == pytest.approx(
        STATA["plain"], abs=1e-6
    )


def test_the_treated_count_is_unchanged_but_nobs_expands() -> None:
    """`treated` counts OBSERVATIONS, but `nobs` follows the frequency weight.

    THIS TEST USED TO ASSERT THAT `nobs` WAS UNCHANGED, and that was wrong. MEASURED on StataNow 19.5 (300 rows, 30%
    carrying weight 2): `teffects ra (y x) (t) [fw=w], ate` reports e(N) 395 while the plain fit reports 300. A
    frequency weight REPLICATES observations, so the reported sample size grows; a pweight does not.

    The comment this replaces claimed Stata reported the same count with and without `[fw=]`, which is the kind of
    assertion that reads as a deliberate design choice while contradicting the reference.
    """

    frame = _frame()
    plain = ws.TreatmentEffectsRa(frame["y"], frame["t"], frame[["x"]]).fit()
    weighted = ws.TreatmentEffectsRa(
        frame["y"], frame["t"], frame[["x"]], fweight=frame["w"]
    ).fit()
    # The count of treated OBSERVATIONS is a property of the data, not of the weight.
    assert int(weighted.treated) == int(plain.treated)
    # e(N) is the EXPANDED count under a frequency weight.
    assert int(weighted.nobs) == int(frame["w"].sum())
    assert int(weighted.nobs) > int(plain.nobs)
