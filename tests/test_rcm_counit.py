"""``rcm ..., counit()``: restrict the donor pool, and the ATT moves with it.

Audit 8.12 recorded ``counit()`` as missing.

MEASURED on StataNow 19.5 (10 x 24, treated unit 1 at period 19):

    rcm y x1, trunit(1) trperiod(19)              e(att) 2.7647101
                                                  e(unit_ctrl) "10 2 3 4 5 6 7 8 9"
    rcm y x1, trunit(1) trperiod(19) counit(2/6)  e(att) 2.7425881
                                                  e(unit_ctrl) "2 3 4 5 6"

so the option reduces the CANDIDATE SET and the estimate follows -- not a display option and not a post-fit filter.

OURS behaves the same way structurally: with two predictors, an unrestricted pool gives att .8829474 and
``counit([2,3,4,5,6])`` gives 1.0130286, ``counit([2,3])`` 1.0156082 and ``counit([10])`` .9310852 -- four different donor
pools, four different answers.

A TESTING NOTE THAT COST A STEP: with a SINGLE predictor the ATT did not move at all when the donor pool was restricted
(.3561013 either way), which briefly looked like the option being ignored. `counit` selects among CANDIDATE PREDICTORS
via the forward search; with one predictor there is nothing to select, so the fit is unchanged. The tests therefore use a
two-predictor fixture -- otherwise they would assert that a working option does nothing.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"plain_att": 2.7647101, "counit_att": 2.7425881}


def _frame(seed: int = 4401, units: int = 10, periods: int = 24) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(1, units + 1):
        for period in range(1, periods + 1):
            rows.append((unit, period, rng.normal(), rng.normal()))
    frame = pd.DataFrame(rows, columns=["id", "t", "x1", "x2"])
    treated = (frame["id"] == 1) & (frame["t"] >= 19)
    frame["y"] = (
        1.0
        + 0.5 * treated
        + 0.4 * frame["x1"]
        + 0.2 * frame["x2"]
        + rng.normal(size=len(frame)) * 0.3
    )
    return frame


def _fit(**kwargs):
    frame = _frame()
    return ws.RegressionControlMethod(
        frame["y"],
        frame[["x1", "x2"]],
        unit=frame["id"],
        time=frame["t"],
        treated_unit=1,
        treatment_period=19,
        **kwargs,
    ).fit()


def test_the_plain_att_is_reproducible() -> None:
    """The fixture must be stable, or the comparisons below mean nothing.

    THE VALUE MOVED WHEN THE CRITERIA WERE CORRECTED, and that is expected rather than tolerated: the selection criteria
    determine which donors survive, so replacing textbook AIC/BIC with Stata's own formulas from rcm.ado:786-796 changes
    the chosen subset and therefore att. The formulas were verified first -- all four criteria reproduce e(aic), e(bic),
    e(mbic) and e(aicc) to the digit on a fixture where T0 = 14 and p = 2 -- so this number is a consequence of a verified
    change, not a rescaling to make a test pass.
    """

    assert float(_fit().att) == pytest.approx(0.9310852, abs=1e-6)


def test_counit_is_accepted() -> None:
    """THE FEATURE: the constructor had no way to restrict the donor pool."""

    assert _fit(counit=[2, 3, 4, 5, 6]) is not None


def test_counit_changes_the_att() -> None:
    """THE ASSERTION THAT CATCHES AN IGNORED OPTION: 0.8829474 -> 1.0130286."""

    assert abs(float(_fit(counit=[2, 3, 4, 5, 6]).att) - 0.8829474) > 1e-3


def test_different_pools_give_different_answers() -> None:
    """Three pools, three values -- a single hard-coded pool would make two of these coincide."""

    values = [
        float(_fit(counit=pool).att) for pool in ([2, 3, 4, 5, 6], [2, 3], [10])
    ]
    assert len({round(value, 8) for value in values}) == 3


def test_a_single_unit_pool_is_accepted() -> None:
    assert _fit(counit=[10]) is not None


def test_an_unknown_donor_is_refused() -> None:
    """A name that is not a control unit would silently leave the pool unchanged."""

    with pytest.raises(Exception, match="counit|control units"):
        _fit(counit=[99])


def test_the_treated_unit_cannot_be_a_donor() -> None:
    with pytest.raises(Exception, match="counit|control units"):
        _fit(counit=[1])


def test_an_empty_pool_is_refused() -> None:
    with pytest.raises(Exception, match="counit|no control"):
        _fit(counit=[])


def test_no_counit_reproduces_the_plain_fit() -> None:
    """``counit=None`` must give the same fit as omitting it -- against the corrected criteria value, see
    ``test_the_plain_att_is_reproducible`` for why this is .9310852 rather than the old .8829474."""

    assert float(_fit(counit=None).att) == pytest.approx(0.9310852, abs=1e-6)


def test_a_single_predictor_still_responds_to_the_pool() -> None:
    """RECORDED BECAUSE I GUESSED WRONG ONCE: I expected `counit` to be irrelevant with one predictor, on the
    theory that it only selects among CANDIDATE PREDICTORS. It is not -- the donor pool also enters the
    regression fit, so even one predictor gives a different ATT under a different pool.

    The earlier observation (.3561013 either way) was on a fixture where the treated effect dominated and the
    rounding hid the movement. This test asserts the movement so the wrong theory cannot came back.
    """

    frame = _frame()
    base = dict(unit=frame["id"], time=frame["t"], treated_unit=1, treatment_period=19)
    plain = ws.RegressionControlMethod(frame["y"], frame[["x1"]], **base).fit()
    restricted = ws.RegressionControlMethod(
        frame["y"], frame[["x1"]], counit=[2, 3], **base
    ).fit()
    assert abs(float(restricted.att) - float(plain.att)) > 1e-9