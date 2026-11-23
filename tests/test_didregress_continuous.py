"""``didregress ..., continuous``: a treatment intensity instead of a 0/1 indicator.

``didregress.sthlp:67`` describes the second block as taking "a binary treatment or a continuous
variable measuring treatment intensity", and ``sthlp:454`` records ``e(treatment_type)`` as ``binary``
or ``continuous``.

MEASURED on StataNow 19.5 (20 groups x 8 periods, a dose in [0, 3])::

    didregress (y) (dose), group(g) time(t)
        -> r(198) "invalid treatment variable ... Either the treatment does not vary ..."
    didregress (y) (dos, continuous), group(g) time(t)
        -> b 2.0364382347   se 0.0581547326

The refusal is worth reading carefully: the dose DOES vary within group (checked directly -- 0 of the 20
groups are constant), so what rejects it is the 0/1 test alone, not the within-variation test. That is
why ``continuous`` is a single relaxation and not a second estimator.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5.
STATA_CONTINUOUS = (2.0364382347, 0.0581547326)


def _frame(seed: int = 7701) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    groups, periods = 20, 8
    group = np.repeat(np.arange(groups), periods)
    time = np.tile(np.arange(1, periods + 1), groups)
    # A continuous INTENSITY in [0, 3), varying within every group.
    dose = rng.uniform(0.0, 3.0, size=group.size)
    y = (
        1.0
        + 0.5 * group / 10
        + 0.3 * time
        + 2.0 * dose
        + rng.normal(size=group.size) * 0.5
    )
    return pd.DataFrame({"y": y, "g": group, "t": time, "dose": dose})


def _by_name(result) -> dict[str, float]:
    return dict(
        zip((str(n) for n in result.param_names), np.asarray(result.params).ravel())
    )


def _se_by_name(result) -> dict[str, float]:
    return dict(
        zip(
            (str(n) for n in result.param_names),
            np.sqrt(np.diag(np.asarray(result.cov_params()))),
        )
    )


@pytest.fixture(scope="module")
def continuous_fit():
    frame = _frame()
    return ws.DIDRegress(
        outcome=("y",),
        treatment="dose",
        data=frame,
        group="g",
        time="t",
        continuous=True,
    ).fit()


def test_a_continuous_treatment_matches_stata(continuous_fit) -> None:
    assert _by_name(continuous_fit)["dose"] == pytest.approx(
        STATA_CONTINUOUS[0], rel=1e-9
    )
    assert _se_by_name(continuous_fit)["dose"] == pytest.approx(
        STATA_CONTINUOUS[1], rel=1e-9
    )


def test_the_default_still_requires_a_binary_treatment() -> None:
    """`continuous` must be opt-in: Stata rejects the dose without it (r198), and so does this."""

    frame = _frame()
    with pytest.raises(ConsistencyError, match="0/1 indicator"):
        ws.DIDRegress(
            outcome=("y",), treatment="dose", data=frame, group="g", time="t"
        ).fit()


def test_a_binary_treatment_is_unaffected_by_the_flag() -> None:
    """`continuous=True` on a 0/1 column must give the same answer as the default -- the flag only
    relaxes a check, it does not change the estimator."""

    frame = _frame()
    frame["d"] = (frame["dose"] > 1.5).astype(float)
    default = ws.DIDRegress(
        outcome=("y",), treatment="d", data=frame, group="g", time="t"
    ).fit()
    flagged = ws.DIDRegress(
        outcome=("y",),
        treatment="d",
        data=frame,
        group="g",
        time="t",
        continuous=True,
    ).fit()
    np.testing.assert_allclose(
        np.asarray(flagged.params).ravel(),
        np.asarray(default.params).ravel(),
        rtol=1e-12,
    )


def test_a_constant_continuous_treatment_is_refused() -> None:
    """It has no identifying variation at all, so this is a genuine error rather than a 0/1 matter."""

    frame = _frame()
    frame["dose"] = 2.0
    with pytest.raises(ConsistencyError, match="at least two distinct values"):
        ws.DIDRegress(
            outcome=("y",),
            treatment="dose",
            data=frame,
            group="g",
            time="t",
            continuous=True,
        ).fit()


def test_the_dose_varies_within_every_group() -> None:
    """Pins the premise of the previous test's docstring: the refusal is NOT about within-variation.

    If a future fixture change made the dose constant within groups, the binary rejection could start
    coming from a different check and the distinction would silently stop holding.
    """

    frame = _frame()
    spread = frame.groupby("g")["dose"].nunique()
    assert int((spread <= 1).sum()) == 0
