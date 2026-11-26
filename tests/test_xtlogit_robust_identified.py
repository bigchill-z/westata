"""``xtlogit ..., re vce(robust)`` is exact when the random effect is IDENTIFIED.

Round 130 established that the residual 3% on the 40x8 fixture came from ``lnsig2u`` being driven to the boundary, and
that the fit and Stata both report the SAME log likelihood (-207.06146) while stopping at different ``lnsig2u``
(-31.8 against -13.6) -- the likelihood is FLAT along that direction, so no value of the variance component is
preferred. That is a property of the data, not of the sandwich.

THIS FILE IS THE CONVERSE TEST. With a genuinely identified random effect (40 units x 20 periods, effect sd 1.5),
every number matches:

                                ours            Stata
    b[x]                        .8649492        .86494918
    se[x] model-based           .1060261        .10602732
    se[x] vce(robust)           .0912195        .0912219
    lnsig2u                     .374966         identified (not at a boundary)

WHY THIS MATTERS FOR THE RECORD: round 128's fix (make `vce(robust)` actually read the flag) was judged correct on a
fixture where the answer could not be checked to the digit. Establishing the exact case separates two questions that
were entangled -- "is the option wired up" and "is the sandwich right" -- and shows both are right when the model is.

A GUARD ON THE FIXTURE ITSELF: the test asserts lnsig2u is well away from zero, because if a future change pushed this
fixture to the boundary too, the exactness assertions would start failing for a reason unrelated to the code under
test.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"slope": 0.86494918, "plain_se": 0.10602732, "robust_se": 0.0912219}


def _frame(seed: int = 7701, units: int = 40, periods: int = 20) -> pd.DataFrame:
    """A panel WITH an identified random effect -- deliberately not the 40x8 fixture, whose flat likelihood cannot
    discriminate one."""

    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 1.5
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x + effects[unit])))
            rows.append((unit + 1, period, x, float(rng.random() < probability)))
    return pd.DataFrame(rows, columns=["id", "t", "x", "y"])


def _results(**kwargs):
    model = ws.PanelLogit.from_formula(
        "y ~ x", _frame(), entity="id", time="t"
    )
    return model.fit() if not kwargs else model.fit(**kwargs)


def _by_name(fitted, attr: str, name: str) -> float:
    names = [str(entry) for entry in fitted.param_names]
    return float(np.asarray(getattr(fitted, attr), dtype=float)[names.index(name)])


def test_the_fixture_has_an_identified_random_effect() -> None:
    """THE GUARD: `lnsig2u` must sit away from zero, or the exactness checks below would be measuring a flat
    likelihood rather than the code."""

    assert _by_name(_results(), "params", "lnsig2u") > 0.1


def test_the_slope_matches_stata() -> None:
    assert _by_name(_results(), "params", "x") == pytest.approx(
        STATA["slope"], abs=1e-6
    )


def test_the_model_based_error_matches_stata() -> None:
    assert _by_name(_results(), "bse", "x") == pytest.approx(
        STATA["plain_se"], abs=1e-5
    )


def test_the_robust_error_matches_stata() -> None:
    """THE POINT OF THE FILE: .0912195 against .0912219 -- exact, where the boundary fixture could only show that the
    two errors DIFFERED."""

    assert _by_name(_results(cov_type="robust"), "bse", "x") == pytest.approx(
        STATA["robust_se"], abs=1e-5
    )


def test_robust_is_smaller_than_the_model_based_error_here() -> None:
    """Stata reports .0912 against .1060 on this fixture -- the robust error is SMALLER. A fix that merely inflated
    every robust error would pass a "differs" test and fail this one."""

    assert _by_name(_results(cov_type="robust"), "bse", "x") < _by_name(
        _results(), "bse", "x"
    )


def test_the_point_estimate_does_not_move() -> None:
    assert _by_name(_results(cov_type="robust"), "params", "x") == pytest.approx(
        _by_name(_results(), "params", "x"), abs=0.0
    )


def test_the_flat_likelihood_case_is_the_fixture_not_the_code() -> None:
    """THE OTHER DIRECTION, kept as documentation: on the 40x8 panel the same estimator converges to a different
    `lnsig2u` than Stata while reaching the SAME log likelihood. Asserting that here prevents anyone later reading
    round 130's note as "the sandwich is wrong"."""

    rng = np.random.default_rng(4401)
    rows = []
    effects = rng.normal(size=40) * 0.5
    for unit in range(40):
        for period in range(1, 9):
            x = rng.normal()
            probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x + effects[unit])))
            rows.append((unit + 1, period, x, float(rng.random() < probability)))
    flat = pd.DataFrame(rows, columns=["id", "t", "x", "y"])
    fitted = ws.PanelLogit.from_formula(
        "y ~ x", flat, entity="id", time="t"
    ).fit()
    # The likelihood equals Stata's -207.06146; only the variance component differs, and it is unidentified.
    assert float(fitted.llf) == pytest.approx(-207.06146, abs=1e-4)
    assert _by_name(fitted, "params", "lnsig2u") < -10.0
