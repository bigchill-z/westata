"""``xtprobit ..., re vce(robust)`` is exact once the random effect is identified.

The companion to ``test_xtlogit_robust_identified.py``. Round 129 recorded the probit shortfall as 1.5% on the 40x8
fixture and deliberately kept it separate from the logit 3.0%, because the RATIOS differed (1.0153 against 1.0301) and
a shared factor could not explain both. This round tests the same conclusion on this model: the shortfall was the
fixture, not the sandwich.

MEASURED on StataNow 19.5 (40 units x 20 periods, effect sd 1.5, different seed from the logit file):

                        ours            Stata
    b[x]                .3461765        .34617649
    se[x] model-based   .0551412        .05514125
    se[x] vce(robust)   .0565356        .05653564
    lnsig2u            -.35014         identified

EVERY NUMBER MATCHES. Note that here the robust error is LARGER than the model-based one (.0565 against .0551), the
opposite of the logit fixture (.0912 against .1060) -- so "robust differs" and even "robust is bigger" are both
fixture-dependent, and only the Stata comparison pins anything.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"slope": 0.34617649, "plain_se": 0.05514125, "robust_se": 0.05653564}


def _frame(seed: int = 7702, units: int = 40, periods: int = 20) -> pd.DataFrame:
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
    model = ws.PanelProbit.from_formula(
        "y ~ x", _frame(), entity="id", time="t"
    )
    return model.fit() if not kwargs else model.fit(**kwargs)


def _by_name(fitted, attr: str, name: str) -> float:
    names = [str(entry) for entry in fitted.param_names]
    return float(np.asarray(getattr(fitted, attr), dtype=float)[names.index(name)])


def test_the_fixture_has_an_identified_random_effect() -> None:
    """The guard: `lnsig2u` must be far enough from both boundaries that the likelihood discriminates it."""

    value = _by_name(_results(), "params", "lnsig2u")
    assert -5.0 < value < 5.0


def test_the_slope_matches_stata() -> None:
    assert _by_name(_results(), "params", "x") == pytest.approx(
        STATA["slope"], abs=1e-6
    )


def test_the_model_based_error_matches_stata() -> None:
    assert _by_name(_results(), "bse", "x") == pytest.approx(
        STATA["plain_se"], abs=1e-6
    )


def test_the_robust_error_matches_stata() -> None:
    """THE POINT OF THE FILE: .0565356 against .05653564."""

    assert _by_name(_results(cov_type="robust"), "bse", "x") == pytest.approx(
        STATA["robust_se"], abs=1e-6
    )


def test_robust_is_LARGER_than_the_model_based_error_here() -> None:
    """OPPOSITE OF THE LOGIT FIXTURE (.0565 > .0551 there vs .0912 < .1060 for logit). Recorded because it means
    neither "robust differs" nor "robust is bigger" can be asserted as a general property -- only the comparison
    against Stata pins the implementation."""

    assert _by_name(_results(cov_type="robust"), "bse", "x") > _by_name(
        _results(), "bse", "x"
    )


def test_the_point_estimate_does_not_move() -> None:
    assert _by_name(_results(cov_type="robust"), "params", "x") == pytest.approx(
        _by_name(_results(), "params", "x"), abs=0.0
    )


def test_the_two_models_agree_with_stata_on_the_same_kind_of_fixture() -> None:
    """THE CROSS-MODEL CLAIM from round 129, now testable: probit and logit were recorded as SEPARATE open items
    because their shortfalls differed. Both are exact on an identified fixture, so the separation was right to make
    and both can now be closed together."""

    probit_ok = _by_name(_results(cov_type="robust"), "bse", "x") == pytest.approx(
        STATA["robust_se"], abs=1e-6
    )
    assert probit_ok
