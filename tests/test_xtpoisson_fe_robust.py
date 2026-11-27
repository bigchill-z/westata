"""``xtpoisson, fe vce(robust)``: accepted, and the score had to be the multinomial one.

HISTORY, because the wrong answer was committed once. Round 245 measured that Stata ACCEPTS vce(robust) here and only
refuses vce(cluster), which exposed a comment in the source claiming the opposite (error.md 483). Round 247 tried to
implement the variance and produced se .00628885 against Stata's .03294237 -- an order of magnitude out -- and was
reverted rather than tuned.

THE MISTAKE IN ROUND 247: the score was formed from the SUBSET-ENUMERATION reading of the conditional likelihood (the
Chamberlain form used by xtlogit). But `xtpoisson, fe` maximises the MULTINOMIAL form:

    ll = sum_g sum_t y_gt * log softmax(eta_g)_t

so the score for group g carries the group's total count:

    s_g = sum_t (y_gt - n_g * softmax(eta_g)_t) * x_gt

with n_g = sum_t y_gt. That single difference is the whole gap.

MEASURED on StataNow 19.5, 60 panels x 8 periods:

    plain   se .03603258   Stata .03603293
    robust  se .03294172   Stata .03294237     (6.5e-7 apart -- the Hessian step size)

Round 247's subset score gave .00628885.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, 60x8 panel.
STATA_PLAIN = 0.03603293
STATA_ROBUST = 0.03294237
STATA_B = 0.37695824


def _frame(seed: int = 4401) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for unit in range(1, 61):
        effect = rng.normal() * 0.5
        for period in range(1, 9):
            rows.append((unit, period, effect, rng.normal()))
    frame = pd.DataFrame(rows, columns=["id", "t", "a", "x"])
    frame["y"] = rng.poisson(np.exp(0.5 + 0.4 * frame["x"] + frame["a"]))
    return frame


def _fitted(cov_type: str = "nonrobust"):
    return ws.PanelPoisson.from_formula(
        "y ~ x", _frame(), entity="id", method="fe"
    ).fit(cov_type=cov_type)


def test_robust_is_accepted() -> None:
    """THE FEATURE. Before this the package refused an option Stata supports."""

    assert np.all(np.isfinite(np.asarray(_fitted("robust").bse, dtype=float)))


def test_the_plain_standard_error_still_matches_stata() -> None:
    assert float(np.asarray(_fitted().bse)[0]) == pytest.approx(STATA_PLAIN, abs=1e-6)


def test_the_robust_standard_error_matches_stata() -> None:
    """MEASURED: .03294237. Round 247's subset-based score produced .00628885 here."""

    assert float(np.asarray(_fitted("robust").bse)[0]) == pytest.approx(
        STATA_ROBUST, abs=1e-6
    )


def test_robust_does_not_move_the_coefficient() -> None:
    """It is a variance estimator: the point estimate must be identical."""

    plain = float(np.asarray(_fitted().params)[0])
    robust = float(np.asarray(_fitted("robust").params)[0])
    assert plain == pytest.approx(robust, abs=1e-12)
    assert plain == pytest.approx(STATA_B, abs=1e-7)


def test_robust_is_smaller_than_plain_here() -> None:
    """A sanity check with direction: on this fixture Stata's robust se is the smaller of the two."""

    assert float(np.asarray(_fitted("robust").bse)[0]) < float(
        np.asarray(_fitted().bse)[0]
    )


def test_the_two_standard_errors_are_not_the_same_object() -> None:
    """Guards against the sandwich silently collapsing back to the observed information."""

    plain = float(np.asarray(_fitted().bse)[0])
    robust = float(np.asarray(_fitted("robust").bse)[0])
    assert abs(plain - robust) > 1e-3


def test_cluster_is_still_refused() -> None:
    """The refusal that IS real: Stata answers r(198) "option cluster not allowed"."""

    model = ws.PanelPoisson.from_formula(
        "y ~ x", _frame(), entity="id", method="fe"
    )
    with pytest.raises(Exception, match="cluster"):
        model.fit(cov_type="cluster", cov_kwds={"groups": _frame()["id"]})


def test_an_unsupported_cov_type_is_named() -> None:
    model = ws.PanelPoisson.from_formula(
        "y ~ x", _frame(), entity="id", method="fe"
    )
    with pytest.raises(Exception, match="supported: nonrobust, robust"):
        model.fit(cov_type="hc3")
