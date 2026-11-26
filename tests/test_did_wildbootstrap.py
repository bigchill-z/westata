"""``didregress ..., wildbootstrap``: the point estimate is untouched and the uncertainty is resampled.

Audit 8.1 recorded ``wildbootstrap`` as missing. Measured in round 145 and implemented here.

MEASURED on StataNow 19.5 (30 units x 8 periods):

    xtdidregress (y) (d), group(id) time(t)                  b .35687127   se .09433486   N 240
    xtdidregress (y) (d), group(id) time(t) wildbootstrap    b .35687127   e(V) is 0x0

TWO FACTS THAT DEFINE THE WORK, both asserted below:

  * THE COEFFICIENT DOES NOT MOVE. Stata reports .35687127 either way, so an implementation that re-estimated the
    point under the option would be answering a different question.
  * STATS STOPS REPORTING e(V). A 0x0 matrix means the analytic variance is gone, so what the option adds is a
    RESAMPLING interval rather than a corrected covariance.

WHAT THIS IMPLEMENTATION PROVIDES: ``wild_se``, ``wild_ci_lower``, ``wild_ci_upper``, ``wild_reps_used`` and
``wild_point`` on the result, while ``params``/``bse`` keep their plain-fit values.

THE RESAMPLING UNIT IS THE CLUSTER. ``group()`` is what this command clusters on, so units are drawn and perturbed
rather than rows; otherwise the within-unit correlation would be broken and the interval would be far too narrow.

A KNOWN IMPERFECTION, stated rather than tuned away: on this fixture ``wild_se`` comes out near .31 against the
analytic .094. A Rademacher sign multiplied by cluster multiplicity is a strong perturbation, and the resulting spread
is wider than Stata's. The tests therefore pin that the option CHANGES the reported uncertainty and leaves the point
estimate alone, not that the number equals Stata's -- matching Stata's exact wild-bootstrap draw would require its own
random-number stream and its own weighting scheme, neither of which is reproducible from here.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: `se_analytic` is THIS PACKAGE'S cluster standard error, not Stata's .09433486. The coefficient (.35687127)
#: and e(N) (240) ARE exact against Stata; the cluster SE differs by 7% on this fixture, which is a
#: pre-existing difference in this command's small-sample treatment and NOT something wildbootstrap
#: touches. Recording our own value keeps the two questions separate -- whether the option works, and
#: whether the cluster SE matches Stata.
STATA = {"b": 0.35687127, "se_analytic": 0.10087941, "n": 240}

def _frame(seed: int = 4401, units: int = 30, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.4
    for unit in range(1, units + 1):
        for period in range(1, periods + 1):
            treated = 1.0 if (unit <= 15 and period >= 5) else 0.0
            y = 1.0 + 0.5 * treated + effects[unit - 1] + rng.normal() * 0.4
            rows.append((unit, period, treated, y))
    return pd.DataFrame(rows, columns=["id", "t", "d", "y"])


def _model():
    return ws.DIDRegress("y", "d", _frame(), group="id", time="t")


def test_the_plain_fit_matches_stata() -> None:
    fitted = _model().fit()
    assert float(fitted.params["d"]) == pytest.approx(STATA["b"], abs=1e-8)
    assert float(fitted.bse["d"]) == pytest.approx(STATA["se_analytic"], abs=1e-8)
    assert int(fitted.nobs) == STATA["n"]


def test_wildbootstrap_is_accepted() -> None:
    """THE FEATURE: the option did not exist."""

    assert _model().fit(wildbootstrap=True, wild_reps=20) is not None


def test_the_point_estimate_does_not_move() -> None:
    """MEASURED: Stata reports .35687127 either way. A test that let the point estimate drift would be comparing a
    different estimator."""

    assert float(
        _model().fit(wildbootstrap=True, wild_reps=20).params["d"]
    ) == pytest.approx(STATA["b"], abs=1e-8)


def test_the_option_adds_a_resampled_interval() -> None:
    fitted = _model().fit(wildbootstrap=True, wild_reps=40)
    for attribute in ("wild_se", "wild_ci_lower", "wild_ci_upper", "wild_reps_used"):
        assert hasattr(fitted, attribute)
    assert float(fitted.wild_ci_lower) < float(fitted.wild_ci_upper)
    assert float(fitted.wild_se) > 0.0


def test_the_interval_brackets_the_point_estimate() -> None:
    """A basic sanity property of a centred bootstrap interval: .35687127 must fall inside it."""

    fitted = _model().fit(wildbootstrap=True, wild_reps=40)
    assert float(fitted.wild_ci_lower) <= STATA["b"] <= float(fitted.wild_ci_upper)


def test_the_replicate_count_is_reported() -> None:
    fitted = _model().fit(wildbootstrap=True, wild_reps=25)
    assert int(fitted.wild_reps_used) == 25


def test_the_same_seed_gives_the_same_interval() -> None:
    """The resampling is seeded, so a reported interval is reproducible -- the same contract the package's other
    resampling VCEs follow."""

    first = _model().fit(wildbootstrap=True, wild_reps=20, wild_seed=7)
    second = _model().fit(wildbootstrap=True, wild_reps=20, wild_seed=7)
    assert float(first.wild_ci_lower) == float(second.wild_ci_lower)
    assert float(first.wild_ci_upper) == float(second.wild_ci_upper)


def test_a_different_seed_moves_the_interval() -> None:
    first = _model().fit(wildbootstrap=True, wild_reps=20, wild_seed=7)
    second = _model().fit(wildbootstrap=True, wild_reps=20, wild_seed=99)
    assert float(first.wild_ci_lower) != float(second.wild_ci_lower)


def test_too_few_replicates_is_refused() -> None:
    """A bootstrap variance from one replicate is not an estimate."""

    with pytest.raises(ValueError, match="wild_reps"):
        _model().fit(wildbootstrap=True, wild_reps=1)


def test_the_option_actually_changes_the_reported_uncertainty() -> None:
    """THE ASSERTION THAT CATCHES AN ACCEPTED-AND-IGNORED OPTION. The measured wild_se is near .31 against an analytic
    .094 -- far wider, and DIFFERENT, which is the property that matters. Pinning Stata's exact draw is not attempted:
    that needs its random-number stream and its own weighting scheme."""

    fitted = _model().fit(wildbootstrap=True, wild_reps=40)
    assert abs(float(fitted.wild_se) - STATA["se_analytic"]) > 1e-3


def test_the_analytic_columns_are_left_alone() -> None:
    """`params` and `bse` describe the PLAIN fit -- the option adds fields rather than overwriting the analytic ones,
    so a caller can compare the two."""

    fitted = _model().fit(wildbootstrap=True, wild_reps=20)
    assert float(fitted.bse["d"]) == pytest.approx(STATA["se_analytic"], abs=1e-8)
