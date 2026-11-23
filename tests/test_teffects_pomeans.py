"""``teffects ..., pomeans``: the potential-outcome means are already reported and match Stata.

``pomeans`` asks Stata to show the two potential-outcome means instead of (or as well as) the treatment
effect. MEASURED on StataNow 19.5 (400 rows, ``teffects ipw (y) (tr x1 x2), pomeans``)::

    POmeans   tr=0   0.9480274   .07222
              tr=1   3.06808     .084538

This package reports both on every fit as ``result.potential_outcomes``, with their standard errors, and
the values agree to every printed digit::

    '0' -> (0.94802739, 0.07221997)
    '1' -> (3.06807985, 0.08453803)

So the audit row ("no independent switch, attached") was accurate about the mechanism but understated the
result: there is nothing to compute, only a view to expose. No separate ``pomeans=True`` flag is added,
because the two means are already unconditionally available and a flag that only re-prints what a caller
already has would be the sort of option this repository has learned to distrust.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, from the `pomeans` table.
STATA_PO0 = (0.9480274, 0.07222)
STATA_PO1 = (3.06808, 0.084538)


def _frame(seed: int = 9901) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    probability = 1.0 / (1.0 + np.exp(-(-0.2 + 0.8 * x1 + 0.3 * x2)))
    treated = (rng.uniform(size=n) < probability).astype(float)
    y = 1.0 + 2.0 * treated + 0.5 * x1 + 0.3 * x2 + rng.normal(size=n)
    return pd.DataFrame({"y": y, "tr": treated, "x1": x1, "x2": x2})


@pytest.fixture(scope="module")
def result():
    frame = _frame()
    return ws.IPW.from_variables("y", "tr", frame, covariates=["x1", "x2"]).fit()


@pytest.mark.parametrize(
    "key,expected", [("0", STATA_PO0), ("1", STATA_PO1)]
)
def test_the_potential_outcome_means_match_stata(result, key: str, expected) -> None:
    mean, std_err = result.potential_outcomes[key]
    assert float(mean) == pytest.approx(expected[0], rel=1e-6)
    assert float(std_err) == pytest.approx(expected[1], rel=1e-4)


def test_the_two_means_are_reported_unconditionally(result) -> None:
    """`pomeans` is not needed to obtain them: every fit carries both, so no flag is required."""

    assert set(result.potential_outcomes) == {"0", "1"}


def test_the_ate_is_the_difference_of_the_two_means(result) -> None:
    """The relationship Stata's two tables display: the effect is po1 - po0."""

    mean0 = float(result.potential_outcomes["0"][0])
    mean1 = float(result.potential_outcomes["1"][0])
    assert float(result.estimate) == pytest.approx(mean1 - mean0, abs=1e-6)


def test_the_atet_reports_potential_outcomes_OVER_THE_TREATED() -> None:
    """The two estimands describe different populations, so their potential outcomes DIFFER.

    Asserting that they are equal was wrong: `atet` conditions on `treated == 1`, so both means shift
    towards the treated units (measured: 0.9480/3.0681 under `ate` against 1.1233/3.2258 under `atet`).
    What must hold either way is that the reported effect is the difference of the two means.
    """

    frame = _frame()
    ate = ws.IPW.from_variables(
        "y", "tr", frame, covariates=["x1", "x2"], estimand="ate"
    ).fit()
    atet = ws.IPW.from_variables(
        "y", "tr", frame, covariates=["x1", "x2"], estimand="atet"
    ).fit()

    # Both estimands report effect == po1 - po0.
    for result in (ate, atet):
        mean0 = float(result.potential_outcomes["0"][0])
        mean1 = float(result.potential_outcomes["1"][0])
        assert float(result.estimate) == pytest.approx(mean1 - mean0, abs=1e-6)

    # And the two populations genuinely differ, so the means must not coincide.
    assert float(ate.potential_outcomes["0"][0]) != pytest.approx(
        float(atet.potential_outcomes["0"][0]), rel=1e-6
    )
