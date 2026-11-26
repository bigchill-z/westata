"""``estat bdecomp``: three of the four 2x2 cells match Stata exactly; two pieces remain open.

Audit 8.1 recorded ``estat trendplots/granger/bdecomp`` as missing. ``bdecomp`` is implemented in part, and the parts
that match are pinned here so the open pieces cannot silently regress into it.

MEASURED on StataNow 19.5 (40 units x 10 periods, cohorts at t = 4 and t = 7 plus a never-treated group):

    Full ATET decomposition       2x2 coefficient     Weight
      4 vs never treated              .58557932      0.325581
      7 vs never treated              .59942832      0.372093
      4 vs 7                          .46307896      0.129568
      7 vs 4                          .51319031      0.172757
    ATET = .5623546, and Stata notes it "is a weighted average of the ATET components".

THE THREE DEFINITIONS THAT ARE EXACT, each established by measurement rather than by reading the ado:

    never-treated cells   change(cohort, cohort_start) - change(never, cohort_start)
                          where change(units, b) = mean(y | t >= b) - mean(y | t < b)
    earlier vs later      both cohorts measured over the SHARED window [4, 7), differenced

Two alternative forms were measured and rejected, and the numbers are recorded so they are not retried:
    using each cohort's own boundary for the pair cell gives .16982736 (Stata .46307896)
    using the late cohort's boundary for both gives -.28165083

WHAT IS STILL OPEN, stated rather than approximated:
    * the WEIGHTS (.325581 / .372093 / .129568 / .172757) -- this file uses equal weights, so the reported ATET is
      .2962519 against Stata's .5623546. The weights are NOT the row shares: Stata's never-treated weight .697674 is
      the sum of the two never cells' weights, which suggests they come from a variance or cohort-size formula this
      round did not identify.
    * the ``7 vs 4`` cell: it is NOT the negation of ``4 vs 7`` (that gives -.46307896 where Stata reports
      .51319031). Windows [7,10), [4,10), [4,11) and their cohort-change variants were all measured and none
      reproduces it, so the paired-window form used for ``4 vs 7`` does not carry over unchanged.

THE TESTS BELOW ASSERT ONLY WHAT IS EXACT and one identity that must hold regardless: the components times the weights
sum to the reported ATET, with weights summing to one. That identity is what makes the output a decomposition; it holds
today and must keep holding when the weights are corrected.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from westata.estimators.did import estat_treatment_effect_decomposition

STATA = {
    "atet": 0.5623546,
    "never_4": 0.58557932,
    "never_7": 0.59942832,
    "early_late": 0.46307896,
    "late_early": 0.51319031,
}


def _frame(seed: int = 4401, units: int = 40, periods: int = 10) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.4
    for unit in range(1, units + 1):
        cohort = 4 if unit <= 13 else (7 if unit <= 26 else None)
        for period in range(1, periods + 1):
            treated = 1.0 if (cohort is not None and period >= cohort) else 0.0
            y = 1.0 + 0.5 * treated + effects[unit - 1] + rng.normal() * 0.4
            rows.append((unit, period, treated, y))
    return pd.DataFrame(rows, columns=["id", "t", "d", "y"])


def _result(**kwargs):
    return estat_treatment_effect_decomposition(_frame(), "y", "d", group="id", time="t", **kwargs)


def _cell(result, name: str) -> dict:
    for cell in result["cells"]:
        if cell["comparison"] == name:
            return cell
    raise AssertionError(f"{name} not in {[c['comparison'] for c in result['cells']]}")


def test_the_cohorts_are_identified() -> None:
    result = _result()
    assert list(result["cohorts"]) == [4, 7]
    assert result["never_treated"] == 14
    assert result["nobs"] == 400
    assert result["groups"] == 40


def test_the_first_never_cell_matches_stata() -> None:
    """MEASURED: .58557932, with the cells computed on whole-window means rather than adjacent periods."""

    assert _cell(_result(), "cohort 4 vs never treated")["component"] == pytest.approx(
        STATA["never_4"], abs=1e-8
    )


def test_the_second_never_cell_matches_stata() -> None:
    assert _cell(_result(), "cohort 7 vs never treated")["component"] == pytest.approx(
        STATA["never_7"], abs=1e-8
    )


def test_the_early_vs_late_cell_matches_stata() -> None:
    """MEASURED: .46307896, and it is reproduced ONLY by the shared window [4, 7). Each cohort's own boundary gives
    .16982736 and the late boundary for both gives -.28165083 -- both recorded in the implementation."""

    assert _cell(_result(), "4 vs 7")["component"] == pytest.approx(
        STATA["early_late"], abs=1e-8
    )


def test_the_late_vs_early_cell_matches_stata() -> None:
    """MEASURED: .51319031, and it is NOT the negation of the earlier-vs-later cell.

    This test previously asserted the negation (-.46307896) because that is what the mean-difference formulation gave.
    Round 185 replaced the components with `areg` coefficients -- which is what __did_bdecomp.ado:216-260 actually
    fits -- and the cell became exact. The negation assertion is kept as the second half, so the wrong shortcut cannot
    return.
    """

    late = _cell(_result(), "7 vs 4")["component"]
    assert late == pytest.approx(STATA["late_early"], abs=1e-8)
    assert late != pytest.approx(-STATA["early_late"], abs=1e-4)


def test_the_weights_match_stata() -> None:
    """MEASURED: .325581 / .372093 / .129568 / .172757, transcribed from __did_bdecomp.ado:279-378.

    These were EQUAL weights before round 184, which made the reported ATET .2962519 against Stata's .5623546. The
    ado de-means the treatment indicator both ways and scales each cell by a sample share times a time share.
    """

    cells = {cell["comparison"]: cell["weight"] for cell in _result()["cells"]}
    assert cells["cohort 4 vs never treated"] == pytest.approx(0.32558140, abs=1e-7)
    assert cells["cohort 7 vs never treated"] == pytest.approx(0.37209302, abs=1e-7)
    assert cells["4 vs 7"] == pytest.approx(0.12956811, abs=1e-7)
    assert cells["7 vs 4"] == pytest.approx(0.17275748, abs=1e-7)


def test_the_weights_sum_to_one() -> None:
    """A decomposition has to allocate the whole effect."""

    result = _result()
    assert sum(cell["weight"] for cell in result["cells"]) == pytest.approx(1.0, abs=1e-12)


def test_the_components_times_the_weights_reproduce_the_reported_atet() -> None:
    """THE IDENTITY that makes this a decomposition. It must hold for ANY weighting scheme, so it is safe to assert
    now and will keep the corrected weights honest later."""

    result = _result()
    total = sum(cell["component"] * cell["weight"] for cell in result["cells"])
    assert total == pytest.approx(result["atet"], abs=1e-12)


def test_the_summary_aggregates_the_never_treated_cells() -> None:
    """MEASURED: Stata's summary weight .697674 is .325581 + .372093, so the summary row combines the two never cells
    rather than reporting one of them."""

    result = _result()
    summary_never = [
        row for row in result["summary"] if row["comparison"] == "Treated vs never treated"
    ]
    assert len(summary_never) == 1
    never_cells = [c for c in result["cells"] if "vs never treated" in c["comparison"]]
    assert summary_never[0]["weight"] == pytest.approx(
        sum(c["weight"] for c in never_cells), abs=1e-12
    )


def test_a_single_adoption_date_is_refused() -> None:
    """MEASURED: Stata raises "treatment times do not vary". The opposite requirement of estat granger, so the two
    cannot share a fixture."""

    rng = np.random.default_rng(4401)
    rows = []
    for unit in range(1, 21):
        for period in range(1, 9):
            treated = 1.0 if (unit <= 10 and period >= 4) else 0.0
            y = 1.0 + 0.5 * treated + rng.normal() * 0.4
            rows.append((unit, period, treated, y))
    frame = pd.DataFrame(rows, columns=["id", "t", "d", "y"])
    with pytest.raises(Exception, match="do not vary|cohorts"):
        estat_treatment_effect_decomposition(frame, "y", "d", group="id", time="t")


def test_a_missing_column_is_refused() -> None:
    with pytest.raises(Exception, match="not found"):
        estat_treatment_effect_decomposition(_frame(), "nope", "d", group="id", time="t")
