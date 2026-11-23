"""``xtpcse ..., detail``: report observations whose preceding time period is missing.

``xtpcse.sthlp:228``: "``detail`` specifies that a detailed list of any gaps in the series be reported."

MEASURED on StataNow 19.5 with deliberately gapped panels (6 panels, the even ones missing periods 4, 7 and 8)::

    Number of gaps in sample = 6

    Observations with preceding time gaps
    ----------------------------------
       Record |          g           t
    ----------+-----------------------
            4 |          0           5
            6 |          0           9
           21 |          2           5
           23 |          2           9
           38 |          4           5
           40 |          4           9
    ----------------------------------

``Record`` is the 1-BASED ROW of the estimation sample. A gap is an observation whose time is not ``previous + 1``
WITHIN its own panel -- so the first row of each panel is skipped, not compared against the row above it. That
distinction is the whole implementation: treating a panel boundary as a gap would put six extra rows in the table on
this fixture and read as plausible.

WITHOUT THE OPTION NOTHING IS PRINTED, and with a gap-free panel the block is empty even under ``detail`` -- Stata
prints no zero-count heading. Both are asserted, because a block that always appears would be the "accepted but
always on" failure shape.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, in the order the table prints them.
STATA_GAPS = [
    (4, 0, 5),
    (6, 0, 9),
    (21, 2, 5),
    (23, 2, 9),
    (38, 4, 5),
    (40, 4, 9),
]


def _gapped_frame(seed: int = 4401) -> pd.DataFrame:
    """6 panels; the even ones observe [1,2,3,5,6,9,10] instead of 1..10."""

    rng = np.random.default_rng(seed)
    rows = []
    for group in range(6):
        times = [1, 2, 3, 5, 6, 9, 10] if group % 2 == 0 else list(range(1, 11))
        for period in times:
            rows.append((group, period, rng.normal(), 1.0 + 0.5 * rng.normal()))
    return pd.DataFrame(rows, columns=["g", "t", "x", "y"])


def _balanced_frame(seed: int = 4401, panels: int = 6, periods: int = 10) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    return pd.DataFrame(
        {
            "g": np.repeat(np.arange(panels), periods),
            "t": np.tile(np.arange(1, periods + 1), panels),
            "x": rng.normal(size=panels * periods),
            "y": 1.0 + 0.5 * rng.normal(size=panels * periods),
        }
    )


def _fit(frame, **kwargs):
    return ws.PanelPcse.from_formula(
        "y ~ x", frame, entity="g", time="t"
    ).fit(**kwargs)


def test_detail_is_accepted() -> None:
    """THE FEATURE: `detail=` did not exist on PanelPcse.fit."""

    result = _fit(_gapped_frame(), detail=True)
    assert hasattr(result, "detail_report")


def test_the_gap_count_matches_stata() -> None:
    report = _fit(_gapped_frame(), detail=True).detail_report
    assert "Number of gaps in sample = 6" in report


def test_the_gap_rows_match_stata_exactly() -> None:
    """Every (record, panel, period) triple, in Stata's order."""

    report = _fit(_gapped_frame(), detail=True).detail_report
    lines = report.split("\n")
    start = lines.index("----------+-----------------------") + 1
    rows = []
    for line in lines[start:]:
        if not line.strip() or line.startswith("-"):
            break
        record, rest = line.split("|")
        panel, period = rest.split()
        rows.append((int(record), int(panel), int(period)))
    assert rows == STATA_GAPS


def test_the_heading_and_rules_match_stata() -> None:
    report = _fit(_gapped_frame(), detail=True).detail_report
    lines = report.split("\n")
    assert lines[1] == ""
    assert lines[2] == "Observations with preceding time gaps"
    assert lines[3] == "----------------------------------"
    assert lines[4] == "   Record |          g           t"
    assert lines[-1] == "----------------------------------"


def test_a_panel_boundary_is_not_a_gap() -> None:
    """THE IMPLEMENTATION'S ONLY REAL DECISION. The row after a panel's last observation is the next panel's first,
    and its time restarts -- which must NOT be reported. A balanced panel has no gaps at all, so if panel boundaries
    were treated as gaps this would report five."""

    report = _fit(_balanced_frame(), detail=True).detail_report
    assert report == ""


def test_without_detail_there_is_no_report() -> None:
    result = _fit(_gapped_frame())
    assert not hasattr(result, "detail_report")


def test_the_estimates_are_unchanged_by_the_option() -> None:
    """Presentation only: the coefficients, standard errors and e(N) must be identical."""

    plain = _fit(_gapped_frame())
    detailed = _fit(_gapped_frame(), detail=True)
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(detailed.params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )
    np.testing.assert_allclose(
        np.asarray(plain.cov_params(), dtype=float),
        np.asarray(detailed.cov_params(), dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_records_are_one_based_rows_of_the_estimation_sample() -> None:
    """A zero-based implementation would report 3, 5, 20 ... instead of 4, 6, 21 ... ."""

    report = _fit(_gapped_frame(), detail=True).detail_report
    assert "        4 |" in report
    assert "        3 |" not in report
