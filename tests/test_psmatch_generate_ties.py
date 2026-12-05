"""Lock the `generate` tie behaviour against Stata.

Stata's `gen()` writes, for every observation, the units in ITS OWN point-estimate neighbourhood --
the nn nearest opposite-arm units with boundary ties included, ordered by distance. The number of
generated variables is the largest such set, NOT a reuse count.

Measured on nsw_dw, `atet nn(4) gen(match)`:

    Stata creates 11 variables; all 445 rows x 11 cells match exactly.

    row   1 -> 208 272 395 209
    row   2 -> 231 319 223 355
    row 433 -> 152 156 155 166     (a control; not the 12 treated units that reused it)
    row 444 -> 152 155 156 166

The two controls with 12-way reuse are exactly the case that used to widen the output to 12 columns
and fill them with the wrong units.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\DeskBox\文件夹\计量经济学\python实现\data\nsw_dw.dta"
COV = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]

needs_nsw = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="nsw_dw.dta is not available"
)


@pytest.fixture(scope="module")
def gen4():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    result = ws.teffects_psmatch(
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
        estimand="atet",
        nneighbor=4,
        generate="match",
    )
    return np.asarray(result.matched_ids)


@needs_nsw
def test_width_is_the_largest_own_set_not_a_reuse_count(gen4) -> None:
    """Stata creates 11 variables. Control 433 is reused by 12 treated units; that must not widen it."""
    assert gen4.shape == (445, 11)


@needs_nsw
@pytest.mark.parametrize(
    ("row", "expected"),
    [
        (0, [208, 272, 395, 209]),
        (1, [231, 319, 223, 355]),
        (432, [152, 156, 155, 166]),
        (443, [152, 155, 156, 166]),
    ],
)
def test_tie_rows_reproduce_stata(gen4, row: int, expected: list[int]) -> None:
    got = [int(v) for v in gen4[row] if v > 0]
    assert got == expected


@needs_nsw
def test_every_row_lists_at_most_nn_plus_boundary_ties(gen4) -> None:
    """No row may exceed the largest own set, and every entry must be a real observation number."""
    widths = (gen4 > 0).sum(axis=1)
    assert widths.max() == gen4.shape[1]
    assert widths.min() >= 1
    assert gen4[gen4 > 0].max() <= 445
    # a row must never point at itself
    for row in range(gen4.shape[0]):
        assert (row + 1) not in set(int(v) for v in gen4[row] if v > 0), row
