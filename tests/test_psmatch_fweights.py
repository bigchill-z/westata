"""fweights tests: Stata's frequency weights are physical replication.

Measured on nsw_dw with weights in {1, 2} (149 rows doubled, sum 594), `[fw=w]`:
    ate   coefficient 1802.449126566864606502   se 569.037388115465205374
    atet  coefficient 2206.689235937009470945   se 664.031525102515843173
    atc   coefficient 1514.704725948923623946   se 653.841479789222830732
and running the estimator on the physically expanded sample reproduces all six numbers exactly.
Stata refuses pweights with r(101).
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\myCodeProject\test_westata\data\nsw_dw.dta"
COV = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]

needs_nsw = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="nsw_dw.dta is not available"
)

EXPECTED = {
    "ate": (1802.449126566864606502, 569.037388115465205374),
    "atet": (2206.689235937009470945, 664.031525102515843173),
    "atc": (1514.704725948923623946, 653.841479789222830732),
}


@pytest.fixture(scope="module")
def weighted():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    weights = np.where(np.arange(len(frame)) % 3 == 0, 2.0, 1.0)
    return (
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
        weights,
    )


@needs_nsw
@pytest.mark.parametrize("label", sorted(EXPECTED))
def test_fweights_reproduce_stata(weighted, label: str) -> None:
    y, d, x, w = weighted
    result = ws.teffects_psmatch(
        y, d, x, estimand=label, psm_adjustment=True, fweights=w
    )
    coefficient = float(
        {"ate": result.ate, "atet": result.atet, "atc": result.atc}[label]
    )
    want_coefficient, want_se = EXPECTED[label]
    # 1e-8 rather than 1e-12: the expanded sample sums 594 terms instead of 445, so the last
    # digits differ by ~3e-10 purely from accumulation order.
    assert coefficient == pytest.approx(want_coefficient, rel=1e-8)
    assert float(result.se) == pytest.approx(want_se, rel=1e-8)


@needs_nsw
def test_fweights_expand_the_reported_sample_size(weighted) -> None:
    y, d, x, w = weighted
    result = ws.teffects_psmatch(y, d, x, estimand="atet", fweights=w)
    assert result.nobs == int(w.sum()) == 594


@needs_nsw
def test_unit_fweights_change_nothing(weighted) -> None:
    y, d, x, _ = weighted
    plain = ws.teffects_psmatch(y, d, x, estimand="atet", psm_adjustment=True)
    unit = ws.teffects_psmatch(
        y, d, x, estimand="atet", psm_adjustment=True, fweights=np.ones(y.size)
    )
    assert float(unit.se) == pytest.approx(float(plain.se), rel=1e-14)


@needs_nsw
@pytest.mark.parametrize(
    ("maker", "why"),
    [
        (lambda n: np.full(n, 1.5), "non-integer"),
        (lambda n: np.where(np.arange(n) == 0, 0.0, 1.0), "zero"),
        (lambda n: np.ones(n - 1), "wrong length"),
        (lambda n: np.full(n, np.nan), "non-finite"),
    ],
)
def test_invalid_fweights_are_refused(weighted, maker, why: str) -> None:
    y, d, x, _ = weighted
    with pytest.raises(Exception):
        ws.treatment_effects_psmatch(y, d, x, estimand="atet", fweights=maker(y.size))
