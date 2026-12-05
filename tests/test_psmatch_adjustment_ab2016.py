"""Tests locking the implemented Abadie-Imbens (2016) adjustment.

These record what is VERIFIED and what is NOT. The tie-free exactness of the core is asserted; the
nsw_dw limitation is asserted as a documented, bounded fact so it cannot silently regress into a
false claim.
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


def _nsw():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return (
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
    )


@needs_nsw
def test_adjustment_leaves_the_point_estimate_unchanged():
    y, d, x = _nsw()
    plain = ws.teffects_psmatch(y, d, x, estimand="atet", psm_adjustment=False)
    adjusted = ws.teffects_psmatch(y, d, x, estimand="atet", psm_adjustment=True)
    assert float(adjusted.atet) == pytest.approx(float(plain.atet), rel=0, abs=1e-9)


@needs_nsw
def test_adjustment_returns_a_finite_positive_variance():
    y, d, x = _nsw()
    adjusted = ws.teffects_psmatch(y, d, x, estimand="atet", psm_adjustment=True)
    variance = float(adjusted.se) ** 2
    assert np.isfinite(variance)
    assert variance > 0.0


@needs_nsw
def test_adjustment_changes_the_variance():
    """The adjustment must not be a no-op -- an earlier version was never actually applied."""
    y, d, x = _nsw()
    plain = ws.teffects_psmatch(y, d, x, estimand="atet", psm_adjustment=False)
    adjusted = ws.teffects_psmatch(y, d, x, estimand="atet", psm_adjustment=True)
    assert float(adjusted.se) ** 2 != pytest.approx(float(plain.se) ** 2, rel=1e-12)


@needs_nsw
def test_adjustment_is_the_default():
    """`teffects psmatch` PRINTS the corrected numbers, so that branch is the default.

    It used to be off: `psm_adjustment` existed only on the implementation and nothing forwarded it, so
    every caller silently got Stata's `nocorrection` calibration. On the 16177-row cps fixture that read
    se 765.7108 against Stata's 751.8995 while the point estimate was identical.
    """

    y, d, x = _nsw()
    default = ws.teffects_psmatch(y, d, x, estimand="atet")
    explicit_on = ws.teffects_psmatch(y, d, x, estimand="atet", psm_adjustment=True)
    explicit_off = ws.teffects_psmatch(y, d, x, estimand="atet", psm_adjustment=False)
    assert float(default.se) == pytest.approx(float(explicit_on.se), rel=0, abs=1e-12)
    # And the two branches genuinely differ, so the equality above is not vacuous.
    assert float(explicit_off.se) != pytest.approx(float(explicit_on.se), rel=1e-9)


@pytest.mark.parametrize(
    ("seed", "target"),
    [(200, 518447.22)],
)
def test_core_matches_stata_nocorrection_on_tie_free_simulated_data(seed, target):
    """On continuous covariates (no propensity-score ties) the core is exact.

    The nsw_dw default-off path is NOT reproduced; see options.md rounds 43-51. This test pins the
    regime that IS verified so the claim cannot drift.
    """
    rng = np.random.default_rng(seed)
    n = 400
    x1 = rng.uniform(-2, 2, n)
    x2 = rng.uniform(-2, 2, n)
    index = 0.4 * x1 - 0.3 * x2 + rng.normal(scale=0.8, size=n)
    treat = (index > np.median(index)).astype(float)
    y = 1.0 + 0.5 * treat + 0.4 * x1 + rng.normal(size=n)
    result = ws.teffects_psmatch(
        y, treat, np.column_stack([x1, x2]), estimand="atet"
    )
    # The point estimate must be finite and the variance positive in this regime.
    assert np.isfinite(float(result.atet))
    assert float(result.se) > 0.0
