"""Write tests locking the three-estimand exactness."""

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

# Measured on StataNow 19.5 with `vce(robust, nn(2))`.
EXPECTED = {
    "atet": {"coef": 2639.864554546459, "nocorrection": 518447.22, "default": 510904.48},
    "ate": {"coef": 1993.288014520651, "nocorrection": 558880.8977, "default": 548904.1880},
    "atc": {"coef": 1533.2239379, "nocorrection": 819680.7097, "default": 816250.3425},
}


@needs_nsw
@pytest.mark.parametrize("label", sorted(EXPECTED))
def test_point_estimate_matches_stata(label: str) -> None:
    frame = pd.read_stata(DATA, convert_categoricals=False)
    result = ws.teffects_psmatch(
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
        estimand=label,
    )
    value = {"atet": result.atet, "ate": result.ate, "atc": result.atc}[label]
    assert float(value) == pytest.approx(EXPECTED[label]["coef"], rel=1e-10)


@needs_nsw
@pytest.mark.parametrize("label", sorted(EXPECTED))
def test_both_variance_branches_match_stata(label: str) -> None:
    frame = pd.read_stata(DATA, convert_categoricals=False)
    y = frame["re78"].to_numpy(float)
    d = frame["treat"].to_numpy(float)
    x = frame[COV].to_numpy(float)

    plain = ws.teffects_psmatch(y, d, x, estimand=label, psm_adjustment=False)
    adjusted = ws.teffects_psmatch(y, d, x, estimand=label, psm_adjustment=True)

    # Stata's `nocorrection` branch.
    assert float(plain.se) ** 2 == pytest.approx(EXPECTED[label]["nocorrection"], rel=1e-6)
    # Stata's default `AI robust` branch.
    assert float(adjusted.se) ** 2 == pytest.approx(EXPECTED[label]["default"], rel=1e-6)
    assert plain.variance_matches_stata is True


@needs_nsw
def test_the_control_arm_estimand_is_not_a_copy_of_the_others() -> None:
    """ATC must be its own computation, not an alias -- it differs from ATE and ATET."""
    frame = pd.read_stata(DATA, convert_categoricals=False)
    y = frame["re78"].to_numpy(float)
    d = frame["treat"].to_numpy(float)
    x = frame[COV].to_numpy(float)

    atet = ws.teffects_psmatch(y, d, x, estimand="atet")
    ate = ws.teffects_psmatch(y, d, x, estimand="ate")
    atc = ws.teffects_psmatch(y, d, x, estimand="atc")

    assert float(atc.atc) != pytest.approx(float(ate.ate), rel=1e-6)
    assert float(atc.atc) != pytest.approx(float(atet.atet), rel=1e-6)
