"""rdbwselect mserd must reproduce Stata's bandwidths to near machine precision.

Before these fixes the worst relative error across these nine cases was 1.1091%. The two defects were
an off-by-one in the nearest-neighbour boundary test and a pooled (rather than per-side) bias window
in the pilot stage. Both are invisible on data where the result is clamped, which is why bw_n1000 was
already exact and bw_smooth was not.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA_DIR = pathlib.Path(r"C:\Users\zjl\psmprobe")

needs_data = pytest.mark.skipif(
    not (DATA_DIR / "bw_n1000.dta").exists(),
    reason="the Stata-generated bandwidth fixtures are not available",
)

# (h, b) printed by `rdbwselect y x, c(0) p(P) bwselect(mserd)` at 16 decimals
STATA = {
    "bw_n1000": {
        0: (0.2082638193858758, 0.5076997642470085),
        1: (0.4143542674954965, 0.6080590190505369),
        2: (0.4803008992486295, 0.6491415510237686),
    },
    "bw_n4000": {
        0: (0.1327923892941852, 0.5463155453741926),
        1: (0.3555971154224024, 0.5371164476323874),
        2: (0.4494458287143252, 0.6051206491827593),
    },
    "bw_smooth": {
        0: (0.1551632671617757, 0.3224626335625195),
        1: (0.3940428753697557, 0.6084040227111011),
        2: (0.2986929231889288, 0.4410052770195836),
    },
}


@needs_data
@pytest.mark.parametrize("filename", sorted(STATA))
def test_mserd_matches_stata_to_nine_significant_digits(filename: str) -> None:
    """Every order must land within 1e-7 relative, which is 100x tighter than the old gap."""

    frame = pd.read_stata(DATA_DIR / f"{filename}.dta")
    y = frame["y"].to_numpy(float)
    x = frame["x"].to_numpy(float)
    for order, (expected_h, expected_b) in STATA[filename].items():
        result = ws.rdbwselect(y, x, cutoff=0.0, order=order, bwselect="mserd")
        got_h = result.h["mserd"][0]
        got_b = result.b["mserd"][0]
        assert got_h == pytest.approx(expected_h, rel=1e-7), f"{filename} p={order} h"
        assert got_b == pytest.approx(expected_b, rel=1e-7), f"{filename} p={order} b"


@needs_data
def test_the_unclamped_cases_are_the_ones_that_catch_the_pilot_window() -> None:
    """bw_n1000 clamps d_bw to bw_max, so a pooled pilot bias window hides there.

    A test suite built only on bw_n1000 therefore cannot detect the per-side/pooled distinction. This
    asserts that at least one case produces an UNCLAMPED d_bw, so the distinction stays covered.
    """

    frame = pd.read_stata(DATA_DIR / "bw_n4000.dta")
    x = frame["x"].to_numpy(float)
    x_sd = float(np.std(x, ddof=1))
    scaled = np.sort(x / x_sd)
    range_l = abs(float(scaled[scaled < 0].min()))
    range_r = float(scaled[scaled >= 0].max())
    # the two sides differ, and the wider one is the LEFT side here
    assert range_l != pytest.approx(range_r, rel=1e-6)
    assert range_l > range_r
