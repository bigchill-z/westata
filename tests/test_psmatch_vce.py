"""vbxe(iid) tests now that it is exact."""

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

# Measured on StataNow 19.5, `vce(iid)` (default), nsw_dw.
EXPECTED = {
    "ate": 536612.694699,
    "atet": 658639.761720,
    "atc": 725043.017273,
}


@pytest.fixture(scope="module")
def nsw():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return (
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
    )


@needs_nsw
@pytest.mark.parametrize("label", sorted(EXPECTED))
def test_vce_iid_matches_stata(nsw, label: str) -> None:
    y, d, x = nsw
    result = ws.teffects_psmatch(y, d, x, estimand=label, vce="iid")
    assert float(result.se) ** 2 == pytest.approx(EXPECTED[label], rel=1e-9)


@needs_nsw
def test_vce_iid_differs_from_robust(nsw) -> None:
    """The two branches must not be aliases -- they differ by 10-30% on this data."""
    y, d, x = nsw
    iid = ws.teffects_psmatch(y, d, x, estimand="atet", vce="iid")
    robust = ws.teffects_psmatch(y, d, x, estimand="atet", vce="robust")
    assert float(iid.se) ** 2 != pytest.approx(float(robust.se) ** 2, rel=1e-6)


@needs_nsw
def test_vce_iid_point_estimate_is_unchanged(nsw) -> None:
    y, d, x = nsw
    for label in ("ate", "atet", "atc"):
        iid = ws.teffects_psmatch(y, d, x, estimand=label, vce="iid")
        robust = ws.teffects_psmatch(y, d, x, estimand=label, vce="robust")
        a = float({"ate": iid.ate, "atet": iid.atet, "atc": iid.atc}[label])
        b = float({"ate": robust.ate, "atet": robust.atet, "atc": robust.atc}[label])
        assert a == pytest.approx(b, rel=1e-12)


@needs_nsw
@pytest.mark.parametrize("requested", ["cluster", "bootstrap"])
def test_other_vce_values_are_still_refused(nsw, requested: str) -> None:
    y, d, x = nsw
    with pytest.raises(Exception):
        ws.teffects_psmatch(y, d, x, estimand="atet", vce=requested)
