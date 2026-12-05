"""vce tests: robust works, iid is an explicit refusal (never a silent robust number)."""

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


@pytest.fixture(scope="module")
def nsw():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return (
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
    )


@needs_nsw
def test_vce_robust_is_the_default_and_still_exact(nsw) -> None:
    y, d, x = nsw
    default = ws.teffects_psmatch(y, d, x, estimand="atet")
    explicit = ws.teffects_psmatch(y, d, x, estimand="atet", vce="robust")
    assert float(explicit.se) ** 2 == pytest.approx(float(default.se) ** 2, rel=1e-14)
    assert float(explicit.se) ** 2 == pytest.approx(518447.22, rel=1e-6)


@needs_nsw
@pytest.mark.parametrize("requested", ["iid", "IID", "cluster"])
def test_unsupported_vce_is_refused(nsw, requested: str) -> None:
    """A caller asking for iid must be told, not handed the robust number."""
    y, d, x = nsw
    with pytest.raises(Exception):
        ws.teffects_psmatch(y, d, x, estimand="atet", vce=requested)


@needs_nsw
def test_the_iid_refusal_is_not_silently_robust(nsw) -> None:
    """Guard against a future change that swallows the error and returns the robust value."""
    y, d, x = nsw
    robust = float(ws.teffects_psmatch(y, d, x, estimand="atet").se) ** 2
    try:
        iid = float(
            ws.teffects_psmatch(y, d, x, estimand="atet", vce="iid").se
        ) ** 2
    except Exception:  # noqa: BLE001
        return  # refused, which is what this package documents
    # If it ever stops raising, it must not merely echo the robust figure.
    assert iid != pytest.approx(robust, rel=1e-9)
