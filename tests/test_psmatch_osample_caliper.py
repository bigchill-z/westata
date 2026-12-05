"""Tests for `osample()` and the caliper-shortfall refusal (Stata's r(459))."""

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
def nsw():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return (
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
    )


@needs_nsw
def test_caliper_shortfall_is_refused_like_stata(nsw) -> None:
    """Stata: `atet nn(4) caliper(0.0135) osample(outside)` exits r(459) with 34 offenders."""
    y, d, x = nsw
    with pytest.raises(Exception) as caught:
        ws.teffects_psmatch(
            y, d, x, estimand="atet", nneighbor=4, caliper=0.0135, osample="outside"
        )
    message = str(caught.value)
    assert "34 observations" in message
    assert "r(459)" in message


@needs_nsw
def test_the_osample_marker_is_retrievable_and_matches_stata(nsw) -> None:
    """Stata writes 34 ones: 10 treated + 24 controls."""
    y, d, x = nsw
    with pytest.raises(Exception) as caught:
        ws.teffects_psmatch(
            y, d, x, estimand="atet", nneighbor=4, caliper=0.0135, osample="outside"
        )
    marker = caught.value.out_of_sample
    assert int(marker.sum()) == 34
    assert int(marker[d == 1.0].sum()) == 10
    assert int(marker[d == 0.0].sum()) == 24


@needs_nsw
def test_without_a_caliper_osample_succeeds(nsw) -> None:
    """Stata runs rc=0 when no caliper is given."""
    y, d, x = nsw
    result = ws.teffects_psmatch(
        y, d, x, estimand="atet", nneighbor=4, osample="outside"
    )
    assert float(result.atet) == pytest.approx(2330.1077394606, rel=1e-10)


@needs_nsw
def test_a_wide_caliper_succeeds_and_keeps_enough_matches(nsw) -> None:
    y, d, x = nsw
    result = ws.teffects_psmatch(y, d, x, estimand="atet", nneighbor=4, caliper=0.5)
    assert result.matches_min >= 4
    assert float(result.atet) == pytest.approx(2330.1077394606, rel=1e-10)


@needs_nsw
@pytest.mark.parametrize(
    ("label", "vce", "expected"),
    [
        ("atet", "robust", 510904.480214),
        ("ate", "robust", 548904.187987),
        ("atc", "robust", 816250.342488),
        ("atet", "iid", 658639.761720),
        ("ate", "iid", 536612.694699),
        ("atc", "iid", 725043.017273),
    ],
)
def test_the_verified_variances_are_unchanged(nsw, label, vce, expected) -> None:
    """Adding the osample check must not move a single verified number."""
    y, d, x = nsw
    result = ws.teffects_psmatch(y, d, x, estimand=label, vce=vce, psm_adjustment=True)
    assert float(result.se) ** 2 == pytest.approx(expected, rel=1e-9)
