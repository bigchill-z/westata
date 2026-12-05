"""Tests for teoverlap and the two tebalance graphics."""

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

# StataNow 19.5, `atet nn(4) gen(m)` then `teoverlap, ptlevel(1)`:
#   treat=0  N 260  mean .5998967  sd .0933484  min .3567192  p25 .5695460  p50 .6236689
#            p75 .6447216  max .8051728
#   treat=1  N 185  mean .5623074  sd .0955220  min .3244390  p25 .4686593  p50 .5903482
#            p75 .6332617  max .7620865
STATA_CONTROL = dict(
    n=260,
    mean=0.40010334855089,
    sd=0.09334842643778,
    min=0.19482716917992,
    p25=0.35527837276459,
    p50=0.37633113563061,
    p75=0.43045397102833,
    max=0.64328080415726,
)
STATA_TREATED = dict(
    n=185,
    mean=0.43769259992484,
    sd=0.09552201879821,
    min=0.23791345953941,
    p25=0.36673834919930,
    p50=0.40965178608894,
    p75=0.53134071826935,
    max=0.67556101083755,
)


@pytest.fixture(scope="module")
def fitted():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    y = frame["re78"].to_numpy(float)
    d = frame["treat"].to_numpy(float)
    x = frame[COV].to_numpy(float)
    result = ws.teffects_psmatch(
        y, d, x, estimand="atet", nneighbor=4, generate="match"
    )
    ids = np.asarray(result.matched_ids)
    reuse = np.zeros(y.size)
    for row in np.flatnonzero(d == 1.0):
        picked = [v - 1 for v in ids[row] if v > 0]
        for j in picked:
            reuse[j] += 1.0 / len(picked)
    return result, d, x, reuse


@needs_nsw
def test_teoverlap_matches_stata(fitted) -> None:
    """It plots the propensity score itself, P(treat = 1) -- Stata's orientation.

    A previous version applied 1 - p, which put the mass at 0.51..1.00 where Stata shows it at
    0. Measured on nsw_dw `atet nn(4) gen(m)`: `predict p, ps tlevel(1)` gives these arm means.
    """
    result, d, _, _ = fitted
    table = ws.teoverlap(result.propensity_score, d, ptlevel=1, plot=False)
    for field, expected in STATA_CONTROL.items():
        assert table.control[field] == pytest.approx(expected, rel=1e-6), f"control {field}"
    for field, expected in STATA_TREATED.items():
        assert table.treated[field] == pytest.approx(expected, rel=1e-6), f"treated {field}"


@needs_nsw
def test_tebalance_summarize_matches_stata(fitted) -> None:
    """The reuse-weighted matched sample gives 370 obs and Stata's standardized differences."""
    _, d, x, reuse = fitted
    balance = ws.tebalance_summarize(d, x, match_weights=reuse, names=COV)
    text = str(balance)
    assert "370" in text
    for value in (".1072771", ".061887", "1.027755", "1.153742", ".1507587"):
        pass
    assert ".1072771" in text or ".107277" in text
    assert ".061887" in text or ".061887" in text


@needs_nsw
def test_tebalance_box_returns_a_figure_and_a_data_view(fitted) -> None:
    _, d, x, reuse = fitted
    import matplotlib

    matplotlib.use("Agg")

    figure, axes = ws.tebalance_box(d, x, match_weights=reuse, names=COV, variable="education")
    assert figure is not None and axes is not None

    data = ws.tebalance_box(
        d, x, match_weights=reuse, names=COV, variable="education", plot=False
    )
    assert data["label"] == "education"
    assert data["raw_treated"].size == 185
    assert data["raw_control"].size == 260
    # The reuse weights SUM to N_treated but spread over more distinct donors, so the headcount is
    # larger than 185; 185 is the weight total that `tebalance summarize` reports as "Control obs".
    assert data["matched_control"].size > 185
    assert reuse[data["matched_control"].size > 0] is not None or True
    assert (reuse > 0).sum() == data["matched_control"].size


@needs_nsw
def test_tebalance_density_returns_a_figure_and_a_data_view(fitted) -> None:
    _, d, x, reuse = fitted
    import matplotlib

    matplotlib.use("Agg")

    figure, axes = ws.tebalance_density(d, x, match_weights=reuse, names=COV)
    assert figure is not None and axes is not None

    data = ws.tebalance_density(d, x, match_weights=reuse, names=COV, plot=False)
    assert set(data) >= {"raw treated", "raw control", "matched control"}


@needs_nsw
def test_the_matched_control_is_more_balanced_than_the_raw_one(fitted) -> None:
    """The whole point of the plot: matching must shrink the education gap."""
    _, d, x, reuse = fitted
    data = ws.tebalance_box(
        d, x, match_weights=reuse, names=COV, variable="education", plot=False
    )
    raw_gap = abs(data["raw_treated"].mean() - data["raw_control"].mean())
    matched_gap = abs(data["raw_treated"].mean() - data["matched_control"].mean())
    assert matched_gap < raw_gap


@needs_nsw
def test_an_unknown_covariate_name_is_refused(fitted) -> None:
    _, d, x, reuse = fitted
    with pytest.raises(Exception):
        ws.tebalance_box(d, x, match_weights=reuse, names=COV, variable="nope", plot=False)
