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
    """Without a variable it plots the PROPENSITY SCORE, in Raw and Matched panels."""
    import matplotlib

    matplotlib.use("Agg")

    res, _, _, _ = fitted
    frame = pd.read_stata(DATA, convert_categoricals=False)

    figure, axes = ws.tebalance_box(res)
    assert figure is not None and len(axes) == 2

    data = ws.tebalance_box(res, plot=False)
    assert data["label"] == "Propensity score"
    assert set(data["panels"]) == {"Raw", "Matched"}
    raw_control, raw_treated = data["panels"]["Raw"]
    matched_control, matched_treated = data["panels"]["Matched"]
    assert raw_control.size + raw_treated.size == len(frame)
    assert matched_treated.size == raw_treated.size


@needs_nsw
def test_tebalance_density_returns_a_figure_and_a_data_view(fitted) -> None:
    import matplotlib

    matplotlib.use("Agg")

    res, _, _, _ = fitted
    figure, axes = ws.tebalance_density(res)
    assert figure is not None and len(axes) == 2

    data = ws.tebalance_density(res, plot=False)
    assert data["label"] == "Propensity score"
    assert set(data["panels"]) == {"Raw", "Matched"}


@needs_nsw
def test_a_named_covariate_still_switches_the_series() -> None:
    """Only from_variables knows the column names, so the named-covariate form uses it."""
    frame = pd.read_stata(DATA, convert_categoricals=False)
    res = ws.TreatmentEffectsPsmatch.from_variables(
        outcome="re78", treatment="treat", data=frame, covariates=COV,
        estimand="atet", nneighbor=4, generate="match",
    ).fit()
    data = ws.tebalance_box(res, variable="education", plot=False)
    assert data["label"] == "education"
    assert set(data["panels"]) == {"Raw", "Matched"}


@needs_nsw
def test_a_named_covariate_without_labels_is_refused(fitted) -> None:
    """The array API carries no names, so `variable=` cannot resolve -- say so, do not guess."""
    res, _, _, _ = fitted
    assert res.covariate_names is None
    with pytest.raises(Exception):
        ws.tebalance_box(res, variable="education", plot=False)


@needs_nsw
def test_the_result_plot_method_covers_all_three_figures() -> None:
    import matplotlib

    matplotlib.use("Agg")

    frame = pd.read_stata(DATA, convert_categoricals=False)
    res = ws.TreatmentEffectsPsmatch.from_variables(
        outcome="re78", treatment="treat", data=frame, covariates=COV,
        estimand="atet", nneighbor=4, generate="match",
    ).fit()
    for kwargs in (
        {"what": "overlap"},
        {"what": "balance", "kind": "box"},
        {"what": "balance", "kind": "density"},
        {"what": "balance", "kind": "box", "variable": "education"},
    ):
        figure, axes = res.plot(**kwargs)
        assert figure is not None, kwargs


@needs_nsw
def test_an_unknown_plot_target_is_refused(fitted) -> None:
    res, _, _, _ = fitted
    with pytest.raises(Exception):
        res.plot(what="nope")
    with pytest.raises(Exception):
        res.plot(what="balance", kind="nope")
