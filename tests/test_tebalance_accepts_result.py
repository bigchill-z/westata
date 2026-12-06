"""The balance functions accept the estimate directly.

Before, every call had to rebuild the reuse weights by hand:

    ids = np.asarray(result.matched_ids)
    weights = np.zeros(len(df)); weights[treated] = 1.0
    for i in treated:
        picked = [v - 1 for v in ids[i] if v > 0]
        for j in picked:
            weights[j] += 1.0 / len(picked)
    ws.tebalance_summarize(d, x, match_weights=weights, names=cov)

Now `result.match_weights` carries them and the functions take the result as their first argument.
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
def fitted():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    y = frame["re78"].to_numpy(float)
    d = frame["treat"].to_numpy(float)
    X = frame[COV].to_numpy(float)
    res = ws.teffects_psmatch(
        y, d, X, estimand="atet", nneighbor=4, generate="match"
    )
    return res, d, X


@needs_nsw
def test_match_weights_sums_to_the_treated_count(fitted) -> None:
    """Stata's matched `Control obs` is 185, the weight total, not the 227 distinct donors."""
    res, d, _ = fitted
    weights = np.asarray(res.match_weights)
    assert weights[d == 0.0].sum() == pytest.approx(float((d == 1.0).sum()), rel=1e-12)
    assert int((weights[d == 0.0] > 0).sum()) > 185


@needs_nsw
def test_the_result_form_matches_the_explicit_form(fitted) -> None:
    res, d, X = fitted
    via_result = ws.tebalance_summarize(res, covariates=X, names=COV)
    explicit = ws.tebalance_summarize(d, X, match_weights=res.match_weights, names=COV)
    assert str(via_result) == str(explicit)


@needs_nsw
def test_the_result_form_still_reproduces_stata(fitted) -> None:
    res, _, X = fitted
    text = str(ws.tebalance_summarize(res, covariates=X, names=COV))
    assert "445          370" in text
    assert ".1072771" in text and ".061887" in text
    assert "1.027755" in text and "1.153742" in text


@needs_nsw
def test_the_result_alone_is_enough(fitted) -> None:
    """The estimate remembers its covariate matrix and column names."""
    frame = pd.read_stata(DATA, convert_categoricals=False)
    # from_variables knows the column names; the array API does not, so use it here.
    named = ws.TreatmentEffectsPsmatch.from_variables(
        outcome="re78", treatment="treat", data=frame, covariates=COV,
        estimand="atet", nneighbor=4, generate="match",
    ).fit()
    assert list(named.covariate_names) == COV
    assert np.asarray(named.covariates).shape == (len(frame), len(COV))

    one_argument = ws.tebalance_summarize(named)
    explicit = ws.tebalance_summarize(
        named, covariates=named.covariates, names=COV
    )
    assert str(one_argument) == str(explicit)


@needs_nsw
def test_the_graphics_need_only_the_result(fitted) -> None:
    import matplotlib

    matplotlib.use("Agg")

    frame = pd.read_stata(DATA, convert_categoricals=False)
    res = ws.TreatmentEffectsPsmatch.from_variables(
        outcome="re78", treatment="treat", data=frame, covariates=COV,
        estimand="atet", nneighbor=4, generate="match",
    ).fit()
    for function in (ws.tebalance_box, ws.tebalance_density):
        figure, axes = function(res)
        assert figure is not None and axes is not None
        single = function(res, variable="education", plot=False)
        assert single["label"] == "education"


@needs_nsw
def test_the_graphics_accept_the_result(fitted) -> None:
    import matplotlib

    matplotlib.use("Agg")

    res, _, X = fitted
    for function in (ws.tebalance_box, ws.tebalance_density):
        figure, axes = function(res, covariates=X, names=COV)
        assert figure is not None and axes is not None

        single = function(res, covariates=X, names=COV, variable="education", plot=False)
        assert single["label"] == "education"


@needs_nsw
def test_a_result_fitted_without_generate_yields_zero_weights(fitted) -> None:
    frame = pd.read_stata(DATA, convert_categoricals=False)
    plain = ws.teffects_psmatch(
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
        estimand="atet",
        nneighbor=4,
    )
    assert not np.asarray(plain.match_weights).any()
