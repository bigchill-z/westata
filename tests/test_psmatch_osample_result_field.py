"""The caliper sentence appears in print(res), not as a warning or an exception."""

from __future__ import annotations

import pathlib
import warnings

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
def frame():
    return pd.read_stata(DATA, convert_categoricals=False)


@needs_nsw
def test_print_shows_the_stata_sentence(frame) -> None:
    result = ws.TreatmentEffectsPsmatch.from_variables(
        outcome="re78",
        treatment="treat",
        data=frame,
        covariates=COV,
        estimand="atet",
        nneighbor=4,
        caliper=0.0135,
    ).fit()

    text = str(result)
    # The sentence is the WHOLE report: the table is withheld because the sample is one Stata
    # refuses to report.
    assert text.strip() == (
        "34 observations have fewer than 4 propensity-score matches within caliper 0.0135; "
        "they are flagged in result.osample  r(459)"
    )
    assert "Coefficient" not in text
    assert "ATET" not in text


@needs_nsw
def test_printing_does_not_raise_and_the_estimate_is_present(frame) -> None:
    result = ws.TreatmentEffectsPsmatch.from_variables(
        outcome="re78",
        treatment="treat",
        data=frame,
        covariates=COV,
        estimand="atet",
        nneighbor=4,
        caliper=0.0135,
    ).fit()
    # The fields stay available even though the table is not printed.
    assert float(result.atet) == pytest.approx(2412.88412, rel=1e-6)
    assert "2412.884" not in str(result)


@needs_nsw
def test_the_marker_is_on_the_result(frame) -> None:
    result = ws.TreatmentEffectsPsmatch.from_variables(
        outcome="re78",
        treatment="treat",
        data=frame,
        covariates=COV,
        estimand="atet",
        nneighbor=4,
        caliper=0.0135,
    ).fit()
    marker = np.asarray(result.osample)
    assert marker.dtype == bool
    assert int(marker.sum()) == 34
    assert int(marker[frame["treat"].to_numpy(float) == 1.0].sum()) == 10
    assert int(marker[frame["treat"].to_numpy(float) == 0.0].sum()) == 24


@needs_nsw
def test_the_function_path_prints_it_too(frame) -> None:
    y = frame["re78"].to_numpy(float)
    d = frame["treat"].to_numpy(float)
    x = frame[COV].to_numpy(float)
    result = ws.teffects_psmatch(
        y, d, x, estimand="atet", nneighbor=4, caliper=0.0135
    )
    assert str(result).startswith("34 observations")


@needs_nsw
def test_a_sufficient_caliper_prints_no_notice(frame) -> None:
    y = frame["re78"].to_numpy(float)
    d = frame["treat"].to_numpy(float)
    x = frame[COV].to_numpy(float)
    result = ws.teffects_psmatch(y, d, x, estimand="atet", nneighbor=4, caliper=0.5)
    assert "fewer than" not in str(result)
    assert not np.asarray(result.osample).any()


@needs_nsw
def test_no_warning_is_emitted(frame) -> None:
    """The sentence belongs to the report, not the warning channel."""
    y = frame["re78"].to_numpy(float)
    d = frame["treat"].to_numpy(float)
    x = frame[COV].to_numpy(float)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ws.teffects_psmatch(y, d, x, estimand="atet", nneighbor=4, caliper=0.0135)
    assert not [w for w in caught if "fewer than" in str(w.message)]


@needs_nsw
def test_the_marker_supports_the_if_workflow(frame) -> None:
    y = frame["re78"].to_numpy(float)
    d = frame["treat"].to_numpy(float)
    x = frame[COV].to_numpy(float)
    first = ws.teffects_psmatch(y, d, x, estimand="atet", nneighbor=4, caliper=0.0135)
    keep = ~np.asarray(first.osample)
    assert int(keep.sum()) == 411

    second = ws.teffects_psmatch(y[keep], d[keep], x[keep], estimand="atet", nneighbor=4)
    assert float(second.atet) == pytest.approx(1697.0699928748, rel=1e-10)
    assert float(second.se) == pytest.approx(767.9970785940, rel=1e-10)
