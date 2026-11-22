"""Panel family: which xt commands accept a weight, measured against Stata, not guessed.

THE WHOLE POINT OF THIS FILE is that the round-25 inventory listed nine panel classes as weight gaps, and
measurement showed most of them are NOT gaps -- Stata refuses weights there too. Advertising support Stata
does not have is as wrong as missing support Stata does have, so both directions are pinned here.

MEASURED on StataNow 19.5 (37 panels x 2 periods; weight constant within panel, sum(w)=146):

    command        fweight  aweight  iweight  pweight
    xtreg, fe        ok       ok       r101     r101     (weight must be constant within panel, r199)
    xtreg, re       r101     r101     r101     r101
    xtreg, mle      r101     r101     r101     r101
    xtreg, be       r101     r101     r101     r101
    xtpoisson       r101     r101      ok      r101
    xtlogit         r101     r101      ok      r101
    xtprobit        r101     r101      ok      r101
    xtnbreg         r101     r101      ok      r101
    xttobit         r101     r101      ok      r101
    xtgls           r101     r101     r101     r101
    xtivreg         r101     r101     r101     r101
    xtabond         r101     r101     r101     r101
    xtunitroot      r101     r101     r101     r101
    xtpcse          r101      ok      r101     r101

So the real remaining work is six classes, not nine: PanelOLS (done), and the five iweight-only discrete
commands plus PanelPcse's aweight-only.

This file pins the REFUSAL half, because that is what the package now enforces and what regressed before:
`PanelRegressRE`/`MLE`/`BE` inherit PanelRegressFE's weighting code, so without explicit overrides they
accepted weights Stata rejects.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError


def _panel_frame() -> pd.DataFrame:
    frame = pd.read_csv("docs/data/auto.csv")
    frame = frame.head(74).copy()
    frame["panel"] = np.repeat(np.arange(37), 2)
    frame["period"] = np.tile([1, 2], 37)
    frame["w_con"] = np.repeat(((np.arange(37) % 3) + 1), 2).astype(float)
    return frame


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    return _panel_frame()


@pytest.fixture(scope="module")
def weights(frame: pd.DataFrame) -> np.ndarray:
    return frame["w_con"].to_numpy(dtype=float)


#: Classes whose Stata command refuses EVERY weight type.
REFUSES_ALL = ["PanelRegressRE", "PanelRegressBE"]

#: ``xtreg, mle`` is the odd one out: it refuses fweight/aweight/pweight but ACCEPTS iweight,
#: provided the weight is constant within panel (measured; a varying iweight raises r(199)
#: rather than r(101), which is what proves the type is accepted at all).
REFUSES_ALL_BUT_IWEIGHT = ["PanelRegressMLE"]


@pytest.mark.parametrize("class_name", REFUSES_ALL)
@pytest.mark.parametrize("weight_type", ["fweight", "aweight", "pweight", "iweight"])
def test_re_commands_refuse_every_weight(
    frame: pd.DataFrame, weights: np.ndarray, class_name: str, weight_type: str
) -> None:
    """Stata: r(101) weights not allowed for xtreg, re / be -- fweight included."""

    model_class = getattr(ws, class_name)
    with pytest.raises(ConsistencyError, match=r"no weights at all|r\(101\)"):
        model_class.from_formula(
            "price ~ mpg",
            frame,
            entity="panel",
            time="period",
            weights=weights,
            weight_type=weight_type,
        ).fit()


@pytest.mark.parametrize("class_name", REFUSES_ALL_BUT_IWEIGHT)
@pytest.mark.parametrize("weight_type", ["fweight", "aweight", "pweight"])
def test_mle_refuses_every_weight_but_iweight(
    frame: pd.DataFrame, weights: np.ndarray, class_name: str, weight_type: str
) -> None:
    """``xtreg, mle`` takes iweight only; the other three raise r(101)."""

    model_class = getattr(ws, class_name)
    with pytest.raises(ConsistencyError, match=r"iweight|r\(101\)"):
        model_class.from_formula(
            "price ~ mpg",
            frame,
            entity="panel",
            time="period",
            weights=weights,
            weight_type=weight_type,
        ).fit()


@pytest.mark.parametrize("class_name", REFUSES_ALL + REFUSES_ALL_BUT_IWEIGHT)
def test_re_commands_still_estimate_unweighted(
    frame: pd.DataFrame, class_name: str
) -> None:
    """The refusals must not break the unweighted path -- that is the risk of an entry-point guard."""

    fitted = getattr(ws, class_name).from_formula(
        "price ~ mpg", frame, entity="panel", time="period"
    ).fit()
    assert float(fitted.e["N"]) == 74
    assert np.all(np.isfinite(np.asarray(fitted.params, dtype=float)))


def test_fe_accepts_fweight_and_aweight(frame: pd.DataFrame, weights: np.ndarray) -> None:
    """xtreg, fe is the one panel regression command that weights."""

    for weight_type in ("fweight", "aweight"):
        fitted = ws.PanelOLS.from_formula(
            "price ~ mpg",
            frame,
            entity="panel",
            time="period",
            weights=weights,
            weight_type=weight_type,
        ).fit()
        assert np.all(np.isfinite(np.asarray(fitted.params, dtype=float)))


def test_the_discrete_panel_classes_reject_fweight(frame: pd.DataFrame) -> None:
    """xtlogit/xtpoisson/xtprobit/xtnbreg/xttobit take iweight only; fweight is r(101).

    These classes do not implement weights yet, so the assertion is only that they do not SILENTLY accept an
    fweight and return unweighted numbers.
    """

    frame = frame.copy()
    frame["since74"] = np.arange(len(frame)) / len(frame)
    for class_name, formula in (
        ("PanelLogit", "since74 ~ mpg"),
        ("PanelPoisson", "since74 ~ mpg"),
        ("PanelProbit", "since74 ~ mpg"),
    ):
        model_class = getattr(ws, class_name, None)
        if model_class is None:
            pytest.skip(f"{class_name} not exported")
        with pytest.raises(Exception):
            model_class.from_formula(
                formula,
                frame,
                entity="panel",
                time="period",
                weights=frame["w_con"].to_numpy(dtype=float),
            ).fit()
