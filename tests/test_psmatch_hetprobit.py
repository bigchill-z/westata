"""hetprobit tests.

Model: P(W=1|X,Z) = Phi(X'gamma / exp(Z'delta)), where Z is Stata's `hetprobit(varlist)`.
Point estimates measured on nsw_dw with hetprobit(age education) and vce(robust, nn(2)):
    ate  1017.673199482321479081
    atet 1096.977494439477595733
    atc   961.245143455114089193
All three are reproduced exactly.

The variance is NOT implemented and must raise, so it cannot be mistaken for verified.
"""

from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\myCodeProject\test_westata\data\nsw_dw.dta"
COV = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]
HET = ["age", "education"]

needs_nsw = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="nsw_dw.dta is not available"
)

EXPECTED = {
    "ate": 1017.673199482321479081,
    "atet": 1096.977494439477595733,
    "atc": 961.245143455114089193,
}


@pytest.fixture(scope="module")
def nsw():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return (
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COV].to_numpy(float),
        frame[HET].to_numpy(float),
    )


@needs_nsw
@pytest.mark.parametrize("label", sorted(EXPECTED))
def test_hetprobit_point_estimates_match_stata(nsw, label: str) -> None:
    y, d, x, het = nsw
    result = ws.teffects_psmatch(
        y,
        d,
        x,
        estimand=label,
        tmodel="hetprobit",
        variance=False,
        hetprobit_covariates=het,
    )
    value = {"ate": result.ate, "atet": result.atet, "atc": result.atc}[label]
    assert float(value) == pytest.approx(EXPECTED[label], rel=1e-6)


@needs_nsw
def test_hetprobit_variance_is_refused(nsw) -> None:
    y, d, x, het = nsw
    with pytest.raises(Exception):
        ws.teffects_psmatch(
            y, d, x, estimand="atet", tmodel="hetprobit", hetprobit_covariates=het
        )


@needs_nsw
def test_hetprobit_differs_from_probit(nsw) -> None:
    """The variance equation must actually matter -- otherwise the covariate list is ignored."""
    y, d, x, het = nsw
    plain = ws.teffects_psmatch(
        y, d, x, estimand="atet", tmodel="probit", psm_adjustment=True
    )
    het_fit = ws.teffects_psmatch(
        y,
        d,
        x,
        estimand="atet",
        tmodel="hetprobit",
        variance=False,
        hetprobit_covariates=het,
    )
    assert float(het_fit.atet) != pytest.approx(float(plain.atet), rel=1e-6)
