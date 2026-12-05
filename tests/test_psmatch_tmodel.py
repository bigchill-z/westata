"""tmodel exposure tests.

logit: exact in both variance branches (covered elsewhere).
probit: POINT estimate exact; variance +0.041%, explicitly NOT claimed.
hetprobit: unsupported, must raise.
"""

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
def test_probit_is_exposed_and_its_point_estimate_is_exact(nsw) -> None:
    y, d, x = nsw
    logit = ws.teffects_psmatch(y, d, x, estimand="atet")
    probit = ws.teffects_psmatch(y, d, x, estimand="atet", tmodel="probit")

    assert float(logit.atet) == pytest.approx(2639.864554546459, rel=1e-12)
    # Stata `teffects psmatch, atet` with `tmodel(probit)` reports 2616.757819.
    assert float(probit.atet) == pytest.approx(2616.7578193, rel=1e-7)
    # The two models must differ -- a silently ignored tmodel would be a defect.
    assert float(probit.atet) != pytest.approx(float(logit.atet), rel=1e-6)


@needs_nsw
@pytest.mark.parametrize(
    ("label", "expected"),
    [
        ("ate", 630635.376582),
        ("atet", 497285.205221),
        ("atc", 969601.405598),
    ],
)
def test_probit_variance_matches_stata(nsw, label: str, expected: float) -> None:
    """Probit needs the OBSERVED Hessian inverse (cov_params) in the RAW design basis.

    Using the Fisher expectation z' diag(phi^2/(p(1-p))) z instead leaves 0.0086% error; the two
    differ by up to 12.97% elementwise on nsw_dw.
    """
    y, d, x = nsw
    result = ws.teffects_psmatch(
        y, d, x, estimand=label, tmodel="probit", psm_adjustment=True
    )
    assert float(result.se) ** 2 == pytest.approx(expected, rel=1e-9)


@needs_nsw
def test_hetprobit_runs_now_that_its_variance_is_implemented(nsw) -> None:
    """It used to raise; the variance is implemented, so it must return a finite SE."""
    y, d, x = nsw
    het = np.column_stack([x[:, 0], x[:, 1]])
    result = ws.teffects_psmatch(
        y, d, x, estimand="atet", tmodel="hetprobit", hetprobit_covariates=het
    )
    assert np.isfinite(float(result.se)) and float(result.se) > 0.0


@needs_nsw
def test_nn_variance_is_exposed(nsw) -> None:
    """Stata's nn() inside vce(robust, nn(#)) changes the variance independently of nneighbor."""
    y, d, x = nsw
    default = ws.teffects_psmatch(y, d, x, estimand="atet", psm_adjustment=True)
    wider = ws.teffects_psmatch(
        y, d, x, estimand="atet", psm_adjustment=True, nn_variance=3
    )
    assert float(wider.se) ** 2 != pytest.approx(float(default.se) ** 2, rel=1e-6)
