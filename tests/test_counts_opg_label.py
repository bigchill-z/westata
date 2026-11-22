"""``vce(opg)`` for the count family: right variance, WRONG LABEL.

``zip`` accepted ``cov_type="opg"`` and returned the correct standard errors, but posted
``e(vce) = "robust"``. The cause was a single line in ``_CountBase._stata_scalars``::

    robust = canonical != "nonrobust"

which folds EVERY explicit VCE into the robust branch. Because ``_vce_from_derivatives`` had already
learned ``opg`` (the discrete-family fix), the matrix was right and only the label was wrong -- the
mirror image of the usual defect, and just as misleading: a caller reading ``e(vce)`` would conclude
they had asked for a sandwich.

MEASURED on StataNow 19.5, ``zip yz x, inflate(x)`` on 400 rows (package order, which is
``(Intercept, x, Intercept_inflate, x_inflate)``)::

    oim     0.08337244  0.06941639  0.20078811  0.18733797
    robust  0.07978406  0.07739935  0.19556654  0.17284532
    opg     0.08789724  0.06456337  0.20729834  0.2045694

``e(vce)`` is ``"opg"`` and ``e(vcetype)`` is ``"Robust"`` for the third. Stata's naming is about the
banner, not the algebra: opg is not a sandwich, yet it prints under the robust banner.

``e(chi2type)`` STAYS ``"LR"`` for opg. My first guess was that any explicit VCE switches the header
to Wald; measuring ``zip yz x, inflate(x) vce(opg)`` showed ``chi2type="LR"`` with the SAME chi2 as
the default fit (57.039007771974525), so the guess was wrong and the code follows Stata.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `zip yz x, inflate(x)`, package parameter order.
STATA = {
    "oim": [0.08337244, 0.06941639, 0.20078811, 0.18733797],
    "robust": [0.07978406, 0.07739935, 0.19556654, 0.17284532],
    "opg": [0.08789724, 0.06456337, 0.20729834, 0.2045694],
}


def _frame(seed: int = 6601) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x = rng.normal(size=n)
    structural_zero = rng.uniform(size=n) < 0.3
    counts = rng.poisson(np.exp(0.3 + 0.5 * x)).astype(float)
    return pd.DataFrame({"yz": np.where(structural_zero, 0.0, counts), "x": x})


def _fit(cov_type: str):
    return ws.ZeroInflatedPoisson.from_formula("yz ~ x", _frame(), inflate="x").fit(
        cov_type=cov_type
    )


@pytest.mark.parametrize("cov_type", ["oim", "robust", "opg"])
def test_zip_matches_stata(cov_type: str) -> None:
    # Stata's token for the model-based matrix is "oim"; the package spells the REQUEST "nonrobust".
    request = "nonrobust" if cov_type == "oim" else cov_type
    result = _fit(request)
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    np.testing.assert_allclose(errors, STATA[cov_type], rtol=1e-5)


def test_opg_is_labelled_opg_not_robust() -> None:
    """The whole defect: the matrix was right and the label said "robust"."""

    result = _fit("opg")
    assert result.e["vce"] == "opg"


def test_opg_still_reports_the_robust_banner() -> None:
    """MEASURED: Stata prints e(vcetype)="Robust" for opg too -- it names the banner, not the algebra."""

    assert _fit("opg").e["vcetype"] == "Robust"


def test_opg_keeps_the_likelihood_ratio_model_test() -> None:
    """MEASURED: `zip ..., vce(opg)` reports chi2type="LR" with the SAME chi2 as the default fit.

    My first guess was that any explicit VCE switches to Wald; measuring disproved it.
    """

    opg = _fit("opg")
    base = _fit("nonrobust")
    assert opg.e["chi2type"] == "LR"
    assert float(opg.e["chi2"]) == pytest.approx(float(base.e["chi2"]), rel=1e-10)


def test_robust_still_switches_to_the_wald_test() -> None:
    """The contrast: `vce(robust)` DOES switch the header."""

    assert _fit("robust").e["chi2type"] == "Wald"


def test_the_three_vces_are_three_different_matrices() -> None:
    oim = np.sqrt(np.diag(np.asarray(_fit("nonrobust").cov_params(), dtype=float)))
    robust = np.sqrt(np.diag(np.asarray(_fit("robust").cov_params(), dtype=float)))
    opg = np.sqrt(np.diag(np.asarray(_fit("opg").cov_params(), dtype=float)))
    assert oim[0] != pytest.approx(robust[0], rel=1e-6)
    assert oim[0] != pytest.approx(opg[0], rel=1e-6)
    assert robust[0] != pytest.approx(opg[0], rel=1e-6)


def test_the_point_estimates_do_not_move() -> None:
    base = np.asarray(_fit("nonrobust").params, dtype=float)
    for cov_type in ("robust", "opg"):
        moved = np.asarray(_fit(cov_type).params, dtype=float)
        np.testing.assert_allclose(moved, base, rtol=1e-9)


@pytest.mark.parametrize(
    "cls,dep",
    [
        (ws.TruncatedPoisson, "yp"),
        (ws.TruncatedNegativeBinomial, "yp"),
    ],
)
def test_the_truncated_counters_also_label_opg(cls, dep) -> None:
    """They share `_CountBase._stata_scalars`, so the same fix must reach them."""

    rng = np.random.default_rng(6601)
    n = 400
    x = rng.normal(size=n)
    counts = rng.poisson(np.exp(0.3 + 0.5 * x))
    positive = counts > 0
    frame = pd.DataFrame({dep: counts[positive].astype(float), "x": x[positive]})
    result = cls.from_formula(f"{dep} ~ x", frame).fit(cov_type="opg")
    assert result.e["vce"] == "opg"
    assert np.all(np.isfinite(np.diag(np.asarray(result.cov_params(), dtype=float))))
