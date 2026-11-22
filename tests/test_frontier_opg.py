"""``frontier vce(opg)``: the third family where OPG is the INVERSE of the outer product.

``frontier`` accepted ``vce(oim)``/``vce(robust)``/``vce(cluster)`` and refused ``opg`` with a message
that named it as unimplemented. Stata DOES offer it -- measured on StataNow 19.5, ``frontier y x`` on
300 rows (Stata prints ``(x, _cons, /lnsig2v, /lnsig2u)``)::

    oim     0.0217987   0.06796999  0.23884568  0.47540223
    robust  0.02104925  0.06367655  0.22451275  0.4504446
    opg     0.02277277  0.07282865  0.25501287  0.50411259

and ``hc2``/``gnr`` are rejected with r(198) "vcetype ... not allowed", so those refusals stay.

``inv(S'S)`` reproduces the opg column; a sandwich of the SAME scores would reproduce robust instead.
This is the third family to settle on that rule (after ``discrete`` and ``limited``), which makes it a
property of the estimator rather than a per-command accident.

The same edit also fixed an omission nobody had reported: ``frontier`` published NEITHER ``e(vce)``
NOR ``e(vcetype)``, so a caller could not tell which variance estimator had been used.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, order (x, _cons, /lnsig2v, /lnsig2u).
STATA = {
    "oim": [0.0217987, 0.06796999, 0.23884568, 0.47540223],
    "robust": [0.02104925, 0.06367655, 0.22451275, 0.4504446],
    "opg": [0.02277277, 0.07282865, 0.25501287, 0.50411259],
}

#: The package orders (Intercept, x, /lnsig2v, /lnsig2u) and Stata prints
#: (x, _cons, /lnsig2v, /lnsig2u), so the two regressor entries are SWAPPED relative to the printed
#: order. Mapping by position put 0.0728 against Stata's 0.0228 on the first assertion.
_STATA_TO_PACKAGE = ("x", "Intercept", "/lnsig2v", "/lnsig2u")


def _frame(seed: int = 5501) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 300
    x = rng.normal(size=n)
    inefficiency = np.abs(rng.normal(scale=0.4, size=n))
    noise = rng.normal(scale=0.3, size=n)
    y = 1.0 + 0.6 * x - inefficiency + noise
    return pd.DataFrame({"y": y, "x": x})


def _errors(cov_type: str) -> dict[str, float]:
    model = ws.Frontier.from_formula("y ~ x", _frame())
    request = "nonrobust" if cov_type == "oim" else cov_type
    result = model.fit(cov_type=request)
    values = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    return {str(n): float(v) for n, v in zip(result.param_names, values)}


@pytest.mark.parametrize("cov_type", ["oim", "robust", "opg"])
def test_frontier_matches_stata(cov_type: str) -> None:
    """All three to 1e-5: the residual is the optimizer's tolerance, not the VCE formula."""

    values = _errors(cov_type)
    for name, target in zip(_STATA_TO_PACKAGE, STATA[cov_type]):
        assert values[name] == pytest.approx(target, rel=1e-5), (cov_type, name)


def test_opg_is_not_a_sandwich_of_the_scores() -> None:
    """The heart of it: if this were `B (S'S) B` the answer would equal robust, not Stata's opg."""

    opg = _errors("opg")
    robust = _errors("robust")
    assert opg["x"] == pytest.approx(0.02277277, rel=1e-5)
    assert abs(opg["x"] - robust["x"]) > 1e-3


def test_the_three_vces_are_three_different_matrices() -> None:
    oim, robust, opg = _errors("oim"), _errors("robust"), _errors("opg")
    assert oim["x"] != pytest.approx(robust["x"], rel=1e-6)
    assert oim["x"] != pytest.approx(opg["x"], rel=1e-6)
    assert robust["x"] != pytest.approx(opg["x"], rel=1e-6)


@pytest.mark.parametrize(
    "cov_type,expected_vce,expected_vcetype",
    [("nonrobust", "oim", ""), ("robust", "robust", "Robust"), ("opg", "opg", "Robust")],
)
def test_e_vce_and_e_vcetype_are_published(
    cov_type: str, expected_vce: str, expected_vcetype: str
) -> None:
    """Neither macro was published before; Stata posts both on this command."""

    result = ws.Frontier.from_formula("y ~ x", _frame()).fit(cov_type=cov_type)
    assert result.e["vce"] == expected_vce
    assert result.e["vcetype"] == expected_vcetype


def test_the_point_estimates_do_not_move() -> None:
    model = ws.Frontier.from_formula("y ~ x", _frame())
    base = np.asarray(model.fit().params, dtype=float)
    for cov_type in ("robust", "opg"):
        moved = np.asarray(model.fit(cov_type=cov_type).params, dtype=float)
        np.testing.assert_allclose(moved, base, rtol=1e-9)


@pytest.mark.parametrize("cov_type", ["hc2", "gnr", "hc3"])
def test_the_vces_stata_rejects_are_still_rejected(cov_type: str) -> None:
    """MEASURED: `frontier y x, vce(hc2)` raises r(198) 'vcetype hc2 not allowed'."""

    with pytest.raises((ValueError, Exception), match="cov_type|vce"):
        ws.Frontier.from_formula("y ~ x", _frame()).fit(cov_type=cov_type)


def test_cluster_still_works_alongside_opg() -> None:
    frame = _frame()
    frame["g"] = (np.arange(len(frame)) % 8).astype(float)
    result = ws.Frontier.from_formula("y ~ x", frame).fit(
        cov_type="cluster", cov_kwds={"groups": frame["g"].to_numpy()}
    )
    assert np.all(np.isfinite(np.diag(np.asarray(result.cov_params(), dtype=float))))
    assert result.e["vce"] == "cluster"
