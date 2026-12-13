"""StataNow 19.5 MP, auto.dta, fgn = foreign, g = floor((_n-1)/4).

nbreg mpg weight fgn reaches the Poisson limit. Its LR test has one
degree of freedom and its Wald tests have two. nbreg price weight fgn
has positive dispersion and two degrees of freedom in both tests.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

AUTO = r"tests\data\auto.dta"


@pytest.fixture(scope="module")
def frame():
    try:
        base = pd.read_stata(AUTO).dropna(subset=["mpg", "weight"]).copy()
    except FileNotFoundError:  # pragma: no cover
        pytest.skip("auto.dta is not available")
    base["fgn"] = (
        base["foreign"]
        .astype(str)
        .str.lower()
        .str.startswith(("foreign", "1"))
        .astype(float)
    )
    return base


@pytest.fixture(scope="module")
def nbreg(frame):
    return ws.NegativeBinomial.from_formula("mpg ~ weight + fgn", frame).fit()


def test_df_m_excludes_the_dispersion(nbreg) -> None:
    """At the Poisson limit the LR test loses one degree of freedom."""

    assert int(nbreg.e["df_m"]) == 1


def test_k_aux_records_the_dispersion(nbreg) -> None:
    assert int(nbreg.e["k_aux"]) == 1


def test_rank_excludes_unidentified_dispersion(nbreg) -> None:
    """Stata e(V) has a zero dispersion row at this limit."""

    assert int(nbreg.e["rank"]) == 3
    assert int(nbreg.e["rank"]) > int(nbreg.e["df_m"])


def test_the_chi2_value_is_near_stata(nbreg) -> None:
    """Stata: 69.876594. The gap is the optimiser's stopping point, not the test."""

    assert float(nbreg.e["chi2"]) == pytest.approx(69.876594, abs=5e-3)


def test_the_header_labels_the_reduced_degrees_of_freedom(nbreg) -> None:
    rendered = str(nbreg.summary(style="stata"))
    assert "LR chi2(1)" in rendered
    assert "LR chi2(2)" not in rendered


def test_a_model_without_an_auxiliary_parameter_is_unchanged(frame) -> None:
    """`poisson` has no k_aux, so its df_m must stay at the slope count."""

    fitted = ws.Poisson.from_formula("mpg ~ weight + fgn", frame).fit()
    assert int(fitted.e["df_m"]) == 2
    assert "LR chi2(2)" in str(fitted.summary(style="stata"))


@pytest.mark.parametrize("vce,chi2,expected_se", [
    ("nonrobust", 65.12664237905415,
     [0.155175225666745, 4.56849687034489e-5, 0.080386202744212, 0.162860786837973]),
    ("robust", 73.58197369310103,
     [0.183948231872861, 5.57232751946585e-5, 0.0801538168136775, 0.159615936195003]),
    ("cluster", 56.713395231849724,
     [0.207692713451754, 6.59869686864444e-5, 0.0919053788973706, 0.152762208009174]),
])
def test_identified_dispersion(frame, vce, chi2, expected_se):
    kwargs = {"groups": np.arange(len(frame)) // 4} if vce == "cluster" else {}
    result = ws.NegativeBinomial.from_formula("price ~ weight + fgn", frame).fit(
        cov_type=vce, cov_kwds=kwargs
    )
    assert result.e["rank"] == 4
    assert result.df_model == result.e["df_m"] == 2
    assert result.e["ll"] == pytest.approx(-647.7901955497088, abs=1e-7)
    assert result.e["chi2"] == pytest.approx(chi2, rel=1e-6)
    assert result.e["p"] == pytest.approx(np.exp(-chi2 / 2), rel=1e-5, abs=0)
    np.testing.assert_allclose(result.params, [
        7.10997728508429, 4.67353391878983e-4, 0.523886357253653, -2.63756319451016
    ], rtol=1e-6)
    np.testing.assert_allclose(result.bse, expected_se, rtol=1e-6)


@pytest.mark.parametrize("vce,chi2", [("robust", 181.9620818193492), ("cluster", 281.68173292030957)])
def test_boundary_wald_keeps_both_slopes(frame, vce, chi2):
    kwargs = {"groups": np.arange(len(frame)) // 4} if vce == "cluster" else {}
    result = ws.NegativeBinomial.from_formula("mpg ~ weight + fgn", frame).fit(
        cov_type=vce, cov_kwds=kwargs
    )
    assert result.e["rank"] == 3
    assert result.df_model == result.e["df_m"] == 2
    assert result.e["chi2"] == pytest.approx(chi2, rel=1e-5)
    assert result.e["p"] == pytest.approx(np.exp(-result.e["chi2"] / 2), rel=1e-10, abs=0)
    assert result.bse.iloc[-1] == 0
