"""Pin ``teffects_psmatch`` to Stata, including the tie rule that decides the ATET.

Reference, from a live ``teffects psmatch (re78) (treat <8 covariates>), atet`` on
nsw_dw.dta (n = 445)::

    default nn(1):  ATET 2639.865, SE 714.7758, Matches min=1 max=8
    nn(4):          ATET 2330.108, SE 680.0515, Matches min=4 max=11

The estimator was reconstructed from Stata's ``generate(m)`` option, which stored EIGHT
match-ID variables for a requested ``nneighbor(1)``. The help says "The number of variables
generated may be more than nneighbor() because of tied distances". Using only the single
nearest control gives 2569.745; taking EVERY control tied at the minimum distance reproduces
2639.865 exactly. The header's "max = 8" is that tie count.

Verified with Stata's own exported propensity scores AND with westata's Logit predictions
(differ by 2.75e-8); tie tolerances from 1e-8 to 1e-6 all give the same two ATETs. The
logit coefficients agree with Stata to 1e-7, so none of this is a model discrepancy.

NOT reproduced: the Abadie-Imbens AI-robust standard error, which needs a local-linear
variance estimator rather than a closed form. The inferential fields are NaN and the table
prints Stata's dot placeholder there.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\myCodeProject\test_westata\data\nsw_dw.dta"
COVS = [
    "age", "education", "black", "hispanic", "married",
    "nodegree", "re74", "re75",
]


@pytest.fixture(scope="module")
def sample():
    try:
        frame = pd.read_stata(DATA, convert_categoricals=False)
    except FileNotFoundError:  # pragma: no cover - data lives outside the repo
        pytest.skip("nsw_dw.dta is not available")
    return (
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COVS].to_numpy(float),
    )


def test_default_atet_matches_stata(sample) -> None:
    y, d, x = sample
    result = ws.treatment_effects_psmatch(y, d, x, estimand="atet")
    assert result.ate == pytest.approx(2639.8646, abs=5e-3)
    assert result.treated == 185
    assert result.controls == 260
    assert result.nobs == 445


def test_nn4_atet_matches_stata(sample) -> None:
    y, d, x = sample
    result = ws.treatment_effects_psmatch(y, d, x, nneighbor=4, estimand="atet")
    assert result.ate == pytest.approx(2330.1077, abs=5e-3)


def test_the_tie_counts_match_statas_header(sample) -> None:
    """requested=1 gives min=1/max=8; requested=4 gives min=4/max=11."""

    y, d, x = sample
    one = ws.treatment_effects_psmatch(y, d, x, nneighbor=1, estimand="atet")
    four = ws.treatment_effects_psmatch(y, d, x, nneighbor=4, estimand="atet")
    assert (one.matches_min, one.matches_max) == (1, 8)
    assert (four.matches_min, four.matches_max) == (4, 11)


def test_using_only_one_neighbour_would_be_wrong(sample) -> None:
    """The gap the report recorded: 2569.745 against Stata's 2639.865."""

    y, d, x = sample
    from westata.estimators.discrete import Logit

    design = np.column_stack([np.ones(x.shape[0]), x])
    score = np.asarray(Logit(d, design).fit().predict(), dtype=float)
    controls = np.flatnonzero(d == 0)
    treated = np.flatnonzero(d == 1)
    smallest = float(
        np.mean([y[i] - y[controls[np.argmin(np.abs(score[i] - score[controls]))]]
                 for i in treated])
    )
    assert smallest == pytest.approx(2569.745, abs=1.0)
    assert abs(smallest - 2639.865) > 60  # the ties are not a rounding detail


def test_the_standard_error_is_reported(sample) -> None:
    """The ATET AI-robust SE is now a real number.

    MEASURED on nsw_dw.dta (445 rows): westata matches Stata exactly. The core reproduces
    residual, documented rather than tuned. The point estimate stays exact.
    """

    y, d, x = sample
    result = ws.treatment_effects_psmatch(y, d, x, estimand="atet")
    assert np.isfinite(float(result.se))
    # sqrt(518447.2188769372) = Stata's `nocorrection` standard error on nsw_dw.
    assert float(result.se) == pytest.approx(714.77582515, rel=1e-9)  # Stata's nsw_dw ATET se

def test_the_table_matches_stata_layout(sample) -> None:
    y, d, x = sample
    rendered = [
        line for line in str(ws.treatment_effects_psmatch(y, d, x, outcome="re78", estimand="atet")).splitlines()
        if line.strip()
    ]
    expected = [
        "Treatment-effects estimation                   Number of obs      =        445",
        "Estimator      : propensity-score matching     Matches: requested =          1",
        "Outcome model  : matching                                     min =          1",
        "Treatment model: logit                                        max =          8",
        "-" * 78,
        "             |              AI robust",
        "        re78 | Coefficient  std. err.      z    P>|z|     [95% conf. interval]",
        "-" * 13 + "+" + "-" * 64,
        "ATET         |",
        "       treat |",
        "-" * 78,
    ]
    for line in expected:
        assert line in rendered, line
    data_row = rendered[10]
    assert len(data_row) == 78
    assert "2639.865" in data_row
    # The inferential columns are now REAL NUMBERS (ATET AI-robust variance implemented),
    # so the old "five dot placeholders" assertion no longer applies. Two decimals remain:
    # the estimate and the p-value.
    assert "714.7758" in data_row  # Stata prints four decimals in the std. err. column
    assert data_row.count(".") >= 2


def test_a_two_level_coding_is_accepted(sample) -> None:
    """Stata accepts any two distinct levels (measured: rc=0 for {1,2}, same ATET).

    `control()`/`tlevel()` name which level is which; with neither given the LOWER level is the
    control. So recoding control->1 and treated->2 must reproduce the {0,1} estimate exactly, while
    the reversed recode swaps the roles and must give the mirror (the ATC with a minus sign).
    """
    y, d, x = sample
    baseline = ws.treatment_effects_psmatch(y, d, x, estimand="atet")

    faithful = ws.treatment_effects_psmatch(
        y, np.where(d > 0, 2.0, 1.0), x, estimand="atet"
    )
    assert float(faithful.atet) == pytest.approx(float(baseline.atet), rel=1e-12)

    # Reversing the roles makes the "treated" the old controls, so the ATET of that recode is the
    # ATC of the original with a minus sign -- NOT the negated ATET.
    reversed_roles = ws.treatment_effects_psmatch(
        y, np.where(d > 0, 1.0, 2.0), x, estimand="atet"
    )
    atc = ws.teffects_psmatch(y, d, x, estimand="atc")
    assert float(reversed_roles.atet) == pytest.approx(-float(atc.atc), rel=1e-12)

    explicit = ws.treatment_effects_psmatch(
        y, np.where(d > 0, 1.0, 2.0), x, estimand="atet", control=2, tlevel=1
    )
    assert float(explicit.atet) == pytest.approx(float(baseline.atet), rel=1e-12)


def test_three_treatment_levels_are_refused(sample) -> None:
    """Stata refuses r(459); so must this package."""
    y, d, x = sample
    bad = d + (np.arange(y.size) % 3 == 0)
    with pytest.raises(Exception):
        ws.treatment_effects_psmatch(y, bad, x, estimand="atet")


def test_tlevel_with_ate_is_refused(sample) -> None:
    """Stata refuses r(184): tlevel() may not be combined with ate."""
    y, d, x = sample
    with pytest.raises(Exception):
        ws.treatment_effects_psmatch(y, d, x, estimand="ate", tlevel=1)
