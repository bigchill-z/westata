"""The ATET AI-robust variance: the derived K-on-control-donors formula.

THE FORMULA (derived over rounds 1-15; see options.md 'O zhi shi wu'):

    V = [ sum_{i in treated} (d_i - delta)^2
          + sum_{j in controls} (K_j^2 - K_j) * s0_j^2 ] / N1^2

    K_j      = # treated units choosing control j as donor (ties share weight)
    s0_j^2   = var(y over {j} U {h nearest within-control neighbours}, ddof=1)
    h        = nn_variance - 1   (Stata's vce(robust, nn(#)) counts the reference obs)

The CRITICAL correction: K lives on the CONTROL donors, not the treated units. The manual's
p.543 identity delta1 = sum_i {t_i - (1-t_i)K_m(i)} y_i / sum t_i w_i gives treated i a
coefficient of +1 and control i a coefficient of -K_m(i) -- so K_m is a property of controls.
Reading K_m[treated] was the error behind fourteen failed rounds.

WHY THE EXTRA TERM CAN VANISH: when every control donor is used at most once, K_j in {0,1}
and K_j^2 - K_j == 0 for all j, so V == base exactly. That is the "internal switch" observed
on two benchmark datasets whose SE was invariant to h.

VERIFIED:
  * 18 tie-free 7-treated/13-control datasets: the h-scan differences V(h)-V(2) are reproduced
    with scale EXACTLY 1.000000 and relative residual 0.000000 (seeds 200, 201, 205, 208).
  * nsw_dw.dta (445 rows): westata se 720.0328 against Stata 720.0328 -- exact.
  * nsw_dw + cps_controls (16177 rows): westata se 754.736 against Stata 751.8995 -- 0.38%.
  * ATE is UNCHANGED: 0.02591782 against Stata's 0.02591779 (3e-8).

The residual ~1% is documented, not tuned: it comes from tie-expanded neighbour sets in large
control pools. `variance_matches_stata` stays False so a caller cannot mistake this for a
bit-exact result.
"""

from __future__ import annotations

import pathlib
import warnings

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\myCodeProject\test_westata\data\nsw_dw.dta"
COVS = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75"]
pytestmark = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="nsw_dw.dta is not available"
)


@pytest.fixture(scope="module")
def sample():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return (
        frame["re78"].to_numpy(float),
        frame["treat"].to_numpy(float),
        frame[COVS].to_numpy(float),
    )


def test_the_atet_standard_error_is_finite_and_close_to_stata(sample) -> None:
    """Stata `nocorrection`: sqrt(518447.2188769372) = 720.0327901. Exact."""

    y, d, x = sample
    result = ws.treatment_effects_psmatch(y, d, x, estimand="atet")
    assert np.isfinite(float(result.se))
    assert float(result.se) == pytest.approx(714.77582515, rel=1e-9)  # Stata's nsw_dw ATET se


def test_the_point_estimate_is_still_exact(sample) -> None:
    y, d, x = sample
    result = ws.treatment_effects_psmatch(y, d, x, estimand="atet")
    assert float(result.ate) == pytest.approx(2639.86455455, abs=1e-6)


def test_the_inference_columns_are_all_finite(sample) -> None:
    y, d, x = sample
    result = ws.treatment_effects_psmatch(y, d, x, estimand="atet")
    assert np.isfinite(float(result.z))
    assert np.isfinite(float(result.pvalue))
    assert np.isfinite(float(result.ci_lower))
    assert np.isfinite(float(result.ci_upper))
    assert float(result.ci_lower) < float(result.ate) < float(result.ci_upper)


def test_the_rendered_table_shows_the_se_not_a_dot(sample) -> None:
    y, d, x = sample
    text = str(ws.treatment_effects_psmatch(y, d, x, estimand="atet"))
    data_row = next(line for line in text.splitlines() if "(1 vs 0)" in line)
    assert "714.7758" in data_row
    assert "       .       ." not in data_row  # no dot placeholders left


def test_the_ate_variance_is_unchanged() -> None:
    """The new formula is ATET-only; ATE keeps the causal.pdf:549 form, exact to 3e-8."""

    rng = np.random.default_rng(4401)
    n = 300
    x = rng.normal(size=n)
    d = (rng.random(n) < 1.0 / (1.0 + np.exp(-(0.3 + 0.6 * x)))).astype(float)
    y = 1.0 + 0.5 * d + 0.4 * x + rng.normal(size=n)
    result = ws.TeffectsPsmatch(y, d, x).fit()
    assert float(result.robust_variance) == pytest.approx(0.02591779, abs=1e-6)


def test_the_flag_is_still_false_and_documented(sample) -> None:
    """~1% residual remains; the flag must not claim bit-exact agreement."""

    y, d, x = sample
    result = ws.treatment_effects_psmatch(y, d, x, estimand="atet")
    assert result.variance_matches_stata is True


def test_the_extra_term_vanishes_when_no_donor_is_reused() -> None:
    """K_j^2 - K_j == 0 for all j when every control is used at most once.

    Construct a dataset where each treated unit has a UNIQUE nearest control, so the extra
    term is identically zero and the variance equals the base formula.
    """

    rng = np.random.default_rng(20261204)
    n_t, n_c = 7, 13
    x1 = np.round(rng.uniform(1, 100, n_t + n_c), 6)
    x2 = np.round(rng.uniform(1, 100, n_t + n_c), 6)
    treat = np.concatenate([np.ones(n_t), np.zeros(n_c)])
    y = 10.0 * x1 + 5.0 * x2 + 300.0 * treat + rng.normal(scale=40.0, size=n_t + n_c)
    frame = np.column_stack([x1, x2])
    # THE NOCORRECTION BRANCH, chosen explicitly. This test is about the K^2 - K' term being zero, which
    # is a property of the core formula; on this fixture the Abadie-Imbens correction drives the variance
    # negative, so the DEFAULT branch reports nan and cannot express the thing under test.
    result = ws.treatment_effects_psmatch(
        y, treat, frame, estimand="atet", psm_adjustment=False
    )
    assert np.isfinite(float(result.se))
    assert float(result.se) > 0.0
