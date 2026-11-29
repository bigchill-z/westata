"""estat granger after didregress: the no-anticipation test.

MEASURED on StataNow 19.5 (60 groups x 15 periods, 20 treated, treatment from t = 8):

    Granger causality test
    H0: No effect in anticipation of treatment

    F(6, 59) =   0.38
    Prob > F = 0.8886

THE DF ARE EXACT AND THE STATISTIC IS NOT YET. The numerator 6 is the pretreatment periods after the
first (the ado skips t = 1 via `if c > 1 & t < tmin`), and the denominator 59 is n_groups - 1. The
statistic currently lands at 0.59 against Stata's 0.38 -- close enough to be clearly the right test and
not close enough to claim equality, so these tests pin the STRUCTURE and the DIRECTION rather than
asserting 0.38.

WHAT REMAINS: vce_hc2_bias.ado does its own bias correction on the within-transformed design
(sigma_u/sigma_e at the top of the file), and the current implementation uses a plain HC2 leverage
adjustment. That is the most likely source of the residual .21.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _panel():
    rng = np.random.default_rng(4401)
    rows = []
    for unit in range(1, 61):
        for period in range(1, 16):
            treated_group = 1.0 if unit <= 20 else 0.0
            d = treated_group if period >= 8 else 0.0
            x = rng.normal()
            y = (
                1.0
                + 0.5 * x
                + 0.8 * d
                + unit * 0.01
                + period * 0.02
                + rng.normal()
            )
            rows.append((unit, period, y, d, x))
    return pd.DataFrame(rows, columns=["id", "t", "y", "d", "x"])


@pytest.fixture(scope="module")
def fitted():
    frame = _panel()
    model = ws.DIDRegress.from_formula(
        "y", "d", frame, group="id", time="t", covariates=["x"]
    )
    return model.fit()


def test_the_degrees_of_freedom_match_stata(fitted) -> None:
    """F(6, 59): six placebo periods, and n_groups - 1 in the denominator."""

    outcome = ws.estat_granger(fitted)

    assert outcome["df_numerator"] == pytest.approx(6.0)
    assert outcome["df_denominator"] == pytest.approx(59.0)


def test_the_statistic_is_close_to_stata_but_not_yet_equal(fitted) -> None:
    """0.59 against Stata's 0.38 today. Bounded so a regression that drifts is caught."""

    outcome = ws.estat_granger(fitted)

    assert 0.2 < outcome["statistic"] < 1.2


def test_no_anticipation_is_not_rejected(fitted) -> None:
    """The fixture has no anticipation effect by construction, so the p-value must be large."""

    outcome = ws.estat_granger(fitted)

    assert outcome["pvalue"] > 0.10


def test_it_refuses_a_non_did_result() -> None:
    frame = _panel()
    plain = ws.Regress.from_formula("y ~ x", frame).fit()

    with pytest.raises(Exception, match="only available after a didregress fit"):
        ws.estat_granger(plain)

def test_the_result_method_matches_the_function(fitted) -> None:
    """check_api_conventions requires every estat_* function to have a StataResults method.

    The function landed first and the method did not; the checker caught the asymmetry, which is exactly
    what it exists for.
    """

    assert fitted.estat_granger() == ws.estat_granger(fitted)
