"""reghdfe absorb+cluster for a DID design: exact, under the name `FEOLS`.

C17-01 scores 0.58 / 0.64. Round 161 checked it on a synthetic 2x2 DID panel (60 units, 8 years,
treatment starting 2004) and the estimate is exact:

    reghdfe y did_x, absorb(unit year) cluster(grp)

    Stata      did_x = 1.562217   cluster SE = .056592
    ws.FEOLS   did_x = 1.562217   cluster SE = .056592

This module pins the DID case specifically, because the existing test_hdfe.py suite covers
single/two-way absorb, cluster df, e() scalars and layout, but never the DID shape that C17-01 is
about -- a treatment indicator that only switches on for the treated group after the switch year,
with both unit and year absorbed and clustering at a level that is neither.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: From a live `reghdfe y did_x, absorb(unit year) cluster(grp)` on the panel below.
STATA_COEF = 1.562217
STATA_CLUSTER_SE = 0.056592


def _did_panel() -> pd.DataFrame:
    rng = np.random.default_rng(7)
    rows: list[dict[str, float]] = []
    for unit in range(60):
        treated = unit < 30
        for year in range(2000, 2008):
            post = year >= 2004
            value = (
                5.0
                + 0.3 * (year - 2000)
                + (2.0 if treated else 0.0)
                + (1.5 if (treated and post) else 0.0)
                + rng.normal(scale=0.4)
            )
            rows.append(
                {
                    "unit": float(unit),
                    "year": float(year),
                    "treated": float(int(treated)),
                    "post": float(int(post)),
                    "y": value,
                    "grp": float(unit % 10),
                }
            )
    frame = pd.DataFrame(rows)
    frame["did_x"] = frame["treated"] * frame["post"]
    return frame


@pytest.fixture(scope="module")
def fitted():
    frame = _did_panel()
    return ws.RegressHighDimFixedEffects("y ~ did_x | unit + year", frame).fit(
        cov_type="cluster", cov_kwds={"groups": frame["grp"]}
    )


def test_the_did_coefficient_matches_stata(fitted) -> None:
    assert float(fitted.params["did_x"]) == pytest.approx(STATA_COEF, abs=5e-7)


def test_the_cluster_standard_error_matches_stata(fitted) -> None:
    """The part the report's 0.64 coverage was about -- inference, not just the point estimate."""

    assert float(fitted.bse["did_x"]) == pytest.approx(STATA_CLUSTER_SE, abs=5e-7)


def test_the_degrees_of_freedom_match_stata(fitted) -> None:
    """df_a = 7 and df_r = 9, measured from Stata -- NOT 67 and 412 as I first guessed.

    Under clustering, reghdfe's df_r is G - 1 (ten clusters here), not N minus the parameter
    count. My first draft of this test asserted 67 absorbed parameters and 412 residual df,
    which are the UNCUSTERED quantities; the assertion failed and the live Stata run confirmed
    the package's 7 / 9. Recorded because the wrong numbers were plausible enough to write down
    without checking, which is the failure mode this task keeps hitting.
    """

    assert float(fitted.e["df_a"]) == pytest.approx(7.0, abs=0.0)
    assert float(fitted.e["df_r"]) == pytest.approx(9.0, abs=0.0)
    assert int(fitted.nobs) == 480


def test_reghdfe_entry_point() -> None:
    assert callable(ws.reghdfe)


def test_unbalanced_slopes_match_explicit_dummies():
    rng = np.random.default_rng(42)
    d = pd.DataFrame(rng.normal(size=(151, 4)), columns=["y", "x", "z", "t"])
    d["firm"] = np.arange(len(d)) % 11
    d["year"] = np.arange(len(d)) % 7
    d.loc[4, "z"] = np.nan
    result = ws.reghdfe("y ~ c.x#c.z", d, absorb="i.firm##c.t i.year", cluster="firm")
    clean = d.dropna()
    firm = pd.get_dummies(clean.firm, dtype=float).to_numpy()
    year = pd.get_dummies(clean.year, dtype=float).to_numpy()
    design = np.column_stack((clean.x * clean.z, firm, firm * clean.t.to_numpy()[:, None], year))
    b = np.linalg.lstsq(design, clean.y, rcond=None)[0]
    assert result.params["c.x#c.z"] == pytest.approx(b[0], abs=1e-10)
    np.testing.assert_allclose(result.resid, clean.y - design @ b, atol=1e-9)
    other = ws.RegressHighDimFixedEffects("y ~ c.x#c.z | year + firm + c.t#firm", d)
    fit = other.fit(cov_type="cluster", cov_kwds={"cluster": "firm"})
    np.testing.assert_allclose(fit.bse, result.bse)
