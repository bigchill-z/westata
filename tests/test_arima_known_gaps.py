"""ARIMA: two gaps measured in round 181, recorded rather than claimed as fixed.

The round-180 success came from reading Stata's own source (``var.ado:296`` settled ``varsoc``'s
FPE after two rounds of failed formula-fitting). Round 181 applied that systematically and checked
``arima``, which has never been compared against Stata.

TWO FINDINGS:

1. THE ESTIMATOR DIFFERS. On airpassengers.dta with ``arima airpassengers, arima(1,1,0)``:

       Stata      ar = .30378675   ll = -698.73643
       westata    ar =  0.306550   ll = -698.92606

   Causes ruled OUT by measurement, each with the number that rules it out:

     * ``concentrate_scale`` True and False: 0.30655172 and 0.30655049 -- both far from Stata.
     * the conditional-likelihood branch: ``arima.ado:62`` runs ``arch`` only when the user passes
       ``, condition``, so it is not the default path.
     * a separate ``, mle`` option: Stata 1x9 rejects it (``invalid 'mle' r(198)``), so there is
       only one estimation method to choose from.

   What remains is a difference in parameterisation or likelihood definition between the two
   state-space implementations. Twenty-odd probes produced no direction, so it is recorded with
   the evidence rather than fitted further.

2. ``arimasoc`` IS NOT IMPLEMENTED. ``ws.ARIMA`` exposes ``fit`` only; Stata's lag-order selection
   table has no counterpart. This is a missing feature, not a mismatch, and is listed as such.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\myCodeProject\test_westata\data\airpassengers.dta"

#: From `arima airpassengers, arima(1,1,0) nolog` on a numeric-indexed tsset.
STATA_AR = 0.30378675
STATA_LL = -698.73643


@pytest.fixture(scope="module")
def series():
    try:
        return pd.read_stata(DATA)["airpassengers"].to_numpy(float)
    except FileNotFoundError:  # pragma: no cover - data lives outside the repo
        pytest.skip("airpassengers.dta is not available")


def test_the_estimator_matches_stata(series) -> None:
    """WAS PINNED AS A KNOWN GAP; CLOSED BY THE ALWAYS-CONSTANT DEFAULT.

    Stata's bare `arima` includes a constant even when d > 0 -- on this series `arima(1,1,0)` reports
    ll -698.73643103, ar .30378675 and _cons 2.37186269. With the constant previously dropped the
    package was off by more than 1e-2; it is now within 2e-4.
    """

    fitted = ws.ARIMA(series, order=(1, 1, 0)).fit()
    ar = float(fitted.params["ar.L1"])
    likelihood = float(fitted.llf)
    assert ar == pytest.approx(STATA_AR, abs=1e-4)
    assert likelihood == pytest.approx(STATA_LL, abs=1e-3)


def test_arimasoc_has_no_counterpart() -> None:
    """`ARIMA` exposes fit only -- the lag-order table is a genuinely missing feature."""

    optional = {name for name in dir(ws.ARIMA) if not name.startswith("_")}
    assert optional == {"fit"}
    assert "select_order" not in optional


def test_the_ar_coefficient_is_stationary(series) -> None:
    """The AR coefficient of the DIFFERENCED series must be stationary -- read by NAME.

    This used to index params.iloc[0], which held the AR coefficient only while no constant was
    fitted. With the constant restored (Stata always fits one) that position holds `_cons` -- 2.37
    for this series -- so the test asserted on the intercept and failed for the wrong reason.
    """

    fitted = ws.ARIMA(series, order=(1, 1, 0)).fit()
    assert abs(float(fitted.params["ar.L1"])) < 1.0
