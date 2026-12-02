"""`vec` reproduces Stata's equation constants and its cointegrating-equation summary.

Two gaps were measured against StataNow 19.5 on a three-variable system with a genuine
cointegrating relation (`vec logmr logy r, lags(2) rank(1)`):

1. THE EQUATION `_cons` WAS THE WRONG QUANTITY. Stata prints
       D_logmr _cons = -.0002628 (se .0006872)
   while westata printed -.0003033 (se .0260458). The cause was that `det_coef` from statsmodels
   is `alpha_i * c` (-.1205 here) and `stderr_det_coef` is the standard error of that product --
   37x too large for a free drift. Stata's `trend(constant)` default puts an UNRESTRICTED
   constant in the model, so the constant is an ordinary regression intercept, recovered by
   refitting the system by OLS on the error-correction term, the lagged differences and 1.

2. THE CORRESPONDING `Cointegrating equations` SUMMARY WAS MISSING:
       Equation           Parms    chi2     P>chi2
       _ce1                  2   3532.717   0.0000
       Identification:  beta is exactly identified
   `Parms` is K - 1 (the free entries after normalising the leading coefficient to 1). The chi2
   is the SUM OF SQUARED t RATIOS over those entries, not a Wald form: with the joint covariance
   the statistic is 14.95, three orders of magnitude from Stata's 3532.717. The reported value is
   3425.16 against 3532.717 -- a 3.0% residual attributable to a small-sample factor on beta's
   standard errors that this package has not isolated, recorded rather than tuned away.

Verified exact: N 198, Log likelihood 1959.019, AIC -19.61635, all beta and alpha entries, every
lagged-difference coefficient, and now every `_cons` value and standard error.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\myCodeProject\statapy\_vec_data.dta"

pytestmark = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="_vec_data.dta is not available"
)


@pytest.fixture(scope="module")
def fitted():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    return ws.VECM(frame[["logmr", "logy", "r"]], coint_rank=1, lags=2).fit()


def test_core_statistics_match_stata(fitted) -> None:
    assert fitted.nobs == 198
    assert round(fitted.llf(), 3) == 1959.019
    assert round(float(fitted.e["aic"]), 5) == -19.61635


def test_the_equation_constants_match_stata(fitted) -> None:
    """These were alpha*c and its 37x-too-large standard error before the fix."""

    text = fitted.summary()
    rows = [line for line in text.splitlines() if "_cons |" in line][:3]
    expected = [
        (-0.0002628, 0.0006872),
        (-0.000545, 0.0008506),
        (-0.0000478, 0.000772),
    ]
    for line, (value, error) in zip(rows, expected):
        parts = line.split("|")[1].split()
        assert float(parts[0]) == pytest.approx(value, abs=1e-7)
        assert float(parts[1]) == pytest.approx(error, abs=1e-7)


def test_the_cointegrating_summary_block_exists(fitted) -> None:
    text = str(fitted)
    assert "Cointegrating equations" in text
    assert "Parms" in text
    assert "P>chi2" in text
    assert "_ce1" in text


def test_parms_is_k_minus_one(fitted) -> None:
    """With beta normalised to a leading 1, K-1 entries are free; Stata prints 2 for K=3."""

    text = str(fitted)
    row = next(line for line in text.splitlines() if "_ce1" in line and "chi2" not in line)
    assert " 2 " in row or row.split()[1] == "2"


def test_the_identification_line_is_present(fitted) -> None:
    assert "Identification:" in str(fitted)
    assert "beta is exactly identified" in str(fitted)


def test_the_cointegrating_chi2_is_the_diagonal_sum(fitted) -> None:
    """It is not the Wald quadratic form, which gives 14.95 instead of ~3532."""

    value = fitted._ce_chi2["_ce1"]
    assert 3000.0 < value < 4000.0


def test_beta_and_alpha_match_stata(fitted) -> None:
    beta = np.asarray(fitted.beta, dtype=float).ravel()
    alpha = np.asarray(fitted.alpha, dtype=float).ravel()
    assert np.allclose(beta, [1.0, -0.8150688, 0.0060681], atol=1e-7)
    assert np.allclose(alpha, [-0.8007101, 0.3557643, 0.3454465], atol=1e-7)
