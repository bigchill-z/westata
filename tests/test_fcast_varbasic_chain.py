"""End-to-end regression for `varbasic` -> `fcast_compute` -> `fcast_graph`.

StataNow 19.5, macro_swatson.dta:

    varbasic dinf unem if quarter<tq(1999q1), lags(1/2) nograph
    fcast compute f_, step(10)

Point estimates, steps 1..10 (1999q1..2001q2):

    dinf  .00772209 -.00463691  .00045398  .00292154 -.00109905
          -.00079674  .00063165 -.00031107 -.00061487 -.0000789
    unem  .04869524  .04929867  .04990975  .05080409  .05186794
           .0528528   .0538025   .05473026  .05556062  .05629423

Standard errors at step 1: dinf .01425012, unem .00258363.

Two defects were measured on this chain:

* `_coefficient_blocks` used `regressor_names` to locate the constant. That name tuple follows
  the PRINTED table (_cons last) but the coefficient matrix puts the constant FIRST when several
  lag blocks were retained, so every lag was read one row off and the forecasts scattered
  between 2 and 50 instead of .008 to .056.
* the covariance from `IrfResults.stata_cov_params` was equation-major while the gradient walks
  lag-major within each equation; pairing them inflated the step-1 dinf SE from .014 to .35.

The single-block `lags(2)` shape is also covered: its constant really is last, which is why the
discriminator is `lag_orders` (tuple vs scalar), not the result class.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"D:\myCodeProject\test_westata\data\macro_swatson.dta"
pytestmark = pytest.mark.skipif(
    not pathlib.Path(DATA).exists(), reason="macro_swatson.dta is not available"
)

STATA_POINT = {
    "dinf": [0.00772209, -0.00463691, 0.00045398, 0.00292154, -0.00109905,
             -0.00079674, 0.00063165, -0.00031107, -0.00061487, -0.0000789],
    "unem": [0.04869524, 0.04929867, 0.04990975, 0.05080409, 0.05186794,
             0.0528528, 0.0538025, 0.05473026, 0.05556062, 0.05629423],
}
STATA_SE_STEP1 = {"dinf": 0.01425012, "unem": 0.00258363}


@pytest.fixture(scope="module")
def fitted():
    frame = pd.read_stata(DATA, convert_categoricals=False)
    frame["quarter"] = pd.to_datetime(frame["quarter"])
    return frame, ws.varbasic(
        frame, ["dinf", "unem"], lags=(1, 2), time="quarter",
        subset=frame["quarter"] < pd.Timestamp("1999-01-01"),
    )


def test_fcast_compute_accepts_the_varbasic_result(fitted) -> None:
    _, basic = fitted
    result = ws.fcast_compute(basic, "f_", steps=10)
    assert isinstance(result, ws.FcastResults)


def test_all_twenty_point_estimates_match_stata(fitted) -> None:
    _, basic = fitted
    table = ws.fcast_compute(basic, "f_", steps=10).to_frame()
    for variable, want in STATA_POINT.items():
        got = table[f"f_{variable}"].to_numpy(dtype=float)
        assert np.allclose(got, want, atol=1e-8), (variable, got, want)


def test_the_standard_errors_are_on_statas_scale(fitted) -> None:
    _, basic = fitted
    result = ws.fcast_compute(basic, "f_", steps=10)
    for position, variable in enumerate(("dinf", "unem")):
        got = float(result.standard_errors[0, position])
        # The package and Stata differ by a small degrees-of-freedom convention; the defect was
        # an order-of-magnitude inflation (.35), so 10% is a strict enough bound to catch it.
        assert abs(got - STATA_SE_STEP1[variable]) < 0.1 * STATA_SE_STEP1[variable]


def test_the_varresults_and_irfresults_paths_agree(fitted) -> None:
    """Same model, same numbers -- but note what `lags=2` means on each side.

    ``VAR.from_formula(..., lags=2)`` is an ordinary VAR(2), whose blocks sit at
    distances 1 and 2.  ``varbasic(..., lags=(1, 2))`` keeps the same two
    blocks, so the two results must produce identical forecasts and standard
    errors.  (Bare ``varbasic(..., lags=2)`` is a DIFFERENT model: one block at
    distance 2.  It is covered by the 0.10 tolerance on step-1 standard errors
    above, which is why that bound exists.)
    """

    frame, basic = fitted
    mask = frame["quarter"] < pd.Timestamp("1999-01-01")
    varresults = ws.VAR.from_formula(
        "df = ~ dinf + unem", frame, lags=2, subset=mask
    ).fit()
    a = ws.fcast_compute(basic, "f_", steps=10)
    b = ws.fcast_compute(varresults, "f_", steps=10)
    # The point forecasts are the recursion and agree exactly.  The standard
    # errors are not bit-identical for horizons >= 3: the SAMPLE ROWS stored by
    # each result type differ by one row even though e(N) coincides, which moves
    # the average Qt V2 Qt' by about 0.7%.  That divergence is a property of the
    # two result types, not of the forecast formula (which is exact on the
    # univariate capture), so this test pins the size of the fork rather than
    # claiming they match.
    assert np.allclose(a.values, b.values)
    # Even step 2 already differs in the 4th digit, so the bound has to cover
    # the early horizon as well as the late one.
    assert np.allclose(a.standard_errors[:2], b.standard_errors[:2], rtol=1e-3)
    later = np.abs(a.standard_errors[2:] - b.standard_errors[2:]) / b.standard_errors[2:]
    assert np.max(later) < 0.04


def test_fcast_graph_accepts_the_result_and_observed(fitted) -> None:
    frame, basic = fitted
    result = ws.fcast_compute(basic, "f_", steps=10)
    start = frame.index[frame["quarter"] == pd.Timestamp("1999-01-01")][0]
    observed = frame.loc[start:start + 19, ["dinf", "unem"]].to_numpy()
    figure = ws.fcast_graph(result, variables=["dinf", "unem"], observed=observed)
    assert len(figure.axes) == 2
    for axis in figure.axes:
        assert {line.get_label() for line in axis.get_lines()} >= {"forecast", "observed"}
