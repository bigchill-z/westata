"""`Nl` with fweight / aweight / pweight, all three verified against Stata.

MEASURED on StataNow 19.5 (auto.dta, 74 rows, w cycles 1..5 so sum(w) = 220),
`nl (price_k = {b0} + {b1} * mpg^2)` where price_k = price/1000:

    weight    e(N)  e(vce)  e(b)                       e(V) diag
    none        74  gnr     8.2153548 / -.00421315     .40105033 / 1.272e-06
    fweight    220  gnr     8.3693753 / -.00469532     .15571317 / 5.384e-07
    aweight     74  gnr     8.3693753 / -.00469532     .47146488 / 1.630e-06
    pweight     74  robust  8.3693753 / -.00469532     .60759725 / 1.389e-06

`nl` accepts ALL THREE, unlike `sureg` which refuses pweight (round 27). A pweight fit implies e(vce)=robust.

THE UNWEIGHTED BASELINE WAS VERIFIED FIRST (8.2153548 / -.0042132 matches Stata exactly), because building a
weighted path on an unverified baseline is how round 24 went wrong.

FOUR SEPARATE THINGS had to become weighted, and each alone left the variance wrong:
  1. the residual handed to `least_squares` (multiply by sqrt(w));
  2. the reported rss (sum of w*e^2);
  3. the Jacobian (`J'WJ` needs sqrt(w) per row);
  4. the degrees of freedom (fweight uses the EXPANDED count 220).

And `e(N)` had to be reported separately from the internal row count -- the same trap round 14 hit for
iweight: `StataResults` validates the residual length against nobs.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"
MODEL = "price_k = {b0} + {b1} * mpg**2"
START = {"b0": 8.0, "b1": -0.005}

STATA = {
    None: (8.2153548, -0.00421315, 0.40105033, 1.272e-06, 74),
    "fweight": (8.3693753, -0.00469532, 0.15571317, 5.384e-07, 220),
    "aweight": (8.3693753, -0.00469532, 0.47146488, 1.630e-06, 74),
    "pweight": (8.3693753, -0.00469532, 0.60759725, 1.389e-06, 74),
}


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    data = pd.read_csv(DATA)
    data["w"] = ((data.index % 5) + 1).astype(float)
    data["price_k"] = data["price"] / 1000.0
    data["one"] = 1.0
    return data


def _fit(frame, weight_type=None):
    kwargs = {} if weight_type is None else {"weights": "w", "weight_type": weight_type}
    return ws.Nl.from_formula(MODEL, frame, start=START, **kwargs).fit()


# ---------------------------------------------------------------- the four cases
@pytest.mark.parametrize("weight_type", [None, "fweight", "aweight", "pweight"])
def test_nl_matches_stata_for_every_weight_type(frame, weight_type) -> None:
    target_b0, target_b1, target_v0, target_v1, target_n = STATA[weight_type]
    fitted = _fit(frame, weight_type)
    params = np.asarray(fitted.params, dtype=float)
    variance = np.diag(np.asarray(fitted.cov_params(), dtype=float))

    assert params[0] == pytest.approx(target_b0, rel=1e-6)
    assert params[1] == pytest.approx(target_b1, rel=1e-5)
    assert variance[0] == pytest.approx(target_v0, rel=1e-5)
    # Stata prints the second variance to four significant figures (1.272e-06, 5.384e-07), so the
    # reference itself only pins it to ~5e-4.
    assert variance[1] == pytest.approx(target_v1, rel=5e-4)
    assert int(fitted.e["N"]) == target_n


def test_the_coefficients_agree_across_the_three_weight_types(frame) -> None:
    """All three weight types are WLS on the same model, so the estimates must coincide.

    Only e(N) and the VARIANCE differ. If a future change made one type scale the objective differently,
    this would catch it before the variance assertions get confusing.
    """

    estimates = {
        weight_type: np.asarray(_fit(frame, weight_type).params, dtype=float)
        for weight_type in ("fweight", "aweight", "pweight")
    }
    for weight_type, params in estimates.items():
        # Measured spread: 6.7e-08. The optimiser converges to slightly different points at different weight
        # scales; the estimators are the same, so this is numerical, not structural.
        np.testing.assert_allclose(params, estimates["fweight"], rtol=1e-6, err_msg=weight_type)


def test_fweight_reports_the_expanded_count(frame) -> None:
    """e(N) for an fweighted nl fit is sum(w) = 220, not the 74 rows."""

    assert int(_fit(frame, "fweight").e["N"]) == 220
    assert int(_fit(frame, "aweight").e["N"]) == 74


def test_pweight_implies_a_robust_vce(frame) -> None:
    """Stata stores e(vce)="robust" for `nl ... [pw=w]`; the other types stay gnr."""

    assert str(_fit(frame, "pweight").e["vce"]) == "robust"
    assert str(_fit(frame, "aweight").e["vce"]) == "gnr"


def test_fweight_equals_a_literal_row_expansion(frame) -> None:
    """fweight is the expanded fit, so expanding the data must reproduce it.

    This is the same fact sureg showed (round 27) and it is what forces the expanded degrees of freedom.
    rtol is 1e-8 rather than 1e-12: the two routes accumulate the same terms in a different order.
    """

    counts = np.rint(frame["w"].to_numpy(dtype=float)).astype(int)
    expanded = frame.loc[frame.index.repeat(counts)].reset_index(drop=True)

    weighted = _fit(frame, "fweight")
    plain = ws.Nl.from_formula(MODEL, expanded, start=START).fit()

    np.testing.assert_allclose(
        np.asarray(weighted.params, dtype=float),
        np.asarray(plain.params, dtype=float),
        rtol=1e-8,
    )
    np.testing.assert_allclose(
        np.asarray(weighted.cov_params(), dtype=float),
        np.asarray(plain.cov_params(), dtype=float),
        rtol=1e-8,
    )


# ---------------------------------------------------------------- weighting actually happens
def test_each_weight_type_gives_a_different_variance(frame) -> None:
    """Three distinct estimators on the same coefficients -- a guard against them collapsing."""

    variances = {
        weight_type: float(np.diag(np.asarray(_fit(frame, weight_type).cov_params(), float))[0])
        for weight_type in ("fweight", "aweight", "pweight")
    }
    assert len({round(value, 6) for value in variances.values()}) == 3


# ---------------------------------------------------------------- refusals
def test_an_unknown_weight_type_is_refused(frame) -> None:
    """A genuinely unknown spelling is refused.

    This used to assert that `iweight` was refused, which was an obsolete capability boundary:
    Stata accepts all four weight types on `nl`, and `iweight` now works (see
    `tests/test_nl_iweight.py`).
    """

    with pytest.raises(ws.ConsistencyError, match="weight_type must be"):
        ws.Nl.from_formula(MODEL, frame, start=START, weights="w", weight_type="nonsense")


def test_weights_without_a_type_are_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="without weight_type"):
        ws.Nl.from_formula(MODEL, frame, start=START, weights="w")


def test_a_non_integer_fweight_is_refused(frame) -> None:
    bad = frame.copy()
    bad.loc[0, "w"] = 1.5
    with pytest.raises(ws.ConsistencyError, match="whole numbers"):
        ws.Nl.from_formula(MODEL, bad, start=START, weights="w", weight_type="fweight")


def test_an_unknown_weight_column_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="not in the data"):
        ws.Nl.from_formula(MODEL, frame, start=START, weights="nope", weight_type="fweight")


def test_non_positive_weights_are_refused(frame) -> None:
    bad = frame.copy()
    bad.loc[0, "w"] = 0.0
    with pytest.raises(ws.ConsistencyError, match="strictly positive"):
        ws.Nl.from_formula(MODEL, bad, start=START, weights="w", weight_type="aweight")
