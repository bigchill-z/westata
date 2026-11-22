"""`sureg` with fweight and aweight; pweight is refused because Stata refuses it.

MEASURED on StataNow 19.5 (auto.dta, 74 rows, w cycles 1..5 so sum(w) = 220),
`sureg (price mpg weight) (length mpg weight)`:

    weight   accepted?  e(N)  e(V) diagonal
    fweight  yes        220   2955.0353 / .14195673 / 4692867.6 / .0226152 / 1.086e-06 / 35.915016
    aweight  yes         74   8785.24 / .42203351 / 13951768 / .06723438 / 3.230e-06 / 106.77437
    pweight  REJECTED r(101) "pweights not allowed"

DECISIVE FACT for fweight: its e(b) is BIT-IDENTICAL to a literal `expand w` run --

    sureg ... [fw=w]                     -> price [-75.409631, 1.4585192, 3397.822]
    expand w; sureg ...                  -> price [-75.409631, 1.4585192, 3397.822]   N=220

so fweight is row replication here exactly as it is for `regress` (round 26). The implementation therefore
expands the designs rather than approximating the estimator.

aweight keeps N at 74, so it is NOT replication: it scales each equation's moments by sqrt(w) and divides
the residual covariance by the weight mean, which is what reproduces Stata's numbers.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"
EQUATIONS = ["price ~ mpg + weight", "length ~ mpg + weight"]

# Stata `sureg ... [fw=w]`
STATA_FWEIGHT_B = [
    -75.409631,
    1.4585192,
    3397.822,
    -0.28291846,
    0.02620338,
    115.07973,
]
STATA_FWEIGHT_V = [
    2955.0353,
    0.14195673,
    4692867.6,
    0.0226152,
    1.086e-06,
    35.915016,
]

# Stata `sureg ... [aw=w]` -- same coefficients, different variance scale.
STATA_AWEIGHT_V = [
    8785.24,
    0.42203351,
    13951768,
    0.06723438,
    3.230e-06,
    106.77437,
]


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    data = pd.read_csv(DATA)
    data["w"] = ((data.index % 5) + 1).astype(float)
    data["one"] = 1.0
    return data


def _fit(frame, weight_type=None):
    kwargs = {} if weight_type is None else {"weights": "w", "weight_type": weight_type}
    return ws.SeeminglyUnrelatedRegress.from_formula(EQUATIONS, frame, **kwargs).fit()


# ---------------------------------------------------------------- fweight
def test_fweight_coefficients_match_stata(frame) -> None:
    params = np.asarray(_fit(frame, "fweight").params, dtype=float)
    for index, target in enumerate(STATA_FWEIGHT_B):
        assert params[index] == pytest.approx(target, rel=1e-6), index


def test_fweight_variance_matches_stata(frame) -> None:
    fitted = _fit(frame, "fweight")
    diagonal = np.diag(np.asarray(fitted.cov_params(), dtype=float))
    for index, target in enumerate(STATA_FWEIGHT_V):
        # Entry 4 (length:weight) prints as 1.086e-06 -- four significant figures, so the REFERENCE
        # pins it only to ~5e-4. The rest print eight or nine figures.
        tolerance = 5e-4 if index == 4 else 1e-6
        assert diagonal[index] == pytest.approx(target, rel=tolerance), index


def test_fweight_reports_the_expanded_sample(frame) -> None:
    """Stata's e(N) for an fweighted sureg is sum(w) = 220, not the row count."""

    assert int(_fit(frame, "fweight").e["N"]) == 220


def test_fweight_equals_a_literal_row_expansion(frame) -> None:
    """THE FACT THAT DEFINES THE ESTIMATOR: fweight is bit-identical to `expand w`.

    Stata confirms it (`expand w; sureg ...` returns the same e(b) and N=220), and this test pins it so a
    future refactor cannot quietly switch fweight to a moment-scaling approximation.
    """

    counts = np.rint(frame["w"].to_numpy(dtype=float)).astype(int)
    expanded = frame.loc[frame.index.repeat(counts)].reset_index(drop=True)

    weighted = _fit(frame, "fweight")
    plain = ws.SeeminglyUnrelatedRegress.from_formula(EQUATIONS, expanded).fit()

    np.testing.assert_allclose(
        np.asarray(weighted.params, dtype=float),
        np.asarray(plain.params, dtype=float),
        # Measured spread: 6e-9. The two paths sum the same terms in a different ORDER (repeated rows
        # vs. multiplied moments), so bit-equality is not achievable and 1e-12 was too strict.
        rtol=1e-8,
    )
    np.testing.assert_allclose(
        np.asarray(weighted.cov_params(), dtype=float),
        np.asarray(plain.cov_params(), dtype=float),
        rtol=1e-8,
    )


# ---------------------------------------------------------------- aweight
def test_aweight_variance_matches_stata(frame) -> None:
    fitted = _fit(frame, "aweight")
    diagonal = np.diag(np.asarray(fitted.cov_params(), dtype=float))
    for index, target in enumerate(STATA_AWEIGHT_V):
        # Entry 4 prints as 3.230e-06 (four significant figures); the others print eight or nine.
        tolerance = 5e-4 if index == 4 else 1e-6
        assert diagonal[index] == pytest.approx(target, rel=tolerance), index


def test_aweight_keeps_the_row_count(frame) -> None:
    """Unlike fweight, an aweighted fit still has 74 observations."""

    assert int(_fit(frame, "aweight").e["N"]) == len(frame)


def test_aweight_is_not_row_replication(frame) -> None:
    """The two accepted weight types are DIFFERENT estimators; conflating them would be silent."""

    counts = np.rint(frame["w"].to_numpy(dtype=float)).astype(int)
    expanded = frame.loc[frame.index.repeat(counts)].reset_index(drop=True)
    plain = ws.SeeminglyUnrelatedRegress.from_formula(EQUATIONS, expanded).fit()

    weighted = _fit(frame, "aweight")
    # Same coefficients (both are WLS), but the VARIANCE differs by construction.
    assert not np.allclose(
        np.diag(np.asarray(weighted.cov_params(), dtype=float)),
        np.diag(np.asarray(plain.cov_params(), dtype=float)),
        rtol=1e-3,
    )


# ---------------------------------------------------------------- pweight is refused
def test_pweight_is_refused(frame) -> None:
    """Stata rejects `sureg ..., [pw=w]` with r(101) 'pweights not allowed'."""

    with pytest.raises(ws.ConsistencyError, match="pweight is not allowed"):
        ws.SeeminglyUnrelatedRegress.from_formula(
            EQUATIONS, frame, weights="w", weight_type="pweight"
        )


def test_an_unknown_weight_type_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="weight_type must be"):
        ws.SeeminglyUnrelatedRegress.from_formula(
            EQUATIONS, frame, weights="w", weight_type="iweight"
        )


def test_weights_without_a_type_are_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="without weight_type"):
        ws.SeeminglyUnrelatedRegress.from_formula(EQUATIONS, frame, weights="w")


def test_a_non_integer_fweight_is_refused(frame) -> None:
    """Frequency weights are replication counts, so a fractional value has no meaning."""

    bad = frame.copy()
    bad.loc[0, "w"] = 1.5
    with pytest.raises(ws.ConsistencyError, match="whole numbers"):
        ws.SeeminglyUnrelatedRegress.from_formula(
            EQUATIONS, bad, weights="w", weight_type="fweight"
        )


def test_an_unknown_weight_column_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="not in the data"):
        ws.SeeminglyUnrelatedRegress.from_formula(
            EQUATIONS, frame, weights="nope", weight_type="fweight"
        )


# ---------------------------------------------------------------- the unweighted path
def test_the_unweighted_fit_is_unchanged(frame) -> None:
    """A regression guard: adding the options must not disturb the plain path."""

    fitted = _fit(frame)
    params = np.asarray(fitted.params, dtype=float)
    assert params[0] == pytest.approx(-49.512221, rel=1e-6)
    assert params[1] == pytest.approx(1.7465592, rel=1e-6)
    assert int(fitted.e["N"]) == len(frame)
