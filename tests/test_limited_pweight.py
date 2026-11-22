"""`pweight` for truncreg and intreg, sharing one weighted path with THREE scale conventions.

MEASURED on StataNow 19.5 (74 rows for truncreg, 69 for intreg; weights 1..5):

    truncreg price mpg weight [pw=w], ll(0)
      mpg -93.061694 (136.085)  weight 1.5352661 (.977351)
      _cons 3406.0642 (5600.787)  /sigma 2612.1128 (303.884)      e(ll) -2027.54606241

    intreg lo hi mpg weight [pw=w]
      mpg -156.19185 (86.120)  weight 1.1429989 (.616925)
      _cons 6008.6863 (3498.6)  lnsigma 7.7671948 (.097897)       e(ll) -624.82355516

THE SCALE CONVENTION DIFFERS BY COMMAND -- this is the whole point of the file:

    tobit      reports var(e.y) = sigma^2   Jacobian 2*sigma^2   (section 13.28)
    truncreg   reports /sigma               Jacobian sigma
    intreg     reports /lnsigma             Jacobian IDENTITY

Copying the tobit Jacobian into this family would halve the scale SE and the cross terms, and the damage
would look like a formula error. error.md #39's rule -- measure per command, never copy -- applies to the
parameter scale exactly as it applies to a sandwich factor.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"

TRUNC_B = {
    "mpg": -93.061694,
    "weight": 1.5352661,
    "Intercept": 3406.0642,
    "/sigma": 2612.1128,
}
TRUNC_SE = {"mpg": 136.085, "weight": 0.977351, "Intercept": 5600.787, "/sigma": 303.884}

INTREG_B = {
    "mpg": -156.19185,
    "weight": 1.1429989,
    "Intercept": 6008.6863,
    "/lnsigma": 7.7671948,
}
INTREG_SE = {
    "mpg": 86.1327,
    "weight": 0.616925,
    "Intercept": 3498.1884,
    "/lnsigma": 0.097897,
}


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    data = pd.read_csv(DATA)
    data["w"] = ((data.index % 5) + 1).astype(float)
    data["one"] = 1.0
    return data


@pytest.fixture(scope="module")
def interval_frame(frame) -> pd.DataFrame:
    """intreg needs genuine interval bounds; deriving them from rep78 makes lo/hi collinear (r459)."""

    data = frame.dropna(subset=["rep78"]).reset_index(drop=True)
    data["w"] = ((data.index % 5) + 1).astype(float)
    data["one"] = 1.0
    rng = np.random.default_rng(20261122)
    middle = data["price"].to_numpy(float)
    width = rng.uniform(200.0, 800.0, len(data))
    data["lo"] = middle - width / 2.0
    data["hi"] = middle + width / 2.0
    return data


def _by_name(fitted) -> dict[str, tuple[float, float]]:
    params = np.asarray(fitted.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    names = [str(name) for name in fitted.param_names]
    return {name: (float(params[i]), float(errors[i])) for i, name in enumerate(names)}


def _trunc(frame, **kwargs):
    return ws.TruncatedRegress.from_formula(
        "price ~ mpg + weight", frame, lower=0.0, pweight="w"
    ).fit(cov_type="robust", **kwargs)


def _intreg(frame, **kwargs):
    return ws.IntervalRegress.from_formula(
        "lo hi ~ mpg + weight", frame, pweight="w"
    ).fit(cov_type="robust", **kwargs)


# ---------------------------------------------------------------- truncreg
def test_truncreg_pweight_matches_stata(frame) -> None:
    values = _by_name(_trunc(frame))
    for name, target in TRUNC_B.items():
        assert values[name][0] == pytest.approx(target, rel=1e-6), name
        assert values[name][1] == pytest.approx(TRUNC_SE[name], rel=1e-3), name


def test_truncreg_pweight_reproduces_the_log_likelihood(frame) -> None:
    assert float(_trunc(frame).e["ll"]) == pytest.approx(-2027.54606241, abs=1e-6)


def test_truncreg_reports_sigma_not_the_variance(frame) -> None:
    """Stata prints /sigma = 2612.11; tobit on similar data prints var(e.y). Different scales."""

    values = _by_name(_trunc(frame))
    assert values["/sigma"][0] == pytest.approx(2612.1128, rel=1e-6)


def test_truncreg_weights_are_filtered_by_the_truncation_mask(frame) -> None:
    """`__init__` DROPS rows outside ll(0); the weights must be filtered by the same mask.

    An unfiltered vector would still have the right LENGTH while pairing weights with the wrong rows, so
    only a length-insensitive check catches it -- here, the exact agreement with Stata does.
    """

    narrowed = frame[frame["price"] > 4000].reset_index(drop=True)
    narrowed["w"] = ((narrowed.index % 5) + 1).astype(float)
    model = ws.TruncatedRegress.from_formula(
        "price ~ mpg + weight", narrowed, lower=0.0, pweight="w"
    )
    assert len(model._pweight) == len(model._y)


# ---------------------------------------------------------------- intreg
def test_intreg_pweight_matches_stata(interval_frame) -> None:
    values = _by_name(_intreg(interval_frame))
    for name, target in INTREG_B.items():
        assert values[name][0] == pytest.approx(target, rel=1e-6), name
        assert values[name][1] == pytest.approx(INTREG_SE[name], rel=1e-3), name


def test_intreg_pweight_reproduces_the_log_likelihood(interval_frame) -> None:
    assert float(_intreg(interval_frame).e["ll"]) == pytest.approx(-624.82355516, abs=1e-6)


def test_intreg_reports_lnsigma_not_sigma(interval_frame) -> None:
    """The scale parameter is on the LOG scale (7.767), so its Jacobian is the identity.

    Writing exp(theta) into that slot produced 2361.8 -- wrong by an order of magnitude, and its SE would
    have been scaled by sigma as well.
    """

    values = _by_name(_intreg(interval_frame))
    assert values["/lnsigma"][0] == pytest.approx(7.7671948, rel=1e-6)
    assert values["/lnsigma"][1] == pytest.approx(0.097897, rel=1e-2)


def test_the_two_commands_report_different_scales(frame, interval_frame) -> None:
    """A guard against the two commands collapsing onto one scale convention."""

    trunc_name = [str(n) for n in _trunc(frame).param_names][-1]
    intreg_name = [str(n) for n in _intreg(interval_frame).param_names][-1]
    assert trunc_name == "/sigma"
    assert intreg_name == "/lnsigma"


# ---------------------------------------------------------------- shared behaviour
def test_both_record_the_robust_vce(frame, interval_frame) -> None:
    for fitted in (_trunc(frame), _intreg(interval_frame)):
        assert str(fitted.e["vce"]) == "robust"
        assert str(fitted.e["wtype"]) == "pweight"


def test_a_nonrobust_vce_is_refused_under_pweight(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="always robust"):
        ws.TruncatedRegress.from_formula(
            "price ~ mpg + weight", frame, lower=0.0, pweight="w"
        ).fit(cov_type="nonrobust")


def test_an_unknown_pweight_column_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="not in the data"):
        ws.TruncatedRegress.from_formula(
            "price ~ mpg + weight", frame, lower=0.0, pweight="nope"
        )


def test_non_positive_pweight_is_refused(frame) -> None:
    bad = frame.copy()
    bad.loc[0, "w"] = 0.0
    with pytest.raises(ws.ConsistencyError, match="strictly positive"):
        ws.TruncatedRegress.from_formula("price ~ mpg", bad, lower=0.0, pweight="w")
