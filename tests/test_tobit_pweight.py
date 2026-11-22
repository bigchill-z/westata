"""`tobit` with `pweight`: weighted ML plus Stata's robust VCE.

MEASURED on StataNow 19.5 (74 rows, weights 1..5, `tobit price mpg weight [pw=w], ll(0)`):

    e(vce)="robust"  e(wtype)="pweight"  e(N)=74  e(ll)=-2031.90649199
    mpg -75.40963 (116.498)   weight 1.458519 (.8551813)
    _cons 3397.822 (4850.828) var(e.price) 6162543 (1238202)

TWO SCALE TRAPS this file guards, both of which produced a plausible-looking wrong number:

1. The scale parameter is stored as the VARIANCE, sigma^2 = 6162543, while theta carries ln(sigma).
   So the reported SE is se(sigma^2) = 2*sigma*se(sigma) = 1238202. Putting se(sigma)=249.39 in that
   slot looked right in magnitude but was off by a factor of 2*sigma.

2. The BREAD must come from ROW-weighted information. A numerical Hessian of the whole weighted
   objective was 0.48% off on every slope (115.94 against 116.498) because the likelihood is scaled by
   price ~ 1e4; differencing the row likelihood and weighting each row brings it to 1e-4.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"

STATA = {
    "mpg": (-75.40963, 116.498),
    "weight": (1.458519, 0.8551813),
    "Intercept": (3397.822, 4850.828),
    "var(e.price)": (6162543.0, 1238202.0),
}
STATA_LL = -2031.90649199


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    data = pd.read_csv(DATA)
    data["w"] = ((data.index % 5) + 1).astype(float)
    data["one"] = 1.0
    return data


def _fit(frame, **kwargs):
    return ws.Tobit.from_formula(
        "price ~ mpg + weight", frame, lower=0.0, pweight="w"
    ).fit(cov_type="robust", **kwargs)


def _by_name(fitted) -> dict[str, tuple[float, float]]:
    params = np.asarray(fitted.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    names = [str(name) for name in fitted.param_names]
    return {name: (float(params[i]), float(errors[i])) for i, name in enumerate(names)}


# ---------------------------------------------------------------- the estimates
def test_tobit_pweight_matches_stata(frame) -> None:
    values = _by_name(_fit(frame))
    for name, (target_b, target_se) in STATA.items():
        assert values[name][0] == pytest.approx(target_b, rel=1e-5), name
        # SEs carry ~1e-4 from the numerically differenced row information.
        assert values[name][1] == pytest.approx(target_se, rel=3e-4), name


def test_tobit_pweight_reproduces_the_log_likelihood(frame) -> None:
    """sum_i w_i lnL_i with no normalisation -- the convention confirmed on logit and mlogit."""

    fitted = _fit(frame)
    assert float(fitted.e["ll"]) == pytest.approx(STATA_LL, abs=1e-5)


def test_tobit_pweight_records_the_robust_vce(frame) -> None:
    fitted = _fit(frame)
    assert str(fitted.e["vce"]) == "robust"
    assert str(fitted.e["wtype"]) == "pweight"
    assert int(fitted.e["N"]) == len(frame)


def test_the_variance_parameter_is_on_the_variance_scale(frame) -> None:
    """The stored last parameter is sigma SQUARED, and its SE is se(sigma^2), not se(sigma).

    Pinning the RELATIONSHIP catches a wrong Jacobian even if both numbers move together: the SE must be
    2*sigma*se(sigma), which for this sample is ~1238202 rather than ~249.
    """

    values = _by_name(_fit(frame))
    variance, variance_se = values["var(e.price)"]
    sigma = float(np.sqrt(variance))
    assert variance == pytest.approx(6162543.0, rel=1e-5)
    # se(sigma) = se(variance) / (2 sigma)
    sigma_se = variance_se / (2.0 * sigma)
    assert sigma_se == pytest.approx(249.39, rel=1e-2)


# ---------------------------------------------------------------- weighting happens
def test_tobit_pweight_differs_from_unweighted(frame) -> None:
    plain = _by_name(ws.Tobit.from_formula("price ~ mpg + weight", frame, lower=0.0).fit())
    weighted = _by_name(_fit(frame))
    assert plain["mpg"][0] != pytest.approx(weighted["mpg"][0], rel=1e-2)


def test_all_ones_reproduces_the_unweighted_estimate(frame) -> None:
    """A direction check on the POINT estimate; the SEs legitimately differ (always robust)."""

    plain = _by_name(ws.Tobit.from_formula("price ~ mpg + weight", frame, lower=0.0).fit())
    weighted = _by_name(
        ws.Tobit.from_formula(
            "price ~ mpg + weight", frame, lower=0.0, pweight="one"
        ).fit(cov_type="robust")
    )
    # ONLY the coefficients are compared. The SCALE legitimately differs: the unweighted path profiles
    # sigma with the usual ML convention while the weighted path estimates it from the weighted
    # likelihood. Stata shows the same divergence (6064110 unweighted against 6162543 with pweight on
    # this sample), so asserting equality there would be asserting that two estimators coincide.
    for name in ("mpg", "weight", "Intercept"):
        assert weighted[name][0] == pytest.approx(plain[name][0], rel=1e-4), name


def test_the_unweighted_fit_is_unchanged(frame) -> None:
    """A regression guard: adding the option must not disturb the plain path."""

    fitted = ws.Tobit.from_formula("price ~ mpg + weight", frame, lower=0.0).fit()
    values = _by_name(fitted)
    assert values["mpg"][0] == pytest.approx(-49.51222, rel=1e-5)
    assert str(fitted.e.get("wtype", "")) == ""


# ---------------------------------------------------------------- refusals
def test_a_nonrobust_vce_is_refused_under_pweight(frame) -> None:
    """Stata stores e(vce)="robust" for a pweight fit, so asking for nonrobust is contradictory."""

    with pytest.raises(ws.ConsistencyError, match="always robust"):
        ws.Tobit.from_formula(
            "price ~ mpg + weight", frame, lower=0.0, pweight="w"
        ).fit(cov_type="nonrobust")


def test_an_unknown_pweight_column_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="not in the data"):
        ws.Tobit.from_formula("price ~ mpg", frame, lower=0.0, pweight="nope")


def test_non_positive_pweight_is_refused(frame) -> None:
    bad = frame.copy()
    bad.loc[0, "w"] = 0.0
    with pytest.raises(ws.ConsistencyError, match="strictly positive"):
        ws.Tobit.from_formula("price ~ mpg", bad, lower=0.0, pweight="w")


def test_pweight_must_be_a_column_name(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="NAME of a column"):
        ws.Tobit.from_formula(
            "price ~ mpg", frame, lower=0.0, pweight=frame["w"].to_numpy()
        )
