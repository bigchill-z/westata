"""`etregress` with `pweight`, verified against Stata — and a correction to the previous round.

LAST ROUND I RECORDED THIS AS "BLOCKED BY AN EXISTING IDENTIFIABILITY WEAKNESS". That diagnosis was wrong,
and the cause was my own test data: I generated

    x = 2 + 0.3z + v      with the outcome error u INDEPENDENT of v

so x was actually EXOGENOUS. Stata then tried to estimate a selection correlation that did not exist, hit
r430 on every seed, and the flat likelihood I observed was the absence of identification I had built in.

With GENUINE endogeneity (x shares u with the outcome):

    x = 2 + 0.3 z + 0.8 u + v
    latent = 0.8 z - 1.2 - 0.9 u   ->  t = 1{latent > 0}
    y = 1 + 2 x + 1.5 t + u

Stata converges and this package matches it to 1e-8 UNWEIGHTED (e(ll) -1091.681711 vs -1091.6817), so the
model IS identified and the weighted path is legitimate.

MEASURED (800 rows, weights 1..5, `etregress y x [pw=w], treat(t = z)`):

    e(vce)="robust"  e(ll)=-3243.5112
    y:x 2.1986669 (.029424)   y:1.t 1.4922636 (.053443)   y:_cons .45392388 (.071568)
    t:z .83504525 (.039827)   t:_cons -1.1667349 (.076811)
    /athrho -2.2308796 (.263773)   /lnsigma -.16862052 (.039378)

THE BUG THAT MATTERED: the row likelihood used `special.ndtr` (a PROBABILITY) where the scalar likelihood
uses `special.log_ndtr` (its LOG). Summing probabilities instead of log-probabilities made the row total
-256.77 against the scalar -1091.68 -- a "better" likelihood, which drove the weighted optimiser to
/athrho = -10.4 on the rho boundary and a total of -460 against Stata's -3243.5. Always reconcile the row
form against the scalar form before trusting a wedge of these.
"""

import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "y:x": (2.1986669, 0.029424),
    "y:t": (1.4922636, 0.053443),
    "y:Intercept": (0.45392388, 0.071568),
    "treat:z": (0.83504525, 0.039827),
    "treat:Intercept": (-1.1667349, 0.076811),
    "/athrho": (-2.2308796, 0.263773),
    "/lnsigma": (-0.16862052, 0.039378),
}
STATA_LL = -3243.5112
STATA_LL_PLAIN = -1091.6817
FORMULA = "y ~ x + treat(t ~ z)"


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    """A sample with GENUINE endogeneity -- see the module docstring for why this matters."""

    rng = np.random.default_rng(20261201)
    size = 800
    z = rng.uniform(0.0, 4.0, size)
    v = rng.normal(size=size)
    u = rng.normal(size=size)
    x = 2.0 + 0.3 * z + 0.8 * u + v
    latent = 0.8 * z - 1.2 - 0.9 * u
    treatment = (latent > 0.0).astype(float)
    outcome = 1.0 + 2.0 * x + 1.5 * treatment + u
    return pd.DataFrame(
        {
            "y": outcome,
            "x": x,
            "z": z,
            "t": treatment,
            "w": ((np.arange(size) % 5) + 1).astype(float),
            "one": 1.0,
        }
    )


def _by_name(fitted) -> dict[str, tuple[float, float]]:
    params = np.asarray(fitted.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    names = [str(name) for name in fitted.param_names]
    return {name: (float(params[i]), float(errors[i])) for i, name in enumerate(names)}


def _fit(frame, **kwargs):
    return ws.EndogenousTreatmentRegress.from_formula(
        FORMULA, frame, pweight="w"
    ).fit(method="ml", cov_type="robust", **kwargs)


# ---------------------------------------------------------------- the estimates
def test_etregress_pweight_matches_stata(frame) -> None:
    values = _by_name(_fit(frame))
    for name, (target_b, target_se) in STATA.items():
        assert values[name][0] == pytest.approx(target_b, rel=1e-6), name
        assert values[name][1] == pytest.approx(target_se, rel=1e-4), name


def test_etregress_pweight_reproduces_the_log_likelihood(frame) -> None:
    # Stata printed -3243.5112, i.e. eight significant figures, so 1e-4 is the tightest honest bound.
    assert float(_fit(frame).e["ll"]) == pytest.approx(STATA_LL, abs=1e-3)


def test_the_unweighted_fit_still_matches_stata(frame) -> None:
    """The baseline the whole comparison rests on: identified and correct BEFORE weighting."""

    fitted = ws.EndogenousTreatmentRegress.from_formula(FORMULA, frame).fit(method="ml")
    # Stata printed -1091.6817 (nine significant figures).
    assert float(fitted.e["ll"]) == pytest.approx(STATA_LL_PLAIN, abs=1e-3)


def test_etregress_pweight_records_the_robust_vce(frame) -> None:
    fitted = _fit(frame)
    assert str(fitted.e["vce"]) == "robust"
    assert str(fitted.e["wtype"]) == "pweight"
    assert int(fitted.e["N"]) == len(frame)


# ---------------------------------------------------------------- the row/scalar reconciliation
def test_the_row_likelihood_matches_the_scalar_one(frame) -> None:
    """THE BUG THAT SENT THE OPTIMISER TO THE BOUNDARY.

    The row form used `special.ndtr` (a probability) where the scalar form uses `special.log_ndtr`. The row
    total came out -256.77 against -1091.68, and the weighted fit then ran to /athrho = -10.4. This test
    asserts the identity at a fixed parameter vector so any future edit is caught immediately.
    """

    from westata.estimators.limited import (
        _etregress_ml_loglike,
        _etregress_ml_row_loglike,
    )

    y = frame["y"].to_numpy(float)
    X = np.column_stack([np.ones(len(frame)), frame["x"].to_numpy(float), frame["t"].to_numpy(float)])
    Z = np.column_stack([np.ones(len(frame)), frame["z"].to_numpy(float)])
    treated = frame["t"].to_numpy(float)
    theta = np.array([0.4, 2.2, 1.5, -1.1, 0.8, -2.1, -0.17])

    scalar = _etregress_ml_loglike(theta, y, X, Z, treated)
    rows = float(_etregress_ml_row_loglike(theta, y, X, Z, treated).sum())
    assert rows == pytest.approx(scalar, rel=1e-10)


# ---------------------------------------------------------------- the scale convention
def test_the_scale_parameters_keep_their_own_scale(frame) -> None:
    """/athrho and /lnsigma are reported untransformed, so their Jacobian is the identity."""

    values = _by_name(_fit(frame))
    assert values["/athrho"][0] == pytest.approx(-2.2308796, rel=1e-6)
    assert values["/lnsigma"][0] == pytest.approx(-0.16862052, rel=1e-6)
    fitted = _fit(frame)
    assert float(fitted.e["rho"]) == pytest.approx(float(np.tanh(-2.2308796)), rel=1e-6)
    assert float(fitted.e["sigma"]) == pytest.approx(float(np.exp(-0.16862052)), rel=1e-6)


# ---------------------------------------------------------------- refusals
def test_a_non_ml_method_refuses_pweight(frame) -> None:
    """The package default is `control`, a two-step procedure with no weighted form."""

    with pytest.raises(ws.ConsistencyError, match="only available with method='ml'"):
        ws.EndogenousTreatmentRegress.from_formula(FORMULA, frame, pweight="w").fit(
            method="control", cov_type="robust"
        )


def test_a_nonrobust_vce_is_refused_under_pweight(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="always robust"):
        ws.EndogenousTreatmentRegress.from_formula(FORMULA, frame, pweight="w").fit(
            method="ml", cov_type="nonrobust"
        )


def test_an_unknown_pweight_column_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="not in the data"):
        ws.EndogenousTreatmentRegress.from_formula(FORMULA, frame, pweight="nope")


def test_non_positive_pweight_is_refused(frame) -> None:
    bad = frame.copy()
    bad.loc[0, "w"] = 0.0
    with pytest.raises(ws.ConsistencyError, match="strictly positive"):
        ws.EndogenousTreatmentRegress.from_formula(FORMULA, bad, pweight="w")


# ---------------------------------------------------------------- weighting happens
def test_etregress_pweight_differs_from_unweighted(frame) -> None:
    plain = _by_name(ws.EndogenousTreatmentRegress.from_formula(FORMULA, frame).fit(method="ml"))
    weighted = _by_name(_fit(frame))
    assert plain["treat:z"][0] != pytest.approx(weighted["treat:z"][0], rel=1e-2)


def test_weighted_information_and_wald_tests_match_stata(frame):
    """Full precision StataNow 19.5 e(V) and e() on the weighted sample."""
    fitted = _fit(frame)
    expected = [
        0.07156804937429176, 0.029424087663772507, 0.053442986513006566,
        0.07681108709324283, 0.03982652593491319, 0.26377296344033885,
        0.039377907263029636,
    ]
    np.testing.assert_allclose(fitted.bse, expected, rtol=3e-9, atol=0)
    assert fitted.e["df_m"] == fitted.df_model == 2
    assert fitted.e["chi2_ct"] == "Wald"
    for key, value in {
        "chi2": 14564.37270701099, "chi2_c": 71.53057325260569,
        "lambda": -0.8255498533032086, "selambda": 0.040635406317966,
    }.items():
        assert fitted.e[key] == pytest.approx(value, rel=3e-9, abs=0)
    assert fitted.e["p_c"] == pytest.approx(2.729951889975272e-17, rel=1e-7, abs=0)
