"""``etregress, poutcomes``: separate variance and correlation per treatment arm.

Audit 5.13 listed `outcomes()` as missing. Measured against `etregress.sthlp`, the real option name is
**`poutcomes`** -- "a potential-outcome model with separate variance and correlation parameters for each of the
treatment and control groups" -- and it is implemented now.

MEASURED on StataNow 19.5 (400 rows). The plain model has ONE `/athrho` and ONE `/lnsigma`; `poutcomes` splits
both by arm and the parameter vector grows from 7 to 9:

    e(b): y:x .39363147  y:t .44640862  y:_cons 1.1805025
          t:z .68689219  t:_cons .49635165
          /athrho0 .20774718  /lnsigma0 -.02368278  /athrho1 -.19824614  /lnsigma1 -.0497362
    e(ll): -761.6487        (against -762.52533 for the single-arm model)

Ours reproduces all nine coefficients and e(ll) to every printed digit.

THE LIKELIHOOD IS THE SAME FORMULA WITH rho AND sigma MADE ARM-DEPENDENT:

    ll_i = -ln sigma_{t_i} - 1/2 ln(2 pi) - 1/2 (e_i/sigma_{t_i})^2
           + ln Phi( (2 t_i - 1)(z_i'g + rho_{t_i} e_i/sigma_{t_i}) / sqrt(1 - rho_{t_i}^2) )

checked AT STATS'S OWN ESTIMATES before any optimiser existed (-761.6487 against -761.6487) -- the step that has
caught a parameterisation error in every recent model addition.

WHY A SEPARATE FUNCTION rather than a flag: the plain version reads two scalars out of the parameter vector, this
one reads two pairs selected by the arm. Branching on position inside one function is how indexing errors get in,
and the plain path is already validated against Stata.

The two-arm model uses nine-column scores for convergence, observed information,
and robust or clustered covariance. Both treatment arms contribute to the
shared regression parameters.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.limited import (
    _etregress_poutcomes_loglike,
    _etregress_poutcomes_row_scores,
)

STATA = {
    "y_cons": 1.1805025,
    "y_x": 0.39363147,
    "y_t": 0.44640862,
    "t_cons": 0.49635165,
    "t_z": 0.68689219,
    "athrho0": 0.20774718,
    "lnsigma0": -0.02368278,
    "athrho1": -0.19824614,
    "lnsigma1": -0.0497362,
    "ll": -761.6487,
    "plain_ll": -762.52533,
}


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    z = rng.normal(size=n)
    x = rng.normal(size=n)
    treated = ((0.6 + 0.7 * z + rng.normal(size=n)) > 0).astype(float)
    y = 1.0 + 0.5 * treated + 0.4 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "z": z, "t": treated})


def _fit(**kwargs):
    return ws.EndogenousTreatmentRegress.from_formula("y ~ x + treat(t ~ z)", _frame()).fit(**kwargs)


def _by_name(fitted) -> dict:
    return dict(zip([str(name) for name in fitted.param_names], np.asarray(fitted.params, dtype=float)))


def test_the_likelihood_reproduces_stata() -> None:
    """THE TRANSCRIPTION CHECK, at Stata's own `poutcomes` estimates. Net effect: x .39363147, t .44640862,
    _cons 1.1805025 for the outcome block and the four auxiliary parameters."""

    frame = _frame()
    design = np.column_stack([frame["x"], frame["t"], np.ones(len(frame))])
    treatment_design = np.column_stack([frame["z"], np.ones(len(frame))])
    theta = np.array(
        [
            STATA["y_x"], STATA["y_t"], STATA["y_cons"],
            STATA["t_z"], STATA["t_cons"],
            STATA["athrho0"], STATA["lnsigma0"],
            STATA["athrho1"], STATA["lnsigma1"],
        ]
    )
    value = _etregress_poutcomes_loglike(
        theta, frame["y"].to_numpy(float), design, treatment_design, frame["t"].to_numpy(float)
    )
    assert value == pytest.approx(STATA["ll"], abs=1e-5)


def test_poutcomes_is_accepted() -> None:
    """THE FEATURE: `poutcomes` was not a parameter before."""

    assert _fit(method="ml", poutcomes=True) is not None


def test_every_coefficient_matches_stata() -> None:
    params = _by_name(_fit(method="ml", poutcomes=True))
    for key, expected in (
        ("y:x", STATA["y_x"]),
        ("y:t", STATA["y_t"]),
        ("y:Intercept", STATA["y_cons"]),
        ("treat:z", STATA["t_z"]),
        ("treat:Intercept", STATA["t_cons"]),
    ):
        assert float(params[key]) == pytest.approx(expected, abs=1e-5), key


def test_the_four_auxiliary_parameters_match_stata() -> None:
    """THE POINT OF THE OPTION: rho and sigma are split by arm, so there are four of them."""

    params = _by_name(_fit(method="ml", poutcomes=True))
    assert float(params["/athrho0"]) == pytest.approx(STATA["athrho0"], abs=1e-5)
    assert float(params["/lnsigma0"]) == pytest.approx(STATA["lnsigma0"], abs=1e-5)
    assert float(params["/athrho1"]) == pytest.approx(STATA["athrho1"], abs=1e-5)
    assert float(params["/lnsigma1"]) == pytest.approx(STATA["lnsigma1"], abs=1e-5)


def test_the_loglikelihood_matches_stata() -> None:
    assert float((getattr(_fit(method="ml", poutcomes=True), "e", {}) or {})["ll"]) == pytest.approx(
        STATA["ll"], abs=1e-5
    )


def test_poutcomes_adds_exactly_two_parameters() -> None:
    """One extra rho and one extra sigma: 7 becomes 9."""

    plain = len(list(_fit(method="ml").param_names))
    split = len(list(_fit(method="ml", poutcomes=True).param_names))
    assert plain == 7
    assert split == 9


def test_the_two_models_are_distinguishable() -> None:
    """A guard against the flag being accepted without effect: the likelihoods must differ."""

    plain = float((getattr(_fit(method="ml"), "e", {}) or {})["ll"])
    split = float((getattr(_fit(method="ml", poutcomes=True), "e", {}) or {})["ll"])
    assert plain == pytest.approx(STATA["plain_ll"], abs=1e-5)
    assert split != pytest.approx(plain, abs=1e-4)


def test_the_standard_errors_match_stata() -> None:
    """THE COVARIANCE IS NOW USABLE. MEASURED on StataNow 19.5 from the diagonal of e(V):

        y:x .0498156   y:t .2563074   y:_cons .2365972   t:z .08374   t:_cons .0715708
        /athrho0 .2556939   /lnsigma0 .0675632   /athrho1 .1914379   /lnsigma1 .0461039

    The previous round shipped these as 1e8-with-NaN because the numerical cross-difference Hessian of the
    OBJECTIVE was too crude. Differencing the two-arm SCORE instead is first order in the truncation error.
    """

    errors = _by_name(_fit(method="ml", poutcomes=True).bse) if False else dict(
        zip(
            [str(name) for name in _fit(method="ml", poutcomes=True).param_names],
            np.asarray(_fit(method="ml", poutcomes=True).bse, dtype=float),
        )
    )
    expected = {
        "y:x": 0.0498156,
        "y:t": 0.2563074,
        "y:Intercept": 0.2365972,
        "treat:z": 0.08374,
        "treat:Intercept": 0.0715708,
        "/athrho0": 0.2556939,
        "/lnsigma0": 0.0675632,
        "/athrho1": 0.1914379,
        "/lnsigma1": 0.0461039,
    }
    for key, value in expected.items():
        assert float(errors[key]) == pytest.approx(value, rel=2e-4), key


def test_the_standard_errors_are_finite_and_positive() -> None:
    """The property that was false last round: every standard error usable."""

    errors = np.asarray(_fit(method="ml", poutcomes=True).bse, dtype=float)
    assert np.all(np.isfinite(errors))
    assert np.all(errors > 0.0)
    assert float(np.max(errors)) < 10.0


def test_the_two_arm_score_matches_a_numeric_difference_away_from_the_optimum() -> None:
    """THE CHECK THAT VALIDATES THE SCORE ITSELF. Evaluated AWAY from the optimum, where the total score is O(100)
    rather than ~0 -- at the optimum every score vanishes and a sign error would be invisible (error.md #37)."""

    frame = _frame()
    design = np.column_stack([frame["x"], frame["t"], np.ones(len(frame))])
    treatment_design = np.column_stack([frame["z"], np.ones(len(frame))])
    treated = frame["t"].to_numpy(float)
    y = frame["y"].to_numpy(float)
    theta = np.array([0.30, 0.30, 1.00, 0.55, 0.40, 0.15, -0.10, -0.25, -0.02])

    numeric = np.zeros(9)
    step = 1e-6
    for position in range(9):
        up = theta.copy()
        down = theta.copy()
        up[position] += step
        down[position] -= step
        numeric[position] = (
            _etregress_poutcomes_loglike(up, y, design, treatment_design, treated)
            - _etregress_poutcomes_loglike(down, y, design, treatment_design, treated)
        ) / (2.0 * step)

    analytic = _etregress_poutcomes_row_scores(theta, y, design, treatment_design, treated).sum(axis=0)
    assert float(np.max(np.abs(numeric - analytic))) < 1e-6


@pytest.mark.parametrize("vce, expected", [
    ("robust", [
        0.2880405175367614, 0.04945538374861939, 0.30125445982632554,
        0.07097899623334256, 0.08069033611806316, 0.3128297398018824,
        0.06624808571557284, 0.17375567496656102, 0.04653477020633868,
    ]),
    ("cluster", [
        0.25246141292245927, 0.050003429618493495, 0.272851970474179,
        0.07635460062842414, 0.06631758750682806, 0.26994744835111406,
        0.06545430198535201, 0.15367573548015406, 0.04377501562346552,
    ]),
])
def test_poutcomes_sandwich_matches_stata(vce, expected):
    # StataNow 19.5, etregress y x, treat(t = z) poutcomes vce(...).
    options = {"cov_kwds": {"groups": np.arange(400) % 40}} if vce == "cluster" else {}
    result = _fit(method="ml", poutcomes=True, cov_type=vce, **options)
    assert result.e["converged"] == 1
    np.testing.assert_allclose(result.bse, expected, rtol=1e-9, atol=0)


def test_split_arm_scalars_match_stata():
    result = _fit(method="ml", poutcomes=True)
    expected = {
        "rho0": 0.20480917613810523, "rho1": -0.19568920276090562,
        "sigma0": 0.9765954586544077, "sigma1": 0.9514803878774503,
        "lambda0": 0.20001571130722423, "lambda1": -0.1861944385463755,
        "selambda0": 0.2453751032350825, "selambda1": 0.17822446884313553,
        "chi2": 65.8065636909013, "df_m": 2,
    }
    for key, value in expected.items():
        assert result.e[key] == pytest.approx(value, rel=1e-9)
    assert not {"rho", "sigma", "lambda"}.intersection(result.e)


@pytest.mark.parametrize("split, expected", [
    (False, {
        "xb": [1.463164205405759, 1.338157631323746, 1.4087658282402022],
        "stdp": [0.1665808539988028, 0.09365279606689884, 0.09103645023903781],
        "stdf": [0.9669156048097084, 0.9570514365052182, 0.9567989554643538],
        "cte": [0.5984553831217427, 0.5984553831217423, 0.5984553831217425],
        "yctrt": [2.0357670426755337, 1.3221654185779346, 1.376489336193465],
        "ycntrt": [1.505572030124723, 0.7965985448963182, 0.8454425886282961],
        "ptrt": [0.621265667974895, 0.7805935000091038, 0.5211816441582063],
        "xbtrt": [0.3088065792905347, 0.7741992022524281, 0.05311947860002292],
    }),
    (True, {
        "xb": [1.679805916672225, 1.404783887333688, 1.475193833276276],
        "stdp": [0.24417004279783944, 0.10592563284310759, 0.10341519645577942],
        "stdf": [1.0066566940443558, 0.9573584324633256, 0.9570839207579503],
        "cte": [0.8338996982106153, 0.29996873173382443, 0.15079974524491035],
        "yctrt": [2.0120684967399876, 1.3341842600318625, 1.3326788622208914],
        "ycntrt": [1.4791268205643364, 0.6890241988628363, 0.8625847037417347],
        "ptrt": [0.6207243839974188, 0.7802950023268805, 0.5205243292077849],
        "xbtrt": [0.30738383342584863, 0.7731899122928645, 0.051469579711356184],
    }),
])
def test_ml_predictions_match_stata(split, expected):
    """First three rows of StataNow 19.5 predict double, including both treatment arms."""
    result = _fit(method="ml", poutcomes=split)
    for kind, values in expected.items():
        prediction = np.asarray(result.predict(kind=kind))
        assert prediction.shape == (400,)
        np.testing.assert_allclose(prediction[:3], values, rtol=0, atol=2e-9)
