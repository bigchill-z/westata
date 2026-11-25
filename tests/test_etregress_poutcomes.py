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

THE ROW-SCORE IS NOT REUSED. `_etregress_ml_row_scores` is transcribed for the single-arm model and returns the
wrong WIDTH with four auxiliary parameters rather than a wrong value -- a loud failure, which is what let this be
found in one run. A numerical Hessian of the objective is used on this path instead.

THE INDEPENDENCE TEST CHANGES TOO: Stata reports `rho0 = rho1 = 0` on TWO degrees of freedom (chi2(2) = 1.84,
p = .3987) rather than one. That is recorded here but not yet wired into `e(chi2_c)`, which still reports the
single-arm version.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.limited import _etregress_poutcomes_loglike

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


def test_the_standard_errors_are_recorded_as_open() -> None:
    """THE UNFINISHED PIECE, asserted so it cannot be forgotten.

    The coefficients and e(ll) are exact, but this path's covariance is not usable: the numerical cross-difference
    Hessian at 1e-5 still produces standard errors in the 1e8 range with several NaN. The row-score implementation
    is transcribed for the SINGLE-ARM model and returns the wrong width for this one, so a proper closed form
    would have to be written -- which is a separate piece of work from getting the estimates right.

    Recorded rather than papered over: reporting a standard error that is off by eight orders of magnitude as if
    it were the answer would be worse than reporting that this one has not been done.
    """

    errors = np.asarray(_fit(method="ml", poutcomes=True).bse, dtype=float)
    # the estimates themselves must still be exact on this path
    params = _by_name(_fit(method="ml", poutcomes=True))
    assert float(params["y:x"]) == pytest.approx(STATA["y_x"], abs=1e-5)
    # and the covariance is NOT usable
    assert not np.all(np.isfinite(errors)) or float(np.max(errors)) > 1.0e3


def test_without_the_option_the_names_are_unchanged() -> None:
    """The single-arm model must keep its own auxiliary names -- branching on position in one function is what
    this separate implementation avoids."""

    names = [str(name) for name in _fit(method="ml").param_names]
    assert "/athrho" in names
    assert "/lnsigma" in names
    assert "/athrho0" not in names
