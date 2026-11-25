"""``frontier, uhet()`` / ``vhet()``: heteroskedastic inefficiency and noise, exact against Stata.

Audit 4.x listed both as missing. They work now.

MEASURED on StataNow 19.5 on a DGP WITH REAL INEFFICIENCY (600 rows, sigma_u = 0.6, sigma_v = 0.3 -- the
previous round's fixture had almost none, which made its auxiliary parameters unidentifiable and is why this
one was built):

    frontier y x, uhet(z)              e(ll) -385.56731
        y:        x .8157987   _cons .9356952
        lnsig2v:  _cons -2.23657
        lnsig2u:  z -.038417   _cons -1.201166

    frontier y x, vhet(z)              e(ll) -385.67680
        y:        x .8160428   _cons .9367357
        lnsig2v:  _cons -2.240476   z -.0082572
        lnsig2u:  _cons -1.195843

Ours reproduces every one of those coefficients to the printed digit, in the right equation.

WHERE THE DIFFICULTY WAS -- TWO THINGS, BOTH ONLY VISIBLE BY MEASURING.

1. THE TWO EQUATIONS ARE LAID OUT DIFFERENTLY. Stata prints `uhet`'s covariate BEFORE its constant
   (`lnsig2u: z` then `lnsig2u: _cons`) and `vhet`'s AFTER it (`lnsig2v: _cons` then `lnsig2v: z`). Reading the
   first attempt with one convention made the log-likelihood miss by 173 units. Both designs are now built in
   the order Stata prints them, and the names follow each design's own order -- pairing one convention with the
   other design swapped `vhet`'s two coefficients while leaving `uhet` correct, and no shape check can catch that
   because both vectors have the same length.

2. THE LIKELIHOOD COULD BE CHECKED BEFORE THE OPTIMISER EXISTED. Evaluating `frontier_heteroskedastic_loglike`
   at Stata's own estimates gives -385.567306 against -385.56731 and -385.676795 against -385.67680. That is the
   fourth time this step has turned an optimiser debugging session into a five-minute correction.

The heteroskedastic path uses NUMERICAL derivatives: the analytic gradients in this module are transcriptions of
the SCALAR-variance ado files, so handing them a vector block would be a shape error dressed as a gradient.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.nonlinear import frontier_heteroskedastic_loglike

UHET_STATA = {
    "ll": -385.56731,
    "x": 0.8157987,
    "cons": 0.9356952,
    "lnsig2v": -2.2365696,
    "lnsig2u_z": -0.03841702,
    "lnsig2u_cons": -1.201166,
}

VHET_STATA = {
    "ll": -385.6768,
    "x": 0.81604279,
    "cons": 0.93673565,
    "lnsig2v_z": -0.00825722,
    "lnsig2v_cons": -2.2404757,
    "lnsig2u": -1.1958434,
}


def _frame(seed: int = 7, n: int = 600) -> pd.DataFrame:
    """REAL inefficiency here (sigma_u .6 against sigma_v .3), unlike the tnormal fixture."""
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    inefficiency = np.abs(rng.normal(0.0, 0.6, n))
    noise = rng.normal(0.0, 0.3, n)
    y = 1.0 + 0.8 * x + noise - inefficiency
    return pd.DataFrame({"y": y, "x": x, "z": z})


def _design(frame):
    X = np.column_stack([np.ones(len(frame)), frame["x"].to_numpy(float)])
    z = frame["z"].to_numpy(float)
    ones = np.ones(len(frame))
    return X, z, ones


def _by_name(fitted) -> dict:
    return dict(zip([str(name) for name in fitted.param_names], np.asarray(fitted.params, dtype=float)))


def test_the_uhet_likelihood_reproduces_stata() -> None:
    """THE TRANSCRIPTION CHECK, at Stata's own estimates. `uhet`'s design is [z, 1] in Stata's column order."""
    frame = _frame()
    X, z, ones = _design(frame)
    theta = np.array([UHET_STATA["cons"], UHET_STATA["x"], UHET_STATA["lnsig2v"],
                      UHET_STATA["lnsig2u_z"], UHET_STATA["lnsig2u_cons"]])
    value = frontier_heteroskedastic_loglike(theta, frame["y"].to_numpy(float), X, uhet=np.column_stack([z, ones]))
    assert value == pytest.approx(UHET_STATA["ll"], abs=1e-4)


def test_the_vhet_likelihood_reproduces_stata() -> None:
    """`vhet`'s design is [1, z] -- the other order, which is the point."""
    frame = _frame()
    X, z, ones = _design(frame)
    theta = np.array([VHET_STATA["cons"], VHET_STATA["x"], VHET_STATA["lnsig2v_cons"],
                      VHET_STATA["lnsig2v_z"], VHET_STATA["lnsig2u"]])
    value = frontier_heteroskedastic_loglike(theta, frame["y"].to_numpy(float), X, vhet=np.column_stack([ones, z]))
    assert value == pytest.approx(VHET_STATA["ll"], abs=1e-4)


def test_swapping_one_design_order_is_measurably_wrong() -> None:
    """The 173-unit miss, asserted: reading `uhet` as [1, z] instead of [z, 1] must NOT reproduce Stata. Without
    this the two tests above would pass for a function that ignores the order entirely."""

    frame = _frame()
    X, z, ones = _design(frame)
    theta = np.array([UHET_STATA["cons"], UHET_STATA["x"], UHET_STATA["lnsig2v"],
                      UHET_STATA["lnsig2u_z"], UHET_STATA["lnsig2u_cons"]])
    wrong = frontier_heteroskedastic_loglike(
        theta, frame["y"].to_numpy(float), X, uhet=np.column_stack([ones, z])
    )
    assert wrong != pytest.approx(UHET_STATA["ll"], abs=1.0)


def test_uhet_fits_and_matches_stata() -> None:
    fitted = ws.Frontier.from_formula("y ~ x", _frame(), uhet=["z"]).fit()
    params = _by_name(fitted)
    assert float(params["x"]) == pytest.approx(UHET_STATA["x"], abs=1e-6)
    assert float(params["Intercept"]) == pytest.approx(UHET_STATA["cons"], abs=1e-6)
    assert float(params["/lnsig2v"]) == pytest.approx(UHET_STATA["lnsig2v"], abs=1e-5)
    assert float(params["/lnsig2u:z"]) == pytest.approx(UHET_STATA["lnsig2u_z"], abs=1e-5)
    assert float(params["/lnsig2u:_cons"]) == pytest.approx(UHET_STATA["lnsig2u_cons"], abs=1e-5)


def test_vhet_fits_and_matches_stata() -> None:
    fitted = ws.Frontier.from_formula("y ~ x", _frame(), vhet=["z"]).fit()
    params = _by_name(fitted)
    assert float(params["x"]) == pytest.approx(VHET_STATA["x"], abs=1e-6)
    assert float(params["Intercept"]) == pytest.approx(VHET_STATA["cons"], abs=1e-6)
    assert float(params["/lnsig2v:_cons"]) == pytest.approx(VHET_STATA["lnsig2v_cons"], abs=1e-5)
    assert float(params["/lnsig2v:z"]) == pytest.approx(VHET_STATA["lnsig2v_z"], abs=1e-5)
    assert float(params["/lnsig2u"]) == pytest.approx(VHET_STATA["lnsig2u"], abs=1e-5)


def test_the_two_equations_name_their_parameters_in_their_own_order() -> None:
    """THE MISMATCH THAT SWAPPED vhet's COEFFICIENTS. Both vectors are length five, so a wrong pairing passes
    every shape check and only shows up in the values -- which is why the names are asserted structurally."""

    uhet_names = [str(name) for name in ws.Frontier.from_formula("y ~ x", _frame(), uhet=["z"]).fit().param_names]
    vhet_names = [str(name) for name in ws.Frontier.from_formula("y ~ x", _frame(), vhet=["z"]).fit().param_names]
    assert uhet_names.index("/lnsig2u:z") < uhet_names.index("/lnsig2u:_cons")
    assert vhet_names.index("/lnsig2v:_cons") < vhet_names.index("/lnsig2v:z")


def test_the_tnormal_combination_is_refused_as_stata_does() -> None:
    """MEASURED: Stata answers `uhet not allowed with truncated-normal models` (r(198)), so this reproduces a
    restriction rather than inventing one."""

    with pytest.raises(Exception, match="tnormal"):
        ws.Frontier.from_formula("y ~ x", _frame(), distribution="tnormal", uhet=["z"]).fit()


def test_the_homoskedastic_default_is_unchanged() -> None:
    """`_param_names` must still be followed by exactly two scalars when neither option is given."""

    names = [str(name) for name in ws.Frontier.from_formula("y ~ x", _frame()).fit().param_names]
    assert names == ["Intercept", "x", "/lnsig2v", "/lnsig2u"]
