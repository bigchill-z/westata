"""`heckman`'s `constraints()` — ML only, matching Stata where Stata converges.

MEASURED (StataNow 19.5):
    heckman ..., mle constraints(1)      ACCEPTED; the constrained coefficient prints `(omitted)`
    heckman ..., twostep constraints(1)  REJECTED (r198)

so the twostep refusal reproduces Stata's constraint rather than hiding an unimplemented feature.

ONE CASE MATCHES EXACTLY, ONE DELIBERATELY DOES NOT -- both recorded, because the difference matters:

    constrain `y:x = 0` -- westata reproduces Stata to every printed digit.

    constrain `select:z = 0` -- westata lands on ll = -759.178323 while Stata reports
    ll = -759.307677 with se(_cons) = 4.181039. Westata's solution has the HIGHER likelihood, i.e.
    Stata did not converge to the better optimum on that restriction (its enormous standard error is
    a symptom of the same ill-conditioning). We do NOT degrade our answer to match it; the test pins
    the likelihood ordering instead.
"""

import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

# Stata `heckman y_obs x, select(selected = z) mle constraints([y_obs]x = 0)`
STATA_OUTCOME_CONSTRAINED = {
    "y:Intercept": (2.253711, 0.1916768),
    "select:z": (0.9009312, 0.0818969),
    "select:Intercept": (0.473379, 0.0741429),
    "/athrho": (-1.403732, 0.1758594),
    "/lnsigma": (1.077035, 0.0496751),
}
# Stata's own constrained log-likelihood for `[selected]z = 0`.
STATA_SELECTION_LL = -759.307677


def _sample() -> pd.DataFrame:
    rng = np.random.default_rng(20261122)
    n = 400
    rows = []
    for index in range(n):
        z = rng.normal()
        x = rng.normal()
        observed = (0.5 + 0.8 * z - 0.3 * x + rng.normal()) > 0
        y = 1.0 + 2.0 * x + 1.5 * z + rng.normal()
        rows.append({"y": y, "x": x, "z": z, "selected": int(observed)})
    frame = pd.DataFrame(rows)
    frame["y_obs"] = np.where(frame["selected"] == 1, frame["y"], np.nan)
    return frame


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    return _sample()


def _by_name(fitted) -> dict[str, tuple[float, float]]:
    params = np.asarray(fitted.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    names = [str(name) for name in fitted.param_names]
    return {name: (float(params[i]), float(errors[i])) for i, name in enumerate(names)}


# ---------------------------------------------------------------- the exact case
def test_constraining_an_outcome_slope_matches_stata(frame) -> None:
    fitted = ws.Heckman.from_formula(
        "y_obs ~ x + select(selected ~ z)", frame
    ).fit(method="ml", constraints=["y:x = 0"])
    values = _by_name(fitted)
    for name, (target_b, target_se) in STATA_OUTCOME_CONSTRAINED.items():
        assert values[name][0] == pytest.approx(target_b, rel=2e-5), name
        assert values[name][1] == pytest.approx(target_se, rel=2e-5), name


def test_the_constrained_coefficient_is_pinned_with_zero_variance(frame) -> None:
    fitted = ws.Heckman.from_formula(
        "y_obs ~ x + select(selected ~ z)", frame
    ).fit(method="ml", constraints=["y:x = 0"])
    values = _by_name(fitted)
    assert values["y:x"][0] == 0.0
    assert values["y:x"][1] == 0.0


def test_constraining_changes_the_other_parameters(frame) -> None:
    """Unrestricted /athrho is -2.01812; constrained it is -1.403732."""

    plain = _by_name(
        ws.Heckman.from_formula("y_obs ~ x + select(selected ~ z)", frame).fit(method="ml")
    )
    constrained = _by_name(
        ws.Heckman.from_formula("y_obs ~ x + select(selected ~ z)", frame).fit(
            method="ml", constraints=["y:x = 0"]
        )
    )
    assert plain["/athrho"][0] != pytest.approx(constrained["/athrho"][0], rel=1e-2)


# ---------------------------------------------------------------- the deliberate difference
def test_a_selection_constraint_reaches_a_higher_likelihood_than_stata(frame) -> None:
    """Stata's printed answer is NOT the optimum here; we report the better point, not Stata's.

    MEASURED: westata ll = -759.178323 against Stata's -759.307677, and Stata's se(select:_cons) is
    4.181039 -- both symptoms of the same ill-conditioning. Degrading our estimate to reproduce a
    worse point would be misrepresenting the model, so the test pins the ORDERING instead.
    """

    fitted = ws.Heckman.from_formula(
        "y_obs ~ x + select(selected ~ z)", frame
    ).fit(method="ml", constraints=["select:z = 0"])
    ours = float(fitted.e["ll"])
    assert np.isfinite(ours)
    assert ours > STATA_SELECTION_LL, (
        f"westata ll {ours} is not better than Stata's {STATA_SELECTION_LL}; if this changed, "
        "re-measure against Stata before touching the test"
    )
    values = _by_name(fitted)
    assert values["select:z"][0] == 0.0
    assert values["select:z"][1] == 0.0


# ---------------------------------------------------------------- refusals and validation
def test_twostep_refuses_constraints_with_statas_reason(frame) -> None:
    """Stata rejects `heckman ..., twostep constraints(1)` with r(198); the message must say so."""

    with pytest.raises(ValueError, match="twostep"):
        ws.Heckman.from_formula("y_obs ~ x + select(selected ~ z)", frame).fit(
            method="twostep", constraints=["y:x = 0"]
        )


def test_an_unknown_parameter_name_is_refused(frame) -> None:
    with pytest.raises(Exception, match="nope"):
        ws.Heckman.from_formula("y_obs ~ x + select(selected ~ z)", frame).fit(
            method="ml", constraints=["y:nope = 0"]
        )


def test_the_unconstrained_fit_is_unchanged(frame) -> None:
    """A regression guard: adding the option must not disturb the plain ML path."""

    values = _by_name(
        ws.Heckman.from_formula("y_obs ~ x + select(selected ~ z)", frame).fit(method="ml")
    )
    assert values["y:x"][0] == pytest.approx(1.993519, rel=1e-5)
    assert values["/athrho"][0] == pytest.approx(-2.01812, rel=1e-5)
