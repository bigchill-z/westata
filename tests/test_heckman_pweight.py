"""`heckman` with `pweight` (ML only), verified against Stata on a simulated selection sample.

MEASURED on StataNow 19.5 (600 rows, weights 1..5, 586 selected, `heckman y x [pw=w], select(selected = x) mle`):

    e(vce)="robust"  e(wtype)="pweight"  e(N)=600  e(ll)=-2538.97956482
    y:x 1.5010745 (0.015863)    y:_cons 1.9399079 (0.090051)
    selected:x .59938979 (0.119851)      selected:_cons .82790232 (0.125954)
    /athrho 2.9072464 (0.566105)         /lnsigma -.00746955 (0.031144)

TWOSTEP IS REFUSED, and correctly so: Stata rejects `heckman ..., twostep [pw=w]` with r(198), whose
message says weights "are not allowed with the two-step option". Reproducing a Stata refusal is the
contract (section 13.8's principle), not a gap in this package.

THREE BUGS FOUND ON THE WAY, each of which produced plausible-looking numbers:

1. The censored rows must be set to NaN before evaluating the likelihood. `self._y` fills them with ZEROS
   so the array stays numeric, and the likelihood branches on `np.isfinite(y)` -- so those zeros make
   EVERY row take the observed branch and the selection term never runs. The log-likelihood came out
   -2696.85 against Stata's -2538.98.

2. The optimisation must start from the SAME two-step construction the unweighted path uses (probit for
   the selection equation, then an augmented regression with the Mills ratio). An OLS guess settled at
   select:Intercept 3.12 against the true .83.

3. NO delta transform on the scale parameters. Stata reports `athrho` and `lnsigma` -- the quantities the
   likelihood is parameterised in -- so their Jacobian is the IDENTITY. Measured proof that my transform
   was wrong: tanh(2.9072464) = 0.994049 and exp(-0.00746955) = 0.992558, exactly what it printed.
"""

import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "y:x": (1.5010745, 0.015863),
    "y:Intercept": (1.9399079, 0.090051),
    "select:x": (0.59938979, 0.119851),
    "select:Intercept": (0.82790232, 0.125954),
    "/athrho": (2.9072464, 0.566105),
    "/lnsigma": (-0.00746955, 0.031144),
}
STATA_LL = -2538.97956482
FORMULA = "y_obs ~ x + select(selected ~ x)"


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    rng = np.random.default_rng(20261201)
    size = 600
    x = rng.uniform(0.0, 10.0, size)
    covariance = np.array([[1.0, 0.6], [0.6, 1.0]])
    shocks = rng.multivariate_normal([0.0, 0.0], covariance, size=size)
    u, e = shocks[:, 0], shocks[:, 1]
    selected = (1.0 + 0.4 * x + u) > 0.0
    outcome = 2.0 + 1.5 * x + e
    return pd.DataFrame(
        {
            "y_obs": np.where(selected, outcome, np.nan),
            "x": x,
            "selected": selected.astype(float),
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
    return ws.Heckman.from_formula(FORMULA, frame, pweight="w").fit(
        method="ml", cov_type="robust", **kwargs
    )


# ---------------------------------------------------------------- the estimates
def test_heckman_pweight_matches_stata(frame) -> None:
    values = _by_name(_fit(frame))
    for name, (target_b, target_se) in STATA.items():
        assert values[name][0] == pytest.approx(target_b, rel=1e-4), name
        assert values[name][1] == pytest.approx(target_se, rel=1e-3), name


def test_heckman_pweight_reproduces_the_log_likelihood(frame) -> None:
    """sum_i w_i lnL_i, no normalisation -- the convention confirmed on logit, mlogit, tobit and friends."""

    assert float(_fit(frame).e["ll"]) == pytest.approx(STATA_LL, abs=1e-6)


def test_heckman_pweight_records_the_robust_vce(frame) -> None:
    fitted = _fit(frame)
    assert str(fitted.e["vce"]) == "robust"
    assert str(fitted.e["wtype"]) == "pweight"
    assert int(fitted.e["N"]) == len(frame)


# ---------------------------------------------------------------- the scale conventions
def test_the_scale_parameters_keep_their_own_scale(frame) -> None:
    """/athrho and /lnsigma are reported AS UNAFFECTED thetas -- no tanh, no exp.

    Pinning this catches the exact bug found here: applying tanh/exp printed 0.994 and 0.9925 instead of
    2.9072 and -0.00747, and the covariance was scaled by the wrong Jacobian at the same time.
    """

    values = _by_name(_fit(frame))
    athrho = values["/athrho"][0]
    lnsigma = values["/lnsigma"][0]
    assert athrho == pytest.approx(2.9072464, rel=1e-4)
    assert lnsigma == pytest.approx(-0.00746955, rel=1e-2)
    # The derived quantities are still available through e(): rho = tanh, sigma = exp.
    fitted = _fit(frame)
    assert float(fitted.e["rho"]) == pytest.approx(float(np.tanh(athrho)), rel=1e-6)
    assert float(fitted.e["sigma"]) == pytest.approx(float(np.exp(lnsigma)), rel=1e-6)


# ---------------------------------------------------------------- the censored rows
def test_the_censored_rows_contribute_through_the_selection_term(frame) -> None:
    """With the censored rows treated as observations, the fit drifts and e(ll) drops by ~157.

    `self._y` fills them with zeros; the likelihood branches on `np.isfinite(y)`, so masking is
    mandatory. This asserts the fit USED the selection term rather than merely being finite.
    """

    fitted = _fit(frame)
    assert int(fitted.e["n_select"]) == int(frame["selected"].sum())
    assert int(fitted.e["n_select"]) < len(frame)
    assert float(fitted.e["ll"]) == pytest.approx(STATA_LL, abs=1.0)


# ---------------------------------------------------------------- refusals
def test_twostep_refuses_pweight(frame) -> None:
    """Stata rejects this with r(198); so must we, rather than silently ignoring the weights."""

    with pytest.raises(ws.ConsistencyError, match="only available with the ML method"):
        ws.Heckman.from_formula(FORMULA, frame, pweight="w").fit(
            method="twostep", cov_type="robust"
        )


def test_a_nonrobust_vce_is_refused_under_pweight(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="always robust"):
        ws.Heckman.from_formula(FORMULA, frame, pweight="w").fit(
            method="ml", cov_type="nonrobust"
        )


def test_an_unknown_pweight_column_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="not in the data"):
        ws.Heckman.from_formula(FORMULA, frame, pweight="nope")


def test_non_positive_pweight_is_refused(frame) -> None:
    bad = frame.copy()
    bad.loc[0, "w"] = 0.0
    with pytest.raises(ws.ConsistencyError, match="strictly positive"):
        ws.Heckman.from_formula(FORMULA, bad, pweight="w")


# ---------------------------------------------------------------- weighting happens
def test_heckman_pweight_differs_from_unweighted(frame) -> None:
    plain = _by_name(ws.Heckman.from_formula(FORMULA, frame).fit(method="ml"))
    weighted = _by_name(_fit(frame))
    assert plain["select:x"][0] != pytest.approx(weighted["select:x"][0], rel=1e-2)
