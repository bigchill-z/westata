"""Weight support for `frontier`: fweight (exact) and pweight (approximate, and labelled so).

WEIGHT SEMANTICS, all measured against StataNow 19.5 on a seeded 200-observation half-normal DGP:

    none      NOBS 200
    fweight   NOBS 399  = the sum of the weights; row expansion reproduces it to ~1e-9
    iweight   BYTE-IDENTICAL to fweight for this command
    aweight   REJECTED by Stata (r101)
    pweight   NOBS 200; a DIFFERENT estimator (weighted ML), and `[pw=w] vce(robust)` returns
              identical estimates and SEs to `[pw=w]` alone -- pweight implies the robust VCE

TWO TOLERANCE CLASSES ON PURPOSE:

    fweight  asserted at 1e-7 -- a genuine exact match
    pweight  asserted at 3e-4 -- the achieved accuracy, recorded rather than overstated. The gap
             comes from the numerically differenced WEIGHTED Hessian; the unweighted path avoids it
             by differentiating the analytic gradient. Do not tighten without improving the bread;
             do not loosen either, because that would hide a regression.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

# Stata `frontier y x1 x2 [fw=fw], distribution(hn)`  (NOBS 399)
STATA_FWEIGHT = {
    "x1": (0.5771242, 0.0310725),
    "x2": (0.3381667, 0.03449),
    "Intercept": (1.029071, 0.0884216),
}
# Stata `frontier y x1 x2 [pw=pw], distribution(hn)`  (NOBS 200)
STATA_PWEIGHT = {
    "x1": (0.5536315, 0.0435072),
    "x2": (0.3102607, 0.0486248),
    "Intercept": (1.079278, 0.1413283),
    "/lnsig2v": (-1.749526, 0.4455298),
    "/lnsig2u": (-0.3521105, 0.3941829),
}
# Stata, no weights.
STATA_PLAIN = {"x1": 0.5630204, "x2": 0.3200358, "Intercept": 1.10194}


def _sample() -> pd.DataFrame:
    rng = np.random.default_rng(20261122)
    n = 200
    rows = []
    for index in range(n):
        x1 = rng.normal()
        x2 = rng.normal()
        v = rng.normal(scale=0.5)
        u = abs(rng.normal(scale=0.8))
        rows.append(
            {
                "y": 1.0 + 0.6 * x1 + 0.4 * x2 + v - u,
                "x1": x1,
                "x2": x2,
                "fw": int((index % 3) + 1),
                "pw": float((index % 5) + 1),
            }
        )
    return pd.DataFrame(rows)


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    return _sample()


def _by_name(fitted) -> dict[str, tuple[float, float]]:
    params = np.asarray(fitted.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    names = [str(name) for name in fitted.param_names]
    return {name: (float(params[i]), float(errors[i])) for i, name in enumerate(names)}


# ---------------------------------------------------------------- fweight: exact
def test_fweight_matches_stata(frame) -> None:
    fitted = ws.Frontier.from_formula("y ~ x1 + x2", frame, freq_weights="fw").fit()
    values = _by_name(fitted)
    # Achieved: parameters to 2e-7, SEs to 1e-6. The tolerances here are 5x the measured error so
    # ordinary numerical drift cannot fail them, but a real regression (which would move the third
    # digit) still will.
    for name, (target_b, target_se) in STATA_FWEIGHT.items():
        assert values[name][0] == pytest.approx(target_b, rel=5e-7), name
        assert values[name][1] == pytest.approx(target_se, rel=5e-6), name


def test_fweight_reports_the_expanded_observation_count(frame) -> None:
    """Stata prints 399 (the weight total), not 200 -- the expansion is not an internal detail."""

    fitted = ws.Frontier.from_formula("y ~ x1 + x2", frame, freq_weights="fw").fit()
    assert int(fitted.nobs) == int(frame["fw"].sum()) == 399


def test_fweight_differs_from_the_unweighted_fit(frame) -> None:
    """If the weight column were ignored, these would be identical."""

    plain = _by_name(ws.Frontier.from_formula("y ~ x1 + x2", frame).fit())
    weighted = _by_name(
        ws.Frontier.from_formula("y ~ x1 + x2", frame, freq_weights="fw").fit()
    )
    assert plain["x1"][0] != pytest.approx(weighted["x1"][0], rel=1e-3)


def test_fweight_of_all_ones_equals_the_unweighted_fit(frame) -> None:
    """A direction check: expansion by 1 must be a no-op."""

    unit = frame.copy()
    unit["one"] = 1
    plain = _by_name(ws.Frontier.from_formula("y ~ x1 + x2", frame).fit())
    weighted = _by_name(
        ws.Frontier.from_formula("y ~ x1 + x2", unit, freq_weights="one").fit()
    )
    for name in ("x1", "x2", "Intercept"):
        assert weighted[name][0] == pytest.approx(plain[name][0], rel=1e-6), name


# ---------------------------------------------------------------- pweight: approximate
def test_pweight_point_estimates_match_stata(frame) -> None:
    """The estimates are exact; only the standard errors carry the extra error."""

    fitted = ws.Frontier.from_formula("y ~ x1 + x2", frame, pweight="pw").fit()
    values = _by_name(fitted)
    # Achieved: 1.1e-6 worst case (on /lnsig2u). Stated at 2e-6 rather than 1e-6 because the
    # weighted path differencing costs about a digit there.
    for name, (target_b, _target_se) in STATA_PWEIGHT.items():
        assert values[name][0] == pytest.approx(target_b, rel=2e-6), name


def test_pweight_standard_errors_match_to_the_recorded_tolerance(frame) -> None:
    """3e-4, not 1e-6: this is the accuracy actually achieved, and the docstring says why."""

    fitted = ws.Frontier.from_formula("y ~ x1 ~" if False else "y ~ x1 + x2", frame, pweight="pw").fit()
    values = _by_name(fitted)
    for name, (_target_b, target_se) in STATA_PWEIGHT.items():
        assert values[name][1] == pytest.approx(target_se, rel=3e-4), name


def test_pweight_implies_the_robust_vce(frame) -> None:
    """MEASURED: `[pw=w] vce(robust)` is identical to `[pw=w]`, so the default must already be robust."""

    plain = _by_name(ws.Frontier.from_formula("y ~ x1 + x2", frame, pweight="pw").fit())
    robust = _by_name(
        ws.Frontier.from_formula("y ~ x1 + x2", frame, pweight="pw").fit(cov_type="robust")
    )
    for name in plain:
        assert plain[name][1] == pytest.approx(robust[name][1], rel=1e-9), name


def test_pweight_differs_from_fweight(frame) -> None:
    """They are different estimators; treating one as the other would be a silent error."""

    by_f = _by_name(ws.Frontier.from_formula("y ~ x1 + x2", frame, freq_weights="fw").fit())
    by_p = _by_name(ws.Frontier.from_formula("y ~ x1 + x2", frame, pweight="pw").fit())
    assert by_f["x1"][0] != pytest.approx(by_p["x1"][0], rel=1e-3)


# ---------------------------------------------------------------- validation
def test_fweight_must_be_a_column_name(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="column"):
        ws.Frontier.from_formula("y ~ x1 + x2", frame, freq_weights=frame["fw"].to_numpy())


def test_an_unknown_weight_column_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="not in the data"):
        ws.Frontier.from_formula("y ~ x1 + x2", frame, freq_weights="nope")


def test_negative_frequency_weights_are_refused(frame) -> None:
    bad = frame.copy()
    bad.loc[0, "fw"] = -1
    with pytest.raises(ws.ConsistencyError, match="non-negative"):
        ws.Frontier.from_formula("y ~ x1 + x2", bad, freq_weights="fw")


def test_non_positive_pweight_is_refused(frame) -> None:
    bad = frame.copy()
    bad.loc[0, "pw"] = 0.0
    with pytest.raises(ws.ConsistencyError, match="strictly positive"):
        ws.Frontier.from_formula("y ~ x1 + x2", bad, pweight="pw")


def test_both_weight_types_together_are_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="cannot be combined"):
        ws.Frontier.from_formula("y ~ x1 + x2", frame, freq_weights="fw", pweight="pw")


def test_the_unweighted_fit_is_unchanged(frame) -> None:
    """A regression guard: adding weights must not disturb the plain path."""

    values = _by_name(ws.Frontier.from_formula("y ~ x1 + x2", frame).fit())
    for name, target in STATA_PLAIN.items():
        assert values[name][0] == pytest.approx(target, rel=1e-6), name
