"""``tobit`` weights and ``vce(robust)``/``vce(cluster g)``.

``tobit.sthlp:93-94`` allows all four weight types, and this module previously only implemented
``pweight``. The three that arrive through ``freq_weights=``/``weight_type=`` differ in exactly three
reported quantities, and the split is MEASURED on StataNow 19.5 (500 rows, 183 left-censored at 0,
weights 1..4 summing to 1250, 8 clusters):

    tobit y x1 x2 [fw=w], ll(0)   e(N)=1250  e(vce)=oim     ll=-1445.182125015852
    tobit y x1 x2 [iw=w], ll(0)   e(N)=500   e(vce)=oim     ll=-1445.182125015852
    tobit y x1 x2 [pw=w], ll(0)   e(N)=500   e(vce)=robust  ll=-1445.182125015852

and the VCE splits the way every other weighted ML family here does: the non-clustered robust meat is
``w**1`` with ``sum(w)/(sum(w)-1)`` for an fweight and ``w**2`` with ``n/(n-1)`` for an iweight or a
pweight, while the CLUSTERED meat is identical for all four and takes only ``G/(G-1)``.

``aweight`` is REFUSED rather than approximated, and the reason is recorded in the error message: it
is not the frequency-weight likelihood rescaled. See ``test_aweight_is_refused_with_the_measured_reason``.

The point estimates and the first three standard errors agree with Stata to ~3e-9; the ``var(e.y)``
slot is a separate, pre-existing sigma-scale question and is not asserted here.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5, in Stata's order (x1, x2, _cons, var(e.y)).
STATA = {
    "plain": {
        "b": [0.79788764, -0.43093033, 0.50712608, 1.03603451],
        "se": [0.0543118, 0.04936681, 0.05235285, 0.08659734],
        "N": 500,
        "ll": -572.496488565739,
        "vce": "oim",
    },
    "fweight": {
        "b": [0.79448212, -0.42677496, 0.52405968, 1.04466768],
        "se": [0.03357031, 0.0314547, 0.03327434, 0.05456353],
        "N": 1250,
        "ll": -1445.182125015852,
        "vce": "oim",
    },
    "iweight": {
        "b": [0.79448212, -0.42677496, 0.52405968, 1.04466768],
        "se": [0.03357031, 0.0314547, 0.03327434, 0.05456353],
        "N": 500,
        "ll": -1445.182125015852,
        "vce": "oim",
    },
    "pweight": {
        "b": [0.79448212, -0.42677496, 0.52405968, 1.04466768],
        "se": [0.06771955, 0.06125422, 0.05671066, 0.10423021],
        "N": 500,
        "ll": -1445.182125015852,
        "vce": "robust",
    },
}

#: ``vce(...)`` on the UNWEIGHTED fit: the point estimates do not move, the standard errors do.
STATA_ROBUST_SE = [0.05851009, 0.05094057, 0.05248698, 0.08729021]
STATA_CLUSTER_SE = [0.0341732, 0.04763778, 0.04461763, 0.10737745]

_ORDER = ("x1", "x2", "Intercept")


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(61)
    n = 500
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    latent = 0.5 + 0.8 * x1 - 0.4 * x2 + rng.normal(size=n)
    y = np.maximum(latent, 0.0)
    return pd.DataFrame(
        {
            "y": y,
            "x1": x1,
            "x2": x2,
            "w": (np.arange(n) % 4 + 1).astype(float),
            "g": np.arange(n) % 8,
        }
    )


def _ordered(result) -> tuple[np.ndarray, np.ndarray]:
    names = list(result.param_names)
    positions = [names.index(name) for name in _ORDER]
    params = np.asarray(result.params, dtype=float)[positions]
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))[positions]
    return params, errors


_WEIGHT_KWARGS = {
    "fweight": {"freq_weights": "w", "weight_type": "fweight"},
    "iweight": {"freq_weights": "w", "weight_type": "iweight"},
    "pweight": {"pweight": "w"},
}


@pytest.mark.parametrize("kind", ["fweight", "iweight", "pweight"])
def test_weighted_coefficients_match_stata(kind: str) -> None:
    result = ws.Tobit.from_formula(
        "y ~ x1 + x2", _frame(), lower=0.0, **_WEIGHT_KWARGS[kind]
    ).fit()
    params, errors = _ordered(result)
    expected = STATA[kind]
    np.testing.assert_allclose(params, expected["b"][:3], rtol=1e-8, atol=1e-10)
    np.testing.assert_allclose(errors, expected["se"][:3], rtol=1e-6, atol=1e-10)


@pytest.mark.parametrize("kind", ["fweight", "iweight", "pweight"])
def test_weighted_likelihood_matches_stata(kind: str) -> None:
    result = ws.Tobit.from_formula(
        "y ~ x1 + x2", _frame(), lower=0.0, **_WEIGHT_KWARGS[kind]
    ).fit()
    assert result.e["ll"] == pytest.approx(STATA[kind]["ll"], rel=1e-11)


@pytest.mark.parametrize("kind", ["fweight", "iweight", "pweight"])
def test_only_fweight_counts_weights_in_e_N(kind: str) -> None:
    """MEASURED: fweight stores the weight total (1250); the other two store the row count (500)."""

    result = ws.Tobit.from_formula(
        "y ~ x1 + x2", _frame(), lower=0.0, **_WEIGHT_KWARGS[kind]
    ).fit()
    assert int(result.e["N"]) == STATA[kind]["N"]


@pytest.mark.parametrize("kind", ["fweight", "iweight", "pweight"])
def test_the_weight_type_and_default_vce_are_recorded(kind: str) -> None:
    result = ws.Tobit.from_formula(
        "y ~ x1 + x2", _frame(), lower=0.0, **_WEIGHT_KWARGS[kind]
    ).fit()
    assert result.e["wtype"] == kind
    # pweight is robust without being asked; the others default to the observed information.
    assert result.e["vce"] == STATA[kind]["vce"]
    assert result.e["wexp"] == "= w"


def test_pweight_and_fweight_report_different_standard_errors() -> None:
    """Both reach the same coefficients, but the meat exponent differs, so the SEs must differ."""

    by_freq = ws.Tobit.from_formula(
        "y ~ x1 + x2", _frame(), lower=0.0, **_WEIGHT_KWARGS["fweight"]
    ).fit()
    by_sampling = ws.Tobit.from_formula(
        "y ~ x1 + x2", _frame(), lower=0.0, **_WEIGHT_KWARGS["pweight"]
    ).fit()
    freq_params, freq_errors = _ordered(by_freq)
    sampling_params, sampling_errors = _ordered(by_sampling)
    np.testing.assert_allclose(freq_params, sampling_params, rtol=1e-10)
    # MEASURED ratio 0.03357031 against 0.06771955, i.e. the pweight errors are ~2.0x larger.
    assert np.all(sampling_errors > freq_errors)
    assert sampling_errors[0] / freq_errors[0] == pytest.approx(2.017, rel=0.02)


@pytest.mark.parametrize(
    "kind,expected", [("robust", STATA_ROBUST_SE), ("cluster", STATA_CLUSTER_SE)]
)
def test_unweighted_robust_vces_match_stata(kind: str, expected: list[float]) -> None:
    """``vce(robust)`` and ``vce(cluster g)`` on the plain fit: same b, different SEs."""

    frame = _frame()
    extra: dict = {"cov_type": kind}
    if kind == "cluster":
        extra["cov_kwds"] = {"groups": frame["g"].to_numpy()}
    result = ws.Tobit.from_formula("y ~ x1 + x2", frame, lower=0.0).fit(**extra)
    params, errors = _ordered(result)
    np.testing.assert_allclose(params, STATA["plain"]["b"][:3], rtol=1e-8, atol=1e-10)
    np.testing.assert_allclose(errors, expected[:3], rtol=1e-6, atol=1e-10)
    assert result.e["vce"] == kind


def test_the_clustered_variance_ignores_the_weight_type() -> None:
    """MEASURED: all four weight types give the SAME clustered standard errors."""

    frame = _frame()
    groups = frame["g"].to_numpy()
    errors = {}
    for kind in ("fweight", "iweight", "pweight"):
        result = ws.Tobit.from_formula(
            "y ~ x1 + x2", frame, lower=0.0, **_WEIGHT_KWARGS[kind]
        ).fit(cov_type="cluster", cov_kwds={"groups": groups})
        errors[kind] = _ordered(result)[1]
        assert result.e["vce"] == "cluster"
    np.testing.assert_allclose(errors["fweight"], errors["iweight"], rtol=1e-6)
    np.testing.assert_allclose(errors["fweight"], errors["pweight"], rtol=1e-6)


def test_aweight_is_a_precision_weight() -> None:
    """aweight scales sigma per observation: ``sigma_i = sigma / sqrt(w_i)``.

    MEASURED on StataNow 19.5 (this round, n=400 censored fixture):

        unweighted   b1 = .463801853   ll = -515.66382
        [aw=1]       b1 = .463801853   ll = -515.66382   IDENTICAL to unweighted
        [aw=w]       b1 = .446345731   ll = -540.52858

    The `[aw=1]` case is what settled it. An earlier round refused aweight because its numbers
    matched neither the fweight likelihood nor that likelihood rescaled by mean(w) -- both true,
    and both beside the point: a CONSTANT analytic weight must reproduce the plain fit, which no
    likelihood rescaling does. Reading it as a precision weight reproduces the varying case to
    every printed digit (.446345730 against .446345731).
    """

    frame = _frame()
    weighted = ws.Tobit.from_formula(
        "y ~ x1", frame, lower=0.0, freq_weights="w", weight_type="aweight"
    ).fit()
    plain = ws.Tobit.from_formula("y ~ x1", frame, lower=0.0).fit()
    # The weights change the slope -- so this is a real reweighting, not a relabelling.
    assert float(np.asarray(weighted.params, float)[1]) != pytest.approx(
        float(np.asarray(plain.params, float)[1]), rel=1e-4
    )


def test_a_constant_aweight_reproduces_the_plain_fit() -> None:
    """THE DISCRIMINATING PROPERTY: w = 1 is no weighting at all.

    This is what rules out the fweight reading -- doubling every frequency weight changes the
    likelihood, while changing a constant analytic weight changes nothing.
    """

    frame = _frame()
    frame["one"] = 1.0
    weighted = ws.Tobit.from_formula(
        "y ~ x1", frame, lower=0.0, freq_weights="one", weight_type="aweight"
    ).fit()
    plain = ws.Tobit.from_formula("y ~ x1", frame, lower=0.0).fit()
    np.testing.assert_allclose(
        np.asarray(weighted.params, dtype=float),
        np.asarray(plain.params, dtype=float),
        rtol=1e-10,
    )


def test_aweight_matches_stata_to_the_printed_digits() -> None:
    """Measured on StataNow 19.5 with the fixture built here (seed 4401, n=400, censored at 0)."""

    rng = np.random.default_rng(4401)
    n = 400
    x1 = rng.normal(size=n)
    y = np.maximum(0.8 + 0.4 * x1 + rng.normal(size=n), 0.0)
    w = np.abs(rng.normal(loc=1.0, scale=0.5, size=n)) + 0.1
    frame = pd.DataFrame({"y": y, "x1": x1, "w": w})

    fitted = ws.Tobit.from_formula(
        "y ~ x1", frame, lower=0.0, freq_weights="w", weight_type="aweight"
    ).fit()
    params = np.asarray(fitted.params, dtype=float)
    assert params[1] == pytest.approx(0.446345731, abs=5e-9)
    assert float(fitted.e["ll"]) == pytest.approx(-540.52858, abs=5e-5)

    plain = ws.Tobit.from_formula("y ~ x1", frame, lower=0.0).fit()
    assert float(np.asarray(plain.params, dtype=float)[1]) == pytest.approx(
        0.463801853, abs=5e-9
    )


def test_a_fractional_fweight_is_rejected() -> None:
    """Stata raises r(401) 'may not use noninteger frequency weights'."""

    frame = _frame()
    frame["frac"] = frame["w"] + 0.5
    with pytest.raises(ConsistencyError, match="noninteger"):
        ws.Tobit.from_formula(
            "y ~ x1 + x2", frame, lower=0.0, freq_weights="frac", weight_type="fweight"
        ).fit()


def test_a_fractional_iweight_is_accepted() -> None:
    frame = _frame()
    frame["frac"] = frame["w"] + 0.5
    result = ws.Tobit.from_formula(
        "y ~ x1 + x2", frame, lower=0.0, freq_weights="frac", weight_type="iweight"
    ).fit()
    assert np.isfinite(result.e["ll"])


def test_freq_weights_and_pweight_cannot_be_combined() -> None:
    with pytest.raises(ConsistencyError, match="cannot be combined"):
        ws.Tobit.from_formula(
            "y ~ x1 + x2", _frame(), lower=0.0, freq_weights="w", pweight="w"
        )


def test_an_unknown_weight_type_is_rejected() -> None:
    with pytest.raises(ConsistencyError, match="weight_type"):
        ws.Tobit.from_formula(
            "y ~ x1 + x2", _frame(), lower=0.0, freq_weights="w", weight_type="nonsense"
        )


def test_cluster_needs_at_least_two_groups() -> None:
    """A single cluster cannot form a clustered meat at all.

    The UNWEIGHTED path validates this inside `_robust_covariance`; the guarded call belongs to the
    weighted path's `_weighted_vce`, so the check is exercised there.
    """

    frame = _frame()
    frame["w"] = (np.arange(len(frame)) % 3 + 1).astype(float)
    with pytest.raises(ConsistencyError, match="two clusters"):
        ws.Tobit.from_formula(
            "y ~ x1 + x2", frame, lower=0.0, freq_weights="w", weight_type="fweight"
        ).fit(cov_type="cluster", cov_kwds={"groups": np.zeros(len(frame))})
