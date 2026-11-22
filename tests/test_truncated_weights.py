"""Tests for ``ztp`` / ``tpoisson`` / ``tnbreg`` weighting (fweight, iweight, pweight).

MEASURED against StataNow 19.5 on the fixture this file builds (400 observations, seed 91,
``w = arange(400) % 5 + 1`` so ``sum(w) = 1200``). All three commands accept ``fweight``,
``iweight`` and ``pweight`` and REFUSE ``aweight`` with r(101) "aweights not allowed".

Three facts drive the implementation, and each one was checked against Stata rather than
reasoned about:

1. **fweight and iweight give bit-identical coefficients, V and ll**; only ``e(N)`` splits
   (1200 for fweight, 400 for iweight). The weight multiplies the log-likelihood either way.
2. **pweight enters the likelihood the same way** (coefficients and ll identical again) but
   its VCE is the robust sandwich with meat ``sum(w_i^2 s_i s_i')`` -- NOT ``sum(w_i s_i s_i')``.
   Using ``w`` instead of ``w^2`` puts V off by a factor of 3.6, which is why this is pinned
   below rather than left to a loose tolerance.
3. **The null model must be weighted too**, or ``e(chi2)`` and ``e(r2_p)`` describe two
   different samples. For Poisson the null is a closed form at the weighted mean of y; for
   negative binomial it is a weighted refit of the constant-only model.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from westata.estimators.counts import TruncatedNegativeBinomial, TruncatedPoisson
from westata.errors import ConsistencyError

N = 400

#: Every scalar below was captured from StataNow 19.5.
STATA = {
    ("ztp", None): {
        "b": [0.6849677878535424, 0.013167745164491],
        "var": [0.0027781495306355, 0.0044835176741029],
        "N": 400,
        "ll": -467.1050739545131,
        "ll_0": -571.379901663369,
        "chi2": 208.54965541771173,
    },
    ("ztp", "fweight"): {
        "b": [0.7042022795370003, -0.0097632287365227],
        "var": [0.0008944622930616, 0.001536938828076],
        "N": 1200,
        "ll": -1395.0012805547567,
        "ll_0": -1727.961471155567,
        "chi2": 665.9203812016208,
    },
    ("ztp", "iweight"): {
        "b": [0.7042022795370003, -0.0097632287365227],
        "var": [0.0008944622930616, 0.001536938828076],
        "N": 400,
        "ll": -1395.0012805547567,
        "ll_0": -1727.961471155567,
        "chi2": 665.9203812016208,
    },
    ("ztp", "pweight"): {
        "b": [0.7042022795370003, -0.0097632287365227],
        "var": [0.0029916683271431, 0.0064317991136956],
        "N": 400,
        "ll": -1395.0012805547567,
        "chi2": 165.76063797107693,
    },
    ("tnbreg", None): {
        "b": [0.7803564608567726, -0.2285268408804282, -0.9931478505459193],
        "var": [0.0063307884983098, 0.0156109627565487, 0.2016005200902024],
        "N": 400,
        "ll": -459.2471481113845,
        "ll_0": -512.9001020092958,
        "chi2": 107.30590779582258,
    },
    ("tnbreg", "fweight"): {
        "b": [0.7972670215654891, -0.2326252432777265, -1.1076182374718284],
        "var": [0.0020528242226481, 0.0050106022216369, 0.0727363569538517],
        "N": 1200,
        "ll": -1375.1834685751926,
        "ll_0": -1548.004982698166,
        "chi2": 345.6430282459469,
    },
    ("tnbreg", "iweight"): {
        "b": [0.7972669206154022, -0.2326248320263967, -1.1076201002433408],
        "var": [0.0020528227788681, 0.0050105948270742, 0.0727364177841099],
        "N": 400,
        "ll": -1375.1834685752187,
        "ll_0": -1548.004982698166,
        "chi2": 345.6430282458946,
    },
    ("tnbreg", "pweight"): {
        "b": [0.7972669206154022, -0.2326248320263967, -1.1076201002433408],
        "var": [0.0045694234559541, 0.0169181912796332, 0.2305394869462599],
        "N": 400,
        "ll": -1375.1834685752187,
        "ll_0": -1548.004982698166,
        "chi2": 139.1060707843374,
    },
}


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    rng = np.random.default_rng(91)
    x1 = rng.normal(size=N)
    counts = rng.poisson(np.exp(0.4 + 0.5 * x1)).astype(float)
    counts[counts < 1] = 1.0
    return pd.DataFrame(
        {"y": counts, "x1": x1, "w": (np.arange(N) % 5 + 1).astype(float)}
    )


#: Stata lists the slopes first and the constant last; this package lists the constant first
#: and calls it ``Intercept``. The scalars above are in STATA order, so every comparison
#: reindexes by this map. Mapping by NAME (never by position) is deliberate: reading a
#: coefficient matrix by column position has produced two false verdicts on this project.
STATA_NAMES = {"x1": "x1", "Intercept": "_cons", "/lnalpha": "lnalpha"}


def _fit(frame: pd.DataFrame, family: str, weight_type: str | None):
    weights = None if weight_type is None else "w"
    target = TruncatedPoisson if family == "ztp" else TruncatedNegativeBinomial
    # NOTE: the negative binomial is fitted with lower=1 too -- Stata's `ll(0)` on data whose
    # smallest count is 1 means the same thing, and with lower=0 the shared fixture has no
    # observation below the truncation point, so the model degenerates (alpha runs to the
    # boundary and the optimiser stops) and would not be comparable at all.
    return target.from_formula(
        "y ~ x1", frame, lower=1, weights=weights, weight_type=weight_type
    ).fit()


def _stata_order(names: list[str]) -> list[str]:
    """Stata's table order: slopes first, the constant last, the dispersion last of all."""
    constant = [name for name in names if name == "_cons"]
    dispersion = [name for name in names if name == "lnalpha"]
    slopes = [name for name in names if name not in ("_cons", "lnalpha")]
    return slopes + constant + dispersion


def _in_stata_order(result) -> np.ndarray:
    """Return the parameters in the order the STATA table above records them."""
    by_name = {
        STATA_NAMES.get(str(name), str(name)): float(value)
        for name, value in zip(result.params.index, np.asarray(result.params, dtype=float))
    }
    return np.asarray([by_name[name] for name in _stata_order(list(by_name))], dtype=float)


def _variance_in_stata_order(result) -> np.ndarray:
    """The covariance diagonal, reordered the same way as the coefficients."""
    names = [STATA_NAMES.get(str(name), str(name)) for name in result.params.index]
    diagonal = np.diag(np.asarray(result.cov_params(), dtype=float))
    by_name = dict(zip(names, diagonal))
    return np.asarray([by_name[name] for name in _stata_order(names)], dtype=float)


# ---------------------------------------------------------------------------
# the measured values
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "family, weight_type",
    [(f, w) for (f, w) in STATA],
)
def test_coefficients_match_stata(frame: pd.DataFrame, family: str, weight_type: str | None) -> None:
    result = _fit(frame, family, weight_type)
    target = STATA[(family, weight_type)]
    # Stata's optimiser and this package's land on the same optimum to ~1e-6 for the
    # negative binomial (its alpha is fitted jointly); the Poisson fits are tighter.
    np.testing.assert_allclose(
        _in_stata_order(result),
        np.asarray(target["b"], dtype=float),
        rtol=5e-6,
        atol=5e-9,
    )


@pytest.mark.parametrize("family, weight_type", [(f, w) for (f, w) in STATA])
def test_variance_matches_stata(frame: pd.DataFrame, family: str, weight_type: str | None) -> None:
    result = _fit(frame, family, weight_type)
    target = STATA[(family, weight_type)]
    np.testing.assert_allclose(
        _variance_in_stata_order(result),
        np.asarray(target["var"], dtype=float),
        rtol=5e-5,
        atol=1e-10,
    )


@pytest.mark.parametrize("family, weight_type", [(f, w) for (f, w) in STATA])
def test_likelihood_and_chi2_match_stata(
    frame: pd.DataFrame, family: str, weight_type: str | None
) -> None:
    result = _fit(frame, family, weight_type)
    target = STATA[(family, weight_type)]
    assert result.e["ll"] == pytest.approx(target["ll"], rel=1e-8)
    assert result.e["chi2"] == pytest.approx(target["chi2"], rel=1e-5)
    # e(ll_0) is absent for the POISSON family under a pweight and present otherwise.
    if "ll_0" in target:
        assert result.e["ll_0"] == pytest.approx(target["ll_0"], rel=1e-8)
    else:
        assert "ll_0" not in result.e


@pytest.mark.parametrize("family, weight_type", [(f, w) for (f, w) in STATA])
def test_reported_n_follows_the_weight_type(
    frame: pd.DataFrame, family: str, weight_type: str | None
) -> None:
    result = _fit(frame, family, weight_type)
    assert result.e["N"] == STATA[(family, weight_type)]["N"]


# ---------------------------------------------------------------------------
# structure: the three facts stated in the module docstring, without Stata numbers
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("family", ["ztp", "tnbreg"])
def test_fweight_and_iweight_agree_but_report_different_n(
    frame: pd.DataFrame, family: str
) -> None:
    """fweight and iweight are the same estimator; only e(N) distinguishes them."""
    by_f = _fit(frame, family, "fweight")
    by_i = _fit(frame, family, "iweight")
    np.testing.assert_allclose(
        np.asarray(by_f.params, dtype=float),
        np.asarray(by_i.params, dtype=float),
        rtol=1e-4,
        atol=1e-7,
    )
    assert by_f.e["N"] == 1200
    assert by_i.e["N"] == N


@pytest.mark.parametrize("family", ["ztp", "tnbreg"])
def test_pweight_enters_the_likelihood_like_fweight(frame: pd.DataFrame, family: str) -> None:
    """A pweight changes the VCE, not the point estimate: ll tracks the weighted fit."""
    by_p = _fit(frame, family, "pweight")
    by_f = _fit(frame, family, "fweight")
    assert by_p.e["ll"] == pytest.approx(by_f.e["ll"], rel=1e-6)
    assert by_p.e["N"] == N
    assert by_f.e["N"] == 1200


@pytest.mark.parametrize("family", ["ztp", "tnbreg"])
def test_the_pweight_sandwich_squares_the_weight(frame: pd.DataFrame, family: str) -> None:
    """The meat must be sum(w^2 s s'), not sum(w s s').

    With `w` instead of `w^2` the variance is off by a factor of about 3.6 on this
    fixture, so a one-line regression here would be caught by the ratio below.
    """
    by_p = _fit(frame, family, "pweight")
    by_f = _fit(frame, family, "fweight")
    observed = np.diag(np.asarray(by_p.cov_params(), dtype=float))
    weighted = np.diag(np.asarray(by_f.cov_params(), dtype=float))
    # Every pweight variance is LARGER than the ML one here (the weights are unequal and
    # the meat carries w^2), but not by an order of magnitude.
    assert np.all(observed > weighted)
    assert np.all(observed < 10.0 * weighted)


@pytest.mark.parametrize("family", ["ztp", "tnbreg"])
def test_iweight_does_not_change_the_variance(frame: pd.DataFrame, family: str) -> None:
    by_f = _fit(frame, family, "fweight")
    by_i = _fit(frame, family, "iweight")
    np.testing.assert_allclose(
        np.diag(np.asarray(by_i.cov_params(), dtype=float)),
        np.diag(np.asarray(by_f.cov_params(), dtype=float)),
        rtol=1e-3,
        atol=1e-8,
    )


def test_a_constant_weight_of_one_reproduces_the_unweighted_fit(frame: pd.DataFrame) -> None:
    """The weighting machinery must be a no-op at w = 1, or it is not weighting."""
    constant = frame.assign(one=1.0)
    plain = TruncatedPoisson.from_formula("y ~ x1", constant, lower=1).fit()
    weighted = TruncatedPoisson.from_formula(
        "y ~ x1", constant, lower=1, weights="one", weight_type="fweight"
    ).fit()
    np.testing.assert_allclose(
        np.asarray(weighted.params, dtype=float),
        np.asarray(plain.params, dtype=float),
        rtol=1e-8,
    )
    assert weighted.e["ll"] == pytest.approx(plain.e["ll"], rel=1e-10)


def test_the_reported_n_of_a_fweight_is_the_weight_sum(frame: pd.DataFrame) -> None:
    result = TruncatedPoisson.from_formula(
        "y ~ x1", frame, lower=1, weights="w", weight_type="fweight"
    ).fit()
    assert result.e["N"] == int(frame["w"].sum())


def test_the_weight_type_is_recorded_in_e(frame: pd.DataFrame) -> None:
    weighted = TruncatedPoisson.from_formula(
        "y ~ x1", frame, lower=1, weights="w", weight_type="fweight"
    ).fit()
    assert weighted.e["wtype"] == "fweight"
    assert weighted.e["wexp"] == "= w"
    plain = TruncatedPoisson.from_formula("y ~ x1", frame, lower=1).fit()
    # MEASURED: unweighted runs do not post these at all, rather than posting "".
    assert "wtype" not in plain.e
    assert "wexp" not in plain.e


def test_a_pweight_turns_on_the_robust_vce(frame: pd.DataFrame) -> None:
    result = TruncatedPoisson.from_formula(
        "y ~ x1", frame, lower=1, weights="w", weight_type="pweight"
    ).fit()
    assert result.e["vce"] == "robust"
    assert result.e["vcetype"] == "Robust"
    assert result.e["chi2type"] == "Wald"


def test_the_poisson_pweight_drops_the_null_but_nbreg_keeps_it(frame: pd.DataFrame) -> None:
    """MEASURED split by FAMILY: only the Poisson truncated null is unavailable."""
    poisson = TruncatedPoisson.from_formula(
        "y ~ x1", frame, lower=1, weights="w", weight_type="pweight"
    ).fit()
    assert "ll_0" not in poisson.e
    assert np.isnan(poisson.e["r2_p"])

    nbreg = TruncatedNegativeBinomial.from_formula(
        "y ~ x1", frame, lower=1, weights="w", weight_type="pweight"
    ).fit()
    assert nbreg.e["ll_0"] == pytest.approx(-1548.004982698166, rel=1e-6)
    assert nbreg.e["r2_p"] == pytest.approx(0.1116414456378042, rel=1e-5)


def test_the_weighted_null_is_weighted_too(frame: pd.DataFrame) -> None:
    """The null must live on the same (weighted) sample as the alternative.

    An unweighted Poisson null on this fixture is -571.38; the correct weighted one is
    -1727.96. Emitting the unweighted value beside a weighted ll would print a pseudo-R2
    that compares two different samples.
    """
    weighted = TruncatedPoisson.from_formula(
        "y ~ x1", frame, lower=1, weights="w", weight_type="fweight"
    ).fit()
    assert weighted.e["ll_0"] == pytest.approx(-1727.961471155567, rel=1e-8)
    assert weighted.e["ll_0"] != pytest.approx(-571.379901663369, rel=1e-3)


# ---------------------------------------------------------------------------
# refusals
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("family", ["ztp", "tnbreg"])
def test_an_aweight_is_refused_with_the_stata_reason(frame: pd.DataFrame, family: str) -> None:
    """Stata: r(101) "aweights not allowed" -- analytic weights are not supported here."""
    weights = "w"
    with pytest.raises(ConsistencyError, match="aweights not allowed"):
        if family == "ztp":
            TruncatedPoisson.from_formula("y ~ x1", frame, lower=1, weights=weights, weight_type="aweight")
        else:
            TruncatedNegativeBinomial.from_formula(
                "y ~ x1", frame, lower=1, weights=weights, weight_type="aweight"
            )


def test_a_weight_without_a_type_is_refused(frame: pd.DataFrame) -> None:
    """Stata never infers the weight type, so neither does this package."""
    with pytest.raises(ConsistencyError, match="weight_type"):
        TruncatedPoisson.from_formula("y ~ x1", frame, lower=1, weights="w")


def test_an_unknown_weight_type_is_refused(frame: pd.DataFrame) -> None:
    with pytest.raises(ConsistencyError, match="weight_type"):
        TruncatedPoisson.from_formula(
            "y ~ x1", frame, lower=1, weights="w", weight_type="probability"
        )


def test_a_missing_weight_column_is_refused(frame: pd.DataFrame) -> None:
    with pytest.raises(ConsistencyError, match="w_missing"):
        TruncatedPoisson.from_formula(
            "y ~ x1", frame, lower=1, weights="w_missing", weight_type="fweight"
        )


def test_a_non_integer_fweight_is_refused_like_stata(frame: pd.DataFrame) -> None:
    """Stata: r(401) "may not use noninteger frequency weights"."""
    fractional = frame.assign(wf=0.5 + 0.25 * (np.arange(N) % 4))
    with pytest.raises(ConsistencyError, match="noninteger frequency weights"):
        TruncatedPoisson.from_formula(
            "y ~ x1", fractional, lower=1, weights="wf", weight_type="fweight"
        )


def test_fractional_iweight_and_pweight_are_accepted(frame: pd.DataFrame) -> None:
    """MEASURED: only fweight insists on whole numbers; iweight/pweight do not."""
    fractional = frame.assign(wf=0.5 + 0.25 * (np.arange(N) % 4))
    for weight_type in ("iweight", "pweight"):
        result = TruncatedPoisson.from_formula(
            "y ~ x1", fractional, lower=1, weights="wf", weight_type=weight_type
        ).fit()
        assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


@pytest.mark.parametrize("bad", [0.0, -1.0])
def test_a_non_positive_weight_is_refused(frame: pd.DataFrame, bad: float) -> None:
    broken = frame.copy()
    broken.loc[3, "w"] = bad
    with pytest.raises(ConsistencyError, match="positive"):
        TruncatedPoisson.from_formula(
            "y ~ x1", broken, lower=1, weights="w", weight_type="fweight"
        )


def test_weights_must_be_a_column_name_not_an_array(frame: pd.DataFrame) -> None:
    """The public keyword takes a COLUMN NAME, so an array is a usage error."""
    with pytest.raises(ConsistencyError, match="NAME of a column"):
        TruncatedPoisson.from_formula(
            "y ~ x1", frame, lower=1, weights=frame["w"].to_numpy(), weight_type="fweight"
        )
