"""NB1's ``vce(robust)`` and ``vce(cluster)`` -- the audit's "complete absence" gap.

``docs/OPTION_COVERAGE_AUDIT.md`` section 2 listed ``NegativeBinomialNB1`` (Stata
``nbreg, dispersion(constant)``) among the ten commands that accepted only ``nonrobust``; it refused the
others with

    ValueError: nbreg (dispersion(constant)): only cov_type='nonrobust' is implemented

THE FORMULA, the same one ``tobit`` uses:

    robust   V = A^-1 (sum_i s_i s_i')  A^-1 * n/(n-1)
    cluster  V = A^-1 (sum_g S_g S_g')  A^-1 * G/(G-1)

with A = -Hessian at the optimum and s_i the PER-OBSERVATION score.

THE FACTORS WERE MEASURED, NOT ASSUMED. On the sample below (n = 600, 7 clusters) the scalar each
Stata SE implies is read back out of the sandwich built at Stata's own estimates:

* robust:  1.00166811, 1.00166783, 1.00167128, 1.00166902 -- all ``n/(n-1) = 1.00166945``;
  ``n/(n-k) = 1.006712`` is 0.5% out and no factor is 0.17% out.
* cluster: 1.16666698, 1.16666805, 1.16666651, 1.16666657 -- all ``G/(G-1) = 7/6 = 1.16666667``,
  and NO additional ``n/(n-1)``; carrying one overshoots by 0.17%.

THE REFERENCE NUMBERS come from a live StataNow 19.5 session and are quoted at the 15 significant
digits ``display %21.15f`` printed. The sample is generated from a fixed seed rather than shipped as a
CSV, exactly as ``test_nb1.py`` does, so the distribution of the counts is identical everywhere.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.discrete import (
    _nb1_loglike,
    _nb1_per_observation_score,
    _nb1_score,
)


def _sample(seed: int = 20261024, n: int = 600) -> pd.DataFrame:
    """The sample the reference numbers were captured on, with seven clusters."""

    rng = np.random.default_rng(seed)
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    rng.integers(0, 3, size=n)
    rng.integers(0, 10, size=n)
    rng.binomial(1, 1 / (1 + np.exp(-(0.4 + 0.7 * x1 - 0.5 * x2))), size=n)
    mu = np.exp(0.3 + 0.5 * x1 - 0.3 * x2)
    rng.poisson(mu)
    size_parameter = 2.0
    y = rng.negative_binomial(
        size_parameter, size_parameter / (size_parameter + mu), size=n
    ).astype(float)
    frame = pd.DataFrame({"y_nb": y, "x1": x1, "x2": x2})
    frame["g"] = (frame.index % 7) + 1
    return frame


# Stata: nbreg y_nb x1 x2, dispersion(constant)
# Our parameter order is [Intercept, x1, x2, /lndelta]; Stata's printed order is
# [x1, x2, _cons, /lndelta], so the vectors below carry a REORDER constant rather than the
# model handing back a different order than every other family.
_STATA_ORDER = [1, 2, 0, 3]

STATA_COEFFICIENTS = np.array(
    [
        0.552455940515687,
        -0.213502873215719,
        0.261966453376714,
        -0.203706820994002,
    ]
)

# One entry per vce(): the full standard-error vector, in Stata's printed order.
STATA_STANDARD_ERRORS = {
    "nonrobust": np.array(
        [
            0.044217201944317,
            0.045040525323081,
            0.050691245998409,
            0.161419729137506,
        ]
    ),
    "robust": np.array(
        [
            0.047140531621813,
            0.046348537425770,
            0.048005756177577,
            0.160330734297026,
        ]
    ),
    "cluster": np.array(
        [
            0.047197293618710,
            0.042622974791355,
            0.028080801858186,
            0.213611708649032,
        ]
    ),
}

# Stata: "LR chi2(2) = 147.181658", "Wald chi2(2) = 150.437458" and "Wald chi2(2) = 147.768861".
STATA_MODEL_TEST = {
    "nonrobust": ("LR", 147.181657570935613),
    "robust": ("Wald", 150.437457931320495),
    "cluster": ("Wald", 147.768861439326457),
}

# Stata: e(ll) = -936.9465087153782 under all three vces; e(vce)/e(vcetype) per the help file.
STATA_LOG_LIKELIHOOD = -936.9465087153782
STATA_VCE_MACROS = {
    "nonrobust": ("oim", ""),
    "robust": ("robust", "Robust"),
    "cluster": ("cluster", "Robust"),
}


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    return _sample()


def _fit(frame: pd.DataFrame, cov_type: str | None, **kwargs):
    return ws.NegativeBinomialNB1.from_formula("y_nb ~ x1 + x2", frame).fit(
        cov_type=cov_type, **kwargs
    )


def _groups(frame: pd.DataFrame) -> dict:
    return {"cov_kwds": {"groups": frame["g"].to_numpy()}}


def _raw_sandwich_standard_errors(
    frame: pd.DataFrame, *, cluster: bool = False
) -> np.ndarray:
    """The sandwich with NO small-sample factor, from the model's own score/information pieces.

    Deliberately rebuilt here rather than read off ``results.cov_params()``: comparing the class's
    output with the class's output would prove nothing about the factor.
    """

    from westata.estimators.discrete import _nb1_information

    X = np.column_stack(
        [np.ones(len(frame)), frame["x1"].to_numpy(), frame["x2"].to_numpy()]
    )
    y = frame["y_nb"].to_numpy(dtype=float)
    theta = np.asarray(_fit(frame, None).params, dtype=float)

    scores = _nb1_per_observation_score(theta, y, X)
    bread = np.linalg.inv(_nb1_information(theta, y, X))
    if cluster:
        meat = np.zeros((theta.size, theta.size))
        for value in np.unique(frame["g"].to_numpy()):
            block = scores[frame["g"].to_numpy() == value].sum(axis=0)
            meat += np.outer(block, block)
    else:
        meat = scores.T @ scores
    return np.sqrt(np.diag(bread @ meat @ bread))[_STATA_ORDER]


# ----------------------------------------------------------------- the three VCEs
def test_nonrobust_still_matches_stata(frame) -> None:
    """The default path must not move: it is the observed information, untouched by this change."""

    fit = _fit(frame, None)
    np.testing.assert_allclose(
        np.asarray(fit.bse, dtype=float)[_STATA_ORDER],
        STATA_STANDARD_ERRORS["nonrobust"],
        rtol=1e-8,
    )


def test_robust_matches_stata(frame) -> None:
    fit = _fit(frame, "robust")
    np.testing.assert_allclose(
        np.asarray(fit.bse, dtype=float)[_STATA_ORDER],
        STATA_STANDARD_ERRORS["robust"],
        rtol=1e-8,
    )


def test_cluster_matches_stata(frame) -> None:
    fit = _fit(frame, "cluster", **_groups(frame))
    np.testing.assert_allclose(
        np.asarray(fit.bse, dtype=float)[_STATA_ORDER],
        STATA_STANDARD_ERRORS["cluster"],
        rtol=1e-8,
    )


def test_all_four_standard_errors_match_not_just_one(frame) -> None:
    """A wrong factor would shift every element by the same ratio.

    Checking ONE coefficient would still catch that; checking all four also catches a sandwich
    assembled with a wrong bread, which distorts the elements differently.
    """

    for cov_type, kwds in (("robust", {}), ("cluster", _groups(frame))):
        fit = _fit(frame, cov_type, **kwds)
        errors = np.asarray(fit.bse, dtype=float)[_STATA_ORDER]
        ratios = errors / STATA_STANDARD_ERRORS[cov_type]
        # The four ratios must agree with each other to well inside the tolerance; anything else
        # means the difference is not a scalar correction but a differently-built matrix.
        assert np.ptp(ratios) < 1e-8, cov_type


def test_coefficients_and_loglikelihood_do_not_move_with_the_vce(frame) -> None:
    """Only the covariance is allowed to change: the estimates come from the same likelihood."""

    for cov_type, kwds in (
        (None, {}),
        ("robust", {}),
        ("cluster", _groups(frame)),
    ):
        fit = _fit(frame, cov_type, **kwds)
        np.testing.assert_allclose(
            np.asarray(fit.params, dtype=float)[_STATA_ORDER],
            STATA_COEFFICIENTS,
            rtol=1e-8,
        )
        assert float(fit.e["ll"]) == pytest.approx(STATA_LOG_LIKELIHOOD, rel=1e-10)


# ------------------------------------------------------------------- the factors
def test_robust_standard_errors_differ_from_nonrobust(frame) -> None:
    """A missing branch would return the nonrobust matrix and pass every "it ran" assertion."""

    plain = np.asarray(_fit(frame, None).bse, dtype=float)
    robust = np.asarray(_fit(frame, "robust").bse, dtype=float)
    cluster = np.asarray(_fit(frame, "cluster", **_groups(frame)).bse, dtype=float)

    assert not np.allclose(plain, robust, rtol=1e-6)
    assert not np.allclose(plain, cluster, rtol=1e-6)
    assert not np.allclose(robust, cluster, rtol=1e-6)


def test_the_robust_factor_is_n_over_n_minus_one(frame) -> None:
    """Measured, and the reason ``robust`` is NOT ``HC1``.

    The raw sandwich (no factor) is rebuilt here from the per-observation score and the observed
    information, then the factor each Stata standard error implies is read back out as
    ``(Stata SE / raw SE)**2``. That is the measurement the implementation's comment records, and it
    is what rules out both HC0 (factor 1) and HC1 (``n/(n-k)``).
    """

    raw = _raw_sandwich_standard_errors(frame)
    observations = len(frame)
    parameters = np.asarray(_fit(frame, None).params, dtype=float).size
    target = STATA_STANDARD_ERRORS["robust"]

    recovered = (target / raw) ** 2
    expected = np.full(4, observations / (observations - 1.0))
    np.testing.assert_allclose(recovered, expected, rtol=1e-6)
    # The two rejected candidates, at the tolerance that would let them through if they were right.
    assert not np.allclose(recovered, 1.0, rtol=1e-3)
    assert not np.allclose(
        recovered, observations / (observations - parameters), rtol=1e-3
    )


def test_hc0_and_hc1_are_the_statsmodels_conventions_not_stata(frame) -> None:
    """``robust`` is Stata's; HC0/HC1 are kept for compatibility and must stay distinguishable."""

    plain = np.asarray(_fit(frame, None).bse, dtype=float)
    robust = np.asarray(_fit(frame, "robust").bse, dtype=float)
    hc0 = np.asarray(_fit(frame, "HC0").bse, dtype=float)
    hc1 = np.asarray(_fit(frame, "HC1").bse, dtype=float)

    # HC0 is the unscaled sandwich, so it is the NARROWEST of the three robust forms.
    assert np.all(hc0 < hc1)
    assert np.all(hc0 < robust)
    assert not np.allclose(hc0, robust, rtol=1e-6)
    assert not np.allclose(hc1, robust, rtol=1e-6)
    assert not np.allclose(plain, hc0, rtol=1e-6)


def test_the_cluster_factor_is_G_over_G_minus_one_alone(frame) -> None:
    """The second measured factor, and the one most likely to be "fixed" by adding CR1's n/(n-1)."""

    raw = _raw_sandwich_standard_errors(frame, cluster=True)
    n_groups = int(frame["g"].nunique())
    target = STATA_STANDARD_ERRORS["cluster"]

    recovered = (target / raw) ** 2
    expected = np.full(4, n_groups / (n_groups - 1.0))
    np.testing.assert_allclose(recovered, expected, rtol=1e-6)
    # Carrying the extra n/(n-1) would be 0.17% out; this tolerance is tighter than that gap.
    assert not np.allclose(
        recovered, n_groups / (n_groups - 1.0) * len(frame) / (len(frame) - 1.0), rtol=1e-4
    )


# --------------------------------------------------- the per-observation score
def test_the_row_scores_sum_to_the_total_score(frame) -> None:
    """The sandwich is built from these rows; if they do not add up it is built on nothing."""

    fit = _fit(frame, None)
    X = np.column_stack(
        [np.ones(len(frame)), frame["x1"].to_numpy(), frame["x2"].to_numpy()]
    )
    y = frame["y_nb"].to_numpy(dtype=float)
    theta = np.asarray(fit.params, dtype=float)

    rows = _nb1_per_observation_score(theta, y, X)
    np.testing.assert_allclose(rows.sum(axis=0), _nb1_score(theta, y, X), rtol=1e-10, atol=1e-12)


def test_the_rows_have_one_entry_per_observation(frame) -> None:
    fit = _fit(frame, None)
    X = np.column_stack(
        [np.ones(len(frame)), frame["x1"].to_numpy(), frame["x2"].to_numpy()]
    )
    y = frame["y_nb"].to_numpy(dtype=float)
    theta = np.asarray(fit.params, dtype=float)
    assert _nb1_per_observation_score(theta, y, X).shape == (len(frame), 4)


def test_the_row_scores_are_the_gradient_of_the_log_likelihood(frame) -> None:
    """A sign or a dropped term in the row terms would still produce a symmetric-looking sandwich."""

    X = np.column_stack(
        [np.ones(len(frame)), frame["x1"].to_numpy(), frame["x2"].to_numpy()]
    )
    y = frame["y_nb"].to_numpy(dtype=float)
    theta = np.array([0.26, 0.55, -0.21, -0.20])

    rows = _nb1_per_observation_score(theta, y, X)
    step = 1e-6
    for observation in (0, 17, 250, 599):
        numeric = np.empty(theta.size)
        for column in range(theta.size):
            plus = theta.copy()
            minus = theta.copy()
            plus[column] += step
            minus[column] -= step
            numeric[column] = (
                _nb1_loglike(plus, y[observation : observation + 1], X[observation : observation + 1])
                - _nb1_loglike(minus, y[observation : observation + 1], X[observation : observation + 1])
            ) / (2 * step)
        np.testing.assert_allclose(rows[observation], numeric, rtol=1e-6, atol=1e-6)


# ---------------------------------------------------- the reported e() surface
def test_the_model_test_follows_the_vce(frame) -> None:
    """Stata switches from ``LR chi2`` to a slope-block ``Wald chi2`` when the VCE is robust."""

    for cov_type, kwds in (
        (None, {}),
        ("robust", {}),
        ("cluster", _groups(frame)),
    ):
        key = "nonrobust" if cov_type is None else cov_type
        fit = _fit(frame, cov_type, **kwds)
        expected_type, expected_statistic = STATA_MODEL_TEST[key]
        assert str(fit.e["chi2type"]) == expected_type, cov_type
        assert float(fit.e["chi2"]) == pytest.approx(expected_statistic, rel=1e-8), cov_type
        assert int(fit.e["df_m"]) == 2, cov_type


def test_the_vce_macros_match_stata(frame) -> None:
    """``nbreg.sthlp`` documents e(vce)/e(vcetype); measured values, not a guess."""

    for cov_type, kwds in (
        (None, {}),
        ("robust", {}),
        ("cluster", _groups(frame)),
    ):
        key = "nonrobust" if cov_type is None else cov_type
        fit = _fit(frame, cov_type, **kwds)
        expected_vce, expected_vcetype = STATA_VCE_MACROS[key]
        assert str(fit.e["vce"]) == expected_vce, cov_type
        assert str(fit.e["vcetype"]) == expected_vcetype, cov_type


def test_the_result_reports_the_covariance_type_it_computed(frame) -> None:
    """R3.7.2: ``cov_type`` names the estimator, so a robust fit cannot look like a plain one."""

    assert ws.NegativeBinomialNB1.from_formula("y_nb ~ x1 + x2", frame).fit().cov_type.lower() == (
        "nonrobust"
    )
    assert _fit(frame, "robust").cov_type.lower() != "nonrobust"
    assert _fit(frame, "cluster", **_groups(frame)).cov_type != "nonrobust"


def test_the_cluster_count_is_recorded(frame) -> None:
    fit = _fit(frame, "cluster", **_groups(frame))
    assert int(fit.e["N_clust"]) == int(frame["g"].nunique())
    # ... and not invented for a fit that has no clusters.
    assert "N_clust" not in _fit(frame, "robust").e


# ------------------------------------------------------------------- refusals
def test_an_unknown_cov_type_lists_the_supported_ones(frame) -> None:
    """CHANGED BY ROUND 235/236: `bootstrap` is a REAL Stata option that this package cannot provide, so it now gets
    its own message explaining why. A genuinely unknown spelling still falls through to the branch that lists the
    supported values, which is what this test is about.
    """

    with pytest.raises(ValueError, match="nonrobust"):
        _fit(frame, "not_a_real_vce")


def test_cluster_without_groups_explains_what_to_pass(frame) -> None:
    with pytest.raises(ValueError, match="groups"):
        _fit(frame, "cluster")


def test_cluster_with_the_wrong_group_length_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="entries"):
        _fit(frame, "cluster", cov_kwds={"groups": np.arange(3)})


def test_a_single_cluster_is_refused_rather_than_dividing_by_zero(frame) -> None:
    """G = 1 has no between-cluster variance to estimate, so there is no factor to apply."""

    with pytest.raises(ws.ConsistencyError, match="two clusters"):
        _fit(frame, "cluster", cov_kwds={"groups": np.zeros(len(frame), dtype=int)})


def test_nb2_was_not_affected() -> None:
    """NB2 goes through ``_DiscreteBase.fit`` and shares none of this code.

    Pinned so a future "unify the two negative binomials" refactor does not silently route NB2
    through NB1's sandwich: NB2 has its own, already-verified robust path in the base class, and it
    is reachable without any change to NB1.
    """

    frame = _sample()
    nb2 = ws.NegativeBinomial.from_formula("y_nb ~ x1 + x2", frame)
    plain = nb2.fit()
    robust = nb2.fit(cov_type="robust")

    assert np.all(np.isfinite(np.asarray(robust.bse, dtype=float)))
    # Robust and nonrobust must still differ for NB2 -- the base class branch is untouched and live.
    assert not np.allclose(
        np.asarray(plain.bse, dtype=float), np.asarray(robust.bse, dtype=float), rtol=1e-6
    )
    # And the two negative binomials are different models: neither the estimates nor the likelihood
    # can coincide, whichever VCE is asked for.
    nb1 = ws.NegativeBinomialNB1.from_formula("y_nb ~ x1 + x2", frame).fit(cov_type="robust")
    assert abs(float(nb1.e["ll"]) - float(robust.e["ll"])) > 1e-3
    assert not np.allclose(
        np.asarray(nb1.bse, dtype=float)[:3],
        np.asarray(robust.bse, dtype=float)[:3],
        rtol=1e-3,
    )
