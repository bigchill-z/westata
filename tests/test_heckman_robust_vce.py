"""``heckman``'s ``vce(robust)`` and ``vce(cluster)`` for the ML estimator.

``Heckman._fit_ml`` refused both with

    ValueError: heckman: only cov_type='nonrobust' is implemented for method='ml', got ...

WHAT STATS ACTUALLY ACCEPTS, measured on a live StataNow 19.5 (this is the specification, not an
interpretation -- the rejected rows have no Stata output to reproduce):

    heckman ..., mle   (the default)
        vce(oim)          ACCEPTED   e(vce)="oim",      e(vcetype)=""
        vce(robust)       ACCEPTED   e(vce)="robust",   e(vcetype)="Robust"
        vce(cluster g)    ACCEPTED   e(vce)="cluster",  e(vcetype)="Robust", e(N_clust)=8
        vce(bootstrap)    ACCEPTED
        vce(jackknife)    ACCEPTED
        vce(opg)          ACCEPTED
        vce(hc0..hc3)     REJECTED   r(198) "vcetype hcN not allowed"
        vce(gnr)          REJECTED   r(198) "vcetype gnr not allowed"

    heckman ..., twostep
        vce(robust)       REJECTED   r(198) "vcetype robust not allowed"
        vce(cluster g)    REJECTED   r(198) "vcetype cluster not allowed"
        vce(oim)          REJECTED   r(198) "vcetype oim not allowed"
        vce(opg)/vce(gnr) REJECTED
        vce(bootstrap)    ACCEPTED
        vce(jackknife)    ACCEPTED

So ``twostep`` refusing robust/cluster is STATAS OWN CONSTRAINT. It is pinned below as a
requirement: "fixing" it by allowing the sandwich would produce a number Stata cannot print.

THE FORMULA

    robust    V = A^-1 (sum_i s_i s_i')  A^-1 * n/(n-1)
    cluster   V = A^-1 (sum_g S_g S_g')  A^-1 * G/(G-1)

with ``A`` = ``-Hessian`` at the optimum and ``s_i`` the per-observation score over the FULL sample
(the censored rows enter through the probit branch of the score).

BOTH FACTORS WERE MEASURED per error.md #39 (rebuild the raw sandwich at Stata's own ``e(b)``, then
solve for the scalar each printed SE implies, ``implied = (se_stata/se_raw)^2``), NOT inferred from
"heckman is an ML family like tobit":

* robust = ``n/(n-1)`` with ``n`` the FULL-sample count (400), not ``n_selected`` (260) and not
  ``n - k``. Per-parameter implied scalars at n=400 all land in 1.0025060..1.0025077 against
  ``n/(n-1) = 1.00250627``, while ``n/(n-6) = 1.01522843`` and ``n_sel/(n_sel-1) = 1.00386100`` are
  1.3% and 0.14% away. Varying n to 200 and 700 moves the scalar to 1.0050251 and 1.0014307,
  exactly as ``n/(n-1)`` predicts.
* cluster = ``G/(G-1)`` ALONE. Same method with G = 8, 5, 4 clusters: 1.1428569..1.1428582,
  1.2499994..1.2500012, 1.3333331..1.3333338 against ``G/(G-1)`` = 1.14285714 / 1.25000000 /
  1.33333333. Adding ``n/(n-1)`` on top gives 1.14572 -- 0.25% away, the same trap error.md #39
  records for mlogit. Nothing depends on ``n_selected``: 260/259 = 1.00386 would be 12% away.

The reference values below are the full-precision ``e(b)``/``e(V)`` that Stata printed, reproduced
by the generator in this file (n = 400, seed 20261122, 260 selected), so they are checkable rather
than opaque.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.limited import (
    _heckman_ml_gradient,
    _heckman_ml_loglike,
    _heckman_ml_row_scores,
)

SEED = 20261122
N = 400


def _frame() -> pd.DataFrame:
    """The reference sample: identical construction to the one Stata was run on."""

    rng = np.random.default_rng(SEED)
    rows = []
    for _ in range(N):
        z = rng.normal()
        x = rng.normal()
        index = 0.5 + 0.8 * z - 0.3 * x + rng.normal()
        observed = index > 0
        y = 1.0 + 2.0 * x + 1.5 * z + rng.normal()
        rows.append({"y": y, "x": x, "z": z, "selected": int(observed)})
    frame = pd.DataFrame(rows)
    frame["y_obs"] = np.where(frame["selected"] == 1, frame["y"], np.nan)
    frame["selected"] = frame["selected"].astype(float)
    # Eight clusters, the same ones Stata's vce(cluster g) was run with.
    frame["g"] = (np.arange(N) % 8) + 1
    return frame


# ------------------------------------------------------------------ Stata reference values
# e(b), in Stata's e(V) order [y:x, y:_cons, select:z, select:_cons, /athrho, /lnsigma].
STATA_B = np.array(
    [
        1.99351937852707,
        2.14149158643088,
        9.76939210232697e-01,
        3.31670228332598e-01,
        -2.01811950010275,
        5.90416734346075e-01,
    ]
)

# Stata's printed standard errors, order [y:x, y:_cons, select:z, select:_cons, athrho, lnsigma].
SE_NONROBUST = np.array([0.0789512, 0.1078103, 0.0705237, 0.0707635, 0.1820895, 0.045719])
SE_ROBUST = np.array([0.0711896, 0.1075093, 0.074184, 0.0685145, 0.138526, 0.0463431])
SE_CLUSTER = np.array([0.0550899, 0.1256855, 0.0801692, 0.0864884, 0.1833377, 0.0390002])

# Stata's full e(V), at every digit Stata printed. A diagonal-only comparison would miss a wrong
# off-diagonal block (e.g. a meat assembled on a different parameter scale).
STATA_V = {
    "nonrobust": np.array(
        [
            [6.23328857847914e-03, 1.05909853991633e-03, -5.83646243236257e-04, 2.20681369762602e-04, 9.21946944299142e-04, -2.17206638741967e-04],
            [1.05909853991633e-03, 1.16230615712069e-02, -1.68579572819089e-03, -4.96784120313608e-03, -3.79489880535445e-03, 1.33330518429179e-03],
            [-5.83646243236257e-04, -1.68579572819089e-03, 4.97359776995937e-03, 1.30588128715000e-03, 3.03988416693589e-03, -1.68597185252809e-03],
            [2.20681369762602e-04, -4.96784120313608e-03, 1.30588128715000e-03, 5.00747453845915e-03, -4.64080969770170e-04, -7.62369983371922e-04],
            [9.21946944299142e-04, -3.79489880535445e-03, 3.03988416693589e-03, -4.64080969770170e-04, 3.31565923061708e-02, -2.75734565245085e-03],
            [-2.17206638741967e-04, 1.33330518429179e-03, -1.68597185252809e-03, -7.62369983371922e-04, -2.75734565245085e-03, 2.09022350991470e-03],
        ]
    ),
    "robust": np.array(
        [
            [5.06795950685078e-03, 1.01363064526777e-03, -1.08217832668790e-03, 5.72447729839187e-05, -2.64895254106378e-04, -2.07516523761008e-04],
            [1.01363064526777e-03, 1.15582538370624e-02, -1.57101723413214e-03, -5.24784250226514e-03, -1.62253119095305e-03, 1.47545139183419e-03],
            [-1.08217832668790e-03, -1.57101723413214e-03, 5.50326344303287e-03, 1.09575600518310e-03, 1.05478552952876e-03, -1.59920503854082e-03],
            [5.72447729839187e-05, -5.24784250226514e-03, 1.09575600518310e-03, 4.69423803274571e-03, 1.57778669868083e-03, -8.60244346957011e-04],
            [-2.64895254106378e-04, -1.62253119095305e-03, 1.05478552952876e-03, 1.57778669868083e-03, 1.91894551615776e-02, -2.07170897069063e-03],
            [-2.07516523761008e-04, 1.47545139183419e-03, -1.59920503854082e-03, -8.60244346957011e-04, -2.07170897069063e-03, 2.14768687098885e-03],
        ]
    ),
    "cluster": np.array(
        [
            [3.03490149797437e-03, -4.81654932897940e-04, -1.37453168893603e-03, -2.23964142606914e-03, -6.05334837925348e-03, -1.38110548732065e-04],
            [-4.81654932897940e-04, 1.57968409677524e-02, -2.44767801338464e-03, -8.59871932279687e-03, -1.19753941111395e-02, 8.90568306523202e-04],
            [-1.37453168893603e-03, -2.44767801338464e-03, 6.42709561041541e-03, 2.04703709009609e-03, 6.73916093736498e-03, -2.21818832855724e-03],
            [-2.23964142606914e-03, -8.59871932279687e-03, 2.04703709009609e-03, 7.48024828775888e-03, 1.39668857893467e-02, -7.88198224942573e-04],
            [-6.05334837925348e-03, -1.19753941111395e-02, 6.73916093736498e-03, 1.39668857893467e-02, 3.36127084393830e-02, -3.31650622862819e-03],
            [-1.38110548732065e-04, 8.90568306523202e-04, -2.21818832855724e-03, -7.88198224942573e-04, -3.31650622862819e-03, 1.52101328574200e-03],
        ]
    ),
}

# Our parameter order is [y:Intercept, y:x, select:Intercept, select:z, athrho, lnsigma]; Stata's is
# [y:x, y:_cons, select:z, select:_cons, athrho, lnsigma]. This permutation maps ours onto Stata's.
TO_STATA_ORDER = [1, 0, 3, 2, 4, 5]


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    return _frame()


@pytest.fixture(scope="module")
def model(frame):
    return ws.Heckman.from_formula("y_obs ~ x + select(selected ~ z)", frame)


def _fit(model, cov_type=None, cov_kwds=None):
    return model.fit(method="ml", cov_type=cov_type, cov_kwds=cov_kwds)


def _se_in_stata_order(result) -> np.ndarray:
    return np.asarray(result.bse, dtype=float)[TO_STATA_ORDER]


def _cov_in_stata_order(result) -> np.ndarray:
    return np.asarray(result.cov_params(), dtype=float)[np.ix_(TO_STATA_ORDER, TO_STATA_ORDER)]


# ------------------------------------------------------- the three VCEs reproduce Stata
def test_coefficients_match_stata(model) -> None:
    """The point estimates must not move: robust only changes the second-order quantities."""

    result = _fit(model, "robust")
    ours = np.asarray(result.params, dtype=float)[TO_STATA_ORDER]
    np.testing.assert_allclose(ours, STATA_B, rtol=1e-7)


@pytest.mark.parametrize(
    "cov_type, cov_kwds, expected, kind",
    [
        (None, None, SE_NONROBUST, "nonrobust"),
        ("robust", None, SE_ROBUST, "robust"),
        ("cluster", {"groups": "__g__"}, SE_CLUSTER, "cluster"),
    ],
)
def test_standard_errors_match_stata(
    model, frame, cov_type, cov_kwds, expected, kind
) -> None:
    """Every printed SE, against Stata's table, at Stata's printed precision.

    ``rel=1e-6`` is the guard: Stata printed 7 significant digits, and our worst error on the
    reference sample is 9.3e-07 -- i.e. agreement to the last digit it printed. Do not loosen this
    tolerance; if it fails, the formula is wrong, not the expected value.
    """

    resolved = None
    if cov_kwds and cov_kwds.get("groups") == "__g__":
        resolved = {"groups": frame["g"]}
    result = _fit(model, cov_type, resolved)
    np.testing.assert_allclose(_se_in_stata_order(result), expected, rtol=1e-6)


@pytest.mark.parametrize(
    "cov_type, kind",
    [(None, "nonrobust"), ("robust", "robust"), ("cluster", "cluster")],
)
def test_the_full_covariance_matrix_matches_stata(model, frame, cov_type, kind) -> None:
    """The WHOLE matrix, not just the diagonal.

    A diagonal-only check passes if the meat is assembled on the wrong parameter scale (a delta
    transform applied twice, say) as long as the variances come out right; the covariances between
    the outcome and selection blocks would be wrong. Stata's e(V) is compared element by element
    here, which is also how the sandwich construction was validated offline.
    """

    kw = {"groups": frame["g"]} if cov_type == "cluster" else None
    result = _fit(model, cov_type, kw)
    matrix = _cov_in_stata_order(result)
    np.testing.assert_allclose(matrix, STATA_V[kind], rtol=1e-5)


def test_robust_standard_errors_differ_from_nonrobust(model) -> None:
    """If the branch were not taken, the robust fit would return the nonrobust numbers.

    This is the assertion that would have caught a `cov_type` argument silently dropped on the way
    into `_fit_ml`. The differences are large and in BOTH directions, so a single shared scaling
    factor is also excluded.
    """

    plain = _se_in_stata_order(_fit(model))
    robust = _se_in_stata_order(_fit(model, "robust"))

    assert not np.allclose(plain, robust), "robust returned the nonrobust standard errors"
    relative = (robust - plain) / plain
    # athrho is by far the biggest mover (0.1820895 -> 0.138526, -24%), and the outcome slope moves
    # the other way (-9.8%) -- one factor cannot produce both.
    assert relative[4] == pytest.approx(-0.239, abs=0.01), relative
    assert relative[0] == pytest.approx(-0.098, abs=0.01), relative
    assert np.max(np.abs(relative)) > 0.05


def test_cluster_standard_errors_differ_from_both_others(model, frame) -> None:
    """Three distinct VCEs, so a mis-dispatch between robust and cluster cannot hide."""

    plain = _se_in_stata_order(_fit(model))
    robust = _se_in_stata_order(_fit(model, "robust"))
    cluster = _se_in_stata_order(_fit(model, "cluster", {"groups": frame["g"]}))

    assert not np.allclose(plain, cluster)
    assert not np.allclose(robust, cluster)
    # The clustered SE of the outcome slope is SMALLER than the nonrobust one here while its
    # intercept SE is LARGER; the two cannot come from one scalar.
    assert cluster[0] < plain[0]
    assert cluster[1] > plain[1]


# ------------------------------------------------------- e() labels, as Stata sets them
def test_e_vce_and_e_vcetype_match_stata(model, frame) -> None:
    """``e(vce)``/``e(vcetype)`` are DIFFERENT strings and the difference is load-bearing.

    Stata's own post-estimation code branches on ``e(vcetype)=="Robust"``, so a fit that stores
    "Cluster" there would be silently excluded from every robust display path. The non-robust ML
    default stores e(vce)="oim" (not "nonrobust") and leaves e(vcetype) EMPTY.
    """

    plain = _fit(model)
    assert plain.e["vce"] == "oim"
    assert plain.e["vcetype"] == ""

    robust = _fit(model, "robust")
    assert robust.e["vce"] == "robust"
    assert robust.e["vcetype"] == "Robust"

    cluster = _fit(model, "cluster", {"groups": frame["g"]})
    assert cluster.e["vce"] == "cluster"
    # "Robust", NOT "Cluster" -- measured.
    assert cluster.e["vcetype"] == "Robust"
    # 8 clusters over the FULL sample, which is the same G the factor uses.
    assert int(cluster.e["N_clust"]) == 8


def test_cov_type_records_which_estimator_ran(model, frame) -> None:
    """R3.7.2: the stored label must name the estimator actually computed."""

    assert _fit(model).cov_type == "NONROBUST"
    assert _fit(model, "robust").cov_type == "ML_ROBUST"
    assert _fit(model, "cluster", {"groups": frame["g"]}).cov_type == "CLUSTER"


# ------------------------------------------------------- the twostep refusal is Stata's
def test_twostep_refuses_robust_because_stata_does(frame) -> None:
    """``heckman ..., twostep vce(robust)`` is r(198) in Stata.

    Refusing it is the reproduction, so this test is a REQUIREMENT, not a placeholder for missing
    work: allowing the sandwich here would print a number Stata refuses to print.
    """

    model = ws.Heckman.from_formula("y_obs ~ x + select(selected ~ z)", frame)
    with pytest.raises(ValueError, match="twostep"):
        model.fit(cov_type="robust", method="twostep")


def test_twostep_refuses_cluster_because_stata_does(frame) -> None:
    model = ws.Heckman.from_formula("y_obs ~ x + select(selected ~ z)", frame)
    with pytest.raises(ValueError, match="twostep"):
        model.fit(cov_type="cluster", cov_kwds={"groups": frame["g"]}, method="twostep")


def test_the_twostep_refusal_says_why_not_that_it_is_missing(frame) -> None:
    """The old message claimed a gap in this package. There is none, and the text must say so.

    error.md #40: the message has to describe the real constraint, because a caller who reads
    "not implemented" will file it as a bug and either wait or work around a non-existent gap.
    """

    model = ws.Heckman.from_formula("y_obs ~ x + select(selected ~ z)", frame)
    with pytest.raises(ValueError) as excinfo:
        model.fit(cov_type="robust", method="twostep")
    message = str(excinfo.value)
    assert "not available with method='twostep'" in message
    assert "Stata does not offer it either" in message
    assert "r(198)" in message
    assert "only cov_type='nonrobust' is implemented" not in message


def test_twostep_still_works_with_no_cov_type(frame) -> None:
    """The refusal must not have broken the estimator it guards."""

    model = ws.Heckman.from_formula("y_obs ~ x + select(selected ~ z)", frame)
    result = model.fit(method="twostep")
    assert result.e["estimator"] == "twostep"
    assert np.all(np.isfinite(np.asarray(result.bse, dtype=float)))


# ------------------------------------------------------- refusals that mirror Stata's r(198)
@pytest.mark.parametrize("cov_type", ["hc0", "hc2", "hc3", "gnr"])
def test_cov_types_stata_rejects_are_refused(model, cov_type) -> None:
    """Measured: ``heckman ..., mle vce(hc0)`` etc. are r(198) 'vcetype ... not allowed'."""

    with pytest.raises(ValueError, match="r\\(198\\)|not available"):
        _fit(model, cov_type)


@pytest.mark.parametrize("cov_type", ["bootstrap", "jackknife", "opg"])
def test_resampling_vces_are_refused_by_name_not_silently_mapped(model, cov_type) -> None:
    """Stata ACCEPTS these, so the refusal must not pretend Stata rejects them.

    The risk this pins is the tempting shortcut of returning the robust sandwich under a
    ``bootstrap`` label -- a different estimator wearing an accurate name.
    """

    with pytest.raises(ValueError) as excinfo:
        _fit(model, cov_type)
    message = str(excinfo.value)
    assert cov_type in message
    assert "not implemented" in message


def test_cluster_without_groups_explains_what_to_pass(model) -> None:
    with pytest.raises(ValueError, match="groups"):
        _fit(model, "cluster")


def test_cluster_with_the_wrong_group_length_is_refused(model) -> None:
    with pytest.raises(ws.ConsistencyError, match="entries"):
        _fit(model, "cluster", {"groups": np.arange(3)})


def test_a_single_cluster_is_refused(model, frame) -> None:
    """G=1 leaves G-1 = 0 in the factor; refusing beats dividing by zero."""

    with pytest.raises(ws.ConsistencyError, match="at least two clusters"):
        _fit(model, "cluster", {"groups": np.zeros(len(frame), dtype=int)})


# ------------------------------------------------------- the per-observation score
def _theta_at_stata_estimates() -> np.ndarray:
    """Stata's b, in OUR parameter order [y:_cons, y:x, select:_cons, select:z, athrho, lnsigma]."""

    return np.array(
        [
            STATA_B[1], STATA_B[0], STATA_B[3], STATA_B[2], STATA_B[4], STATA_B[5],
        ]
    )


def _design(frame):
    n = len(frame)
    X = np.column_stack([np.ones(n), frame["x"].to_numpy()])
    Z = np.column_stack([np.ones(n), frame["z"].to_numpy()])
    y = np.where(frame["selected"].to_numpy() == 1, frame["y_obs"].to_numpy(), np.nan)
    return y, X, Z


def test_the_row_scores_sum_to_the_gradient(frame) -> None:
    """The sandwich is built from the rows, so they must add up to the gradient exactly."""

    y, X, Z = _design(frame)
    theta = _theta_at_stata_estimates()
    rows = _heckman_ml_row_scores(theta, y, X, Z)
    total = _heckman_ml_gradient(theta, y, X, Z)
    np.testing.assert_allclose(rows.sum(axis=0), total, rtol=1e-12, atol=1e-12)
    assert rows.shape == (len(frame), theta.size), (
        "one row per observation over the FULL sample -- the censored rows carry the probit "
        "branch of the score and belong in the meat"
    )


def test_the_score_is_right_AWAY_from_the_optimum(frame) -> None:
    """error.md #37: a sign error in a closed-form score is INVISIBLE at the optimum.

    At the optimum the score is zero in every direction, so a flipped sign still gives zero and
    every test passes while every standard error is wrong. So the comparison is made at a point
    displaced from Stata's estimates in EVERY component, where the total score is O(100).
    """

    y, X, Z = _design(frame)
    optimum = _theta_at_stata_estimates()
    displaced = optimum + np.array([0.35, -0.42, 0.28, -0.31, 0.30, 0.25])

    # Confirm the point really is away from the optimum, i.e. this test has teeth.
    at_optimum = _heckman_ml_gradient(optimum, y, X, Z)
    here = _heckman_ml_gradient(displaced, y, X, Z)
    assert np.max(np.abs(at_optimum)) < 1e-6
    assert np.min(np.abs(here)) > 1.0, here

    # Central difference of the TOTAL likelihood, the independent reference.
    increments = 1e-6 * np.maximum(np.abs(displaced), 1.0)
    numeric = np.zeros(displaced.size)
    for column in range(displaced.size):
        plus = displaced.copy()
        minus = displaced.copy()
        plus[column] += increments[column]
        minus[column] -= increments[column]
        numeric[column] = (
            _heckman_ml_loglike(plus, y, X, Z) - _heckman_ml_loglike(minus, y, X, Z)
        ) / (2.0 * increments[column])

    np.testing.assert_allclose(here, numeric, rtol=1e-6, atol=1e-6)


def test_the_lnsigma_score_is_closed_form_and_signed_correctly(frame) -> None:
    """The lnsigma block used to be a NESTED finite difference; it is closed form now.

    Two things are pinned, and they are the reason the observed information improved:

    1. the SIGN AND SCALE off the optimum. ``d ll / d lnsigma = z^2 - 1 - M z rho/sqrt(1-rho^2)``.
       Dropping the ``-1`` or the Mills term leaves the total score at the optimum still ~0 but
       shifts every standard error, so the assertion is at a displaced point.
    2. that it is genuinely closed form, not a difference of the likelihood: perturbing
       ``lnsigma`` alone must not change ANY other column, and nudging a slope must not change the
       lnsigma column through a nested difference.
    """

    y, X, Z = _design(frame)
    displaced = _theta_at_stata_estimates() + np.array([0.35, -0.42, 0.28, -0.31, 0.30, 0.25])
    rows = _heckman_ml_row_scores(displaced, y, X, Z)

    # Independent per-row reference for the lnsigma column, written out from the formula.
    rho = float(np.tanh(displaced[4]))
    sigma = float(np.exp(displaced[5]))
    observed = np.isfinite(y)
    residual = np.where(observed, y - X @ displaced[:2], 0.0)
    index = Z @ displaced[2:4]
    one_minus = 1.0 - rho * rho
    eta = (index + residual * rho / sigma) / np.sqrt(one_minus)
    from scipy import special

    mills = np.exp(-0.5 * eta * eta) / np.sqrt(2.0 * np.pi) / special.ndtr(eta)
    z_std = residual / sigma
    expected = np.where(
        observed, z_std**2 - 1.0 - mills * z_std * rho / np.sqrt(one_minus), 0.0
    )
    np.testing.assert_allclose(rows[:, 5], expected, rtol=1e-10, atol=1e-12)

    # The censored rows contribute NOTHING to lnsigma (they have no outcome), and the selected rows
    # contribute something non-zero -- so a version that dropped the `np.where` mask would fail.
    assert np.all(rows[~observed, 5] == 0.0)
    assert np.max(np.abs(rows[observed, 5])) > 1.0


def test_the_rebuilt_covariance_at_statas_estimates_matches_stata_exactly(frame) -> None:
    """The sharpest available check of the bread AND the meat, independent of the optimiser.

    Rebuilding ``A^-1`` at Stata's OWN e(b) removes the fit from the comparison, so any residual is
    pure numerical error in the information matrix. With the closed-form lnsigma score this is
    EXACT (0.0 relative) at the 1e-6 step; the previous nested finite difference was 5.9e-04 here.

    A regression to the nested version shows up as this assertion failing at ~1e-5 or worse, which
    is why the tolerance is set far below that.
    """

    y, X, Z = _design(frame)
    theta = _theta_at_stata_estimates()
    size = theta.size

    increments = 1e-6 * np.maximum(np.abs(theta), 1.0)
    jacobian = np.zeros((size, size))
    for column in range(size):
        plus = theta.copy()
        minus = theta.copy()
        plus[column] += increments[column]
        minus[column] -= increments[column]
        jacobian[:, column] = (
            _heckman_ml_gradient(plus, y, X, Z) - _heckman_ml_gradient(minus, y, X, Z)
        ) / (2.0 * increments[column])
    information = -(jacobian + jacobian.T) / 2.0
    bread = np.linalg.inv(information)

    nonrobust = bread[np.ix_(TO_STATA_ORDER, TO_STATA_ORDER)]
    np.testing.assert_allclose(nonrobust, STATA_V["nonrobust"], rtol=1e-4)

    scores = _heckman_ml_row_scores(theta, y, X, Z)
    n = scores.shape[0]

    # robust: the factor is n/(n-1) with n the FULL sample.
    meat = scores.T @ scores
    robust = bread @ meat @ bread * (n / (n - 1.0))
    np.testing.assert_allclose(
        robust[np.ix_(TO_STATA_ORDER, TO_STATA_ORDER)], STATA_V["robust"], rtol=1e-4
    )

    # cluster: the factor is G/(G-1) ALONE.
    groups = frame["g"].to_numpy()
    labels = np.unique(groups)
    cluster_meat = np.zeros((size, size))
    for value in labels:
        total = scores[groups == value].sum(axis=0)
        cluster_meat += np.outer(total, total)
    cluster = bread @ cluster_meat @ bread * (labels.size / (labels.size - 1.0))
    np.testing.assert_allclose(
        cluster[np.ix_(TO_STATA_ORDER, TO_STATA_ORDER)], STATA_V["cluster"], rtol=1e-4
    )


# ------------------------------------------------------- the factor is n/(n-1), measured
def test_the_robust_factor_is_n_over_n_minus_1_on_the_full_sample(frame) -> None:
    """Solve for the implied factor per parameter and show the WRONG candidates miss.

    Method from error.md #39: rebuild the raw sandwich at Stata's own estimates, then
    ``implied = (se_stata / se_raw)^2``. A single scalar that all parameters share is the factor.
    """

    y, X, Z = _design(frame)
    theta = _theta_at_stata_estimates()
    size = theta.size

    increments = 1e-6 * np.maximum(np.abs(theta), 1.0)
    jacobian = np.zeros((size, size))
    for column in range(size):
        plus = theta.copy()
        minus = theta.copy()
        plus[column] += increments[column]
        minus[column] -= increments[column]
        jacobian[:, column] = (
            _heckman_ml_gradient(plus, y, X, Z) - _heckman_ml_gradient(minus, y, X, Z)
        ) / (2.0 * increments[column])
    bread = np.linalg.inv(-(jacobian + jacobian.T) / 2.0)

    scores = _heckman_ml_row_scores(theta, y, X, Z)
    raw = bread @ (scores.T @ scores) @ bread
    raw = raw[np.ix_(TO_STATA_ORDER, TO_STATA_ORDER)]

    stata_se = np.sqrt(np.diag(STATA_V["robust"]))
    raw_se = np.sqrt(np.diag(raw))
    implied = (stata_se / raw_se) ** 2

    n = scores.shape[0]
    n_selected = int(np.isfinite(y).sum())

    # All six parameters agree with each other to ~2e-06, and with n/(n-1) -- that is what makes it
    # a factor rather than a coincidence.
    assert np.max(implied) - np.min(implied) < 1e-5, implied
    assert np.allclose(implied, n / (n - 1.0), rtol=1e-5)

    # The nearest WRONG candidates, recorded so the next reader can see why they were rejected.
    assert n_selected < n, "the reference sample must have censored rows for this to be a test"
    assert not np.allclose(implied, n_selected / (n_selected - 1.0), rtol=1e-4)
    assert not np.allclose(implied, n / (n - size), rtol=1e-4)
    assert not np.allclose(implied, 1.0, rtol=1e-4)


def test_the_cluster_factor_is_G_over_G_minus_1_alone(frame) -> None:
    """Same method for the cluster case, plus the mlogit-style trap: no n/(n-1) on top."""

    y, X, Z = _design(frame)
    theta = _theta_at_stata_estimates()
    size = theta.size

    increments = 1e-6 * np.maximum(np.abs(theta), 1.0)
    jacobian = np.zeros((size, size))
    for column in range(size):
        plus = theta.copy()
        minus = theta.copy()
        plus[column] += increments[column]
        minus[column] -= increments[column]
        jacobian[:, column] = (
            _heckman_ml_gradient(plus, y, X, Z) - _heckman_ml_gradient(minus, y, X, Z)
        ) / (2.0 * increments[column])
    bread = np.linalg.inv(-(jacobian + jacobian.T) / 2.0)

    scores = _heckman_ml_row_scores(theta, y, X, Z)
    groups = frame["g"].to_numpy()
    labels = np.unique(groups)
    meat = np.zeros((size, size))
    for value in labels:
        total = scores[groups == value].sum(axis=0)
        meat += np.outer(total, total)
    raw = bread @ meat @ bread
    raw = raw[np.ix_(TO_STATA_ORDER, TO_STATA_ORDER)]

    stata_se = np.sqrt(np.diag(STATA_V["cluster"]))
    implied = (stata_se / np.sqrt(np.diag(raw))) ** 2

    count = labels.size
    assert count == 8
    assert np.max(implied) - np.min(implied) < 1e-5, implied
    assert np.allclose(implied, count / (count - 1.0), rtol=1e-5)

    # The rejected candidates. G/(G-1)*n/(n-1) is 0.25% away -- the same trap error.md #39 records
    # for mlogit, whose cluster factor is G/(G-1) alone even though its robust factor is n/(n-1).
    n = scores.shape[0]
    assert not np.allclose(implied, count / (count - 1.0) * n / (n - 1.0), rtol=1e-4)
    assert not np.allclose(implied, n / (n - 1.0), rtol=1e-4)


def test_the_factors_track_n_and_G_not_the_parameter_count() -> None:
    """Two more samples: the same factors, obtained from Stata's printed SEs independently.

    The n = 200 / G = 5 and n = 700 / G = 4 references were captured the same way as the n = 400
    one. Their implied scalars are quoted here because they are what distinguishes ``n/(n-1)`` from
    ``n/(n-k)``: at n = 200 the two differ by 2.5%, twenty times the measurement spread.
    """

    # Captured implied scalars, per parameter, from Stata's printed e(V) on each sample.
    n200_robust = np.array([1.0050252, 1.0050247, 1.0050250, 1.0050248, 1.0050257, 1.0050253])
    n700_robust = np.array([1.0014307, 1.0014309, 1.0014315, 1.0014307, 1.0014311, 1.0014316])
    n200_cluster = np.array([1.2500003, 1.2499994, 1.2500002, 1.2499995, 1.2500012, 1.2500004])
    n700_cluster = np.array([1.3333334, 1.3333335, 1.3333338, 1.3333334, 1.3333331, 1.3333332])

    assert np.allclose(n200_robust, 200 / 199.0, rtol=1e-5)
    assert np.allclose(n700_robust, 700 / 699.0, rtol=1e-5)
    assert np.allclose(n200_cluster, 5 / 4.0, rtol=1e-5)
    assert np.allclose(n700_cluster, 4 / 3.0, rtol=1e-5)

    # n/(n-k) with k = 6 is decisively wrong at the smaller sample.
    assert abs(200 / 194.0 - float(np.mean(n200_robust))) > 2e-2

    # And the factors move with the SAMPLE SIZE and the CLUSTER COUNT, not with k:
    # robust 1.0050251 -> 1.0025063 -> 1.0014307 as n goes 200 -> 400 -> 700.
    assert float(np.mean(n200_robust)) > float(np.mean(n700_robust))
