"""``mlogit, vce(cluster g)`` -- pinned to a live Stata session, with the factor MEASURED.

The cluster sandwich is

    meat = sum_g S_g S_g',   S_g = sum_{i in g} s_i
    V    = B meat B * factor_cluster,      B = inv(H)

and the whole point of this file is that ``factor_cluster`` is **not** the textbook one.  The
constant was found the way ``error.md`` #37/#38 require: rebuild the raw sandwich ``B meat B`` at
*Stata's own* ``e(b)`` and solve for the scalar each PRINTED standard error implies,

    implied = (se_stata / se_raw)**2

then read off what is left.  On the 69-row ``auto`` sample ``mlogit rep78 price`` (levels 1..5,
base outcome 3, so 8 free coefficients) with ``g = (index % 5) + 1``, all eight implied factors
came out as ``1.25`` -- and ``G/(G-1) = 5/4 = 1.25``.  Two further groupings settled that the
factor tracks ``G`` and carries no ``n``:

    groups   G   implied factor (same for all 8 SEs)   G/(G-1)
    g5       5   1.25                                  1.25
    g7       7   1.166666667                           1.16666667
    g3       3   1.5                                   1.5

So there is **no** extra ``n/(n-1)``, unlike ``vce(robust)`` on the same model (which is
``n/(n-1)`` and was verified separately in ``tests/test_mlogit_vce.py``).  Getting this wrong is
invisible in the point estimates and only shows up in the SEs:

    factor                    G=5      G=3
    G/(G-1)                   ~1e-12   ~1e-12     <- accepted
    G/(G-1) * n/(n-1)         +0.7%    +0.7%
    n/(n-1)                   -9.9%    -17.8%
    n/(n-1) * (n-1)/(n-k)     ...      ...

A test that only checks "cluster differs from nonrobust" would pass with THREE of those, which is
why the reference values below are the full float64 ``e(V)`` diagonals rather than the rounded
table Stata prints.
"""

from __future__ import annotations

import pathlib
import warnings

import numpy as np
import pandas as pd
import pytest

warnings.filterwarnings("ignore")

import westata as ws

DATA = r"docs\data\auto.csv"

#: Stata ``mlogit rep78 price, vce(cluster g)`` on the 69 non-missing rows, ``g = (i % 5) + 1``.
#: Taken from ``e(V)`` (full double precision), NOT from the printed table: the table rounds to
#: 4 significant figures and two candidate factors can both survive that rounding.
#:
#: The header Stata printed, verbatim, for this fit::
#:
#:     Multinomial logistic regression                    Number of obs =     69
#:                                                         Wald chi2(0)  =      .
#:                                                         Prob > chi2   =      .
#:     Log pseudolikelihood = -92.970763                   Pseudo R2     = 0.0077
#:
#:                                   (Std. err. adjusted for 5 clusters in g)
#:     ------------------------------------------------------------------------------
#:                  |               Robust
#:            rep78 | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
#:     -------------+----------------------------------------------------------------
#:     1            |
#:            price |   -.000549   .0002892    -1.90   0.058    -.0011158    .0000178
#:            _cons |   .1169081   1.664189     0.07   0.944    -3.144843    3.378659
#:     2            |
#:            price |  -.0000547   .0001975    -0.28   0.782    -.0004417    .0003324
#:            _cons |  -.9834618    1.24438    -0.79   0.429    -3.422401    1.455477
#:     3            |  (base outcome)
#:     4            |
#:            price |   -.000041   .0000748    -0.55   0.583    -.0001877    .0001056
#:            _cons |  -.2545298   .5281216    -0.48   0.630    -1.289629    .7805696
#:     5            |
#:            price |  -.0000622   .0001477    -0.42   0.674    -.0003517    .0002273
#:            _cons |  -.6201496    1.04717    -0.59   0.554    -2.672565    1.432266
#:     ------------------------------------------------------------------------------
#:
#: ``Wald chi2(0)`` is NOT a transcription slip: with 5 clusters the cluster meat has rank 4, so
#: Stata reports zero model degrees of freedom and a literal dot for the statistic.  That is
#: asserted below rather than ignored, because producing ``Wald chi2(4)`` there would be a
#: different (and wrong) claim about identifiability.
STATA_CLUSTER_SE = {
    "1:Intercept": 1.6641894040090377,
    "1:price": 0.0002891683880334212,
    "2:Intercept": 1.244379529322374,
    "2:price": 0.00019747766868773812,
    "4:Intercept": 0.5281216144353342,
    "4:price": 7.48218906180342e-05,
    "5:Intercept": 1.0471700273440285,
    "5:price": 0.00014769540128332104,
}

#: Stata ``mlogit rep78 price, vce(robust)`` -- the SAME e(b), a different factor.
STATA_ROBUST_SE = {
    "1:Intercept": 1.6109233625,
    "1:price": 0.0002962507,
    "2:Intercept": 1.136250238,
    "2:price": 0.0001762503,
    "4:Intercept": 0.603257298,
    "4:price": 8.19258e-05,
    "5:Intercept": 0.837732468,
    "5:price": 0.0001246786,
}

#: Stata ``mlogit rep78 price`` -- observed information.
STATA_NONROBUST_SE = {
    "1:Intercept": 3.4215625683,
    "1:price": 0.0007283864,
    "2:Intercept": 0.9529140244,
    "2:price": 0.0001431405,
    "4:Intercept": 0.7025195457,
    "4:price": 0.0001027298,
    "5:Intercept": 0.8475731597,
    "5:price": 0.0001278813,
}

#: A second grouping, so the test cannot pass with a factor that happens to be right at G=5.
#: Stata ``mlogit rep78 price, vce(cluster g3)``, ``g3 = (i % 3) + 1``, ``G = 3``,
#: ``G/(G-1) = 1.5``.  Only the free standard errors are pinned; the point is that the factor
#: moves with G.
STATA_CLUSTER_SE_G3 = {
    "1:Intercept": 1.4540515808168968,
    "1:price": 0.00035600390544968905,
    "2:Intercept": 0.7012871820570888,
    "2:price": 7.147235544581438e-05,
    "4:Intercept": 0.6214249321661351,
    "4:price": 2.89272091292537e-05,
    "5:Intercept": 0.16825639560119762,
    "5:price": 2.8741386022885117e-05,
}

#: ``e(ll)`` at the estimates, shared by every VCE (only ``e(V)`` moves).
STATA_LL = -92.97076308840518


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    data = pd.read_csv(DATA).dropna(subset=["rep78"]).reset_index(drop=True)
    data["rep78"] = data["rep78"].astype(int)
    data["g"] = (data.index % 5) + 1
    data["g3"] = (data.index % 3) + 1
    return data


def _errors(fitted) -> dict[str, float]:
    values = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    return {name: float(values[index]) for index, name in enumerate(fitted.param_names)}


def _fit(frame: pd.DataFrame, cov_type=None, groups: str = "g", **extra):
    kwargs = dict(extra)
    if cov_type is not None:
        kwargs["cov_type"] = cov_type
    if groups is not None and cov_type == "cluster":
        kwargs["cov_kwds"] = {"groups": frame[groups]}
    model = ws.MultinomialLogit.from_formula("rep78 ~ price", frame)
    return model.fit(**kwargs)


@pytest.fixture(scope="module")
def clustered(frame):
    return _fit(frame, "cluster")


# ------------------------------------------------------------------ reproduces Stata
def test_every_cluster_standard_error_matches_stata(clustered) -> None:
    """All EIGHT free SEs, against the full-precision values from Stata's own ``e(V)``.

    Measured agreement of this implementation: ~2e-08 relative, so ``rel=1e-6`` compares the
    number rather than the deviation.  It is deliberately NOT loosened to ``1e-3``: at that
    tolerance ``G/(G-1) * n/(n-1)`` (0.7% high) would also pass, and the test would stop
    distinguishing the accepted factor from the rejected one.
    """

    errors = _errors(clustered)
    for name, target in STATA_CLUSTER_SE.items():
        assert errors[name] == pytest.approx(target, rel=1e-6), name


def test_the_base_block_stays_structurally_zero(clustered) -> None:
    errors = _errors(clustered)
    covariance = np.asarray(clustered.cov_params(), dtype=float)
    names = list(clustered.param_names)
    base_rows = [index for index, name in enumerate(names) if name.startswith("3:")]
    assert base_rows, names
    for row in base_rows:
        assert errors[names[row]] == 0.0
        assert np.allclose(covariance[row, :], 0.0)
        assert np.allclose(covariance[:, row], 0.0)


def test_the_factor_tracks_the_cluster_count(frame) -> None:
    """``G/(G-1)``, not anything built from ``n`` -- so a different G gives different SEs.

    This is the test that separates the accepted factor from ``n/(n-1)``: both are constants, but
    only a G-based one follows the grouping.  ``G`` goes 5 -> 3, so the factor goes 1.25 -> 1.5
    while ``n`` stays 69.
    """

    three = _errors(_fit(frame, "cluster", groups="g3"))
    for name, target in STATA_CLUSTER_SE_G3.items():
        assert three[name] == pytest.approx(target, rel=1e-6), name


def test_the_point_estimates_do_not_move(frame) -> None:
    plain = _fit(frame)
    cluster = _fit(frame, "cluster")
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(cluster.params, dtype=float),
        rtol=1e-10,
    )
    assert float(cluster.e["ll"]) == pytest.approx(STATA_LL, abs=1e-6)


# --------------------------------------------------- the three VCEs really are different
def test_cluster_differs_from_nonrobust(frame) -> None:
    """A skipped branch would hand back the nonrobust matrix."""

    plain = _errors(_fit(frame))
    cluster = _errors(_fit(frame, "cluster"))
    for name in STATA_CLUSTER_SE:
        assert cluster[name] != pytest.approx(plain[name], rel=1e-3), name


def test_cluster_differs_from_robust(frame) -> None:
    """The hard case: both are sandwicks over the same score, so a copy-paste of the robust
    factor (``n/(n-1)``) would produce a plausible matrix that is ~0.7% high.

    Checked against BOTH the other VCE's numbers and the Stata reference, because "differs from
    robust" alone would also be satisfied by a matrix that is wrong in some other way.
    """

    robust = _errors(_fit(frame, "robust"))
    cluster = _errors(_fit(frame, "cluster"))
    for name in STATA_CLUSTER_SE:
        assert cluster[name] != pytest.approx(robust[name], rel=1e-3), name
        assert robust[name] == pytest.approx(STATA_ROBUST_SE[name], rel=1e-3), name


def test_all_three_vces_are_distinct_on_a_slope(frame) -> None:
    """One coefficient seen through all three estimators, spelled out."""

    plain = _errors(_fit(frame))
    robust = _errors(_fit(frame, "robust"))
    cluster = _errors(_fit(frame, "cluster"))
    name = "1:Intercept"
    assert plain[name] == pytest.approx(STATA_NONROBUST_SE[name], rel=1e-3)
    assert robust[name] == pytest.approx(STATA_ROBUST_SE[name], rel=1e-3)
    assert cluster[name] == pytest.approx(STATA_CLUSTER_SE[name], rel=1e-6)
    assert len({round(plain[name], 9), round(robust[name], 9), round(cluster[name], 9)}) == 3


# ----------------------------------------------------------- e() and the banner (Stata's)
def test_e_vce_and_e_vcetype_follow_stata(clustered) -> None:
    """Stata stores ``e(vce)="cluster"`` and ``e(vcetype)="Robust"`` for a clustered ML fit.

    ``e(vcetype)`` is "Robust", NOT "Cluster": the macro names the ESTIMATOR FAMILY (which header
    to draw) and the cluster count goes on its own line instead.  Before this change ``mlogit``
    stored neither key at all, so a clustered fit printed "Log likelihood"... except it also
    reported ``cov_type="nonrobust"`` unconditionally, which is why the pseudo-likelihood header
    never appeared either.
    """

    assert clustered.e["vce"] == "cluster"
    assert clustered.e["vcetype"] == "Robust"
    assert clustered.cov_type == "CLUSTER"


def test_the_nonrobust_fit_reports_oim(clustered, frame) -> None:
    plain = _fit(frame)
    assert plain.e["vce"] == "oim"
    # EMPTY, not "OIM": the default information-matrix variance gets no display name, which is
    # what keeps the plain table's header cased ``Std. err.`` with no banner row.
    assert plain.e["vcetype"] == ""
    assert plain.cov_type == "NONROBUST"


def test_the_robust_fit_reports_ml_robust(frame) -> None:
    robust = _fit(frame, "robust")
    assert robust.e["vce"] == "robust"
    assert robust.e["vcetype"] == "Robust"
    assert robust.cov_type == "ML_ROBUST"


def test_the_cluster_note_and_robust_banner_are_printed(clustered) -> None:
    """Stata's two display consequences of a clustered VCE, both measured.

        1. ``(Std. err. adjusted for 5 clusters in g)`` right-aligned above the rule.
        2. a ``Robust`` banner row, and the lower-case ``std. err.`` column header.
    """

    assert clustered.e["N_clust"] == 5.0
    assert clustered.e["_cluster_names"] == ["g"]
    text = clustered.summary()
    assert "(Std. err. adjusted for 5 clusters in g)" in text
    assert "Robust" in text
    assert "Log pseudolikelihood" in text


def test_the_wald_test_is_rank_limited_and_reports_a_dot(clustered) -> None:
    """With G=5 the cluster meat has rank 4, so Stata prints ``Wald chi2(0) = .``.

    Asserted because the obvious implementation -- reuse the slope-block Wald that ``robust``
    uses -- prints ``Wald chi2(4) = <number>`` here, which is a claim the rank-deficient matrix
    cannot support.  Measured across G = 3,4,5,6,7,8,10,20,35,69:
    ``e(df_m) = max(rank(e(V)) - 4, 0)``, and the statistic is a literal dot while
    ``df_m < 4``.
    """

    assert clustered.e["chi2type"] == "Wald"
    assert clustered.e["df_m"] == 0.0
    assert np.isnan(float(clustered.e["chi2"]))
    assert "." in clustered.summary()


def test_a_well_identified_cluster_count_gets_a_real_wald(frame) -> None:
    """``g35`` gives 35 clusters -> rank 8 -> ``e(df_m) = 4`` and a finite statistic.

    Stata: ``Wald chi2(4) = 4.551735140885328``, and recomputing ``b_s' V_ss^-1 b_s`` from Stata's
    own ``b`` and ``e(V)`` reproduces that to the last digit -- which is what proves the
    OFF-DIAGONALS of the cluster matrix, not just its diagonal, agree.

    ``rel=1e-6`` rather than tighter, and the residual is ACCOUNTED FOR rather than waved at: our
    ``V`` differs from Stata's ``e(V)`` by at most 7.2e-08 relative, and feeding Stata's own ``b``
    to our ``V`` moves the statistic from 4.551735140885327 to 4.551734993878437 (7.6e-08
    relative).  The formula is exact; the inputs are the limit.  The rejected factors
    (``n/(n-1)`` and ``G/(G-1)*n/(n-1)``) are 9.9% and 0.7% out, far outside this tolerance.
    """

    data = frame.copy()
    data["g35"] = (data.index % 35) + 1
    fitted = _fit(data, "cluster", groups="g35")
    assert float(fitted.e["chi2"]) == pytest.approx(4.551735140885328, rel=1e-6)
    assert float(fitted.e["df_m"]) == 4.0
    assert float(fitted.e["N_clust"]) == 35.0


# --------------------------------------------------------------------------- refusals
def test_missing_groups_is_refused_and_says_what_to_pass(frame) -> None:
    with pytest.raises(ValueError, match=r"cov_kwds.*groups"):
        ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit(cov_type="cluster")


def test_wrong_length_groups_is_refused(frame) -> None:
    """Refused rather than sliced: a mis-aligned cluster id clusters the wrong rows and still
    returns a plausible matrix, which is the worst possible failure mode here."""

    with pytest.raises(ValueError, match="observations"):
        ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit(
            cov_type="cluster", cov_kwds={"groups": np.arange(5)}
        )


def test_a_single_cluster_is_refused_rather_than_dividing_by_zero(frame) -> None:
    """``G/(G-1)`` with ``G = 1`` is a division by zero; the meat is also rank one.

    Raises a clear error instead of returning ``inf``/``NaN`` standard errors.
    """

    with pytest.raises(ValueError, match="at least two clusters"):
        ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit(
            cov_type="cluster", cov_kwds={"groups": np.ones(len(frame), dtype=int)}
        )


def test_groups_under_any_accepted_spelling_work(frame) -> None:
    """``groups``/``clusters``/``cluster`` must all reach the same estimator.

    The package's shared accessor accepts all three; requiring exactly one spelling made a
    correct call fail when it moved between families (``vce/dispatch.py``).
    """

    reference = _errors(_fit(frame, "cluster"))
    for spelling in ("groups", "clusters", "cluster"):
        fitted = ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit(
            cov_type="cluster", cov_kwds={spelling: frame["g"]}
        )
        errors = _errors(fitted)
        for name in STATA_CLUSTER_SE:
            assert errors[name] == pytest.approx(reference[name], rel=1e-12), (spelling, name)


def test_an_unsupported_cov_type_is_still_refused(frame) -> None:
    with pytest.raises(ValueError, match="cov_type must be one of"):
        ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit(cov_type="hc3")
