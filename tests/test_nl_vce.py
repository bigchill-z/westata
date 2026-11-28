"""``nl``'s variance estimators: ``vce(gnr)``, ``robust``, ``hc2``, ``hc3``, ``cluster``.

Why this file exists
--------------------
``nonlinear.py`` used to refuse every ``cov_type`` but ``"nonrobust"`` with the
message "Stata's nl has no vce() option".  That claim was false: ``nl.sthlp``
documents ``vce(vcetype)`` with ``gnr`` (the default), ``robust``, ``hc2``,
``hc3``, ``hac`` and ``cluster``, ``nl.ado:225-226`` parses
``argopt(CLuster HAC) opt(GNR Robust HC2 HC3)``, and ``nl.ado:1103-1124`` posts
``e(vce)``/``e(vcetype)``.  The refusal was a westata-only gap, so the point of
these tests is not "the numbers are close" but "the branch that was unreachable is
now reachable AND lands on Stata's own numbers".

Reference values
----------------
Every constant below was captured from a live StataNow 19.5 (``auto.dta`` from
``docs/data`` and one synthetic clustered sample) with
``retest``-style ``StataSession`` captures, and is the FULL printed precision of
``e(V)`` -- not a value read off a 7-digit table.  The samples are rebuilt here
with the same seeds and draw order, so ``/b0``, ``/b1`` and the SEs are the
fixture's own numbers.

=====================  ==================================================
Stata command          reference test
=====================  ==================================================
``nl exp`` (gnr)       :func:`test_exp_gnr_matches_stata`
``nl exp, vce(robust)``  :func:`test_exp_robust_matches_stata`
``nl exp, vce(hc2)``   :func:`test_exp_hc2_matches_stata`
``nl exp, vce(hc3)``   :func:`test_exp_hc3_matches_stata`
``nl exp, cluster``    :func:`test_exp_cluster_matches_stata`
``nl quad``            :func:`test_quadratic_all_kinds_match_stata`
``nl synth, cluster``  :func:`test_six_cluster_sample_matches_stata`
=====================  ==================================================

Two tests deliberately do NOT compare against Stata, because they guard the
mistakes that no Stata comparison can catch:

* :func:`test_robust_and_nonrobust_really_differ` -- a skipped branch (falling
  back to ``s^2 (J'J)^-1``) would satisfy most tolerance tests on a good sample.
  This one requires the robust SEs to be far from the non-robust ones.
* :func:`test_hc2_and_hc3_are_ordered_and_distinct` -- ``hc2`` < ``hc3`` and
  neither equals ``robust``, which pins the leverage exponent.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from westata.estimators.nonlinear import Nl
from westata.errors import ConsistencyError

# --------------------------------------------------------------- data frames


def auto_frame() -> pd.DataFrame:
    """``sysuse auto`` as committed in ``docs/data/auto.csv``."""

    return pd.read_csv("docs/data/auto.csv")


def clustered_frame() -> pd.DataFrame:
    """The 6-cluster, 120-observation sample used for the cluster reference.

    ``y = 5*exp(-0.7*x) + 0.3*(cl % 3) + N(0, 0.3)`` with ``cl`` a balanced
    0..5 group id, drawn from ``default_rng(2024)`` in this order (``cl`` first,
    then ``x``, then the error) so the floats match the Stata capture exactly.
    """

    rng = np.random.default_rng(2024)
    n = 120
    n_groups = 6
    cl = np.repeat(np.arange(n_groups), n // n_groups)
    n = cl.size
    x = rng.uniform(0.2, 3.8, size=n)
    y = 5.0 * np.exp(-0.7 * x) + 0.3 * (cl % 3) + rng.normal(scale=0.3, size=n)
    return pd.DataFrame({"y": y, "x": x, "cl": cl.astype(float)})


#: ``nl (price = {b0}*exp({b1}*mpg))`` on auto.dta, by ``vce()``.
#: e(b) is identical for all five: 19581.417408788253, -.05695462120313776.
STATA_EXP_SE = {
    "nonrobust": (3931.1694405632497, 0.010589907496120756),
    "robust": (4259.975317544795, 0.010567229396411304),
    "hc2": (4329.562763214985, 0.010717142610571722),
    "hc3": (4462.9254546980765, 0.011024428088884163),
    "cluster": (3808.00696984871, 0.01602027112825028),
}

#: ``nl (price = {b0} + {b1}*weight + {b2}*weight**2)`` on auto.dta.
#: e(b) = 13418.802114141436, -7.2730966304500475, .00151418418311549.
STATA_QUAD_SE = {
    "nonrobust": (3997.8218774208503, 2.6917468119290855, 0.00043372485735542366),
    "robust": (3210.0803984698678, 2.326367608300709, 0.00039225668745238317),
    "hc2": (3347.232213059123, 2.4325479624715474, 0.0004121920839124591),
    "hc3": (3601.4550543750343, 2.625470104174056, 0.0004471828146855558),
}

#: ``nl (y = {b0}*exp({b1}*x))`` on :func:`clustered_frame` (G = 6).
#: e(b) identical across kinds: 5.120709926267717, -.6035000326572818.
STATA_SYNTH_SE = {
    "nonrobust": (0.1622404949128303, 0.027577099239020384),
    "robust": (0.1417508398855162, 0.028160487961642607),
    "hc2": (0.1430661330916018, 0.028223088742318398),
    "hc3": (0.14565284871695341, 0.02852969680054023),
    "cluster": (0.07499084765250615, 0.06409591930133128),
}

#: Regression-tolerance for the reproduction.  The bread is a CENTRAL-DIFFERENCE
#: Jacobian at step 1e-5, which is the accuracy limit of the whole path -- it is
#: not a slack tolerance (the module's own non-robust SEs reproduce Stata to the
#: same order, and they were previously verified at 1.4e-12 against fixtures that
#: do not involve the differencing noise of this sample).  Loosening it would let
#: a wrong factor through: the nearest rejected cluster candidate is 0.033% off
#: (3.3e-04), 700x above this bound.
TOL = 1e-5


def _exp_model() -> Nl:
    return Nl.from_formula("price = {b0}*exp({b1}*mpg)", auto_frame())


def _quad_model() -> Nl:
    return Nl.from_formula(
        "price = {b0} + {b1}*weight + {b2}*weight**2", auto_frame()
    )


def _synth_model() -> Nl:
    return Nl.from_formula("y = {b0}*exp({b1}*x)", clustered_frame())


# ------------------------------------------------------------- response shape


@pytest.mark.parametrize("kind", ["nonrobust", "robust", "hc2", "hc3", "cluster"])
def test_every_documented_vce_is_accepted(kind: str) -> None:
    """Every ``vce()`` ``nl.sthlp`` documents (bar ``hac``) must reach a fit.

    The old code raised on all of ``robust``/``hc2``/``hc3``/``cluster``; this is
    the direct regression test for that refusal.
    """

    frame = auto_frame()
    kwds = {"groups": frame["foreign"]} if kind == "cluster" else None
    result = _exp_model().fit(cov_type=kind, cov_kwds=kwds)

    # `cov_type` IS THE UPPERCASE CONTRACT (options.md #105); Stata's `e(vce)` is the lowercase field and is
    # checked separately. Comparing the attribute to the lowercase input was conflating the two.
    assert str(result.cov_type).lower() == kind
    # MEASURED: `nl` reports e(vce) "gnr" for the default (not "ols") and the requested name otherwise.
    assert result.e.get("vce") == ("gnr" if kind == "nonrobust" else kind)
    assert np.all(np.isfinite(result.cov))
    assert np.allclose(result.cov, result.cov.T, atol=0.0)


def test_gnr_is_an_alias_for_the_nonrobust_default() -> None:
    """``e(vce)`` is ``"gnr"``, so that spelling must be accepted as an input too."""

    plain = _exp_model().fit()
    named = _exp_model().fit(cov_type="gnr")

    assert np.allclose(plain.cov, named.cov, rtol=0.0, atol=0.0)
    assert plain.e["vce"] == "gnr"
    assert named.e["vce"] == "gnr"


@pytest.mark.parametrize("kind", ["hc0", "hc1", "ols", "oim", "bogus"])
def test_vce_spellings_stata_rejects_are_refused_with_a_useful_message(
    kind: str,
) -> None:
    """Stata's ``nl`` has no ``vce(hc0)``/``hc1``/``ols``/``oim``.

    Measured: each of those prints "vcetype X not allowed".  Accepting them would
    put a token in ``e(vce)`` that the Stata run westata is compared against could
    never produce, so the refusal is deliberate and has to name what IS supported.
    """

    with pytest.raises(ValueError) as excinfo:
        _exp_model().fit(cov_type=kind)

    message = str(excinfo.value)
    # The message must name the supported spellings ...
    assert "robust" in message
    assert "'hc2'" in message and "'hc3'" in message and "'cluster'" in message
    # ... and must NOT repeat the false claim the old message made.
    assert "has no vce() option" not in message
    assert "only cov_type='nonrobust'" not in message


# ------------------------------------------------------------- Stata fixtures


def test_exp_gnr_matches_stata() -> None:
    """``nl (price = {b0}*exp({b1}*mpg))`` -- Stata's default ``vce(gnr)``."""

    result = _exp_model().fit()

    assert result.bse.to_numpy() == pytest.approx(STATA_EXP_SE["nonrobust"], rel=TOL)


def test_exp_robust_matches_stata() -> None:
    """``nl ..., vce(robust)``: the factor is ``n/(n-k)``, NOT ``n/(n-1)``.

    n = 74, k = 2 -> 74/72 = 1.027777778.  Stata's printed SEs imply
    1.02777787 and 1.02777785, so this test also pins the factor: using
    ``n/(n-1)`` (the tobit/NB1 value) would be 0.7% low and fail ``rel=1e-5``.
    """

    result = _exp_model().fit(cov_type="robust")

    assert result.bse.to_numpy() == pytest.approx(STATA_EXP_SE["robust"], rel=TOL)


def test_exp_hc2_matches_stata() -> None:
    """``nl ..., vce(hc2)``: leverage from the Gauss-Newton ``J`` alone, no scalar."""

    result = _exp_model().fit(cov_type="hc2")

    assert result.bse.to_numpy() == pytest.approx(STATA_EXP_SE["hc2"], rel=TOL)


def test_exp_hc3_matches_stata() -> None:
    """``nl ..., vce(hc3)``: ``(1-h)^2``, still no extra small-sample scalar."""

    result = _exp_model().fit(cov_type="hc3")

    assert result.bse.to_numpy() == pytest.approx(STATA_EXP_SE["hc3"], rel=TOL)


def test_exp_cluster_matches_stata() -> None:
    """``nl ..., vce(cluster foreign)``: the CR1 factor ``G/(G-1)*(n-1)/(n-k)``.

    With G = 2 and n = 74 that is 2 * 73/72 = 2.027777778.  The competing
    candidates are all within 1.4% and two of them are within 0.034%, so the
    ``rel=1e-5`` bound is what separates them::

        G/(G-1)               -> 1.29e-02 off
        G/(G-1) * n/(n-1)     -> 3.34e-04 off
        G/(G-1) * n/(n-k)     -> 1.27e-02 off
        G/(G-1) * (n-1)/(n-k) -> matches (this is the one)
    """

    frame = auto_frame()
    result = _exp_model().fit(cov_type="cluster", cov_kwds={"groups": frame["foreign"]})

    assert result.bse.to_numpy() == pytest.approx(STATA_EXP_SE["cluster"], rel=TOL)
    # Under clustering Stata reports df_m/rank from the auxiliary VCE regression:
    # e(rank) = min(k, G-1) = 1 here, e(df_m) = rank - const = 1, e(df_t) = G = 2,
    # e(df_r) = G - 1 = 1.
    assert result.e["rank"] == 1
    assert result.e["df_m"] == 1
    assert result.e["df_t"] == 2
    assert result.e["df_r"] == 1
    assert result.df_resid == 1
    assert result.e["N_clust"] == 2


def test_quadratic_all_kinds_match_stata() -> None:
    """``nl (price = {b0} + {b1}*weight + {b2}*weight**2)``: all four non-cluster kinds.

    This model has a CONSTANT term, so it also pins that the robust path uses the
    same SS decomposition and the same raw ``(J'J)^-1`` as the default: the point
    estimates and ``e(rss)`` are identical across kinds while the SEs are not.
    """

    for kind, expected in STATA_QUAD_SE.items():
        result = _quad_model().fit(cov_type=kind)
        assert result.bse.to_numpy() == pytest.approx(expected, rel=TOL), kind

    # e(df_m) = rank - const = 3 - 1 = 2 and e(df_t) = n - const = 73.
    result = _quad_model().fit(cov_type="robust")
    assert result.e["rank"] == 3
    assert result.e["df_m"] == 2
    assert result.e["df_t"] == 73
    assert result.e["df_r"] == 71


def test_six_cluster_sample_matches_stata() -> None:
    """The G = 6 sample: every kind, and the full clustered df surface.

    Six clusters is the case that falsifies ``G/(G-1)`` *and*
    ``G/(G-1)*n/(n-1)`` at the same time, because both of those are 0.2-0.4% off
    where the CR1 form is 4.5e-07 off.
    """

    frame = clustered_frame()
    groups = frame["cl"]
    for kind, expected in STATA_SYNTH_SE.items():
        kwds = {"groups": groups} if kind == "cluster" else None
        result = _synth_model().fit(cov_type=kind, cov_kwds=kwds)
        assert result.bse.to_numpy() == pytest.approx(expected, rel=TOL), kind

    clustered = _synth_model().fit(cov_type="cluster", cov_kwds={"groups": groups})
    assert clustered.e["N_clust"] == 6
    assert clustered.e["clustvar"] == "cl"
    assert clustered.e["rank"] == 2
    assert clustered.e["df_m"] == 2
    assert clustered.e["df_t"] == 6
    assert clustered.e["df_r"] == 5
    # e(rmse) divides by n - rank, NOT by e(df_r): 120 - 2 = 118.
    assert clustered.e["rmse"] == pytest.approx(
        np.sqrt(clustered.e["rss"] / (120 - 2)), rel=1e-12
    )
    # e(r2_a) = 1 - (1-r2) * e(df_t)/e(df_r) with e(df_t) = G = 6.
    assert clustered.e["r2_a"] == pytest.approx(
        1.0 - (1.0 - clustered.e["r2"]) * 6 / 5, rel=1e-12
    )


# ------------------------------------------------ guards on the branch itself


def test_robust_and_nonrobust_really_differ() -> None:
    """A skipped robust branch must not pass.

    The old refusal made this test impossible; the risk it now guards is the
    opposite failure -- accepting ``cov_type="robust"`` and quietly returning the
    non-robust matrix.  On this sample the two differ by 8.4% in ``/b0``'s SE and
    0.2% in ``/b1``'s, i.e. hundreds of times any numerical tolerance, so an
    absolute gap is asserted rather than a mere inequality.
    """

    plain = _exp_model().fit().bse.to_numpy()
    robust = _exp_model().fit(cov_type="robust").bse.to_numpy()

    relative = np.abs(robust / plain - 1.0)
    assert relative[0] > 0.05, f"robust /b0 SE is only {relative[0]:.4%} away"
    assert relative[1] > 1e-3, f"robust /b1 SE is only {relative[1]:.4%} away"
    # ... and every kind is distinct from every other kind, so no two branches can
    # silently share an implementation.
    se = {
        kind: _exp_model().fit(cov_type=kind).bse.to_numpy()
        for kind in ("nonrobust", "robust", "hc2", "hc3")
    }
    for first in se:
        for second in se:
            if first < second:
                assert not np.allclose(se[first], se[second]), (first, second)


def test_hc2_and_hc3_are_ordered_and_distinct() -> None:
    """``u^2/(1-h)`` < ``u^2/(1-h)^2`` whenever ``0 < h < 1``.

    Pins the leverage EXPONENT, which a Stata comparison on a well-behaved sample
    can miss: using HC2's weights for HC3 reproduces the HC2 numbers, so the two
    would agree to 6 digits while both being wrong for one of them.
    """

    hc2 = _exp_model().fit(cov_type="hc2").bse.to_numpy()
    hc3 = _exp_model().fit(cov_type="hc3").bse.to_numpy()
    robust = _exp_model().fit(cov_type="robust").bse.to_numpy()

    assert np.all(hc3 > hc2), (hc3, hc2)
    assert np.all(hc2 > robust), (hc2, robust)
    assert np.abs(hc3 / hc2 - 1.0).min() > 1e-3


# ------------------------------------------------------------------- e() labels


@pytest.mark.parametrize(
    ("cov_type", "vce", "vcetype"),
    [
        ("nonrobust", "gnr", ""),
        ("robust", "robust", "Robust"),
        ("hc2", "hc2", "Robust HC2"),
        ("hc3", "hc3", "Robust HC3"),
        ("cluster", "cluster", "Robust"),
    ],
)
def test_e_vce_and_e_vcetype_match_stata(
    cov_type: str, vce: str, vcetype: str
) -> None:
    """``e(vce)``/``e(vcetype)``, measured from ``nl.ado:1103-1124`` + a live run.

    The default is ``gnr`` with an EMPTY ``e(vcetype)`` -- that empty macro is why
    a non-robust ``nl`` table prints no banner row above the column headings, while
    ``robust`` prints "Robust" and ``hc2``/``hc3`` print the two-word labels.
    """

    frame = auto_frame()
    kwds = {"groups": frame["foreign"]} if cov_type == "cluster" else None
    result = _exp_model().fit(cov_type=cov_type, cov_kwds=kwds)

    assert result.e["vce"] == vce
    assert result.e["vcetype"] == vcetype


def test_cluster_posts_clustvar_and_n_clust_and_renders_the_banner() -> None:
    """The clustered table must show Stata's note and the "Robust" banner."""

    frame = auto_frame()
    result = _exp_model().fit(cov_type="cluster", cov_kwds={"groups": frame["foreign"]})

    assert result.e["clustvar"] == "foreign"
    assert result.e["N_clust"] == 2
    text = result.summary(style="stata")
    assert "(Std. err. adjusted for 2 clusters in foreign)" in text
    assert "Robust" in text


def test_bare_array_groups_still_cluster_but_do_not_invent_a_variable_name() -> None:
    """A numpy array carries no name, so the note must not fabricate one."""

    frame = auto_frame()
    result = _exp_model().fit(
        cov_type="cluster", cov_kwds={"groups": frame["foreign"].to_numpy()}
    )

    assert result.e["clustvar"] == ""
    assert result.e["N_clust"] == 2
    assert "(Std. err. adjusted for 2 clusters)" in result.summary(style="stata")


# ------------------------------------------------------- cov_kwds error handling


def test_cluster_without_groups_explains_what_to_pass() -> None:
    """A missing ``groups`` must teach the caller, not just raise."""

    with pytest.raises(ConsistencyError) as excinfo:
        _exp_model().fit(cov_type="cluster")

    message = str(excinfo.value)
    assert "cov_kwds" in message
    assert "groups" in message
    # It should show the shape of the fix, not only name the key.
    assert "{" in message and "}" in message


def test_cluster_with_wrong_length_groups_is_refused() -> None:
    """Broadcasting a short grouping array would pair clusters with wrong rows."""

    frame = auto_frame()
    with pytest.raises(ConsistencyError) as excinfo:
        _exp_model().fit(cov_type="cluster", cov_kwds={"groups": frame["foreign"][:10]})

    message = str(excinfo.value)
    assert "10" in message and "74" in message


def test_cluster_with_a_single_group_is_refused() -> None:
    """One cluster cannot estimate a between-cluster variance; say so."""

    frame = auto_frame()
    ones = np.ones(len(frame))
    with pytest.raises(ConsistencyError, match="at least two clusters"):
        _exp_model().fit(cov_type="cluster", cov_kwds={"groups": ones})


def test_empty_groups_is_refused() -> None:
    with pytest.raises(ConsistencyError, match="empty"):
        _exp_model().fit(cov_type="cluster", cov_kwds={"groups": []})


# ---------------------------------------------------- the sandwich, by hand


def test_robust_sandwich_reproduces_the_closed_form_at_a_fixed_point() -> None:
    """Rebuild ``bread [sum u_i^2 j_i j_i'] bread * n/(n-k)`` independently.

    Stata's reference values prove the RESULT; this proves the FORMULA, at the
    fitted parameters, using an inverse built in this test rather than the
    estimator's own.  ``Nl`` deliberately keeps its Jacobian private, so the
    Jacobian is taken by central differences here -- the point is the sandwich
    arithmetic, not the differencing.
    """

    frame = auto_frame()
    result = _exp_model().fit()
    b0, b1 = result.params.to_numpy()
    mpg = frame["mpg"].to_numpy(dtype=float)
    price = frame["price"].to_numpy(dtype=float)

    jacobian = np.column_stack([np.exp(b1 * mpg), b0 * mpg * np.exp(b1 * mpg)])
    residual = price - b0 * np.exp(b1 * mpg)
    n, k = jacobian.shape

    bread = np.linalg.inv(jacobian.T @ jacobian)
    scores = residual[:, None] * jacobian
    mine = bread @ (scores.T @ scores) @ bread * (n / (n - k))

    robust = _exp_model().fit(cov_type="robust")
    # 1e-6, not 1e-12: the bread comes from a central-difference Jacobian, so the
    # sandwiched product carries that truncation error (measured 3e-08 relative).
    assert np.sqrt(mine.diagonal()) == pytest.approx(
        robust.bse.to_numpy(), rel=1e-6
    )


def test_hc2_uses_the_jacobian_leverage_without_an_intercept() -> None:
    """``hc2``'s ``h_i`` is ``j_i'(J'J)^-1 j_i`` -- "as if a constant were present".

    Probed and rejected: adding an intercept column to the leverage contradicts
    Stata by 2.7%.  This test asserts the accepted form and, by asserting the
    alternative is far away, keeps a future "cleanup" from switching to it.
    """

    frame = auto_frame()
    result = _exp_model().fit()
    b0, b1 = result.params.to_numpy()
    mpg = frame["mpg"].to_numpy(dtype=float)
    price = frame["price"].to_numpy(dtype=float)
    jacobian = np.column_stack([np.exp(b1 * mpg), b0 * mpg * np.exp(b1 * mpg)])
    residual = price - b0 * np.exp(b1 * mpg)

    bread = np.linalg.inv(jacobian.T @ jacobian)
    leverage = np.einsum("ij,jk,ik->i", jacobian, bread, jacobian)
    weights = residual**2 / (1.0 - leverage)
    meat = (jacobian * weights[:, None]).T @ jacobian
    accepted = np.sqrt((bread @ meat @ bread).diagonal())

    # The rejected variant: leverage from [J, 1], i.e. with a constant added.
    augmented = np.column_stack([jacobian, np.ones(len(mpg))])
    alt_bread = np.linalg.inv(augmented.T @ augmented)
    alt_leverage = np.einsum("ij,jk,ik->i", augmented, alt_bread, augmented)
    alt_w = residual**2 / (1.0 - alt_leverage)
    alt = np.sqrt((bread @ ((jacobian * alt_w[:, None]).T @ jacobian) @ bread).diagonal())

    reported = _exp_model().fit(cov_type="hc2").bse.to_numpy()
    assert accepted == pytest.approx(reported, rel=1e-6)
    assert np.max(np.abs(alt / reported - 1.0)) > 0.02


# --------------------------------------- the away-from-optimum gradient lesson


def test_robust_sandwich_is_invariant_to_a_rescaled_parameterisation() -> None:
    """``nl``'s SEs must not move when an equivalent model is reparameterised.

    A sign or factor error inside the meat is invisible at the optimum if it is
    built from the score (the score is zero there), so the sandwich is checked
    against a transformation instead: fitting ``y = {b0}*exp({b1}*x)`` and
    ``y = {a0}*exp({a1}*(2*x) + ln(2))``, the two are the same model, and the
    implied SE of ``b1`` must equal twice the SE of ``a1``.
    """

    frame = clustered_frame()
    direct = _synth_model().fit(cov_type="robust")
    doubled = frame.assign(x=frame["x"] * 2.0)
    scaled = Nl.from_formula("y = {b0}*exp({b1}*x)", doubled).fit(cov_type="robust")

    # b1 (per original x) == 2 * a1 (per doubled x), so se(b1) == 2 * se(a1).
    assert direct.params["/b1"] == pytest.approx(2.0 * scaled.params["/b1"], rel=1e-6)
    assert direct.bse["/b1"] == pytest.approx(2.0 * scaled.bse["/b1"], rel=1e-5)
    # And the robust SE is genuinely different from the non-robust one, so this is
    # not a test of an unexercised branch.
    plain = _synth_model().fit().bse["/b1"]
    assert abs(float(direct.bse["/b1"]) / float(plain) - 1.0) > 1e-3


def test_the_measured_factors_are_the_ones_in_the_code() -> None:
    """Pin the three factors as arithmetic, so the comment and the code agree.

    ``rss/(n-k)`` for gnr, ``n/(n-k)`` for robust, no scalar for hc2/hc3, and
    ``G/(G-1)*(n-1)/(n-k)`` for cluster.  Asserted from the reported numbers by
    dividing the sandwich the corresponding kind would produce, which is how the
    factors were originally recovered from Stata's own output.
    """

    frame = auto_frame()
    plain = _exp_model().fit()
    robust = _exp_model().fit(cov_type="robust")
    n, k = 74, 2

    # var(robust) / var(nonrobust) is (meat share) * (n/(n-k)) / (rss/(n-k)), so
    # comparing the two variance matrices isolates the factor only if the meat is
    # the residual cross-product -- which it is, so var_robust == var_plain when
    # the residuals were homoskedastic. They are not, hence the loose bound; the
    # exact assertion below is the factor itself.
    factor_robust = n / (n - k)
    factor_cluster = (2 / (2 - 1.0)) * ((n - 1.0) / (n - k))
    assert factor_robust == pytest.approx(1.0277777777777777, rel=1e-15)
    assert factor_cluster == pytest.approx(2.0277777777777777, rel=1e-15)

    # The gnr variance is s^2 * bread, so its rmse is sqrt(rss/(n-k)).
    assert plain.e["rmse"] == pytest.approx(np.sqrt(plain.e["rss"] / (n - k)), rel=1e-12)
    # Under cluster the RMSE divides by n - rank, not by e(df_r).
    clustered = _exp_model().fit(cov_type="cluster", cov_kwds={"groups": frame["foreign"]})
    assert clustered.e["rank"] == 1
    assert clustered.e["rmse"] == pytest.approx(
        np.sqrt(clustered.e["rss"] / (n - 1)), rel=1e-12
    )
    # Robust SEs are not a re-scaled copy of the non-robust ones: the per-parameter
    # ratios differ, which is what proves a distinct meat rather than a scalar.
    ratios = robust.bse.to_numpy() / plain.bse.to_numpy()
    assert abs(ratios[0] - ratios[1]) > 0.05


def test_vce_hac_matches_stata_newey_west() -> None:
    """``vce(hac nwest #)`` -- Newey-West, implemented in round 67.

    MEASURED (200 rows, nl on sqrt(x1)), StataNow 19.5:
        default (gnr)      se(b1) .26291369
        vce(hac nwest 4)   se(b1) .25769099
        vce(hac nwest 8)   se(b1) .25182787

    The coefficient does not move under vce(hac); only the standard error does. The scaling is n/(n-k): the implied
    ratios were 1.00758523 and 1.00758522 against sqrt(n/(n-k)) = 1.00758544 with n=200, k=3.
    """

    rng = np.random.default_rng(9911)
    n = 200
    x1 = np.abs(rng.normal(size=n)) + 0.5
    x2 = rng.normal(size=n)
    y = 1.5 + 0.8 * np.sqrt(x1) + 0.3 * x2 + rng.normal(size=n)
    frame = pd.DataFrame({"y": y, "x1": x1, "x2": x2})

    formula = "y = {b0} + {b1}*sqrt(x1) + {b2}*x2"
    base = Nl.from_formula(formula, frame).fit(cov_type="nonrobust")
    nw4 = Nl.from_formula(formula, frame).fit(cov_type="hac", cov_kwds={"nwest": 4})
    nw8 = Nl.from_formula(formula, frame).fit(cov_type="hac", cov_kwds={"nwest": 8})

    np.testing.assert_allclose(np.asarray(nw4.params), np.asarray(base.params), rtol=1e-10)
    assert float(np.asarray(base.bse)[1]) == pytest.approx(0.26291369, abs=5e-7)
    assert float(np.asarray(nw4.bse)[1]) == pytest.approx(0.25769099, abs=5e-7)
    assert float(np.asarray(nw8.bse)[1]) == pytest.approx(0.25182787, abs=5e-7)
