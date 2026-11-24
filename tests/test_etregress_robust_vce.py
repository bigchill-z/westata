"""`etregress`'s `vce(robust)` and `vce(cluster)` — measured against live StataNow 19.5.

`docs/OPTION_COVERAGE_AUDIT.md` listed `etregress` among the commands that accepted only
``nonrobust``. `EndogenousTreatmentRegress._fit_ml` refused the rest with

    ValueError: etregress: only cov_type='nonrobust' is implemented for method='ml'

WHAT STATA ACTUALLY DOES, re-measured rather than assumed. `etregress y x, treat(t = z)`:

==================================  ====================  ==============================================
command                             Stata                 note
==================================  ====================  ==============================================
(no vce option)                     accepted              e(vce)="oim",     e(vcetype)=""
``vce(oim)``                        accepted              same as the default
``vce(robust)``                     accepted              e(vce)="robust",  e(vcetype)="Robust"
``vce(cluster grp)``                **accepted**          e(vce)="cluster", e(vcetype)="Robust"
``vce(hc2)``                        r(198)                "vcetype hc2 not allowed"
``twostep vce(robust)``             r(198)                "vcetype robust not allowed"
``twostep vce(cluster grp)``        r(198)                "vcetype cluster not allowed"
``mle``                             r(198)                "option mle not allowed"
==================================  ====================  ==============================================

So cluster IS supported by Stata for the default method (the brief that prompted this file
said to check before implementing, and the answer is yes), and the two-step refusals are
Stata's own behaviour rather than a gap in this package.

THE FORMULA:

    robust   V = A^-1 (sum_i s_i s_i')    A^-1 * n/(n-1)
    cluster  V = A^-1 (sum_g S_g S_g')    A^-1 * G/(G-1)

with A = -Hessian and s_i the per-observation score of the joint likelihood over
``[beta(k), gamma(m), athrho, lnsigma]``.

THE FACTOR WAS MEASURED, NOT COPIED. error.md #39 records that the sandwich factor differs
per command, and the measured set already contained n/(n-1), n/(n-k), n/(n-1) again and
(N-1)/(N-K)*G/(G-1). Method: rebuild the raw sandwich ``A^-1 meat A^-1`` at STATAS's own
printed ``e(b)``, then solve for the scalar each printed standard error implies,
``implied = (se_stata/se_raw)^2``. All seven parameters agree on the same scalar:

    n = 400:  y:x 1.0025068  y:1.t 1.0024967  y:_cons 1.0024931  t:z 1.0025194
              t:_cons 1.0025119  /athrho 1.0025012  /lnsigma 1.0025080
              n/(n-1) = 1.00250627   <-- matches;  n/(n-7) = 1.01781170 is 1.5% away
    n = 250:  all seven in 1.0040173..1.0040900;  n/(n-1) = 1.00401606

Varying n moves the implied scalar with n/(n-1): at n=250 the two candidates differ by 2.5%,
far outside the ~1e-5 measurement spread. The "n" is therefore the FULL sample (400), not the
treated count (248) -- ``248/247 = 1.00404858`` is 0.15% from the measured 1.0025 and is
refuted. The "1" is a constant: neither the outcome equation's k=3 nor the parameter count
k+m+2=7 appears, and neither does the treatment equation's m=2.

``G/(G-1)`` alone for cluster, with G = 40: the seven implied scalars are
1.0255508..1.0256771 (mean 1.0256154) against G/(G-1) = 1.02564103, while
G/(G-1)*(N-1)/(N-7) = 1.05252599 is 2.6% away.

WHAT THE FINAL IMPLEMENTATION REPRODUCES: Stata's robust standard errors to <= 4.7e-08
relative at n=400 and <= 2.5e-08 at n=250; its clustered ones to <= 4.4e-08.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

# ---------------------------------------------------------------- StataNow 19.5 reference
#: The exact data both sides are estimated on. Regenerated, not pasted: the seed is asserted
#: against Stata's own e(b) below, so a silently different sample cannot pass.
SEED = 777
N = 400


def _sample(n: int = N, seed: int = SEED) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for _ in range(n):
        z = rng.normal()
        x = rng.normal()
        treatment_index = 0.4 + 0.7 * z + rng.normal()
        treated = treatment_index > 0
        y = 1.0 + 2.0 * x + 1.2 * treated + rng.normal()
        rows.append({"y": y, "x": x, "z": z, "t": int(treated)})
    return pd.DataFrame(rows)


#: Stata parameter order -> this package's ``param_names``. Stata prints ``y:1.t``; the
#: factor-variable notation is what ``1.`` means, and this package calls the column ``t``.
PARAMETER = {
    "y:x": "y:x",
    "y:1.t": "y:t",
    "y:_cons": "y:Intercept",
    "t:z": "treat:z",
    "t:_cons": "treat:Intercept",
    "/athrho": "/athrho",
    "/lnsigma": "/lnsigma",
}

#: Coefficients and standard errors, verbatim from ``matrix list e(b)``/``e(V)`` in a live
#: session (17 significant digits), so a 1e-8 tolerance is a real test rather than a formality.
STATA = {
    "nonrobust": {
        "coef": {
            "y:x": 2.063223964859834,
            "y:1.t": 1.1146580986457406,
            "y:_cons": 1.051914108130102,
            "t:z": 0.7792619160340714,
            "t:_cons": 0.4039614524275538,
            "/athrho": 0.07978957795644516,
            "/lnsigma": 0.04708136849417143,
        },
        "se": {
            "y:x": 0.053056976690342955,
            "y:1.t": 0.2076575639940773,
            "y:_cons": 0.13901005021322052,
            "t:z": 0.0863312770314652,
            "t:_cons": 0.07189067441757997,
            "/athrho": 0.13300509529804178,
            "/lnsigma": 0.0356723519470299,
        },
    },
    "robust": {
        "coef": {
            "y:x": 2.063223964859834,
            "y:1.t": 1.1146580986457406,
            "y:_cons": 1.051914108130102,
            "t:z": 0.7792619160340714,
            "t:_cons": 0.4039614524275538,
            "/athrho": 0.07978957795644516,
            "/lnsigma": 0.04708136849417143,
        },
        "se": {
            "y:x": 0.0547427978242787,
            "y:1.t": 0.19889950730952025,
            "y:_cons": 0.13371416153774743,
            "t:z": 0.08355602469217331,
            "t:_cons": 0.07234952888877014,
            "/athrho": 0.13311023789278828,
            "/lnsigma": 0.03147732240149209,
        },
    },
    #: ``vce(cluster grp)`` with 40 clusters; ``grp`` is dealt below so the ids are identical.
    "cluster": {
        "se": {
            "y:x": 0.050407651091502984,
            "y:1.t": 0.19853937621948797,
            "y:_cons": 0.12340620566358293,
            "t:z": 0.0777497903802703,
            "t:_cons": 0.07690337896394589,
            "/athrho": 0.13426948034501301,
            "/lnsigma": 0.0363415567068212,
        },
    },
}

#: n = 250, same seed, ``vce(robust)``: the second point that shows the factor follows n.
STATA_250_ROBUST_SE = {
    "y:x": 0.07423719616140775,
    "y:1.t": 0.26699026083855726,
    "y:_cons": 0.1763625551706991,
    "t:z": 0.09811182330109537,
    "t:_cons": 0.08912573587938488,
    "/athrho": 0.17419389772280777,
    "/lnsigma": 0.038925689713443824,
}

#: Tight on purpose. The implementation lands within 5e-8 of every number above; a tolerance
#: of 1e-7 would still catch a substituted factor (the nearest wrong candidate is 1.5% away)
#: and any regression from the central-difference information back to a first-order one
#: (which was 5.6e-06).
TOLERANCE = 1e-7


def _clustered_sample() -> pd.DataFrame:
    """The n=400 sample with Stata's 40 cluster ids dealt the same way."""

    frame = _sample()
    frame["grp"] = np.random.default_rng(4242).integers(0, 40, size=len(frame))
    return frame


def _fit(frame: pd.DataFrame, cov_type: str | None = None, **kwargs):
    return ws.EndogenousTreatmentRegress.from_formula("y ~ x + treat(t ~ z)", frame).fit(
        cov_type=cov_type, method="ml", **kwargs
    )


def _by_stata_name(fitted, values) -> dict[str, float]:
    """Re-key a ``bse``/``params`` Series from this package's names onto Stata's."""

    return {name: float(values[PARAMETER[name]]) for name in PARAMETER}


# ---------------------------------------------------------------- the coefficients come first
def test_the_sample_is_the_one_stata_was_run_on() -> None:
    """Guards every reference number below: a different draw would make them meaningless.

    The coefficient tolerance is 1e-6, LOOSER than the 1e-7 the standard errors meet, and the
    reason is the OPTIMISER rather than the sample: ``/athrho`` lands 4.9e-07 relative away from
    Stata's point (Nelder-Mead stops at a gradient tolerance, ``converged`` is 1). The standard
    errors are then evaluated AT that point and still reproduce Stata's to 4.6e-08, because the
    observed information is flat in theta near the optimum -- so narrowing the SE tolerance would
    not have been possible and loosening the coefficient one is not hiding a VCE defect.
    """

    frame = _sample()
    assert len(frame) == 400
    assert int(frame["t"].sum()) == 248
    fitted = _fit(frame)
    for name, target in STATA["nonrobust"]["coef"].items():
        assert float(fitted.params[PARAMETER[name]]) == pytest.approx(target, rel=1e-6), name
    assert int(fitted.e["N"]) == 400
    assert int(fitted.e["N_treated"]) == 248


# ---------------------------------------------------------------- the measured factor
def test_robust_standard_errors_match_stata() -> None:
    """``vce(robust)``, ML: the sandwich with the MEASURED n/(n-1) factor."""

    fitted = _fit(_sample(), "robust")
    errors = _by_stata_name(fitted, fitted.bse)
    for name, target in STATA["robust"]["se"].items():
        assert errors[name] == pytest.approx(target, rel=TOLERANCE), name


def test_cluster_standard_errors_match_stata() -> None:
    """``vce(cluster grp)``: ``G/(G-1)`` alone, no n/(n-k) on top.

    Stata ACCEPTS this option for etregress's default method -- it is not one of the refused
    pairs -- so refusing it here would have been the wrong answer, not a conservative one.
    """

    frame = _clustered_sample()
    fitted = _fit(frame, "cluster", cov_kwds={"groups": frame["grp"]})
    errors = _by_stata_name(fitted, fitted.bse)
    for name, target in STATA["cluster"]["se"].items():
        assert errors[name] == pytest.approx(target, rel=TOLERANCE), name


def test_the_factor_tracks_the_full_sample_size_not_the_treated_count() -> None:
    """At n=250 the same factor must still be n/(n-1) = 1.0040, not 248/247 = 1.0040...

    This is the experiment error.md #39 asks for: if the scalar tracked only the treated
    count, or the parameter count, n=400 and n=250 would not both land. They do.
    """

    frame = _sample(n=250)
    fitted = _fit(frame, "robust")
    errors = _by_stata_name(fitted, fitted.bse)
    for name, target in STATA_250_ROBUST_SE.items():
        assert errors[name] == pytest.approx(target, rel=TOLERANCE), name

    # And the two candidate factors are far enough apart at n=250 for this to discriminate:
    # n/(n-1) = 1.004016, n/(n-7) = 1.028807, treated(155)/154 = 1.006494.
    assert abs(250 / 249 - 250 / 243) > 1e-2


def test_robust_and_nonrobust_standard_errors_differ() -> None:
    """The whole point: this must not be the nonrobust table wearing a different label."""

    frame = _sample()
    plain = _by_stata_name(_fit(frame), _fit(frame).bse)
    robust = _by_stata_name(_fit(frame, "robust"), _fit(frame, "robust").bse)

    for name in PARAMETER:
        # Every parameter moves, and some move in each direction -- /athrho barely and upward,
        # /lnsigma and the outcome block materially and downward. A uniform rescale would mean
        # a factor was applied to the wrong matrix.
        assert abs(robust[name] - plain[name]) > 1e-4, name
    assert robust["/lnsigma"] < plain["/lnsigma"]
    assert robust["y:1.t"] < plain["y:1.t"]
    assert robust["/athrho"] > plain["/athrho"]


def test_the_fit_is_reproducible_so_the_comparison_above_is_fair() -> None:
    """The differ/is-not tests each fit more than once; ML must not wander between calls."""

    frame = _sample()
    first = _by_stata_name(_fit(frame, "robust"), _fit(frame, "robust").bse)
    second = _fit(frame, "robust")
    for name in PARAMETER:
        assert float(second.bse[PARAMETER[name]]) == pytest.approx(first[name], rel=1e-12)


def test_the_three_vces_are_three_different_matrices() -> None:
    """robust, cluster and nonrobust must be distinct for at least one parameter each."""

    frame = _clustered_sample()
    plain_fit = _fit(frame)
    robust_fit = _fit(frame, "robust")
    cluster_fit = _fit(frame, "cluster", cov_kwds={"groups": frame["grp"]})
    plain = _by_stata_name(plain_fit, plain_fit.bse)
    robust = _by_stata_name(robust_fit, robust_fit.bse)
    clustered = _by_stata_name(cluster_fit, cluster_fit.bse)
    for name in PARAMETER:
        rounded = {round(plain[name], 6), round(robust[name], 6), round(clustered[name], 6)}
        assert len(rounded) == 3, (name, rounded)


# ---------------------------------------------------------------- e() macros
def test_e_vce_and_e_vcetype_are_set_as_stata_sets_them() -> None:
    """Measured, including the empty ``e(vcetype)`` and cluster's "Robust" (not "Cluster")."""

    frame = _clustered_sample()
    assert (_fit(frame).e["vce"], _fit(frame).e["vcetype"]) == ("oim", "")
    assert (_fit(frame, "robust").e["vce"], _fit(frame, "robust").e["vcetype"]) == (
        "robust",
        "Robust",
    )
    clustered = _fit(frame, "cluster", cov_kwds={"groups": frame["grp"]})
    assert (clustered.e["vce"], clustered.e["vcetype"]) == ("cluster", "Robust")
    # Stata prints "(Std. err. adjusted for 40 clusters in grp)".
    assert int(clustered.e["N_clust"]) == 40
    assert clustered.e["_cluster_names"] == ["grp"]


def test_cov_type_records_the_ml_robust_family_token() -> None:
    """The package-wide name for an ML family's ``vce(robust)``, as logit/tobit use it."""

    frame = _sample()
    assert _fit(frame).cov_type == "NONROBUST"
    assert _fit(frame, "robust").cov_type == "ML_ROBUST"


# ---------------------------------------------------------------- refusals
def test_twostep_refuses_robust_and_says_stata_does_too() -> None:
    """``twostep vce(robust)`` is r(198) in Stata, so this is not a gap to "support later"."""

    model = ws.EndogenousTreatmentRegress.from_formula("y ~ x + treat(t ~ z)", _sample())
    with pytest.raises(ValueError) as caught:
        model.fit(cov_type="robust", method="twostep")
    message = str(caught.value)
    # Says WHY, and names Stata's own rejection rather than this package's shortfall.
    assert "twostep" in message
    assert "Stata" in message
    assert "r(198)" in message
    assert "not allowed" in message
    # The old wording claimed a gap in this package, which is now false.
    assert "only cov_type='nonrobust' is implemented" not in message


def test_twostep_refuses_cluster_too() -> None:
    model = ws.EndogenousTreatmentRegress.from_formula("y ~ x + treat(t ~ z)", _sample())
    with pytest.raises(ValueError, match="twostep"):
        model.fit(cov_type="cluster", method="twostep", cov_kwds={"groups": np.arange(N)})


def test_twostep_with_the_default_vce_still_works() -> None:
    """The refusals must not have closed the door on the two-step fit itself."""

    fitted = ws.EndogenousTreatmentRegress.from_formula("y ~ x + treat(t ~ z)", _sample()).fit(
        method="twostep"
    )
    assert np.isfinite(np.asarray(fitted.bse, dtype=float)).all()
    assert fitted.e["se_corrected"] == 1


def test_mle_is_refused_because_stata_refuses_it() -> None:
    """``option mle not allowed``: Stata's default is already ML, so the name does not exist."""

    model = ws.EndogenousTreatmentRegress.from_formula("y ~ x + treat(t ~ z)", _sample())
    with pytest.raises(ws.UnsupportedError, match="mle"):
        model.fit(method="mle")


def test_an_unsupported_vce_names_what_stata_offers() -> None:
    """Stata has no ``vce(hc2)`` for etregress; the message says what it does have."""

    with pytest.raises(ValueError) as caught:
        _fit(_sample(), "HC2")
    message = str(caught.value)
    assert "nonrobust" in message and "robust" in message and "cluster" in message
    assert "hc2" in message.lower()


def test_cluster_without_groups_explains_what_to_pass() -> None:
    with pytest.raises(ValueError, match="groups"):
        _fit(_sample(), "cluster")


def test_cluster_with_the_wrong_group_length_is_refused() -> None:
    with pytest.raises(ws.ConsistencyError, match="entries"):
        _fit(_sample(), "cluster", cov_kwds={"groups": np.arange(3)})


# ---------------------------------------------------------------- internal consistency
def test_the_row_scores_sum_to_the_numeric_gradient() -> None:
    """The sandwich is built on the closed-form score; it must agree with the likelihood.

    Checked AT Stata's estimates (where only the shape is meaningful, since the score vanishes)
    and at a point AWAY from them, where the total score is O(200). The second check is the one
    error.md #37 requires: a sign error is invisible at the optimum.
    """

    from westata.estimators.limited import (
        _etregress_ml_gradient,
        _etregress_ml_row_scores,
    )

    frame = _sample()
    n = len(frame)
    X = np.column_stack([frame["x"], frame["t"], np.ones(n)])
    Z = np.column_stack([frame["z"], np.ones(n)])
    y = frame["y"].to_numpy(dtype=float)
    treated = frame["t"].to_numpy(dtype=float)

    for label, theta in (
        (
            "at the optimum",
            np.array(
                [
                    2.063223964859834,
                    1.1146580986457406,
                    1.051914108130102,
                    0.7792619160340714,
                    0.4039614524275538,
                    0.07978957795644516,
                    0.04708136849417143,
                ]
            ),
        ),
        ("away from the optimum", np.array([1.7, 0.8, 1.3, 0.5, 0.2, 0.45, -0.2])),
    ):
        rows = _etregress_ml_row_scores(theta, y, X, Z, treated)
        assert rows.shape == (n, 7)
        numeric = _etregress_ml_gradient(theta, y, X, Z, treated)
        # ``_etregress_ml_gradient`` differentiates ``ll``, and so do the row scores.
        np.testing.assert_allclose(rows.sum(axis=0), numeric, atol=1e-5, err_msg=label)
