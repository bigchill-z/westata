"""``xtivreg`` robust / cluster VCE, against live StataNow 19.5 reference values.

Every number in :data:`STATA` was captured from a real Stata run on the same
100-firm x 7-year fixture panel that :func:`iv_panel` rebuilds (the data generator
is the one from ``tests/test_panel_iv.py``), not copied from a plan or a help file:

    xtset firm year
    xtivreg y w (endog = z), fe                   <- conventional reference
    xtivreg y w (endog = z), fe vce(robust)
    xtivreg y w (endog = z), fe vce(cluster firm)
    xtivreg y w (endog = z), fe vce(cluster region)
    xtivreg y w (endog = z), re                   <- conventional reference
    xtivreg y w (endog = z), re vce(robust)
    xtivreg y w (endog = z), re vce(cluster firm)
    xtivreg y w (endog = z), re vce(cluster region)

The tests that matter most are not the ones that compare to Stata's printed SEs --
those could in principle be satisfied by a wrong formula with a fortuitously right
constant -- but :func:`test_reference_formula_reproduces_stata_eV_element_by_element`,
which rebuilds the whole 3 x 3 ``e(V)`` from first principles and requires every
off-diagonal entry to match too.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from westata.errors import ConsistencyError
from westata.estimators.panel_iv import PanelIVRegress

# --------------------------------------------------------------- fixture data
N_FIRMS, N_YEARS = 100, 7


def iv_panel() -> pd.DataFrame:
    """The ``xtivreg`` fixture panel -- identical to ``tests/test_panel_iv.py``.

    ``region`` is added for the "cluster on something other than the panel" case;
    it is ``firm % 10``, so it is strictly coarser than ``firm`` (10 clusters of 70
    observations, not 100 of 7).
    """

    rng = np.random.default_rng(89)
    firm = np.repeat(np.arange(N_FIRMS), N_YEARS)
    year = np.tile(np.arange(1, N_YEARS + 1), N_FIRMS)
    n = firm.size
    z = rng.normal(size=n)
    w = rng.normal(size=n)
    u = rng.normal(size=n)
    endog = 0.7 * z + 0.5 * w + 0.6 * u + rng.normal(size=n)
    effect = rng.normal(scale=0.4, size=N_FIRMS)[firm]
    y = 1.0 + 1.2 * endog + 0.5 * w + effect + u
    return pd.DataFrame(
        {
            "firm": firm,
            "year": year,
            "y": y,
            "endog": endog,
            "z": z,
            "w": w,
            "region": (firm % 10).astype(int),
        }
    )


#: StataNow 19.5, full double precision out of ``e(V)`` (not the 7 printed digits).
#: ``b`` is identical across every VCE variant OF THE SAME METHOD -- the VCE never
#: moves the point estimate -- so it is stored once per method.
STATA: dict[str, dict[str, object]] = {
    # ``xtivreg y w (endog = z), fe`` and ``, fe vce(...)`` share this b.
    "b_fe": {"endog": 1.102058137844214, "w": 0.5391215920942284,
             "_cons": 1.014978235104021},
    # ``xtivreg y w (endog = z), re`` and ``, re vce(...)`` share this b.
    "b_re": {"endog": 1.1204658864560522, "w": 0.5286516705177519,
             "_cons": 1.0145328584376274},
    "fe": {
        "se": {"endog": 0.06940144721252958, "w": 0.05020344773647259,
               "_cons": 0.03877318827335369},
        "rank": 3, "N_clust": 100, "vce": "conventional",
    },
    "fe_robust": {
        "se": {"endog": 0.07529386802054645, "w": 0.05604137499133979,
               "_cons": 0.00244654590219546},
        "rank": 2, "N_clust": 100, "vce": "robust",
    },
    "fe_cluster_firm": {
        "se": {"endog": 0.07529386802054645, "w": 0.05604137499133979,
               "_cons": 0.00244654590219546},
        "rank": 2, "N_clust": 100, "vce": "cluster",
    },
    "fe_cluster_region": {
        "se": {"endog": 0.05379500932110781, "w": 0.03311591214342875,
               "_cons": 0.00228364681902544},
        "rank": 2, "N_clust": 10, "vce": "cluster",
    },
    "re": {
        "se": {"endog": 0.06510195811917716, "w": 0.04823929252623069,
               "_cons": 0.04862605723930814},
        "rank": 3, "N_clust": 100, "vce": "conventional",
    },
    "re_robust": {
        "se": {"endog": 0.06954199097680847, "w": 0.05365564824401739,
               "_cons": 0.05103634888661585},
        "rank": 3, "N_clust": 100, "vce": "robust",
    },
    "re_cluster_firm": {
        "se": {"endog": 0.06954199097680847, "w": 0.05365564824401739,
               "_cons": 0.05103634888661585},
        "rank": 3, "N_clust": 100, "vce": "cluster",
    },
    "re_cluster_region": {
        "se": {"endog": 0.04695024622295233, "w": 0.02780524458762707,
               "_cons": 0.05288556632657865},
        "rank": 3, "N_clust": 10, "vce": "cluster",
    },
}

#: Stata's full ``e(V)`` for the two robust legs, in ``e(b)`` order
#: (endog, w, _cons).  Off-diagonals are what a wrong ``z_i``/``x_i`` swap breaks.
STATA_V_FE_ROBUST = np.array([
    [5.6691665614954688e-03, -2.4417822545842590e-03, -1.5851137118878415e-04],
    [-2.4417822545842590e-03, 3.1406357109199650e-03, 1.1305397124900863e-05],
    [-1.5851137118878415e-04, 1.1305397124900863e-05, 5.9855868515494040e-06],
])
STATA_V_RE_ROBUST = np.array([
    [4.8360885090185093e-03, -1.9634756016668345e-03, 8.0177109778537485e-05],
    [-1.9634756016668345e-03, 2.8789285884857261e-03, -3.0959733453832369e-04],
    [8.0177109778537485e-05, -3.0959733453832369e-04, 2.6047089076763749e-03],
])
STATA_V_FE_CONV = np.array([
    [4.8165608751935306e-03, -2.0168709023115723e-03, -1.3624538158518306e-04],
    [-2.0168709023115723e-03, 2.5203861646287346e-03, 1.1348655952268929e-05],
    [-1.3624538158518306e-04, 1.1348655952268929e-05, 1.5033601288809326e-03],
])

#: Stata's parameter order in ``e(b)``.  westata's design order is patsy's
#: (Intercept, w, endog), and ``result.cov`` follows that order, so every comparison
#: reorders explicitly through :func:`_cov_in_stata_order`.
STATA_ORDER = ["endog", "w", "_cons"]
WESTATA_ORDER = ["_cons", "w", "endog"]


def _cov_in_stata_order(result) -> np.ndarray:
    """``result.cov`` reordered from westata's (``_cons``, w, endog) to Stata's."""

    cov = np.asarray(result.cov, dtype=float)
    perm = [WESTATA_ORDER.index(name) for name in STATA_ORDER]
    return cov[np.ix_(perm, perm)]


def _fit(method: str, cov_type: str = "nonrobust", *, cov_kwds=None, frame=None):
    data = iv_panel() if frame is None else frame
    return PanelIVRegress.from_formula(
        "y ~ w + (endog = z)", data, entity="firm", time="year", method=method
    ).fit(cov_type=cov_type, cov_kwds=cov_kwds)


# ------------------------------------------------------------------ primary
@pytest.mark.parametrize(
    "method,cov_type,key,groups",
    [
        ("fe", "nonrobust", "fe", None),
        ("fe", "robust", "fe_robust", None),
        ("fe", "cluster", "fe_cluster_firm", "firm"),
        ("fe", "cluster", "fe_cluster_region", "region"),
        ("re", "nonrobust", "re", None),
        ("re", "robust", "re_robust", None),
        ("re", "cluster", "re_cluster_firm", "firm"),
        ("re", "cluster", "re_cluster_region", "region"),
    ],
)
def test_standard_errors_match_stata(method, cov_type, key, groups) -> None:
    """All eight printed SE tables reproduce Stata's to 1e-12 relative."""

    frame = iv_panel()
    kwds = None if groups is None else {"groups": frame[groups].to_numpy()}
    result = _fit(method, cov_type, cov_kwds=kwds, frame=frame)

    expected = STATA[key]["se"]
    for name, target in expected.items():
        assert result.bse[name] == pytest.approx(target, rel=1e-12), name


@pytest.mark.parametrize("method", ["fe", "re"])
def test_coefficients_do_not_move_with_the_vce(method) -> None:
    """A variance estimator must not change the point estimate.

    ``fe`` and ``re`` are DIFFERENT estimators with different ``b`` (a within
    transform vs a G2SLS quasi-demeaning); what must not move is the coefficient
    between ``nonrobust`` and ``robust`` within one method.
    """

    base = _fit(method, "nonrobust")
    robust = _fit(method, "robust")
    expected = STATA[f"b_{method}"]
    for name, target in expected.items():
        assert base.params[name] == pytest.approx(target, abs=1e-12), name
        np.testing.assert_allclose(robust.params.to_numpy(), base.params.to_numpy(),
                                   rtol=0.0, atol=0.0)


def test_robust_standard_errors_differ_from_nonrobust() -> None:
    """The whole point of the change: robust SEs are NOT the conventional ones.

    Observed on the fixture, both directions are present, which is the strongest
    form of this assertion -- a uniform rescale would also satisfy "they differ":

    * ``_cons`` 0.0387732 -> 0.0024465 (15.8x SMALLER; the within-transformed
      constant is nearly collinear with the entity effects, so the conventional
      VCE inflates it and the cluster-robust one does not).
    * ``endog`` 0.0694014 -> 0.0752939 and ``w`` 0.0502034 -> 0.0560414 (larger).
    """

    for method in ("fe", "re"):
        conventional = _fit(method, "nonrobust")
        robust = _fit(method, "robust")
        for name in STATA_ORDER:
            assert robust.bse[name] != pytest.approx(
                float(conventional.bse[name]), rel=1e-6
            ), f"{method}: {name} SE did not change"

    fe_conv = _fit("fe", "nonrobust")
    fe_rob = _fit("fe", "robust")
    # Both directions, stated as numbers rather than as an inequality.
    assert float(fe_rob.bse["endog"]) > float(fe_conv.bse["endog"]) * 1.05
    assert float(fe_rob.bse["_cons"]) < float(fe_conv.bse["_cons"]) / 10.0


def test_robust_and_cluster_on_the_panel_are_the_same_estimator() -> None:
    """MEASURED: Stata's ``xtivreg vce(robust)`` IS ``vce(cluster panelvar)``.

    Live Stata evidence, in order of strength:

    1. ``e(V)`` is byte-identical between the two calls -- asserted here.
    2. Both print ``(Std. err. adjusted for 100 clusters in firm)``.
    3. Both store ``e(N_clust) = 100``: the number of PANELS (100), not the number
       of observations (700).  A per-observation (HC-style) robust VCE could not
       produce that.

    Only ``e(vce)`` itself differs -- Stata stores the literal word the user typed.
    """

    for method in ("fe", "re"):
        frame = iv_panel()
        robust = _fit(method, "robust", frame=frame)
        clustered = _fit(
            method, "cluster", cov_kwds={"groups": frame["firm"].to_numpy()}, frame=frame
        )
        np.testing.assert_allclose(robust.cov, clustered.cov, rtol=0.0, atol=0.0)
        assert robust.e["N_clust"] == clustered.e["N_clust"] == N_FIRMS
        assert robust.e["vce"] == "robust"
        assert clustered.e["vce"] == "cluster"
        # ``vcetype``/``clustvar`` are the SAME on both fits, as in Stata.
        assert robust.e["vcetype"] == clustered.e["vcetype"] == "Robust"
        assert robust.e["clustvar"] == clustered.e["clustvar"] == "firm"


def test_a_non_panel_cluster_changes_the_answer() -> None:
    """``vce(cluster region)`` is a genuinely different VCE, and is reproduced.

    If the implementation ignored ``cov_kwds`` and always clustered on the panel,
    this test would return the ``vce(robust)`` numbers and fail.
    """

    frame = iv_panel()
    on_panel = _fit("fe", "robust", frame=frame)
    on_region = _fit("fe", "cluster", cov_kwds={"groups": frame["region"].to_numpy()},
                     frame=frame)
    assert on_region.e["N_clust"] == 10
    assert float(on_region.bse["endog"]) == pytest.approx(0.05379500932110781, rel=1e-12)
    assert float(on_region.bse["endog"]) != pytest.approx(
        float(on_panel.bse["endog"]), rel=1e-3
    )


# ------------------------------------------------- reference implementation
def test_reference_formula_reproduces_stata_eV_element_by_element() -> None:
    """Rebuild Stata's ENTIRE ``e(V)`` from first principles, off-diagonals included.

    The formula under test, with ``A = (X'P_Z X)^-1``, ``z_i`` row ``i`` of the
    projected design ``P_Z X`` and ``u`` the residual of the transformed
    regression::

        V = (N-1)/(N-K) * G/(G-1) * A (sum_g S_g S_g') A,   S_g = sum_{i in g} u_i z_i

    Written out here independently of the implementation (own transforms, own
    ``lstsq``, own cluster loop) so a bug in the helper it also uses cannot hide.
    The conventional VCE is checked the same way as a control: it uses Stata's
    ``rss/(N - n - K + 1)`` instead, and the two are different estimators.
    """

    frame = iv_panel()
    firm = frame["firm"].to_numpy()
    n = len(frame)
    K = 3

    def within(array: np.ndarray) -> np.ndarray:
        out = np.empty_like(array)
        for value in np.unique(firm):
            block = firm == value
            out[block] = array[block] - array[block].mean(axis=0) + array.mean(axis=0)
        return out

    def build(column_names: list[str]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        ones = np.ones((n, 1))
        blocks = {"_cons": ones, "w": frame[["w"]].to_numpy(),
                  "endog": frame[["endog"]].to_numpy(), "z": frame[["z"]].to_numpy()}
        exog = np.column_stack([blocks[c] for c in column_names if c != "endog"])
        endog = blocks["endog"]
        return np.column_stack([exog, endog]), np.column_stack([exog, blocks["z"]])
        endog  # pragma: no cover

    design_lv, instr_lv = build(["_cons", "w", "endog"])
    design = within(design_lv)
    instruments = within(instr_lv)
    y = within(frame[["y"]].to_numpy()).ravel()
    beta = np.linalg.lstsq(
        instruments @ np.linalg.lstsq(instruments, design, rcond=None)[0], y, rcond=None
    )[0]
    projected = instruments @ np.linalg.lstsq(instruments, design, rcond=None)[0]
    u = y - design @ beta
    bread = np.linalg.inv(projected.T @ projected)

    # reorder to Stata's e(b) order (endog, w, _cons)
    design_names = ["_cons", "w", "endog"]
    perm = [design_names.index(name) for name in STATA_ORDER]
    projected_s = projected[:, perm]
    bread_s = bread[np.ix_(perm, perm)]

    # --- cluster on the panel: this is Stata's vce(robust) for xtivreg
    meat = np.zeros((K, K))
    for value in np.unique(firm):
        block = firm == value
        total = (u[block, None] * projected_s[block]).sum(axis=0)
        meat += np.outer(total, total)
    G = int(np.unique(firm).size)
    factor = (n - 1) / (n - K) * G / (G - 1)
    V = factor * (bread_s @ meat @ bread_s)
    V = (V + V.T) / 2.0
    np.testing.assert_allclose(V, STATA_V_FE_ROBUST, rtol=1e-12, atol=1e-15)

    # --- the conventional control: Stata's rss/(N - n - K + 1) * bread
    df_rz = n - G - K + 1
    V_conv = float(u @ u) / df_rz * bread_s
    V_conv = (V_conv + V_conv.T) / 2.0
    np.testing.assert_allclose(V_conv, STATA_V_FE_CONV, rtol=1e-12, atol=1e-15)

    # --- and the implementation agrees with the hand-built matrix
    result = _fit("fe", "robust", frame=frame)
    np.testing.assert_allclose(
        _cov_in_stata_order(result), V, rtol=1e-12, atol=1e-15
    )


def test_reference_formula_reproduces_stata_eV_for_random_effects() -> None:
    """The same sandwich on the G2SLS quasi-demeaned regression."""

    frame = iv_panel()
    firm = frame["firm"].to_numpy()
    n = len(frame)
    K = 3
    theta = float(_fit("re", "nonrobust", frame=frame).e["theta"])
    assert theta == pytest.approx(0.2064714609496735, rel=1e-9)

    def quasi(array: np.ndarray) -> np.ndarray:
        out = np.empty_like(array)
        for value in np.unique(firm):
            block = firm == value
            out[block] = array[block] - theta * array[block].mean(axis=0)
        return out

    ones = np.ones((n, 1))
    design = quasi(np.column_stack([ones, frame[["w"]].to_numpy(),
                                    frame[["endog"]].to_numpy()]))
    instruments = quasi(np.column_stack([ones, frame[["w"]].to_numpy(),
                                         frame[["z"]].to_numpy()]))
    y = quasi(frame[["y"]].to_numpy()).ravel()
    projected = instruments @ np.linalg.lstsq(instruments, design, rcond=None)[0]
    beta = np.linalg.lstsq(projected, y, rcond=None)[0]
    u = y - design @ beta
    bread = np.linalg.inv(projected.T @ projected)

    design_names = ["_cons", "w", "endog"]
    perm = [design_names.index(name) for name in STATA_ORDER]
    projected_s = projected[:, perm]
    bread_s = bread[np.ix_(perm, perm)]

    meat = np.zeros((K, K))
    for value in np.unique(firm):
        block = firm == value
        total = (u[block, None] * projected_s[block]).sum(axis=0)
        meat += np.outer(total, total)
    G = int(np.unique(firm).size)
    factor = (n - 1) / (n - K) * G / (G - 1)
    V = factor * (bread_s @ meat @ bread_s)
    V = (V + V.T) / 2.0
    np.testing.assert_allclose(V, STATA_V_RE_ROBUST, rtol=1e-12, atol=1e-15)


def test_the_measured_factor_is_not_the_textbook_one() -> None:
    """Pin the factor: ``(N-1)/(N-K) * G/(G-1)``, measured, not assumed.

    document why each rejected candidate is rejected.  On the fixture
    (N=700, K=3, G=100) the four candidates are numerically distinct, and only one
    maps the raw sandwich onto Stata's printed ``e(V)``::

        (N-1)/(N-K) * G/(G-1) = 1.012999434807     <- measured, reproduces e(V)
        N/(N-K)               = 1.0043041607       <- textbook sandwich
        n/(n-1)               = 1.0014306152       <- the tobit/NB1 answer
        G/(G-1)  only         = 1.0101010101       <- no observation-count term

    A 1% error in the factor is a 0.5% error in every SE -- far outside the 1e-12
    tolerance the other tests use, so this cannot pass by luck.
    """

    n, K, G = N_FIRMS * N_YEARS, 3, N_FIRMS
    measured = (n - 1) / (n - K) * G / (G - 1)
    assert measured == pytest.approx(1.012999434807, rel=1e-11)

    for rejected in (n / (n - K), n / (n - 1), G / (G - 1)):
        assert measured != pytest.approx(rejected, rel=1e-6)

    # The implementation must land on the measured one, not a near neighbour: its
    # V divided by the factor-free raw sandwich has to be exactly this scalar, in
    # every entry of the matrix.
    frame = iv_panel()
    result = _fit("fe", "robust", frame=frame)
    got = _cov_in_stata_order(result)
    raw = STATA_V_FE_ROBUST / measured
    np.testing.assert_allclose(got / raw, np.full((3, 3), measured), rtol=1e-11)


def test_robust_vce_equals_the_cluster_vce_computed_by_hand() -> None:
    """The documented ``cov_type='cluster'`` recipe reproduces the robust fit.

    This is the contract a caller sees: pass the panel labels explicitly and get
    the same matrix back.
    """

    frame = iv_panel()
    model = PanelIVRegress.from_formula(
        "y ~ w + (endog = z)", frame, entity="firm", time="year", method="fe"
    )
    by_robust = model.fit(cov_type="robust")
    by_cluster = model.fit(cov_type="cluster", cov_kwds={"groups": frame["firm"]})
    np.testing.assert_allclose(by_robust.cov, by_cluster.cov, rtol=0.0, atol=0.0)
    assert by_cluster.cov_type == "cluster"


# --------------------------------------------------------------- e() surface
@pytest.mark.parametrize(
    "method,cov_type,key,groups",
    [
        ("fe", "nonrobust", "fe", None),
        ("fe", "robust", "fe_robust", None),
        ("fe", "cluster", "fe_cluster_region", "region"),
        ("re", "robust", "re_robust", None),
    ],
)
def test_e_surface_matches_stata(method, cov_type, key, groups) -> None:
    frame = iv_panel()
    kwds = None if groups is None else {"groups": frame[groups].to_numpy()}
    result = _fit(method, cov_type, cov_kwds=kwds, frame=frame)
    expected = STATA[key]

    assert result.e["vce"] == expected["vce"]
    assert result.e["N_clust"] == expected["N_clust"]

    if cov_type == "nonrobust":
        # Stata leaves e(vcetype)/e(clustvar) MISSING on a conventional fit.
        assert "vcetype" not in result.e
        assert "clustvar" not in result.e
    else:
        assert result.e["vcetype"] == "Robust"
        # e(clustvar) names the variable; for the region case Stata names "region",
        # but westata only learns the label of the panel variable, so the name is
        # asserted only for the panel case.
        if groups is None:
            assert result.e["clustvar"] == "firm"


def test_e_rank_stays_at_the_reported_parameter_count() -> None:
    """``e(rank)`` is ``len(e(b))`` on every fit, unlike Stata's robust rank.

    Measured Stata: ``xtivreg, fe`` stores ``e(rank) = 3`` and
    ``xtivreg, fe vce(robust)`` stores ``e(rank) = 2`` -- Stata's ``_post_vce_rank``
    counts the rank of the ROBUST VCE, which drops the near-singular
    within-transformed constant.  westata keeps ``e(rank) == len(params)`` because
    ``e(df_m) == e(rank) - 1`` is a documented identity of this result surface
    (asserted in ``tests/test_panel_iv.py``), and reporting 2 next to 3 parameters
    would break it.  The divergence is recorded here so it is not mistaken for a bug.
    """

    for method in ("fe", "re"):
        conventional = _fit(method, "nonrobust")
        robust = _fit(method, "robust")
        assert conventional.e["rank"] == robust.e["rank"] == 3
        assert robust.e["rank"] == len(robust.params)
        assert robust.e["df_m"] == robust.e["rank"] - 1


# ------------------------------------------------------------ error contract
def test_cluster_without_groups_explains_what_to_pass() -> None:
    model = PanelIVRegress.from_formula(
        "y ~ w + (endog = z)", iv_panel(), entity="firm", time="year"
    )
    with pytest.raises(ValueError) as excinfo:
        model.fit(cov_type="cluster")
    message = str(excinfo.value)
    assert "cov_kwds" in message
    assert "groups" in message
    # It must also warn the caller that the panel variable is already the implicit
    # cluster, so they do not think they are choosing it.
    assert "robust" in message


def test_wrong_length_groups_are_refused() -> None:
    model = PanelIVRegress.from_formula(
        "y ~ w + (endog = z)", iv_panel(), entity="firm", time="year"
    )
    for bad in (np.arange(10), np.arange(N_FIRMS * N_YEARS + 5)):
        with pytest.raises(ValueError) as excinfo:
            model.fit(cov_type="cluster", cov_kwds={"groups": bad})
        assert str(bad.size) in str(excinfo.value)


def test_unexpected_cov_kwds_are_refused() -> None:
    model = PanelIVRegress.from_formula(
        "y ~ w + (endog = z)", iv_panel(), entity="firm", time="year"
    )
    with pytest.raises(ValueError) as excinfo:
        model.fit(cov_type="cluster", cov_kwds={"groups": np.arange(N_FIRMS * N_YEARS),
                                               "weights": 1})
    assert "weights" in str(excinfo.value)


def test_robust_with_cov_kwds_is_refused() -> None:
    """``vce(robust)`` already clusters on the panel; passing labels would change it."""

    model = PanelIVRegress.from_formula(
        "y ~ w + (endog = z)", iv_panel(), entity="firm", time="year"
    )
    with pytest.raises(ValueError) as excinfo:
        model.fit(cov_type="robust", cov_kwds={"groups": np.arange(N_FIRMS * N_YEARS)})
    assert "cov_kwds" in str(excinfo.value)


def test_a_single_cluster_is_refused() -> None:
    model = PanelIVRegress.from_formula(
        "y ~ w + (endog = z)", iv_panel(), entity="firm", time="year"
    )
    with pytest.raises(ConsistencyError) as excinfo:
        model.fit(cov_type="cluster", cov_kwds={"groups": np.zeros(N_FIRMS * N_YEARS)})
    assert "at least 2 clusters" in str(excinfo.value)


@pytest.mark.parametrize("cov_type", ["nonrobust", "robust", "cluster", "CONVENTIONAL",
                                     "Robust", "CLUSTER", "hc0", "hc1"])
def test_supported_cov_types_are_accepted(cov_type) -> None:
    """Case-insensitive, and the documented aliases work."""

    frame = iv_panel()
    kwds = {"groups": frame["firm"]} if cov_type.lower() in ("cluster", "clustered") else None
    result = _fit("fe", cov_type, cov_kwds=kwds, frame=frame)
    assert result.cov_type in ("nonrobust", "robust", "cluster")


@pytest.mark.parametrize("cov_type", ["hc2", "hc3", "hac", "jackknife", "bootstrap",
                                      "not-a-cov-type", ""])
def test_unknown_cov_types_name_what_is_supported(cov_type) -> None:
    model = PanelIVRegress.from_formula(
        "y ~ w + (endog = z)", iv_panel(), entity="firm", time="year"
    )
    with pytest.raises(ValueError) as excinfo:
        model.fit(cov_type=cov_type)
    message = str(excinfo.value)
    for supported in ("nonrobust", "robust", "cluster"):
        assert supported in message, supported
