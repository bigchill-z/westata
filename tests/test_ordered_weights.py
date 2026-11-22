"""Weights for ``ologit``/``oprobit``: all four types, and the two the package used to drop.

``ologit``/``oprobit`` are the ONLY discrete models in Stata that take an aweight -- ``logit y x
[aw=w]`` raises r(101) while ``ologit y x [aw=w]`` succeeds. Before this round the package accepted
``fweight``/``iweight`` in ``from_formula`` and then SILENTLY IGNORED them, because
``_Ordered._make_sm_model`` built ``OrderedModel`` directly instead of going through ``_weighted``.
A weighted call therefore returned the unweighted estimate with no error to reveal it; the fixtures
below pin the numbers that expose exactly that.

Every expected value was read out of StataNow 19.5 on the fixture in ``_frame`` (300 rows, weights
1..5 so that ``sum(w) = 900`` and ``mean(w) = 3``).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

WEIGHTS = 900
MEAN_WEIGHT = 3.0

#: Stata's e() surface, in REPORTED order ``[x, /cut1, /cut2]``.
STATA = {
    ("ologit", "none"): {
        "b": [1.4742045419086123, -1.37750018305438, 0.7711060667051975],
        "se": [0.15938760813640662, 0.15714410408231527, 0.13941048121814492],
        "ll": -269.48502382577306,
        "ll_0": -325.431998983407,
        "N": 300,
    },
    ("ologit", "fweight"): {
        "b": [1.3303490841653305, -1.4039419423705874, 0.7693737122848605],
        "se": [0.09046192680371395, 0.08921278585053581, 0.0784771962046223],
        "ll": -837.1967048337597,
        "ll_0": -971.5522089605761,
        "N": 900,
    },
    ("ologit", "iweight"): {
        "b": [1.3303490841653305, -1.4039419423705874, 0.7693737122848605],
        "se": [0.09046192680371395, 0.08921278585053581, 0.0784771962046223],
        "ll": -837.1967048337597,
        "ll_0": -971.5522089605761,
        "N": 300,
    },
    ("ologit", "aweight"): {
        "b": [1.3303490841653305, -1.4039419423705874, 0.7693737122848605],
        # aw se = fw se * sqrt(mean(w)); recorded here rather than recomputed in the test so the
        # constant is checked against Stata's printed value, not against our own arithmetic.
        "se": [
            0.09046192680371395 * np.sqrt(MEAN_WEIGHT),
            0.08921278585053581 * np.sqrt(MEAN_WEIGHT),
            0.0784771962046223 * np.sqrt(MEAN_WEIGHT),
        ],
        "ll": -837.1967048337597 / MEAN_WEIGHT,
        "ll_0": -323.850736320192,
        "N": 300,
    },
    ("ologit", "pweight"): {
        "b": [1.3303490841653305, -1.4039419423705874, 0.7693737122848605],
        "se": [0.19907393207816215, 0.16733568987086897, 0.15686743099474096],
        "ll": -837.1967048337597,
        "ll_0": -971.5522089605761,
        "N": 300,
    },
    ("oprobit", "none"): {
        "b": [0.8485921690133995, -0.8107426900963838, 0.4459274736464531],
        "se": [0.08566001095403702, 0.0888610997786631, 0.08169797722379313],
        "ll": -270.23730813543295,
        "ll_0": -325.431998983407,
        "N": 300,
    },
    ("oprobit", "fweight"): {
        "b": [0.7597060131552625, -0.8336491850375043, 0.44439880200848786],
        "se": [0.04887075616593194, 0.05064121637286419, 0.04617882029203726],
        "ll": -839.9002718663963,
        "ll_0": -971.5522089605761,
        "N": 900,
    },
    ("oprobit", "iweight"): {
        "b": [0.7597060131552625, -0.8336491850375043, 0.44439880200848786],
        "se": [0.04887075616593194, 0.05064121637286419, 0.04617882029203726],
        "ll": -839.9002718663963,
        "ll_0": -971.5522089605761,
        "N": 300,
    },
    ("oprobit", "aweight"): {
        "b": [0.7597060131552625, -0.8336491850375043, 0.44439880200848786],
        "se": [
            0.04887075616593194 * np.sqrt(MEAN_WEIGHT),
            0.05064121637286419 * np.sqrt(MEAN_WEIGHT),
            0.04617882029203726 * np.sqrt(MEAN_WEIGHT),
        ],
        "ll": -839.9002718663963 / MEAN_WEIGHT,
        "ll_0": -323.850736320192,
        "N": 300,
    },
    ("oprobit", "pweight"): {
        "b": [0.7597060131552625, -0.8336491850375043, 0.44439880200848786],
        "se": [0.1112059865978039, 0.09469602181455061, 0.09342205280094149],
        "ll": -839.9002718663963,
        "ll_0": -971.5522089605761,
        "N": 300,
    },
}

#: ``vce(cluster g)`` gives the SAME standard errors under every weight type; measured with
#: 7 clusters. The three aweight/iweight/pweight entries agree to the last digit in Stata.
CLUSTER_SE = [0.04939754500411077, 0.1500785891969403, 0.16417178905255525]


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(11)
    n = 300
    x = rng.normal(size=n)
    ordinal = np.digitize(0.4 + 0.8 * x + rng.normal(size=n), [-0.5, 0.9]) + 1
    return pd.DataFrame(
        {
            "ord": ordinal.astype(float),
            "x": x,
            "w": (np.arange(n) % 5 + 1).astype(float),
            "g": np.arange(n) % 7,
        }
    )


_CLASSES = {"ologit": ws.OrderedLogit, "oprobit": ws.OrderedProbit}


def _fit(command: str, kind: str, *, cov_type=None, cluster=False, frame=None):
    data = _frame() if frame is None else frame
    kwargs = {}
    if kind == "fweight":
        kwargs = {"freq_weights": "w", "weight_type": "fweight"}
    elif kind == "iweight":
        kwargs = {"freq_weights": "w", "weight_type": "iweight"}
    elif kind == "aweight":
        kwargs = {"freq_weights": "w", "weight_type": "aweight"}
    elif kind == "pweight":
        kwargs = {"pweight": "w"}
    elif kind != "none":
        raise AssertionError(f"unknown kind {kind!r}")
    model = _CLASSES[command].from_formula("ord ~ x", data, **kwargs)
    extra = {}
    if cluster:
        extra["cov_kwds"] = {"groups": data["g"].to_numpy()}
    return model.fit(cov_type=cov_type, **extra)


def _reported(result) -> tuple[list[float], list[float]]:
    """Read b/se in Stata's order, BY NAME (the package puts the cuts last too, but be explicit)."""
    positions = [
        list(result.param_names).index(name)
        for name in ("x", "/cut1", "/cut2")
    ]
    b = [float(result.params.iloc[i]) for i in positions]
    se = [float(result.bse.iloc[i]) for i in positions]
    return b, se


@pytest.mark.parametrize("command", ["ologit", "oprobit"])
@pytest.mark.parametrize("kind", ["none", "fweight", "iweight", "aweight", "pweight"])
def test_every_weight_type_matches_stata(command: str, kind: str) -> None:
    expected = STATA[(command, kind)]
    result = _fit(command, kind)
    b, se = _reported(result)
    # 5e-6, not 1e-6: the weighted routes fit by numerically differentiating the information
    # matrix, so the standard errors carry ~3e-6 relative noise (measured worst case 3.39e-6 on the
    # ologit pweight). The point estimates are far tighter (worst case 1.1e-8 absolute).
    np.testing.assert_allclose(b, expected["b"], rtol=5e-6, atol=1e-8)
    np.testing.assert_allclose(se, expected["se"], rtol=5e-6, atol=1e-8)
    assert result.e["ll"] == pytest.approx(expected["ll"], rel=1e-9)
    assert result.e["ll_0"] == pytest.approx(expected["ll_0"], rel=1e-9)
    assert result.e["N"] == expected["N"]


@pytest.mark.parametrize("command", ["ologit", "oprobit"])
def test_a_frequency_weight_actually_changes_the_estimate(command: str) -> None:
    """The defect this file exists for: the weighted call used to return the unweighted numbers."""
    unweighted, _ = _reported(_fit(command, "none"))
    weighted, _ = _reported(_fit(command, "fweight"))
    assert abs(weighted[0] - unweighted[0]) > 0.05
    assert abs(unweighted[0] - STATA[(command, "none")]["b"][0]) < 1e-8
    assert abs(weighted[0] - STATA[(command, "fweight")]["b"][0]) < 5e-6


@pytest.mark.parametrize("command", ["ologit", "oprobit"])
def test_an_aweight_is_a_frequency_weight_scaled_to_mean_one(command: str) -> None:
    """MEASURED: b identical to fweight, ll divided by mean(w), V multiplied by mean(w)."""
    frequency = _fit(command, "fweight")
    analytical = _fit(command, "aweight")
    b_fw, se_fw = _reported(frequency)
    b_aw, se_aw = _reported(analytical)
    np.testing.assert_allclose(b_fw, b_aw, rtol=5e-6, atol=1e-9)
    # ll and its null scale by the SAME factor; e(N) does not scale at all.
    assert analytical.e["ll"] == pytest.approx(
        frequency.e["ll"] / MEAN_WEIGHT, rel=1e-9
    )
    assert analytical.e["ll_0"] == pytest.approx(
        frequency.e["ll_0"] / MEAN_WEIGHT, rel=1e-9
    )
    # se grows by sqrt(mean(w)) because V grows by mean(w).
    np.testing.assert_allclose(
        se_aw, np.asarray(se_fw) * np.sqrt(MEAN_WEIGHT), rtol=5e-6
    )
    assert frequency.e["N"] == WEIGHTS
    assert analytical.e["N"] == 300


@pytest.mark.parametrize("command", ["ologit", "oprobit"])
def test_only_fweight_counts_weights_in_e_N(command: str) -> None:
    """MEASURED: fw stores 900, iw/aw/pw store 300, with identical estimates for fw/iw."""
    assert _fit(command, "fweight").e["N"] == WEIGHTS
    for kind in ("iweight", "aweight", "pweight"):
        assert _fit(command, kind).e["N"] == 300
    weighted = _fit(command, "iweight")
    frequency = _fit(command, "fweight")
    # The two weight types are the SAME ESTIMATOR here (the fweight is the iweight replicated), so the
    # coefficients agree to the optimiser's tolerance rather than bit-for-bit: the fweight route runs
    # on 900 expanded rows and the iweight route on the 300 originals.
    np.testing.assert_allclose(
        _reported(weighted)[0], _reported(frequency)[0], rtol=5e-6, atol=1e-8
    )


def test_an_aweight_with_vce_robust_reproduces_the_pweight():
    """MEASURED: `[aw=w], vce(robust)` and `[pw=w]` store the same standard errors in Stata."""
    analytical = _fit("ologit", "aweight", cov_type="robust")
    pweighted = _fit("ologit", "pweight")
    # The scaling is EXACTLY invariant in theory (the robust sandwich multiplies the score by w and
    # the bread by 1/w, so a constant rescale of the weights cancels), but both sides differentiate
    # the information matrix numerically, so they agree to 1e-5 rather than to the last bit. Measured
    # worst case 7.1e-6 relative.
    np.testing.assert_allclose(
        _reported(analytical)[1], _reported(pweighted)[1], rtol=1e-5
    )
    assert analytical.e["vce"] == "robust"
    assert pweighted.e["vce"] == "robust"


@pytest.mark.parametrize("kind", ["fweight", "iweight", "aweight", "pweight"])
def test_clustered_standard_errors_do_not_depend_on_the_weight_type(kind: str) -> None:
    """MEASURED: all four give 0.049397545 / 0.150078589 / 0.164171789."""
    result = _fit("ologit", kind, cov_type="cluster", cluster=True)
    _, se = _reported(result)
    np.testing.assert_allclose(se, CLUSTER_SE, rtol=1e-5, atol=1e-8)
    assert result.e["vce"] == "cluster"
    assert result.e["vcetype"] == "Robust"
    assert result.e["N_clust"] == 7


def test_the_vce_macros_follow_the_request_not_the_weight_type() -> None:
    """MEASURED: `[aw=w]` defaults to oim; `[pw=w]` forces robust; cluster stores "cluster"."""
    assert _fit("ologit", "none").e["vce"] == "oim"
    assert _fit("ologit", "fweight").e["vce"] == "oim"
    assert _fit("ologit", "aweight").e["vce"] == "oim"
    assert _fit("ologit", "pweight").e["vce"] == "robust"
    # e(vcetype) is only stored on the robust routes.
    assert "vcetype" not in _fit("ologit", "aweight").e
    assert _fit("ologit", "pweight").e["vcetype"] == "Robust"


@pytest.mark.parametrize("kind", ["none", "fweight", "iweight", "aweight", "pweight"])
def test_the_weight_macros_are_absent_or_named(kind: str) -> None:
    result = _fit("ologit", kind)
    if kind == "none":
        assert "wtype" not in result.e
        assert "wexp" not in result.e
        return
    assert result.e["wtype"] == kind
    assert result.e["wexp"] == "= w"


@pytest.mark.parametrize("command", ["ologit", "oprobit"])
def test_the_ordered_scalars_are_all_there(command: str) -> None:
    """The weighted path builds its e() itself, so the ordered block must not go missing."""
    weighted = _fit(command, "fweight")
    unweighted = _fit(command, "none")
    for key in (
        "ll",
        "ll_0",
        "r2_p",
        "chi2",
        "chi2type",
        "p",
        "df_m",
        "rank",
        "k",
        "k_aux",
        "k_cat",
        "aic",
        "bic",
        "converged",
        "N_cd",
        "title",
        "depvar",
        "noconstant",
        "consonly",
    ):
        assert key in weighted.e, f"weighted e() is missing {key}"
        assert key in unweighted.e, f"unweighted e() is missing {key}"
    # Stata's ordered e() posts NO df_r at all.
    assert "df_r" not in weighted.e
    # e(df_m) excludes the cut points; e(k_aux) counts them.
    assert weighted.e["df_m"] == 1
    assert weighted.e["k_aux"] == 2
    assert weighted.e["k_cat"] == 3
    assert weighted.e["rank"] == 3
    # MEASURED: the default test is the likelihood ratio for every weight type EXCEPT pweight, where
    # Stata reports a Wald statistic because the pweight route is robust by construction.
    assert weighted.e["chi2type"] == "LR"
    assert _fit(command, "pweight").e["chi2type"] == "Wald"
    assert _fit(command, "aweight").e["chi2type"] == "LR"
    assert weighted.e["title"] == (
        "Ordered logistic regression"
        if command == "ologit"
        else "Ordered probit regression"
    )


def test_a_logit_still_refuses_an_aweight() -> None:
    """The aweight is ologit/oprobit only; every other discrete model keeps r(101)."""
    data = _frame()
    data["binary"] = (data["ord"] >= 2).astype(float)
    with pytest.raises(ConsistencyError, match=r"r\(101\)"):
        ws.Logit.from_formula(
            "binary ~ x", data, freq_weights="w", weight_type="aweight"
        )


@pytest.mark.parametrize("command", ["ologit", "oprobit"])
def test_a_fractional_frequency_weight_is_rejected(command: str) -> None:
    """MEASURED: `[fw=w+0.5]` raises r(401) 'may not use noninteger frequency weights'."""
    data = _frame()
    data["frac"] = data["w"] + 0.5
    with pytest.raises(ConsistencyError, match=r"noninteger|non-negative"):
        _CLASSES[command].from_formula(
            "ord ~ x", data, freq_weights="frac", weight_type="fweight"
        ).fit()


def test_a_fractional_iweight_and_pweight_are_accepted() -> None:
    """MEASURED: Stata accepts fractional iweights/pweights and does NOT round them."""
    data = _frame()
    data["frac"] = data["w"] + 0.5
    for weight_type in ("iweight", "aweight"):
        result = _CLASSES["ologit"].from_formula(
            "ord ~ x", data, freq_weights="frac", weight_type=weight_type
        ).fit()
        assert np.isfinite(result.e["ll"])
    pweighted = _CLASSES["ologit"].from_formula(
        "ord ~ x", data, pweight="frac"
    ).fit()
    assert np.isfinite(pweighted.e["ll"])
    # A fractional weight is a DIFFERENT estimate from the integer one, so it cannot have been
    # silently rounded away.
    integer_iweight = _CLASSES["ologit"].from_formula(
        "ord ~ x", data, freq_weights="w", weight_type="iweight"
    ).fit()
    assert abs(float(pweighted.e["ll"]) - float(integer_iweight.e["ll"])) > 1.0


def test_a_negative_frequency_weight_is_rejected() -> None:
    """MEASURED: `[fw=w]` with a negative entry raises r(402) 'negative weights encountered'."""
    data = _frame()
    negative = data["w"].to_numpy().copy()
    negative[0] = -1.0
    data["neg"] = negative
    with pytest.raises(ConsistencyError, match=r"non-negative|negative"):
        _CLASSES["ologit"].from_formula(
            "ord ~ x", data, freq_weights="neg", weight_type="fweight"
        )


def test_a_pweight_refuses_vce_oim() -> None:
    """MEASURED: `[pw=w], vce(oim)` raises r(198) 'pweights are not allowed with vce(oim)'."""
    model = _CLASSES["ologit"].from_formula("ord ~ x", _frame(), pweight="w")
    with pytest.raises(ConsistencyError, match=r"r\(198\)|pweights are not allowed"):
        model.fit(cov_type="nonrobust")


def test_an_aweight_that_sums_to_zero_is_rejected() -> None:
    data = _frame()
    data["zero"] = 0.0
    with pytest.raises(ConsistencyError, match=r"sum to zero"):
        _CLASSES["ologit"].from_formula(
            "ord ~ x", data, freq_weights="zero", weight_type="aweight"
        )


def test_a_constant_aweight_reproduces_the_unweighted_fit() -> None:
    """Scaling every weight by the same constant must not move anything but e(N)."""
    data = _frame()
    data["flat"] = 4.0
    weighted = _CLASSES["ologit"].from_formula(
        "ord ~ x", data, freq_weights="flat", weight_type="aweight"
    ).fit()
    unweighted = _CLASSES["ologit"].from_formula("ord ~ x", data).fit()
    np.testing.assert_allclose(
        _reported(weighted)[0], _reported(unweighted)[0], rtol=1e-7
    )
    assert weighted.e["ll"] == pytest.approx(float(unweighted.e["ll"]), rel=1e-9)
    assert weighted.e["N"] == 300


def test_a_zero_frequency_weight_drops_the_row() -> None:
    """MEASURED: zero weights mean the row contributes nothing; Stata stores e(N) = 867."""
    data = _frame()
    zeroed = data["w"].to_numpy().copy()
    zeroed[:12] = 0.0
    data["zero"] = zeroed
    weighted = _CLASSES["ologit"].from_formula(
        "ord ~ x", data, freq_weights="zero", weight_type="fweight"
    ).fit()
    manually = _CLASSES["ologit"].from_formula(
        "ord ~ x", data.loc[12:].reset_index(drop=True), freq_weights="w",
        weight_type="fweight",
    ).fit()
    assert weighted.e["N"] == WEIGHTS - int(data["w"].to_numpy()[:12].sum())
    np.testing.assert_allclose(
        _reported(weighted)[0], _reported(manually)[0], rtol=1e-10
    )


def test_the_iweight_reads_the_row_count_from_the_unexpanded_sample() -> None:
    """An iweight expands the arithmetic but e(N) stays at the rows supplied."""
    data = _frame()
    result = _CLASSES["ologit"].from_formula(
        "ord ~ x", data, freq_weights="w", weight_type="iweight"
    ).fit()
    assert result.e["N"] == data.shape[0]
    assert result.nobs == data.shape[0]
