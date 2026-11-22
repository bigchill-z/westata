"""``qreg``'s ``fweight`` / ``iweight`` / ``pweight``.

Stata reference values come from StataNow 19.5 on the fixture below.  ``qreg.ado``
(line numbers throughout are from that file) accepts ``[fweight iweight pweight]``
at line 24 and refuses ``aweight`` with r(101).

Three things split by weight type and none of them can be guessed from the
unweighted code:

* ``e(N)``/``e(df_r)`` follow ``sum(w)`` for fweight only (``qreg.ado:137-139``);
  iweight and pweight report the row count while ``e(sum_w)`` still reports the
  weight total.
* ``e(bwidth)`` does the same, indirectly: GetVCE derives its ``n`` from
  ``mat accum``'s ``r(N)`` (= ``sum_w``) for fweight but issues ``count if touse``
  for iweight/pweight (``qreg.ado:547-550``).
* the IID jacobian is ``X' diag(w^2) X`` for iweight **and** pweight -- because
  ``qreg.ado:58`` rewrites pweight to iweight and ``:540`` then builds
  ``weights2`` as ``w*w`` -- but ``X' diag(w) X`` for fweight (``:543``).

``pweight`` additionally implies ``vce(robust)``: an explicit ``vce(iid)`` is
r(404) (``qreg.ado:74-90``) and an unspecified VCE is promoted, so the recorded
``cov_type`` is the robust one.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from westata.errors import ConsistencyError
from westata.estimators.quantile import QuantileRegress

#: Fixture shared with the Stata probe runs.
N = 200


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    rng = np.random.default_rng(4242)
    x1 = rng.normal(size=N)
    x2 = rng.normal(size=N)
    y = 1.0 + 0.5 * x1 - 0.3 * x2 + rng.normal(size=N) * (1.0 + 0.4 * np.abs(x1))
    weight = (np.arange(N) % 5 + 1).astype(float)
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2, "w": weight})


def fit(frame, *, quantile=0.5, weight_type=None, cov_type="iid", column="w"):
    return QuantileRegress.from_formula(
        "y ~ x1 + x2",
        frame,
        quantile=quantile,
        weights=None if weight_type is None else column,
        weight_type=weight_type,
    ).fit(cov_type=cov_type)


#: Stata's printed values, in Stata's column order ``(x1, x2, _cons)``.
STATA: dict[tuple[float, str | None, str], dict[str, object]] = {
    (0.5, None, "iid"): dict(
        b=(0.7246726843340453, -0.0760431191582932, 1.05069663306),
        var=(0.0114479495936, 0.0125029658706, 0.0112353832231),
        N=200, df_r=197, sum_w=200, q_v=0.9545528576658748,
        sparsity=2.988044995322398, bwidth=0.16613425655874894,
        sum_adev=98.94036783667167, sum_rdev=108.95226077411705,
        r2_p=0.091892475349386,
    ),
    (0.5, "fweight", "iid"): dict(
        b=(0.799301632917, -0.103554347998, 1.0694089401),
        var=(0.00446004026777, 0.00493044919637, 0.00440261138937),
        N=600, df_r=597, sum_w=600, q_v=1.042447182260307,
        sparsity=3.250283768350169, bwidth=0.11519105984086946,
        sum_adev=308.30892856846907, sum_rdev=347.38047001656906,
        r2_p=0.11533095517318892,
    ),
    (0.5, "iweight", "iid"): dict(
        b=(0.799301632917, -0.103554347998, 1.0694089401),
        var=(0.00141133446599, 0.00155739252934, 0.00137902374613),
        N=200, df_r=197, sum_w=600, q_v=1.042447182260307,
        sparsity=3.4809000435850583, bwidth=0.16613425655874894,
        sum_adev=308.30892856846907, sum_rdev=347.38047001656906,
        r2_p=0.11533095517318892,
    ),
    (0.5, "pweight", "robust"): dict(
        b=(0.799301632917, -0.103554347998, 1.0694089401),
        var=(0.0114080112799, 0.0176736976887, 0.0189746636648),
        N=200, df_r=197, sum_w=600, q_v=1.042447182260307,
        bwidth=0.16613425655874894,
        sum_adev=308.30892856846907, sum_rdev=347.38047001656906,
        r2_p=0.11533095517318892,
    ),
    (0.25, None, "iid"): dict(
        b=(0.5134203949, -0.2389878622, 0.2079244938),
        var=(0.01334790685, 0.01457801875, 0.01310006194),
        N=200, df_r=197, sum_w=200, q_v=0.17006903875997825,
        sparsity=3.7256257851125163, bwidth=0.11506208732842321,
        sum_adev=78.13746378823556, sum_rdev=87.01469306400695,
        r2_p=0.1018487072345,
    ),
}

#: Our parameter order is ``(Intercept, x1, x2)``; Stata prints ``(x1, x2, _cons)``.
_ORDER = {"Intercept": "_cons", "x1": "x1", "x2": "x2"}


def named(result) -> dict[str, float]:
    return {name: float(value) for name, value in zip(result.param_names, result.params)}


def variance(result) -> dict[str, float]:
    cov = np.asarray(result.cov_params(), dtype=float)
    return {name: float(cov[i, i]) for i, name in enumerate(result.param_names)}


# --------------------------------------------------------------- weighted fit
@pytest.mark.parametrize(
    "quantile, weight_type, cov_type",
    [
        (0.5, None, "iid"),
        (0.5, "fweight", "iid"),
        (0.5, "iweight", "iid"),
        (0.5, "pweight", "robust"),
        (0.25, None, "iid"),
    ],
)
def test_coefficients_and_variances_match_stata(
    frame, quantile, weight_type, cov_type
) -> None:
    """fweight/iweight/pweight all reproduce their own Stata column exactly."""

    target = STATA[(quantile, weight_type, cov_type)]
    result = fit(frame, quantile=quantile, weight_type=weight_type, cov_type=cov_type)

    beta = named(result)
    var = variance(result)
    for position, stata_name in enumerate(("x1", "x2", "_cons")):
        our_name = {v: k for k, v in _ORDER.items()}[stata_name]
        assert beta[our_name] == pytest.approx(target["b"][position], abs=1e-8)
        assert var[our_name] == pytest.approx(
            target["var"][position], rel=1e-7
        ), f"V[{stata_name}]"


@pytest.mark.parametrize(
    "weight_type, cov_type",
    [(None, "iid"), ("fweight", "iid"), ("iweight", "iid"), ("pweight", "robust")],
)
def test_sample_size_scalars_match_stata(frame, weight_type, cov_type) -> None:
    """``e(N)``, ``e(df_r)`` and ``e(sum_w)`` all have their own rule."""

    target = STATA[(0.5, weight_type, cov_type)]
    result = fit(frame, weight_type=weight_type, cov_type=cov_type)

    assert result.e["N"] == target["N"]
    assert result.e["df_r"] == target["df_r"]
    assert result.e["sum_w"] == pytest.approx(target["sum_w"])
    # The reported residual df drives the t tests, so it must follow e(N).
    assert result.df_resid == target["df_r"]


def test_fweight_reports_the_weight_sum_but_iweight_the_row_count(frame) -> None:
    """``qreg.ado:137-139``: ``local N = r(sum_w)`` is inside the fweight branch."""

    fweighted = fit(frame, weight_type="fweight")
    iweighted = fit(frame, weight_type="iweight")

    # The estimates themselves are identical -- both minimise the same weighted
    # check function -- so only the reported sample size can distinguish them.
    assert named(fweighted) == pytest.approx(named(iweighted), rel=1e-12)
    assert fweighted.e["N"] == 600
    assert iweighted.e["N"] == 200
    #``e(sum_w)`` does NOT follow e(N): it is the weight total in both cases.
    assert fweighted.e["sum_w"] == pytest.approx(600.0)
    assert iweighted.e["sum_w"] == pytest.approx(600.0)


def test_bandwidth_n_follows_the_fweight_weight_sum(frame) -> None:
    """``qreg.ado:547-550`` is why ``e(bwidth)`` differs between fw and iw.

    The Hall-Sheather bandwidth shrinks with n, so a larger n gives a smaller h.
    fweight's n is 600 while iweight's is 200, and the ratio is exactly
    ``(600/200) ** (-1/3)``.
    """

    fweighted = fit(frame, weight_type="fweight")
    iweighted = fit(frame, weight_type="iweight")

    ratio = fweighted.e["bwidth"] / iweighted.e["bwidth"]
    assert ratio == pytest.approx((600.0 / 200.0) ** (-1.0 / 3.0), rel=1e-12)


def test_sparsity_scalars_match_stata(frame) -> None:
    """``e(sparsity)``/``e(f_r)``/``e(sum_adev)`` are weighted, not the ML versions."""

    target = STATA[(0.5, "fweight", "iid")]
    result = fit(frame, weight_type="fweight")

    assert result.e["sparsity"] == pytest.approx(target["sparsity"], rel=1e-9)
    assert result.e["sum_adev"] == pytest.approx(target["sum_adev"], rel=1e-9)
    assert result.e["sum_rdev"] == pytest.approx(target["sum_rdev"], rel=1e-9)
    assert result.e["q_v"] == pytest.approx(target["q_v"], rel=1e-12)
    # ``f_r`` is the reciprocal of the sparsity; Stata posts it alongside.
    assert result.e["f_r"] == pytest.approx(1.0 / target["sparsity"], rel=1e-12)


def test_raw_centre_is_the_weighted_order_statistic(frame) -> None:
    """``e(q_v)`` moves with the weights; the unweighted quantile does not."""

    weighted = fit(frame, weight_type="iweight", quantile=0.5)
    plain = fit(frame, quantile=0.5)

    assert weighted.e["q_v"] != plain.e["q_v"]
    # Stata prints 1.042447182260307 for both fweight and iweight at tau=.5.
    assert weighted.e["q_v"] == pytest.approx(1.042447182260307, rel=1e-12)


# ------------------------------------------------------------ pweight implies
def test_pweight_implies_robust_and_refuses_iid(frame) -> None:
    """``qreg.ado:74-90``: r(404) for an explicit ``vce(iid)``, silent promotion otherwise."""

    with pytest.raises(ConsistencyError, match="pweights imply robust"):
        fit(frame, weight_type="pweight", cov_type="iid")

    promoted = QuantileRegress.from_formula(
        "y ~ x1 + x2", frame, weights="w", weight_type="pweight"
    ).fit()
    assert promoted.cov_type == "QREG_ROBUST"

    explicit = fit(frame, weight_type="pweight", cov_type="robust")
    assert promoted.cov_params() == pytest.approx(
        np.asarray(explicit.cov_params()), rel=1e-12
    )


def test_pweight_variance_differs_from_iweight(frame) -> None:
    """iweight uses the IID sparsity VCE; pweight uses the fitted robust one.

    Sharing the point estimate is what makes this dangerous: only ``e(V)``
    separates the two, and an implementation that routed pweight down the iid
    path would look right on every coefficient.
    """

    iweighted = fit(frame, weight_type="iweight")
    pweighted = fit(frame, weight_type="pweight", cov_type="robust")

    assert named(iweighted) == pytest.approx(named(pweighted), rel=1e-12)
    our_iweight_var = variance(iweighted)
    our_pweight_var = variance(pweighted)
    assert our_iweight_var["x1"] < our_pweight_var["x1"]
    assert our_pweight_var["x1"] / our_iweight_var["x1"] == pytest.approx(
        0.0114080112799 / 0.00141133446599, rel=1e-6
    )


def test_robust_leaves_sparsity_and_fr_absent(frame) -> None:
    """Under ``vce(robust)`` Stata posts neither ``e(sparsity)`` nor ``e(f_r)``."""

    for weight_type, cov_type in ((None, "robust"), ("fweight", "robust")):
        result = fit(frame, weight_type=weight_type, cov_type=cov_type)
        assert "sparsity" not in result.e
        assert "f_r" not in result.e
        # But the bandwidth the robust branch needs is still reported.
        assert "bwidth" in result.e


# ------------------------------------------------------------------ structure
def test_unit_weights_reproduce_the_unweighted_fit(frame) -> None:
    """All-ones weights must be a no-op for every weight type."""

    unit = frame.assign(one=1.0)
    plain = fit(unit)

    for weight_type in ("fweight", "iweight"):
        same = fit(unit, weight_type=weight_type, column="one")
        assert named(same) == pytest.approx(named(plain), rel=1e-10)
        assert same.e["N"] == plain.e["N"]
        assert variance(same) == pytest.approx(variance(plain), rel=1e-8)


def test_constant_weight_k_scales_the_adev_by_k(frame) -> None:
    """A constant fweight ``k`` multiplies the check sum by ``k`` exactly."""

    for k in (2.0, 3.0):
        unit = frame.assign(k=k)
        weighted = fit(unit, weight_type="fweight", column="k")
        plain = fit(frame)
        assert weighted.e["sum_adev"] == pytest.approx(
            k * plain.e["sum_adev"], rel=1e-9
        )
        assert weighted.e["sum_rdev"] == pytest.approx(
            k * plain.e["sum_rdev"], rel=1e-9
        )


def test_weight_expression_macros(frame) -> None:
    """``e(wtype)``/``e(wexp)`` are absent when unweighted, set when weighted."""

    plain = fit(frame)
    assert "wtype" not in plain.e
    assert "wexp" not in plain.e

    for weight_type, cov_type in (
        ("fweight", "iid"), ("iweight", "iid"), ("pweight", "robust")
    ):
        weighted = fit(frame, weight_type=weight_type, cov_type=cov_type)
        assert weighted.e["wtype"] == weight_type
        assert weighted.e["wexp"] == "= w"


def test_records_the_qreg_robust_vce_label(frame) -> None:
    """The robust VCE is qreg's own, not HC0/HC1, so it keeps its own label."""

    assert fit(frame).cov_type == "iid"
    assert fit(frame, cov_type="robust").cov_type == "QREG_ROBUST"


def test_residuals_stay_on_the_original_scale(frame) -> None:
    """``resid`` has one entry per row even when ``e(N)`` is the fweight total."""

    weighted = fit(frame, weight_type="fweight")
    assert weighted.e["N"] == 600
    assert np.asarray(weighted.resid).size == N
    assert np.asarray(weighted.resid) == pytest.approx(
        frame["y"].to_numpy() - np.asarray(weighted.fittedvalues), abs=1e-10
    )


# ------------------------------------------------------------------- refusals
def test_aweight_is_refused_with_the_stata_message(frame) -> None:
    """``qreg.ado:24`` does not list aweight; Stata raises r(101)."""

    with pytest.raises(ConsistencyError, match="aweights not allowed"):
        fit(frame, weight_type="aweight")


def test_weight_without_type_is_refused(frame) -> None:
    """``[U] 20.24``: Stata never infers the weight type."""

    with pytest.raises(ConsistencyError, match="without weight_type"):
        QuantileRegress.from_formula("y ~ x1 + x2", frame, weights="w")


def test_unknown_weight_type_is_refused(frame) -> None:
    with pytest.raises(ConsistencyError, match="weight_type must be"):
        fit(frame, weight_type="probability")


def test_missing_weight_column_is_refused(frame) -> None:
    with pytest.raises(ConsistencyError, match="not in the data"):
        fit(frame, weight_type="fweight", column="nope")


def test_non_integer_fweight_is_refused(frame) -> None:
    """r(401): frequency weights count observations, so they must be whole."""

    fractional = frame.assign(half=0.5 + 0.25 * (np.arange(N) % 4))
    with pytest.raises(ConsistencyError, match="noninteger frequency weights"):
        fit(fractional, weight_type="fweight", column="half")


def test_fractional_iweight_and_pweight_are_accepted(frame) -> None:
    """The same fractional column Stata rejects for fw is fine for iw and pw."""

    fractional = frame.assign(half=0.5 + 0.25 * (np.arange(N) % 4))
    for weight_type, cov_type in (("iweight", "iid"), ("pweight", "robust")):
        result = fit(fractional, weight_type=weight_type, cov_type=cov_type, column="half")
        assert np.all(np.isfinite(np.asarray(result.params)))


def test_non_positive_weights_are_refused(frame) -> None:
    with pytest.raises(ConsistencyError, match="strictly positive"):
        fit(frame.assign(zero=0.0), weight_type="iweight", column="zero")


def test_non_finite_weights_are_refused(frame) -> None:
    bad = frame.assign(broken=np.where(np.arange(N) == 0, np.nan, 1.0))
    with pytest.raises(ConsistencyError, match="finite"):
        fit(bad, weight_type="iweight", column="broken")


def test_weight_array_instead_of_column_name_is_refused(frame) -> None:
    with pytest.raises(ConsistencyError, match="NAME of a column"):
        QuantileRegress.from_formula(
            "y ~ x1 + x2", frame, weights=np.ones(N), weight_type="iweight"
        )
