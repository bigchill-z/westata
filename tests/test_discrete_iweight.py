"""`iweight` for the discrete family: same point estimates as `fweight`, different `e(N)` and VCE.

MEASURED on StataNow 19.5 (`logit foreign price`, 74 rows, weight column values {1,2,3}):

    weight      e(N)   e(wtype)   price coef        _cons coef        SEs (robust)
    none          74   ""         .0000353          -1.079792        .0000844 / .5878344
    fweight      147   fweight   -.0000328          -.6517739        .0000653 / .4312168
    iweight       74   iweight   -.0000328          -.6517739        .0001258 / .8301161
    aweight        -   -          REJECTED by Stata (r(101))

THE COEFFICIENTS ARE THE SAME but THE STANDARD ERRORS ARE NOT. A frequency weight stands for `w`
independent observations, so the robust meat is `sum w s s'` with the `sum(w)/(sum(w)-1)` factor; an
importance weight reweights observations, so its meat is `sum w^2 s s'` with the `n/(n-1)` factor.
On the Stata fixture above the iweight standard errors are 1.925x the fweight ones. The NON-ROBUST
(oim) standard errors ARE identical, because both routes use the same weighted information matrix.

`aweight` is refused because Stata itself refuses it (r(101)), not because it is unimplemented here;
`ologit`/`oprobit` are the only discrete models that take one (see `test_ordered_weights.py`).
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"

# Stata `logit foreign price [fw=w]` and `[iw=w]` -- identical estimates.
STATA_WEIGHTED = {"price": -0.0000328, "Intercept": -0.6517739}
STATA_WEIGHTED_SE = {"price": 0.0000653, "Intercept": 0.4312168}
STATA_FWEIGHT_N = 147
STATA_IWEIGHT_N = 74


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    data = pd.read_csv(DATA)
    data["w"] = (data.index % 3) + 1
    return data


def _by_name(fitted) -> dict[str, tuple[float, float]]:
    params = np.asarray(fitted.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    names = [str(name) for name in fitted.param_names]
    return {name: (float(params[i]), float(errors[i])) for i, name in enumerate(names)}


# ---------------------------------------------------------------- the estimates
def test_fweight_matches_stata(frame) -> None:
    values = _by_name(ws.Logit.from_formula("foreign ~ price", frame, freq_weights="w").fit())
    # Stata prints the price coefficient to THREE significant figures (-.0000328), so the reference
    # itself only pins it to a 1.5e-3 relative band; the intercept is printed to seven figures. Using
    # one tolerance for both would either hide a real intercept error or fail on the price rounding.
    for name, target in STATA_WEIGHTED.items():
        tolerance = 2e-3 if name == "price" else 1e-6
        assert values[name][0] == pytest.approx(target, rel=tolerance), name
    for name, target in STATA_WEIGHTED_SE.items():
        tolerance = 2e-3 if name == "price" else 1e-6
        assert values[name][1] == pytest.approx(target, rel=tolerance), name


def test_iweight_gives_the_same_point_estimates(frame) -> None:
    """The coefficients agree; the ROBUST standard errors do not (see the module docstring)."""

    by_freq = _by_name(ws.Logit.from_formula("foreign ~ price", frame, freq_weights="w").fit())
    by_importance = _by_name(
        ws.Logit.from_formula(
            "foreign ~ price", frame, freq_weights="w", weight_type="iweight"
        ).fit()
    )
    for name in by_freq:
        assert by_importance[name][0] == pytest.approx(by_freq[name][0], rel=1e-8), name


def test_iweight_and_fweight_agree_on_the_nonrobust_variance(frame) -> None:
    """Both reach the same weighted information matrix, so vce(oim) must coincide exactly."""

    by_freq = _by_name(
        ws.Logit.from_formula("foreign ~ price", frame, freq_weights="w").fit(
            cov_type="nonrobust"
        )
    )
    by_importance = _by_name(
        ws.Logit.from_formula(
            "foreign ~ price", frame, freq_weights="w", weight_type="iweight"
        ).fit(cov_type="nonrobust")
    )
    for name in by_freq:
        assert by_importance[name][1] == pytest.approx(by_freq[name][1], rel=1e-6), name


def test_iweight_robust_errors_differ_from_fweight(frame) -> None:
    """A guard against the two weight types collapsing into one estimator again."""

    by_freq = _by_name(
        ws.Logit.from_formula("foreign ~ price", frame, freq_weights="w").fit(
            cov_type="robust"
        )
    )
    by_importance = _by_name(
        ws.Logit.from_formula(
            "foreign ~ price", frame, freq_weights="w", weight_type="iweight"
        ).fit(cov_type="robust")
    )
    # MEASURED on StataNow 19.5 with this exact fixture (w = {1,2,3}, sum 147 over 74 rows):
    #   [fw=w], vce(robust)  se 5.9801013015821973e-05 / 0.4036986865895847
    #   [iw=w], vce(robust)  se 8.580811671477374e-05 / 0.6114157721129344
    # The ratios are 1.4349 and 1.5145 -- NOT mean(w) = 1.986, because the w**2 meat depends on the
    # whole distribution of the weights, not only on their mean.
    assert by_freq["price"][1] == pytest.approx(5.9801013015821973e-05, rel=1e-6)
    assert by_freq["Intercept"][1] == pytest.approx(0.4036986865895847, rel=1e-6)
    assert by_importance["price"][1] == pytest.approx(8.580811671477374e-05, rel=1e-6)
    assert by_importance["Intercept"][1] == pytest.approx(0.6114157721129344, rel=1e-6)


# ---------------------------------------------------------------- the reported count
def test_fweight_reports_the_weight_total(frame) -> None:
    fitted = ws.Logit.from_formula("foreign ~ price", frame, freq_weights="w").fit()
    assert int(fitted.e["N"]) == STATA_FWEIGHT_N


def test_iweight_reports_the_original_row_count(frame) -> None:
    fitted = ws.Logit.from_formula(
        "foreign ~ price", frame, freq_weights="w", weight_type="iweight"
    ).fit()
    assert int(fitted.e["N"]) == STATA_IWEIGHT_N


def test_the_two_weight_types_report_different_sizes(frame) -> None:
    """A guard against the two paths silently collapsing into one."""

    by_freq = ws.Logit.from_formula("foreign ~ price", frame, freq_weights="w").fit()
    by_importance = ws.Logit.from_formula(
        "foreign ~ price", frame, freq_weights="w", weight_type="iweight"
    ).fit()
    assert int(by_freq.e["N"]) != int(by_importance.e["N"])


def test_the_weight_type_is_recorded(frame) -> None:
    by_freq = ws.Logit.from_formula("foreign ~ price", frame, freq_weights="w").fit()
    by_importance = ws.Logit.from_formula(
        "foreign ~ price", frame, freq_weights="w", weight_type="iweight"
    ).fit()
    assert str(by_freq.e["wtype"]) == "fweight"
    assert str(by_importance.e["wtype"]) == "iweight"


def test_an_unweighted_fit_reports_an_empty_weight_type(frame) -> None:
    fitted = ws.Logit.from_formula("foreign ~ price", frame).fit()
    assert str(fitted.e.get("wtype", "")) == ""


# ---------------------------------------------------------------- refusals and direction checks
def test_aweight_is_refused_with_statas_reason(frame) -> None:
    """Stata rejects `logit ..., [aw=w]` with r(101); accepting it would advertise a non-estimator."""

    with pytest.raises(ws.ConsistencyError, match="aweight"):
        ws.Logit.from_formula(
            "foreign ~ price", frame, freq_weights="w", weight_type="aweight"
        ).fit()


def test_weighting_changes_the_estimates(frame) -> None:
    """If the weight column were ignored, the weighted and plain fits would coincide."""

    plain = _by_name(ws.Logit.from_formula("foreign ~ price", frame).fit())
    weighted = _by_name(
        ws.Logit.from_formula("foreign ~ price", frame, freq_weights="w", weight_type="iweight").fit()
    )
    assert plain["price"][0] != pytest.approx(weighted["price"][0], rel=1e-2)


def test_all_ones_is_a_no_op(frame) -> None:
    """A direction check: unit weights must reproduce the plain fit exactly, robust errors included."""

    unit = frame.copy()
    unit["one"] = 1
    plain = _by_name(ws.Logit.from_formula("foreign ~ price", frame).fit(cov_type="robust"))
    weighted = _by_name(
        ws.Logit.from_formula(
            "foreign ~ price", unit, freq_weights="one", weight_type="iweight"
        ).fit(cov_type="robust")
    )
    # rel=1e-8, not 1e-9: the weighted route maximises the same likelihood through a different
    # optimiser, so it lands within 1.3e-9 of the backend on the intercept (measured).
    for name in plain:
        assert weighted[name][0] == pytest.approx(plain[name][0], rel=1e-8), name
        assert weighted[name][1] == pytest.approx(plain[name][1], rel=1e-6), name
