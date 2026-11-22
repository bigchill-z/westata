"""`pweight` for ologit/oprobit: weighted ML with a robust VCE, cut points included.

MEASURED on StataNow 19.5 (69 rows, weights 1..5, regressor price/1000). Both accept pweight and store
e(vce)="robust":

    ologit   price_k .0125201 (.0961158)  /cut1 -3.124391 (1.044692)  /cut2 -1.500577 (.7044501)
             /cut3 .5257944 (.6475132)    /cut4 1.923329 (.6686183)
    oprobit  price_k .0137901 (.0533174)  /cut1 -1.677463 (.5093559)  /cut2 -.863785 (.3903349)
             /cut3 .3662037 (.3656118)    /cut4 1.183422 (.3700711)

FACTOR n/(n-1). Rejected: 1 gives the ologit slope SE 0.7% low.

THE CUT POINTS ARE PART OF THE PARAMETER VECTOR, which is why the model is reported on Stata's own
[beta, cut1..cutK] scale -- no transformation is needed and the standard errors are directly comparable.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"

STATA_OLOGIT = {
    "price_k": (0.0125201, 0.0961158),
    "/cut1": (-3.124391, 1.044692),
    "/cut2": (-1.500577, 0.7044501),
    "/cut3": (0.5257944, 0.6475132),
    "/cut4": (1.923329, 0.6686183),
}
STATA_OPROBIT = {
    "price_k": (0.0137901, 0.0533174),
    "/cut1": (-1.677463, 0.5093559),
    "/cut2": (-0.863785, 0.3903349),
    "/cut3": (0.3662037, 0.3656118),
    "/cut4": (1.183422, 0.3700711),
}


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    data = pd.read_csv(DATA).dropna(subset=["rep78"]).reset_index(drop=True)
    data["w"] = ((data.index % 5) + 1).astype(float)
    data["price_k"] = data["price"] / 1000.0
    return data


def _by_name(fitted) -> dict[str, tuple[float, float]]:
    params = np.asarray(fitted.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    names = [str(name) for name in fitted.param_names]
    return {name: (float(params[i]), float(errors[i])) for i, name in enumerate(names)}


# ---------------------------------------------------------------- the two models
@pytest.mark.parametrize("model_name, targets", [("OrderedLogit", STATA_OLOGIT), ("OrderedProbit", STATA_OPROBIT)])
def test_ordered_pweight_matches_stata(frame, model_name, targets) -> None:
    fitted = getattr(ws, model_name).from_formula("rep78 ~ price_k", frame, pweight="w").fit()
    values = _by_name(fitted)
    for name, (target_b, target_se) in targets.items():
        # Stata prints these to 6-7 significant figures; 3e-4 keeps a real regression visible while
        # tolerating the printed rounding on the cut points (which carry fewer digits).
        assert values[name][0] == pytest.approx(target_b, rel=3e-4), name
        assert values[name][1] == pytest.approx(target_se, rel=3e-4), name


@pytest.mark.parametrize("model_name", ["OrderedLogit", "OrderedProbit"])
def test_ordered_pweight_records_the_robust_vce(frame, model_name) -> None:
    fitted = getattr(ws, model_name).from_formula("rep78 ~ price_k", frame, pweight="w").fit()
    assert str(fitted.e["vce"]) == "robust"
    assert str(fitted.e["wtype"]) == "pweight"
    assert int(fitted.e["N"]) == len(frame)


@pytest.mark.parametrize("model_name", ["OrderedLogit", "OrderedProbit"])
def test_ordered_pweight_differs_from_unweighted(frame, model_name) -> None:
    """If the weights were ignored, the two fits would coincide."""

    plain = _by_name(getattr(ws, model_name).from_formula("rep78 ~ price_k", frame).fit())
    weighted = _by_name(
        getattr(ws, model_name).from_formula("rep78 ~ price_k", frame, pweight="w").fit()
    )
    assert plain["price_k"][0] != pytest.approx(weighted["price_k"][0], rel=1e-2)


def test_the_cut_points_are_reported_and_ordered(frame) -> None:
    """The cut points are estimated, not fixed, and must come out increasing."""

    values = _by_name(ws.OrderedLogit.from_formula("rep78 ~ price_k", frame, pweight="w").fit())
    cuts = [values[f"/cut{i}"][0] for i in range(1, 5)]
    assert len(cuts) == 4
    assert cuts == sorted(cuts), cuts


def test_the_two_links_differ(frame) -> None:
    """ologit and oprobit are different models; conflating them would be a silent error."""

    logit = _by_name(ws.OrderedLogit.from_formula("rep78 ~ price_k", frame, pweight="w").fit())
    probit = _by_name(ws.OrderedProbit.from_formula("rep78 ~ price_k", frame, pweight="w").fit())
    assert logit["/cut1"][0] != pytest.approx(probit["/cut1"][0], rel=1e-2)


def test_all_ones_reproduces_the_unweighted_estimate(frame) -> None:
    """A direction check: weighting by 1 must reproduce the plain POINT estimate.

    The standard errors legitimately differ, because pweight is always robust while the default is the
    observed information.
    """

    unit = frame.copy()
    unit["one"] = 1.0
    plain = _by_name(ws.OrderedLogit.from_formula("rep78 ~ price_k", frame).fit())
    weighted = _by_name(
        ws.OrderedLogit.from_formula("rep78 ~ price_k", unit, pweight="one").fit()
    )
    assert weighted["price_k"][0] == pytest.approx(plain["price_k"][0], rel=1e-4)


def test_fweight_and_pweight_together_are_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="cannot be combined"):
        ws.OrderedLogit.from_formula(
            "rep78 ~ price_k", frame, freq_weights="w", pweight="w"
        )
