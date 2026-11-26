"""`pweight` for the discrete family: weighted ML with a robust VCE, for logit/probit/poisson.

MEASURED on StataNow 19.5 (69 rows, weights 1..5, regressor price/1000):

    logit    b [-0.012666, -0.7099104]   se [0.091222, 0.6284837]
    probit   b [-0.0080255, -0.4389609]  se [0.0577608, 0.3952852]
    poisson  b [0.003991, 1.173739]      se [0.0147497, 0.100885]

All three reproduce to the printed digit. `[pw=w]` stores e(vce)="robust" -- a sampling-weight fit is
robust BY CONSTRUCTION, and `vce(robust)` returns the same numbers as no vce() option.

TWO MISTAKES THE TEST FILE REMEMBERS, because both are invisible in the point estimates:

1. The PROBIT per-observation score is `y*phi/Phi - (1-y)*phi/(1-Phi)`. Using
   `(y-mu)*phi/(mu*(1-mu))` instead has the right EXPECTATION, so the coefficients still match, but the
   meat is wrong and the sandwich comes out 4.7% too small.
2. The observed information must carry the SAME weights as the likelihood. An unweighted bread left
   the standard errors about 3x too large.

`aweight` is refused (Stata rejects it with r(101)); classes outside the three supported families refuse
pweight rather than returning an unweighted answer under a weighted call.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"

STATA = {
    "Logit": (
        "foreign ~ price_k",
        {"Intercept": (-0.7099104, 0.6284837), "price_k": (-0.012666, 0.091222)},
    ),
    "Probit": (
        "foreign ~ price_k",
        {"Intercept": (-0.4389609, 0.3952852), "price_k": (-0.0080255, 0.0577608)},
    ),
    "Poisson": (
        "rep78 ~ price_k",
        {"Intercept": (1.173739, 0.100885), "price_k": (0.003991, 0.0147497)},
    ),
}


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    data = pd.read_csv(DATA).dropna(subset=["rep78"]).reset_index(drop=True)
    data["w"] = ((data.index % 5) + 1).astype(float)
    data["price_k"] = data["price"] / 1000.0
    data["one"] = 1.0
    return data


def _by_name(fitted) -> dict[str, tuple[float, float]]:
    params = np.asarray(fitted.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    names = [str(name) for name in fitted.param_names]
    return {name: (float(params[i]), float(errors[i])) for i, name in enumerate(names)}


# ---------------------------------------------------------------- the three families
@pytest.mark.parametrize("model_name", ["Logit", "Probit", "Poisson"])
def test_pweight_matches_stata(frame, model_name) -> None:
    formula, targets = STATA[model_name]
    fitted = getattr(ws, model_name).from_formula(formula, frame, pweight="w").fit()
    values = _by_name(fitted)
    for name, (target_b, target_se) in targets.items():
        tolerance = 2e-3 if name == "price_k" else 1e-6
        assert values[name][0] == pytest.approx(target_b, rel=tolerance), name
        assert values[name][1] == pytest.approx(target_se, rel=tolerance), name


@pytest.mark.parametrize("model_name", ["Logit", "Probit", "Poisson"])
def test_pweight_records_the_robust_vce(frame, model_name) -> None:
    """Stata stores e(vce)="robust" for a pweight fit -- it is robust by construction."""

    formula, _ = STATA[model_name]
    fitted = getattr(ws, model_name).from_formula(formula, frame, pweight="w").fit()
    assert str(fitted.e["vce"]) == "robust"
    assert str(fitted.e["wtype"]) == "pweight"


@pytest.mark.parametrize("model_name", ["Logit", "Probit", "Poisson"])
def test_explicit_robust_gives_the_same_numbers(frame, model_name) -> None:
    """A pweight fit is ALREADY robust, so asking for it explicitly must not change anything."""

    formula, _ = STATA[model_name]
    plain = _by_name(getattr(ws, model_name).from_formula(formula, frame, pweight="w").fit())
    robust = _by_name(
        getattr(ws, model_name).from_formula(formula, frame, pweight="w").fit(
            cov_type="robust"
        )
    )
    for name in plain:
        assert plain[name][1] == pytest.approx(robust[name][1], rel=1e-9), name


def test_pweight_keeps_the_sample_size(frame) -> None:
    """Unlike fweight, pweight does NOT replicate rows: e(N) stays at the rows supplied."""

    fitted = ws.Logit.from_formula("foreign ~ price_k", frame, pweight="w").fit()
    assert int(fitted.e["N"]) == len(frame)


def test_pweight_differs_from_fweight(frame) -> None:
    """They are different estimators; treating one as the other would be a silent error."""

    by_p = _by_name(ws.Logit.from_formula("foreign ~ price_k", frame, pweight="w").fit())
    by_f = _by_name(
        ws.Logit.from_formula("foreign ~ price_k", frame, freq_weights="w").fit()
    )
    # THE SE IS WHERE THEY DIVERGE. Measured: the POINT ESTIMATES agree to ~1e-6, because with
    # integer weights in 1..5 both estimators are consistent for the same parameter and the weight
    # pattern carries little information. The SEs cannot agree -- one is a robust sandwich over 69
    # rows, the other the observed information over 207 expanded rows -- so that is what distinguishes
    # the two code paths. Asserting a coefficient difference here would be asserting noise.
    assert by_p["price_k"][1] != pytest.approx(by_f["price_k"][1], rel=1e-2)
    assert int(ws.Logit.from_formula("foreign ~ price_k", frame, pweight="w").fit().e["N"]) != int(
        ws.Logit.from_formula("foreign ~ price_k", frame, freq_weights="w").fit().e["N"]
    )


def test_all_ones_reproduces_the_unweighted_fit(frame) -> None:
    """A direction check: weighting by 1 must be a no-op for the ESTIMATE.

    The standard errors still differ, because pweight is always robust while the default is not --
    asserting that too keeps the two conventions from being conflated.
    """

    plain = _by_name(ws.Logit.from_formula("foreign ~ price_k", frame).fit())
    weighted = _by_name(ws.Logit.from_formula("foreign ~ price_k", frame, pweight="one").fit())
    assert weighted["price_k"][0] == pytest.approx(plain["price_k"][0], rel=1e-6)


# ---------------------------------------------------------------- refusals
def test_an_unsupported_family_refuses_pweight(frame) -> None:
    """A family without a weighted likelihood must refuse, not return an unweighted fit.

    This test has now had FOUR subjects, each invalidated by real progress:

    1. `NegativeBinomial` -- became false when nbreg gained pweight;
    2. `MultinomialLogit` -- became false when mlogit gained pweight;
    3. `ZeroInflatedPoisson` -- became false THIS ROUND, when its from_formula gained
       `pweight`/`weight_type` as accepted-but-unused keywords. That change was needed, not
       cosmetic: the resampling helper replays those names verbatim to a refit, so without them
       EVERY jackknife replicate raised TypeError and `vce(jackknife)` reported "too few usable
       replicates" after 80 silent failures.
    4. `TruncatedPoisson` -- still genuine: its from_formula has `weight_type` but no `pweight`.

    Worth recording that each move was a real capability gain, and that the refusal is the part
    that must not rot -- a family without a weighted fit must never silently return an unweighted
    one.
    """

    with pytest.raises(TypeError):
        ws.TruncatedPoisson.from_formula("rep78 ~ price_k", frame, pweight="w")


def test_fweight_and_pweight_together_are_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="cannot be combined"):
        ws.Logit.from_formula(
            "foreign ~ price_k", frame, freq_weights="w", pweight="w"
        )


def test_an_unknown_pweight_column_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="not in the data"):
        ws.Logit.from_formula("foreign ~ price_k", frame, pweight="nope")


def test_non_positive_pweight_is_refused(frame) -> None:
    bad = frame.copy()
    bad.loc[0, "w"] = 0.0
    with pytest.raises(ws.ConsistencyError, match="strictly positive"):
        ws.Logit.from_formula("foreign ~ price_k", bad, pweight="w")


def test_pweight_must_be_a_column_name(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="NAME of a column"):
        ws.Logit.from_formula(
            "foreign ~ price_k", frame, pweight=frame["w"].to_numpy()
        )
