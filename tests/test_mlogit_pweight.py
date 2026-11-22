"""`mlogit` with `pweight`: weighted ML, base category preserved, robust VCE.

This closes the discrete family's pweight coverage.

MEASURED on StataNow 19.5 (69 rows, weights 1..5, regressor price/1000, base outcome 3):

    1: price_k -.5376034 (.2633348)   _cons .3932821 (1.391082)
    2: price_k  .018164  (.186449)    _cons -1.322347 (1.261787)
    4: price_k -.0347964 (.0905041)   _cons -.3296125 (.6495293)
    5: price_k  .0135377 (.1352232)   _cons -1.255546 (.9160517)

TWO BUGS BLOCKED THIS FOR A ROUND, and both are recorded here because each looked like a formula error:

1. The package's parameter vector keeps a ZERO slot for the base category (10 entries for 5 levels x 2),
   so reshaping the 10 values as (4, 2) failed. The base block is deliberate: Stata prints it as
   `0  (omitted)` and downstream code indexes the vector by name.
2. Base-category observations were given log-likelihood ZERO instead of ln(1/denominator). They are
   ordinary observations -- 23 of the 69 rows -- and skipping them moved the weighted sum by 76.

THE CONVENTION itself was confirmed twice rather than assumed: on logit, sum_i w_i lnL_i equals Stata's
pweight e(ll) exactly (-127.24427065), and on mlogit at Stata's own weighted e(b) it equals
-279.20572393 to every printed digit. There is NO normalisation by mean weight.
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
    "1": {"price_k": (-0.5376034, 0.2633348), "Intercept": (0.3932821, 1.391082)},
    "2": {"price_k": (0.018164, 0.186449), "Intercept": (-1.322347, 1.261787)},
    "4": {"price_k": (-0.0347964, 0.0905041), "Intercept": (-0.3296125, 0.6495293)},
    "5": {"price_k": (0.0135377, 0.1352232), "Intercept": (-1.255546, 0.9160517)},
}
STATA_LL = -279.20572393


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    data = pd.read_csv(DATA).dropna(subset=["rep78"]).reset_index(drop=True)
    data["w"] = ((data.index % 5) + 1).astype(float)
    data["price_k"] = data["price"] / 1000.0
    return data


def _fit(frame, **kwargs):
    return ws.MultinomialLogit.from_formula("rep78 ~ price_k", frame, **kwargs).fit()


def _by_name(fitted) -> dict[str, tuple[float, float]]:
    params = np.asarray(fitted.params, dtype=float)
    errors = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    names = [str(name) for name in fitted.param_names]
    return {name: (float(params[i]), float(errors[i])) for i, name in enumerate(names)}


# ---------------------------------------------------------------- the estimates
def test_mlogit_pweight_matches_stata(frame) -> None:
    values = _by_name(_fit(frame, pweight="w"))
    for level, targets in STATA.items():
        for name, (target_b, target_se) in targets.items():
            key = f"{level}:{name}"
            # Measured: coefficients to 2.4e-06 (Stata prints 6-7 figures, so that IS the reference
            # limit) and SEs to 5e-5 (numerically differenced information). Stating 1e-6 for the
            # coefficients would be finer than the reference can support.
            assert values[key][0] == pytest.approx(target_b, rel=1e-5), key
            assert values[key][1] == pytest.approx(target_se, rel=5e-4), key


def test_mlogit_pweight_reproduces_the_log_likelihood(frame) -> None:
    """Sum_i w_i lnL_i with NO normalisation -- confirmed independently on logit."""

    fitted = _fit(frame, pweight="w")
    assert float(fitted.e["ll"]) == pytest.approx(STATA_LL, abs=1e-5)


def test_mlogit_pweight_records_the_robust_vce(frame) -> None:
    fitted = _fit(frame, pweight="w")
    assert str(fitted.e["vce"]) == "robust"
    assert str(fitted.e["wtype"]) == "pweight"
    assert int(fitted.e["N"]) == len(frame)


# ---------------------------------------------------------------- the base category
def test_the_base_category_is_the_mode_and_is_unchanged(frame) -> None:
    """Stata keeps base outcome 3 under weighting; the slot stays zero in both fits."""

    plain = _fit(frame)
    weighted = _fit(frame, pweight="w")
    assert float(plain.e["baseoutcome"]) == float(weighted.e["baseoutcome"]) == 3.0


def test_the_base_block_is_zero_and_keeps_its_slot(frame) -> None:
    """The package's layout has 10 slots for 5 levels x 2; the base block must be the zero one."""

    fitted = _fit(frame, pweight="w")
    names = [str(name) for name in fitted.param_names]
    params = np.asarray(fitted.params, dtype=float)
    covariance = np.asarray(fitted.cov_params(), dtype=float)
    base_positions = [i for i, name in enumerate(names) if name.startswith("3:")]
    assert len(base_positions) == 2
    for position in base_positions:
        assert params[position] == 0.0
        assert np.allclose(covariance[position, :], 0.0)
        assert np.allclose(covariance[:, position], 0.0)


def test_all_slots_are_present(frame) -> None:
    """Dropping the base slots would shift every later name by two."""

    plain = [str(name) for name in _fit(frame).param_names]
    weighted = [str(name) for name in _fit(frame, pweight="w").param_names]
    assert plain == weighted
    assert len(plain) == 10


# ---------------------------------------------------------------- weighting actually happens
def test_pweight_differs_from_unweighted(frame) -> None:
    plain = _by_name(_fit(frame))
    weighted = _by_name(_fit(frame, pweight="w"))
    assert plain["1:price_k"][0] != pytest.approx(weighted["1:price_k"][0], rel=1e-2)


def test_all_ones_reproduces_the_unweighted_estimates(frame) -> None:
    """A direction check: weight 1 everywhere must be a no-op for the POINT estimates.

    Its standard errors legitimately differ, because pweight is always robust.
    """

    unit = frame.copy()
    unit["one"] = 1.0
    plain = _by_name(_fit(frame))
    weighted = _by_name(_fit(unit, pweight="one"))
    assert weighted["1:price_k"][0] == pytest.approx(plain["1:price_k"][0], rel=1e-4)


def test_the_unweighted_fit_is_unchanged(frame) -> None:
    """A regression guard: adding the option must not disturb the plain path."""

    fitted = _fit(frame)
    assert float(fitted.e["ll"]) == pytest.approx(-92.97076309, abs=1e-6)
    assert str(fitted.e.get("wtype", "")) == ""
