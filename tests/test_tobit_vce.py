"""`tobit`'s `vce(robust)` and `vce(cluster)` — the audit's "complete absence" gap.

`docs/OPTION_COVERAGE_AUDIT.md` §2 recorded that `tobit`, `truncreg`, `intreg`, `heckman`, `etregress`,
`frontier`, `nl`, `mlogit`, `NegativeBinomialNB1` and `xtivreg` accepted only `nonrobust`. `Tobit`
refused the others with

    ValueError: tobit: only cov_type='nonrobust' is implemented

THE FORMULA, derived rather than guessed:

    robust   V = A^-1 (sum_i s_i s_i')  A^-1 * n/(n-1)
    cluster  V = A^-1 (sum_g S_g S_g')  A^-1 * G/(G-1)

with A = -Hessian at the optimum and s_i the per-observation score.

TWO FACTORS WERE MEASURED, and the textbook choice is wrong for both:

* with no factor, robust gave 93.845267 where Stata prints 94.48586 — the ratio 1.00682606 matches
  ``sqrt(n/(n-1))`` = 1.00682602, NOT the ``n/(n-k)`` a textbook sandwich uses;
* cluster matched with ``G/(G-1)`` **alone**; adding ``n/(n-k)`` overshot by 2.1%.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"

# Stata: `tobit price mpg weight, ll(0)` with each vce.
STATA = {
    "nonrobust": {"mpg": 84.39156, "weight": 0.6282189, "Intercept": 3523.382},
    "robust": {"mpg": 94.48586, "weight": 0.7671077, "Intercept": 4155.669},
    "cluster": {"mpg": 86.72808, "weight": 0.501474, "Intercept": 3295.564},
}


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    data = pd.read_csv(DATA)
    # Five clusters, matching the shape Stata was run with.
    data["g"] = (data.index % 5) + 1
    return data


def _fit(frame, cov_type, **kwargs):
    return ws.Tobit.from_formula("price ~ mpg + weight", frame, lower=0.0).fit(
        cov_type=cov_type, **kwargs
    )


def _standard_errors(fitted) -> dict[str, float]:
    values = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    return {name: float(values[index]) for index, name in enumerate(fitted.param_names)}


# ---------------------------------------------------------------- the three VCEs
def test_nonrobust_still_matches(frame) -> None:
    errors = _standard_errors(_fit(frame, None))
    for name, target in STATA["nonrobust"].items():
        assert errors[name] == pytest.approx(target, rel=1e-5), name


def test_robust_matches_stata(frame) -> None:
    errors = _standard_errors(_fit(frame, "robust"))
    for name, target in STATA["robust"].items():
        assert errors[name] == pytest.approx(target, rel=1e-5), name


def test_cluster_matches_stata(frame) -> None:
    errors = _standard_errors(
        _fit(frame, "cluster", cov_kwds={"groups": frame["g"].to_numpy()})
    )
    for name, target in STATA["cluster"].items():
        assert errors[name] == pytest.approx(target, rel=1e-5), name


def test_the_three_vces_differ(frame) -> None:
    """If the branch were not taken, all three would return the same numbers."""

    plain = _standard_errors(_fit(frame, None))["mpg"]
    robust = _standard_errors(_fit(frame, "robust"))["mpg"]
    cluster = _standard_errors(
        _fit(frame, "cluster", cov_kwds={"groups": frame["g"].to_numpy()})
    )["mpg"]
    assert len({round(plain, 6), round(robust, 6), round(cluster, 6)}) == 3


def test_robust_is_wider_than_nonrobust_here(frame) -> None:
    """A sanity direction check: the robust band must not collapse."""

    plain = _standard_errors(_fit(frame, None))["mpg"]
    robust = _standard_errors(_fit(frame, "robust"))["mpg"]
    assert robust > plain


# ---------------------------------------------------------------- the per-observation score
def test_the_row_scores_sum_to_the_total_score(frame) -> None:
    """`_per_observation_score` must agree with `_score`, or the sandwich is built on nothing."""

    model = ws.Tobit.from_formula("price ~ mpg + weight", frame, lower=0.0)
    fitted = model.fit()
    beta = np.asarray(fitted.params, dtype=float)[:3]
    sigma = float(fitted.e["sigma"])
    theta = np.concatenate([beta, [np.log(sigma)]])

    rows = model._per_observation_score(theta)
    total = model._score(theta)
    np.testing.assert_allclose(rows.sum(axis=0), total, rtol=1e-10, atol=1e-12)


def test_the_rows_have_one_entry_per_observation(frame) -> None:
    model = ws.Tobit.from_formula("price ~ mpg + weight", frame, lower=0.0)
    fitted = model.fit()
    beta = np.asarray(fitted.params, dtype=float)[:3]
    theta = np.concatenate([beta, [np.log(float(fitted.e["sigma"]))]])
    assert model._per_observation_score(theta).shape == (len(frame), 4)


# ---------------------------------------------------------------- refusals
def test_an_unknown_cov_type_lists_the_supported_ones(frame) -> None:
    with pytest.raises(ValueError, match="nonrobust"):
        _fit(frame, "bootstrap")


def test_cluster_without_groups_explains_what_to_pass(frame) -> None:
    with pytest.raises(ValueError, match="groups"):
        _fit(frame, "cluster")


def test_cluster_with_the_wrong_group_length_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="entries"):
        _fit(frame, "cluster", cov_kwds={"groups": np.arange(3)})


def test_a_single_cluster_does_not_divide_by_zero(frame) -> None:
    """G=1 has no between-cluster variance to estimate; the factor must fall back to 1."""

    fitted = _fit(frame, "cluster", cov_kwds={"groups": np.zeros(len(frame), dtype=int)})
    errors = _standard_errors(fitted)
    assert all(np.isfinite(value) for value in errors.values())
