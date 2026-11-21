"""`mlogit, vce(robust)` — the audit's "complete absence" row for `MultinomialLogit`.

Two things had to be found, and both were measured rather than assumed:

1. **Stata's base category is NOT the first level.** `mlogit rep78 price` prints "3 (base outcome)",
   while this implementation zeroed level 1. The base fixes the parametrisation, so it fixes the
   sandwich too: built against statsmodels' default base only ONE of four blocks matched Stata.

2. **The sandwich is**

       meat = sum_i s_i s_i',   s_i,o*k+p = x_ip * (1{y_i = o} - p_io)
       V    = inv(H) meat inv(H) * n/(n-1)

   in Stata's outcome-major block layout, with the base block structurally zero.

Fixing these also corrected the NONROBUST covariance, which had been blocking the wrong row: it
printed 0 for the base level and carried each later result one row too early.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"

# Stata: `mlogit rep78 price` and `..., vce(robust)`, on 69 non-missing rows.
STATA_NONROBUST = {
    "1:Intercept": 3.421563,
    "1:price": 0.0007284,
    "2:Intercept": 0.952914,
    "2:price": 0.0001431,
}
STATA_ROBUST = {
    "1:Intercept": 1.610923,
    "1:price": 0.0002963,
    "2:Intercept": 1.13625,
    "2:price": 0.0001763,
    "4:Intercept": 0.6032573,
    "5:Intercept": 0.8377325,
}


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    data = pd.read_csv(DATA).dropna(subset=["rep78"]).reset_index(drop=True)
    data["rep78"] = data["rep78"].astype(int)
    return data


def _errors(fitted) -> dict[str, float]:
    values = np.sqrt(np.diag(np.asarray(fitted.cov_params(), dtype=float)))
    return {name: float(values[index]) for index, name in enumerate(fitted.param_names)}


# ---------------------------------------------------------------- the two VCEs
def test_nonrobust_matches_stata(frame) -> None:
    errors = _errors(ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit())
    for name, target in STATA_NONROBUST.items():
        # Stata prints price to four significant figures (.0007284), so a relative 1e-3 tolerance
        # compares the value rather than its rounding.
        assert errors[name] == pytest.approx(target, rel=1e-3), name


def test_robust_matches_stata(frame) -> None:
    fitted = ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit(cov_type="robust")
    errors = _errors(fitted)
    for name, target in STATA_ROBUST.items():
        assert errors[name] == pytest.approx(target, rel=1e-3), name


def test_the_two_vces_differ(frame) -> None:
    """If the branch were skipped, robust would return the nonrobust numbers."""

    plain = _errors(ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit())
    robust = _errors(
        ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit(cov_type="robust")
    )
    assert plain["1:Intercept"] != pytest.approx(robust["1:Intercept"], rel=1e-3)


def test_the_point_estimates_are_untouched(frame) -> None:
    plain = ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit()
    robust = ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit(cov_type="robust")
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(robust.params, dtype=float),
        rtol=1e-10,
    )


# ---------------------------------------------------------------- the base category
def test_the_base_category_is_the_middle_level(frame) -> None:
    """Stata prints "3 (base outcome)" for rep78 1..5, so its block is the zeroed one."""

    fitted = ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit()
    errors = _errors(fitted)
    assert errors["3:Intercept"] == 0.0
    assert errors["3:price"] == 0.0
    assert errors["1:Intercept"] > 0.0


def test_the_base_block_has_zero_covariance_with_everything(frame) -> None:
    fitted = ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit(cov_type="robust")
    covariance = np.asarray(fitted.cov_params(), dtype=float)
    names = list(fitted.param_names)
    base_rows = [index for index, name in enumerate(names) if name.startswith("3:")]
    assert base_rows, names
    for row in base_rows:
        assert np.allclose(covariance[row, :], 0.0)
        assert np.allclose(covariance[:, row], 0.0)


def test_every_free_block_is_populated(frame) -> None:
    """The earlier defect zeroed row 1 and shifted every later result one block early."""

    fitted = ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit(cov_type="robust")
    errors = _errors(fitted)
    for level in ("1", "2", "4", "5"):
        assert errors[f"{level}:Intercept"] > 0.0, level
        assert errors[f"{level}:price"] > 0.0, level


# ---------------------------------------------------------------- refusals
def test_an_unknown_cov_type_is_refused(frame) -> None:
    """A genuinely unknown vcetype is refused, naming the supported ones.

    This test USED to pass cov_type="cluster" and expect a refusal, because cluster was
    unimplemented. Once cluster was added, that assertion could only keep passing by accident -- so
    it now uses a value Stata itself does not offer for mlogit, and asserts the message lists what
    IS supported.
    """

    with pytest.raises(ValueError, match="nonrobust"):
        ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit(cov_type="bootstrap")


def test_cluster_without_groups_explains_what_to_pass(frame) -> None:
    """`cluster` is supported, so the failure must be about the missing groups, not the vcetype."""

    with pytest.raises(ValueError, match="groups"):
        ws.MultinomialLogit.from_formula("rep78 ~ price", frame).fit(cov_type="cluster")
