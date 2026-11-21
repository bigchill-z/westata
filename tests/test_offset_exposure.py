"""`poisson, exposure()` and `poisson, offset()` — the audit's §2 offset/exposure gap.

`docs/OPTION_COVERAGE_AUDIT.md` §2 recorded "`offset()` / `exposure()` — basically absent across the
project", citing a comment in `discrete.py` that stated offset was deliberately not implemented.

STATA SEMANTICS

    poisson y x, exposure(e)   ln(e) enters the linear predictor as a fixed term
    poisson y x, offset(o)     o enters directly

statsmodels' `Poisson` takes both under exactly those names, so this is plumbing — but the per-row
vectors must follow the frequency-weight row expansion, which is the part that can silently misalign.

Every reference value was captured from a live Stata run on 69 rows of `auto.dta`.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import pytest

import westata as ws

DATA = r"docs\data\auto.csv"

# Stata: `poisson rep78 price mpg`, with and without the two options.
STATA = {
    "offset": {"price": 0.0000177, "mpg": 0.0097629, "Intercept": 0.8884564},
    "exposure": {"mpg": -0.002443, "Intercept": 0.9628673},
}
# `exposure`'s price prints as .0000153, i.e. three significant figures.
STATA_EXPOSURE_PRICE = 1.53e-05


@pytest.fixture(scope="module")
def frame() -> pd.DataFrame:
    if not pathlib.Path(DATA).exists():
        pytest.skip("auto.csv is not available")
    data = pd.read_csv(DATA).dropna(subset=["rep78"]).reset_index(drop=True)
    data["expo"] = np.linspace(0.5, 2.0, len(data))
    data["offv"] = np.linspace(-0.3, 0.3, len(data))
    data["ones"] = 1.0
    return data


def _params(fitted) -> dict[str, float]:
    return dict(zip(fitted.param_names, np.asarray(fitted.params, dtype=float)))


# ---------------------------------------------------------------- the two options
def test_offset_matches_stata(frame) -> None:
    fitted = ws.Poisson.from_formula("rep78 ~ price + mpg", frame, offset="offv").fit()
    values = _params(fitted)
    for name, target in STATA["offset"].items():
        # Stata prints these to 3-5 significant figures, so a relative 1e-3 tolerance compares the
        # value rather than its rounding: price prints as .0000177 for an actual 1.7702e-05.
        assert values[name] == pytest.approx(target, rel=1e-3), name


def test_exposure_matches_stata(frame) -> None:
    fitted = ws.Poisson.from_formula("rep78 ~ price + mpg", frame, exposure="expo").fit()
    values = _params(fitted)
    for name, target in STATA["exposure"].items():
        assert values[name] == pytest.approx(target, rel=1e-4), name
    # Stata prints price to three significant figures, so compare at that precision.
    assert values["price"] == pytest.approx(STATA_EXPOSURE_PRICE, rel=5e-3)


def test_the_options_change_the_estimate(frame) -> None:
    """If the vectors were ignored, all three fits would agree."""

    plain = _params(ws.Poisson.from_formula("rep78 ~ price + mpg", frame).fit())["mpg"]
    offset = _params(
        ws.Poisson.from_formula("rep78 ~ price + mpg", frame, offset="offv").fit()
    )["mpg"]
    exposure = _params(
        ws.Poisson.from_formula("rep78 ~ price + mpg", frame, exposure="expo").fit()
    )["mpg"]
    assert len({round(plain, 9), round(offset, 9), round(exposure, 9)}) == 3


def test_an_array_is_accepted_as_well_as_a_name(frame) -> None:
    by_name = ws.Poisson.from_formula("rep78 ~ price + mpg", frame, offset="offv").fit()
    by_array = ws.Poisson.from_formula(
        "rep78 ~ price + mpg", frame, offset=frame["offv"].to_numpy()
    ).fit()
    np.testing.assert_allclose(
        np.asarray(by_name.params, dtype=float),
        np.asarray(by_array.params, dtype=float),
        rtol=1e-10,
    )


# ---------------------------------------------------------------- validation
def test_an_unknown_column_names_the_available_ones(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="not in the data"):
        ws.Poisson.from_formula("rep78 ~ price + mpg", frame, offset="nope")


def test_a_non_positive_exposure_is_refused(frame) -> None:
    bad = frame.copy()
    bad.loc[0, "expo"] = 0.0
    with pytest.raises(ws.ConsistencyError, match="strictly positive"):
        ws.Poisson.from_formula("rep78 ~ price + mpg", bad, exposure="expo")


def test_a_negative_offset_is_allowed(frame) -> None:
    """Unlike an exposure, an offset may take any finite value -- Stata allows it."""

    bad = frame.copy()
    bad["offv"] = -np.abs(bad["offv"]) - 1.0
    fitted = ws.Poisson.from_formula("rep78 ~ price + mpg", bad, offset="offv").fit()
    assert np.all(np.isfinite(np.asarray(fitted.params, dtype=float)))


def test_a_wrong_length_vector_is_refused(frame) -> None:
    with pytest.raises(ws.ConsistencyError, match="entries"):
        ws.Poisson.from_formula(
            "rep78 ~ price + mpg", frame, offset=np.arange(3, dtype=float)
        )


def test_exposure_and_offset_together_are_refused(frame) -> None:
    """Stata documents them as alternatives; accepting both would silently pick one."""

    with pytest.raises(ws.ConsistencyError, match="alternatives"):
        ws.Poisson.from_formula(
            "rep78 ~ price + mpg", frame, exposure="expo", offset="offv"
        )


# ---------------------------------------------------------------- interaction with weights
def test_the_vector_follows_the_weight_expansion(frame) -> None:
    """With fweight the rows expand; the exposure must expand with them, not stay full length."""

    weighted = frame.copy()
    weighted["fw"] = (weighted.index % 3) + 1
    fitted = ws.Poisson.from_formula(
        "rep78 ~ price + mpg", weighted, freq_weights="fw", exposure="expo"
    ).fit()
    values = _params(fitted)
    assert np.all(np.isfinite(list(values.values())))
    # The weighted fit must differ from the unweighted one; if the vector had not been repeated,
    # statsmodels would raise a length mismatch instead, so a finite result plus a difference is
    # the observable evidence that both lengths agreed.
    plain = _params(
        ws.Poisson.from_formula("rep78 ~ price + mpg", weighted, exposure="expo").fit()
    )
    assert values["mpg"] != pytest.approx(plain["mpg"], rel=1e-6)
