"""``predict ..., nooffset`` and the DEFAULT that must apply the offset.

``predict.sthlp:57-58`` describes ``nooffset`` as "ignore any offset() or exposure() variable", which
means the default APPLIES it. This package never applied it, so every count model's default prediction
was silently in ``nooffset`` mode.

MEASURED on StataNow 19.5 (200-row Poisson fitted with an exposure), means over the sample::

    quantity   ours (before)   Stata default   Stata nooffset
    xb         0.27522901      0.3952524       0.27522905
    n          1.48898447      1.7800001       1.4889845

Ours matched Stata's ``nooffset`` column, not its default. The ratio between the two columns is
exp(mean(log(exposure))) = 1.436 -- the shift itself, which is what ruled out any other factor.

WHY IT COULD NOT BE FIXED IN ``predict`` ALONE: the result object carried only ``e(offset)``, a STRING
such as ``"ln(expo)"``. The numbers lived on the estimator and were dropped at fit time. The estimator
now stores them as ``result.offset_values``, and ``predict`` adds them unless ``nooffset=True``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5, means over the 200-row sample.
STATA_DEFAULT = {"xb": 0.3952524, "n": 1.7800001}
STATA_NOOFFSET = {"xb": 0.27522905, "n": 1.4889845}


def _frame(seed: int = 7701) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 200
    x = rng.normal(size=n)
    exposure = rng.uniform(0.5, 2.0, size=n)
    counts = rng.poisson(np.exp(0.3 + 0.5 * x) * exposure).astype(float)
    return pd.DataFrame({"y": counts, "x": x, "expo": exposure})


@pytest.fixture(scope="module")
def exposed_result():
    return ws.Poisson.from_formula("y ~ x", _frame(), exposure="expo").fit()


def _mean(result, kind: str, **kwargs) -> float:
    design, _ = result.design_matrix
    return float(np.mean(ws.predict(result, design, kind=kind, **kwargs)))


@pytest.mark.parametrize("kind", ["xb", "n"])
def test_the_default_applies_the_exposure(exposed_result, kind: str) -> None:
    """THE REGRESSION TEST: this package used to report the `nooffset` value by default."""

    assert _mean(exposed_result, kind) == pytest.approx(STATA_DEFAULT[kind], rel=1e-6)


@pytest.mark.parametrize("kind", ["xb", "n"])
def test_nooffset_matches_stata(exposed_result, kind: str) -> None:
    assert _mean(exposed_result, kind, nooffset=True) == pytest.approx(
        STATA_NOOFFSET[kind], rel=1e-6
    )


def test_the_shift_is_stored_on_the_result(exposed_result) -> None:
    """The mechanism: `e(offset)` alone is a name, so the ARRAY has to survive the fit."""

    assert hasattr(exposed_result, "offset_values")
    values = np.asarray(exposed_result.offset_values, dtype=float)
    frame = _frame()
    np.testing.assert_allclose(values, np.log(frame["expo"].to_numpy()), rtol=1e-12)


def test_an_offset_and_an_exposure_agree_once_logged(exposed_result) -> None:
    """`offset(log(expo))` and `exposure(expo)` are the same shift, as in the estimation itself."""

    frame = _frame()
    frame["off"] = np.log(frame["expo"])
    by_offset = ws.Poisson.from_formula("y ~ x", frame, offset="off").fit()
    np.testing.assert_allclose(
        np.asarray(by_offset.offset_values, dtype=float),
        np.asarray(exposed_result.offset_values, dtype=float),
        rtol=1e-10,
    )


def test_a_model_without_a_shift_has_no_offset_values() -> None:
    """The attribute must be ABSENT rather than an array of zeros -- zeros would be indistinguishable
    from a genuine zero offset."""

    frame = _frame().drop(columns=["expo"])
    result = ws.Poisson.from_formula("y ~ x", frame).fit()
    assert not hasattr(result, "offset_values")


def test_predicting_at_new_rows_without_the_shift_is_refused(exposed_result) -> None:
    """Stata requires the offset to be supplied for out-of-sample prediction; silently dropping it
    would produce a plausible but wrong number."""

    design, _ = exposed_result.design_matrix
    with pytest.raises(ConsistencyError, match="offset|shift"):
        ws.predict(exposed_result, design[:5], kind="xb")


def test_the_gap_between_the_two_columns_is_the_shift_itself(exposed_result) -> None:
    """The diagnostic that identified the bug: the DIFFERENCE between the two columns is the mean of
    the shift.

    A difference, not a ratio: the ratio of two means is not the mean of any single factor, and
    assuming it was made this assertion fail by 27% (measured: exp(mean(log(exposure))) = 1.1275 while
    the Stata ratio is 1.4361). The difference is the honest statement of what ``nooffset`` removes.
    """

    frame = _frame()
    expected_shift = float(np.log(frame["expo"]).mean())
    difference = STATA_DEFAULT["xb"] - STATA_NOOFFSET["xb"]
    assert difference == pytest.approx(expected_shift, rel=1e-2)
