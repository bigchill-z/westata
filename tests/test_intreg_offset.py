"""``intreg ..., offset(varname)``: a known contribution with coefficient 1.

Section 5.11 recorded ``offset()/constraints()`` as missing. ``offset`` is implemented this round; ``constraints``
stays out because it needs a constrained-optimisation path this estimator does not have.

MEASURED on StataNow 19.5 (``intreg lo hi x`` on a 300-row interval sample, with a known shift ``off``)::

    plain       x  .5872615  .0645190     _cons 1.196792  .0629639    /lnsigma  .0805482  .0412879
    offset(off) x  .5961729  .0587738     _cons 1.154720  .0573575    /lnsigma -.0138734  .0413815

and Stata prints an extra row::

    off |          1  (offset)

**THE COEFFICIENT IS FIXED AT 1 AND IS NOT A PARAMETER.** That is what separates ``offset()`` from an ordinary
regressor: the parameter count does not grow, and the row is a label rather than an estimate. Adding the column to the
design instead would have produced a free coefficient and a different fit.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5.
STATA_PLAIN = [1.196792, 0.5872615, 0.0805482]
STATA_OFFSET = [1.154720, 0.5961729, -0.0138734]


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    shift = rng.normal(size=n) * 0.5
    lo = 1.0 + 0.5 * x + shift + rng.normal(size=n)
    return pd.DataFrame({"lo": lo, "hi": lo + 0.4, "x": x, "off": shift})


def _fit(**kwargs):
    return ws.IntervalRegress.from_formula("lo hi ~ x", _frame(), **kwargs).fit()


def test_offset_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert _fit(offset="off") is not None


def test_the_fit_matches_stata() -> None:
    fitted = _fit(offset="off")
    params = np.asarray(fitted.params, dtype=float)
    for produced, expected in zip(params, STATA_OFFSET):
        assert produced == pytest.approx(expected, abs=5e-7)


def test_the_plain_fit_is_unchanged() -> None:
    """The offset must not disturb the path that does not use it."""

    params = np.asarray(_fit().params, dtype=float)
    for produced, expected in zip(params, STATA_PLAIN):
        assert produced == pytest.approx(expected, abs=5e-7)


def test_the_parameter_count_does_not_grow() -> None:
    """THE structural point: an offset is a known quantity, not a coefficient to estimate."""

    plain = _fit()
    shifted = _fit(offset="off")
    assert len(plain.param_names) == len(shifted.param_names)
    assert len(shifted.param_names) == 3


def test_the_offset_column_is_not_among_the_parameters() -> None:
    names = [str(name) for name in _fit(offset="off").param_names]
    assert "off" not in names
    assert "x" in names
    assert "/lnsigma" in names


def test_a_zero_offset_reproduces_the_plain_fit() -> None:
    """Arithmetic check independent of Stata: an all-zero offset adds nothing to the linear predictor."""

    frame = _frame()
    frame["zero"] = 0.0
    plain = ws.IntervalRegress.from_formula("lo hi ~ x", frame).fit()
    zeroed = ws.IntervalRegress.from_formula("lo hi ~ x", frame, offset="zero").fit()
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(zeroed.params, dtype=float),
        rtol=1e-8,
    )


def test_the_offset_actually_moves_the_estimates() -> None:
    """A silently-ignored offset would leave the plain values; this is the guard against that."""

    plain = np.asarray(_fit().params, dtype=float)
    shifted = np.asarray(_fit(offset="off").params, dtype=float)
    assert not np.allclose(plain, shifted)


def test_shifting_the_offset_by_a_constant_shifts_the_intercept() -> None:
    """Because the coefficient is fixed at 1, adding c to every offset value must move only the intercept, by -c."""

    frame = _frame()
    frame["off2"] = frame["off"] + 2.0
    first = ws.IntervalRegress.from_formula("lo hi ~ x", frame, offset="off").fit()
    second = ws.IntervalRegress.from_formula("lo hi ~ x", frame, offset="off2").fit()
    # `.iloc` rather than positional `[...]`: pandas treats integer keys as LABELS on a Series, which raised a
    # FutureWarning and would eventually select by name instead of by position.
    assert second.params.iloc[0] == pytest.approx(first.params.iloc[0] - 2.0, abs=1e-5)
    assert second.params.iloc[1] == pytest.approx(first.params.iloc[1], abs=1e-5)


def test_a_missing_offset_column_is_refused() -> None:
    with pytest.raises(Exception, match="not in the data"):
        ws.IntervalRegress.from_formula("lo hi ~ x", _frame(), offset="nope")


def test_a_non_string_offset_is_refused() -> None:
    """It takes a COLUMN NAME, like pweight -- passing an array must not be silently accepted."""

    with pytest.raises(Exception, match="NAME of a column"):
        ws.IntervalRegress.from_formula("lo hi ~ x", _frame(), offset=np.zeros(300))
