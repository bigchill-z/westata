"""``tobit ..., offset()``: a known shift in the linear index, now accepted and used.

Audit 5.9 recorded ``offset()/constraints()`` as missing on ``Tobit``. The row was HALF stale: ``fit(constraints=)``
already existed, and only ``offset()`` was absent.

MEASURED on StataNow 19.5 (250 rows, ``tobit y x, ll(0.5)``):

    plain            x .5637569
    offset(off)      x .6081879

Ours reproduces both exactly.

WHY THE SHIFT MUST ENTER THE LIKELIHOOD rather than merely being accepted: an offset's coefficient is 1 by
definition, so it moves the censoring thresholds relative to the index. Accepting it and ignoring it would report the
unshifted fit under a shifted command -- the "accepted and ignored" defect this project keeps finding. The two
numbers above differ by 8%, so the omission would be visible only to someone who knew the reference value.

THE SAME TWO-STEP SHAPE AS ``xtlogit offset()``: adding the parameter is not enough, the likelihood has to read it.
Here the whole change is one line inside ``_loglike``, because ``xb`` is the single place the index is formed.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"plain": 0.5637569, "offset": 0.6081879}


def _frame(seed: int = 4401, n: int = 250) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    shift = rng.normal(size=n) * 0.4
    index = 1.0 + 0.5 * x + shift
    y = np.where(
        index + rng.normal(size=n) > 0.5, np.maximum(index + rng.normal(size=n), 0.5), 0.5
    )
    return pd.DataFrame({"y": y, "x": x, "off": shift})


def _fit(**kwargs):
    return ws.Tobit.from_formula("y ~ x", _frame(), lower=0.5, **kwargs).fit()


def _slope(fitted) -> float:
    names = [str(name) for name in fitted.param_names]
    return float(np.asarray(fitted.params, dtype=float)[names.index("x")])


def test_the_plain_fit_matches_stata() -> None:
    assert _slope(_fit()) == pytest.approx(STATA["plain"], abs=1e-6)


def test_offset_is_accepted() -> None:
    """THE FEATURE: `from_formula` had no `offset` parameter."""

    assert _fit(offset="off") is not None


def test_the_offset_fit_matches_stata() -> None:
    assert _slope(_fit(offset="off")) == pytest.approx(STATA["offset"], abs=1e-6)


def test_the_offset_actually_changes_the_estimate() -> None:
    """THE ASSERTION THAT WOULD HAVE CAUGHT AN ACCEPTED-BUT-IGNORED OPTION: the two numbers differ by 8%, and a
    version that merely stored the shift would return the plain fit."""

    assert abs(_slope(_fit(offset="off")) - STATA["plain"]) > 1e-3


def test_an_unknown_offset_column_is_refused() -> None:
    with pytest.raises(Exception, match="offset|not in the data"):
        _fit(offset="nope")


def test_an_array_offset_of_the_wrong_length_is_refused() -> None:
    """A mis-sized shift would pair each observation with another row's offset, which no downstream shape check
    could see because every array would still be self-consistent."""

    with pytest.raises(Exception, match="offset|observations"):
        ws.Tobit.from_formula(
            "y ~ x", _frame(), lower=0.5, offset=np.zeros(10)
        )


def test_omitting_the_offset_leaves_the_fit_untouched() -> None:
    assert _slope(_fit(offset=None)) == pytest.approx(_slope(_fit()), abs=0.0)


def test_constraints_were_already_there() -> None:
    """The audit row bundled offset() with constraints(); only the first was missing. Asserting the second keeps
    the correction honest rather than claiming both were added."""

    assert _fit() is not None
    fitted = ws.Tobit.from_formula("y ~ x", _frame(), lower=0.5).fit(
        constraints=["x = 0.5"]
    )
    names = [str(name) for name in fitted.param_names]
    assert float(np.asarray(fitted.params, dtype=float)[names.index("x")]) == pytest.approx(
        0.5, abs=1e-9
    )
