"""``level`` had a THIRD bypass, and it was worse: the value was neither validated nor normalised.

Rounds 183 and 184 fixed ``_level.normalize_level``, ``_DiscreteBase.fit``, ``StataResults.__init__`` and
``Newey``. Following the trail from the last of those -- direct writes to a result's backing attributes after
construction -- turned up a third site in ``panel_nonlinear.py``.

MEASURED before this fix, on ``PanelNbRegress(...).fit(level=...)``::

    level=1.5     accepted, _level = 1.5
    level=150     accepted, _level = 150.0
    level=95      accepted, _level = 95.0        <- a PERCENTAGE stored where a FRACTION belongs
    level=0.95    accepted, _level = 0.95

Two failures in one line: the range was unchecked (``float(level)`` with no validation) AND the value was never
normalised, so ``level=95`` left ``_level = 95.0``. Everything reading ``_level`` as a fraction -- ``conf_int``,
the summary's interval column -- would then compute ``0.5 + 95.0 / 2``, an interval spanning decades.

WHY THIS ONE IS THE INTERESTING CASE: the other bypasses were missing a check. This one was missing the
transformation as well, which is only visible by READING BACK the stored value rather than by checking that the
call succeeded. A test asserting "no exception" would pass against it.

The fix routes it through ``normalize_level``, so the same rule and the same normalisation apply as everywhere else.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

ACCEPTED = (10, 95, 99.99, 0.95, 0.50)


def _frame(seed: int = 8801, n: int = 120) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels = 12
    per_panel = n // panels
    groups = np.repeat(np.arange(panels), per_panel)
    times = np.tile(np.arange(1, per_panel + 1), panels)
    x = rng.normal(size=n)
    mean = np.exp(0.3 + 0.4 * x + np.repeat(rng.normal(size=panels) * 0.3, per_panel))
    return pd.DataFrame(
        {"y": rng.poisson(mean).astype(float), "x": x, "g": groups, "t": times}
    )


def _fit(**kwargs):
    return ws.PanelNbRegress.from_formula(
        "y ~ x", _frame(), entity="g", method="fe"
    ).fit(**kwargs)


def test_an_out_of_range_level_is_refused() -> None:
    """`level=1.5` and `level=150` were both accepted, storing 1.5 and 150.0."""

    for bad in (1.5, 9.99, 100, 150, 0.0, -0.5):
        with pytest.raises(ValueError, match="level"):
            _fit(level=bad)


def test_a_percentage_is_stored_as_a_fraction() -> None:
    """THE SECOND HALF OF THE BUG: `level=95` left `_level = 95.0`. It must be 0.95."""

    assert float(_fit(level=95)._level) == pytest.approx(0.95)


def test_a_fraction_is_stored_unchanged() -> None:
    assert float(_fit(level=0.95)._level) == pytest.approx(0.95)


def test_the_two_spellings_agree() -> None:
    """`level=95` and `level=0.95` are the same request, so the stored value and the interval must match."""

    by_percentage = _fit(level=95)
    by_fraction = _fit(level=0.95)
    assert float(by_percentage._level) == pytest.approx(float(by_fraction._level))
    np.testing.assert_allclose(
        np.asarray(by_percentage.conf_int(), dtype=float),
        np.asarray(by_fraction.conf_int(), dtype=float),
        rtol=0.0,
        atol=0.0,
    )


def test_the_interval_responds_to_the_level() -> None:
    """The end-to-end consequence: with `_level` unnormalised the interval was nonsense. A 95% interval is wider
    than a 50% one by z(0.975)/z(0.75).

    MY FIRST VERSION OF THIS ASSERTION WAS WRONG ABOUT WHICH QUANTILE 50% USES: I wrote 1.15, which is z(0.875) --
    the 75% level, not the one between 0 and 50%. For a two-sided 50% interval the upper quantile is z(0.75) =
    0.6745, so the ratio is 2.906. The measured 2.9058 is the correct response and the expectation was the error.
    """

    wider = np.asarray(_fit(level=95).conf_int(), dtype=float)
    narrower = np.asarray(_fit(level=50).conf_int(), dtype=float)
    ratio = float(np.nanmedian((wider[:, 1] - wider[:, 0]) / (narrower[:, 1] - narrower[:, 0])))
    assert ratio == pytest.approx(1.959964 / 0.674490, abs=5e-3)


def test_the_boundaries_are_inclusive() -> None:
    for level in ACCEPTED:
        result = _fit(level=level)
        assert 0.0 < float(result._level) < 1.0, level


def test_no_level_leaves_the_default_alone() -> None:
    """Omitting the argument must not touch `_level` at all -- the branch is guarded by `is not None`."""

    result = _fit()
    assert 0.0 < float(result._level) < 1.0
