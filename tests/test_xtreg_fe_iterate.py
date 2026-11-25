"""``xtreg, fe iterate()`` / ``tolerance()``: accepted, validated, and recorded as ignored.

Audit 6.1 listed both as missing. They are accepted now, and what they DO was established by measurement first.

MEASURED on StataNow 19.5 (30 x 6 balanced panel):

    xtreg y x, fe               x .5708099   se .0897072
    xtreg y x, fe iterate(1)    x .5708099   se .0897072   + "note: an iterative algorithm is not required
                                                            when a single variable is absorbed; option
                                                            iterate() ignored."
    xtreg y x, fe tolerance(0.01)  same estimates, same note

With ONE absorbed dimension the within transformation is exact, so there is nothing for an alternating-projection
iteration to do: the options are NO-OPS whose only observable effect is that message. That is the same situation
`areg` is in, and `Areg` already implements the pair this way.

WHY ACCEPT RATHER THAN REFUSE: `xtreg ..., fe iterate(#)` is a command Stata runs without error. Refusing it would
reject a valid request; ignoring it silently would hide that no decision was made. Accept, validate, and record the
note reproduces all three observable behaviours.

THE VALIDATION IS NOT DECORATIVE: `iterate(0)` and a non-integer are meaningless even though the option does
nothing here, so a typo fails rather than being swallowed as "an option that would not have mattered".
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"b": 0.5708099, "se": 0.0897072}
NOTE = "an iterative algorithm is not required"


def _frame(seed: int = 4401, units: int = 30, periods: int = 6) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    effects = rng.normal(size=units) * 0.5
    rows = []
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            y = 1.0 + 0.5 * x + effects[unit] + rng.normal()
            rows.append((unit + 1, period, x, y))
    return pd.DataFrame(rows, columns=["id", "t", "x", "y"])


def _fit(**kwargs):
    return ws.PanelRegressFE.from_formula("y ~ x", _frame(), entity="id", time="t").fit(**kwargs)


def _estimate(fitted) -> tuple[float, float]:
    names = [str(name) for name in fitted.param_names]
    index = names.index("x")
    return (
        float(np.asarray(fitted.params, dtype=float)[index]),
        float(np.asarray(fitted.bse, dtype=float)[index]),
    )


def test_the_plain_fit_matches_stata() -> None:
    """The fixture guard: without this, everything below could describe the wrong data."""

    slope, error = _estimate(_fit())
    assert slope == pytest.approx(STATA["b"], abs=1e-6)
    assert error == pytest.approx(STATA["se"], abs=1e-6)


def test_iterate_is_accepted() -> None:
    """THE FEATURE: both were missing options before."""

    assert _fit(iterate=1) is not None


def test_tolerance_is_accepted() -> None:
    assert _fit(tolerance=0.01) is not None


@pytest.mark.parametrize("kwargs", [{"iterate": 1}, {"tolerance": 0.01}, {"iterate": 500}])
def test_the_estimates_are_unchanged(kwargs) -> None:
    """MEASURED: bit-identical to the plain fit, because one absorbed dimension makes the transformation exact."""

    plain = _estimate(_fit())
    treated = _estimate(_fit(**kwargs))
    assert treated == plain


def test_the_stata_note_is_recorded() -> None:
    """THE OBSERVABLE DIFFERENCE. Stata prints it for either option; recording it is what makes the acceptance
    meaningful rather than a silent swallow."""

    for kwargs in ({"iterate": 1}, {"tolerance": 0.01}):
        notes = getattr(_fit(**kwargs), "_stata_notes", [])
        assert any(NOTE in str(note) for note in notes), kwargs


def test_no_note_without_the_options() -> None:
    assert not getattr(_fit(), "_stata_notes", [])


@pytest.mark.parametrize("value", [0, -1, 1.5, True])
def test_an_invalid_iterate_is_refused(value) -> None:
    """A typo has to fail even though the option does nothing here -- swallowing it would teach the caller that
    the argument is unchecked."""

    with pytest.raises(ValueError, match="iterate"):
        _fit(iterate=value)


@pytest.mark.parametrize("value", [0.0, 1.0, -0.5, 2.0])
def test_an_invalid_tolerance_is_refused(value) -> None:
    with pytest.raises(ValueError, match="tolerance"):
        _fit(tolerance=value)
