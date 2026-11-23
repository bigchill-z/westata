"""``areg ..., tolerance(#) / iterate(#)``: accepted, documented, and provably without effect on one absorb.

Section 4.3 records both as missing. They are now accepted, and what they observably do is narrower than the names
suggest -- which is the substance of this file.

``areg.sthlp:59-60`` gives the defaults (``tolerance(1e-8)``, ``iterate(50)``) and ``:244-250`` says what they
control: the convergence tolerance and iteration cap of the alternating projection method (APM).

MEASURED on StataNow 19.5, one absorbed variable (600 rows, 60 groups), four runs::

    areg y x, absorb(g)                    b 0.4796697011  -0.0843040935
    areg y x, absorb(g) tolerance(1e-12)   b 0.4796697011  -0.0843040935
    areg y x, absorb(g) iterate(1)         b 0.4796697011  -0.0843040935
    areg y x, absorb(g) iterate(500)       b 0.4796697011  -0.0843040935

Every digit identical -- with ONE absorbed variable the within transformation is exact, so there is nothing for an
iterative method to converge. That is why Stata prints, above the banner::

    note: an iterative algorithm is not required when a single variable is
          absorbed; option iterate() ignored.

``tolerance(#)`` prints NOTHING in the same situation. The two options are not symmetric, and a test asserts that
asymmetry rather than treating them as a pair.

WHY THIS IS A REPORTING CHANGE: the estimates never move, so the only observable behaviour is the note. Calling it an
"estimation option" would overstate what was added; the note is what a user comparing against Stata would see missing.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, one absorbed variable, order (x, _cons).
STATA_B = [0.4796697011, -0.0843040935]
NOTE_FIRST = "note: an iterative algorithm is not required when a single variable is"
NOTE_SECOND = "      absorbed; option iterate() ignored."


def _frame(seed: int = 4401, n: int = 600) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels = 60
    per_panel = n // panels
    groups = np.repeat(np.arange(panels), per_panel)
    x = rng.normal(size=n)
    y = np.repeat(rng.normal(size=panels) * 0.5, per_panel) + 0.5 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x, "g": groups})


def _fit(**kwargs):
    return ws.Areg.from_formula("y ~ x", _frame(), absorb="g").fit(**kwargs)


def test_both_options_are_accepted() -> None:
    """THE FEATURE: `fit(tolerance=)` and `fit(iterate=)` both raised TypeError."""

    assert np.all(np.isfinite(np.asarray(_fit(tolerance=1e-12).params, dtype=float)))
    assert np.all(np.isfinite(np.asarray(_fit(iterate=1).params, dtype=float)))


def test_the_estimates_match_stata_without_either_option() -> None:
    by_name = dict(
        zip((str(n) for n in _fit().param_names), np.asarray(_fit().params, dtype=float))
    )
    assert by_name["x"] == pytest.approx(STATA_B[0], rel=1e-9)
    assert by_name["_cons"] == pytest.approx(STATA_B[1], rel=1e-9)


@pytest.mark.parametrize("kwargs", [{}, {"tolerance": 1e-12}, {"iterate": 1}, {"iterate": 500}])
def test_none_of_them_move_the_estimates(kwargs) -> None:
    """The measurement that makes this a reporting change: with one absorbed variable the within transformation is
    exact, so there is nothing to converge and no option can shift the answer."""

    by_name = dict(
        zip(
            (str(n) for n in _fit(**kwargs).param_names),
            np.asarray(_fit(**kwargs).params, dtype=float),
        )
    )
    assert by_name["x"] == pytest.approx(STATA_B[0], rel=1e-9)
    assert by_name["_cons"] == pytest.approx(STATA_B[1], rel=1e-9)


def test_iterate_emits_stat_as_note() -> None:
    """MEASURED: printed above the banner, with the second line indented six spaces."""

    notes = getattr(_fit(iterate=1), "_stata_notes", None)
    assert notes == [NOTE_FIRST, NOTE_SECOND]


def test_tolerance_emits_no_note() -> None:
    """THE ASYMMETRY. `tolerance(1e-12)` on the same fixture prints nothing at all, so the two options must not be
    handled as a pair."""

    assert not getattr(_fit(tolerance=1e-12), "_stata_notes", None)


def test_no_option_means_no_note() -> None:
    assert not getattr(_fit(), "_stata_notes", None)


def test_a_non_positive_iterate_is_refused() -> None:
    """Stata's cap must be at least one iteration; zero or negative is a caller error, not a silent no-op."""

    for bad in (0, -1):
        with pytest.raises(ValueError, match="iterate"):
            _fit(iterate=bad)


def test_a_tolerance_outside_the_unit_interval_is_refused() -> None:
    for bad in (0.0, 1.0, 2.0, -0.5):
        with pytest.raises(ValueError, match="tolerance"):
            _fit(tolerance=bad)


def test_the_note_does_not_change_the_rendered_table() -> None:
    """The note is a note: the coefficient rows must be identical with and without it."""

    def rows(text: str) -> list[str]:
        return [line for line in text.split("\n") if "|" in line and (" x " in line or "_cons" in line)]

    plain = rows(str(_fit().summary()))
    noted = rows(str(_fit(iterate=1).summary()))
    assert plain == noted
