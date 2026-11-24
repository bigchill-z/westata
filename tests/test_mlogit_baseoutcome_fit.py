"""``mlogit ..., baseoutcome(#)``: a command option, so it belongs on ``fit()`` too.

The audit row said "``e(baseoutcome)`` records it but does not take effect". That turned out to be stale in one
direction and right in another: ``from_formula(baseoutcome=)`` had always worked and really did re-parameterise the
fit, but ``fit(baseoutcome=)`` raised ``TypeError`` -- so a caller who built the model first could not use the option at
all. Stata has no such split; ``baseoutcome()`` is an option of the ``mlogit`` command.

MEASURED on StataNow 19.5 (``mlogit yo x, baseoutcome(2)``)::

    1            |
          x |   .0035653  .1260566   0.03  0.977
    2            |  (base outcome)
    3            |

So the chosen level becomes the all-zero block, ``e(baseoutcome)`` reports it, and every other coefficient is
re-expressed RELATIVE to it -- the same likelihood under a different parameterisation, not the default estimates
relabelled.

THE DEFAULT IS THE MODE, not the first level. On Stata's auto data ``mlogit rep78 price`` picks level 3 because it is
the most frequent, which is why a fixture with a skewed outcome picks the skewed level unless told otherwise.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    outcome = rng.choice([1.0, 2.0, 3.0], size=n)
    return pd.DataFrame({"yo": outcome, "x": x})


def _fit(**kwargs):
    return ws.MultinomialLogit.from_formula("yo ~ x", _frame()).fit(**kwargs)


def test_fit_accepts_baseoutcome() -> None:
    """THE FIX: this raised TypeError, so the option existed only on `from_formula`."""

    assert _fit(baseoutcome=2) is not None


def test_the_chosen_level_becomes_the_base() -> None:
    reported = _fit(baseoutcome=2)
    assert float(reported.e["baseoutcome"]) == 2.0


def test_the_default_base_is_the_mode() -> None:
    """Not the first level. The fixture's outcome is drawn uniformly, so the mode is whichever level happens to be
    most frequent -- asserted by recomputing it rather than hard-coding a level that could change with the seed."""

    frame = _frame()
    counts = frame["yo"].value_counts()
    expected_mode = float(counts.index[0])
    reported = _fit()
    assert float(reported.e["baseoutcome"]) == pytest.approx(expected_mode)


def test_the_rendered_table_marks_the_base_outcome() -> None:
    text = _fit(baseoutcome=2).summary()
    assert "(base outcome)" in text


def test_the_base_row_carries_no_coefficients() -> None:
    """Stata prints the base level as a bare `(base outcome)` line, not a block of zeros."""

    text = _fit(baseoutcome=2).summary()
    rows = text.split("\n")
    base_at = next(i for i, line in enumerate(rows) if "(base outcome)" in line)
    # The line itself is the marker; nothing numeric shares it.
    assert not any(char.isdigit() for char in rows[base_at].replace("(base outcome)", ""))


def test_changing_the_base_changes_the_estimates() -> None:
    """A different base is a different parameterisation: the fit is not merely relabelled."""

    first = np.asarray(_fit(baseoutcome=1).params, dtype=float)
    second = np.asarray(_fit(baseoutcome=2).params, dtype=float)
    assert not np.allclose(first, second)


def test_the_log_likelihood_is_unchanged() -> None:
    """Same likelihood, different coordinates -- so the maximised value must not move."""

    one = _fit(baseoutcome=1)
    two = _fit(baseoutcome=2)
    assert float(one.e["ll"]) == pytest.approx(float(two.e["ll"]), rel=1e-8)


def test_a_level_the_outcome_does_not_take_is_refused() -> None:
    with pytest.raises(Exception, match="does not take"):
        _fit(baseoutcome=9)


def test_the_error_lists_the_levels_present() -> None:
    with pytest.raises(Exception) as captured:
        _fit(baseoutcome=9)
    message = str(captured.value)
    assert "1" in message and "2" in message and "3" in message


def test_from_formula_and_fit_agree() -> None:
    """The two routes must reach the same fit, otherwise the split survived in a subtler form."""

    via_formula = ws.MultinomialLogit.from_formula(
        "yo ~ x", _frame(), baseoutcome=2
    ).fit()
    via_fit = _fit(baseoutcome=2)
    np.testing.assert_allclose(
        np.asarray(via_formula.params, dtype=float),
        np.asarray(via_fit.params, dtype=float),
        rtol=1e-10,
    )
    assert float(via_formula.e["baseoutcome"]) == float(via_fit.e["baseoutcome"])


def test_the_other_discrete_commands_do_not_grow_the_option() -> None:
    """`baseoutcome` is mlogit-only: a logit has one coefficient vector and no level to normalise away."""

    frame = _frame().assign(binary=lambda f: (f["yo"] > 1).astype(float))
    with pytest.raises(TypeError):
        ws.Logit.from_formula("binary ~ x", frame).fit(baseoutcome=2)
