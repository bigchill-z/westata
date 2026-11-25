"""``nl, define()``: substitutable expressions.

Audit 5.15 listed `define()` as missing. It works now, and the measurements show it is a NOTATIONAL device rather
than a new estimator.

MEASURED on StataNow 19.5 (300 rows, synthetic y = 1 + 2*exp(0.5x) + noise) -- the two spellings are the same fit:

    nl (y = {b0} + {b1}*exp({b2}*x))
    nl (y = {b0} + {b1}*{g:}), define(g:exp({b2}*x))

    both: /b0 1.339478   /b1 1.722421   /b2 .5570575

Ours gives 1.3394942 / 1.7224031 / 0.5570614 for BOTH spellings -- identical to each other, and about 2e-5 from
Stata's numbers, which is this package's existing `nl` accuracy rather than anything `define()` introduced.

WHY SUBSTITUTION IS THE FAITHFUL IMPLEMENTATION: `{g:}` is replaced by the defined text and the result is parsed,
so the option cannot change the estimator. Building a symbol table would mean a second name-resolution path in
the expression parser, for an option whose only purpose is avoiding a retyped expression.

TWO THINGS THE SUBSTITUTION MUST DO, both tested: resolve definitions that refer to OTHER definitions, and
detect a cycle. Without the cycle cap, `define(a:{b:}) define(b:{a:})` expands forever, and a hang is a worse
failure than a message.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.estimators.nonlinear import _expand_definitions

STATA = (1.339478, 1.722421, 0.5570575)


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 2.0 * np.exp(0.5 * x) + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x})


def _params(define=None):
    model = ws.Nl.from_formula("y = {b0} + {b1}*{g:}", _frame(), define=define or {"g": "exp({b2}*x)"})
    return np.asarray(model.fit().params, dtype=float)


def test_define_is_accepted() -> None:
    """THE FEATURE: this raised TypeError before."""

    assert _params() is not None


def test_define_matches_the_inline_spelling_exactly() -> None:
    """THE PROPERTY THAT DEFINES THE OPTION: it must not change the fit, only how the expression is written."""

    inline = np.asarray(
        ws.Nl.from_formula("y = {b0} + {b1}*exp({b2}*x)", _frame()).fit().params, dtype=float
    )
    defined = _params()
    np.testing.assert_allclose(defined, inline, rtol=1e-12)


def test_the_coefficients_match_stata() -> None:
    """Pinned at this package's existing `nl` accuracy (about 2e-5), not at the substitution's, which is exact."""

    for produced, expected in zip(_params(), STATA):
        assert produced == pytest.approx(expected, abs=1e-4)


def test_a_definition_may_refer_to_another_definition() -> None:
    """The substitution is iterative for this reason. `{h:}` names `{g:}`, which names the parameter."""

    combined = np.asarray(
        ws.Nl.from_formula(
            "y = {b0} + {b1}*{h:}",
            _frame(),
            define={"h": "{g:}", "g": "exp({b2}*x)"},
        ).fit().params,
        dtype=float,
    )
    np.testing.assert_allclose(combined, _params(), rtol=1e-12)


def test_a_cycle_is_refused_rather_than_hanging() -> None:
    """Without the pass cap this expands forever. A message beats a hang."""

    with pytest.raises(ValueError, match="cycle"):
        ws.Nl.from_formula(
            "y = {b0} + {b1}*{a:}",
            _frame(),
            define={"a": "{b:}", "b": "{a:}"},
        )


def test_the_helper_leaves_an_expression_without_placeholders_alone() -> None:
    assert _expand_definitions("b0 + b1*x", {"g": "exp(b2*x)"}) == "b0 + b1*x"


def test_the_helper_substitutes_repeated_occurrences() -> None:
    """A definition is meant to be used MORE THAN ONCE -- that is its purpose -- so every occurrence must go."""

    produced = _expand_definitions("{g:} + {g:}", {"g": "b1*x"})
    assert produced == "(b1*x) + (b1*x)"


def test_the_helper_wraps_the_body_in_parentheses() -> None:
    """`{g:}` must bind as a unit. Substituting `b0 + b1` without parentheses into `2*{g:}` would change the
    arithmetic, and the change would be silent."""

    assert _expand_definitions("2*{g:}", {"g": "b0 + b1"}) == "2*(b0 + b1)"


def test_an_unknown_placeholder_is_not_silently_dropped() -> None:
    """`{nope:}` is not defined, so it must survive the expansion and then fail in the parser -- not vanish,
    because a vanishing term would silently change the model."""

    assert "{nope:}" in _expand_definitions("b0 + {nope:}", {"g": "x"})


def test_no_definitions_means_no_change() -> None:
    assert _expand_definitions("b0 + b1*x", {}) == "b0 + b1*x"
