"""``mlogit ..., rr``: implemented, plus two pre-existing display defects the option made visible.

Section 5.6 records ``level(#)``/``rr`` as missing. ``rr`` is implemented this round -- and checking it exposed two
defects that were there all along, visible in the PLAIN fit as well.

MEASURED on StataNow 19.5 (250 rows, 3 outcomes)::

    mlogit yo x
    -------------------------+------------------------
    1                        |
                           x |  -.3240659   .1673016    -1.94   0.053     -.651971    .0038392
                       _cons |  -.5783114   .1581444    -3.66   0.000    -.8882687    -.268354
    -------------------------+------------------------
    2                        |  (base outcome)
    -------------------------+------------------------
    3                        |
                           x |   .4527795   .1671755     2.71   0.007     .1251215    .7804375
                       _cons |  -.6217366    .161534    -3.85   0.000    -.9383374   -.3051358

    mlogit yo x, rr   -- the same layout with the header "RRR" and
                         "Note: _cons estimates baseline relative risk for each outcome."

**DEFECT 1: NO EQUATION HEADINGS.** The parameters are named ``1:Intercept``/``1:x``, but the renderer's equation
detection only recognised word-shaped heads (``y``, ``inflate``, known outcome names), so a bare numeric head was
left as a row label and the table printed ``1#Intercept`` with no headings at all. ``e(k_eq)`` says how many
equations exist, which is what makes a numeric head identifiable.

**DEFECT 2: THE BASE OUTCOME PRINTED AS ESTIMATES.** The reference category's parameters exist in ``e(b)`` as exact
zeros, so the base level printed two rows of ``0  0  .  .  0  0``. Those look like an estimate of zero rather than a
category that was never estimated. ``e(baseoutcome)`` names it, and Stata prints one line: ``2 | (base outcome)``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `mlogit yo x`: (x, _cons) per equation.
STATA = {
    "1": {"x": (-0.3240659, 0.1673016, -1.94), "_cons": (-0.5783114, 0.1581444, -3.66)},
    "3": {"x": (0.4527795, 0.1671755, 2.71), "_cons": (-0.6217366, 0.161534, -3.85)},
}
RRR_NOTE = "Note: _cons estimates baseline relative risk for each outcome."


def _frame(seed: int = 4401, n: int = 250) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = np.digitize(0.4 * x + rng.normal(size=n), bins=[-0.6, 0.6]).astype(float) + 1
    return pd.DataFrame({"yo": y, "x": x})


def _fit(**kwargs):
    return ws.MultinomialLogit.from_formula("yo ~ x", _frame()).fit(**kwargs)


def test_rr_is_accepted() -> None:
    """THE FEATURE: `fit(eform=True)` raised TypeError."""

    assert np.all(np.isfinite(np.asarray(_fit(eform=True).params, dtype=float)))


def test_the_header_is_rrr_not_odds_ratio() -> None:
    text = str(_fit(eform=True).summary())
    assert "RRR" in text
    assert "Odds ratio" not in text


def test_the_note_names_relative_risk() -> None:
    text = str(_fit(eform=True).summary())
    assert RRR_NOTE in text
    assert "baseline odds" not in text


def test_equation_headings_are_printed() -> None:
    """DEFECT 1. Before this round the table had no headings and rows read `1#Intercept`."""

    text = str(_fit().summary())
    assert "1#Intercept" not in text
    heading_rows = [line for line in text.split("\n") if line.rstrip().endswith("|") and "|" in line]
    heads = [line.strip().rstrip("|").strip() for line in heading_rows]
    assert "1" in heads
    assert "3" in heads


def test_the_base_outcome_is_marked_and_shown_once() -> None:
    """DEFECT 2. It printed two rows of exact zeros instead."""

    text = str(_fit().summary())
    assert text.count("(base outcome)") == 1
    assert "(base outcome)" in text


def test_the_base_outcome_is_not_shown_as_zero_estimates() -> None:
    """The two `0  0  .  .  0  0` rows must be gone: they read as an estimated zero."""

    text = str(_fit().summary())
    zero_rows = [
        line
        for line in text.split("\n")
        if "|" in line and line.split("|", 1)[1].split()[:2] == ["0", "0"]
    ]
    assert not zero_rows, zero_rows


def test_the_coefficients_match_stata() -> None:
    """Read the printed rows, keyed by the equation the heading introduces -- a positional parse would mix the
    blocks up because z and p interleave."""

    text = str(_fit().summary())
    current = None
    seen: dict[str, dict[str, tuple[float, ...]]] = {}
    for line in text.split("\n"):
        stripped = line.strip()
        if not stripped or "|" not in line:
            continue
        head, _, rest = line.partition("|")
        if not rest.strip():
            current = head.strip()
            seen.setdefault(current, {})
            continue
        pieces = rest.split()
        if len(pieces) < 3 or current is None:
            continue
        try:
            values = tuple(float(piece) for piece in pieces[:3])
        except ValueError:
            continue
        seen[current][head.strip()] = values
    for equation, expected in STATA.items():
        assert equation in seen, sorted(seen)
        for name, (estimate, error, statistic) in expected.items():
            assert seen[equation][name][0] == pytest.approx(estimate, rel=1e-6)
            assert seen[equation][name][1] == pytest.approx(error, rel=1e-5)
            assert seen[equation][name][2] == pytest.approx(statistic, abs=0.02)


def test_the_option_does_not_move_the_estimates() -> None:
    plain = np.asarray(_fit().params, dtype=float)
    viewed = np.asarray(_fit(eform=True).params, dtype=float)
    np.testing.assert_allclose(plain, viewed, rtol=0.0, atol=0.0)


def test_the_first_column_is_exp_of_the_coefficient() -> None:
    result = _fit(eform=True)
    names = [str(n) for n in result.param_names]
    params = np.asarray(result.params, dtype=float)
    index = names.index("3:x")
    text = str(result.summary())
    printed = [
        float(line.split("|", 1)[1].split()[0])
        for line in text.split("\n")
        if line.strip().startswith("x |")
    ]
    assert float(np.exp(params[index])) in [pytest.approx(value, rel=1e-6) for value in printed]


def test_the_summary_is_stable_across_calls() -> None:
    """The base-outcome bookkeeping is per-call state: rendering twice must give the same text, not lose the marker on
    the second pass or print it twice."""

    result = _fit()
    assert str(result.summary()) == str(result.summary())
