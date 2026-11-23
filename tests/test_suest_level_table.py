"""``suest ..., level()`` and the coefficient table, plus ``eform`` refused as Stata refuses it.

Section 9.4 recorded ``level()`` and ``eform()`` as missing. Checking them found something larger: ``SuestResults``
printed only a summary of the parameter names, never a coefficient table at all. ``level()`` has nothing to act on
without that table, so both are delivered together here.

MEASURED on StataNow 19.5 (300 rows, ``regress y1 x1`` and ``regress y2 x2`` stored as m1/m2)::

    suest m1 m2
        Simultaneous results for m1, m2                            Number of obs = 300

        ------------------------------------------------------------------------------
                     |               Robust
                     | Coefficient  std. err.      z    P>|z|     [95% conf. interval]
        -------------+----------------------------------------------------------------
        m1_mean      |
                  x1 |   .5961799   .0607469     9.81   0.000     .4771183    .7152416
               _cons |   .9547263    .057704    16.55   0.000     .8416285    1.067824

    suest m1 m2, level(90)
        same table, header reads "[90% conf. interval]", and ONLY the two bounds move.

    suest m1 m2, eform
        fails: option eform not allowed (r(198))

THE REFUSAL HAS A REASON VISIBLE IN THE OUTPUT. A suest result stacks a ``mean`` equation and a ``lnvar`` equation per
model; exponentiating a mean coefficient and a log-variance are different transforms, so one ``eform`` cannot mean one
thing for the whole table. Accepting the option silently -- or applying it to everything -- would be a difference the
reference does not have.

KNOWN DIFFERENCE, NOT INTRODUCED HERE: the standard errors come out about 0.17% below Stata's (ours .0606455 against
.0607469). The coefficients agree to every printed digit, and the gap is in the sandwich covariance this package
builds, which predates this round. Interval and level behaviour are unaffected and are what this file tests.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `suest m1 m2`.
STATA_COEFFICIENTS = {"m1:Intercept": 0.9547263, "m1:x1": 0.5961799,
                       "m2:Intercept": 1.925986, "m2:x2": 0.2330539}


def _models():
    rng = np.random.default_rng(4401)
    n = 300
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y1 = 1.0 + 0.5 * x1 + rng.normal(size=n)
    y2 = 2.0 + 0.3 * x2 + rng.normal(size=n)
    frame = pd.DataFrame({"y1": y1, "y2": y2, "x1": x1, "x2": x2})
    return (
        ws.Regress.from_formula("y1 ~ x1", frame).fit(),
        ws.Regress.from_formula("y2 ~ x2", frame).fit(),
    )


def _suest(**kwargs):
    first, second = _models()
    return ws.suest((first, second), names=("m1", "m2"), **kwargs)


def test_the_table_is_printed_at_all() -> None:
    """THE LARGER GAP: it printed a parameter-name summary, not a table."""

    text = str(_suest())
    assert "Simultaneous results for m1, m2" in text
    assert "Coefficient" in text
    assert "std. err." in text
    assert "P>|z|" in text


def test_the_coefficients_match_stata() -> None:
    """Compared as NUMBERS from the rendered rows, not as substrings: `1.925986` prints as `1.9259862` here because
    this package has the full-precision value (`1.9259862` against Stata's rounded display), so a substring search for
    `1.9259860` would fail against a correct table.
    """

    text = str(_suest())
    rows = [
        line
        for line in text.split("\n")
        if "|" in line and "---" not in line and "Coefficient" not in line and "Robust" not in line
    ]
    printed = []
    for row in rows:
        cell = row.split("|", 1)[1].strip()
        if not cell:
            continue
        # A numeric row starts with a sign or a digit; the equation headers ("m1_mean") do not.
        if not (cell[0].isdigit() or cell[0] in "-."):
            continue
        printed.append(float(cell.split()[0]))
    for expected in STATA_COEFFICIENTS.values():
        assert any(value == pytest.approx(expected, abs=5e-6) for value in printed), expected


def test_the_headline_carries_the_observation_count() -> None:
    assert "Number of obs = 300" in str(_suest())


def test_every_parameter_appears() -> None:
    text = str(_suest())
    # The label is immediately followed by the pipe, so `x1|` is the form that appears (no padding for a
    # two-character name in a 13-wide field).
    assert "x1|" in text
    assert "x2|" in text
    # The constant is labelled `Intercept` -- this package's parameter name -- not Stata's `_cons`. The label
    # difference is recorded; what matters here is that both models' constants are present.
    assert text.count("Intercept") == 2


def test_the_equations_are_grouped() -> None:
    """Stata prints the equation name on its own line before its coefficients."""

    text = str(_suest())
    assert "m1_mean" in text
    assert "m2_mean" in text


def test_level_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    assert _suest(level=0.90).level == 0.90


def test_level_changes_only_the_interval() -> None:
    """The statistic, the standard error and the covariance must be identical at every level -- Stata's behaviour."""

    ninety_five = _suest()
    ninety = _suest(level=0.90)
    np.testing.assert_allclose(ninety_five.params, ninety.params)
    np.testing.assert_allclose(ninety_five.covariance, ninety.covariance)


def test_the_interval_header_tracks_the_level() -> None:
    assert "[90% conf. interval]" in str(_suest(level=0.90))
    assert "[99% conf. interval]" in str(_suest(level=0.99))
    assert "[95% conf. interval]" in str(_suest())


def test_a_higher_level_widens_the_interval() -> None:
    """Read from the rendered rows, so a format regression is caught too."""

    def bounds(level: float) -> tuple[float, float]:
        row = next(
            line for line in str(_suest(level=level)).split("\n") if "x1|" in line or " x1 |" in line
        )
        pieces = row.split("|", 1)[1].split()
        return float(pieces[4]), float(pieces[5])

    low = bounds(0.90)
    mid = bounds(0.95)
    high = bounds(0.99)
    assert high[0] < mid[0] < low[0]
    assert low[1] < mid[1] < high[1]


def test_the_interval_is_symmetric_about_the_estimate() -> None:
    """Arithmetic rather than transcription: lower and upper are estimate -/+ crit * se, so their midpoint is the
    estimate to printing precision."""

    row = next(line for line in str(_suest()).split("\n") if "x1|" in line or " x1 |" in line)
    pieces = [float(value) for value in row.split("|", 1)[1].split()]
    estimate, lower, upper = pieces[0], pieces[4], pieces[5]
    assert (lower + upper) / 2.0 == pytest.approx(estimate, abs=1e-7)


def test_eform_is_refused_as_stata_refuses_it() -> None:
    """Stata: `option eform not allowed` (r(198)). A suest table stacks mean and log-variance equations, so one
    exponential cannot apply to both."""

    with pytest.raises(ValueError, match="eform"):
        _suest(eform=True)


def test_the_estimates_are_the_concatenated_components() -> None:
    """The stacked vector is exactly the two fits' coefficients, in order -- which is what makes the table readable
    against the components."""

    first, second = _models()
    combined = ws.suest((first, second), names=("m1", "m2"))
    expected = list(np.asarray(first.params, dtype=float)) + list(
        np.asarray(second.params, dtype=float)
    )
    np.testing.assert_allclose(np.asarray(combined.params, dtype=float), expected)
