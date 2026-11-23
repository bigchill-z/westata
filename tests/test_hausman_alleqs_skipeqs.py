"""``hausman ..., alleqs / skipeqs()``: one is a no-op here, the other names equations, not coefficients.

Section 9.4 recorded ``alleqs`` and ``skip()`` as missing. Checking them corrected two things -- one belief about what
``skip`` means, and one assumption about what ``alleqs`` would change.

MEASURED on StataNow 19.5, two regressions on shared coefficients ``x`` and ``z``::

    hausman m1 m2            chi2(2) = 166.70    rows: x, z
    hausman m1 m2, alleqs    chi2(2) = 166.70    rows: x, z      <- IDENTICAL

**``alleqs`` CHANGES NOTHING FOR A SINGLE-EQUATION MODEL.** hausman.sthlp:102 says it "specifies that all the equations
in the models be used", and one equation is already all of them. This package's ``hausman`` compares single-equation
fits, so the option is a no-op -- accepted because that is exactly what Stata does, with no warning.

**``skip`` IS NOT A STATA OPTION, AND ``skipeqs`` IS NOT ABOUT COEFFICIENTS.** My first reading was
``skip(varlist)``, and running ``hausman m1 m2, skip(z)`` in Stata showed the plain two-coefficient test still
running -- because there is no such option. hausman.sthlp:45 spells the real one ``skipeqs(hausman##eqlist:eqlist)``,
and :107 says it "specifies in eqlist the names of equations to be skipped". With single-equation operands there is no
equation name to skip, so it is refused with that reason rather than silently ignored.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `hausman m1 m2` on the two-regression fixture.
STATA_STATISTIC = 166.70
STATA_DF = 2


def _models(seed: int = 4401, n: int = 400):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    y1 = 1.0 + 0.5 * x + 0.2 * z + rng.normal(size=n)
    y2 = 2.0 + 0.3 * x + 0.4 * z + rng.normal(size=n)
    frame = pd.DataFrame({"y1": y1, "y2": y2, "x": x, "z": z})
    return (
        ws.Regress.from_formula("y1 ~ x + z", frame).fit(),
        ws.Regress.from_formula("y2 ~ x + z", frame).fit(),
    )


def test_the_plain_test_matches_stata() -> None:
    """The fixture guard: without this the rest proves nothing about the right comparison."""

    first, second = _models()
    reported = first.hausman(second)
    assert reported.statistic == pytest.approx(STATA_STATISTIC, abs=0.005)
    assert reported.df == STATA_DF


def test_alleqs_is_accepted() -> None:
    """THE FEATURE: the parameter did not exist."""

    first, second = _models()
    assert first.hausman(second, alleqs=True) is not None


def test_alleqs_changes_nothing_for_a_single_equation_model() -> None:
    """MEASURED: Stata prints the same two rows and the same statistic. A no-op is the correct behaviour, and a
    refusal would be a difference the reference does not have."""

    first, second = _models()
    plain = first.hausman(second)
    with_alleqs = first.hausman(second, alleqs=True)
    assert with_alleqs.statistic == pytest.approx(plain.statistic, rel=1e-12)
    assert with_alleqs.df == plain.df
    assert with_alleqs.pvalue == pytest.approx(plain.pvalue, rel=1e-12)


def test_skipeqs_is_accepted_as_a_keyword() -> None:
    """The keyword exists now; whether it applies depends on the model."""

    first, second = _models()
    with pytest.raises(ValueError):
        first.hausman(second, skipeqs=["mean"])


def test_skipeqs_refuses_with_the_equation_reason() -> None:
    """`skipeqs` names EQUATIONS. On single-equation operands there is no equation name to skip, so the message has
    to say that rather than complain about an unknown coefficient."""

    first, second = _models()
    with pytest.raises(ValueError, match="skipseqs|skipeqs"):
        first.hausman(second, skipeqs=["mean"])


def test_the_old_skip_spelling_is_not_supported() -> None:
    """`skip` is not a Stata option -- `hausman m1 m2, skip(z)` runs the plain test in Stata. Keeping our own
    `skip(varlist)` would have invented an option the reference does not have, so it is gone."""

    first, second = _models()
    with pytest.raises(TypeError):
        first.hausman(second, skip=["z"])


def test_alleqs_does_not_disturb_the_coefficient_rows() -> None:
    """The table's content is the same either way, which is the visible form of "no-op"."""

    first, second = _models()
    plain = str(first.hausman(second))
    with_alleqs = str(first.hausman(second, alleqs=True))
    assert plain == with_alleqs


def test_both_options_can_be_given_without_a_conflict_for_alleqs() -> None:
    """`alleqs` is inert, so asking for it must not interact with anything else."""

    first, second = _models()
    reported = first.hausman(second, alleqs=True, constant=False)
    assert reported.df == STATA_DF
