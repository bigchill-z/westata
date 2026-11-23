"""``tobit``/``truncreg``/``intreg ..., eform``: computed, then never printed -- and ``probit`` must refuse it.

Three findings, in decreasing order of severity.

**1. ``probit`` ACCEPTED AN OPTION STAT REJECTS.** MEASURED on StataNow 19.5: ``probit ybin x, or`` and
``probit ybin x, eform`` both return r(198) "option not allowed". ``_DiscreteBase.fit`` is shared with ``logit``, so
the probit subclass inherited the flag and rendered an "Odds ratio" header on a link that has no odds. Same defect
as ``oprobit`` in round 191.

**2. ``eform`` WAS A NO-OP FOR tobit/truncreg/intreg.** ``_apply_limited_eform`` and ``_apply_tobit_eform`` computed
``eform_b``/``eform_se``/``eform_ci`` and the renderer read none of them, so ``fit(eform=True)`` produced a table
byte-identical to ``fit()``. This is the THIRD occurrence of the same shape (``ologit or`` in round 191, the
``_DiscreteBase`` arrays before that, these two helpers now) -- computing the answer is not the same as showing it.

**3. The transform excludes the scale row.** MEASURED::

    tobit ypos x, ll(0) eform     ypos | exp(b) ...   x 1.260907 .0633285 4.62   _cons 3.647814 .1785316 26.44
                                  var(e.ypos) .5987593  (RAW)
    truncreg ypos x, ll(0) eform  ypos | exp(b) ...   x 1.424902 ...   /sigma .9602774  (RAW)
    Both close with: Note: Estimates are transformed only in the first equation.

Ours now reproduces the tobit row pair exactly and leaves ``var(e.ypos)``/``/sigma`` on their raw scale.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, `tobit ypos x, ll(0) eform`: (estimate, se, t).
STATA_TOBIT = {"x": (1.260907, 0.0633285, 4.62), "_cons": (3.647814, 0.1785316, 26.44)}
NOTE = "Note: Estimates are transformed only in the first equation."


def _frame(seed: int = 4401, n: int = 250) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    return pd.DataFrame({"ypos": np.abs(1.0 + 0.5 * x + rng.normal(size=n)) + 0.1, "x": x})


def _binary_frame(seed: int = 4401, n: int = 250) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    return pd.DataFrame({"ybin": (0.3 + 0.5 * x + rng.normal(size=n) > 0).astype(float), "x": x})


def test_probit_refuses_eform_like_stata() -> None:
    """THE MOST SEVERE FINDING: an option Stata rejects was rendered as a real table."""

    with pytest.raises(UnsupportedError, match="probit"):
        ws.Probit.from_formula("ybin ~ x", _binary_frame()).fit(eform=True)


def test_probit_still_fits_without_the_option() -> None:
    result = ws.Probit.from_formula("ybin ~ x", _binary_frame()).fit()
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_logit_is_unaffected() -> None:
    """The refusal must be scoped to the probit link; logit's odds ratio is real."""

    text = str(ws.Logit.from_formula("ybin ~ x", _binary_frame()).fit(eform=True).summary())
    assert "Odds ratio" in text


def test_tobit_eform_now_changes_the_output() -> None:
    """THE SECOND FINDING. Before this round both texts were identical."""

    frame = _frame()
    plain = str(ws.Tobit.from_formula("ypos ~ x", frame).fit().summary())
    viewed = str(ws.Tobit.from_formula("ypos ~ x", frame).fit(eform=True).summary())
    assert plain != viewed


def test_tobit_header_and_note() -> None:
    text = str(ws.Tobit.from_formula("ypos ~ x", _frame()).fit(eform=True).summary())
    assert "exp(b)" in text
    assert "Odds ratio" not in text
    assert NOTE in text


def test_tobit_values_match_stata() -> None:
    text = str(ws.Tobit.from_formula("ypos ~ x", _frame()).fit(eform=True).summary())
    rows = {}
    for line in text.split("\n"):
        if "|" not in line:
            continue
        name, rest = line.split("|", 1)
        pieces = rest.split()
        if len(pieces) < 3:
            continue
        try:
            rows[name.strip()] = tuple(float(piece) for piece in pieces[:3])
        except ValueError:
            continue
    for name, expected in STATA_TOBIT.items():
        assert rows[name][0] == pytest.approx(expected[0], rel=1e-6), name
        assert rows[name][1] == pytest.approx(expected[1], rel=1e-5), name
        assert rows[name][2] == pytest.approx(expected[2], abs=0.02), name


def test_the_tobit_scale_row_is_not_transformed() -> None:
    """`var(e.ypos)` is an auxiliary parameter: Stata prints .5987593 raw, and exp() of the coefficient would be a
    different number entirely."""

    frame = _frame()

    def scale_line(**kwargs) -> str:
        text = str(ws.Tobit.from_formula("ypos ~ x", frame).fit(**kwargs).summary())
        return [line for line in text.split("\n") if "var(" in line][0]

    # The property to pin is that the ROW IS UNAFFECTED, not a particular arithmetic relation between the stored
    # parameter and the printed value: `params` stores the scale on whatever internal parameterisation the module
    # uses, and the printed `var(e.ypos)` is derived from it. Comparing the two rows directly tests the actual
    # claim -- eform transforms the regression equation only.
    assert scale_line() == scale_line(eform=True)
    # And the printed value really is Stata's .5987593, so the row is not merely self-consistent.
    assert ".5987593" in scale_line(eform=True)


def test_truncreg_eform_changes_the_output() -> None:
    frame = _frame()
    plain = str(ws.TruncatedRegress.from_formula("ypos ~ x", frame, lower=0.0).fit().summary())
    viewed = str(
        ws.TruncatedRegress.from_formula("ypos ~ x", frame, lower=0.0).fit(eform=True).summary()
    )
    assert plain != viewed


def test_truncreg_header_note_and_raw_sigma() -> None:
    result = ws.TruncatedRegress.from_formula("ypos ~ x", _frame(), lower=0.0).fit(eform=True)
    text = str(result.summary())
    assert "exp(b)" in text
    assert NOTE in text
    # `/sigma` prints its raw value, not exp() of it.
    names = [str(n) for n in result.param_names]
    index = names.index("/sigma")
    raw = float(np.asarray(result.params, dtype=float)[index])
    printed = [
        float(line.split("|", 1)[1].split()[0])
        for line in text.split("\n")
        if "/sigma" in line and "|" in line
    ]
    assert printed[0] == pytest.approx(raw, rel=1e-4)


def test_the_option_never_moves_the_estimates() -> None:
    frame = _frame()
    for build in (
        lambda **k: ws.Tobit.from_formula("ypos ~ x", frame).fit(**k),
        lambda **k: ws.TruncatedRegress.from_formula("ypos ~ x", frame, lower=0.0).fit(**k),
    ):
        np.testing.assert_allclose(
            np.asarray(build().params, dtype=float),
            np.asarray(build(eform=True).params, dtype=float),
            rtol=0.0,
            atol=0.0,
        )


def test_without_the_option_the_header_is_coefficient() -> None:
    text = str(ws.Tobit.from_formula("ypos ~ x", _frame()).fit().summary())
    assert "Coefficient" in text
    assert "exp(b)" not in text
