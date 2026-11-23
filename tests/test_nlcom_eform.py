"""``nlcom ..., eform``: the same three defects as ``lincom``, plus a different header word.

Round 214 fixed ``lincom x, or`` -- untransformed standard error, stale header, and a lost response name. This file
records that ``nlcom`` carried exactly the same three, which is expected: both build a ``LincomResults``, and both
transformed only the estimate and the interval.

MEASURED on StataNow 19.5 (``logit ybin x`` then ``nlcom _b[x]`` and ``nlcom _b[x], eform``)::

     nlcom _b[x]         ybin | Coefficient  Std. err.      z  ...   _nl_1 |  .6215858  .1394829  4.46
     nlcom _b[x], eform  ybin |     exp(b)   Std. err.      z  ...   _nl_1 |  1.861878  .2597001  4.46

**THE HEADER WORD DIFFERS FROM `lincom`.** ``lincom x, or`` writes "Odds ratio" and LEFT-aligns it at column 15;
``nlcom _b[x], eform`` writes "exp(b)" and RIGHT-aligns it so it ends at column 25. Two transforms, two words, two
alignments -- treating them alike misaligns one of the two tables.

``z`` AND ``p`` ARE UNCHANGED, as everywhere: they come from the untransformed estimate and error.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA_RAW = (0.6215858, 0.1394829, 4.46)
STATA_EFORM = (1.861878, 0.2597001, 4.46)
#: The two headers, character for character.
STATA_HEADER_RAW = (
    "        ybin | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]"
)
STATA_HEADER_EFORM = "        ybin |     exp(b)   Std. err.      z    P>|z|     [95% conf. interval]"


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    return pd.DataFrame({"ybin": (0.3 + 0.5 * x + rng.normal(size=n) > 0).astype(float), "x": x})


def _nlcom(**kwargs) -> str:
    result = ws.Logit.from_formula("ybin ~ x", _frame()).fit()
    return str(result.nlcom("_b[x]", **kwargs))


def _header(text: str) -> str:
    return next(line for line in text.split("\n") if "Std. err." in line)


def _row(text: str) -> str:
    return next(line for line in text.split("\n") if "|" in line and "Std. err." not in line and line.strip())


def test_eform_is_accepted() -> None:
    """The parameter existed before this round; what was wrong is what it produced."""

    assert "exp(b)" in _nlcom(eform=True)


def test_the_standard_error_is_exponentiated() -> None:
    """DEFECT 1. It printed .1394829 beside a 1.861878 estimate."""

    row = _row(_nlcom(eform=True))
    printed = float(row.split("|", 1)[1].split()[1])
    assert printed == pytest.approx(STATA_EFORM[1], abs=5e-7)
    assert printed == pytest.approx(STATA_EFORM[0] * STATA_RAW[1], rel=1e-6)


def test_the_estimate_is_exponentiated() -> None:
    row = _row(_nlcom(eform=True))
    assert float(row.split("|", 1)[1].split()[0]) == pytest.approx(STATA_EFORM[0], abs=5e-7)


def test_the_statistic_is_not_recomputed() -> None:
    """`z` comes from the untransformed pair: 4.46, not 1.861878/.2597001 = 7.17."""

    row = _row(_nlcom(eform=True))
    printed = float(row.split("|", 1)[1].split()[2])
    assert printed == pytest.approx(STATA_EFORM[2], abs=0.02)
    assert printed != pytest.approx(STATA_EFORM[0] / STATA_EFORM[1], rel=1e-2)


def test_the_header_says_exp_b_not_odds_ratio() -> None:
    """THE DISTINCTION FROM `lincom`. An odds-ratio word on a general nonlinear expression would claim a meaning the
    quantity does not have."""

    header = _header(_nlcom(eform=True))
    assert "exp(b)" in header
    assert "Odds ratio" not in header


def test_the_header_matches_stata_character_for_character() -> None:
    assert _header(_nlcom(eform=True)) == STATA_HEADER_EFORM
    assert _header(_nlcom()) == STATA_HEADER_RAW


def test_the_response_name_is_printed() -> None:
    """DEFECT 3. Without it the left column was empty and every heading sat one column right of Stata's."""

    header = _header(_nlcom(eform=True))
    assert "ybin" in header
    assert header.index("|") == 13


def test_the_exp_b_header_is_right_aligned() -> None:
    """`exp(b)` ENDS at column 25 -- unlike `lincom`'s "Odds ratio", which starts at column 15."""

    header = _header(_nlcom(eform=True))
    start = header.index("exp(b)")
    assert start == 19
    assert start + len("exp(b)") == 25


def test_the_two_transformed_forms_align_differently() -> None:
    """A structural check: the `nlcom` header must NOT look like the `lincom` one."""

    result = ws.Logit.from_formula("ybin ~ x", _frame()).fit()
    nlcom_header = _header(str(result.nlcom("_b[x]", eform=True)))
    lincom_header = _header(str(result.lincom("x", eform=True)))
    assert nlcom_header != lincom_header
    assert "Odds ratio" in lincom_header
    assert "exp(b)" in nlcom_header


def test_the_interval_is_exp_of_the_untransformed_bounds() -> None:
    from scipy import stats

    z = float(stats.norm.ppf(0.975))
    estimate, std_err, _ = STATA_RAW
    row = _row(_nlcom(eform=True))
    pieces = row.split("|", 1)[1].split()
    assert float(pieces[4]) == pytest.approx(float(np.exp(estimate - z * std_err)), abs=5e-6)
    assert float(pieces[5]) == pytest.approx(float(np.exp(estimate + z * std_err)), abs=5e-6)


def test_the_default_table_is_unchanged() -> None:
    row = _row(_nlcom())
    pieces = row.split("|", 1)[1].split()
    assert float(pieces[0]) == pytest.approx(STATA_RAW[0], abs=5e-7)
    assert float(pieces[1]) == pytest.approx(STATA_RAW[1], abs=5e-7)
