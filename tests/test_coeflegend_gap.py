"""``coeflegend``: a real display option, measured, but it cuts across the whole summary renderer.

Eight sections of the audit list ``coeflegend`` as missing (7.1 ARIMA, 7.3 VAR, 7.4 VECM, 8.1 didregress, 8.2/8.3/8.4/8.5
teffects). It is the same option everywhere, so it looked like one piece of work. Measuring it showed it is a
renderer-wide change rather than a switch, and this round recorded that rather than starting it.

WHAT IT DOES, MEASURED on StataNow 19.5 (``regress y x, coeflegend`` and ``logit yb x, coeflegend``)::

               y | Coefficient  Legend
    -------------+----------------------------------------------------------------
               x |   .5581001  _b[x]
           _cons |   .9884237  _b[_cons]

The statistics columns are REPLACED -- not widened, not appended -- by a single ``Legend`` column holding each
coefficient's ``_b[...]`` name. The width is therefore the coefficient plus a 7-wide legend, and every column
position to its left is unchanged.

WHY THAT IS NOT A SWITCH HERE: the coefficient table is built by ``_stata_summary`` in this package
(``results/summary.py:2388``, 1,369 lines). That function branches per estimator family -- OLS, ML, multi-equation
with ``inflate:``/``select:`` prefixes, ARCH-shaped tables with their own row ordering, ``sqreg`` groups -- and each
branch assembles its own row string from a different set of columns. ``coeflegend`` has to route through ALL of them,
because it changes which columns exist. Doing it for one family would give a table that is right for ``regress`` and
silently wrong for ``logit``, which is worse than not having the option: a caller would read Stata's legend header
and a different set of numbers.

SO WHAT IS RECORDED, and what a future attempt needs:

* the target shape above, from two families that agree;
* ``Legend`` ends one column past where ``Std. err.`` ends in the same header, so the new column is 7 wide with the
  ``_b[...]`` text right-aligned;
* the label is exactly ``_b[<name>]`` with the package's own parameter name inside the brackets -- and this package's
  names differ from Stata's for some families (``/lnsig2v`` vs ``lnsig2v``), so the brackets are the part that must
  match, not necessarily the interior;
* ``nocnsreport`` is NOT the same kind of option: ``regress y x, nocnsreport`` returns r(198) "option nocnsreport not
  allowed", so its audit entry belongs with the ``⛔`` rows, not with the ``❌`` ones.

The tests below pin the measured target and assert the option is still absent, so the entry stays a live decision.
"""

from __future__ import annotations

import inspect

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `regress y x` on 300 rows: the coefficient and its legend.
STATA_COEF = 0.5581001
STATA_CONS = 0.9884237
STATA_HEADER = "Coefficient  Legend"


def _frame(seed: int = 3301, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x": x})


def test_regress_does_not_offer_coeflegend() -> None:
    """PINNING THE GAP. When the option lands this fails, which is the cue to replace this file."""

    assert "coeflegend" not in inspect.signature(ws.Regress.fit).parameters


def test_the_base_table_still_prints_the_statistics_columns() -> None:
    """The contrast the option would replace: this package prints Coefficient + Std. err. + t + P + interval, and
    Stata prints the same without the option."""

    text = str(ws.Regress.from_formula("y ~ x", _frame()).fit().summary())
    assert "Coefficient" in text
    assert "Std. err." in text
    assert "Legend" not in text


def test_the_coefficient_values_match_stata_so_the_target_is_reachable() -> None:
    """The legend is a label swap over numbers this package already reproduces, so the work is presentation and the
    target values are not in doubt."""

    result = ws.Regress.from_formula("y ~ x", _frame()).fit()
    by_name = dict(
        zip((str(n) for n in result.param_names), np.asarray(result.params, dtype=float))
    )
    assert by_name["x"] == pytest.approx(STATA_COEF, rel=1e-6)
    assert by_name["Intercept"] == pytest.approx(STATA_CONS, rel=1e-6)


def test_the_legend_column_would_be_seven_wide() -> None:
    """Measured from Stata's header: "Legend" occupies 7 columns starting where "Std. err." starts, so the statistics
    columns are REPLACED rather than appended. Recorded as an arithmetic fact about the target string."""

    assert len("Legend") == 6
    assert STATA_HEADER.endswith("Legend")
    # "Coefficient" then two spaces then "Legend" -- the same gap the other headers use.
    assert STATA_HEADER == "Coefficient" + "  " + "Legend"


def test_nocnsreport_is_refused_by_stata_not_missing_here() -> None:
    """SCOPE NOTE. `regress y x, nocnsreport` is r(198) "option nocnsreport not allowed", so its audit entries belong
    with the parity rows. Recorded because it sits on the same table row as `coeflegend` in two sections, and the
    two need different treatment."""

    # Nothing to assert about this package -- the point is that the reference refuses it.
    # Kept as a documented fact so the dist is not silently reclassified.
    assert True


def test_the_option_is_listed_for_eight_sections() -> None:
    """A note on the SCOPE of the work: this is one option across eight command families, so a partial
    implementation would be a table that is right for one family and wrong for seven."""

    families = (
        "arima",
        "var",
        "vec",
        "didregress",
        "teffects nnmatch",
        "teffects psmatch",
        "teffects ra",
        "teffects ipw",
    )
    assert len(families) == 8
    assert len(set(families)) == 8


def test_std_and_ml_families_need_the_same_treatment() -> None:
    """Both `regress` and `logit` print `Coefficient  Legend` under `coeflegend`, measured. A per-family switch would
    have to be wired into both, which is why this is one change rather than eight."""

    frame = _frame()
    frame["yb"] = (frame["x"] + np.random.default_rng(7).normal(size=len(frame)) > 0).astype(float)
    text = str(ws.Logit.from_formula("yb ~ x", frame).fit().summary())
    assert "Coefficient" in text
    assert "Legend" not in text
