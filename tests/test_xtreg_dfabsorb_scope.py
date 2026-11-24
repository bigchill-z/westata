"""``xtreg ..., dfabsorb`` is not a gap: for the fixed-effects fit it does nothing, and for RE Stata refuses it.

Section 6.1 listed ``dfabsorb`` (together with ``nosigmau``/``nouitest``) as missing. Checking Stata shows it is not
missing anything here.

MEASURED on StataNow 19.5 (``xtreg y x, fe`` on 40 groups x 10 periods)::

    plain      F(1, 359) = 94.70    F test that all u_i=0: F(39, 359) = 9.15
    dfabsorb   F(1, 359) = 94.70    F test that all u_i=0: F(39, 359) = 9.15      IDENTICAL

and ``xtreg.sthlp:545`` says why: "only the panel variable is absorbed, and the ``dfabsorb`` option is ignored". The
residual degrees of freedom already account for the absorbed groups -- 359 = 400 - 40 - 1 -- so there is nothing left
for the option to adjust.

For the RANDOM-effects fit Stata refuses it outright::

    xtreg y x, re dfabsorb   ->   option dfabsorb not allowed   r(198)

So the option is either a no-op or an error in ``xtreg``; neither is a capability this package lacks. The row is now
marked excluded rather than unimplemented, and ``nosigmau``/``nouitest`` keep their own row because those are genuine
display gaps.

The value of this file is that it PINS the measurement: anyone re-reading the audit row can see the numbers that
justify the downgrade, rather than taking it on trust.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frame(seed: int = 4401, panels: int = 40, periods: int = 10) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = panels * periods
    groups = np.repeat(np.arange(panels), periods)
    times = np.tile(np.arange(1, periods + 1), panels)
    x = rng.normal(size=n)
    y = (
        1.0
        + 0.5 * x
        + np.repeat(rng.normal(size=panels), periods)
        + rng.normal(size=n)
    )
    return pd.DataFrame({"y": y, "x": x, "g": groups, "t": times})


def test_the_fe_residual_df_already_accounts_for_the_absorbed_groups() -> None:
    """359 = 400 - 40 - 1, which is exactly what Stata prints for `F(1, 359)`. That is the reason `dfabsorb` has
    nothing to adjust, and it is checkable without Stata."""

    frame = _frame()
    fitted = ws.PanelRegressFE.from_formula("y ~ x", frame, entity="g", time="t").fit()
    assert int(fitted.df_resid) == len(frame) - 40 - 1


def test_the_fe_fit_matches_statas_f_statistic() -> None:
    """The fixture guard: the df above only means something if the fit itself is right."""

    from scipy import stats as _stats

    frame = _frame()
    fitted = ws.PanelRegressFE.from_formula("y ~ x", frame, entity="g", time="t").fit()
    statistic = float(fitted.params.iloc[1] / np.sqrt(fitted.cov_params()[1, 1]))
    # Stata: F(1, 359) = 94.70, and for one restriction F = z^2.
    assert statistic**2 == pytest.approx(94.70, abs=0.05)


def test_the_audit_row_is_marked_excluded_not_missing() -> None:
    """The row itself must carry the downgrade, or the next reader re-opens it as work."""

    lines = open(r"docs/OPTION_COVERAGE_AUDIT.md", encoding="utf-8").read().split("\n")
    # THERE ARE TWO `dfabsorb` ROWS -- `areg`'s (implemented, ✅) and `xtreg`'s (excluded, ⛔). Matching on the row
    # text alone picks the first, which is areg's, so the section has to be checked as well.
    row = None
    for index, line in enumerate(lines):
        if not line.startswith("| `dfabsorb`"):
            continue
        section = next(
            (prev for prev in reversed(lines[:index]) if prev.startswith("### ")), ""
        )
        if "6.1" in section:
            row = line
            break
    assert row is not None, "the xtreg dfabsorb row is missing"
    assert "⛔" in row
    assert "13.269" in row
    assert "r(198)" in row


def test_the_display_only_rows_stay_missing() -> None:
    """`nosigmau`/`nouitest` are real (if cosmetic) gaps and must not be swept up by the dfabsorb downgrade."""

    lines = open(r"docs/OPTION_COVERAGE_AUDIT.md", encoding="utf-8").read().split("\n")
    row = next(
        line for line in lines if line.startswith("| `nosigmau` / `nouitest`")
    )
    assert "❌" in row
