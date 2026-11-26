"""``didregress`` and ``xtdidregress`` are DIFFERENT commands and both are exact.

Round 147 recorded the DID clustered standard error as 7% below Stata's and spent four rounds on the gap. The gap did
not exist: I was comparing ``DIDRegress`` against ``xtdidregress``.

MEASURED on StataNow 19.5 (30 units x 8 periods, one treatment indicator):

    didregress (y) (d), group(id) time(t)        se .10087941
    xtdidregress (y) (d), group(id) time(t)      se .09433486

and this package:

    DIDRegress      se .10087941      <- matches `didregress`
    PanelDIDRegress se .09433486      <- matches `xtdidregress`

BOTH ARE EXACT. The two commands differ because ``didregress`` treats the unit effects as ordinary regressors (K "full")
while ``xtdidregress`` takes them as nested in ``group()`` (K "nonnested"), which changes ``N-K`` and therefore every
standard error. That distinction is already encoded in this package as two classes with different ``K_FIXEF``.

THE LESSON IS error.md 473's, one layer up from where it was written: I had been comparing an implementation against a
reference INVOCATION that was not the same command. Round 133 made the same class of mistake with an invented cluster
grouping and round 134-135 with a missing constant column; this is the third instance, and the first where the mismatch
was between two of Stata's own commands rather than between my fixture and a command.

WHAT THESE TESTS PIN: each class against ITS OWN reference. Comparing either against the other command's number would
fail while the code was correct, which is how four rounds were spent.

THE ``reghdfe`` LAYER IS ALSO EXACT and was measured on the way: ``reghdfe y d, absorb(id t) vce(cluster id)`` gives
.09433486 in Stata and .09433486 here, so the underlying sandwich was never in question. If one layer had been wrong,
the picture would have been different.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    #: `didregress (y) (d), group(id) time(t)` -- unit effects as ordinary regressors
    "didregress": 0.10087941,
    #: `xtdidregress (y) (d), group(id) time(t)` -- unit effects nested in group()
    "xtdidregress": 0.09433486,
}


def _frame(seed: int = 4401, units: int = 30, periods: int = 8) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units) * 0.4
    for unit in range(1, units + 1):
        for period in range(1, periods + 1):
            treated = 1.0 if (unit <= units // 2 and period >= 5) else 0.0
            y = 1.0 + 0.5 * treated + effects[unit - 1] + rng.normal() * 0.4
            rows.append((unit, period, treated, y))
    return pd.DataFrame(rows, columns=["id", "t", "d", "y"])


def test_didregress_matches_the_didregress_command() -> None:
    fitted = ws.DIDRegress("y", "d", _frame(), group="id", time="t").fit()
    assert float(fitted.bse["d"]) == pytest.approx(STATA["didregress"], abs=1e-8)


def test_panel_didregress_matches_the_xtdidregress_command() -> None:
    fitted = ws.PanelDIDRegress("y", "d", _frame(), group="id", time="t").fit()
    assert float(fitted.bse["d"]) == pytest.approx(STATA["xtdidregress"], abs=1e-8)


def test_the_two_classes_genuinely_differ() -> None:
    """MEASURED: .10087941 against .09433486 -- a 7% gap that round 147 chased as a defect. It is the difference between
    the two commands, and pinning it stops a future reader from "fixing" one to match the other."""

    plain = float(ws.DIDRegress("y", "d", _frame(), group="id", time="t").fit().bse["d"])
    panel = float(
        ws.PanelDIDRegress("y", "d", _frame(), group="id", time="t")
        .fit()
        .bse["d"]
    )
    assert abs(plain - panel) > 1e-3


def test_the_point_estimates_agree() -> None:
    """The two commands estimate the same ATET; only the degrees-of-freedom convention differs, so a difference in the
    coefficient would mean something else had gone wrong."""

    plain = ws.DIDRegress("y", "d", _frame(), group="id", time="t").fit()
    panel = ws.PanelDIDRegress("y", "d", _frame(), group="id", time="t").fit()
    assert float(plain.params["d"]) == pytest.approx(float(panel.params["d"]), abs=1e-8)


def test_the_reghdfe_layer_underneath_is_also_exact() -> None:
    """MEASURED on the way: `reghdfe y d, absorb(id t) vce(cluster id)` gives .09433486 in Stata and here, so the
    sandwich itself was never the problem. Asserted so a future change in either DID class cannot hide behind an
    untested layer."""

    frame = _frame()
    model = ws.RegressHighDimFixedEffects.from_formula("y ~ d | id + t", frame)
    fitted = model.fit(cov_type="cluster", cov_kwds={"groups": frame["id"]})
    assert float(fitted.bse["d"]) == pytest.approx(STATA["xtdidregress"], abs=1e-8)
