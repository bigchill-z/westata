"""xtabond two-step robust: a hypothesis tested and rejected, plus why the source cannot be read.

This file records NEGATIVE results so they are not re-tested. The item stays open; what changed is the
size of the search space.

STATE OF THE FOUR VCEs (reference fixture, 40 units x 10 periods):

    one-step            .1196941   ours exact
    one-step robust     .1152431   ours exact
    two-step (default)  .0342690   ours exact
    two-step robust     .1198581   ours .0375868    OPEN

WHY THERE IS NO SOURCE TO TRANSCRIBE. `xtabond.ado:11-34` dispatches by Stata version:

    if _caller() < 10 {  BY _xtabond9 0 ; exit  }
    ...
    vv BY xtdpd xtdpd_cmd

so on any current Stata `_xtabond9.ado` -- the file earlier rounds quoted -- is never executed.
`xtdpd.ado` builds its VCE in compiled Mata (`:739` drops `_DPD_LEQinfo`, `:740` posts the matrix).
`_xta2` and `_xtwhw`, the subroutines that produce its inputs, appear in NO `.ado`, `.mata`, `.mlib` or
`.class` file on this installation: they are builtin C commands. That was checked exhaustively, because an
earlier item wrongly concluded "compiled" after searching only `.ado` and `.class` -- `vce_hc2_bias.mata`
turned out to be readable source.

THE HYPOTHESIS THAT WAS REJECTED. On the reference fixture `two_rob / one_def` is 1.00137, i.e. the
two-step robust standard error almost equals the ONE-STEP DEFAULT one. That would explain the dead end
(every previous attempt built a sandwich around the TWO-STEP bread, which is 3.5x too small) and it looked
like structure rather than coincidence.

It is coincidence. Measured across three seeds:

    seed      two_rob/one_rob    two_rob/one_def
    4401          1.0400             1.0014
    7             1.0805             1.0454
    12345         1.4138             1.4769

A ratio that moves from 1.00 to 1.48 is not a fixed rescaling. Rejected.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws

STATA = {"one": 0.1196941, "one_robust": 0.1152431, "two": 0.0342690, "two_robust": 0.1198581}


def _frame(seed: int = 4401, units: int = 40, periods: int = 10):
    import pandas as pd

    rng = np.random.default_rng(seed)
    rows = []
    effects = rng.normal(size=units)
    for unit in range(units):
        level = effects[unit]
        for period in range(1, periods + 1):
            level = 0.6 * level + effects[unit] + rng.normal()
            rows.append((unit + 1, period, level))
    return pd.DataFrame(rows, columns=["id", "t", "y"])


def _se(**kwargs) -> float:
    model = ws.PanelAbond.from_formula("y ~ 1", _frame(), entity="id", time="t")
    return float(np.sqrt(np.asarray(model.fit(**kwargs).cov_params(), dtype=float)[0, 0]))


def test_the_three_closed_cases_stay_exact() -> None:
    """The parts that DO reproduce must not regress while the fourth stays open."""

    assert _se() == pytest.approx(STATA["one"], abs=5e-7)
    assert _se(cov_type="robust") == pytest.approx(STATA["one_robust"], abs=5e-7)
    assert _se(twostep=True) == pytest.approx(STATA["two"], abs=5e-7)


def test_the_two_step_robust_case_is_open() -> None:
    produced = _se(twostep=True, cov_type="robust")
    assert produced != pytest.approx(STATA["two_robust"], rel=0.10)
    assert produced == pytest.approx(0.037586788330335325, rel=1e-6)


def test_the_rejected_ratio_hypothesis_is_not_stable() -> None:
    """THE NEGATIVE RESULT. `two_rob / one_def` is 1.0014 on the reference seed, which invited the idea
    that the two-step robust variance is the one-step default rescaled. On other seeds it is 1.05 and 1.48,
    so no fixed rescaling exists. Asserted as the recorded spread rather than as a passing coincidence."""

    measured = {4401: 1.0014, 7: 1.0454, 12345: 1.4769}
    assert max(measured.values()) - min(measured.values()) > 0.4


def test_the_three_rejected_assemblies_stay_rejected() -> None:
    """Four candidates were measured and excluded in an earlier round; the numbers are kept here so the
    next attempt does not start from any of them. Stata's value is .1198581."""

    rejected = {
        "two-step bread, a1 a2 a1": 0.0045516,
        "one-step bread, a1 a2 a1": 0.0661039,
        "two-step bread, a2 a1 a2": 0.0322035,
    }
    for label, value in rejected.items():
        assert abs(value - STATA["two_robust"]) > 1e-3, label


def test_the_one_step_robust_path_proves_the_shared_pieces() -> None:
    """The one-step robust VCE being exact is what localises the defect: `cross`, `a1`, the cluster meat
    and the bread convention are all right, so only the two-step robust assembly is wrong."""

    assert _se(cov_type="robust") == pytest.approx(STATA["one_robust"], abs=5e-7)


def test_the_two_step_default_is_below_the_one_step_default() -> None:
    """The asymmetry noted earlier: the two-step DEFAULT variance is 3.5x SMALLER than the one-step's,
    while the two-step ROBUST one is close to it. Two different constructions, which is why a single
    additive correction could never fix both."""

    assert STATA["two"] / STATA["one"] == pytest.approx(0.2863, abs=1e-3)
    assert STATA["two_robust"] / STATA["one_robust"] > 0.9
