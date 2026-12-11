"""All ten bwselect values Stata's rdrobust accepts, each verified against a live run.

`rdrobust vote margin, bwselect(X)` answers rc=0 for all ten. Four of them select a bandwidth per side
(msetwo, certwo, msecomb2, cercomb2), so h_l != h_r; the rest pool and report the same value twice.
"""

from __future__ import annotations

import pathlib

import pandas as pd
import pytest

import westata as ws

FIXTURE = pathlib.Path(
    r"D:\DeskBox\文件夹\计量经济学\python实现\data\rdrobust_senate.dta"
)

needs_fixture = pytest.mark.skipif(not FIXTURE.exists(), reason="senate data not available")

# `rdrobust vote margin, c(0) bwselect(X)` -> e(tau_cl), e(se_tau_cl), e(tau_bc), e(se_tau_rb)
STATA = {
    "mserd": (7.41413082294910, 1.45871602167763, 7.50650248353080, 1.74125841386850),
    "msetwo": (7.4536069, 1.4971524, 7.533526, 1.7594833),
    "msesum": (7.37989538217595, 1.43684276895481, 7.42044323452440, 1.68548738779473),
    "msecomb1": (7.41413082294910, 1.45871602167763, 7.50650248353080, 1.74125841386850),
    "msecomb2": (7.41623323119737, 1.45496061982349, 7.50913158279249, 1.73379959095237),
    "cerrd": (7.63156195945787, 1.68006108437676, 7.68169431294190, 1.84058198465779),
    "certwo": (8.01753724808226, 1.71883877100597, 8.06653242537590, 1.86830758120291),
    "cersum": (7.57780135259782, 1.65840176531198, 7.59889847442938, 1.79320293460162),
    "cercomb1": (7.63156195945787, 1.68006108437676, 7.68169431294190, 1.84058198465779),
    "cercomb2": (7.67383017174367, 1.67575319880555, 7.72441207370815, 1.83308214929137),
}

# the four selectors whose two sides genuinely differ
PER_SIDE = {"msetwo", "certwo", "msecomb2", "cercomb2"}


@needs_fixture
@pytest.mark.parametrize("selector", sorted(STATA))
def test_every_selector_matches_stata(selector: str) -> None:
    """Point estimates and both standard errors, to 1e-6 relative.

    The tolerance is 1e-6 rather than 1e-11 because the `msetwo` reference was captured at Stata's
    printed precision; the others match far closer than that.
    """

    frame = pd.read_stata(FIXTURE)
    tau, se, tau_bc, se_rb = STATA[selector]
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, bwselect=selector
    ).fit()
    assert result.tau == pytest.approx(tau, rel=1e-6), selector
    assert result.se == pytest.approx(se, rel=1e-6), selector
    assert result.tau_bc == pytest.approx(tau_bc, rel=1e-6), selector
    assert result.se_tau_rb == pytest.approx(se_rb, rel=1e-6), selector


@needs_fixture
@pytest.mark.parametrize("selector", sorted(STATA))
def test_the_side_structure_is_right(selector: str) -> None:
    """Four selectors pick per side; the six pooled ones report one value twice."""

    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, bwselect=selector
    ).fit()
    if selector in PER_SIDE:
        assert result.bandwidth_left != pytest.approx(result.bandwidth_right, rel=1e-4), selector
    else:
        assert result.bandwidth_left == pytest.approx(
            result.bandwidth_right, rel=1e-12
        ), selector
