"""``rdrobust ..., vce()``: hc0-hc3 are all exact, and the package's default is hc0 while Stata's is nn.

THE DISCOVERY THAT MATTERS HERE. Earlier rounds recorded a ~6% standard-error gap against Stata and treated it as an
unreproduced variance estimator. It was a DEFAULT MISMATCH: ``rdrobust.sthlp:172`` says "Default is ``vce(nn 3)``",
and this package implemented ``hc0``. MEASURED on StataNow 19.5 (600 rows, ``h(0.6 0.6)``, tau fixed at
-0.0571924028)::

    default vce(nn 3)   0.1030431881
    vce(hc0)            0.0969882910     <- the package's number, to every digit
    vce(hc1)            0.0976844870
    vce(hc2)            0.0984703508
    vce(hc3)            0.0999841266

So the hc0 formula was right all along; the two estimators simply differ.

WHY THE DEFAULT STAYS hc0 RATHER THAN BECOMING nn: ``nn`` (nearest-neighbour) is a different construction and is
not implemented. Making it the default would reject every existing fit -- measured, 24 tests broke -- to gain
nothing, since hc0 is exact. Instead ``vce='nn'`` is refused BY NAME with a message that says it is Stata's
default, so a caller who wants to match Stata's default standard error learns why they cannot and what the
package does report.

``hc1`` is a plain leverage factor here (n/(n-k) with n the window count), NOT Stata's ``hc1`` weight, and it
reproduces Stata's printed number exactly, which is the check that matters.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, tau fixed at -0.0571924028 across every vce.
STATA_SE = {
    "hc0": 0.0969882910,
    "hc1": 0.0976844870,
    "hc2": 0.0984703508,
    "hc3": 0.0999841266,
}
STATA_SE_DEFAULT_NN = 0.1030431881
STATA_TAU = -0.0571924028


def _frame(seed: int = 7001, n: int = 600) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.uniform(-1.5, 1.5, n)
    y = 0.5 + 1.2 * np.maximum(x, 0) + 0.3 * x + rng.normal(size=n) * 0.4
    return pd.DataFrame({"y": y, "x": x})


def _fit(**kwargs):
    return ws.RDRobust.from_variables("y", "x", _frame(), bandwidth=0.6, **kwargs).fit()


@pytest.mark.parametrize("vce", ["hc0", "hc1", "hc2", "hc3"])
def test_each_vce_matches_stata(vce: str) -> None:
    assert float(_fit(vce=vce).se) == pytest.approx(STATA_SE[vce], rel=1e-9)


def test_the_default_is_hc0_and_reproduces_stata_hc0() -> None:
    """The package's default is hc0, and hc0 is exactly Stata's ``vce(hc0)`` -- the old "6% gap" was a default
    mismatch, not a wrong formula."""

    assert float(_fit().se) == pytest.approx(STATA_SE["hc0"], rel=1e-9)


def test_nn_is_stata_default_and_is_refused_by_name() -> None:
    """Refusing a REQUEST for nn while keeping a working default. The message has to name Stata's default,
    otherwise a caller comparing against a bare ``rdrobust`` run cannot tell why the numbers differ."""

    with pytest.raises(UnsupportedError, match="nn") as caught:
        _fit(vce="nn")
    assert "Stata" in str(caught.value)
    assert "default" in str(caught.value)


def test_the_refusal_states_that_the_package_defaults_to_hc0() -> None:
    with pytest.raises(UnsupportedError) as caught:
        _fit(vce="nn")
    assert "hc0" in str(caught.value)


def test_the_four_hc_variants_are_distinct() -> None:
    """A guard: if one variant fell through to another, two of these would coincide."""

    values = {name: float(_fit(vce=name).se) for name in STATA_SE}
    assert len(set(round(v, 12) for v in values.values())) == 4


def test_the_leverage_corrections_increase_the_standard_error() -> None:
    """hc0 < hc1 < hc2 < hc3 here, which is the ordering the leverage factors imply -- a monotonicity check that
    would catch a mis-wired factor even if the individual numbers happened to look plausible."""

    ordered = [STATA_SE[n] for n in ("hc0", "hc1", "hc2", "hc3")]
    assert ordered == sorted(ordered)
    observed = [float(_fit(vce=n).se) for n in ("hc0", "hc1", "hc2", "hc3")]
    assert observed == sorted(observed)


@pytest.mark.parametrize("vce", ["hc0", "hc1", "hc2", "hc3"])
def test_the_point_estimate_is_unaffected_by_vce(vce: str) -> None:
    assert float(_fit(vce=vce).tau) == pytest.approx(STATA_TAU, rel=1e-9)


def test_an_unknown_vce_is_refused() -> None:
    with pytest.raises(UnsupportedError, match="vce"):
        _fit(vce="bootstrap")


def test_the_default_standard_error_does_not_match_stata_default() -> None:
    """PINNING THE REMAINING GAP HONESTLY. Stata's default is nn(3) at 0.1030431881; ours is hc0 at
    0.0969882910. The difference is the estimator, not an error in it."""

    observed = float(_fit().se)
    assert observed == pytest.approx(STATA_SE["hc0"], rel=1e-9)
    assert abs(observed - STATA_SE_DEFAULT_NN) > 0.005
