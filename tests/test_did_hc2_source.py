"""``vce_hc2_bias`` read from source: the IK piece is a DEGREE OF FREEDOM, not a variance correction.

The earlier story for `didregress, vce(hc2)` was that Imbens-Kolar (2016) bias-corrects the VARIANCE,
which is why Stata's .1984101 sits below its clustered .2173336. It was based on the assumption that
`vce_hc2_bias` is compiled. It is not: `vce_hc2_bias.mata` is 655 readable lines. Only
`_abs_hat_correct` has no source.

WHAT THE SOURCE SAYS (`vce_hc2_bias.mata`):

    :292-297   fc   = (g/(g-1)) * ((n0-1)/(n0-r-kavar))     finite-sample factor
    :386-421   Hatj = hat values, via _abs_hat_correct when an absorbed variable is present
    :420       Dj   = _hc2_sqrtinvsym(Hatj, eps, 1, warn)    = 1/sqrt(1 - h_j)
    :427-431   Aj   = (rwj*uj*Dj) :* Qj ;  V = Aj'Aj         the meat
    :499-501   V    = Ri*V*Ri' ;  V = fc:*V                  bread, then the factor
    :578       st_matrix("r(V)", V)

    :552-569   G    = diag(s2e:*A) - s2e:*(B*B')
               symeigensystem(G, U, v)
               dfa[i] = quadsum(v)^2 / quadsum(v:^2)         <- a SCALAR per parameter

`dfa` is returned as `r(dfhc2)` and consumed by `_hc2_new` to give the coefficient table a t distribution
with those degrees of freedom. It does not scale `V`.

SO: vce(hc2) IS an HC2 sandwich. What is still unreproduced is the MATRIX, and the measurement points at
why -- .1984101 has only 40.6% of HC1's variance, and no leverage weighting reaches that. Consistent with
`didregress.ado:2237-2240`, which CLEARS `vce` before estimating, so the matrix being adjusted is the
default one rather than the robust one.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"cluster": 0.2173336, "robust": 0.3112361, "hc2": 0.1984101}


def _frame(seed: int = 4401, groups: int = 24, periods: int = 6) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    for gi in range(groups):
        effect = rng.normal() * 0.5
        for ti in range(periods):
            treatment = 1 if (gi % 2 == 0 and ti >= 3) else 0
            rows.append((gi + 1, ti + 1, treatment, effect, rng.normal()))
    d = pd.DataFrame(rows, columns=["g", "t", "tr", "ge", "u"])
    d["y"] = 1.0 + 0.5 * d["tr"] + d["ge"] + d["u"]
    return d


def _fit(cov_type=None):
    model = ws.DIDRegress.from_formula("y", "tr", _frame(), group="g", time="t")
    return model.fit() if cov_type is None else model.fit(cov_type=cov_type)


def test_the_refusal_says_the_ik_piece_is_a_degree_of_freedom() -> None:
    """The correction that the refusal describes must be the one the source contains."""

    with pytest.raises(Exception) as captured:
        _fit("HC2")
    message = str(captured.value)
    assert "r(dfhc2)" in message
    assert "DEGREES OF FREEDOM" in message


def test_the_refusal_cites_the_readable_source() -> None:
    """`vce_hc2_bias.mata` is source, not a compiled blob -- the message must not claim otherwise."""

    with pytest.raises(Exception) as captured:
        _fit("HC2")
    assert "vce_hc2_bias.mata" in str(captured.value)


def test_the_recorded_hc2_variance_ratio() -> None:
    """THE MEASUREMENT THAT MOTIVATES THE REMAINING WORK. .1984101 has 40.6% of HC1's variance, which no
    leverage weighting reaches (the within design gives .283 to .296 and a constant h collapses HC2 onto
    HC1 at .31123608). Asserted as arithmetic so a future attempt can check the premise."""

    ratio = (STATA["hc2"] / STATA["robust"]) ** 2
    assert ratio == pytest.approx(0.40639431, abs=1e-6)


def test_hc2_is_below_both_clustered_and_robust() -> None:
    """The ordering that rules out a plain sandwich on this design."""

    assert STATA["hc2"] < STATA["cluster"] < STATA["robust"]


def test_a_constant_leverage_makes_hc2_equal_hc1() -> None:
    """The arithmetic behind "the saturated leverage gives HC1 exactly": when every h equals K/n, the
    1/sqrt(1-h) weights are a constant and cancel into the factor. Recorded because it is the reason a
    saturated-design reconstruction cannot be the answer."""

    n, k = 144, 30
    h = k / n
    weight = 1.0 / np.sqrt(1.0 - h)
    # V_hc2 = V_hc1 * weight^2 * factor; with factor 1 the weight is the whole difference
    assert weight**2 == pytest.approx(1.0 / (1.0 - h))
    assert h == pytest.approx(0.208333, abs=1e-6)


def test_the_two_working_vces_are_still_exact() -> None:
    """The parts that DO reproduce must not regress while this stays open."""

    assert float(np.asarray(_fit().bse, dtype=float)[0]) == pytest.approx(
        STATA["cluster"], abs=5e-7
    )
    assert float(np.asarray(_fit("HC1").bse, dtype=float)[0]) == pytest.approx(
        STATA["robust"], abs=5e-7
    )
