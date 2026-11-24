"""didregress VCEs: cluster and robust are exact; "hc2" is not an HC2 sandwich at all.

MEASURED on StataNow 19.5, 24 groups x 6 periods (144 obs):

    cluster (default)  b .3605926  se .2173336      ours .36059262 / .21733358   EXACT
    vce(robust)        b .3605926  se .3112361      ours .36059262 / .31123608   EXACT
    vce(hc2)           b .3605926  se .1984101      refused

WHY "hc2" IS REFUSED, and this round found the line that settles it. `didregress.ado:2237-2240`:

    if ("`vce'"=="hc2") {
        local vce ""             <- the requested VCE is CLEARED
        local ttype "imbkol"     <- and the inference type becomes imbkol
    }

So `vce(hc2)` does not build an HC2 variance matrix; it selects Imbens-Kolesar inference and leaves the
estimation VCE at its default. `:474-479` then sets `e(vce) = "hc2"` and `e(vcetype) = "Robust HC2"`,
which is what makes it look like a variance option, and `:916-919` calls `_hc2_new` for per-parameter
adjusted degrees of freedom.

THE MEASUREMENT CORROBORATES IT, which is the check that matters: Stata's "hc2" (.1984101) is BELOW its
clustered value (.2173336). No leverage weighting can pull a sandwich below the clustered one on this
design; plain-HC2 reconstructions give .350 (saturated design) and .290 (within design), both far above.
An earlier round recorded a plain-HC2 value as being ABOVE Stata's and inferred a shrinking correction --
true, but the reason is now identified rather than guessed.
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


def test_the_clustered_standard_error_matches_stata() -> None:
    assert float(np.asarray(_fit().bse, dtype=float)[0]) == pytest.approx(
        STATA["cluster"], abs=5e-7
    )


def test_the_robust_standard_error_matches_stata() -> None:
    assert float(np.asarray(_fit("HC1").bse, dtype=float)[0]) == pytest.approx(
        STATA["robust"], abs=5e-7
    )


def test_hc2_is_refused() -> None:
    with pytest.raises(Exception, match="Imbens-Kolesar"):
        _fit("HC2")


def test_the_refusal_explains_what_the_option_actually_is() -> None:
    """The message must name the mechanism. It was first written as "IK bias correction of the
    variance", which READING vce_hc2_bias.mata disproved: the Imbens-Kolar block (:552-569) produces
    per-parameter degrees of freedom (r(dfhc2)) and never touches V. The refusal now says that, so a
    reader is not sent looking for a variance formula that does not exist.
    """

    with pytest.raises(Exception) as captured:
        _fit("HC2")
    message = str(captured.value)
    assert "r(dfhc2)" in message
    assert "DEGREES OF FREEDOM" in message


def test_the_point_estimate_is_the_same_under_both_working_vces() -> None:
    """Only the variance moves; both VCEs sit on the same ATET."""

    clustered = np.asarray(_fit().params, dtype=float)
    robust = np.asarray(_fit("HC1").params, dtype=float)
    np.testing.assert_allclose(clustered, robust, rtol=1e-12)


def test_the_recorded_hc2_value_sits_below_the_clustered_one() -> None:
    """THE EVIDENCE that "hc2" is not a leverage-weighted sandwich: on this design no such weighting can
    pull the variance below the clustered value, yet Stata's hc2 is lower. Asserted as arithmetic so the
    reasoning is checkable rather than narrated."""

    assert STATA["hc2"] < STATA["cluster"]
    # and the gap is large enough not to be numerical noise
    assert STATA["hc2"] / STATA["cluster"] < 0.95


def test_robust_is_above_clustered_as_a_sandwich_should_be() -> None:
    """The comparator: HC1 IS a leverage-free heteroskedasticity-robust variance and it IS above the
    clustered one here, which is the normal relationship."""

    assert STATA["robust"] > STATA["cluster"]
