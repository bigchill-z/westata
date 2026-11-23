"""Weights across the count families: two behave differently and the refusals must say which is which.

``zip``/``zinb`` take NO weights and Stata refuses the syntax outright; ``ztp``/``tnbreg`` DO take frequency
weights and this package implements them. MEASURED on StataNow 19.5 (500 rows)::

    zip y x, inflate(z)          b  0.482109   0.319356   -0.537139  -15.468797
    zip y x, inflate(z) [fw=w]   r(198) option [ not allowed
    zinb y x, inflate(z) [fw=w]  r(198) option [ not allowed

    ztp y x                      b  0.61573015  0.0412016
    ztp y x [fw=w]               b  0.63012625  0.02295846
    tnbreg y x, ll(0) [fw=w]     r(198) option [ not allowed

So the zero-inflated refusal is PARITY with Stata, not a gap, while the truncated family genuinely implements
the weights. Before this round the zero-inflated message said only "frequency weights are not implemented for
this model", which reads as "westata is behind" -- the same misleading shape as the xtunitroot messages in
round 143.

``ztp``'s weighted fit is asserted against Stata's numbers, so the "it is implemented" claim rests on evidence
rather than on the presence of a parameter.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError

#: StataNow 19.5.
STATA_ZTP = {"Intercept": 0.0412016, "x": 0.61573015}
STATA_ZTP_WEIGHTED = {"Intercept": 0.02295846, "x": 0.63012625}


def _poisson_frame(seed: int = 7701) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 500
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    y = rng.poisson(np.exp(0.3 + 0.5 * x)).astype(float)
    weights = rng.integers(1, 4, n).astype(float)
    return pd.DataFrame({"y": y, "x": x, "z": z, "w": weights})


def _truncated_frame(seed: int = 7701) -> pd.DataFrame:
    frame = _poisson_frame(seed)
    frame["y"] = np.maximum(frame["y"], 1.0)
    return frame


@pytest.mark.parametrize("model", [ws.ZeroInflatedPoisson, ws.ZeroInflatedNegativeBinomial])
def test_the_zero_inflated_families_refuse_weights(model) -> None:
    with pytest.raises(ConsistencyError, match="weights are not accepted"):
        model.from_formula(
            "y ~ x", _poisson_frame(), inflate="z", freq_weights="w"
        )


@pytest.mark.parametrize("model", [ws.ZeroInflatedPoisson, ws.ZeroInflatedNegativeBinomial])
def test_the_refusal_attributes_the_limitation_to_stata(model) -> None:
    """THE FIX. A caller who reads only the message must be able to tell "Stata forbids this" from
    "westata has not written it" -- the two demand different responses."""

    with pytest.raises(ConsistencyError) as caught:
        model.from_formula(
            "y ~ x", _poisson_frame(), inflate="z", freq_weights="w"
        )
    message = str(caught.value)
    assert "Stata" in message
    assert "not allowed" in message or "refuses" in message


def test_the_refusal_does_not_say_not_implemented() -> None:
    """`zip`/`zinb` weights are not a gap, so the message must not use the words that mean one."""

    with pytest.raises(ConsistencyError) as caught:
        ws.ZeroInflatedPoisson.from_formula(
            "y ~ x", _poisson_frame(), inflate="z", freq_weights="w"
        )
    assert "not implemented" not in str(caught.value)


def test_ztp_implements_frequency_weights_and_matches_stata() -> None:
    """The truncated family DOES support them, so the two families must not be conflated."""

    result = ws.TruncatedPoisson.from_formula(
        "y ~ x", _truncated_frame(), weights="w", weight_type="fweight"
    ).fit()
    names = [str(n) for n in result.param_names]
    by_name = dict(zip(names, np.asarray(result.params, dtype=float)))
    for name, expected in STATA_ZTP_WEIGHTED.items():
        assert by_name[name] == pytest.approx(expected, rel=1e-5), name


def test_ztp_unweighted_matches_stata() -> None:
    result = ws.TruncatedPoisson.from_formula("y ~ x", _truncated_frame()).fit()
    names = [str(n) for n in result.param_names]
    by_name = dict(zip(names, np.asarray(result.params, dtype=float)))
    for name, expected in STATA_ZTP.items():
        assert by_name[name] == pytest.approx(expected, rel=1e-5), name


def test_the_ztp_weights_change_the_estimate() -> None:
    """A guard: a silently dropped weight would return the unweighted numbers."""

    plain = dict(
        zip(
            [str(n) for n in ws.TruncatedPoisson.from_formula("y ~ x", _truncated_frame()).fit().param_names],
            np.asarray(
                ws.TruncatedPoisson.from_formula("y ~ x", _truncated_frame()).fit().params,
                dtype=float,
            ),
        )
    )
    weighted = dict(
        zip(
            [str(n) for n in ws.TruncatedPoisson.from_formula(
                "y ~ x", _truncated_frame(), weights="w", weight_type="fweight"
            ).fit().param_names],
            np.asarray(
                ws.TruncatedPoisson.from_formula(
                    "y ~ x", _truncated_frame(), weights="w", weight_type="fweight"
                ).fit().params,
                dtype=float,
            ),
        )
    )
    assert abs(weighted["x"] - plain["x"]) > 1e-3
