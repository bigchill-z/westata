"""``didregress`` weights: a COLUMN NAME has to work, because that is how Stata spells ``[fw=w]``.

``from_variables`` accepted ``weights=`` but the resolver only handled a Series or an array, so a
column name -- the natural spelling, and the one Stata uses -- fell through to
``np.asarray("w", dtype=float)`` and died with::

    ValueError: could not convert string to float: 'w'

a message that names neither the argument nor the expected type.

MEASURED on StataNow 19.5 (60 units x 6 periods, weights 1..4, treatment switching on at period 4
for a third of the units)::

    weight        e(N)   e(wexp)     first e(b) coefficient
    (none)        360                --
    [fw=w]        900    "= w"       0.56443695
    [aw=w]        360    "= w"       0.56443695
    [pw=w]        360    "= w"       0.56443695

``iweight`` is REFUSED by Stata itself (r101 "iweights not allowed"), and this package already
refuses it for the same reason.

``vce(cluster)`` (the default) and ``vce(robust)`` (HC1) already reproduced Stata bit-for-bit
(0.2087094154 and 0.2017768384 on the reference fixture), so this file only covers the weight hole
plus the two VCE refusals that are genuine Stata behaviour.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import ConsistencyError


def _panel(seed: int = 907) -> pd.DataFrame:
    """The EXACT fixture the Stata targets came from -- three treatment timings, no extra draws.

    The draw order matters: adding a `w` column built from a formula is fine, but consuming extra
    random numbers would move every target. Getting this wrong is what made an earlier version of
    this file report 0.2140 against Stata's 0.2017768384.
    """

    rng = np.random.default_rng(seed)
    units, periods = 60, 6
    entity = np.repeat(np.arange(units), periods)
    period = np.tile(np.arange(1, periods + 1), units)
    n = entity.size
    # Three timings like Stata's own example: never treated, from period 4, from period 2.
    first_treated = np.where(
        entity % 3 == 0, 4, np.where(entity % 3 == 1, 2, 99)
    ).astype(float)
    treatment = (period >= first_treated).astype(float)
    y = (
        1.0
        + 0.5 * treatment
        + np.repeat(rng.normal(scale=0.4, size=units), periods)
        + rng.normal(size=n)
    )
    return pd.DataFrame(
        {
            "y": y,
            "entity": entity,
            "period": period,
            "treatment": treatment,
            "w": (np.arange(n) % 4 + 1).astype(float),
        }
    )


def _fit(weights=None, weight_type=None, cov_type=None):
    frame = _panel()
    model = ws.DIDRegress.from_variables(
        "y",
        "treatment",
        frame,
        group="entity",
        time="period",
        weights=weights,
        weight_type=weight_type,
    )
    return model.fit() if cov_type is None else model.fit(cov_type=cov_type)


# ------------------------------------------------------------------ weights
@pytest.mark.parametrize(
    "weight_type,expected_n", [("fweight", 900), ("aweight", 360), ("pweight", 360)]
)
def test_a_column_name_weight_works_and_e_N_matches_stata(weight_type, expected_n) -> None:
    """MEASURED: only an fweight counts weights for `e(N)`; the other two keep the row count."""

    result = _fit(weights="w", weight_type=weight_type)
    assert int(result.e["N"]) == expected_n
    assert result.e["wtype"] == weight_type


def test_the_weight_expression_is_recorded() -> None:
    """Stata echoes the expression back as ``e(wexp) = "= w"``."""

    result = _fit(weights="w", weight_type="fweight")
    assert result.e["wexp"] == "= w"


def test_the_point_estimate_is_shared_across_the_three_weight_types() -> None:
    """All three reach the same weighted least squares, so the ATET must agree."""

    estimates = {}
    for weight_type in ("fweight", "aweight", "pweight"):
        result = _fit(weights="w", weight_type=weight_type)
        estimates[weight_type] = float(np.asarray(result.params, dtype=float)[0])
    for weight_type, value in estimates.items():
        assert value == pytest.approx(estimates["fweight"], rel=1e-9), weight_type


def test_weighting_moves_the_estimate_off_the_unweighted_one() -> None:
    """A guard: if the column were silently ignored the two would coincide."""

    plain = float(np.asarray(_fit().params, dtype=float)[0])
    weighted = float(np.asarray(_fit(weights="w", weight_type="fweight").params, dtype=float)[0])
    assert abs(weighted - plain) > 1e-4


def test_an_array_weight_still_works() -> None:
    """The original array form must not regress."""

    frame = _panel()
    result = ws.DIDRegress.from_variables(
        "y", "treatment", frame, group="entity", time="period",
        weights=frame["w"].to_numpy(dtype=float), weight_type="fweight",
    ).fit()
    assert int(result.e["N"]) == 900


def test_an_unknown_weight_column_is_rejected_by_name() -> None:
    with pytest.raises(ConsistencyError, match="not in the data"):
        _fit(weights="nope", weight_type="fweight")


def test_weights_without_a_type_are_rejected() -> None:
    """Stata never infers the weight type from the prefix alone.

    The package raises a ``ValueError`` here (not ``ConsistencyError``); what matters for this test
    is that the omission is REFUSED rather than defaulted, so both bases are accepted.
    """

    with pytest.raises((ConsistencyError, ValueError), match="weight_type"):
        _fit(weights="w")


def test_iweight_is_refused_with_statas_reason() -> None:
    """``didregress ... [iw=w]`` raises r(101) 'iweights not allowed'."""

    with pytest.raises(ConsistencyError, match="iweight"):
        _fit(weights="w", weight_type="iweight")


def test_a_fractional_fweight_is_refused() -> None:
    frame = _panel()
    frame["frac"] = frame["w"] + 0.5
    with pytest.raises(ConsistencyError, match="noninteger"):
        ws.DIDRegress.from_variables(
            "y", "treatment", frame, group="entity", time="period",
            weights="frac", weight_type="fweight",
        ).fit()


# ------------------------------------------------------------------ VCEs
def test_cluster_is_the_default_and_matches_stata() -> None:
    """StataNow 19.5: ``didregress (y) (tvar), group(ent per)`` -> se0 0.2087094154."""

    result = _fit()
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    assert float(errors[0]) == pytest.approx(0.2087094154, rel=1e-8)
    assert result.e["vce"] == "cluster"


def test_hc1_matches_stata() -> None:
    """``vce(robust)`` on this command is HC1: se0 0.2017768384."""

    result = _fit(cov_type="HC1")
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    assert float(errors[0]) == pytest.approx(0.2017768384, rel=1e-8)


def test_hc2_is_refused_with_the_backend_reason() -> None:
    """Stata DOES offer vce(hc2) -- .1904031935 against HC1's .2017768384 -- and it is a backend gap.

    The numerics are delegated to pyfixest, which has no HC2. The message now says so instead of
    claiming leverage is "not available", because it is obtainable from the retained design.
    """

    with pytest.raises(ValueError, match="pyfixest|leverage"):
        _fit(cov_type="hc2")


def test_hc3_is_refused_because_stata_refuses_it() -> None:
    """``vce(hc3)`` raises r(198) 'vcetype hc3 not allowed' on StataNow 19.5."""

    with pytest.raises(ValueError, match="hc3|HC3"):
        _fit(cov_type="hc3")
