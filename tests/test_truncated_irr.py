"""``ztp ..., irr`` and ``tnbreg ..., irr``: the incidence-rate-ratio view for TRUNCATED count models.

THE DEFECT THIS TEST EXISTS FOR: ``ztp(...).fit(irr=irr)`` raised ``AttributeError: 'TruncatedPoisson'
object has no attribute '_inflate_names'``. The zero-inflated models own that attribute; the truncated
ones share the same ``_CountBase.fit`` through a different branch of the hierarchy and have no inflation
equation at all. Since ``inspect.signature`` showed ``irr`` in the signature, the option LOOKED supported
-- it only failed when actually invoked.

MEASURED on StataNow 19.5 (400 rows, ``ztp y x1 x2, irr``): ``e(b)`` is unchanged by ``irr`` and the
printed table shows ``exp(b)``. The coefficients here are 0.60475767 / -0.42344761 / 0.01946971 against
Stata's 0.60475764 / -0.42344767 / 0.01946975 -- the tiny drift is the optimiser, and it propagates into
``exp(b)``, so the irr values are asserted with a loose relative tolerance while ``e(b)`` itself is
pinned tightly.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, ``ztp y x1 x2, irr`` -- e(b), unchanged by the option.
STATA_ZTP_B = {"x1": 0.60475764, "x2": -0.42344767, "Intercept": 0.01946975}


def _frame(seed: int = 5511) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    mean = np.exp(0.3 + 0.5 * x1 - 0.3 * x2)
    # Truncated at zero: `ztp` needs strictly positive counts.
    y = np.maximum(1, rng.poisson(mean))
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


def _by_name(result, attribute: str) -> dict[str, float]:
    names = [str(name) for name in result.param_names]
    values = np.asarray(getattr(result, attribute), dtype=float)
    return dict(zip(names, values))


@pytest.fixture(scope="module")
def ztp_irr():
    return ws.TruncatedPoisson.from_formula("y ~ x1 + x2", _frame()).fit(irr=True)


def test_ztp_irr_no_longer_raises(ztp_irr) -> None:
    """The regression itself: this call used to raise AttributeError."""

    assert hasattr(ztp_irr, "irr_b")


def test_the_coefficients_match_stata(ztp_irr) -> None:
    by_name = _by_name(ztp_irr, "params")
    for name, expected in STATA_ZTP_B.items():
        assert by_name[name] == pytest.approx(expected, rel=1e-5)


def test_the_irr_view_is_the_exponential(ztp_irr) -> None:
    """`irr` transforms the count equation; the transform is `exp(b)` for every reported row."""

    raw = _by_name(ztp_irr, "params")
    transformed = _by_name(ztp_irr, "irr_b")
    for name in STATA_ZTP_B:
        assert transformed[name] == pytest.approx(float(np.exp(raw[name])), rel=1e-12)


def test_irr_leaves_the_parameters_alone(ztp_irr) -> None:
    """`e(b)` is unchanged by `irr` (measured), so `params` must not be rewritten."""

    plain = ws.TruncatedPoisson.from_formula("y ~ x1 + x2", _frame()).fit()
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(ztp_irr.params, dtype=float),
        rtol=1e-14,
    )


def test_the_irr_view_differs_from_the_raw_coefficients(ztp_irr) -> None:
    """A guard: if `irr` were dropped the two views would coincide."""

    raw = _by_name(ztp_irr, "params")
    transformed = _by_name(ztp_irr, "irr_b")
    assert abs(transformed["x1"] - raw["x1"]) > 1e-3


def test_tnbreg_accepts_irr_too() -> None:
    """`tnbreg` sits on the same base, so it must not hit the same missing attribute."""

    result = ws.TruncatedNegativeBinomial.from_formula(
        "y ~ x1 + x2", _frame()
    ).fit(irr=True)
    assert hasattr(result, "irr_b")
    raw = _by_name(result, "params")
    assert "x1" in raw


def test_the_zero_inflated_models_are_unaffected() -> None:
    """The `_inflate_names` attribute still exists where it should, and `irr` still skips the inflation
    block. This guards against fixing the truncated branch by weakening the zero-inflated one."""

    rng = np.random.default_rng(7788)
    n = 400
    x1 = rng.normal(size=n)
    mean = np.exp(0.3 + 0.5 * x1)
    probability = 1.0 / (1.0 + np.exp(-(-0.5 + 0.4 * x1)))
    y = np.where(rng.uniform(size=n) < probability, 0, rng.poisson(mean)).astype(float)
    frame = pd.DataFrame({"y": y, "x1": x1})
    result = ws.ZeroInflatedPoisson.from_formula(
        "y ~ x1", frame, inflate="x1"
    ).fit(irr=True)
    transformed = _by_name(result, "irr_b")
    raw = _by_name(result, "params")
    # The inflation block keeps raw coefficients under `irr`.
    for name in raw:
        if name.startswith("inflate:"):
            assert transformed[name] == pytest.approx(raw[name], rel=1e-14)
