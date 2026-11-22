"""``xtpcse ..., nmk``: normalise the standard errors by ``N - k`` instead of ``N``.

``xtpcse.sthlp:55`` -- "normalize standard errors by N-k instead of N". Like the disturbance
assumptions, it touches only the covariance, so the coefficients are identical with and without it.

MEASURED on StataNow 19.5 (25 panels x 10 periods, N = 250, k = 3), order (x1, x2, _cons)::

    xtpcse y x1 x2          0.06708293, 0.06856871, 0.04688564
    xtpcse y x1 x2, nmk     0.06748908, 0.06898387, 0.04716951

Working out the factor was the interesting part. The ratio of the nmk standard errors to the default
ones is 1.00605445 / 1.00605466 / 1.00605452 -- ONE common factor, so this is a pure rescaling and not
a different covariance. Its square is 1.01214570, and N/(N-k) = 250/247 = 1.01214575: agreement to
4.9e-8, which is the print precision.

The trap: the panel has 25 x 10 = 250 observations but only 10 periods, and I first wrote N = 320 in
the algebra (reading the shape as panels x periods twice). With 320 the factor is 1.00946 and misses by
2.6e-3 -- close enough to look like a tolerance issue rather than the wrong count. The scalars
`e(N) = 250` settled it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, order (x1, x2, _cons).
STATA_DEFAULT = (0.06708293, 0.06856871, 0.04688564)
STATA_NMK = (0.06748908, 0.06898387, 0.04716951)

#: The ratio is one common factor; the tests assert it rather than a tolerance.
N_OBS = 250
K_PARAMS = 3


def _frame(seed: int = 5501) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels, periods = 25, 10
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    n = entity.size
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    y = (
        1.0
        + 0.6 * x1
        - 0.4 * x2
        + rng.normal(size=n)
        + np.repeat(rng.normal(0.0, 0.5, panels), periods)
    )
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2, "cid": entity, "per": time})


def _fit(**kwargs):
    return ws.PanelPcse.from_formula(
        "y ~ x1 + x2", _frame(), entity="cid", time="per", **kwargs
    ).fit()


def _stata_order(result) -> list[float]:
    values = dict(
        zip(
            result.param_names,
            np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float))),
        )
    )
    return [values["x1"], values["x2"], values["Intercept"]]


def test_default_standard_errors_match_stata() -> None:
    assert _stata_order(_fit()) == pytest.approx(STATA_DEFAULT, rel=1e-7)


def test_nmk_standard_errors_match_stata() -> None:
    """`rel=1e-6`, not 1e-7: Stata prints 8 significant digits, so the stored literals carry about
    1e-7 of rounding of their own and the residual here is exactly that (measured 6e-8 to 1.0e-7).
    The tighter tolerance would be testing Stata's print width, not this implementation."""

    assert _stata_order(_fit(nmk=True)) == pytest.approx(STATA_NMK, rel=1e-6)


def test_nmk_leaves_the_coefficients_untouched() -> None:
    """It is a covariance normalisation, not part of the fit."""

    np.testing.assert_allclose(
        np.asarray(_fit(nmk=True).params, dtype=float),
        np.asarray(_fit().params, dtype=float),
        rtol=1e-12,
    )


def test_the_ratio_is_exactly_n_over_n_minus_k() -> None:
    """The factor, spelled out -- this is what pins the change down.

    A single common factor means the covariance is merely rescaled. Its value is N/(N-k) with N the
    OBSERVATION count (250), not panels x periods read twice.
    """

    plain = np.asarray(_stata_order(_fit()), dtype=float)
    adjusted = np.asarray(_stata_order(_fit(nmk=True)), dtype=float)
    ratios = adjusted / plain
    # One factor, not three.
    assert float(np.max(ratios) - np.min(ratios)) < 1e-9
    # And it is sqrt(N/(N-k)).
    expected = np.sqrt(N_OBS / (N_OBS - K_PARAMS))
    assert float(ratios[0]) == pytest.approx(expected, rel=1e-6)


def test_nmk_actually_changes_the_standard_errors() -> None:
    """A guard: if the flag were parsed and dropped these would coincide."""

    plain = _stata_order(_fit())
    adjusted = _stata_order(_fit(nmk=True))
    assert max(abs(a - b) for a, b in zip(plain, adjusted)) > 1e-5


def test_nmk_composes_with_the_disturbance_assumption() -> None:
    """`nmk` is orthogonal to `hetonly`/`independent` -- it must apply on top of either."""

    for assumption in ("hetonly", "independent"):
        plain = np.asarray(_stata_order(_fit(assumption=assumption)), dtype=float)
        adjusted = np.asarray(
            _stata_order(_fit(assumption=assumption, nmk=True)), dtype=float
        )
        ratios = adjusted / plain
        assert float(np.max(ratios) - np.min(ratios)) < 1e-9
        assert float(ratios[0]) == pytest.approx(
            np.sqrt(N_OBS / (N_OBS - K_PARAMS)), rel=1e-6
        )
