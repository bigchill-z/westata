"""``xtpoisson ..., re normal``: a GAUSSIAN random effect, and its own dispersion parameter.

Stata's default random effect for ``xtpoisson`` is gamma, which is conjugate and integrates in closed
form. ``normal`` replaces it with a Gaussian random effect, which has no closed form and must be
integrated numerically. It is a DIFFERENT MODEL, not a fitting option -- even the reported parameter
is named differently: ``/lnsig2u`` (log of the random effect's VARIANCE) rather than gamma's
``/lnalpha``.

MEASURED on StataNow 19.5 (40 panels x 8 periods, data generated with a true sigma_u = 0.5 so BOTH
dispersions are interior)::

    xtpoisson cnt x, re normal   b = 0.47205882, 0.43038863, -2.15114416   ll = -509.0789464
    xtpoisson cnt x, re          b = 0.47014271, 0.48903881, -2.14731123   ll = -509.2839222

(Stata's order is x, _cons, dispersion; ours is _cons, x, dispersion.)

THE BUG THIS FIXED: the first version of the conditional log likelihood left out the Poisson's
``- mu`` term. Without it nothing penalises a large random effect, so the optimiser drove sigma_u to
infinity and the objective "improved" without bound (lnalpha 23.05, ll +353210). The panel
likelihood is ``sum [y log mu - mu - log y!]``; every term is load-bearing.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, order (x, _cons, dispersion).
STATA_NORMAL = (0.47205882, 0.43038863, -2.15114416)
STATA_NORMAL_LL = -509.0789464
STATA_GAMMA = (0.47014271, 0.48903881, -2.14731123)
STATA_GAMMA_LL = -509.2839222


def _frame(seed: int = 8802) -> pd.DataFrame:
    """A panel with a genuine Gaussian random effect (sigma_u = 0.5)."""

    rng = np.random.default_rng(seed)
    panels, periods = 40, 8
    entity = np.repeat(np.arange(panels), periods)
    time = np.tile(np.arange(1, periods + 1), panels)
    n = entity.size
    x = rng.normal(size=n)
    effect = np.repeat(rng.normal(0.0, 0.5, size=panels), periods)
    counts = rng.poisson(np.exp(0.3 + 0.5 * x + effect)).astype(float)
    return pd.DataFrame({"cnt": counts, "x": x, "ent": entity, "per": time})


def _fit(**kwargs):
    return ws.PanelPoisson.from_formula(
        "cnt ~ x", _frame(), entity="ent", time="per", **kwargs
    ).fit()


def _by_name(result):
    return dict(zip(result.param_names, np.asarray(result.params, dtype=float)))


def test_normal_coefficients_match_stata() -> None:
    values = _by_name(_fit(distribution="normal"))
    for name, expected in zip(("x", "_cons"), STATA_NORMAL[:2]):
        assert values[name] == pytest.approx(expected, rel=1e-6), name


def test_normal_dispersion_matches_stata() -> None:
    values = _by_name(_fit(distribution="normal"))
    assert values["lnsig2u"] == pytest.approx(STATA_NORMAL[2], rel=1e-5)


def test_normal_log_likelihood_matches_stata() -> None:
    assert _fit(distribution="normal").e["ll"] == pytest.approx(STATA_NORMAL_LL, rel=1e-8)


def test_the_dispersion_is_NAMED_lnsig2u_for_a_gaussian_effect() -> None:
    """`/lnsig2u` is the log of the VARIANCE; gamma reports `/lnalpha`. Not interchangeable."""

    assert "lnsig2u" in _fit(distribution="normal").param_names


def test_gamma_still_reports_lnalpha() -> None:
    """The default path must be untouched by the new branch."""

    result = _fit()
    assert "lnalpha" in result.param_names
    assert "lnsig2u" not in result.param_names


def test_gamma_still_matches_stata() -> None:
    values = _by_name(_fit())
    for name, expected in zip(("x", "_cons"), STATA_GAMMA[:2]):
        assert values[name] == pytest.approx(expected, rel=1e-6), name
    assert values["lnalpha"] == pytest.approx(STATA_GAMMA[2], rel=1e-5)
    assert _fit().e["ll"] == pytest.approx(STATA_GAMMA_LL, rel=1e-8)


def test_the_two_distributions_give_different_answers() -> None:
    """A guard: if `distribution` were parsed and dropped these would coincide."""

    normal = _by_name(_fit(distribution="normal"))
    gamma = _by_name(_fit())
    assert abs(normal["x"] - gamma["x"]) > 1e-3


def test_the_log_likelihood_does_not_run_away() -> None:
    """THE BUG THIS GUARDS: without the Poisson's `- mu` term the objective grows without bound as
    the random effect's variance explodes.

    Measured before the fix: dispersion 23.05 and ll +353210. A Gaussian random effect on this data
    has NO business producing an enormous positive log likelihood, so the assertion is on the sign
    and magnitude rather than a tolerance.
    """

    result = _fit(distribution="normal")
    assert result.e["ll"] < 0.0
    assert abs(result.e["ll"]) < 1e4
    assert _by_name(result)["lnsig2u"] < 5.0


@pytest.mark.parametrize("bad", ["lognormal", "t", "nonsense"])
def test_an_unknown_distribution_is_refused_by_name(bad: str) -> None:
    with pytest.raises(UnsupportedError, match="distribution"):
        ws.PanelPoisson.from_formula(
            "cnt ~ x", _frame(), entity="ent", time="per", distribution=bad
        )
