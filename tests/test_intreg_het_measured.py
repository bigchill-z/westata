"""``intreg ..., het(varlist)``: a different MODEL, implemented and exact.

Audit 5.11 recorded ``het()`` as "explicitly refused, noting it is a heteroskedastic model". The refusal note was
right about what the option IS and wrong about what the package does: ``IntervalRegress.fit(het=[...])`` exists and
fits the two-block model.

MEASURED on StataNow 19.5 (300 rows, ``intreg lo hi x`` against ``intreg lo hi x, het(z)``):

                    plain                  het(z)
    x         .5957286  .0625530      .5970672  .0586611
    z                                  .2236425  .0447428

Ours: .595729 / .595729 for the plain slope, and .5970672 / .0586611 plus .2236425 / .0447427 under ``het``.

WHY THE ROW SAID "REFUSED" AND WHY THAT MATTERED: the note explains that ``het()`` makes the variance depend on
covariates, which is a strictly larger model -- the likelihood gains a block and every standard error moves (x's drops
from .062553 to .0586611). Recording that as a REFUSAL would have led the next round either to implement a feature
that already worked or, worse, to accept the refusal and never check the numbers. Measuring first cost two minutes.

WHAT ``het()`` DOES HERE: sigma_i = exp(z_i gamma), so the parameter vector grows by the het covariates and the
reported equation gains a ``z`` row. The ``/lnsigma`` intercept remains as the first entry of that block, which is why
the row count is 3 -> 4 rather than 3 -> 5.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {
    "plain_slope": 0.5957286,
    "plain_se": 0.0625530,
    "het_slope": 0.5970672,
    "het_slope_se": 0.0586611,
    "het_z": 0.2236425,
    "het_z_se": 0.0447428,
}


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    lo = 1.0 + 0.5 * x + rng.normal(size=n) * np.exp(0.3 * z)
    return pd.DataFrame({"lo": lo, "hi": lo + 0.5, "x": x, "z": z})


def _fit(**kwargs):
    return ws.IntervalRegress.from_formula("lo hi ~ x", _frame()).fit(**kwargs)


def _by_name(fitted, attr: str, name: str) -> float:
    names = [str(entry) for entry in fitted.param_names]
    return float(np.asarray(getattr(fitted, attr), dtype=float)[names.index(name)])


def test_the_plain_fit_matches_stata() -> None:
    assert _by_name(_fit(), "params", "x") == pytest.approx(STATA["plain_slope"], abs=1e-6)
    assert _by_name(_fit(), "bse", "x") == pytest.approx(STATA["plain_se"], abs=1e-6)


def test_het_is_accepted() -> None:
    """THE FEATURE the audit recorded as refused."""

    assert _fit(het=["z"]) is not None


def test_the_het_slope_matches_stata() -> None:
    assert _by_name(_fit(het=["z"]), "params", "x") == pytest.approx(
        STATA["het_slope"], abs=1e-6
    )
    assert _by_name(_fit(het=["z"]), "bse", "x") == pytest.approx(
        STATA["het_slope_se"], abs=1e-6
    )


def test_the_het_coefficient_matches_stata() -> None:
    """The extra row, which is what makes this a different model rather than a re-parameterisation."""

    assert _by_name(_fit(het=["z"]), "params", "z") == pytest.approx(
        STATA["het_z"], abs=1e-6
    )
    assert _by_name(_fit(het=["z"]), "bse", "z") == pytest.approx(
        STATA["het_z_se"], abs=1e-6
    )


def test_het_grows_the_parameter_vector_by_one() -> None:
    """3 -> 4, not 3 -> 5: the `/lnsigma` intercept becomes the first entry of the het block rather than being
    replaced by a second constant."""

    assert len(list(_fit().param_names)) + 1 == len(list(_fit(het=["z"]).param_names))


def test_het_moves_the_standard_errors() -> None:
    """THE ASSERTION THAT DISTINGUISHES a fitted heteroskedastic model from an accepted-and-ignored option: x's
    error falls from .062553 to .0586611, an 6% change no unweighted fit would produce."""

    assert abs(_by_name(_fit(het=["z"]), "bse", "x") - STATA["plain_se"]) > 1e-3


def test_the_slope_itself_moves_only_slightly() -> None:
    """Worth pinning: the POINT estimate barely changes (.5957 -> .5971) while the error moves six times as much.
    A test that only compared coefficients would have called this identical."""

    assert abs(_by_name(_fit(het=["z"]), "params", "x") - STATA["plain_slope"]) < 5e-3


def test_no_het_reproduces_the_plain_fit() -> None:
    assert _by_name(_fit(het=None), "params", "x") == pytest.approx(
        STATA["plain_slope"], abs=1e-6
    )
