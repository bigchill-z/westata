"""``zip ..., vce(jackknife)``: two keyword-forwarding defects made every replicate fail silently.

Audit 5.7 recorded ``vce(bootstrap/jackknife)`` as missing on the zero-inflated models. It was implemented and
computed nothing.

MEASURED on StataNow 19.5 (80 rows, ``zip yzip x, inflate(x)``):

    oim          se .1203982
    vce(jackknife)  se .094712

OURS BEFORE THE FIX: ``ValueError: zip: vce(jackknife) produced too few usable replicates`` -- after all 80
leave-one-out refits had failed and been swallowed by the ``except Exception: return None`` guard.

TWO SEPARATE DEFECTS, both in what the resampler forwards to a refit:

1. ``_ZeroInflatedBase.from_formula`` DID NOT ACCEPT ``weight_type`` OR ``pweight``. The resampling helper always
   includes those two names in the keyword dict it replays, so EVERY replicate raised TypeError. Measured: 80 of 80
   refits failed. The options exist on the count family's shared ``from_formula`` and are simply not used by the
   zero-inflated ones, so accepting them as documented no-ops is right.

2. ``_resampling_kwargs`` DID NOT CARRY ``inflate``. Once defect 1 was fixed the refits ran -- and rebuilt a
   TWO-parameter pure-Poisson model against a FOUR-parameter zero-inflated base, so the size guard rejected every
   replicate instead. The message was still "too few usable replicates", which is why the two defects looked like one.

AFTER THE FIX, both numbers match Stata to every printed digit: .1203982 and .0947120.

WHY THE ERROR MESSAGE MADE THIS HARD: "too few usable replicates" is the symptom of BOTH defects and of several other
things (a replicate that legitimately fails to converge). The guard is correct to swallow exceptions -- a jackknife
must tolerate the occasional bad resample -- but a bare count hides WHY. The comment now records what each defect
looked like from the outside.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

STATA = {"oim": 0.1203982, "jackknife": 0.094712}


def _frame(seed: int = 4401, n: int = 80) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    yzip = np.where(
        rng.random(n) < 0.3, 0.0, rng.poisson(np.exp(0.5 + 0.3 * x)).astype(float)
    )
    return pd.DataFrame({"yzip": yzip, "x": x})


def _se(cov_type: str | None = None) -> float:
    model = ws.ZeroInflatedPoisson.from_formula(
        "yzip ~ x", _frame(), inflate="x"
    )
    fitted = model.fit() if cov_type is None else model.fit(cov_type=cov_type)
    names = [str(name) for name in fitted.param_names]
    return float(np.asarray(fitted.bse, dtype=float)[names.index("x")])


def test_the_model_based_error_matches_stata() -> None:
    """The fixture guard: without this the jackknife comparison proves nothing."""

    assert _se() == pytest.approx(STATA["oim"], abs=1e-6)


def test_jackknife_no_longer_raises() -> None:
    """THE FIRST DEFECT: every replicate raised TypeError on `weight_type`, was swallowed, and the guard reported
    "too few usable replicates"."""

    assert _se("jackknife") is not None


def test_the_jackknife_error_matches_stata() -> None:
    """THE SECOND DEFECT is what made this number reachable: without `inflate` in the forwarded kwargs, each refit
    rebuilt a 2-parameter model against a 4-parameter base and was rejected by the size check."""

    assert _se("jackknife") == pytest.approx(STATA["jackknife"], abs=1e-5)


def test_the_jackknife_differs_from_the_model_based_error() -> None:
    """A guard against a silent no-op: resampling has to move the number."""

    assert abs(_se("jackknife") - STATA["oim"]) > 1e-3


def test_the_point_estimate_does_not_move() -> None:
    """A VCE option estimates a variance, so a changed coefficient would mean it leaked into the fit."""

    model = ws.ZeroInflatedPoisson.from_formula("yzip ~ x", _frame(), inflate="x")
    plain = np.asarray(model.fit().params, dtype=float)
    resampled = np.asarray(model.fit(cov_type="jackknife").params, dtype=float)
    assert np.allclose(plain, resampled, atol=0.0)


def test_the_zero_inflated_from_formula_accepts_the_shared_keywords() -> None:
    """THE ROOT CAUSE OF DEFECT 1, asserted directly: the resampler replays these names verbatim, so they must be
    accepted even though the zero-inflated models do not use weights."""

    model = ws.ZeroInflatedPoisson.from_formula(
        "yzip ~ x", _frame(), inflate="x", weight_type=None, pweight=None
    )
    assert model is not None


def test_bootstrap_reaches_the_same_path() -> None:
    """The two resampling kinds share the forwarding, so bootstrap must be reachable too -- not pinned numerically,
    because Stata draws from its own RNG."""

    assert _se("bootstrap") is not None


def test_the_inflate_equation_survives_a_refit() -> None:
    """The parameter COUNT is the check that catches defect 2: a resample that silently dropped the inflate equation
    would still produce finite numbers, just of the wrong model."""

    model = ws.ZeroInflatedPoisson.from_formula("yzip ~ x", _frame(), inflate="x")
    assert len(np.asarray(model.fit().params, dtype=float)) == len(
        np.asarray(model.fit(cov_type="jackknife").params, dtype=float)
    )
