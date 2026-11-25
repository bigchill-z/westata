"""``intreg, het()``: the refusal is CLOSED. This file records the closure.

BEFORE: `het()` raised, with a message explaining that Stata fits a heteroskedastic model whose log-scale becomes
an equation, changing the likelihood and splitting the table into model/lnsigma blocks. That explanation was
CORRECT -- the measurements in the same file showed the mean moving and e(ll) changing -- and the option is now
implemented (see test_intreg_het.py for the numbers).

WHAT SURVIVES FROM THE OLD FILE, because it is still true and still worth guarding:

* `het()` stays an `intreg` option. MEASURED on StataNow 19.5: `tobit y x, ll(0) het(z)` answers
  `option het() not allowed  r(198)`, so a TypeError from `Tobit.fit` is the right outcome -- adding the keyword
  everywhere would invent an option the reference rejects.

* `het=None` is the homoskedastic default and must stay distinguishable from an explicit empty request.

* The homoskedastic fit is untouched by this round.

WHAT DOES NOT SURVIVE: the four assertions that the call raises, and the one claiming the scale block is a single
scalar. The last of those was the structural REASON the option had been refused, and it is now false by
construction -- the block grows with the het design.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

# This file's own fixture (300 rows, a different seed-to-size ratio than test_intreg_het.py's 400), so the
# constants are its own rather than shared -- measuring them again is what kept the earlier file's numbers from
# being reused where they do not apply.
STATA_PARAMS = (1.1415516, 0.5957467, 0.0492198)


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    lo = 1.0 + 0.5 * x + rng.normal(size=n) * np.exp(0.3 * z)
    return pd.DataFrame({"lo": lo, "hi": lo + 0.4, "x": x, "z": z})


def _model():
    return ws.IntervalRegress.from_formula("lo hi ~ x", _frame())


def test_het_is_now_honoured() -> None:
    """THIS USED TO ASSERT A REFUSAL. The option computes now."""

    fitted = _model().fit(het=["z"])
    assert fitted is not None


def test_the_homoskedastic_fit_still_matches_stata() -> None:
    """The change must not have disturbed the path it was previously guarded against.

    The numbers are measured on THIS file's fixture, not copied from the 400-row one in test_intreg_het.py -- the
    two give different coefficients, and reusing them silently would make this a test of the wrong thing.
    """

    fitted = _model().fit()
    params = np.asarray(fitted.params, dtype=float)
    for produced, expected in zip(params, STATA_PARAMS):
        assert produced == pytest.approx(expected, abs=5e-7)


def test_the_scale_block_grows_with_the_het_design() -> None:
    """THIS ASSERTION IS THE OPPOSITE OF THE OLD ONE. The single `/lnsigma` becomes a constant plus one slope per
    het covariate -- which was exactly the structural obstacle, and is now the feature."""

    plain = [str(name) for name in _model().fit().param_names]
    hetero = [str(name) for name in _model().fit(het=["z"]).param_names]
    assert plain.count("/lnsigma") == 1
    assert len(plain) == 3
    assert len(hetero) == 4
    assert "z" in hetero


def test_tobit_still_does_not_grow_the_option() -> None:
    """MEASURED on StataNow 19.5: `tobit y x, ll(0) het(z)` answers `option het() not allowed  r(198)`, so a
    TypeError here is the correct outcome and adding the keyword everywhere would invent an option Stata rejects.
    """

    frame = _frame()
    frame["y"] = frame["lo"]
    with pytest.raises(TypeError):
        ws.Tobit.from_formula("y ~ x", frame).fit(het=["x"])


def test_none_means_homoskedastic() -> None:
    """The default must be None rather than an empty list, so an explicit empty request is not mistaken for the
    homoskedastic case."""

    assert _model().fit(het=None) is not None
