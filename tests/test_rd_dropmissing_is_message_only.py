"""dropmissing is message-only in Stata itself -- measured on both commands that take it.

`rdwinselect.ado` 50-61 is the whole of its behaviour:

    if "`covariates'"!=""{
        capture assert `touse'==`touse1'
        if _rc!=0{
            di as text "Missing values detected in covariates"
            if "`dropmissing'"!=""{
                di as text "Missing values in covariates will be dropped"      <- print only
            }
            else{
                di as text "Consider dropmissing option to exclude missing values"
            }
        }
    }

`marksample touse, novarlist` (line 47) already excludes covariate missingness, so `touse1` (the plain
marksample) differs and the branch is taken, but the branch only chooses a SENTENCE. And `rdrandinf.ado`
225/229 passes `dropmissing` straight through to `rdwinselect`, so there too it cannot change a number.

MEASURED on StataNow 19.5 with 40 of 500 covariate values set to missing:

    rdwinselect y z, c(0) reps(200) seed(4) nowarn
        w_left -0.43906334   w_right 0.43906334
    rdwinselect y z, c(0) reps(200) seed(4) nowarn dropmissing
        w_left -0.43906334   w_right 0.43906334      identical

    rdrandinf y x, wl(-0.5) wr(0.5) seed(4) reps(200) covariates(z)
        p 0.00000000000000   wl -0.5   wr 0.5
    ... plus dropmissing: identical

So "accepted but ignored" is Stata's own behaviour here, not a shortcut in this package. The rule this
project follows -- never leave an option accepted-and-ignored -- has the exception it always had: when
Stata ignores it too, and the ignoring is documented rather than accidental.
"""

from __future__ import annotations

import numpy as np
import pytest

import westata as ws


def _data(seed: int = 20241207, n: int = 500):
    rng = np.random.default_rng(seed)
    x = rng.uniform(-1.0, 1.0, n)
    y = 1.0 + 0.8 * (x >= 0.0) + 0.4 * x + rng.normal(scale=0.5, size=n)
    z = rng.normal(size=n)
    z[:40] = np.nan
    return y, x, z


def test_rdwinselect_dropmissing_does_not_move_the_recommendation() -> None:
    """Stata's own `dropmissing` only swaps a printed sentence; the `r()` values are identical.

    Verified against StataNow 19.5 on this shape of data: w_left -0.43906334 either way.
    """

    y, x, z = _data()
    plain = ws.rdwinselect(x, covariates=z, reps=200, seed=4)
    dropped = ws.rdwinselect(x, covariates=z, reps=200, seed=4, dropmissing=True)

    assert plain.recommended == pytest.approx(dropped.recommended, rel=1e-12)
    assert plain.windows == pytest.approx(dropped.windows, rel=1e-12)


def test_rdwinselect_dropmissing_warns_that_missing_values_are_dropped() -> None:
    """The one observable difference is the message, so it must actually be emitted."""

    y, x, z = _data()
    with pytest.warns(UserWarning, match="[Mm]issing values in covariates will be dropped"):
        ws.rdwinselect(x, covariates=z, reps=200, seed=4, dropmissing=True)
def test_rdrandinf_dropmissing_passes_through_without_changing_the_p_value() -> None:
    """`rdrandinf.ado` 225/229 hands `dropmissing` to `rdwinselect`, which only prints.

    So on the parent command it cannot move the p-value either. Stata: p 0.0 with and without the option.

    The window is left to be SELECTED here rather than passed, because with an explicit window Stata warns
    that covariates are ignored (rdrandinf.ado 158-228) -- and then `dropmissing`, whose only effect is on
    the covariate-missingness message, has nothing to act on.
    """

    y, x, z = _data()
    plain = ws.rdrandinf(y, x, reps=200, seed=4, covariates=z)
    dropped = ws.rdrandinf(y, x, reps=200, seed=4, covariates=z, dropmissing=True)

    assert plain.randomization_pvalue == pytest.approx(dropped.randomization_pvalue, rel=1e-12)
    assert plain.nobs == dropped.nobs, "the option must not change which rows are used"


def test_rdrandinf_dropmissing_emits_the_same_sentence_stata_prints() -> None:
    """The observable half of the option is the message, so it must be produced."""

    y, x, z = _data()
    with pytest.warns(UserWarning, match="[Mm]issing values in covariates will be dropped"):
        ws.rdrandinf(y, x, reps=200, seed=4, covariates=z, dropmissing=True)
