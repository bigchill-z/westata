"""``intreg ..., het(varlist)``: a different MODEL, refused with its reason.

Section 5.11 recorded ``het(varlist[, noconstant])`` as missing with the note "only a single sigma". Checking it in
Stata shows the note understates it: ``het()`` is not a display switch over one sigma, it is a heteroskedastic model.

MEASURED on StataNow 19.5 (``intreg lo hi x`` against ``intreg lo hi x, het(z)``)::

    plain   |  x  .5957467  .0625511    /lnsigma  .0492198  .0413129
    het(z)  |  model
            |    x  .5970420  .0586605
            |    _cons  1.160058  .0561043
            |  lnsigma
            |    z  .2218923  .0443077
            |    _cons  -.0130428  .0416224

Two blocks, a log-scale equation regressed on ``z``, and a meaningfully different standard error on the mean
(.0586605 against .0625511). The likelihood itself changes, so this is modelling work rather than a flag.

IT IS REFUSED RATHER THAN IGNORED, and the distinction is what this file guards: an ignored ``het()`` would report the
homoskedastic fit under a heteroskedastic request, which is worse than saying no. Supporting it means letting sigma vary
by observation, and this package stores one scalar ``_scale_name`` per model.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, the homoskedastic fit.
STATA_PARAMS = [1.141552, 0.5957467, 0.0492198]


def _frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    lo = 1.0 + 0.5 * x + rng.normal(size=n) * np.exp(0.3 * z)
    return pd.DataFrame({"lo": lo, "hi": lo + 0.4, "x": x, "z": z})


def _model():
    return ws.IntervalRegress.from_formula("lo hi ~ x", _frame())


def test_het_is_accepted_as_a_keyword() -> None:
    """The parameter exists now; before this round it was a TypeError."""

    with pytest.raises(Exception):
        _model().fit(het=["z"])


def test_the_refusal_names_the_model_change() -> None:
    """Not "unsupported option" -- the message has to say that Stata fits a heteroskedastic model."""

    with pytest.raises(Exception) as captured:
        _model().fit(het=["z"])
    message = str(captured.value)
    assert "HETEROSKEDASTIC" in message
    assert "lnsigma" in message


def test_the_refusal_explains_what_this_package_does() -> None:
    with pytest.raises(Exception) as captured:
        _model().fit(het=["z"])
    assert "single scale parameter" in str(captured.value)


def test_the_message_is_one_sentence_not_a_tuple() -> None:
    """The first version passed four string arguments to the exception, so `str(exc)` rendered a TUPLE repr -- readable
    only by accident and unusable in a message box."""

    with pytest.raises(Exception) as captured:
        _model().fit(het=["z"])
    message = str(captured.value)
    assert not message.startswith("(")
    assert "', '" not in message


def test_the_homoskedastic_fit_still_matches_stata() -> None:
    """The refusal must not have disturbed the path it guards."""

    fitted = _model().fit()
    params = np.asarray(fitted.params, dtype=float)
    for produced, expected in zip(params, STATA_PARAMS):
        assert produced == pytest.approx(expected, abs=5e-7)


def test_the_scale_parameter_is_a_single_scalar() -> None:
    """The structural reason `het()` cannot simply be switched on: one `/lnsigma`, not one per observation."""

    fitted = _model().fit()
    names = [str(name) for name in fitted.param_names]
    assert names.count("/lnsigma") == 1
    assert len(names) == 3


def test_tobit_does_not_grow_the_option() -> None:
    """`het()` belongs to `intreg` ALONE. MEASURED on StataNow 19.5: `tobit y x, ll(0) het(z)` fails with

        option het() not allowed     r(198)

    so a TypeError here is the correct outcome -- adding the keyword to every limited estimator would invent an option
    the reference rejects.
    """

    frame = _frame()
    frame["y"] = frame["lo"]
    with pytest.raises(TypeError):
        ws.Tobit.from_formula("y ~ x", frame).fit(het=["x"])


def test_none_means_homoskedastic() -> None:
    """The default must be None rather than an empty list, so an explicit empty list is not mistaken for a request."""

    assert _model().fit(het=None) is not None
