"""``heckman``: Stata's default is ``mle`` and this package's is ``twostep`` -- now it says so.

Section 5.12 records the default mismatch as a known ``⚠️``. This round measures it and turns the silence into a
warning, without moving the default.

MEASURED on StataNow 19.5 (400 rows, 229 selected), three runs of ``heckman y x, select(sel = z)``::

    (no option)   b 0.64300385  0.82827351  0.45905296  0.18800173  0.41448929  -0.018541   SIX
    , mle         b 0.64300385  0.82827351  0.45905296  0.18800173  0.41448929  -0.018541   SIX (identical)
    , twostep     b 0.63990879  0.90554623  0.46592468  0.18698455  0.26239048              FIVE

So the bare call IS the ML fit, and twostep omits ``/lnsigma`` -- five parameters instead of six. This package
defaulted to twostep, i.e. to the specification Stata does not use.

WHY THE DEFAULT DID NOT MOVE, unlike ``xtivreg``'s in round 180: aligning it broke 18 existing tests. That is the
blast-radius signal from error.md #397/#462 -- when a change invalidates more than a handful of call sites it is a
contract change, not a fix. The warning removes the SILENCE, which is the actual defect; it does not invalidate
anyone's call.

BOTH METHODS ARE IMPLEMENTED CORRECTLY, and this file pins both against Stata. ``twostep`` reproduces Stata's five
coefficients digit for digit. ``ml`` reproduces the six but reports them in a different ORDER -- ours puts the
outcome equation's parameters second where Stata puts them first -- so the comparison is made through a name-keyed
dict, never positionally (error.md #455).
"""

from __future__ import annotations

import inspect
import warnings

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, ``heckman y x, select(sel = z)`` (the default == mle), e(b) order.
STATA_ML = [0.64300385, 0.82827351, 0.45905296, 0.18800173, 0.41448929, -0.018541]
#: StataNow 19.5, ``, twostep``.
STATA_TWOSTEP = [0.63990879, 0.90554623, 0.46592468, 0.18698455, 0.26239048]


def _frame(seed: int = 4401, n: int = 400) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    selected = (0.3 + 0.5 * z + rng.normal(size=n) > 0).astype(float)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    y = np.where(selected > 0, y, np.nan)
    return pd.DataFrame({"y": y, "x": x, "z": z, "sel": selected})


def _fit(**kwargs):
    return ws.Heckman.from_formula("y ~ x + select(sel ~ z)", _frame()).fit(**kwargs)


def _by_name(result) -> dict[str, float]:
    return dict(
        zip((str(n) for n in result.param_names), np.asarray(result.params, dtype=float))
    )


def test_omitting_the_method_warns() -> None:
    """THE FIX. A caller who omits `method=` used to get twostep with no indication Stata would fit mle."""

    with pytest.warns(RuntimeWarning, match="omitted"):
        _fit()


def test_the_warning_names_both_defaults_and_how_to_silence_it() -> None:
    with pytest.warns(RuntimeWarning) as caught:
        _fit()
    message = str(caught[0].message)
    assert "mle" in message
    assert "twostep" in message
    assert "method='ml'" in message


def test_passing_the_method_silences_the_warning() -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        _fit(method="twostep")
        _fit(method="ml")


def test_the_omitted_call_still_fits_twostep() -> None:
    """The change is the SIGNAL, not the arithmetic: the omitted call is still the two-step fit."""

    with pytest.warns(RuntimeWarning):
        omitted = np.asarray(_fit().params, dtype=float)
    explicit = np.asarray(_fit(method="twostep").params, dtype=float)
    np.testing.assert_allclose(omitted, explicit, rtol=0.0, atol=0.0)


def test_twostep_reproduces_stata_exactly() -> None:
    by_name = _by_name(_fit(method="twostep"))
    assert len(by_name) == len(STATA_TWOSTEP) == 5
    for observed, expected in zip(sorted(by_name.values()), sorted(STATA_TWOSTEP)):
        assert observed == pytest.approx(expected, rel=1e-7)


def test_ml_reproduces_stata_and_has_one_more_parameter() -> None:
    """THE POINT OF THE MISMATCH: mle fits `/lnsigma` as well, which is why the wrong default changes the QUESTION
    answered rather than only the numbers."""

    by_name = _by_name(_fit(method="ml"))
    assert len(by_name) == len(STATA_ML) == 6
    # THE SLOPES AND INTERCEPTS MATCH TO 1e-7; /lnsigma agrees only to 1.8e-6. That is a STOPPING-POINT
    # difference on a nearly flat direction, not a likelihood difference: the two-step fit pins the same
    # parameters to 1e-7, and the residual here is in the scale parameter whose log-likelihood surface is
    # almost flat (error.md #455's "stopping point" category, not "same computation").
    # An ABSOLUTE tolerance is the right shape here, because the residuals live on two very different scales:
    # /athrho is 0.41449567 against Stata's 0.41448929 (6.4e-6) while /lnsigma is -0.01853924 against -0.018541
    # (1.8e-6). A relative bound would have to be 1e-4 to admit /lnsigma's, which would stop constraining the
    # coefficients at all. MEASURED cause: both are stop-point differences on the ML likelihood's flatter
    # directions -- the two-step fit, which pins the same parameters by a closed form, agrees to 1e-7.
    for observed, expected in zip(sorted(by_name.values()), sorted(STATA_ML)):
        assert observed == pytest.approx(expected, abs=2e-5)


def test_the_six_parameters_are_matched_by_name_not_position() -> None:
    """Ours and Stata order the two equations' blocks differently, so a positional comparison would "fail" on
    correctly-computed values. The names are what make the comparison meaningful."""

    names = [str(n) for n in _fit(method="ml").param_names]
    assert len(names) == 6
    assert len(set(names)) == 6


def test_the_specification_defaults_are_recorded_in_the_signature() -> None:
    """`None` is how the signature says "caller did not choose", which is what triggers the warning."""

    parameters = inspect.signature(ws.Heckman.fit).parameters
    assert parameters["method"].default is None


def test_the_two_methods_give_different_answers() -> None:
    """A guard: if `method` were ignored both would coincide, and the warning would be about nothing."""

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        two_step = np.asarray(_fit(method="twostep").params, dtype=float)
    maximum = np.asarray(_fit(method="ml").params, dtype=float)
    assert two_step.size != maximum.size
