"""``xtnbreg``: Stata's default is ``re``, this package implements only ``fe``, and omitting the argument now warns.

Sections 6.5 and ``options.md``'s entry 26 both record that ``xtnbreg``'s ``re``/``pa`` submodels are not
implemented. What neither recorded is the DEFAULT: ``from_formula`` declared ``method: str = "fe"``, so a caller who
omitted the argument silently got a different model from the one Stata would fit.

MEASURED on StataNow 19.5 (300 rows, 30 panels)::

    xtnbreg y x            b 0.4147314  2.69236131  4.18663331  1.77113469    (4 params)
    xtnbreg y x, re        b 0.4147314  2.69236131  4.18663331  1.77113469    (identical -- re IS the default)
    xtnbreg y x, fe        b 0.39948548  2.8206595                             (2 params)

``xtnbreg.sthlp:208`` says it directly: "``re`` requests the random-effects estimator, which is the default."

WHY THIS WARNS RATHER THAN RAISES. My first version made the omission an ``UnsupportedError``. It broke 14 existing
tests that omit ``method=`` -- the blast-radius check from round 397 -- so raising was a contract change, not a fix.
The shipped behaviour fits ``fe`` (unchanged for every existing caller) and emits a ``RuntimeWarning`` saying Stata's
default is ``re`` and that ``fe`` is what actually ran. A silent wrong model is the thing worth removing; invalidating
every call site is not.

Note that ``method="fe"`` explicitly produces exactly Stata's ``fe`` numbers, so the estimator was never wrong -- only
the default's silence was.
"""

from __future__ import annotations

import inspect
import warnings

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5.
STATA_RE = [0.4147314, 2.69236131, 4.18663331, 1.77113469]
STATA_FE = [0.39948548, 2.8206595]


def _frame(seed: int = 7701, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels = 30
    per_panel = n // panels
    groups = np.repeat(np.arange(panels), per_panel)
    times = np.tile(np.arange(1, per_panel + 1), panels)
    x = rng.normal(size=n)
    mean = np.exp(0.3 + 0.5 * x + np.repeat(rng.normal(size=panels) * 0.4, per_panel))
    counts = rng.poisson(mean).astype(float)
    return pd.DataFrame({"y": counts, "x": x, "g": groups, "t": times})


def _fit(**kwargs):
    return ws.PanelNbRegress.from_formula("y ~ x", _frame(), entity="g", **kwargs).fit()


def test_omitting_the_method_warns() -> None:
    """THE FIX. A caller who omits `method=` used to get `fe` with no indication that Stata would have used `re`."""

    with pytest.warns(RuntimeWarning, match="omitted"):
        _fit()


def test_the_warning_names_stat_as_default_and_what_ran() -> None:
    with pytest.warns(RuntimeWarning) as caught:
        _fit()
    message = str(caught[0].message)
    assert "re" in message
    assert "fe" in message


def test_passing_the_method_silences_the_warning() -> None:
    """The warning exists to prompt an explicit choice, so an explicit choice must quiet it."""

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        result = _fit(method="fe")
    assert np.all(np.isfinite(np.asarray(result.params, dtype=float)))


def test_fit_still_happens_under_fe() -> None:
    """The change is in the SIGNAL, not the arithmetic: the omitted-argument fit is still `fe`."""

    with pytest.warns(RuntimeWarning):
        omitted = np.asarray(_fit().params, dtype=float)
    explicit = np.asarray(_fit(method="fe").params, dtype=float)
    np.testing.assert_allclose(omitted, explicit, rtol=0.0, atol=0.0)


def test_explicit_fe_matches_stata() -> None:
    """The estimator was never wrong; pinned so a future change to the default cannot quietly move it."""

    by_name = dict(
        zip(
            (str(n) for n in _fit(method="fe").param_names),
            np.asarray(_fit(method="fe").params, dtype=float),
        )
    )
    values = sorted(by_name.values())
    assert values[0] == pytest.approx(STATA_FE[0], rel=1e-5)
    assert values[1] == pytest.approx(STATA_FE[1], rel=1e-5)


def test_re_is_no_longer_refused() -> None:
    """This used to assert a REFUSAL. `re` is implemented; see test_xtnbreg_re.py for the numbers."""

    fitted = ws.PanelNbRegress.from_formula(
        "y ~ x", _frame(), entity="g", method="re"
    ).fit()
    assert fitted is not None


def test_re_would_have_had_four_parameters() -> None:
    """Why the distinction is not cosmetic: Stata's `re` reports two more parameters than `fe`."""

    assert len(STATA_RE) == len(STATA_FE) + 2


def test_the_class_declares_no_default_method() -> None:
    """`_default_method = None` is what marks "this class has no faithful default" -- the warning hangs off it."""

    assert ws.PanelNbRegress._default_method is None
    # `pa` was added once the three facts in options.md 之二十六 were confirmed on a fresh fixture.
    assert ws.PanelNbRegress._methods == ("fe", "re", "pa")


def test_the_signature_default_is_none() -> None:
    """The signature must show `None`, not `"fe"`: a `"fe"` default is what hid the problem."""

    parameters = inspect.signature(ws.PanelNbRegress.from_formula).parameters
    assert parameters["method"].default is None
