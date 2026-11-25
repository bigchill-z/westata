"""``xtlogit ..., or``: the flag existed as a SUMMARY option only, and ``fit(eform=True)`` raised TypeError.

Audit 6.2 recorded ``or``/``eform`` as implemented on ``PanelLogit``. That was TRUE of the renderer --
``summary(odds_ratio=True)`` already produced the right table -- and FALSE of the interface: ``fit(eform=True)``
raised ``TypeError: PanelLogit.fit() got an unexpected keyword argument 'eform'``.

That distinction matters because it is the third instance of the same shape:

    ``var vce(robust)``      declared, accepted, ignored
    ``coeflegend``           reachable only as a string-level post-process
    ``xtlogit or``           implemented in the renderer, absent from the fit signature

In each case the numbers were right and the ENTRY POINT did not exist, so a caller following Stata's spelling got
an error while the audit said the option worked.

MEASURED on StataNow 19.5: ``or`` is a REPORTING option -- the coefficients and their standard errors are the same
fit, only exponentiated for display. That is why the flag is stored on the result and applied by ``summary()``,
rather than changing anything in the estimation.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _model():
    rng = np.random.default_rng(4401)
    units, periods = 40, 8
    rows = []
    effects = rng.normal(size=units) * 0.5
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x + effects[unit])))
            rows.append((unit + 1, period, x, float(rng.random() < probability)))
    frame = pd.DataFrame(rows, columns=["id", "t", "x", "y"])
    return ws.PanelLogit.from_formula("y ~ x", frame, entity="id", time="t")


def test_fit_accepts_eform() -> None:
    """THE FIX. This raised TypeError before, so `xtlogit y x, or` had no entry point."""

    assert _model().fit(eform=True) is not None


def test_eform_changes_the_rendered_table() -> None:
    """The flag must REACH the renderer; accepting and ignoring it is the defect this round is about."""

    assert "Odds ratio" in _model().fit(eform=True).summary()


def test_the_plain_fit_is_unchanged() -> None:
    """Every existing caller's output must stay as it was."""

    assert "Odds ratio" not in _model().fit().summary()


def test_the_estimates_are_identical_between_the_two() -> None:
    """`or` is a reporting option: a changed coefficient would mean it leaked into the estimation."""

    plain = np.asarray(_model().fit().params, dtype=float)
    ratioed = np.asarray(_model().fit(eform=True).params, dtype=float)
    assert np.allclose(plain, ratioed, atol=0.0)


def test_the_ratio_is_the_exponential_of_the_coefficient() -> None:
    """Checked against the definition, so the displayed numbers cannot drift from the fit."""

    fitted = _model().fit(eform=True)
    text = fitted.summary()
    exponentiated = np.exp(np.asarray(fitted.params, dtype=float))
    # The first coefficient of the odds-ratio table is x's.
    first = f"{exponentiated[0]:.6g}"
    assert first in text or f"{exponentiated[0]:.7g}" in text


def test_summary_odds_ratio_still_works_on_its_own() -> None:
    """The pre-existing route must keep working: some callers use `summary(odds_ratio=True)` directly."""

    assert "Odds ratio" in _model().fit().summary(odds_ratio=True)


def test_the_two_routes_agree() -> None:
    """`fit(eform=True).summary()` and `summary(odds_ratio=True)` are the same request and must render the same
    table."""

    model = _model()
    assert model.fit(eform=True).summary() == model.fit().summary(odds_ratio=True)


def test_eform_defaults_to_false() -> None:
    assert _model().fit().summary() == _model().fit(eform=False).summary()


@pytest.mark.parametrize("method", ["re", "pa", "fe"])
def test_eform_is_accepted_on_every_method(method: str) -> None:
    """The flag is set on the result AFTER the method-specific fit, so no branch may lose it."""

    rng = np.random.default_rng(4401)
    rows = []
    effects = rng.normal(size=40) * 0.5
    for unit in range(40):
        for period in range(1, 9):
            x = rng.normal()
            probability = 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x + effects[unit])))
            rows.append((unit + 1, period, x, float(rng.random() < probability)))
    frame = pd.DataFrame(rows, columns=["id", "t", "x", "y"])
    model = ws.PanelLogit.from_formula("y ~ x", frame, entity="id", time="t", method=method)
    assert "Odds ratio" in model.fit(eform=True).summary()
