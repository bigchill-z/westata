"""``PanelRegressPA.fit`` had a ``**_`` catch-all that silently accepted every typo.

Found while checking whether ``xtreg ..., pa`` needed the ``eform``/``irr`` treatment the other panel families just
received. It does not -- the population-averaged LINEAR model uses the identity link, so ``exp(b)`` has no meaning as
a ratio -- but the signature contained

    **_: Any

which meant ``fit(bogus=1)`` returned a SUCCESSFUL FIT. This is the R2.6 defect the project has recorded before: a
keyword-argument catch-all turns a typo into a silent success, and the caller has no way to tell.

THE FIX replaces ``**_`` with an explicit ``eform`` parameter. An unknown keyword now raises TypeError -- which is
what a caller needs -- and ``eform`` is accepted as a documented no-op, because Stata's ``xtreg`` accepts the generic
``eform`` display option and prints the same numbers. Refusing it would reject a command Stata runs.

WHY NO ``irr`` ALONGSIDE IT: ``xtreg`` has no ``irr`` option at all. The ``irr`` work in the previous round was for
``xtnbreg``, a count model; adding the spelling here would invent an option the reference does not have.

MEASURED on StataNow 19.5: ``xtreg y x, pa eform`` prints the same coefficient table as ``xtreg y x, pa``, because
the Gaussian/identity family has no ratio interpretation.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _model():
    rng = np.random.default_rng(3)
    units, periods = 30, 6
    rows = []
    effects = rng.normal(size=units) * 0.5
    for unit in range(units):
        for period in range(1, periods + 1):
            x = rng.normal()
            y = 1.0 + 0.5 * x + effects[unit] + rng.normal()
            rows.append((unit + 1, period, x, y))
    frame = pd.DataFrame(rows, columns=["id", "t", "x", "y"])
    return ws.PanelRegressPA.from_formula("y ~ x", frame, entity="id", time="t")


def test_an_unknown_keyword_is_refused() -> None:
    """THE FIX. With `**_` in the signature this returned a successful fit, which is how a typo becomes a silent
    success."""

    with pytest.raises(TypeError):
        _model().fit(bogus=1)


def test_the_misspelling_of_a_real_option_is_refused() -> None:
    """The realistic case: `covtype=` instead of `cov_type=` must not be swallowed either."""

    with pytest.raises(TypeError):
        _model().fit(covtype="robust")


def test_eform_is_accepted() -> None:
    """Stata's `xtreg` accepts the generic `eform` display option; a refusal would reject a command it runs."""

    assert _model().fit(eform=True) is not None


def test_eform_changes_nothing() -> None:
    """The identity link has no ratio interpretation, so `eform` must not alter the table."""

    model = _model()
    assert model.fit(eform=True).summary() == model.fit().summary()


def test_the_estimates_are_unchanged_by_the_signature_edit() -> None:
    """The fixture guard: replacing `**_` must not disturb what the estimator computes."""

    params = np.asarray(_model().fit().params, dtype=float)
    assert float(params[0]) == pytest.approx(1.071089, abs=1e-6)
    assert float(params[1]) == pytest.approx(0.531689, abs=1e-6)


def test_irr_is_not_invented() -> None:
    """`xtreg` has no `irr` option -- that spelling belongs to the count models. Offering it here would invent an
    option the reference does not have."""

    with pytest.raises(TypeError):
        _model().fit(irr=True)


def test_the_documented_keywords_still_work() -> None:
    """A guard against the replacement being too strict: every real option must survive."""

    model = _model()
    assert model.fit(cov_type="robust") is not None
    assert model.fit(level=90) is not None
    assert model.fit(maxiter=50) is not None
