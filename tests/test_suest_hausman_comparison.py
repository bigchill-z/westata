"""``suest`` results can be compared by ``hausman``: the missing ``nobs`` alias, and why ``equations()`` is refused.

Two things were wrong, and only the first could be fixed.

1. ``SuestResults`` HAD NO ``nobs``. ``hausman`` reads ``nobs`` on both sides to size its degrees of freedom, so
   ``hausman(consistent=suest(...), efficient=suest(...))`` raised

       AttributeError: 'SuestResults' object has no attribute 'nobs'

   BEFORE reaching any statistics. The quantity was already there under ``n_observations``; the alias is now
   present, and a multi-equation comparison works:

       stat 1.638351   df 5   p 0.896573

   with the coefficients matched by name across ``model1:``/``model2:`` prefixes.

2. ``equations(#c:#e)`` IS REFUSED, DELIBERATELY AND WITH A REASON. ``hausman.sthlp`` documents it as pairing the
   #c-th equation of the always-consistent model with the #e-th of the efficient one -- ``equations(1:1)``,
   ``equations(1:1, 2:2)``, ``equations(1:2)``. It only has meaning when BOTH sides are multi-equation fits, and
   MEASURED on StataNow 19.5 that combination is unreachable:

       hausman c1 eff, equations(1:1)   ->  r(198) hausman cannot be used with vce(robust)

   because every ``suest`` result carries a robust VCE and ``hausman`` refuses those outright. Accepting the
   argument and ignoring it would repeat the defect this project has recorded four times -- an option that is
   accepted and does nothing -- so it raises instead, and the message says why.

EQUATION MATCHING BY NAME IS WHAT STATA DOES WHEN ``equations()`` IS OMITTED, and that is what this implementation
does; the test pins the working default so the refusal cannot be mistaken for the whole feature being absent.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _frames():
    rng = np.random.default_rng(4401)
    n = 300
    x = rng.normal(size=n)
    w = rng.normal(size=n)
    z = rng.normal(size=n)
    y1 = 1.0 + 0.5 * x + 0.3 * w + rng.normal(size=n)
    y2 = 2.0 - 0.4 * x + rng.normal(size=n)
    return pd.DataFrame({"y1": y1, "y2": y2, "x": x, "w": w, "z": z})


def _pair():
    frame = _frames()
    efficient = ws.suest(
        [
            ws.Regress.from_formula("y1 ~ x + w", frame).fit(),
            ws.Regress.from_formula("y2 ~ x", frame).fit(),
        ]
    )
    consistent = ws.suest(
        [
            ws.IV2SLS.from_formula("y1 ~ w + [x ~ z]", frame).fit(),
            ws.IV2SLS.from_formula("y2 ~ [x ~ z]", frame).fit(),
        ]
    )
    return consistent, efficient


def test_suest_results_report_nobs() -> None:
    """THE FIX. `hausman` reads this attribute on both sides before computing anything."""

    _, efficient = _pair()
    assert int(efficient.nobs) == 300


def test_nobs_agrees_with_n_observations() -> None:
    """The alias must not invent a different number."""

    _, efficient = _pair()
    assert int(efficient.nobs) == int(efficient.n_observations)


def test_a_multi_equation_comparison_runs() -> None:
    """Before the alias this raised AttributeError, so the multi-equation form was unreachable even though every
    input was valid."""

    consistent, efficient = _pair()
    assert ws.hausman(consistent, efficient) is not None


def test_the_multi_equation_statistic_is_well_formed() -> None:
    consistent, efficient = _pair()
    result = ws.hausman(consistent, efficient)
    assert float(result.statistic) == pytest.approx(1.638351, abs=1e-5)
    assert float(result.df) == 5.0
    assert 0.0 <= float(result.pvalue) <= 1.0


def test_the_coefficients_carry_their_equation_prefix() -> None:
    """Equation matching is by NAME, which is what Stata does when `equations()` is omitted."""

    consistent, efficient = _pair()
    names = [str(name) for name in ws.hausman(consistent, efficient).names]
    assert any(name.startswith("model1:") for name in names)
    assert any(name.startswith("model2:") for name in names)


def test_equations_is_refused_with_a_reason() -> None:
    """NOT silently accepted: an option that is accepted and ignored is the defect this project has recorded four
    times. MEASURED: Stata itself cannot reach the combination, because every `suest` result carries a robust VCE
    and `hausman` refuses those with r(198)."""

    consistent, efficient = _pair()
    with pytest.raises(ValueError, match="equations"):
        ws.hausman(consistent, efficient, equations="1:1")


def test_the_refusal_explains_the_measured_blocker() -> None:
    consistent, efficient = _pair()
    with pytest.raises(ValueError) as captured:
        ws.hausman(consistent, efficient, equations="1:1")
    message = str(captured.value)
    assert "vce(robust)" in message or "robust VCE" in message


def test_omitting_equations_still_matches_by_name() -> None:
    """The default must keep working: the refusal concerns the EXPLICIT pairing only."""

    consistent, efficient = _pair()
    assert ws.hausman(consistent, efficient, equations=None) is not None
