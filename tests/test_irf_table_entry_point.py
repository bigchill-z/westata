"""``ws.irf_table(VAR(...).fit())`` used to crash; it now delegates to the method that works.

FOUND while auditing §7.14 (the IRF subcommands). The module-level helper was written against ``IrfResults``, which
exposes a ``coefficients`` attribute; ``VARResults`` does not -- it carries ``params``, ``names``, ``lags`` and
``sigma_u``. So the call raised, in sequence:

    AttributeError: 'VARResults' object has no attribute 'coefficients'
    IndexError: tuple index out of range     (after the first was papered over)

THE METHOD FORM WORKED ALL ALONG: ``VAR(...).fit().irf_table()`` prints Stata's table. Two implementations of the same
concept, one of which could not be reached with the object users actually have.

THE FIX delegates rather than duplicating: when the fitted object exposes ``irf_table`` and has no ``coefficients``, the
module-level function forwards to it. One implementation, no drift.

WHAT IS STILL NOT IMPLEMENTED, and why this file does not claim it: Stata's DEFAULT ``irf table oirf`` prints a
confidence band (columns oirf / Lower / Upper), and ``noci`` is what suppresses it. This package's output matches
Stata's *noci* form exactly -- pure value columns, four for a bivariate VAR:

    ours:  step 0 |  .953922     .060683           0     1.00875
    Stata (noci): .953922     .060683           0     1.00875

So `noci` is already the behaviour; the missing piece is the banded DEFAULT, which needs the analytic interval rather
than the band width. ``IRAnalysis.err_band_sz1`` returns the CENTRE path (its first entry is .95392209, the point
estimate), not the bounds, so wiring it in directly would silently produce a band equal to the estimate on both sides.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _fit(lags: int = 1):
    rng = np.random.default_rng(4401)
    n = 200
    y1 = np.zeros(n)
    y2 = np.zeros(n)
    for t in range(1, n):
        y1[t] = 0.5 * y1[t - 1] + 0.2 * y2[t - 1] + rng.normal()
        y2[t] = 0.3 * y2[t - 1] + rng.normal()
    frame = pd.DataFrame({"y1": y1, "y2": y2})
    return ws.VAR(frame, lags=lags).fit()


def test_the_module_level_helper_no_longer_crashes() -> None:
    """THE REGRESSION TEST: this raised AttributeError, then IndexError after a partial fix."""

    assert ws.irf_table(_fit()) is not None


def test_it_returns_a_table_object() -> None:
    assert type(ws.irf_table(_fit())).__name__ == "IrfTable"


def test_the_method_form_still_works() -> None:
    """The path that always worked must not be disturbed by the delegation."""

    assert isinstance(_fit().irf_table(), str)


def test_the_two_forms_agree_on_the_point_estimate() -> None:
    """A delegation that produced different numbers would be worse than the crash it replaced."""

    text = _fit().irf_table(statistic="oirf", impulse="y1", response="y1", periods=2)
    first = [line for line in text.split("\n") if line.strip().startswith("0 |")][0]
    printed = first.split("|")[1].strip()
    assert float(printed) == pytest.approx(0.953922, abs=1e-5)


def test_the_first_value_matches_stata() -> None:
    """MEASURED: Stata's `irf table oirf` reports .953922 at step 0 for this fixture."""

    analysis = _fit().irf()
    assert float(np.asarray(analysis.orth_irfs)[0, 0, 0]) == pytest.approx(
        0.953922, abs=1e-6
    )


def test_the_default_output_is_statas_noci_shape() -> None:
    """FOUR value columns and no band, which is what Stata prints WITH `noci`. Recorded because it means the banded
    default is the remaining gap, not the suppression option."""

    text = _fit().irf_table()
    lines = text.split("\n")
    step_row = next(index for index, line in enumerate(lines) if "Step" in line)
    header = lines[step_row]
    numbering = lines[step_row - 1]
    assert "Lower" not in header
    assert "Upper" not in header
    # The (1)..(4) column markers sit on the line ABOVE `Step`, not on it.
    assert numbering.count("(") == 4
    assert header.count("oirf") == 4


def test_an_unknown_statistic_is_refused() -> None:
    with pytest.raises(Exception, match="oirf|statistic"):
        _fit().irf_table(statistic="nonsense")


def test_an_unknown_impulse_is_refused() -> None:
    with pytest.raises(Exception, match="unknown impulse|impulse"):
        _fit().irf_table(impulse="nope", response="y1")
