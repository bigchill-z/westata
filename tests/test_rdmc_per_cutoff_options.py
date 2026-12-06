"""Per-cutoff bandwidth (`hvar()`), which is the real shape of Stata's `*var` options.

Stata's `*var` options take a VARIABLE whose non-missing length must EQUAL the number of cutoffs --
rdmcplot.ado 68-97 does `count if var != .` then `if n != n_cutoffs { di "length of nbins should equal number
of cutoffs"; exit 125 }`. So the unit is the CUTOFF, not the observation, and the natural Python shape is a
list of length len(cutoffs).

This is what `bandwidth=[h1, h2]` accepts. MEASURED on StataNow 19.5, rdmc_fixture.dta, two cutoffs:

    cutoff -0.5  h 0.04087047366353  b 0.07232884200745  tau_bc -11.08466086849260
    cutoff +0.5  h 0.04050241001602  b 0.07567282409731  tau_bc   0.48048276087311

and feeding those four numbers to `rdmc(..., bandwidth=[...], bias_bandwidth=[...])` reproduces Stata's
e(b) row exactly: -11.084661  0.48048276.
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
import pytest

import westata as ws

FIXTURE = r"C:\Users\zjl\psmprobe\rdmc_fixture.dta"

needs_fixture = pytest.mark.skipif(
    not os.path.exists(FIXTURE), reason="multi-cutoff fixture not available"
)


def _data():
    frame = pd.read_stata(FIXTURE).dropna(subset=["cvar"])
    return (
        frame["y"].to_numpy(float),
        frame["x"].to_numpy(float),
        frame["cvar"].to_numpy(float),
    )


@needs_fixture
def test_per_cutoff_bandwidths_reproduce_stata_eb_exactly() -> None:
    """The four measured bandwidths give Stata's e(b) row to every printed digit."""

    y, x, cvar = _data()
    result = ws.rdmc(
        y,
        x,
        cvar,
        bandwidth=[0.04087047366353, 0.04050241001602],
        bias_bandwidth=[0.07232884200745, 0.07567282409731],
    )

    # Stata's e(b) default row: -11.084661  .48048276
    assert result.estimates[0] == pytest.approx(-11.08466086849260, abs=1e-10)
    assert result.estimates[1] == pytest.approx(0.48048276087311, abs=1e-10)


@needs_fixture
def test_per_cutoff_bandwidths_actually_differ_per_cutoff() -> None:
    """A list that were applied to every cutoff would give the SAME estimate at both cutoffs."""

    y, x, cvar = _data()
    shared = ws.rdmc(y, x, cvar, bandwidth=[0.05, 0.05], bias_bandwidth=[0.09, 0.09])
    distinct = ws.rdmc(y, x, cvar, bandwidth=[0.04, 0.06], bias_bandwidth=[0.09, 0.09])

    assert distinct.estimates[0] != pytest.approx(distinct.estimates[1], abs=1e-6)
    assert shared.estimates[0] != pytest.approx(distinct.estimates[0], abs=1e-6), (
        "the first cutoff's bandwidth must be the one used for the first cutoff"
    )


@needs_fixture
def test_a_short_bandwidth_list_is_refused_the_way_stata_refuses_it() -> None:
    """rdmcplot.ado 76-79: length must equal the cutoff count, else exit 125.

    Silently reusing one value would be worse than an error: the caller would get estimates that look
    fine and belong to a different bandwidth.
    """

    y, x, cvar = _data()
    with pytest.raises(ValueError, match="one value per cutoff"):
        ws.rdmc(y, x, cvar, bandwidth=[0.05, 0.06, 0.07])


@needs_fixture
def test_an_explicit_bandwidth_without_a_bias_bandwidth_is_refused_with_the_reason() -> None:
    """With `bandwidth` given, no selector runs, so no `b` exists and tau_bc cannot be formed.

    Falling back silently to tau_cl would report the uncorrected estimate under the default's name. The
    error must name both remedies.
    """

    y, x, cvar = _data()
    with pytest.raises(Exception) as caught:
        ws.rdmc(y, x, cvar, bandwidth=[0.05, 0.06])

    message = str(caught.value)
    assert "bias_bandwidth" in message, "the direct remedy must be named"
    assert "conventional=True" in message, "the alternative must be named"
