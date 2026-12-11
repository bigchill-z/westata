"""All three kernels must reproduce Stata's rdrobust on the senate data.

`kernel(epanechnikov)` was not implemented at all, and `kernel(uniform)` returned plain 0/1 weights
with no /h factor and no 1/2 constant. Both defects were invisible in `tau` (which divides by the
weights) but showed in `e(se_tau_rb)`, whose Q_q enters the weights as a PRODUCT.
"""

from __future__ import annotations

import pathlib

import pandas as pd
import pytest

import westata as ws

FIXTURE = pathlib.Path(
    r"D:\DeskBox\文件夹\计量经济学\python实现\data\rdrobust_senate.dta"
)

needs_fixture = pytest.mark.skipif(not FIXTURE.exists(), reason="senate data not available")

# `rdrobust vote margin, kernel(K) all`, read from e() at full precision.
STATA = {
    "triangular": dict(
        h=17.75439729605256, b=28.02808717861481, tau=7.41413082294910,
        se=1.45871602167763, tau_bc=7.50650248353072, se_rb=1.74125841386850,
    ),
    "uniform": dict(
        h=11.59686741586636, b=22.94418395541365, tau=7.20247498071322,
        se=1.61289145822028, tau_bc=7.59347288846573, se_rb=1.85210831338565,
    ),
    "epanechnikov": dict(
        h=16.10438553630404, b=26.71089391634379, tau=7.23883269143687,
        se=1.48688305315647, tau_bc=7.30035788815873, se_rb=1.76818414804389,
    ),
}


@needs_fixture
@pytest.mark.parametrize("kernel", sorted(STATA))
def test_every_kernel_matches_stata_on_all_six_quantities(kernel: str) -> None:
    """h, b, tau, se, tau_bc and se_tau_rb, each to 1e-11 relative."""

    frame = pd.read_stata(FIXTURE)
    target = STATA[kernel]
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, kernel=kernel
    ).fit()
    assert result.bandwidth == pytest.approx(target["h"], rel=1e-11)
    assert result.bias_bandwidth == pytest.approx(target["b"], rel=1e-11)
    assert result.tau == pytest.approx(target["tau"], rel=1e-11)
    assert result.se == pytest.approx(target["se"], rel=1e-11)
    assert result.tau_bc == pytest.approx(target["tau_bc"], rel=1e-11)
    # this is the one the /h and the kernel constant control
    assert result.se_tau_rb == pytest.approx(target["se_rb"], rel=1e-11)


@needs_fixture
def test_the_three_kernels_give_three_different_fits() -> None:
    """If a kernel silently fell back to triangular, two of these would coincide."""

    frame = pd.read_stata(FIXTURE)
    results = {
        kernel: ws.RDRobust(
            frame["vote"], frame["margin"], cutoff=0.0, order=1, kernel=kernel
        ).fit()
        for kernel in STATA
    }
    bandwidths = [result.bandwidth for result in results.values()]
    assert len(set(round(value, 9) for value in bandwidths)) == 3


@needs_fixture
@pytest.mark.parametrize(
    "kernel,label",
    [("triangular", "Triangular"), ("uniform", "Uniform"), ("epanechnikov", "Epanechnikov")],
)
def test_the_printed_label_names_the_kernel(kernel: str, label: str) -> None:
    frame = pd.read_stata(FIXTURE)
    result = ws.RDRobust(
        frame["vote"], frame["margin"], cutoff=0.0, order=1, kernel=kernel
    ).fit()
    line = next(line for line in str(result).splitlines() if "Kernel" in line)
    assert line.split("Kernel")[1].strip().lstrip("=").strip() == label
