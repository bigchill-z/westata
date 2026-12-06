"""Every declared default in the RD ados, checked against the implementation.

Four default-value errors were found in the RD work, all from one cause: the algorithm was read from
the BODY of each .ado and the `syntax` line's declared defaults were never read. The body shows the
formula, which is true for every parameter value; the defaults live only on the `syntax` line, which
sits near the top of the file and is easy to skip.

This file makes that comparison mechanical. Each entry cites the ado and the option as declared, so a
reader can check the transcription rather than trust it.

Note the Stata->westata name mapping is explicit. Matching by name would produce false gaps (`p` is
`order` here, `q` is `bias_order`) and, worse, could hide a real one behind a naming difference.
"""

from __future__ import annotations

import inspect

import pytest

import westata as ws

#: (command, Stata option as declared) -> (our parameter, Stata's declared default)
DECLARED = {
    # rdrobust.ado line 10:
    #   syntax anything [if] [in] [, c(real 0) ... deriv(real 0) p(string) q(real 0) h(string) b(string)
    #                            rho(real 0) ...]
    ("rdrobust", "c"): ("cutoff", 0.0),
    ("rdrobust", "p"): ("order", 1),
    ("rdrobust", "q"): ("bias_order", 0),          # 0 is a SENTINEL meaning p+1
    ("rdrobust", "kernel"): ("kernel", "triangular"),
    # rdbwselect.ado line 10: same prefix, plus deriv(real 0)
    ("rdbwselect", "c"): ("cutoff", 0.0),
    ("rdbwselect", "p"): ("order", 1),
    ("rdbwselect", "q"): ("bias_order", 0),
    ("rdbwselect", "deriv"): ("deriv", 0),
    ("rdbwselect", "kernel"): ("kernel", "triangular"),
    # rdplot.ado line 14: syntax anything [if] [in] [, c(real 0) p(integer 4) nbins(string) ...]
    ("rdplot", "c"): ("cutoff", 0.0),
    ("rdplot", "p"): ("order", 4),
    ("rdplot", "kernel"): ("kernel", "uniform"),
    # rddensity.ado line 12: p(integer 2) q(integer 0)
    ("rddensity", "c"): ("cutoff", 0.0),
    ("rddensity", "p"): ("order", 2),
    ("rddensity", "q"): ("test_order", None),       # 0 declared; None means "p+1" here
    ("rddensity", "kernel"): ("kernel", "triangular"),
    ("rddensity", "fitselect"): ("fitselect", "unrestricted"),
    # rdbwdensity.ado line 11: C(real 0) P(integer 2) KERnel(string) FITselect(string) VCE(string)
    ("rdbwdensity", "C"): ("cutoff", 0.0),
    ("rdbwdensity", "P"): ("order", 2),
    ("rdbwdensity", "KERnel"): ("kernel", "triangular"),
    ("rdbwdensity", "FITselect"): ("fitselect", "unrestricted"),
    ("rdbwdensity", "VCE"): ("vce", "jackknife"),
    # rdwinselect.ado: level(real .15) rdwreps(real 1000)
    ("rdwinselect", "level"): ("level", 0.15),
    ("rdwinselect", "reps"): ("reps", 1000),
}


@pytest.mark.parametrize(
    "command, option, parameter, stata_default",
    [
        (command, option, parameter, default)
        for (command, option), (parameter, default) in DECLARED.items()
    ],
)
def test_the_declared_default_is_what_we_default_to(
    command: str, option: str, parameter: str, stata_default: object
) -> None:
    """A wrong default means the "default path" a user runs is not the one Stata runs."""

    target = getattr(ws, command, None)
    if target is None:                                    # pragma: no cover - export check elsewhere
        pytest.skip(f"{command} is not exported")
    parameters = inspect.signature(target).parameters
    assert parameter in parameters, f"{command} has no {parameter}= (Stata's {option})"
    assert parameters[parameter].default == stata_default


def test_the_sentinel_orders_are_sentinels_not_literals() -> None:
    """`q(real 0)` means "use p+1", so the RESOLVED order must track p."""

    import numpy as np
    import pandas as pd

    fixture = r"C:\Users\zjl\psmprobe\rd_fixture.dta"
    try:
        frame = pd.read_stata(fixture)
    except Exception:                                     # pragma: no cover - fixture optional
        pytest.skip("fixture unavailable")
    y = frame["y"].to_numpy(float)
    x = frame["x"].to_numpy(float)

    from westata.estimators.rdrobust import RDRobust

    for order in (1, 2, 3):
        fitted = RDRobust(y, x, cutoff=0.0, order=order).fit()
        assert fitted.bias_order == order + 1, (
            f"p={order} must resolve q to {order + 1}; a hard-coded q would fail here"
        )


def test_rdbwdensity_bandwidth_is_clamped_by_regularize() -> None:
    """A bandwidth exactly equal to max|x| means the clamp is binding -- not that the fit succeeded.

    This is the trap that produced the bogus `0.9992244244` "exact" reference: that number is max|x|
    on the fixture, i.e. the regularize upper bound, and it was recorded as Stata's answer.
    """

    import numpy as np
    import pandas as pd

    fixture = r"C:\Users\zjl\psmprobe\rd_fixture.dta"
    try:
        frame = pd.read_stata(fixture)
    except Exception:                                     # pragma: no cover
        pytest.skip("fixture unavailable")
    x = frame["x"].to_numpy(float)
    span = float(np.max(np.abs(x)))

    from westata.estimators.rdbwdensity import rdbwdensity

    result = rdbwdensity(x, cutoff=0.0, order=2)
    for name in ("f_left", "f_right", "f_diff", "f_sum"):
        assert result[name]["bandwidth"] <= span + 1e-12
