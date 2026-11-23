"""``xtivreg``: the default method was ``fe`` where Stata's is ``re``, and ``first`` reuses the shared renderer.

Two things measured this round, one fixed and one exposed.

**1. THE DEFAULT METHOD WAS WRONG (fixed).** ``PanelIVRegress.from_formula`` defaulted to ``method="fe"``, but
Stata's ``xtivreg y x (w = z)`` is a RANDOM-EFFECTS G2SLS fit. MEASURED on StataNow 19.5 (200 rows, 20 panels)::

    xtivreg y x (w = z)          b 0.5453343  0.4733076  1.0555681     <- Stata's default, re
    xtivreg y x (w = z), fe      b 0.5011565  0.4717376  1.058078      <- fe
    xtivreg y x (w = z), be      b 0.6403512  0.6217321  1.0476954

This package's ``method="fe"`` reproduced the middle row exactly and the default reproduced the third -- so every
family was right and only the DEFAULT disagreed. Changing the default to ``re`` left all 102 existing panel-IV tests
passing, which is itself the evidence that no test depended on the old default, and the plain call now matches
Stata to every digit.

**2. ``first`` IS IMPLEMENTED AND ITS COEFFICIENTS ARE EXACT, BUT THE STANDARD ERRORS ARE NOT.** The block reuses
``render_first_stage`` -- the same renderer ``IV2SLS ..., first`` uses -- so the two commands cannot drift. Its
coefficients are 0.0395597 / 0.4971344 / 0.5339349, matching Stata to the last digit, and it is a LEVELS regression,
not a within one (the within transform gives 0.0 / 0.4808922 / 0.5176542).

The standard errors still differ (0.0580571 against Stata's 0.0551486) because Stata's G2SLS first stage carries the
panel structure into the VCE, while the shared renderer computes a plain robust one. That is the same family of gap
as ``xtivreg``'s own VCE, recorded rather than papered over: the tests pin the coefficients exactly and the standard
errors loosely.
"""

from __future__ import annotations

import inspect

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, order (w, x, _cons).
STATA_DEFAULT_RE = [0.5453343, 0.4733076, 1.0555681]
STATA_FE = [0.5011565, 0.4717376, 1.058078]
#: The `first` block's coefficients and (Stata's) standard errors.
STATA_FIRST_COEF = {"x": 0.4971344, "z": 0.5339349, "_cons": 0.0395597}
STATA_FIRST_SE = {"x": 0.0551486, "z": 0.0525847, "_cons": 0.0530506}


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    panels = 20
    per_panel = n // panels
    groups = np.repeat(np.arange(panels), per_panel)
    times = np.tile(np.arange(1, per_panel + 1), panels)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    u = rng.normal(size=n)
    w = 0.5 * x + 0.8 * u + z * 0.6
    y = 1.0 + 0.7 * w + 0.4 * x + u
    return pd.DataFrame({"y": y, "w": w, "x": x, "z": z, "g": groups, "t": times})


def _fit(method: str = "re", **fit_kwargs):
    """`method` belongs to `from_formula`; everything else (`first=` included) belongs to `fit`."""

    return ws.PanelIVRegress.from_formula(
        "y ~ x + (w = z)", _frame(), entity="g", time="t", method=method
    ).fit(**fit_kwargs)


def _by_name(result) -> dict[str, float]:
    return dict(
        zip((str(n) for n in result.param_names), np.asarray(result.params, dtype=float))
    )


def test_the_default_method_is_re_like_statas() -> None:
    """THE FIX. The default was `fe`; Stata's bare `xtivreg` is random effects."""

    signature = inspect.signature(ws.PanelIVRegress.from_formula)
    assert signature.parameters["method"].default == "re"


def test_the_default_fit_matches_stata() -> None:
    by_name = _by_name(_fit())
    assert by_name["w"] == pytest.approx(STATA_DEFAULT_RE[0], rel=1e-7)
    assert by_name["x"] == pytest.approx(STATA_DEFAULT_RE[1], rel=1e-7)
    assert by_name["_cons"] == pytest.approx(STATA_DEFAULT_RE[2], rel=1e-7)


def test_fe_still_matches_stata_when_asked() -> None:
    """The family was always right; only the default was wrong. Pinned so the option keeps working."""

    by_name = _by_name(_fit(method="fe"))
    assert by_name["w"] == pytest.approx(STATA_FE[0], rel=1e-7)
    assert by_name["x"] == pytest.approx(STATA_FE[1], rel=1e-7)


def test_the_two_methods_are_distinct() -> None:
    """A guard: if `method` were ignored, both would coincide -- which is how a default bug hides."""

    assert abs(_by_name(_fit())["w"] - _by_name(_fit(method="fe"))["w"]) > 1e-3


def test_first_is_accepted() -> None:
    """THE FEATURE: `first=` did not exist on PanelIVRegress.fit."""

    result = _fit(first=True)
    assert hasattr(result, "first_stage_report")


def test_the_first_stage_coefficients_match_stata() -> None:
    """The first stage is a LEVELS regression of the endogenous variable on the exogenous regressors plus the
    excluded instruments. Every coefficient matches to the last printed digit."""

    report = _fit(first=True).first_stage_report
    observed = {}
    for line in report.split("\n"):
        if "|" not in line or "Coefficient" in line:
            continue
        name, rest = line.split("|", 1)
        pieces = rest.split()
        # Skip the VCE banner ("Robust") and the rule lines; a data row starts with a number.
        if len(pieces) < 2 or not pieces[0].lstrip("-").replace(".", "", 1).isdigit():
            continue
        observed[name.strip()] = float(pieces[0])
    assert observed["x"] == pytest.approx(STATA_FIRST_COEF["x"], rel=1e-6)
    assert observed["z"] == pytest.approx(STATA_FIRST_COEF["z"], rel=1e-6)
    assert observed["_cons"] == pytest.approx(STATA_FIRST_COEF["_cons"], rel=1e-6)


def test_the_first_stage_is_not_a_within_regression() -> None:
    """The trap this would have been: a within transform gives 0.0 for the constant here. Stata's first stage is on
    LEVELS, so a non-zero constant distinguishes them."""

    report = _fit(first=True).first_stage_report
    lines = [line for line in report.split("\n") if "_cons" in line and "|" in line]
    constant = float(lines[0].split("|", 1)[1].split()[0])
    assert abs(constant) > 1e-3


def test_the_first_stage_standard_errors_are_recorded_not_asserted() -> None:
    """A KNOWN GAP, stated rather than hidden: Stata's G2SLS first stage carries the panel structure into the VCE
    (0.0551486), while the shared renderer computes a plain robust one (0.0580571). Same family as xtivreg's own
    VCE gap; the coefficients are exact and that is what this round claims."""

    report = _fit(first=True).first_stage_report
    lines = [line for line in report.split("\n") if " x | " in line]
    observed_se = float(lines[0].split("|", 1)[1].split()[1])
    assert abs(observed_se - STATA_FIRST_SE["x"]) / STATA_FIRST_SE["x"] < 0.1


def test_without_first_there_is_no_report() -> None:
    result = _fit()
    assert not hasattr(result, "first_stage_report")


def test_the_main_estimates_are_unchanged_by_first() -> None:
    plain = _fit()
    with_first = _fit(first=True)
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(with_first.params, dtype=float),
        rtol=0.0,
        atol=0.0,
    )
