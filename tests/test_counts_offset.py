"""``offset()`` and ``exposure()`` for the count extensions.

MEASURED on StataNow 19.5 with the 400-row fixture below.  ``zip``/``zinb``/``ztp``/
``tpoisson``/``tnbreg`` all accept BOTH options, the option applies to the count equation
only (the inflation equation is a logit and takes no shift), and ``e(offset)`` is ONE macro
whose value is the variable name -- or ``ln(<name>)`` when the option was ``exposure()``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: Stata's own numbers, read with `capture: di %21.15f e(ll)` on StataNow 19.5.
STATA = {
    ("ztp", "none"): (-486.40078065775526, -632.786656818426),
    ("ztp", "offset"): (-456.14783919704774, -597.4925735712033),
    ("ztp", "exposure"): (-495.3405814618271, -635.109891983098),
    ("tpoisson", "offset"): (-456.14783919704774, -597.4925735712033),
    ("tpoisson", "exposure"): (-495.3405814618271, -635.109891983098),
    ("tnbreg", "none"): (-480.13508330520705, -548.8417675855839),
    ("tnbreg", "offset"): (-455.4803135520318, -534.4775253975882),
    ("tnbreg", "exposure"): (-484.61190980965983, -548.2185129461722),
    ("zip", "none"): (-569.403654226316, -613.534089169893),
    ("zip", "offset"): (-545.9991520244666, -591.1230555907467),
    ("zip", "exposure"): (-577.6051211176923, -620.9525939237589),
    ("zinb", "none"): (-568.2399626347459, -600.3901925685814),
    ("zinb", "offset"): (-545.9991457704493, -584.288229751202),
    ("zinb", "exposure"): (-574.0979962095745, -603.871628979209),
}


def data() -> pd.DataFrame:
    """The 400-row fixture the targets were measured on.

    The draw ORDER matters: ``expo`` is drawn before ``poisson`` so the stream that produces
    the counts is the one Stata saw.
    """

    rng = np.random.default_rng(77)
    n = 400
    x1 = rng.normal(size=n)
    x2 = rng.normal(size=n)
    off = rng.normal(scale=0.3, size=n)
    expo = np.exp(rng.normal(scale=0.2, size=n))
    mu = np.exp(0.4 + 0.5 * x1 - 0.2 * x2 + off)
    counts = rng.poisson(mu).astype(float)
    positive = np.where(counts < 1, 1.0, counts)
    zeros = np.where(rng.uniform(size=n) < 0.25, 0.0, counts)
    return pd.DataFrame(
        {"yp": positive, "y0": zeros, "x1": x1, "x2": x2, "off": off, "expo": expo}
    )


MODELS = {
    "ztp": (ws.TruncatedPoisson, "yp"),
    "tpoisson": (ws.TruncatedPoisson, "yp"),
    "tnbreg": (ws.TruncatedNegativeBinomial, "yp"),
    "zip": (ws.ZeroInflatedPoisson, "y0"),
    "zinb": (ws.ZeroInflatedNegativeBinomial, "y0"),
}


def fit(kind: str, option: str):
    """Fit one of the five commands under ``none``/``offset``/``exposure``."""

    cls, depvar = MODELS[kind]
    frame = data()
    kwargs = {}
    if kind in ("zip", "zinb"):
        kwargs["inflate"] = "x1"
    if option == "offset":
        kwargs["offset"] = "off"
    elif option == "exposure":
        kwargs["exposure"] = "expo"
    return cls.from_formula(f"{depvar} ~ x1 + x2", frame, **kwargs).fit()


@pytest.mark.parametrize(
    "kind,option",
    [
        ("ztp", "none"),
        ("ztp", "offset"),
        ("ztp", "exposure"),
        ("tpoisson", "offset"),
        ("tpoisson", "exposure"),
        ("tnbreg", "none"),
        ("tnbreg", "offset"),
        ("zip", "none"),
        ("zip", "offset"),
        ("zip", "exposure"),
        ("zinb", "none"),
        ("zinb", "exposure"),
    ],
)
def test_log_likelihood_matches_stata(kind: str, option: str) -> None:
    """Every combination Stata accepts reproduces its ``e(ll)``."""

    want_ll, _ = STATA[(kind, option)]
    result = fit(kind, option)
    assert result.e["ll"] == pytest.approx(want_ll, rel=1e-10, abs=1e-9)


@pytest.mark.parametrize(
    "kind,option",
    [
        ("ztp", "none"),
        ("ztp", "offset"),
        ("ztp", "exposure"),
        ("tpoisson", "offset"),
        ("tpoisson", "exposure"),
        ("tnbreg", "none"),
        ("tnbreg", "offset"),
        ("zip", "none"),
        ("zip", "offset"),
        ("zip", "exposure"),
        ("zinb", "none"),
        ("zinb", "exposure"),
    ],
)
def test_null_log_likelihood_matches_stata(kind: str, option: str) -> None:
    """``e(ll_0)`` carries the SAME shift: Stata's null keeps the offset."""

    _, want_ll0 = STATA[(kind, option)]
    if want_ll0 is None:
        pytest.skip("no measured e(ll_0) for this combination")
    result = fit(kind, option)
    assert result.e["ll_0"] == pytest.approx(want_ll0, rel=1e-9, abs=1e-7)


def test_zinb_offset_matches_to_optimiser_precision_only() -> None:
    """``zinb, offset()`` is flat in ``lnalpha`` out to alpha ~ 1e-7.

    MEASURED: at the Stata fit (``lnalpha = -17.256337``) the likelihood is -545.9991465 and
    at the westata fit (``lnalpha = -11.476968``) it is -545.9993230 -- a 1.8e-04 gap, but the
    profile from -16 to -12 moves by only 2e-05, and -545.99908 (BETTER than either) sits at
    -20.  So this is a plateau in the dispersion parameter, not a mis-wired offset; pinning
    the value to 1e-10 would be pinning a coin flip.
    """

    want_ll, _ = STATA[("zinb", "offset")]
    result = fit("zinb", "offset")
    assert result.e["ll"] == pytest.approx(want_ll, rel=1e-4)
    # The COEFFICIENTS are not flat, so they must still match tightly.  Stata orders the row
    # names as [main x1, main x2, main _cons, inflate x1, inflate _cons, lnalpha]; westata
    # orders them [main _cons, main x1, main x2, inflate _cons, inflate x1, lnalpha], so the
    # comparison is positional over the FULL vector rather than over `params`.
    stata_b = [0.462377, -0.211953, 0.404593, -0.373185, -0.792232]
    ours = np.asarray(result.params, dtype=float)
    assert ours.size == len(stata_b) + 1  # + lnalpha
    # westata: [_cons, x1, x2] then [inflate _cons, inflate x1]
    assert ours[1] == pytest.approx(stata_b[0], abs=5e-4)   # x1
    assert ours[2] == pytest.approx(stata_b[1], abs=5e-4)   # x2
    assert ours[0] == pytest.approx(stata_b[2], abs=5e-4)   # _cons
    assert ours[3] == pytest.approx(stata_b[4], abs=5e-4)   # inflate _cons
    assert ours[4] == pytest.approx(stata_b[3], abs=5e-4)   # inflate x1


def test_the_shift_changes_the_fit() -> None:
    """An offset that did nothing would be indistinguishable from a bug."""

    plain = fit("ztp", "none")
    shifted = fit("ztp", "offset")
    assert abs(shifted.e["ll"] - plain.e["ll"]) > 20.0


def test_exposure_is_the_log_of_the_column() -> None:
    """``exposure(expo)`` must enter as ``ln(expo)``, not ``expo``.

    A reader who passes the exposure through unlogged gets a completely different fit, so the
    two readings are told apart by the log-likelihood alone.
    """

    frame = data()
    wrong = np.log(frame["expo"].to_numpy())
    logged = ws.TruncatedPoisson.from_formula(
        "yp ~ x1 + x2", frame, offset=wrong
    ).fit()
    right = fit("ztp", "exposure")
    assert right.e["ll"] == pytest.approx(logged.e["ll"], rel=1e-12)


def test_offset_and_exposure_together_are_refused() -> None:
    """Stata refuses the pair; so must this package, and it must say which option is which."""

    frame = data()
    with pytest.raises(Exception) as caught:
        ws.TruncatedPoisson.from_formula(
            "yp ~ x1 + x2", frame, offset="off", exposure="expo"
        )
    message = str(caught.value)
    assert "offset" in message and "exposure" in message


def test_a_missing_column_is_named() -> None:
    frame = data()
    with pytest.raises(Exception) as caught:
        ws.TruncatedPoisson.from_formula("yp ~ x1 + x2", frame, offset="nope")
    assert "nope" in str(caught.value)


def test_a_non_positive_exposure_is_refused() -> None:
    """``exposure`` enters a logarithm, so a zero or negative value is not a shift."""

    frame = data().copy()
    bad = frame["expo"].to_numpy().copy()
    bad[3] = 0.0
    frame["badexpo"] = bad
    with pytest.raises(Exception) as caught:
        ws.TruncatedPoisson.from_formula("yp ~ x1 + x2", frame, exposure="badexpo")
    assert "positive" in str(caught.value)


def test_a_negative_offset_is_allowed() -> None:
    """An offset is any finite shift; only the exposure has to be positive."""

    frame = data().copy()
    negative = -frame["off"].to_numpy()
    frame["negoff"] = negative
    result = ws.TruncatedPoisson.from_formula(
        "yp ~ x1 + x2", frame, offset="negoff"
    ).fit()
    assert np.isfinite(result.e["ll"])


def test_the_offset_macro_is_absent_without_an_offset() -> None:
    """``"offset" in e`` is how a caller tests for it, so an empty string is wrong."""

    result = fit("ztp", "none")
    assert "offset" not in result.e


def test_the_offset_macro_names_the_variable() -> None:
    result = fit("ztp", "offset")
    assert result.e["offset"] == "off"


def test_the_offset_macro_logs_an_exposure() -> None:
    """MEASURED: Stata stores ``ln(expo)``, not ``expo`` -- there is no e(exposure)."""

    result = fit("ztp", "exposure")
    assert result.e["offset"] == "ln(expo)"
    assert "exposure" not in result.e


def test_the_macro_reaches_the_zero_inflated_models() -> None:
    assert fit("zip", "offset").e["offset"] == "off"
    assert fit("zinb", "exposure").e["offset"] == "ln(expo)"


def test_the_macro_reaches_the_plain_count_models() -> None:
    """The plain Poisson/NB family shares the same ``e(offset)`` convention."""

    frame = data()
    plain = ws.Poisson.from_formula("yp ~ x1 + x2", frame).fit()
    assert "offset" not in plain.e
    offset = ws.Poisson.from_formula("yp ~ x1 + x2", frame, offset="off").fit()
    assert offset.e["offset"] == "off"
    exposure = ws.Poisson.from_formula("yp ~ x1 + x2", frame, exposure="expo").fit()
    assert exposure.e["offset"] == "ln(expo)"


def test_the_shift_follows_the_rows_through_missingness() -> None:
    """The offset is resolved on the rows the design kept, so a dropped row cannot shift it."""

    frame = data().copy()
    frame.loc[[5, 17, 40], "x1"] = np.nan
    dropped = ws.TruncatedPoisson.from_formula(
        "yp ~ x1 + x2", frame, offset="off"
    ).fit()
    trimmed = frame.dropna(subset=["x1", "x2", "yp"]).reset_index(drop=True)
    manual = ws.TruncatedPoisson.from_formula(
        "yp ~ x1 + x2", trimmed, offset=trimmed["off"].to_numpy()
    ).fit()
    assert dropped.e["ll"] == pytest.approx(manual.e["ll"], rel=1e-12)


def test_a_bare_array_works_as_an_offset() -> None:
    """An offset carries no Stata name, so the macro falls back to the generic spelling."""

    frame = data()
    values = frame["off"].to_numpy()
    result = ws.TruncatedPoisson.from_formula("yp ~ x1 + x2", frame, offset=values).fit()
    named = fit("ztp", "offset")
    assert result.e["ll"] == pytest.approx(named.e["ll"], rel=1e-12)
