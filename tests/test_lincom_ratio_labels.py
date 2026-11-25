"""lincom's ratio-label variants: or / irr / rr / hr / shr.

Audit 9.3 listed `hr/shr/irr/rr` label variants as missing. They work now.

MEASURED on StataNow 19.5 (`regress y x`, `lincom x` = .4821662):

    plain   Coefficient   .4821662
    eform   exp(b)        1.619579
    or      Odds ratio    1.619579
    irr     IRR           1.619579
    rr      RRR           1.619579
    hr      Haz. ratio    1.619579

EVERY RATIO VARIANT IS THE SAME EXPONENTIATION with a different header word -- the arithmetic does not change.
That is why this was plumbing rather than statistics: `LincomResults.eform_label` already accepted a string and
the summary layer already renders it as the column header, so the work was a label table, one keyword, and
passing the resolved word through.

`or_` carries a trailing underscore because `or` is a Python keyword; the label it produces is Stata's
`Odds ratio`.

The point estimate under `eform` was already exact before this round (1.6195788634461596), so these tests pin
the LABEL as well as the value -- a variant that reported the right number under the wrong heading would be a
silent misreport, which is the failure mode this project has recorded before.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

PLAIN = 0.4821662
RATIO = 1.619579

# NOTE `eform` is absent: with `eform` ALONE the summary decides the header from the MODEL, so a linear fit
# prints "exp(b)" while a logit prints "Odds ratio". Only an EXPLICIT ratio option pins the word, which is what
# this map records. Asserting "exp(b)" for `eform` here made a logit's eform table misreport its own heading.
LABELS = {
    "or_": "Odds ratio",
    "irr": "IRR",
    "rr": "RRR",
    "hr": "Haz. ratio",
    "shr": "SHR",
}


def _fit():
    rng = np.random.default_rng(4401)
    n = 300
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    return ws.Regress.from_formula("y ~ x", pd.DataFrame({"y": y, "x": x})).fit()


def test_the_plain_estimate_matches_stata() -> None:
    assert float(_fit().lincom("x").estimate) == pytest.approx(PLAIN, abs=1e-6)


def test_every_ratio_variant_reports_the_same_exponentiated_value() -> None:
    """THE PROPERTY THAT MAKES THEM HEADERS. If any of them computed something different, the table above
    would be wrong rather than merely labelled differently."""

    fitted = _fit()
    for option in ["eform", *LABELS]:
        produced = float(fitted.lincom("x", **{option: True}).estimate)
        assert produced == pytest.approx(RATIO, abs=1e-6), option


def test_every_ratio_variant_carries_its_own_header() -> None:
    """THE FEATURE. A right number under the wrong heading is a silent misreport."""

    fitted = _fit()
    for option, expected in LABELS.items():
        produced = fitted.lincom("x", **{option: True})
        assert str(produced.eform_label) == expected, option


def test_the_ratio_variants_all_imply_exponentiation() -> None:
    fitted = _fit()
    for option in ["eform", *LABELS]:
        produced = fitted.lincom("x", **{option: True})
        assert bool(produced.eform) is True, option


def test_the_plain_form_is_not_exponentiated() -> None:
    produced = _fit().lincom("x")
    assert bool(produced.eform) is False
    assert str(produced.eform_label) == ""
    assert float(produced.estimate) == pytest.approx(PLAIN, abs=1e-6)


def test_the_variants_agree_with_eform_on_the_standard_error_too() -> None:
    """The SE is exponentiated by the same delta-method rule, so all six must agree with `eform`."""

    fitted = _fit()
    reference = float(fitted.lincom("x", eform=True).std_err)
    for option in list(LABELS):
        assert float(fitted.lincom("x", **{option: True}).std_err) == pytest.approx(
            reference, rel=1e-12
        ), option


def test_the_low_level_entry_point_accepts_an_explicit_label() -> None:
    """`lincom_as_stata(..., ratio_label=...)` is the shared path; the method is a thin wrapper over it."""

    from westata.postestimation.api import lincom_as_stata

    produced = lincom_as_stata(_fit(), "x", ratio_label="irr")
    assert str(produced.eform_label) == "IRR"
    assert float(produced.estimate) == pytest.approx(RATIO, abs=1e-6)


def test_an_unknown_ratio_label_is_refused() -> None:
    from westata.postestimation.api import lincom_as_stata

    with pytest.raises(ValueError, match="ratio_label"):
        lincom_as_stata(_fit(), "x", ratio_label="somethingelse")


def test_shr_maps_like_the_others() -> None:
    """`shr` is the competing-risks label (sub-hazard ratio). It uses the same exponentiation, so it must not
    be special-cased out of the table."""

    produced = _fit().lincom("x", shr=True)
    assert str(produced.eform_label) == "SHR"
    assert float(produced.estimate) == pytest.approx(RATIO, abs=1e-6)
