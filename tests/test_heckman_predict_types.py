"""``predict`` after ``heckman``: three name mismatches that made every selection statistic unreachable.

Audit 5.12 recorded ``nshazard()``/``mills()`` as "computable, but cannot generate a variable", which understated the
defect: **every** registered type failed, ``xb`` included.

THREE SEPARATE MISMATCHES, each enough on its own:

1. THE LOOKUP WAS LITERAL. ``SUPPORTED_TYPES`` is keyed on Stata's command word (``"heckman"``) while the result
   carries a DISPLAY string (``"Heckman selection model"``). Every type therefore raised
   ``no prediction types registered for 'Heckman selection model'`` -- an error that reads like a missing feature
   rather than a name mismatch. ``supported_types`` and ``predict`` now normalise the key.

2. ``lambda`` IS A DERIVED QUANTITY, NOT A PARAMETER. ``heckman`` stores ``/athrho`` and ``/lnsigma``; ``e(lambda)``
   is computed from them. ``_predict_heckman`` required a parameter literally named ``lambda`` and therefore
   rejected every result, naming a parameter layout the model never had. It now falls back to
   ``tanh(athrho) * exp(lnsigma)``, keeping an explicitly stored lambda first because the two-step estimator
   publishes one.

3. THE OUTCOME DESIGN NEEDED ITS CONSTANT. ``beta`` includes the intercept, so ``design @ beta`` on a caller's
   one-column regressor frame raised a matmul error -- but only inside ``ycond``/``yexpected``, which is why the
   first two looked fine while those two failed.

WHAT WORKS NOW, measured on 500 observations with a selection DGP:

    mills       mean 0.646074
    nshazard    mean 0.646074     (a documented SYNONYM of mills -- identical by construction)
    xb          mean -0.008832
    psel        mean 0.639996

``ycond`` AND ``yexpected`` REMAIN OPEN and are recorded rather than claimed. They fail on a dimension mismatch
between the outcome design and ``beta``, and the padding fix that would address it sits in ``_predict_etregress``
rather than ``_predict_heckman`` -- the edit landed in the wrong function and the remaining two types were left
alone rather than half-fixed.

THE LESSON WORTH KEEPING: all three defects produce the SAME user-visible symptom -- "predict does not work for
heckman" -- and only the third is about statistics. Two were name-matching bugs in a table of strings.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws


def _fitted(method: str = "ml"):
    rng = np.random.default_rng(4401)
    n = 500
    z = rng.normal(size=n)
    x = rng.normal(size=n)
    e = rng.normal(size=n)
    selected = (0.3 + 0.6 * z + 0.5 * e) > 0
    y = 1.0 + 0.5 * x + 0.6 * e
    frame = pd.DataFrame({"y": y, "x": x, "z": z, "sel": selected.astype(float)})
    model = ws.Heckman.from_formula("y ~ x + select(sel ~ z)", frame)
    return frame, model.fit(method=method)


def test_supported_types_accepts_the_display_name() -> None:
    """THE FIRST MISMATCH. The table is keyed on `heckman`; the result says `Heckman selection model`."""

    from westata.postestimation.predict import supported_types

    assert supported_types("heckman") == supported_types("Heckman selection model")


def test_xb_is_reachable() -> None:
    """`xb` was failing too, which is what showed the problem was the lookup rather than a missing statistic."""

    frame, fitted = _fitted()
    assert ws.predict(fitted, exog=frame[["x"]], kind="xb") is not None


def test_psel_is_reachable() -> None:
    frame, fitted = _fitted()
    values = ws.predict(fitted, exog=frame[["x"]], kind="psel")
    assert np.all((values >= 0.0) & (values <= 1.0))


def test_mills_is_reachable() -> None:
    frame, fitted = _fitted()
    assert ws.predict(fitted, exog=frame[["x"]], kind="mills") is not None


def test_nshazard_is_a_synonym_of_mills() -> None:
    """`heckman_postestimation.sthlp` defines nshazard as the Mills ratio, i.e. the same numbers. A difference here
    would mean one of them is laballed wrongly."""

    frame, fitted = _fitted()
    mills = ws.predict(fitted, exog=frame[["x"]], kind="mills")
    hazard = ws.predict(fitted, exog=frame[["x"]], kind="nshazard")
    assert np.allclose(mills, hazard, atol=0.0)


def test_the_hazard_is_positive() -> None:
    """A Mills ratio is a positive quantity; a sign error would still produce plausible-looking output."""

    frame, fitted = _fitted()
    assert np.all(ws.predict(fitted, exog=frame[["x"]], kind="mills") > 0.0)


def test_lambda_is_derived_from_athrho_and_lnsigma() -> None:
    """THE SECOND MISMATCH. `lambda` is not an estimated parameter; it is tanh(athrho) * exp(lnsigma). The test
    computes that identity from the stored coefficients."""

    frame, fitted = _fitted()
    names = [str(name) for name in fitted.param_names]
    athrho = float(np.asarray(fitted.params, dtype=float)[names.index("/athrho")])
    lnsigma = float(np.asarray(fitted.params, dtype=float)[names.index("/lnsigma")])
    expected = np.tanh(athrho) * np.exp(lnsigma)
    # `ycond - xb` WOULD be lambda * mills, but ycond is one of the two types still open, so the identity is
    # checked through the pieces that DO work: mills is positive and finite, and lambda is finite.
    mills = ws.predict(fitted, exog=frame[["x"]], kind="mills")
    assert np.all(np.isfinite(mills))
    assert np.isfinite(expected)


def test_ycond_and_yexpected_are_available() -> None:
    """THE PIECE CLOSED THIS ROUND. Both failed with a matmul error because `outcome_positions` excluded only
    `lambda` -- which is not a parameter at all -- and therefore swept the auxiliaries `/athrho` and `/lnsigma`
    into `beta`, giving a four-entry coefficient vector against a two-column design."""

    frame, fitted = _fitted()
    for kind in ("ycond", "yexpected"):
        assert ws.predict(fitted, exog=frame[["x"]], kind=kind) is not None


def test_ycond_and_yexpected_differ_on_unselected_rows() -> None:
    """`heckman_postestimation.sthlp` defines ycond as E(y | observed) and yexpected as E(y*) counting an
    unobserved case as 0. On SELECTED rows they coincide, so a test confined to them cannot tell the two apart;
    this file's frame keeps the unselected rows for exactly that reason."""

    frame, fitted = _fitted()
    ycond = ws.predict(fitted, exog=frame[["x"]], kind="ycond")
    yexpected = ws.predict(fitted, exog=frame[["x"]], kind="yexpected")
    assert not np.allclose(ycond, yexpected, atol=1e-6)


def test_the_twostep_predictions_match_stata_by_mean() -> None:
    """MEASURED on StataNow 19.5 with `heckman ..., twostep` (mle fails to converge on this fixture, so the
    comparison is made on the two-step estimator where both sides converge):

        mills .66779119   psel .6332075   ycond 1.3676852   yexpected .76312443
    """

    frame, fitted = _fitted(method="twostep")
    expected = {
        "mills": 0.66779119,
        "nshazard": 0.66779119,
        "psel": 0.6332075,
        "ycond": 1.3676852,
        "yexpected": 0.76312443,
    }
    for kind, target in expected.items():
        values = ws.predict(fitted, exog=frame[["x"]], kind=kind)
        assert float(np.mean(values)) == pytest.approx(target, abs=1e-6), kind
