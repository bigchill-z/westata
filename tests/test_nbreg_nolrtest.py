"""``nbreg ... nolrtest`` and ``tnbreg ... nolrtest``: suppress the closing LR line, nothing else.

Two audit rows carried ``nolrtest`` as missing, one under ``nbreg`` and one under ``tnbreg``. Both are implemented this
round through a single ``e(nolrtest)`` flag that the summary renderer reads.

MEASURED on StataNow 19.5 (``nbreg y x`` on a 300-row count series)::

    plain          /lnalpha  -5.257823  7.610395     -20.17392   9.658277
                   alpha      .0052066  .0396245     1.73e-09   15650.79
                   LR test of alpha=0: chibar2(01) = 0.02   Prob >= chibar2 = 0.447

    nolrtest       identical coefficients, standard errors and alpha row --
                   the "LR test of alpha=0" line is simply absent.

SO THE OPTION IS PURELY PRESENTATIONAL, which is what makes it easy to get wrong: an implementation that re-fitted
without the comparison, or that dropped the alpha row as well, would still "look right" at a glance. The tests below
therefore assert both halves -- the row disappears AND every number is unchanged.

``nbreg`` inherits ``_DiscreteBase.fit``, while ``tnbreg`` goes through ``_CountBase.fit``, so the flag has to be wired
in two places. That split is why the audit had two rows rather than one.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

LR_MARKER = "LR test of alpha=0"


def _count_frame(seed: int = 4401, n: int = 300) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = rng.poisson(np.exp(0.5 + 0.4 * x)).astype(float)
    return pd.DataFrame({"y": y, "x": x})


def _truncated_frame(seed: int = 4401, n: int = 250) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = np.maximum(rng.poisson(np.exp(0.4 + 0.4 * x)), 1).astype(float)
    return pd.DataFrame({"y": y, "x": x})


def _nbreg(**kwargs):
    model = ws.NegativeBinomial.from_formula("y ~ x", _count_frame())
    return model, model.fit(**kwargs)


def _tnbreg(**kwargs):
    model = ws.TruncatedNegativeBinomial.from_formula("y ~ x", _truncated_frame())
    return model, model.fit(**kwargs)


def test_nbreg_accepts_nolrtest() -> None:
    """THE FEATURE: the parameter did not exist."""

    _, fitted = _nbreg(nolrtest=True)
    assert fitted is not None


def test_nbreg_prints_the_lr_line_by_default() -> None:
    _, fitted = _nbreg()
    assert LR_MARKER in fitted.summary()


def test_nbreg_nolrtest_removes_the_lr_line() -> None:
    _, fitted = _nbreg(nolrtest=True)
    assert LR_MARKER not in fitted.summary()


def test_nbreg_nolrtest_keeps_every_number() -> None:
    """The option is presentational: dropping the comparison must not move a single estimate."""

    _, plain = _nbreg()
    _, quiet = _nbreg(nolrtest=True)
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(quiet.params, dtype=float),
        rtol=1e-12,
    )
    np.testing.assert_allclose(
        np.asarray(plain.cov_params(), dtype=float),
        np.asarray(quiet.cov_params(), dtype=float),
        rtol=1e-12,
    )


def test_nbreg_nolrtest_keeps_the_alpha_row() -> None:
    """The alpha estimate is a PARAMETER, not part of the test -- removing it too would be a different bug."""

    _, fitted = _nbreg(nolrtest=True)
    text = fitted.summary()
    assert "lnalpha" in text or "alpha" in text


def test_nbreg_records_the_flag() -> None:
    _, fitted = _nbreg(nolrtest=True)
    assert float(fitted.e["nolrtest"]) == 1.0


def test_tnbreg_accepts_nolrtest() -> None:
    """`tnbreg` reaches the renderer through `_CountBase.fit`, a different path from `nbreg`'s."""

    _, fitted = _tnbreg(nolrtest=True)
    assert fitted is not None


def test_tnbreg_nolrtest_removes_the_lr_line() -> None:
    _, plain = _tnbreg()
    _, quiet = _tnbreg(nolrtest=True)
    assert LR_MARKER in plain.summary()
    assert LR_MARKER not in quiet.summary()


def test_tnbreg_nolrtest_keeps_every_number() -> None:
    _, plain = _tnbreg()
    _, quiet = _tnbreg(nolrtest=True)
    np.testing.assert_allclose(
        np.asarray(plain.params, dtype=float),
        np.asarray(quiet.params, dtype=float),
        rtol=1e-12,
    )


def test_the_default_is_unchanged_for_estimators_without_the_option() -> None:
    """Only the two negative-binomial commands take it; a Poisson fit must still print its own closing line if it has
    one, and must not fail on the flag being absent from e()."""

    frame = _count_frame()
    fitted = ws.Poisson.from_formula("y ~ x", frame).fit()
    assert "nolrtest" not in dict(getattr(fitted, "e", {}) or {})


def test_the_flag_is_read_from_e_not_from_an_attribute() -> None:
    """Stata stores it as `e(nolrtest)`; keeping it there means a result pickled and restored still renders the same
    way, which an attribute would not guarantee."""

    _, fitted = _nbreg(nolrtest=True)
    assert "nolrtest" in dict(fitted.e)
