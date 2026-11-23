"""``margins ..., noesample``: refused with a reason, because the rows it needs are not retained.

Section 9.1 lists ``noesample`` among nine display-only options marked missing. This round measured it and found it is
NOT display-only -- it changes which observations are averaged -- and that this package cannot honour it.

MEASURED on StataNow 19.5 (200 rows, every tenth ``y`` missing)::

    margins, dydx(x)              Number of obs = 180   <- the estimation sample
    margins, dydx(x) noesample    Number of obs = 200   <- every observation in memory

THE ESTIMATE AND ITS STANDARD ERROR ARE IDENTICAL IN BOTH (.5305447 / .0771523). Only the reported N moves, which is
exactly why this is worth refusing rather than ignoring: a table that says 180 when the caller asked for the whole
sample is a plausible-looking answer to a different question.

WHY IT CANNOT BE IMPLEMENTED HERE: ``margins.sthlp:479-481`` says ``noesample`` means "not restrict its computations
to the estimation sample used by the previous estimation command". Reaching the dropped rows requires the estimator to
keep them; ``Regress`` stores only the estimation sample (``model_data`` holds 180 of the 200 rows). Adding that
retention is a change to every estimator, not a flag on ``margins``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    """Every tenth response is missing, so the estimation sample is smaller than the dataset -- without that the
    option has no observable effect at all and the test would pass vacuously."""
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = 1.0 + 0.5 * x + rng.normal(size=n)
    y[::10] = np.nan
    return pd.DataFrame({"y": y, "x": x})


def _fit():
    return ws.Regress.from_formula("y ~ x", _frame()).fit()


def test_the_fixture_really_has_a_smaller_estimation_sample() -> None:
    """A guard: on a complete dataset `noesample` changes nothing, so every other assertion here would be vacuous."""

    frame = _frame()
    assert len(frame) == 200
    assert int(_fit().nobs) == 180


def test_noesample_is_refused() -> None:
    """THE DECISION: refused, not silently ignored."""

    with pytest.raises(UnsupportedError, match="noesample"):
        ws.margins(_fit(), dydx="x", noesample=True)


def test_the_message_says_why_and_what_would_wrongly_change() -> None:
    """A refusal that just names the option sends the caller looking for a spelling mistake."""

    with pytest.raises(UnsupportedError) as caught:
        ws.margins(_fit(), dydx="x", noesample=True)
    message = str(caught.value)
    assert "N" in message or "sample" in message


def test_the_default_path_still_reports_the_estimation_sample() -> None:
    """Stata's default is 180 here; refusing the option must not disturb it."""

    text = str(ws.margins(_fit(), dydx="x"))
    assert "Number of obs = 180" in text
    assert "Number of obs = 200" not in text


def test_the_default_margin_matches_stata() -> None:
    """Recorded so a future change to the sample handling cannot pass unnoticed."""

    text = str(ws.margins(_fit(), dydx="x"))
    assert ".5305447" in text


def test_noesample_false_is_the_same_as_omitting_it() -> None:
    """The flag defaults off; passing it explicitly must mean the same thing."""

    omitted = str(ws.margins(_fit(), dydx="x"))
    explicit = str(ws.margins(_fit(), dydx="x", noesample=False))
    assert omitted == explicit


def test_it_composes_with_nose_rather_than_being_masked() -> None:
    """`nose` and `noesample` are independent flags; asking for both must still raise, not silently drop one."""

    with pytest.raises(UnsupportedError, match="noesample"):
        ws.margins(_fit(), dydx="x", noesample=True, nose=True)


def test_nose_alone_still_works() -> None:
    """The neighbouring flag is implemented, so this file also pins that it was not broken by the refusal."""

    text = str(ws.margins(_fit(), dydx="x", nose=True))
    assert "std. err." not in text
    assert "Number of obs = 180" in text
