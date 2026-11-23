"""``margins ..., chainrule / nochainrule / estimtolerance() / noestimcheck``: refused, with the reason.

Section 9.1 lists these four among the display-only options marked missing. They turn out to be neither display-only
nor implementable: they select a mechanism this package does not have.

``margins.sthlp:557-568`` defines the first pair as choosing whether numerical derivatives use the chain rule, and says
explicitly that they are unnecessary "after any official Stata estimator; margins will choose the appropriate method
automatically" -- they exist for community-contributed estimators that declare their own derivative structure.

``margins.sthlp:522-541`` defines ``estimtolerance(#)`` as the tolerance for ESTIMABILITY checks and
``noestimcheck`` as suppressing that check.

MEASURED on StataNow 19.5 (``logit yb x1`` then ``margins, dydx(x1)``): adding ``nochainrule`` changes NEITHER the
marginal effect NOR its standard error -- 0.2003911 / 0.0287913 either way -- because after an official estimator Stata
has already chosen the method. So even in the reference implementation these options are inert in the situation a
caller here would be in.

WHY REFUSE RATHER THAN IGNORE: a caller who writes ``nochainrule`` to be careful would get no signal that the request
did nothing. Accepting silently is the failure mode this file exists to prevent.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws
from westata.errors import UnsupportedError

#: StataNow 19.5, `logit yb x1` then `margins, dydx(x1)`: (AME, std. err.).
STATA_AME = (0.2003911, 0.0287913)


def _frame(seed: int = 4401, n: int = 200) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    return pd.DataFrame({"yb": (0.3 + 0.5 * x + rng.normal(size=n) > 0).astype(float), "x1": x})


def _fit():
    return ws.Logit.from_formula("yb ~ x1", _frame()).fit()


@pytest.mark.parametrize(
    "kwargs",
    [
        {"chainrule": True},
        {"nochainrule": True},
        {"estimtolerance": 1e-6},
        {"noestimcheck": True},
    ],
)
def test_the_option_is_refused(kwargs) -> None:
    """THE DECISION: refused, not silently accepted."""

    with pytest.raises(UnsupportedError):
        ws.margins(_fit(), dydx="x1", **kwargs)


def test_the_message_names_the_mechanism_that_is_missing() -> None:
    """A refusal that only names the option sends the caller hunting for a typo."""

    with pytest.raises(UnsupportedError) as caught:
        ws.margins(_fit(), dydx="x1", nochainrule=True)
    message = str(caught.value)
    assert "nochainrule" in message
    assert "chain rule" in message or "analytic" in message


def test_the_tolerance_option_names_estimability() -> None:
    with pytest.raises(UnsupportedError) as caught:
        ws.margins(_fit(), dydx="x1", estimtolerance=1e-6)
    assert "estimtolerance" in str(caught.value)


def test_the_default_path_is_untouched() -> None:
    """Refusing the flags must not disturb the ordinary call."""

    result = ws.margins(_fit(), dydx="x1")
    assert float(result.estimate) == pytest.approx(STATA_AME[0], rel=1e-6)
    assert float(result.std_err) == pytest.approx(STATA_AME[1], rel=1e-5)


def test_none_is_accepted_as_absent() -> None:
    """`None` means "not asked for", so it must behave like omitting the argument -- otherwise a caller forwarding
    optional keywords would be refused."""

    plain = ws.margins(_fit(), dydx="x1")
    forwarded = ws.margins(
        _fit(),
        dydx="x1",
        chainrule=None,
        nochainrule=None,
        estimtolerance=None,
        noestimcheck=None,
    )
    assert float(plain.estimate) == float(forwarded.estimate)


def test_false_is_accepted_as_absent() -> None:
    """A boolean flag passed as False is also not a request; only a truthy value should raise."""

    result = ws.margins(_fit(), dydx="x1", nochainrule=False)
    assert float(result.estimate) == pytest.approx(STATA_AME[0], rel=1e-6)


def test_they_compose_with_the_flags_that_do_work() -> None:
    """`nose` etc. remain usable; the refusals must not have made the whole parameter set brittle."""

    text = str(ws.margins(_fit(), dydx="x1", nose=True, noatlegend=True))
    assert "std. err." not in text
    assert float(ws.margins(_fit(), dydx="x1", nose=True).estimate) == pytest.approx(
        STATA_AME[0], rel=1e-6
    )
