"""``level(#)`` is a UNIVERSAL estimation option, so it is installed once for every estimator.

``level(#)`` appears in the syntax diagram of essentially every ``e()``-class Stata command and
changes only the reported confidence interval. ``StataResults`` has supported it since the
covariance work -- it stores ``_level`` and ``conf_int()`` derives the critical value from it -- but
only 16 of the 116 estimators exposed the argument, so the other 100 raised::

    TypeError: Tobit.fit() got an unexpected keyword argument 'level'

That is a SHAPE problem, not a per-command omission: the option means the same thing everywhere, so
it belongs in one place (``westata/_level.py``) instead of being retyped into thirty modules.

WHY A POST-HOC ATTRIBUTE IS NOT A SHORTCUT: ``level`` provably cannot affect anything but the
interval. MEASURED on StataNow 19.5, ``sureg`` with and without ``level(99)`` returns bit-identical
``e(b)`` and ``e(V)``, and the discrete family behaves the same way. There is no computation being
skipped -- only the critical value changes.

The tests below therefore assert two things for several unrelated families: the interval WIDENS with
the level, and the ESTIMATES DO NOT MOVE.
"""

from __future__ import annotations

import inspect

import numpy as np
import pandas as pd
import pytest
from scipy import stats

import westata as ws
from westata._level import normalize_level


def _frame() -> pd.DataFrame:
    rng = np.random.default_rng(11)
    n = 300
    x = rng.normal(size=n)
    latent = 1.0 + 0.8 * x + rng.normal(size=n)
    return pd.DataFrame({"y": np.maximum(latent, 0.0), "x": x})


def _estimators() -> list[type]:
    """Every exported class that looks like an estimator."""

    out = []
    for name in dir(ws):
        obj = getattr(ws, name)
        if inspect.isclass(obj) and hasattr(obj, "fit"):
            out.append(obj)
    return out


# ------------------------------------------------------------------ installation
def test_the_option_reaches_essentially_every_estimator() -> None:
    """A regression guard on the discovery itself, not on one command.

    ``IVGMM`` is exempt: its ``fit`` takes ``**kwargs`` and forwards them, so ``level`` WORKS there
    (verified below) while ``inspect.signature`` cannot show it.
    """

    without = []
    for cls in _estimators():
        try:
            parameters = inspect.signature(cls.fit).parameters
        except (TypeError, ValueError):
            continue
        if "level" not in parameters:
            without.append(cls.__name__)
    assert set(without) <= {"IVGMM"}, without


def test_an_estimator_that_already_had_level_keeps_its_own() -> None:
    """The wrapper must not double-wrap a class that implements the option itself."""

    import westata._level as level_module

    before = ws.OLS.fit
    level_module.add_level_option(ws.OLS)
    assert ws.OLS.fit is before


def test_the_wrapper_is_idempotent() -> None:
    import westata._level as level_module

    level_module.add_level_option(ws.Tobit)
    once = ws.Tobit.fit
    level_module.add_level_option(ws.Tobit)
    assert ws.Tobit.fit is once


# ------------------------------------------------------------------ validation
@pytest.mark.parametrize(
    "value,expected", [(None, None), (0.95, 0.95), (95, 0.95), (0.99, 0.99), (99, 0.99)]
)
def test_both_spellings_normalise_to_the_same_fraction(value, expected) -> None:
    assert normalize_level(value) == expected


@pytest.mark.parametrize("bad", [0, 1, 100, -1, 150, "nonsense"])
def test_an_unusable_level_is_rejected(bad) -> None:
    """A bad value must fail loudly instead of silently producing a 95% interval."""

    with pytest.raises(ValueError):
        normalize_level(bad)


def test_a_bad_level_fails_at_the_call_site() -> None:
    with pytest.raises(ValueError):
        ws.Tobit.from_formula("y ~ x", _frame(), lower=0.0).fit(level=0)


# ------------------------------------------------------------------ behaviour
@pytest.mark.parametrize(
    "build",
    [
        lambda f: ws.Tobit.from_formula("y ~ x", f, lower=0.0),
        lambda f: ws.TruncatedRegress.from_formula("y ~ x", f, lower=0.0),
        lambda f: ws.Nl.from_formula("y = {b0} + {b1}*x", f),
        lambda f: ws.QuantileRegress.from_formula("y ~ x", f),
        lambda f: ws.Logit.from_formula(
            "y ~ x", f.assign(y=(f["y"] > f["y"].median()).astype(float))
        ),
        lambda f: ws.Regress.from_formula("y ~ x", f),
    ],
)
def test_level_widens_the_interval_and_leaves_the_estimates_alone(build) -> None:
    """The two-part contract, checked across six unrelated estimator families."""

    frame = _frame()
    narrow = build(frame).fit()
    wide = build(frame).fit(level=0.99)

    narrow_ci = np.asarray(narrow.conf_int(), dtype=float)
    wide_ci = np.asarray(wide.conf_int(), dtype=float)
    assert np.all(wide_ci[:, 0] <= narrow_ci[:, 0])
    assert np.all(wide_ci[:, 1] >= narrow_ci[:, 1])
    assert np.any(wide_ci[:, 0] < narrow_ci[:, 0])

    # level() is a REPORTING option: nothing else may move.
    np.testing.assert_allclose(
        np.asarray(narrow.params, dtype=float),
        np.asarray(wide.params, dtype=float),
        rtol=1e-14,
    )
    np.testing.assert_allclose(
        np.asarray(narrow.cov_params(), dtype=float),
        np.asarray(wide.cov_params(), dtype=float),
        rtol=1e-14,
    )


@pytest.mark.parametrize("spelling", [0.99, 99])
def test_the_two_spellings_agree_at_the_call_site(spelling) -> None:
    frame = _frame()
    by_fraction = np.asarray(
        ws.Tobit.from_formula("y ~ x", frame, lower=0.0).fit(level=0.99).conf_int(),
        dtype=float,
    )
    by_percent = np.asarray(
        ws.Tobit.from_formula("y ~ x", frame, lower=0.0).fit(level=spelling).conf_int(),
        dtype=float,
    )
    np.testing.assert_allclose(by_fraction, by_percent, rtol=1e-12)


def test_the_default_is_the_95_percent_interval() -> None:
    frame = _frame()
    default = np.asarray(
        ws.Tobit.from_formula("y ~ x", frame, lower=0.0).fit().conf_int(), dtype=float
    )
    explicit = np.asarray(
        ws.Tobit.from_formula("y ~ x", frame, lower=0.0).fit(level=0.95).conf_int(),
        dtype=float,
    )
    np.testing.assert_allclose(default, explicit, rtol=1e-14)


def test_the_width_scales_with_the_critical_value() -> None:
    """The sharpest structural check: width / quantile must be a CONSTANT (= 2 * se).

    Rules out a hard-coded critical value (constant WIDTH rather than constant RATIO), a mis-read
    quantile (non-constant ratio) and an ignored level (identical widths).
    """

    frame = _frame()
    model = ws.Regress.from_formula("y ~ x", frame)
    reference = model.fit()
    errors = np.sqrt(np.diag(np.asarray(reference.cov_params(), dtype=float)))
    for level in (0.90, 0.95, 0.99):
        interval = np.asarray(model.fit(level=level).conf_int(), dtype=float)
        width = interval[:, 1] - interval[:, 0]
        np.testing.assert_allclose(
            width, 2.0 * errors * float(stats.t.ppf(0.5 + level / 2.0, reference.df_resid)),
            rtol=1e-9,
        )


def test_ivgmm_accepts_level_through_kwargs() -> None:
    """Its `fit` takes **kwargs, so the signature cannot show the option -- but it works."""

    rng = np.random.default_rng(11)
    n = 200
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    frame = pd.DataFrame({"y": 1.0 + 0.8 * x + rng.normal(size=n), "x": x, "z": z})
    model = ws.IVGMM.from_formula("y ~ x", frame)
    narrow = np.asarray(model.fit().conf_int(), dtype=float)
    wide = np.asarray(model.fit(level=0.99).conf_int(), dtype=float)
    assert np.all(wide[:, 0] <= narrow[:, 0])
    assert np.all(wide[:, 1] >= narrow[:, 1])
