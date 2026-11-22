"""Every class that DECLARES ``_supports_freq_weights = True`` must actually honour the weights.

The flag is what ``_DiscreteBase.from_formula`` consults before it will accept ``freq_weights=``. Two
of the eight classes that set it did not implement what it promised, and in BOTH cases the failure was
silent -- a weighted call returned unweighted numbers with no error:

* ``MultinomialLogit`` never read ``_freq_weights`` at all: its ``fit`` checked ``_pweight`` and then
  fitted ``self._y``/``self._X`` as supplied. MEASURED on StataNow 19.5 (400 rows, weights 1..4
  summing to 1000): ``mlogit cat x [fw=w]`` reports e(N)=1000 and b = -0.9268331, -0.9167749, 0, 0,
  -0.27462634, 0.76675208, against an UNWEIGHTED -0.98993251, -0.97767908, 0, 0, -0.32529232,
  0.88168779 with e(N)=400. This package returned the unweighted vector.
* ``NegativeBinomialNB1`` did honour the weights (after the previous round's row expansion) but never
  published ``e(wtype)``/``e(wexp)``, because it overrides ``fit`` and the shared ``_weight_macros``
  call on the base path never runs. The fit was right; the e() block said "unweighted".

The rule this file enforces is therefore not "the option is accepted" but "the option is VISIBLE":
e(N) is the weight total, e(wtype) and e(wexp) are posted, and the coefficients move.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, `mlogit cat x [fw=w]`, in Stata's printed order.
STATA_MLOGIT_PLAIN = [-0.98993251, -0.97767908, 0.0, 0.0, -0.32529232, 0.88168779]
STATA_MLOGIT_FWEIGHT = [-0.9268331, -0.9167749, 0.0, 0.0, -0.27462634, 0.76675208]

#: Every estimator that advertises fweight support.
CLASSES = [
    (ws.Logit, "yb"),
    (ws.Probit, "yb"),
    (ws.Poisson, "yp"),
    (ws.NegativeBinomial, "ynb"),
    (ws.NegativeBinomialNB1, "ynb"),
    (ws.OrderedLogit, "cat"),
    (ws.OrderedProbit, "cat"),
    (ws.MultinomialLogit, "cat"),
]


def _frame(seed: int = 2101) -> pd.DataFrame:
    """400 rows; weights cycle 1..4 so the total is exactly 1000.

    One shared stream is safe HERE because the expectations are properties of the fixture (the weight
    total, the macros, "did the estimate move") rather than Stata values copied per command. The
    per-command Stata values live in the dedicated files for each estimator.
    """

    rng = np.random.default_rng(seed)
    n = 400
    x = rng.normal(size=n)
    mu = np.exp(0.3 + 0.5 * x)
    return pd.DataFrame(
        {
            "x": x,
            "yb": (rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x)))).astype(float),
            "yp": rng.poisson(np.exp(0.3 + 0.5 * x)).astype(float),
            "ynb": rng.negative_binomial(2.0, 2.0 / (2.0 + mu)).astype(float),
            "cat": np.digitize(0.3 + 0.6 * x + rng.normal(size=n), [-0.6, 0.6]).astype(float),
            "w": (np.arange(n) % 4 + 1).astype(float),
        }
    )


def _fits(cls, dep: str):
    frame = _frame()
    plain = cls.from_formula(f"{dep} ~ x", frame).fit()
    weighted = cls.from_formula(f"{dep} ~ x", frame, freq_weights="w").fit()
    return plain, weighted


@pytest.mark.parametrize("cls,dep", CLASSES, ids=[c.__name__ for c, _ in CLASSES])
def test_a_weighted_fit_reports_the_weight_total(cls, dep) -> None:
    """``e(N)`` for an fweight is the weight SUM, not the row count."""

    _, weighted = _fits(cls, dep)
    assert int(float(weighted.e["N"])) == 1000
    # `nobs` is the EXPANDED row count (1000) because fweight is implemented by row expansion, and
    # the residual vector has one entry per expanded row. That is a different fact from `e(N)` only
    # in name: both mean "the weight total" for an fweight. What must NOT happen is 400.
    assert int(weighted.nobs) == 1000


@pytest.mark.parametrize("cls,dep", CLASSES, ids=[c.__name__ for c, _ in CLASSES])
def test_a_weighted_fit_publishes_both_weight_macros(cls, dep) -> None:
    """e(wtype) and e(wexp) -- MEASURED: Stata posts both, including for mlogit.

    A fit that honoured the weights but omitted these macros reads as an unweighted run.
    """

    _, weighted = _fits(cls, dep)
    assert weighted.e["wtype"] == "fweight"
    assert weighted.e["wexp"] == "= w"


@pytest.mark.parametrize("cls,dep", CLASSES, ids=[c.__name__ for c, _ in CLASSES])
def test_a_weighted_fit_actually_moves_the_estimates(cls, dep) -> None:
    """The decisive check, and the one a "does it raise?" test cannot make."""

    plain, weighted = _fits(cls, dep)
    unweighted = np.asarray(plain.params, dtype=float)
    weighted_params = np.asarray(weighted.params, dtype=float)
    assert np.max(np.abs(weighted_params - unweighted)) > 1e-4


@pytest.mark.parametrize("cls,dep", CLASSES, ids=[c.__name__ for c, _ in CLASSES])
def test_an_unweighted_fit_posts_no_weight_macros(cls, dep) -> None:
    """ABSENT, not empty: an unweighted fit must not answer True to ``"wtype" in e``."""

    plain, _ = _fits(cls, dep)
    assert "wtype" not in plain.e
    assert "wexp" not in plain.e


def _mlogit_frame(seed: int = 2101) -> pd.DataFrame:
    """The draw order the mlogit targets were measured with: `x`, then the outcome's normal.

    `_frame` builds four outcome columns from one stream, so its `cat` sees a later slice and does not
    reproduce the Stata run. Kept separate rather than reordered globally, so the other estimators'
    fixtures stay untouched.
    """

    rng = np.random.default_rng(seed)
    n = 400
    x = rng.normal(size=n)
    cat = np.digitize(0.3 + 0.6 * x + rng.normal(size=n), [-0.6, 0.6]).astype(float)
    return pd.DataFrame({"x": x, "cat": cat, "w": (np.arange(n) % 4 + 1).astype(float)})


def test_mlogit_fweight_matches_stata_exactly() -> None:
    """The one Stata value this file pins, because mlogit was the silent one.

    Stata prints (x, _cons) per outcome; the package orders (Intercept, x) within each outcome block,
    so the comparison is by name.
    """

    frame = _mlogit_frame()
    plain = ws.MultinomialLogit.from_formula("cat ~ x", frame).fit()
    weighted = ws.MultinomialLogit.from_formula("cat ~ x", frame, freq_weights="w").fit()
    by_name_plain = {
        str(n): float(v) for n, v in zip(plain.param_names, np.asarray(plain.params, dtype=float))
    }
    by_name_weighted = {
        str(n): float(v) for n, v in zip(weighted.param_names, np.asarray(weighted.params, dtype=float))
    }
    # Stata's order for the three outcomes, mapped onto the package's names.
    # Stata's names are ['x', '_cons', 'o.x', 'o._cons', 'x', '_cons'] with values
    # [-0.9167749, -0.9268331, 0, 0, 0.76675208, -0.27462634]. The SECOND outcome's rows are the
    # base and stay zero, and the third outcome is printed as (x, _cons) = (0.76675208, -0.27462634).
    pairs = [
        ("0:x", -0.9167749), ("0:Intercept", -0.9268331),
        ("1:x", 0.0), ("1:Intercept", 0.0),
        ("2:x", 0.76675208), ("2:Intercept", -0.27462634),
    ]
    for name, target in pairs:
        assert by_name_weighted[name] == pytest.approx(target, abs=1e-6), name
    # And the unweighted fit is genuinely a different vector.
    plain_pairs = [
        ("0:x", -0.97767908), ("0:Intercept", -0.98993251),
        ("2:x", 0.88168779), ("2:Intercept", -0.32529232),
    ]
    for name, target in plain_pairs:
        assert by_name_plain[name] == pytest.approx(target, abs=1e-6), name


def test_mlogit_keeps_the_base_block_structurally_zero() -> None:
    """The weighted path must not disturb which outcome is the base."""

    frame = _mlogit_frame()
    weighted = ws.MultinomialLogit.from_formula("cat ~ x", frame, freq_weights="w").fit()
    by_name = {
        str(n): float(v) for n, v in zip(weighted.param_names, np.asarray(weighted.params, dtype=float))
    }
    assert by_name["1:x"] == 0.0
    assert by_name["1:Intercept"] == 0.0


def test_the_fixture_weights_sum_to_the_reported_n() -> None:
    assert int(_frame()["w"].sum()) == 1000
