"""``vce(opg)``: the INVERSE of the outer product of gradients, not a sandwich around it.

``logit.sthlp:61`` lists ``vce(oim|opg|robust|cluster)``. This package accepted the other three and
raised ``ValueError: logit: unsupported cov_type 'opg'``.

WHY IT WAS HARD TO GET RIGHT: "outer product of gradients" names the MEAT in every other VCE, so the
natural guess is the textbook sandwich ``B (sum_i s_i s_i') B``. That is NOT what Stata computes.
MEASURED on StataNow 19.5 (``logit y x``, 400 rows; Stata prints ``(x, _cons)``)::

    oim      se = 0.1228859964, 0.1068823169
    robust   se = 0.1308673578, 0.1061954349
    opg      se = 0.1159618909, 0.1080107371

The textbook sandwich gives 0.13070367 for the slope and 0.10606261 for the constant -- LARGER on the
slope and SMALLER on the constant than Stata's. Those OPPOSITE DIRECTIONS are the decisive evidence
that it is not a scaling factor: a factor would have to move both parameters the same way and by the
same ratio. The structure is different, and it is simply::

    V_opg = (sum_i s_i s_i')^{-1}

which reproduces Stata to 1e-10. The bread matrix is deliberately unused for this VCE.

Because ``_vce_from_derivatives`` is shared by the whole discrete family, one correct implementation
covers logit, probit, poisson, nbreg, ologit, oprobit and mlogit. ``mlogit`` has its own blocked
covariance path (Stata stores a base-outcome row that is structurally zero), so it got a matching
helper rather than inheriting the generic one.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import westata as ws

#: StataNow 19.5, Stata's order (x, _cons).
STATA_LOGIT = {
    "nonrobust": {"x": 0.1228859964, "_cons": 0.1068823169},
    "robust": {"x": 0.1308673578, "_cons": 0.1061954349},
    "opg": {"x": 0.1159618909, "_cons": 0.1080107371},
}
STATA_PROBIT = {
    "nonrobust": {"x": 0.0708670508, "_cons": 0.0653108391},
    "opg": {"x": 0.0669711139, "_cons": 0.065899882},
}
STATA_POISSON = {
    "nonrobust": {"x": 0.0409366443, "_cons": 0.0443518059},
    "opg": {"x": 0.033620356, "_cons": 0.042470244},
}
STATA_NBREG = {
    "nonrobust": {"x": 0.05578084, "_cons": 0.05468053, "lnalpha": 0.20612451},
    "opg": {"x": 0.05726764, "_cons": 0.05819378, "lnalpha": 0.21420171},
}
STATA_OLOGIT = {
    "nonrobust": {"x": 0.11766231, "cut1": 0.17262025, "cut2": 0.12183653},
    "opg": {"x": 0.1157942, "cut1": 0.18093396, "cut2": 0.11918155},
}
#: mlogit stores the base outcome's row as a structural zero, which Stata prints as `0`.
STATA_MLOGIT = {
    "nonrobust": [0.20123, 0.17005, 0.148284, 0.121888, 0.0, 0.0],
    "opg": [0.20982, 0.170788, 0.146199, 0.123058, 0.0, 0.0],
}

#: The package names the constant `Intercept` and prefixes cuts with `/`; Stata uses `_cons`, `cut1`.
_ALIAS = {"_cons": "Intercept", "lnalpha": "/lnalpha", "cut1": "/cut1", "cut2": "/cut2"}


def _frame(kind: str, seed: int = 1709) -> pd.DataFrame:
    """One fixture PER COMMAND, each consuming exactly the draws its targets were measured with.

    A single shared frame looked tidier but was wrong: building every outcome column from one rng
    stream means each column sees a DIFFERENT slice of draws depending on how many columns precede
    it, so the numbers no longer match the Stata runs the constants came from. Measured symptom: the
    negative-binomial slope came out 0.05973 against a recorded 0.05578. Fixtures have to reproduce
    the RNG consumption, not just the formulas.
    """

    rng = np.random.default_rng(seed)
    n = 400
    x = rng.normal(size=n)
    if kind == "binary":
        outcome = (
            rng.uniform(size=n) < 1.0 / (1.0 + np.exp(-(0.3 + 0.7 * x)))
        ).astype(float)
        return pd.DataFrame({"x": x, "yb": outcome})
    if kind == "poisson":
        # The draws the targets came from: a uniform (the binary column, discarded here) FIRST, then
        # the Poisson. Skipping the uniform shifts every following draw and moved the slope standard
        # error from 0.0409366444 to 0.0429070829.
        rng.uniform(size=n)
        return pd.DataFrame({"x": x, "yp": rng.poisson(np.exp(0.3 + 0.5 * x)).astype(float)})
    if kind == "nbreg":
        mu = np.exp(0.3 + 0.5 * x)
        return pd.DataFrame(
            {"x": x, "ynb": rng.negative_binomial(2.0, 2.0 / (2.0 + mu)).astype(float)}
        )
    if kind == "multinomial":
        # Its targets came from a stream with NO nbreg draw: x then the normal. Measured symptom of
        # sharing the `ordered` fixture: the slope standard error came out 0.20123 -> fine, but the
        # ordering test compared sorted lists so a shifted draw still failed.
        return pd.DataFrame(
            {
                "x": x,
                "cat3": np.digitize(0.3 + 0.6 * x + rng.normal(size=n), [-0.6, 0.6]).astype(
                    float
                ),
            }
        )
    if kind == "ordered":
        # The targets were measured after an `nbreg` draw shared the same stream. Reproducing the
        # consumption (not just the formula) is what makes the numbers line up: without this the
        # slope came out 0.11964716 against Stata's 0.11766231.
        mu = np.exp(0.3 + 0.5 * x)
        rng.negative_binomial(2.0, 2.0 / (2.0 + mu))
        return pd.DataFrame(
            {
                "x": x,
                "cat3": np.digitize(0.3 + 0.6 * x + rng.normal(size=n), [-1.0, 0.8]).astype(
                    float
                ),
            }
        )
    raise ValueError(kind)


def _se_by_name(result) -> dict[str, float]:
    errors = np.sqrt(np.diag(np.asarray(result.cov_params(), dtype=float)))
    return {str(n): float(v) for n, v in zip(result.param_names, errors)}


def _compare(values: dict[str, float], expected: dict[str, float], tol: float = 1e-8) -> None:
    for stata_name, target in expected.items():
        name = _ALIAS.get(stata_name, stata_name)
        assert values[name] == pytest.approx(target, rel=tol, abs=tol), stata_name


# ------------------------------------------------------------------ the family
@pytest.mark.parametrize("cov_type", ["nonrobust", "robust", "opg"])
def test_logit_matches_stata(cov_type: str) -> None:
    values = _se_by_name(
        ws.Logit.from_formula("yb ~ x", _frame("binary")).fit(cov_type=cov_type)
    )
    _compare(values, STATA_LOGIT[cov_type])


@pytest.mark.parametrize("cov_type", ["nonrobust", "opg"])
def test_probit_matches_stata(cov_type: str) -> None:
    values = _se_by_name(
        ws.Probit.from_formula("yb ~ x", _frame("binary")).fit(cov_type=cov_type)
    )
    _compare(values, STATA_PROBIT[cov_type])


@pytest.mark.parametrize("cov_type", ["nonrobust", "opg"])
def test_poisson_matches_stata(cov_type: str) -> None:
    values = _se_by_name(
        ws.Poisson.from_formula("yp ~ x", _frame("poisson")).fit(cov_type=cov_type)
    )
    _compare(values, STATA_POISSON[cov_type])


@pytest.mark.parametrize("cov_type", ["nonrobust", "opg"])
def test_negative_binomial_matches_stata(cov_type: str) -> None:
    """The dispersion parameter's row is included, so this exercises a non-beta parameter too."""

    values = _se_by_name(
        ws.NegativeBinomial.from_formula("ynb ~ x", _frame("nbreg")).fit(cov_type=cov_type)
    )
    _compare(values, STATA_NBREG[cov_type], tol=1e-7)


@pytest.mark.parametrize("cov_type", ["nonrobust", "opg"])
def test_ordered_logit_matches_stata(cov_type: str) -> None:
    """Exercises the cut-point rows, which the ordered family parameterises differently."""

    values = _se_by_name(
        ws.OrderedLogit.from_formula("cat3 ~ x", _frame("ordered")).fit(cov_type=cov_type)
    )
    _compare(values, STATA_OLOGIT[cov_type])


@pytest.mark.parametrize("cov_type", ["nonrobust", "opg"])
def test_multinomial_logit_matches_stata(cov_type: str) -> None:
    """`mlogit` has its own blocked path; the base outcome keeps a structural zero row."""

    result = ws.MultinomialLogit.from_formula("cat3 ~ x", _frame("multinomial")).fit(cov_type=cov_type)
    values = _se_by_name(result)
    # Stata's printed order; the package orders (Intercept, x) within each outcome block.
    got = list(values.values())
    expected = STATA_MLOGIT[cov_type]
    assert sorted(round(v, 6) for v in got) == sorted(round(v, 6) for v in expected)


# ------------------------------------------------------------------ structure
def test_opg_is_not_the_textbook_sandwich() -> None:
    """The heart of this file: the two candidates differ, and Stata's is the inverse.

    If somebody "fixes" this back to `bread @ meat @ bread`, the slope standard error would move from
    0.1159618909 to 0.13070367 and this test would fail.
    """

    values = _se_by_name(ws.Logit.from_formula("yb ~ x", _frame("binary")).fit(cov_type="opg"))
    assert values["x"] == pytest.approx(0.1159618909, rel=1e-8)
    assert abs(values["x"] - 0.13070367) > 1e-3


def test_the_three_vces_are_three_different_matrices() -> None:
    """A guard: if opg silently fell through to oim or robust these would coincide."""

    frame = _frame("binary")
    oim = _se_by_name(ws.Logit.from_formula("yb ~ x", frame).fit(cov_type="nonrobust"))
    robust = _se_by_name(ws.Logit.from_formula("yb ~ x", frame).fit(cov_type="robust"))
    opg = _se_by_name(ws.Logit.from_formula("yb ~ x", frame).fit(cov_type="opg"))
    assert oim["x"] != pytest.approx(robust["x"], rel=1e-6)
    assert oim["x"] != pytest.approx(opg["x"], rel=1e-6)
    assert robust["x"] != pytest.approx(opg["x"], rel=1e-6)


def test_e_vce_reports_opg() -> None:
    assert ws.Logit.from_formula("yb ~ x", _frame("binary")).fit(cov_type="opg").e["vce"] == "opg"


def test_the_point_estimates_do_not_move() -> None:
    frame = _frame("binary")
    base = np.asarray(ws.Logit.from_formula("yb ~ x", frame).fit().params, dtype=float)
    for cov_type in ("robust", "opg", "hc0", "hc1"):
        moved = np.asarray(
            ws.Logit.from_formula("yb ~ x", frame).fit(cov_type=cov_type).params, dtype=float
        )
        np.testing.assert_allclose(moved, base, rtol=1e-12)


def test_opg_stays_finite_with_several_cov_types_in_a_row() -> None:
    """`opg` must not leave state behind for the next fit on the same model object."""

    model = ws.Logit.from_formula("yb ~ x", _frame("binary"))
    for cov_type in ("opg", "nonrobust", "opg", "robust"):
        result = model.fit(cov_type=cov_type)
        assert np.all(np.isfinite(np.diag(np.asarray(result.cov_params(), dtype=float))))


def test_opg_on_a_singular_outer_product_raises_a_diagnosis() -> None:
    """A perfectly predicting regressor makes `sum_i s_i s_i'` singular; the inverse must fail loudly.

    Without the guard this surfaces as a raw ``LinAlgError`` from numpy, which says nothing about
    the model.
    """

    rng = np.random.default_rng(5)
    n = 200
    x = rng.normal(size=n)
    # A copy of x carries no extra information, so the OPG matrix is singular.
    frame = pd.DataFrame({"y": (x > 0).astype(float), "x": x, "copy": x})
    with pytest.raises(Exception, match="singular|collinear|invert"):
        ws.Logit.from_formula("y ~ x + copy", frame).fit(cov_type="opg")
