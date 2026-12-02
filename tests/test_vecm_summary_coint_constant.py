"""`VECMResults.summary()` must print the same cointegrating `_cons` as `str()`.

`summary()` and `__str__()` render the beta table through SEPARATE code paths, and only one of them
was fixed when the cointegrating constant moved to a least-squares solve.

The stale path in `summary()` read

    constant = det_coef[0] / alpha[0, relation]

-- the ratio from EQUATION 0 alone. `det_coef` holds `alpha_i * c`, so every equation's ratio
estimates the same c and the scalar has to be fitted across all of them.

MEASURED on mpyr.dta (`vec logmr logy r, lags(2) rank(1)`): the per-equation ratios are
0.38075368 / 1.25690669 / 0.72999687. Equation 0 gives .3807537 where Stata prints .7299535, so
`print(r.summary())` disagreed with `vec` while `str(r)` did not.

The shortcut was invisible on the earlier synthetic data, where the three ratios were 0.15088 /
0.14902 / 0.15041 -- a 0.2% error at six decimals. mpyr.dta spreads them by a factor of three and
exposes it.
"""

import pathlib
import warnings

warnings.filterwarnings("ignore")

import pandas as pd
import pytest

import westata as ws

MPYR = r"D:\DeskBox\文件夹\计量经济学\python实现\data\mpyr.dta"
MACRO = r"D:\myCodeProject\test_westata\data\macro_swatson.dta"


def _beta_cons(text: str) -> str:
    """The `_cons` value inside the beta table, which follows the Johansen line.

    The two renderers lay the table out differently -- `summary()` uses Stata's pipe-separated
    geometry and writes `.7299535`, while `__str__` is a plain column layout and writes
    `0.7299535` -- so this returns the numeric token in either form.
    """

    start = text.index("Johansen normalization")
    for line in text[start:].splitlines():
        if "_cons" not in line:
            continue
        if "|" in line:
            return line.split("|")[1].split()[0]
        return line.split("_cons", 1)[1].split()[0]
    raise AssertionError("no _cons row in the beta table")


@pytest.mark.skipif(not pathlib.Path(MPYR).exists(), reason="mpyr.dta is not available")
def test_summary_matches_stata_on_mpyr() -> None:
    """Stata: `vec logmr logy r, lags(2) rank(1)` prints beta _cons = .7299535."""

    frame = pd.read_stata(MPYR, convert_categoricals=False)
    fitted = ws.VECM(frame[["logmr", "logy", "r"]], coint_rank=1, lags=2).fit()
    assert float(_beta_cons(fitted.summary())) == pytest.approx(0.7299535, abs=1e-7)


@pytest.mark.skipif(not pathlib.Path(MPYR).exists(), reason="mpyr.dta is not available")
def test_summary_agrees_with_str_on_mpyr() -> None:
    """The two renderers must not disagree again."""

    frame = pd.read_stata(MPYR, convert_categoricals=False)
    fitted = ws.VECM(frame[["logmr", "logy", "r"]], coint_rank=1, lags=2).fit()
    from_summary = _beta_cons(fitted.summary())
    from_str = _beta_cons(str(fitted))
    assert abs(float(from_summary) - float(from_str)) < 1e-7


@pytest.mark.skipif(not pathlib.Path(MPYR).exists(), reason="mpyr.dta is not available")
def test_the_wrong_ratio_is_not_printed() -> None:
    """`.3807537` is det_coef[0]/alpha[0]; it must never appear."""

    frame = pd.read_stata(MPYR, convert_categoricals=False)
    fitted = ws.VECM(frame[["logmr", "logy", "r"]], coint_rank=1, lags=2).fit()
    assert ".3807537" not in fitted.summary()


@pytest.mark.skipif(not pathlib.Path(MACRO).exists(), reason="macro_swatson.dta is not available")
def test_summary_matches_stata_on_the_two_variable_case() -> None:
    """Stata: `vec dinf unem, lags(2) rank(1)` prints beta _cons = -.0066634."""

    frame = pd.read_stata(MACRO, convert_categoricals=False)[["dinf", "unem"]].dropna()
    fitted = ws.VECM(frame, coint_rank=1, lags=2).fit()
    assert float(_beta_cons(fitted.summary())) == pytest.approx(-0.0066634, abs=1e-7)
