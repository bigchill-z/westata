"""Panel IV, GLS, panel-corrected standard errors and panel unit-root tests.

Stata counterparts and how each one is constructed:

=======================  ============================  ==========================
westata                  Stata                         construction
=======================  ============================  ==========================
:class:`XtIvreg`         ``xtivreg, fe`` / ``, re``    within 2SLS / G2SLS
:class:`XtGls`           ``xtgls``                     two-step feasible GLS
:class:`XtPcse`          ``xtpcse``                    OLS + Beck-Katz VCE
:class:`XtUnitroot`      ``xtunitroot ips`` / ``llc``  IPS / LLC tests
=======================  ============================  ==========================

All four are closed-form linear-algebra constructions with no optimiser, which is
why they belong together: a disagreement with Stata is arithmetic, not
convergence.  Nothing here runs a numerical optimiser, so ``maxiter`` is accepted
for signature compatibility and never used.

The formulas are transcribed from the ``[XT]`` manual entries (``xt.pdf`` shipped
with StataNow) *and* from Stata's own ``ado`` sources -- ``_xturips.ado``,
``_xturllc.ado``, ``_xturllc.ado::_get_adj``, ``_xturllc.ado::_pregress`` -- and
then checked numerically against a live StataNow 19.5 run on the P9 fixture data.
Both steps matter: two of the quantities that most affect the answer (the
``xtgls`` estimating equations and the ``xtpcse`` VCE) cannot be reproduced from
the summary in the implementation plan, and one of them contradicts it.

Formula parsing
---------------
``xtivreg`` takes Stata's ``y ~ w + (endog = z)`` spelling.  patsy has no grammar
for the parenthesised instrument block, so the block is split off textually and
each of the three pieces is handed to
:func:`westata.formula.factor.build_design` unchanged; factor expansions,
``C()`` and interactions therefore keep working.  This is the same division of
labour :mod:`westata.estimators.iv` uses for ``ivregress`` -- delegate the
grammar, own the Stata-facing layer -- only the block delimiter differs
(``(endog = z)`` here, ``[endog ~ z]`` in linearmodels).

Agreement with Stata, and deliberate deviations from the plan
-------------------------------------------------------------
Measured on the P9 fixture data with StataNow 19.5: 100 firms x 7 years for
``xtgls``/``xtpcse`` (700 observations), 100 x 7 for ``xtivreg``, 90 x 9 for
``xtunitroot``.

===========================  =============  ==============  =============
quantity                     Stata          westata         agreement
===========================  =============  ==============  =============
``xtivreg, fe`` b            .5391216        .5391216       exact
``xtivreg, fe`` b(endog)     1.102058        1.102058       exact
``xtivreg, fe`` se(endog)    .0694014        .0694014       exact
``xtivreg, re`` b            1.120466        1.120466       exact
``xtivreg, re`` se(endog)    .065102         .065102        exact
``xtgls`` b(x1)              .6798471        .6798471       exact
``xtgls`` se(x1)             .0432583        .0432583       exact
``xtpcse`` b(x1)             .7533126        .7533126       exact
``xtpcse`` se(x1)            .0564318        .0564318       exact
``xtunitroot ips`` t-bar     -2.0685         -2.0685        exact
``xtunitroot ips`` Z         -4.2953         -4.2953        exact
``xtunitroot llc`` t         -21.7694        -21.7694       exact
``xtunitroot llc`` t*        -15.1701        -15.1701       exact
===========================  =============  ==============  =============

Four departures from the P9 implementation plan are deliberate and are documented
here rather than buried in a default:

1. **``xtgls, panels(heteroskedastic)`` is not pooled OLS.**  The plan states the
   coefficients "must equal pooled OLS exactly" and offers that as a self-check.
   Stata disagrees: on the fixture data OLS gives x1 = .7533126 while ``xtgls``
   gives .6798471, because FGLS reweights each panel by its own estimated residual
   variance.  The plan's identity holds only when every panel shares one residual
   variance.  This module implements the real two-step FGLS estimator and the test
   file pins the OLS identity on a homoskedastic panel, where it genuinely holds.

2. **``xtpcse`` applies no small-sample factor.**  The plan specifies
   ``N/(N-k) * T/(T-1)``.  ``[XT] xtpcse`` Methods and formulas gives
   ``V(b) = (X'X)^-1 X'Omega X (X'X)^-1`` with ``Omega = Sigma kron I`` and no
   scalar correction, and that is what reproduces Stata's ``e(V)`` to 3e-12; the
   plan's factor would inflate both standard errors by 8.2%.

3. **The IPS and LLC statistics are reproduced exactly, not approximated.**  Both
   need published look-up tables (IPS 2003 tables 2-3, LLC 2002 table 2).  Those
   tables are transcribed below from Stata's own ado sources, so the statistics
   match instead of being replaced by an unrelated normal approximation.

4. **Stata's ``xtunitroot`` returns its statistics in ``r()``, not ``e()``.**  This
   module returns a :class:`PanelUnitRootResult` dataclass rather than
   ``StataResults``, because a unit-root test has no coefficient vector and no
   covariance matrix.  Forcing it into ``StataResults`` would mean inventing an
   ``e(b)`` that Stata never produces.

Known gaps that are *not* closed
--------------------------------
* ``xtgls`` implements ``panels(iid)``, ``panels(heteroskedastic)`` and
  ``panels(correlated)``.  ``corr(ar1)`` / ``corr(psar1)`` and the ``igls``
  iteration are rejected with :class:`westata.errors.UnsupportedError` instead of
  being fitted as something else.
* ``xtpcse`` implements the no-autocorrelation case (Stata's default).
  ``correlation(ar1)``/``(psar1)``, which replace OLS by Prais-Winsten, are
  rejected.
* ``xtivreg`` implements ``fe`` and ``re`` (G2SLS).  ``be``, ``fd`` and Baltagi's
  ``ec2sls`` are rejected -- ``ec2sls`` specifically, so it cannot silently return
  G2SLS numbers under its own name.
* ``xtunitroot`` implements balanced panels with no cross-sectional demeaning.
  ``trend``, ``noconstant``, ``demean`` and information-criterion lag selection are
  rejected.  Unbalanced panels raise ``ConsistencyError`` rather than silently
  using whichever rows happen to line up.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from westata.errors import ConsistencyError, UnsupportedError
from westata.formula.factor import build_design
from westata.results.base import StataResults
from westata.estimators.discrete import _cluster_meat as _discrete_cluster_meat
from westata.estimators.least_squares import ols_coefficients
from westata.results.serialisation import ResultSerialisation

__all__ = ["PanelGls", "PanelIVRegress", "PanelPcse", "PanelUnitroot", "PanelUnitRootResults",
           "SingularSigmaWarning"]


class SingularSigmaWarning(UserWarning):
    """The estimated error covariance is singular, so the GLS solution is not unique.

    Emitted by :class:`PanelGls` when ``Sigma`` has rank below its dimension, which happens with
    ``panels(correlated)`` when there are more panels than periods. Stata reports the same condition
    in its output as "results are based on a generalized inverse of a singular matrix"; this warning
    is the same message delivered in a form a program can catch.

    It exists because the alternative -- silently returning a pseudo-inverse solution -- produces a
    number that looks like an estimate, carries no unique value, and differs from Stata by more than
    an order of magnitude without any indication that the question was ill-posed.

    Notes
    -----
    Mirrors the condition Stata's ``xtgls`` reports for a singular ``Sigma``
    ("results are based on a generalized inverse of a singular matrix"). The
    generalized inverse used by :class:`PanelGls` reproduces Stata's ``e(b)``
    to 4.4e-08 and ``e(V)`` to 5.4e-07 on the 30x6 reference panel (see the
    :class:`PanelGls` Notes); the warning itself is not an independently
    measured result.

    See Also
    --------
    PanelGls : ``xtgls`` estimator that emits this warning.

    Examples
    --------
    Pseudocode (not executed)::

        with warnings.catch_warnings(record=True) as caught:
            result = model.fit()  # Stata: xtgls y x, panels(correlated)
        any(isinstance(w.message, SingularSigmaWarning) for w in caught)
    """


# --------------------------------------------------------------------- helpers
def _entity_groups(groups: Any) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(codes, sizes)`` for a panel identifier.

    ``codes`` run ``0..n_entities-1`` in sorted-label order, matching the order
    ``_as_frame`` produces, so that ``np.add.at`` aggregation over ``codes`` is
    the same as the panel-by-panel loop Stata performs.
    """

    values = np.asarray(groups).reshape(-1)
    if values.size == 0:
        raise ConsistencyError("the panel identifier is empty")
    codes, _ = pd.factorize(pd.Series(values), sort=True)
    codes = np.asarray(codes, dtype=int)
    if codes.min() < 0:
        raise ConsistencyError(
            "the panel identifier contains missing values; every observation "
            "must belong to a panel"
        )
    return codes, np.bincount(codes)


def _group_slices(codes: np.ndarray) -> list[np.ndarray]:
    """Row positions of each panel, in ascending panel order."""

    order = np.argsort(codes, kind="stable")
    sorted_codes = codes[order]
    boundaries = np.flatnonzero(np.diff(sorted_codes)) + 1
    return [np.sort(chunk) for chunk in np.split(order, boundaries)]


def _as_2d(value: Any, name: str, nobs: int) -> np.ndarray:
    """Coerce ``value`` to an ``nobs x k`` float array."""

    array = np.asarray(value, dtype=float)
    if array.ndim == 1:
        array = array.reshape(-1, 1)
    if array.ndim != 2:
        raise ValueError(f"{name} must be one- or two-dimensional; got {array.ndim}")
    if array.shape[0] != nobs:
        raise ValueError(f"{name} has {array.shape[0]} rows but the sample has {nobs}")
    return array


def _ols(design: np.ndarray, response: np.ndarray) -> np.ndarray:
    """Delegate to the one least-squares implementation (R6.1)."""

    return ols_coefficients(design, response)


def _rank_check(X: np.ndarray, names: Sequence[str], command: str) -> None:
    """Reject a rank-deficient design instead of returning arbitrary estimates."""

    rank = int(np.linalg.matrix_rank(X))
    if rank < X.shape[1]:
        raise ConsistencyError(
            f"{command}: the regressor matrix is rank deficient (rank {rank} < "
            f"{X.shape[1]} columns); drop the collinear regressor from {list(names)}"
        )


def _within(array: np.ndarray, codes: np.ndarray, sizes: np.ndarray) -> np.ndarray:
    """Within transform, Stata's ``w_it - w_i. + wbar``.

    Carrying the grand mean is what ``[XT] xtivreg`` writes and what makes the
    transform a projection (so ``theta = 0`` is a genuine limit of the
    random-effects one).  A within-transformed constant is exactly zero either
    way, so the slopes are unaffected; only the constant's own estimate differs,
    and that is recovered from the entity means afterwards, as Stata does.
    """

    array = np.asarray(array, dtype=float)
    if array.ndim == 1:
        array = array.reshape(-1, 1)
    grand = array.mean(axis=0)
    sums = np.zeros((sizes.size, array.shape[1]), dtype=float)
    np.add.at(sums, codes, array)
    means = sums / sizes[:, None]
    return array - means[codes] + grand


def _quasi_demean(
    array: np.ndarray, codes: np.ndarray, sizes: np.ndarray, theta: float
) -> np.ndarray:
    """Random-effects GLS transform ``w*_it = w_it - theta * w_i.``."""

    array = np.asarray(array, dtype=float)
    if array.ndim == 1:
        array = array.reshape(-1, 1)
    if theta == 0.0:
        return array.copy()
    sums = np.zeros((sizes.size, array.shape[1]), dtype=float)
    np.add.at(sums, codes, array)
    means = sums / sizes[:, None]
    return array - theta * means[codes]


def _two_stage(design: np.ndarray, instruments: np.ndarray, y: np.ndarray) -> np.ndarray:
    """2SLS: regress ``y`` on the projection of ``design`` onto ``instruments``."""

    projected = instruments @ np.linalg.lstsq(instruments, design, rcond=None)[0]
    return _ols(projected, y)


def _align_gls_weights(
    weights: Any,
    original: pd.DataFrame,
    kept_frame: pd.DataFrame,
    command: str,
) -> pd.Series:
    """Put the caller's weights onto the ESTIMATION rows, in the caller's row order.

    ``_as_frame`` SORTS the frame by ``(entity, time)``, and ``_listwise`` then drops rows.
    Both steps reorder or shorten the data, so a weight array carried over positionally would
    be attached to the wrong observations -- and on a balanced panel the length still matches,
    so nothing would raise.  Anchoring the weights to ``original.index`` first and reindexing
    onto ``kept_frame.index`` afterwards is what keeps them on the right rows.
    """

    if isinstance(weights, pd.Series):
        aligned = weights.astype(float)
        if not aligned.index.equals(original.index):
            if aligned.reindex(original.index).isna().any():
                raise ConsistencyError(
                    f"{command}: the weight Series does not cover every row of the data"
                )
            aligned = aligned.reindex(original.index)
    else:
        values = np.asarray(weights, dtype=float).reshape(-1)
        if values.size != len(original):
            raise ConsistencyError(
                f"{command}: weights have {values.size} entries but the data have "
                f"{len(original)} rows"
            )
        aligned = pd.Series(values, index=original.index)
    target = kept_frame.index
    if not all(label in aligned.index for label in target):
        raise ConsistencyError(
            f"{command}: the weight Series does not cover the estimation sample"
        )
    return aligned.reindex(target)


def _as_frame(data: pd.DataFrame, *, entity: str, time: str | None, command: str) -> pd.DataFrame:
    """Sort ``data`` by ``(entity, time)`` after validating the panel columns."""

    if not isinstance(data, pd.DataFrame):
        raise TypeError("data must be a pandas DataFrame")
    if len(data) == 0:
        raise ConsistencyError(f"{command}: the panel is empty")
    # ``time`` is optional for the estimators that never need the period ordering
    # (xtivreg, xtgls, xtpcse); when it is given it is validated and sorted on, and
    # when it is omitted only ``entity`` is checked.  xtunitroot requires it,
    # because the tests are defined over the period grid.
    columns = [entity] if time is None else [entity, time]
    missing = [name for name in columns if name not in data.columns]
    if missing:
        raise ConsistencyError(
            f"{command}: column(s) {missing} not found in data; available "
            f"columns: {list(data.columns)}"
        )
    frame = data.sort_values(columns, kind="stable")
    # Only an (entity, time) pair is required to be unique.  Without ``time`` the
    # frame is one row per observation, so repeated entity labels are the norm and
    # a duplicate check would reject every well-formed long panel.
    if time is not None:
        duplicated = frame[columns].duplicated()
        if bool(duplicated.any()):
            first = frame.loc[duplicated, columns].iloc[0]
            label = ", ".join(repr(first[name]) for name in columns)
            raise ConsistencyError(
                f"{command}: the panel has repeated (entity, time) cells, e.g. "
                f"({label}); every entity-time pair must be unique"
            )
    return frame


def _listwise(frame: pd.DataFrame, columns: Sequence[str], command: str) -> pd.DataFrame:
    """Drop rows missing any used column (Stata's default behaviour)."""

    present = [name for name in columns if name in frame.columns]
    if not present:
        return frame
    keep = frame[present].notna().all(axis=1)
    kept = frame.loc[keep]
    if len(kept) == 0:
        raise ConsistencyError(
            f"{command}: no observations remain after listwise deletion of "
            "missing values"
        )
    return kept


def _panel_labels(frame: pd.DataFrame, entity: str, command: str) -> tuple[np.ndarray, np.ndarray]:
    """Group codes plus panel sizes, from a frame sorted by ``(entity, time)``."""

    codes, sizes = _entity_groups(frame[entity].to_numpy())
    if sizes.size < 2:
        raise ConsistencyError(f"{command} needs at least 2 panels; got {sizes.size}")
    return codes, sizes


def _panel_periods(frame: pd.DataFrame, time: str | None, command: str) -> np.ndarray | None:
    """The time index per row, needed to match periods across panels."""

    if time is None:
        return None
    if time not in frame.columns:
        raise ConsistencyError(
            f"{command}: time column {time!r} not found in the data; available "
            f"columns: {list(frame.columns)}"
        )
    return frame[time].to_numpy()


def _formula_tokens(formula: str) -> list[str]:
    """Bare identifiers appearing in a formula (used for listwise deletion)."""

    stripped = formula
    for separator in ("~", "+", ":", "*", "(", ")", "-", "="):
        stripped = stripped.replace(separator, " ")
    out: list[str] = []
    for token in stripped.split():
        if token and (token[0].isalpha() or token[0] == "_"):
            out.append(token)
    return out


def _stata_name(name: str) -> str:
    """Map a patsy column name onto Stata's label for the same parameter."""

    return "_cons" if _is_constant(name) else str(name)


def _is_constant(name: str) -> bool:
    """Whether a parameter name denotes the intercept in either vocabulary."""

    return str(name).strip().lower() in ("intercept", "_cons", "const")


def _corr(a: np.ndarray, b: np.ndarray) -> float:
    """Pearson correlation, ``NaN`` when either series is constant."""

    a = np.asarray(a, dtype=float).reshape(-1)
    b = np.asarray(b, dtype=float).reshape(-1)
    if a.size < 2:
        return float("nan")
    da = a - a.mean()
    db = b - b.mean()
    denom = math.sqrt(float(da @ da) * float(db @ db))
    if denom <= 0.0:
        return float("nan")
    return float(float(da @ db) / denom)


def _corr2(a: np.ndarray, b: np.ndarray) -> float:
    """Squared correlation, which is how ``[XT] xtivreg`` defines its R2s."""

    value = _corr(a, b)
    return float("nan") if not np.isfinite(value) else float(value**2)


def _gaussian_loglik(rss: float, nobs: int) -> float:
    """Gaussian log-likelihood at the ML variance (Stata's ``e(ll)``)."""

    if nobs <= 0 or not np.isfinite(rss) or rss <= 0:
        return float("nan")
    return float(-0.5 * nobs * (math.log(2.0 * math.pi) + math.log(rss / nobs) + 1.0))


#: ``cov_type`` spellings that mean Stata's ``vce(robust)`` for ``xtivreg``.
#:
#: ``hc1``/``clustered`` are accepted as aliases because the rest of the package
#: accepts them; ``hc2``/``hc3`` are deliberately NOT, because they are finite-sample
#: leverage corrections Stata never computes here, and silently mapping them onto
#: ``vce(robust)`` would print a number Stata would not.
_XTIVREG_ROBUST_COV_TYPES = frozenset({"robust", "hc0", "hc1"})
_XTIVREG_CLUSTER_COV_TYPES = frozenset({"cluster", "clustered"})


def _reject_cov_type(cov_type: str | None, command: str) -> str:
    """Validate ``cov_type`` for the GLS family (``xtgls``); only ``nonrobust``.

    ``xtivreg`` no longer routes through this helper -- it accepts robust and
    cluster -- so the message names only the estimator that still refuses.
    """

    if cov_type is None:
        return "nonrobust"
    key = str(cov_type).strip().lower()
    if key in ("nonrobust", "unadjusted", "conventional"):
        return "nonrobust"
    if key in ("robust", "hc0", "hc1", "hc2", "hc3", "cluster", "clustered", "hac"):
        raise UnsupportedError(
            f"{command}: cov_type={cov_type!r} is not implemented. Stata offers "
            "vce(robust)/vce(cluster) here, but returning the conventional VCE "
            "under a robust label would misstate the inference."
        )
    raise ValueError(
        f"Unknown cov_type {cov_type!r}; supported values for {command} are: nonrobust"
    )


def _xtivreg_cov_type(cov_type: str | None) -> str:
    """Validate ``xtivreg``'s ``cov_type`` and return its canonical spelling.

    Accepts ``nonrobust`` (Stata's ``vce(conventional)``), ``robust`` and
    ``cluster``.  Anything else -- including the leverage corrections ``hc2``/``hc3``
    and ``hac``, which Stata's ``xtivreg`` does not offer -- raises a message naming
    what IS supported rather than silently returning the conventional VCE.
    """

    if cov_type is None:
        return "nonrobust"
    key = str(cov_type).strip().lower()
    if key in ("nonrobust", "unadjusted", "conventional"):
        return "nonrobust"
    if key in _XTIVREG_ROBUST_COV_TYPES:
        return "robust"
    if key in _XTIVREG_CLUSTER_COV_TYPES:
        return "cluster"
    raise ValueError(
        f"xtivreg: cov_type={cov_type!r} is not supported; supported values are: "
        "nonrobust, robust, cluster"
    )


# ------------------------------------------------------------------- formulas
def _split_iv_formula(formula: str) -> tuple[str, list[str], list[str], list[str]]:
    """Split ``"y ~ w1 + w2 + (endog = z1 + z2)"`` into its four pieces.

    patsy has no grammar for a parenthesised instrument block, so the block is
    located textually and removed before anything reaches patsy.  Everything else
    (factor expansion, ``C()``, interactions) is left to :func:`build_design`,
    which is the same delegation :mod:`westata.estimators.iv` performs.

    Returns
    -------
    (depvar, exog, endog, instruments):
        The dependent variable and the three term lists, as raw formula terms
        (``"x1:x2"``, ``"C(region)"``) rather than resolved columns.
    """

    if not isinstance(formula, str) or "~" not in formula:
        raise ConsistencyError(
            f"xtivreg: formula must be two-sided (contain '~'), got {formula!r}"
        )
    lhs, rhs = formula.split("~", 1)
    depvar = lhs.strip()
    if not depvar:
        raise ConsistencyError("xtivreg: the formula has an empty left-hand side")

    if "(" not in rhs:
        raise ConsistencyError(
            "xtivreg: the formula must contain an instrument block, as in "
            "'y ~ w + (endog = z)'"
        )
    before, rest = rhs.split("(", 1)
    if ")" not in rest:
        raise ConsistencyError("xtivreg: the instrument block is missing its closing ')'")
    inside, after = rest.split(")", 1)
    if after.strip():
        raise ConsistencyError(
            f"xtivreg: the instrument block must come last, found {after.strip()!r} "
            "after it"
        )
    if "=" not in inside:
        raise ConsistencyError(
            "xtivreg: the instrument block must be '(endog = instruments)'"
        )
    endog_part, instrument_part = inside.split("=", 1)

    def terms(text: str) -> list[str]:
        return [piece.strip() for piece in text.split("+") if piece.strip()]

    exog = terms(before)
    endog = terms(endog_part)
    instruments = terms(instrument_part)
    if not endog:
        raise ConsistencyError(
            "xtivreg: the instrument block names no endogenous regressor; use "
            "'y ~ x' when there is nothing to instrument"
        )
    if not instruments:
        raise ConsistencyError(
            "xtivreg: no instruments were supplied for the endogenous "
            f"regressor(s) {endog}"
        )
    if len(instruments) < len(endog):
        raise ConsistencyError(
            f"xtivreg: {len(endog)} endogenous regressor(s) need at least as many "
            f"instruments; got {len(instruments)}"
        )
    return depvar, exog, endog, instruments


def _design_from_terms(
    terms: list[str], frame: pd.DataFrame, *, intercept: bool, command: str
) -> tuple[np.ndarray, list[str]]:
    """Build a design matrix from already-split formula terms."""

    if not terms:
        if intercept:
            return np.ones((len(frame), 1)), ["Intercept"]
        return np.empty((len(frame), 0)), []
    rhs = " + ".join(terms)
    if not intercept:
        rhs = f"{rhs} - 1"
    placeholder = frame.iloc[:, 0]
    frame_eval = frame.assign(__westata_lhs=placeholder)
    try:
        X, names, kept = build_design(f"__westata_lhs ~ {rhs}", frame_eval)
    except Exception as exc:  # noqa: BLE001 - patsy raises several types
        raise ConsistencyError(
            f"{command}: cannot build the design matrix for {rhs!r}: {exc}"
        ) from exc
    if len(kept) != len(frame):
        raise ConsistencyError(
            f"{command}: the design matrix dropped rows, which means the data "
            "should have been filtered before the model was built"
        )
    return np.asarray(X, dtype=float), list(names)


#: ``e(title)`` per ``xtivreg`` method -- the banner each prints. Measured from live runs.
_XTIVREG_TITLES = {
    "fe": "Fixed-effects (within) IV regression",
    "re": "G2SLS random-effects IV regression",
}


def _xtivreg_cluster_meat(
    scores: np.ndarray, groups: np.ndarray
) -> tuple[np.ndarray, int]:
    """``sum_g (sum_{i in g} s_i)(sum_{i in g} s_i)'`` and the cluster count ``G``.

    Delegates to :func:`westata.estimators.discrete._cluster_meat` rather than
    keeping a third copy of the same five lines: ``R6.1`` flagged exactly that, and
    a lightly different loop here is how two "robust" VCEs silently stop agreeing.
    Imported at module scope because ``discrete`` does not import ``panel_iv``, so
    there is no cycle (``tobit`` imports it inside a method only because it sits on
    the other side of one).
    """

    return _discrete_cluster_meat(np.asarray(scores, dtype=float),
                                  np.asarray(groups).reshape(-1))


# ------------------------------------------------------------------- xtivreg
class _FirstStageCarrier:
    """Minimal carrier for :func:`render_first_stage`, which reads only ``iv_structure``.

    The renderer is written against a fitted IV result; the panel model keeps its arrays separately, so this
    adapter presents them in the shape the renderer expects. Sharing the renderer rather than re-implementing
    the table here is what stops the two ``first`` blocks from drifting apart.
    """

    __slots__ = ("iv_structure", "cov_type")

    def __init__(self, structure: dict[str, Any], cov_type: str = "robust") -> None:
        self.iv_structure = structure
        # `render_first_stage` reads `result.cov_type` to choose the VCE of each first-stage refit. Stata's
        # `xtivreg ..., first` prints a G2SLS table -- `Wald chi(2)` and `z`, not `F` and `t` -- which is the
        # robust/likelihood form, so the carrier declares `robust` rather than the OLS default.
        self.cov_type = cov_type


class PanelIVRegress:
    """Panel instrumental variables (Stata ``xtivreg``), ``fe`` and ``re``.

    Stata option mapping: ``fe``/``re`` select the estimator (``method=``),
    ``vce(conventional)``/``vce(robust)``/``vce(cluster panelvar)`` map to
    ``cov_type`` (``robust`` is the panel-clustered VCE; ``HC0``/``HC2``/``HC3``
    are rejected), ``first`` maps to Stata's ``first``, and ``small`` maps to
    Stata's (no-op here) ``small``.

    ``fe`` (within 2SLS)
        The within transform is applied to the dependent variable, the exogenous
        regressors, the endogenous regressors **and the instruments**.  The last
        one is the trap: an instrument that is not demeaned still carries the
        entity effect, so the projection would re-absorb part of the fixed effect
        the transform was meant to remove.  Stata then reports the conventional
        VCE rescaled by ``(N - K) / (N - n - K + 1)`` -- the ``n - 1`` estimated
        means correction (``[XT] xtivreg`` Methods and formulas).  The within
        transform removes the constant, so ``_cons`` is recovered afterwards from
        the entity means, ``ybar - xbar'b``.

    ``re`` (G2SLS)
        Swamy-Arora variance components give
        ``theta = 1 - sqrt(sigma_e^2 / (T sigma_u^2 + sigma_e^2))``; everything,
        again including the instruments, is quasi-demeaned before 2SLS.  The
        conventional VCE is ``e'e/(N-K)`` on the transformed regression.

    Parameters
    ----------
    endog : array-like
        Dependent variable in observation order.
    exog : array-like
        Exogenous regressors (including the constant).
    endog_regressors : array-like
        Endogenous regressors instrumented by ``instruments``.
    instruments : array-like
        Excluded instruments.
    exog_names : sequence of str
        Names of the exogenous columns.
    endog_names : sequence of str
        Names of the endogenous regressors.
    instrument_names : sequence of str
        Names of the excluded instruments.
    codes : numpy.ndarray
        Panel (entity) codes, one per observation.
    sizes : numpy.ndarray
        Number of observations per panel.
    method : {'fe', 're'}, default='fe'
        Estimator. Enum source: the ``method`` check in
        ``westata.estimators.panel_iv.PanelIVRegress.__init__`` (``"fe"``/``"re"``
        only; ``be``/``fd``/``ec2sls`` are refused). ``from_formula`` defaults
        to ``"re"``.
    model_data : pandas.DataFrame or None, optional
        Retained estimation frame.

    Attributes
    ----------
    _stata_command : str
        ``"xtivreg"``.

    See Also
    --------
    PanelGls : ``xtgls`` panel GLS.
    PanelPcse : ``xtpcse`` panel-corrected standard errors.

    Notes
    -----
    Mirrors Stata's ``xtivreg`` and follows ``[XT] xtivreg`` Methods and
    formulas. On the fixture data (100 firms x 7 years) StataNow 19.5 reports
    ``fe``: endog 1.102058 (se .0694014), w .5391216 (se .0502034), _cons 1.014978
    (se .0387732); ``re``: endog 1.120466 (se .065102), w .5286517
    (se .0482393), _cons 1.014533 (se .0486261).  westata reproduces all twelve
    coefficients and standard errors to the printed precision. Formula syntax
    is ``"y ~ w + (endog = z)"`` (see the module docstring).

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelIVRegress.from_formula("y ~ w + (x = z)", data, entity="id", method="fe")
        result = model.fit(cov_type="robust")  # Stata: xtivreg y w (x = z), fe vce(robust)
        result.params, result.bse
    """

    _stata_command = "xtivreg"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        endog_regressors: Any,
        instruments: Any,
        *,
        exog_names: Sequence[str],
        endog_names: Sequence[str],
        instrument_names: Sequence[str],
        codes: np.ndarray,
        sizes: np.ndarray,
        method: str = "fe",
        model_data: pd.DataFrame | None = None,
    ) -> None:
        y = np.asarray(endog, dtype=float).reshape(-1)
        self._y = y
        self._X = _as_2d(exog, "exog", y.size)
        self._W = _as_2d(endog_regressors, "endog_regressors", y.size)
        self._Zx = _as_2d(instruments, "instruments", y.size)
        self._codes = np.asarray(codes, dtype=int)
        self._sizes = np.asarray(sizes, dtype=int)
        self._exog_names = list(exog_names)
        self._endog_names = list(endog_names)
        self._instrument_names = list(instrument_names)
        normalized = str(method).strip().lower()
        if normalized in ("be", "between", "fd", "first-difference", "ec2sls"):
            raise UnsupportedError(
                f"xtivreg: method={method!r} is not implemented; only 'fe' and "
                "'re' are. Stata's be/fd transformations and Baltagi's ec2sls "
                "instrument set are not approximated by a nearby estimator."
            )
        if normalized not in ("fe", "re"):
            raise UnsupportedError(
                f"xtivreg: method must be 'fe' or 're', got {method!r}"
            )
        self._method = normalized
        self._model_data = model_data

    def _first_stage_report(self) -> str:
        """Stata's ``xtivreg ..., first`` block: the first-stage regression, printed ABOVE the main table.

        MEASURED on StataNow 19.5 (200 rows, 20 panels, ``xtivreg y x (w = z), first``)::

            First-stage G2SLS regression
                                                     Number of obs    =        200
                                                     Wald chi(2)      =        194
                                                     Prob > chi2      =     0.0000

            ------------------------------------------------------------------------------
                       w | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
            -------------+----------------------------------------------------------------
                       x |   .4971344   .0551486     9.01   0.000      .389045    .6052237
                       z |   .5339349   .0525847    10.15   0.000     .4308707     .636999
                   _cons |   .0395597   .0530506     0.75   0.456    -.0644177     .143537
            ------------------------------------------------------------------------------

        THE FIRST STAGE IS A LEVELS REGRESSION, not a within one. Measured both ways against those numbers:
        levels OLS of ``w`` on ``x``, ``z`` and a constant gives 0.0395597 / 0.4971344 / 0.5339349 (exact), while
        the within transform gives 0.0 / 0.4808922 / 0.5176542 -- which differs and would still look plausible.
        """

        from westata.estimators.first_stage_table import render_first_stage

        # `_X` holds the exogenous design WITH its constant and does NOT include the excluded instruments,
        # so the instruments are pulled from the retained frame by name.
        exog = np.asarray(self._X, dtype=float)
        frame = self._model_data
        instruments = np.column_stack(
            [np.asarray(frame[name], dtype=float) for name in self._instrument_names]
        )
        # `render_first_stage` is the SAME renderer `IV2SLS ..., first` uses, so the two commands cannot
        # drift; it reads an `iv_structure` mapping, assembled here from the panel model's own arrays.
        stub = _FirstStageCarrier(
            {
                "exog": exog,
                "endog": np.asarray(self._W, dtype=float),
                "instruments": instruments,
                "exog_names": list(self._exog_names),
                "instrument_names": list(self._instrument_names),
                "endog_names": list(self._endog_names),
            }
        )
        body = render_first_stage(stub)
        return "First-stage G2SLS regression" + chr(10) + body

    # -------------------------------------------------------------- builders
    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str | None = None,
        method: str = "re",
        subset: Any = None,
    ) -> "PanelIVRegress":
        """Build an ``xtivreg`` model from ``"y ~ w + (endog = z)"``.

        Rows with missing values are dropped listwise across the dependent
        variable, both regressor blocks, the excluded instruments and the panel
        identifiers, matching Stata's default handling.

        Parameters
        ----------
        formula : str
            Two-sided formula with an instrument block, e.g.
            ``"y ~ w + (endog = z)"``.
        data : pandas.DataFrame
            Long panel frame carrying the panel identifiers.
        entity : str
            Panel identifier column (Stata's ``xtset`` panel variable).
        time : str or None, optional
            Time identifier column; optional for this estimator.
        method : {'re', 'fe'}, default='re'
            Estimator. Enum source: the ``method`` check in
            ``westata.estimators.panel_iv.PanelIVRegress.__init__``
            (``"fe"``/``"re"`` only).
        subset : array-like or None, optional
            Row mask or labels selecting the estimation sample (Stata ``if``/``in``).

        Returns
        -------
        PanelIVRegress
            An unfitted model; call :meth:`fit` to estimate.

        Notes
        -----
        Mirrors Stata's ``xtivreg`` formula syntax; listwise deletion of the
        referenced variables matches Stata's default handling. The fitted
        results are measured against captured StataNow 19.5 output (see the
        class Notes).

        Examples
        --------
        Pseudocode (not executed)::

            model = PanelIVRegress.from_formula(
                "y ~ w + (x = z)", data, entity="id", method="fe"
            )  # Stata: xtivreg y w (x = z), fe
        """

        if subset is not None:
            data = data.loc[subset]
        command = "xtivreg"
        depvar, exog_terms, endog_terms, instrument_terms = _split_iv_formula(formula)
        frame = _as_frame(data, entity=entity, time=time, command=command)
        referenced = [depvar]
        for block in (exog_terms, endog_terms, instrument_terms):
            referenced.extend(_formula_tokens(" ".join(block)))
        frame = _listwise(frame, referenced, command)

        X, exog_names = _design_from_terms(exog_terms, frame, intercept=True, command=command)
        W, endog_names = _design_from_terms(endog_terms, frame, intercept=False, command=command)
        Z_extra, instrument_names = _design_from_terms(
            instrument_terms, frame, intercept=False, command=command
        )
        # The instrument matrix is [exogenous regressors, excluded instruments],
        # which is exactly what Stata's "Exogenous: w z" footer reports.
        Z_full = np.column_stack([X, Z_extra])
        all_instrument_names = exog_names + instrument_names

        if len(endog_names) != W.shape[1]:  # pragma: no cover - build_design is 1:1
            raise ConsistencyError(
                "xtivreg: the endogenous block did not expand to a column per term"
            )
        _rank_check(np.column_stack([X, W]), exog_names + endog_names, command)
        _rank_check(Z_full, all_instrument_names, command)

        codes, sizes = _panel_labels(frame, entity, command)
        model = cls(
            frame[depvar].to_numpy(dtype=float),
            X,
            W,
            Z_extra,
            exog_names=exog_names,
            endog_names=endog_names,
            instrument_names=instrument_names,
            codes=codes,
            sizes=sizes,
            method=method,
            # KEEP THE CALLER'S LABELS, as in linear.py: the reset was only ever needed for positional indexing, and
            # discarding the labels broke the mapping from a residual back to its row -- the job Stata's e(sample) does.
            model_data=frame.copy(),
        )
        # The panel header names the grouping variable ("Group variable: unit"); without
        # this the row printed blank.
        model._entity_name = str(entity)
        # ``e(depvar)`` heads the coefficient table's row-name column; likewise blank
        # without it.
        model._depvar_name = str(depvar)
        return model

    # ------------------------------------------------------ variance components
    def _means(self, array: np.ndarray) -> np.ndarray:
        """Entity means of a column block."""

        sums = np.zeros((self._sizes.size, array.shape[1]), dtype=float)
        np.add.at(sums, self._codes, array)
        return sums / self._sizes[:, None]

    def _variance_components(self) -> tuple[float, float]:
        """Swamy-Arora ``(sigma2_e, sigma2_u)`` for the G2SLS transform.

        ``sigma2_e`` is the within 2SLS residual variance with Stata's
        ``N - n - K + 1`` degrees of freedom.  ``sigma2_u`` comes from the between
        2SLS residuals: ``sigma2_b = sum_i u_bi^2 / (n - K)`` and
        ``sigma2_u = sigma2_b - sigma2_e / T``, the balanced-panel form of the
        manual's ``(sum u_bi^2 - (n - K) sigma2_e) / (N - r)``.
        """

        nobs = self._y.size
        n_entities = self._sizes.size
        K = self._X.shape[1] + self._W.shape[1]

        y_w = _within(self._y, self._codes, self._sizes).reshape(-1)
        design_w = np.column_stack(
            [_within(self._X, self._codes, self._sizes), _within(self._W, self._codes, self._sizes)]
        )
        instruments_w = np.column_stack(
            [_within(self._X, self._codes, self._sizes), _within(self._Zx, self._codes, self._sizes)]
        )
        df_within = nobs - n_entities - K + 1
        if df_within <= 0:
            raise ConsistencyError(
                f"xtivreg, re: no residual degrees of freedom in the within "
                f"regression (N={nobs}, n_entities={n_entities}, K={K})"
            )
        resid_w = y_w - design_w @ _two_stage(design_w, instruments_w, y_w)
        sigma2_e = float(resid_w @ resid_w) / df_within

        y_b = self._means(self._y.reshape(-1, 1)).reshape(-1)
        design_b = np.column_stack([self._means(self._X), self._means(self._W)])
        instruments_b = np.column_stack([self._means(self._X), self._means(self._Zx)])
        n_params = design_b.shape[1]
        if n_entities - n_params <= 0:
            raise ConsistencyError(
                "xtivreg, re: the between regression has no residual degrees of "
                f"freedom (n_entities={n_entities}, K={n_params}); the "
                "random-effects variance components are not identified"
            )
        resid_b = y_b - design_b @ _two_stage(design_b, instruments_b, y_b)
        sigma2_b = float(resid_b @ resid_b) / (n_entities - n_params)
        t_bar = float(nobs) / float(n_entities)
        sigma2_u = max(sigma2_b - sigma2_e / t_bar, 0.0)
        return sigma2_e, sigma2_u

    def _theta(self) -> float:
        """The RE quasi-demeaning factor (balanced panel)."""

        sigma2_e, sigma2_u = self._variance_components()
        if sigma2_u <= 0.0 or sigma2_e <= 0.0:
            return 0.0
        t_bar = float(self._y.size) / float(self._sizes.size)
        return float(1.0 - math.sqrt(sigma2_e / (t_bar * sigma2_u + sigma2_e)))

    # ------------------------------------------------------------------- fit
    def fit(
        self,
        cov_type: str = "nonrobust",
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        maxiter: int = 100,
        strict: bool = False,
        first: bool = False,
        small: bool = False,
    ) -> StataResults:
        """Estimate ``xtivreg`` and return a Stata-conformant result.

        ``cov_type`` accepts ``"nonrobust"`` (Stata's ``vce(conventional)``),
        ``"robust"`` and ``"cluster"``; any other value raises a ``ValueError`` that
        names the three supported spellings. ``"cluster"`` needs
        ``cov_kwds={"groups": <one label per observation>}``. Stata's
        ``vce(robust)`` for ``xtivreg`` **is** ``vce(cluster panelvar)`` -- that is
        measured, not assumed; see :meth:`_robust_cov` for the evidence -- so
        ``cov_type="robust"`` clusters on the panel id implicitly and must not be
        given ``cov_kwds``.

        Parameters
        ----------
        cov_type : {'nonrobust', 'robust', 'cluster'}, default='nonrobust'
            Stata ``vce()``. Global source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this estimator accepts
            only ``nonrobust``/``unadjusted``/``conventional``, ``robust`` (with
            the aliases ``hc0``/``hc1`` from
            ``westata.estimators.panel_iv._XTIVREG_ROBUST_COV_TYPES``), and
            ``cluster``/``clustered`` (``_XTIVREG_CLUSTER_COV_TYPES``). ``hc2``/
            ``hc3``/``hac`` are rejected. ``robust`` is Stata's panel-clustered
            ``vce(robust)``; ``HC0`` here is accepted as an alias for that
            clustered VCE, NOT a heteroskedasticity-only sandwich.
        cov_kwds : mapping or None, optional
            ``{"groups": <one label per observation>}`` required for
            ``cov_type="cluster"``.
        ssc : Any or None, optional
            Unused; accepted for signature compatibility (closed-form 2SLS).
        maxiter : int, default=100
            Unused; accepted for signature compatibility.
        strict : bool, default=False
            Unused; accepted for signature compatibility.
        first : bool, default=False
            Stata's ``first``: expose the first-stage G2SLS regression.
        small : bool, default=False
            Stata's ``small``; a measured no-op here (the panel VCE already
            carries the small-sample adjustment).
        level : float or None, optional
            Confidence level for reporting intervals; a fraction in (0, 1) or a
            Stata-style percentage in (1, 100); validated by
            ``westata._level.normalize_level``. Stata equivalent: ``level(#)``.

        Returns
        -------
        StataResults
            Coefficients (``params``), standard errors (``bse``), p-values
            (``pvalues``), covariance (``cov``), and ``e()`` scalars (``e``:
            ``N``, ``N_g``, ``theta``/``sigma_u`` for ``re``, absorbed F test
            for ``fe``), plus the transformed ``design_matrix``.

        Raises
        ------
        ValueError
            Unsupported ``cov_type`` or missing cluster labels.
        UnsupportedError
            A ``method`` other than ``fe``/``re`` was chosen at construction.

        Notes
        -----
        Mirrors Stata's ``xtivreg`` and follows ``[XT] xtivreg`` Methods and
        formulas. Coefficients and standard errors reproduce captured StataNow
        19.5 output to the printed precision on the fixture (see the class
        Notes). ``maxiter``/``strict``/``ssc`` exist so the call signature matches
        the other panel estimators; this estimator is closed-form.

        Examples
        --------
        Pseudocode (not executed)::

            result = model.fit(cov_type="cluster", cov_kwds={"groups": ids})
            # Stata: xtivreg y w (x = z), fe vce(cluster id)
            result.params, result.bse
        """

        # `small` IS ACCEPTED BECAUSE STATS ACCEPTS IT, AND IT CHANGES NOTHING HERE. MEASURED on
        # StataNow 19.5 (30 x 8 panel):
        #
        #     xtivreg y w (x = z), re                 b .5578955  se .1011660   t 5.51
        #     xtivreg y w (x = z), re small           b .5578955  se .1011660   t 5.51
        #     xtivreg y w (x = z), fe small           same as fe
        #     xtivreg y w (x = z), fe small vce(robust)  same as fe vce(robust)
        #
        # so it is a no-op in every specification -- the panel VCE already carries its small-sample
        # adjustment. Refusing it would reject a command Stata runs; ignoring it silently would hide
        # that the argument is unread.
        _ = small
        canonical = _xtivreg_cov_type(cov_type)
        del ssc, maxiter, strict

        nobs = self._y.size
        K = self._X.shape[1] + self._W.shape[1]
        n_entities = self._sizes.size
        theta = 0.0

        if self._method == "fe":
            y_t = _within(self._y, self._codes, self._sizes).reshape(-1)
            X_t = _within(self._X, self._codes, self._sizes)
            W_t = _within(self._W, self._codes, self._sizes)
            Z_t = _within(self._Zx, self._codes, self._sizes)
            # Stata's within transform is ``w_it - w_i. + wbar``, which maps a
            # constant column to a column of ones, NOT to zero.  The constant is
            # therefore an estimated parameter of the within 2SLS regression and is
            # reported directly -- this is why Stata prints _cons 1.014978 with a
            # standard error.  (A plain entity-demeaning would annihilate it; that
            # is a different transform and does not reproduce Stata's e(V).)
            names_x = list(self._exog_names)
            has_constant = any(str(name).lower() == "intercept" for name in names_x)
            df_rz = nobs - n_entities - K + 1
            if df_rz <= 0:
                raise ConsistencyError(
                    f"xtivreg, fe: no residual degrees of freedom "
                    f"(N={nobs}, n_entities={n_entities}, K={K})"
                )
            design = np.column_stack([X_t, W_t])
            instruments = np.column_stack([X_t, Z_t])
            _rank_check(instruments, names_x + self._instrument_names, "xtivreg, fe")
            beta = _two_stage(design, instruments, y_t)
            resid = y_t - design @ beta
            # [XT] xtivreg, fe reports V = (N - K)/(N - n - K + 1) * V_IV, where V_IV
            # is the 2SLS VCE from the within regression.  Writing V_IV out,
            # V = (N-K)/(N-n-K+1) * [rss/(N-K)] * (X'PzX)^-1 = rss/(N-n-K+1) * bread,
            # so the two degrees-of-freedom conventions cancel and only df_rz
            # survives.  Applying both factors separately would inflate every
            # standard error by sqrt((N-K)/df_rz) -- measured at 1.0796 on the
            # fixture, i.e. 8% too large.
            sigma2 = float(resid @ resid) / df_rz
            scale = 1.0
            level_design = np.column_stack([self._X, self._W])
            constant = 0.0
        else:
            theta = self._theta()
            y_t = _quasi_demean(self._y, self._codes, self._sizes, theta).reshape(-1)
            X_t = _quasi_demean(self._X, self._codes, self._sizes, theta)
            W_t = _quasi_demean(self._W, self._codes, self._sizes, theta)
            Z_t = _quasi_demean(self._Zx, self._codes, self._sizes, theta)
            names_x = list(self._exog_names)
            has_constant = any(str(name).lower() == "intercept" for name in names_x)
            design = np.column_stack([X_t, W_t])
            instruments = np.column_stack([X_t, Z_t])
            _rank_check(instruments, names_x + self._instrument_names, "xtivreg, re")
            beta = _two_stage(design, instruments, y_t)
            resid = y_t - design @ beta
            df_rz = nobs - K
            if df_rz <= 0:
                raise ConsistencyError(
                    f"xtivreg, re: no residual degrees of freedom (N={nobs}, K={K})"
                )
            sigma2 = float(resid @ resid) / df_rz
            scale = 1.0
            level_design = np.column_stack([self._X, self._W])
            constant = 0.0

        projected = instruments @ np.linalg.lstsq(instruments, design, rcond=None)[0]
        bread = np.linalg.inv(projected.T @ projected)
        cov = scale * sigma2 * bread
        cov = (cov + cov.T) / 2.0
        params = np.asarray(beta, dtype=float)
        # Stata labels the constant ``_cons``; patsy calls it ``Intercept``.  The
        # reported names follow Stata so downstream tables line up with the fixture.
        names = [_stata_name(name) for name in list(names_x) + list(self._endog_names)]

        n_clust = n_entities
        if canonical != "nonrobust":
            cov, n_clust = self._robust_cov(
                canonical, cov_kwds, design=design, projected=projected, resid=resid,
                nobs=nobs, n_params=K,
            )

        fitted = level_design @ beta + constant
        resid_levels = self._y - fitted
        rss = float(resid_levels @ resid_levels)

        e = self._stata_scalars(
            nobs=nobs,
            params=params,
            names=names,
            fitted=fitted,
            resid_levels=resid_levels,
            rss=rss,
            cov=cov,
            theta=theta,
            n_entities=n_entities,
            cov_type=canonical,
            n_clust=n_clust,
        )

        _fitted = StataResults(
            params=params,
            param_names=names,
            cov=cov,
            resid=resid,
            fittedvalues=fitted,
            nobs=int(nobs),
            df_resid=float(df_rz),
            df_model=float(len(names) - (1 if has_constant else 0)),
            dist="z",
            model_name=f"{self._stata_command}, {self._method}",
            cov_type=canonical,
            e=e,
            design_matrix=(design, names),
            model_data=self._model_data,
        )
        if first:
            _fitted.first_stage_report = self._first_stage_report()  # type: ignore[attr-defined]
        return _fitted

    # ------------------------------------------------------ robust covariance
    def _robust_cov(
        self,
        cov_type: str,
        cov_kwds: Mapping[str, Any] | None,
        *,
        design: np.ndarray,
        projected: np.ndarray,
        resid: np.ndarray,
        nobs: int,
        n_params: int,
    ) -> tuple[np.ndarray, int]:
        """Stata's ``vce(robust)`` / ``vce(cluster)`` sandwich for ``xtivreg``.

        The estimator is 2SLS, so with ``A = (X'P_Z X)^-1`` and ``u`` the residual
        of the transformed regression::

            V = factor * A (sum_i u_i^2 z_i z_i') A            per-observation meat
            V = factor * A (sum_g S_g S_g') A                  S_g = sum_{i in g} u_i z_i

        where ``z_i`` is row ``i`` of the *projected* design ``P_Z X`` -- the same
        matrix the bread inverts, because the 2SLS score is ``z_i u_i`` and not
        ``x_i u_i``.  Getting that wrong reproduces neither the level nor even the
        shape of Stata's ``e(V)``.

        MEASURED: Stata's ``vce(robust)`` for ``xtivreg`` clusters on the PANEL ID.
        Two independent readings, both from a live StataNow 19.5 run:

        1. ``vce(robust)`` and ``vce(cluster firm)`` return **byte-identical**
           ``e(V)`` on the 100 x 7 fixture (max relative difference 0.0); the only
           macro that differs is ``e(vce)`` itself ("robust" vs "cluster").
        2. Both print Stata's ``(Std. err. adjusted for 100 clusters in firm)`` and
           both store ``e(N_clust) = 100`` -- the number of PANELS, not 700.

        The factor is also MEASURED, by rebuilding the sandwich at Stata's own
        printed estimates and solving for the scalar each printed SE implies::

            factor = (N - 1)/(N - K) * G/(G - 1)

        with ``N = 700`` observations, ``K = 3`` reported parameters and ``G`` the
        number of clusters.  That is ``1.012999434807`` for the fixture's
        ``vce(robust)`` -- the textbook ``N/(N-K)`` would be ``1.0043041607`` and
        ``n/(n-1)`` (the tobit/NB1 answer) ``1.0014306152``; neither reproduces any
        printed SE.  Solving ``V_stata / V_raw`` element by element returns the SAME
        scalar over all nine entries of ``e(V)`` (max relative residual 4.6e-16 for
        fe, 2.9e-15 for re), so one scalar explains all of them.

        Confirmed by sweeping the design space, not just the fixture: with a coarser
        ``vce(cluster region)`` (G = 10) the solved scalar moves to ``1.114299378288``
        and ``(N-1)/(N-K) * G/(G-1)`` follows it exactly (delta 1.3e-15); adding a
        regressor (K = 4) moves it to ``1.014454893765`` and the formula follows
        (delta 1.1e-15); and on an UNBALANCED 35-panel data set (N = 233, G = 35)
        the same formula reproduces ``e(V)`` to 1.3e-15.  Twelve specifications in
        all, fe and re, robust and cluster, worst deviation 8.2e-15.

        Note the contrast with the CONVENTIONAL VCE above, which carries Stata's
        ``N - n - K + 1`` correction.  The robust one does not: it replaces that
        whole 1/df block with ``(N-1)/(N-K)``, which is why the robust standard
        error of ``_cons`` (0.0024465) is so much smaller than the conventional one
        (0.0387732) -- the within-transformed constant is nearly collinear with the
        entity effects, so the conventional VCE inflates it and the cluster-robust
        one does not.
        """

        kwds = dict(cov_kwds or {})
        if cov_type == "robust":
            if kwds:
                raise ValueError(
                    "xtivreg: cov_type='robust' is Stata's vce(robust), which for "
                    "xtivreg already clusters on the panel variable; do not pass "
                    "cov_kwds. Use cov_type='cluster' with cov_kwds={'groups': ...} "
                    "to cluster on a different variable."
                )
            groups = np.asarray(self._codes).reshape(-1)
        else:
            # ``groups`` is the spelling the rest of the package uses; accept
            # ``clusters``/``cluster`` too so a caller cannot be surprised by a
            # KeyError on a synonym the sibling estimators accept.
            groups = None
            for key in ("groups", "clusters", "cluster"):
                if key in kwds:
                    groups = np.asarray(kwds.pop(key)).reshape(-1)
                    break
            unexpected = sorted(kwds)
            if unexpected:
                raise ValueError(
                    f"xtivreg: cov_kwds has unexpected key(s) {unexpected}; "
                    "cov_type='cluster' only consumes 'groups'"
                )
            if groups is None:
                raise ValueError(
                    "xtivreg: cov_type='cluster' needs cov_kwds={'groups': ...}. "
                    "Pass one label per OBSERVATION (not per panel), e.g. "
                    "cov_kwds={'groups': frame['region']} -- and note that "
                    "cov_type='robust' already clusters on the panel variable."
                )
            if groups.size != nobs:
                raise ValueError(
                    f"xtivreg: cov_kwds['groups'] has {groups.size} entries but the "
                    f"model has {nobs} observations"
                )

        scores = np.asarray(resid, dtype=float).reshape(-1, 1) * np.asarray(
            projected, dtype=float
        )
        meat, n_clust = _xtivreg_cluster_meat(scores, groups)
        if n_clust < 2:
            raise ConsistencyError(
                f"xtivreg: a cluster-robust covariance needs at least 2 clusters; "
                f"got {n_clust}"
            )
        bread = np.linalg.inv(projected.T @ projected)
        factor = (nobs - 1.0) / (nobs - n_params) * n_clust / (n_clust - 1.0)
        cov = factor * (bread @ meat @ bread)
        return (cov + cov.T) / 2.0, n_clust

    # ------------------------------------------------------------- e() scalars
    def _absorbed_f_test(self, slopes: np.ndarray) -> tuple[float, float]:
        """``e(F_f)`` / ``e(p_f)`` -- Stata's "F test that all u_i=0" for ``xtivreg, fe``.

        Transcribed from ``xtivreg.ado:437-458`` and ``:653``.

        The piece that needed measuring is ``end1_tpb`` (ado:375-377): ``predict xb`` plus
        ``predict u`` from ``xtreg <endog> <exog> <inst>, fe``. Measured element by element
        in Stata, that sum is exactly the within-transformed first-stage fitted value --
        ``_within`` in this module already computes ``w - w_i. + wbar``, which carries the
        grand mean. Verified: the within variation of ``xb+u`` matches
        ``_b[x]*x - mean(_b[x]*x)`` to 1.1e-16, and its constant part equals mean(x2)
        = .09701106.

        With that:
            rss_rlm = OLS of y on (end1_tpb, exog), levels, with a constant
            rss_ulm = within regression of the same design
            e(rss)  = within residual at the FITTED slopes (100.26647)
            F_f     = ((rss_rlm - rss_ulm) / e(rss)) * (df_rz / df_a)

        Verified end to end: 1.102521626 against Stata's 1.1025216.
        """

        y = self._y.reshape(-1)
        groups = int(self._codes.max()) + 1
        df_a = groups - 1
        df_rz = y.size - groups - (self._X.shape[1] + self._W.shape[1]) + 1
        if df_a <= 0 or df_rz <= 0:
            return float("nan"), float("nan")

        # (1) end1_tpb = xb + u from ``xtreg <endog> <exog> <inst>, fe``.
        #
        # MEASURED, not assumed: ``predict xb`` there is the first-stage fit evaluated at
        # the ORIGINAL levels plus the constant --
        #     xb = _b[x1]*x1 + _b[z]*z + _b[_cons]
        # verified against Stata element by element (.2351778323 vs .23517783). And
        # ``predict u`` is a GROUP CONSTANT (the same value for every row of an entity,
        # -.84101409 throughout group 1), so ``xb + u`` is the level fit shifted by the
        # group effect.
        instruments = np.column_stack([self._X, self._Zx])
        inst_within = _within(instruments, self._codes, self._sizes)
        endog_within = _within(self._W, self._codes, self._sizes)
        first_beta = np.linalg.lstsq(inst_within, endog_within, rcond=None)[0]
        # Level fit of the first stage, using the ORIGINAL regressors (``self._X`` carries
        # the constant column, so the intercept is part of this product).
        level_fit = instruments @ first_beta
        # ``u`` is the group effect: the within residual's group mean, constant per entity.
        within_resid = self._W - level_fit
        group_effect = self._means(within_resid)
        end1_tpb = level_fit + group_effect[self._codes]

        design = np.column_stack([end1_tpb, self._X])

        # (2) levels regression, WITH a constant.
        levels = np.column_stack([np.ones_like(y), design])
        beta_r = np.linalg.lstsq(levels, y, rcond=None)[0]
        resid_r = (y - levels @ beta_r).reshape(-1)
        rss_rlm = float(resid_r @ resid_r)

        # (3) within regression of the same design -- the DEPENDENT variable is y, not the
        # endogenous regressor. Using endog_within here gave F = 0.0053.
        y_within = _within(y.reshape(-1, 1), self._codes, self._sizes)
        design_w = _within(design, self._codes, self._sizes)
        beta_u = np.linalg.lstsq(design_w, y_within, rcond=None)[0]
        resid_u = (y_within - design_w @ beta_u).reshape(-1)
        rss_ulm = float(resid_u @ resid_u)

        # (4) e(rss): within residual at the FITTED slopes, again against y.
        main_w = _within(np.column_stack([self._X, self._W]), self._codes, self._sizes)
        resid_main = (
            y_within - main_w @ np.asarray(slopes, dtype=float).reshape(-1, 1)
        ).reshape(-1)
        rss_main = float(resid_main @ resid_main)
        if not np.isfinite(rss_main) or rss_main <= 0:
            return float("nan"), float("nan")

        f_f = ((rss_rlm - rss_ulm) / rss_main) * (df_rz / df_a)
        return float(f_f), float(stats.f.sf(f_f, df_a, df_rz))

    def _stata_scalars(
        self,
        *,
        nobs: int,
        params: np.ndarray,
        names: list[str],
        fitted: np.ndarray,
        resid_levels: np.ndarray,
        rss: float,
        cov: np.ndarray,
        theta: float,
        n_entities: int,
        cov_type: str = "nonrobust",
        n_clust: int | None = None,
    ) -> dict[str, Any]:
        """Build the ``e()`` scalars for the fitted model."""

        y = self._y
        ybar = self._means(y.reshape(-1, 1)).reshape(-1)
        fbar = self._means(fitted.reshape(-1, 1)).reshape(-1)
        # [XT] xtivreg R2 definitions: within = corr(fitted - fbar, y - ybar)^2,
        # between = corr(fbar, ybar)^2, overall = corr(fitted, y)^2.
        r2_w = _corr2(fitted - fbar[self._codes], y - ybar[self._codes])
        r2_b = _corr2(fbar, ybar)
        r2_o = _corr2(fitted, y)

        ebar = self._means(resid_levels.reshape(-1, 1)).reshape(-1)
        t_bar = float(nobs) / float(n_entities)
        sigma2_between = float(np.mean(ebar**2))
        sigma2_within = float(np.sum((resid_levels - ebar[self._codes]) ** 2)) / max(
            nobs - n_entities, 1
        )
        sigma_u = math.sqrt(max(sigma2_between - sigma2_within / t_bar, 0.0))
        total = sigma_u**2 + sigma2_within
        rho = sigma_u**2 / total if total > 0.0 else float("nan")

        # Stata's sums of squares for xtivreg: tss is the centred overall total
        # and tss_within / tss_between the within and between totals, so that
        # rss + mss = tss and r2_w / r2_b / r2_o follow from them.  All three
        # were computable from the quantities above but were not stored.
        tss = float(np.sum((y - y.mean()) ** 2))
        tss_within = float(np.sum((y - ybar[self._codes]) ** 2))
        tss_between = float(np.sum(nobs / n_entities * (ybar - y.mean()) ** 2))

        slope_index = [i for i, name in enumerate(names) if not _is_constant(name)]
        has_constant = len(slope_index) != len(names)
        df_m = len(slope_index)
        if slope_index:
            b_s = params[slope_index]
            cov_s = cov[np.ix_(slope_index, slope_index)]
            try:
                wald = float(b_s @ np.linalg.solve(cov_s, b_s))
            except np.linalg.LinAlgError:
                wald = float("nan")
        else:  # pragma: no cover - a model with only a constant
            wald = float("nan")

        # Stata's e(rmse): for fe the within regression's residual RMSE, for re the
        # transformed regression's.  Both are reported by the fitted regression.
        rmse_denominator = nobs - len(names)
        e: dict[str, Any] = {
            "N": int(nobs),
            "N_g": int(n_entities),
            # ``e(title)``: measured per method --
            #   xtivreg ..., fe -> "Fixed-effects (within) IV regression"
            #   xtivreg ..., re -> "G2SLS random-effects IV regression"
            "title": _XTIVREG_TITLES.get(
                str(getattr(self, "_method", "") or "").strip().lower(), ""
            ),
            # The panel header's "Group variable:" row reads this macro.
            # ``e(depvar)`` heads the coefficient table's row-name column.
            "depvar": str(getattr(self, "_depvar_name", "") or ""),
            "group": str(getattr(self, "_entity_name", "") or ""),
            # e(df_m) is the number of *reported* parameters other than the
            # constant.  For xtivreg, re this is exactly Stata's value (2 for the
            # fixture).  Stata's xtivreg, fe additionally counts the absorbed
            # entity effects here (102 for the fixture); that number describes the
            # within regression's dimensionality rather than the reported table, so
            # westata keeps the reported-parameter convention and documents the
            # difference instead of returning a df that matches neither e(rank) nor
            # the number of rows in e(b).
            "df_m": float(len(names) - (1 if has_constant else 0)),
            "df_r": float(nobs - len(names)) if self._method == "re" else float(nobs - len(names) - (n_entities - 1)),
            "rank": int(len(names)),
            "r2": r2_w if self._method == "fe" else r2_o,
            "r2_w": r2_w,
            "r2_o": r2_o,
            "r2_b": r2_b,
            "rmse": float(math.sqrt(rss / rmse_denominator))
            if rmse_denominator > 0
            else float("nan"),
            "rss": float(rss),
            "mss": tss - rss,
            "tss": tss,
            "tss_within": tss_within,
            "tss_between": tss_between,
            "chi2": wald,
            "chi2type": "Wald",
            "p": float(stats.chi2.sf(wald, df_m))
            if df_m and np.isfinite(wald)
            else float("nan"),
            "sigma_u": sigma_u,
            "sigma_e": math.sqrt(max(sigma2_within, 0.0)),
            "rho": rho,
            "corr": _corr(fitted, y),
            "method": self._method,
            "g_min": int(self._sizes.min()),
            "g_avg": t_bar,
            "g_max": int(self._sizes.max()),
            "ll": _gaussian_loglik(rss, nobs),
        }
        # ``e(vce)``/``e(vcetype)``/``e(clustvar)``/``e(N_clust)``, all MEASURED from
        # live Stata on the 100 x 7 fixture:
        #
        #   xtivreg ..., fe              -> e(vce)="conventional", vcetype/clustvar absent,
        #                                   e(N_clust)=100, e(rank)=3
        #   xtivreg ..., fe vce(robust)  -> e(vce)="robust", vcetype="Robust",
        #                                   clustvar="firm", e(N_clust)=100, e(rank)=2
        #   xtivreg ..., fe vce(cluster firm) -> e(vce)="cluster", the same vcetype/
        #                                   clustvar/N_clust, e(rank)=2
        #
        # ``e(N_clust)`` is 100 on ALL FOUR fits, including the conventional one and
        # including ``vce(cluster region)``'s sibling below: Stata stores the PANEL
        # count there, not the cluster count.  ``e(rank)`` drops from 3 to 2 on the
        # robust fits because Stata's ``_post_vce_rank`` counts the rank of the
        # robust VCE, which drops the near-singular within-transformed constant.
        # westata keeps ``e(rank)`` at the number of reported parameters on every
        # fit: it is ``len(e(b))``, which is what API_CONVENTIONS R4 requires of the
        # surface and what test_panel_iv.py:850 already asserts
        # (``e(df_m) == e(rank) - 1``).  The number is reported here rather than
        # copied because copying it would break that documented identity.
        e["vce"] = "conventional" if cov_type == "nonrobust" else cov_type
        if cov_type != "nonrobust":
            e["vcetype"] = "Robust"
            # Stata names the variable it clustered on.  For ``vce(robust)`` that is
            # the panel variable itself -- the estimator clustered on it implicitly.
            e["clustvar"] = str(getattr(self, "_entity_name", "") or "")
            e["_cluster_names"] = [e["clustvar"]] if e["clustvar"] else []
        if n_clust is not None:
            e["N_clust"] = int(n_clust)
        if self._method == "re":
            e["theta"] = float(theta)
        else:
            # ``params`` ends with the constant; the within residual uses the slopes only.
            _n_slopes = self._X.shape[1] + self._W.shape[1]
            _f_f, _p_f = self._absorbed_f_test(
                np.asarray(params, dtype=float)[:_n_slopes]
            )
            if np.isfinite(_f_f):
                e["F_f"] = float(_f_f)
                e["p_f"] = float(_p_f)
                # ``e(df_a)``: the F test's numerator d.o.f. (groups - 1), which the header
                # row prints as "F(19, 78)".
                e["df_a"] = float(int(self._codes.max()) + 1 - 1)
                # The two lists Stata prints after the closing rule:
                #   Endogenous: x2
                #   Exogenous:  x1 z
                e["endog"] = [str(_n) for _n in self._endog_names]
                e["exog"] = [
                    str(_n) for _n in self._exog_names if str(_n) != "Intercept"
                ] + [
                    str(_n)
                    for _n in getattr(
                        self, "_instrument_names", getattr(self, "_inst_names", [])
                    )
                ]
        return e


# --------------------------------------------------------------------- xtgls
class PanelGls:
    """Panel GLS (Stata ``xtgls``) with a Kronecker error structure.

    ``[XT] xtgls`` Methods and formulas defines ``Omega = Sigma_{m x m} kron
    I_{T_i x T_i}`` with ``Sigma_ij = e_i'e_j / T`` estimated from **OLS**
    residuals, and the estimator as

    .. math:: \\hat\\beta = (X'\\hat\\Omega^{-1} X)^{-1} X'\\hat\\Omega^{-1} y,
              \\qquad V(\\hat\\beta) = (X'\\hat\\Omega^{-1} X)^{-1}.

    This is a *two-step* FGLS, not OLS: the panel-specific variances reweight each
    panel, so the coefficients move whenever those variances are correlated with
    the regressors.  The P9 plan asserts that ``panels(heteroskedastic)`` "must
    equal pooled OLS exactly"; that holds only when all panels share one residual
    variance.  On the fixture data OLS gives x1 = .7533126 and Stata's ``xtgls``
    gives .6798471.  westata follows Stata and the manual, and the test file pins
    the OLS identity on a homoskedastic panel where it really does hold.

    ``panels(iid)``, ``panels(heteroskedastic)`` and ``panels(correlated)`` are
    implemented.  ``corr(ar1)``/``corr(psar1)`` and ``igls`` raise
    :class:`westata.errors.UnsupportedError`: they change the estimator, not a
    display option, so a "nearby" answer would be wrong in a way the user could
    not see.

    Singular Sigma: Stata's own g2-inverse, reproduced
    --------------------------------------------------
    With ``panels(correlated)`` and fewer periods than panels, ``Sigma`` is ``m x m``
    with rank at most ``T``, so ``Omega = Sigma kron I`` is singular.  Stata prints

    .. code-block:: text

        Note: when the number of panels is greater than or equal to the number
              of periods, results are based on a generalized inverse of a
              singular matrix.

    and this class raises :class:`SingularSigmaWarning` with the same explanation.

    WHICH generalized inverse is a measured fact.  ``xtgls.ado:357`` is
    ``mat `Ei' = syminv(`E')``; ``syminv()`` is an alias of ``invsym()``, a SYMMETRIC SWEEP
    that keeps the largest remaining pivots and zeroes whole rows and columns -- a g2-inverse,
    not the Moore-Penrose one.  :func:`syminv` reproduces it.

    An earlier version of this class used ``numpy.linalg.pinv`` and documented the
    disagreement as irreducible.  That reasoning was wrong in a specific, instructive way:
    it argued that no generalized inverse could produce Stata's ``b`` because Stata's ``b``
    left a nonzero score under "the" normal equations -- but the score was computed against
    the PSEUDO-INVERSE, so the argument only showed that pinv and Stata differ.  MEASURED on
    the 30x6 reference panel: the sweep reproduces ``e(b)`` to ``4.4e-08`` and ``e(V)`` to
    ``5.4e-07``, while pinv is 21% away on the slopes; and of the ``C(30,6) = 593,775``
    possible rank-6 pivot sets exactly ONE matches, so the rule is identified rather than
    fitted.  Stata's manual still notes ``T >= m`` for VALID results, which the warning says.

    Parameters
    ----------
    endog : array-like
        Dependent variable in observation order.
    exog : array-like
        Regressors.
    codes : numpy.ndarray
        Panel (entity) codes, one per observation.
    sizes : numpy.ndarray
        Number of observations per panel.
    param_names : sequence of str
        Names of the regressors.
    panels : {'iid', 'heteroskedastic', 'correlated'}, default='iid'
        Stata ``panels()`` disturbance structure. Enum source:
        ``westata.estimators.panel_iv._normalize_panels`` (aliases
        independent/homo/hetero/corr resolve to these three).
    corr : {'independent', 'ar1'}, default='independent'
        Stata ``corr()`` within-panel structure. Enum source:
        ``westata.estimators.panel_iv._normalize_gls_corr``; ``psar1`` is a
        recognised Stata value but is refused here (a different block structure).
    nmk : bool, default=False
        Stata's ``nmk`` (no McRae?) display/reporting switch; stored only.
    rhotype : {'regress', 'freg', 'tscorr', 'dw'}, default='regress'
        Stata ``rhotype()`` for the per-panel AR(1) coefficient. Enum source:
        ``westata.estimators.panel_iv._RHOTYPES`` (Stata also accepts
        ``nagar``/``theil``, refused here).
    force : bool, default=False
        Stata ``force``: fit time-dependent correlation structures on a panel
        that is not regularly spaced.
    weights : array-like or None, optional
        Stata ``[aw=...]``; only ``aweight`` is accepted (r101 otherwise).
    weight_type : {'aweight'}, optional
        Enum source: ``westata.data.weights.WEIGHT_TYPES``; this estimator
        accepts only ``aweight`` (``westata.estimators.panel_iv._GL_S_WEIGHT_TYPES``).
    model_data : pandas.DataFrame or None, optional
        Retained estimation frame.

    Attributes
    ----------
    _stata_command : str
        ``"xtgls"``.

    See Also
    --------
    PanelPcse : ``xtpcse`` panel-corrected standard errors.
    SingularSigmaWarning : Emitted when ``Sigma`` is singular.

    Notes
    -----
    Mirrors Stata's ``xtgls`` and ``[XT] xtgls`` Methods and formulas. The
    two-step FGLS follows Stata's Kronecker error structure; on the 30x6
    reference panel the singular-``Sigma`` sweep reproduces ``e(b)`` to 4.4e-08
    and ``e(V)`` to 5.4e-07. ``corr(ar1)``/``corr(psar1)`` and ``igls`` are
    refused rather than approximated.

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelGls.from_formula("y ~ x1", data, entity="id", panels="heteroskedastic")
        result = model.fit()  # Stata: xtgls y x1, panels(heteroskedastic)
        result.params, result.e["sigma"]
    """

    _stata_command = "xtgls"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        codes: np.ndarray,
        sizes: np.ndarray,
        *,
        param_names: Sequence[str],
panels: str = "iid",
        corr: str = "independent",
        nmk: bool = False,
        rhotype: str = "regress",
        force: bool = False,
        weights: Any = None,
        weight_type: str | None = None,
        model_data: pd.DataFrame | None = None,
    ) -> None:
        y = np.asarray(endog, dtype=float).reshape(-1)
        self._y = y
        self._X = _as_2d(exog, "exog", y.size)
        self._codes = np.asarray(codes, dtype=int)
        self._sizes = np.asarray(sizes, dtype=int)
        self._param_names = list(param_names)
        self._panels = _normalize_panels(panels)
        self._corr = _normalize_gls_corr(corr)
        self._nmk = bool(nmk)
        # `xtgls ..., rhotype()` selects the per-panel AR(1) formula. Stata's default is `regress`
        # (MEASURED: e(rhotype) reports "regress" when the option is absent).
        _rhotype_key = str(rhotype).strip().lower()
        if _rhotype_key not in ("regress", "freg", "tscorr", "dw"):
            raise UnsupportedError(
                f"xtgls: rhotype={rhotype!r} is not implemented; supported are 'regress' (the "
                "default), 'freg', 'tscorr' and 'dw'. Stata also accepts 'nagar' and 'theil', "
                "which are refused rather than guessed."
            )
        self._rhotype = _rhotype_key
        # `force` overrides the equally-spaced requirement of the time-dependent structures.
        self._force = bool(force)
        self._model_data = model_data
        self._weights = _xtgls_weight_values(weights, y.size)
        self._resolved_weight_type = _xtgls_weight_type(weight_type, weights)
        if weights is not None and self._weights is not None:
            self._weight_mean = float(self._weights.mean()) if self._weights.size else 0.0
            if self._resolved_weight_type == "aweight" and self._weight_mean <= 0.0:
                raise ConsistencyError(
                    "xtgls: aweights average to zero, so the standardisation Stata performs "
                    "(weight/mean(weight)) cannot be formed"
                )
            self._weight_expression = (
                f"= {weights.name}" if isinstance(weights, pd.Series) and weights.name else ""
            )
        else:
            self._weight_mean = 1.0
            self._weight_expression = ""

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str | None = None,
panels: str = "iid",
        corr: str = "independent",
        nmk: bool = False,
        rhotype: str = "regress",
        force: bool = False,
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> "PanelGls":
        """Build an ``xtgls`` model from a formula and a panel frame.

        Parameters
        ----------
        formula : str
            Two-sided patsy formula, e.g. ``"y ~ x1"``.
        data : pandas.DataFrame
            Long panel frame carrying the panel identifiers.
        entity : str
            Panel identifier column (Stata's ``xtset`` panel variable).
        time : str or None, optional
            Time identifier column; required for time-dependent ``corr()``
            unless ``force=True``.
        panels : {'iid', 'heteroskedastic', 'correlated'}, default='iid'
            Stata ``panels()`` structure. Enum source:
            ``westata.estimators.panel_iv._normalize_panels``.
        corr : {'independent', 'ar1'}, default='independent'
            Stata ``corr()`` structure. Enum source:
            ``westata.estimators.panel_iv._normalize_gls_corr``; ``psar1`` is
            recognised but refused here.
        nmk : bool, default=False
            Stata ``nmk`` switch; stored only.
        rhotype : {'regress', 'freg', 'tscorr', 'dw'}, default='regress'
            Stata ``rhotype()``. Enum source:
            ``westata.estimators.panel_iv._RHOTYPES``.
        force : bool, default=False
            Stata ``force``: fit a time-dependent structure on a panel whose
            time variable is not regularly spaced.
        subset : array-like or None, optional
            Row mask or labels selecting the estimation sample (Stata ``if``/``in``).
        weights : array-like or None, optional
            Stata ``[aw=...]``; only ``aweight`` is accepted.
        weight_type : {'aweight'} or None, optional
            Enum source: ``westata.data.weights.WEIGHT_TYPES``; this estimator
            accepts only ``aweight``.

        Returns
        -------
        PanelGls
            An unfitted model; call :meth:`fit` to estimate.

        Notes
        -----
        Mirrors Stata's ``xtgls``; listwise deletion matches Stata's default
        handling, and the fitted results follow ``[XT] xtgls`` Methods and
        formulas (see the class Notes for measured agreement).

        Examples
        --------
        Pseudocode (not executed)::

            model = PanelGls.from_formula(
                "y ~ x1", data, entity="id", panels="correlated", corr="ar1"
            )  # Stata: xtgls y x1, panels(correlated) corr(ar1)
        """

        if subset is not None:
            data = data.loc[subset]
        command = "xtgls"
        frame = _as_frame(data, entity=entity, time=time, command=command)
        lhs = formula.split("~", 1)[0].strip()
        if lhs not in frame.columns:
            raise ConsistencyError(f"xtgls: column {lhs!r} not found in the data")
        frame = _listwise(frame, [lhs, *_formula_tokens(formula)], command)
        X, names, kept = build_design(formula, frame)
        kept_frame = frame.loc[kept]
        if len(kept_frame) != len(frame):
            raise ConsistencyError(
                "xtgls: the design matrix dropped rows; filter the data first"
            )
        # Weights describe the SURVIVING rows, so they are reindexed onto ``kept`` rather
        # than onto the frame the caller passed: listwise deletion above may have dropped
        # rows, and handing over a longer array would either raise or -- worse -- misalign
        # silently when the dropped rows happen to keep the length equal.
        weight_values = weights
        if weights is not None:
            weight_values = _align_gls_weights(weights, data, kept_frame, command)
        codes, sizes = _panel_labels(kept_frame, entity, command)
        # THE EQUALLY-SPACED CHECK APPLIES ONLY TO THE TIME-DEPENDENT STRUCTURES.
        # `xtgls.sthlp:190-198`: corr(ar1)/psar1 need a constant time step; `force` overrides.
        _corr_key = _normalize_gls_corr(corr)
        if _corr_key in ("ar1", "psar1") and not force:
            if not _time_is_regularly_spaced(kept_frame, entity, time):
                raise ConsistencyError(
                    "xtgls: the time variable is not regularly spaced, so the "
                    f"corr({_corr_key}) structure cannot be fit. Stata raises r(459) here; "
                    "pass force=True to fit anyway, assuming the lags from the time ordering "
                    "are appropriate."
                )
        model = cls(
            kept_frame[lhs].to_numpy(dtype=float),
            X,
            codes,
            sizes,
            param_names=names,
            panels=panels,
            corr=corr,
            nmk=nmk,
            rhotype=rhotype,
            force=force,
            weights=weight_values,
            weight_type=weight_type,
            model_data=kept_frame.reset_index(drop=True),
        )
        # The design block names these; without them its Group/Time rows printed ".".
        model._entity_name = str(entity)
        model._time_name = "" if time is None else str(time)
        model._depvar_name = lhs
        return model

    # ------------------------------------------------------------------- fit
    def fit(
        self,
        cov_type: str = "nonrobust",
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        maxiter: int = 100,
        strict: bool = False,
    ) -> StataResults:
        """Two-step feasible GLS; Stata ``xtgls``.

        OLS residuals give ``Sigma``; ``Sigma`` is then inverted through the
        Kronecker structure and used to re-estimate ``beta``.  No iteration
        happens -- Stata's ``igls`` is unsupported.

        Parameters
        ----------
        cov_type : {'nonrobust'}, default='nonrobust'
            Stata ``vce()``. Global source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this estimator accepts
            only ``nonrobust``/``unadjusted``/``conventional``. Stata offers
            ``vce(robust)``/``vce(cluster)`` here, but the conventional VCE is
            returned under no other label; all other values raise
            :class:`~westata.errors.UnsupportedError`.
        cov_kwds : mapping or None, optional
            Unused; accepted for signature compatibility.
        ssc : Any or None, optional
            Unused; accepted for signature compatibility.
        maxiter : int, default=100
            Unused; accepted for signature compatibility (no iteration).
        strict : bool, default=False
            Unused; accepted for signature compatibility.
        level : float or None, optional
            Confidence level for reporting intervals; a fraction in (0, 1) or a
            Stata-style percentage in (1, 100); validated by
            ``westata._level.normalize_level``. Stata equivalent: ``level(#)``.

        Returns
        -------
        StataResults
            Coefficients (``params``), standard errors (``bse``), p-values
            (``pvalues``), covariance (``cov``), and ``e()`` scalars (``e``:
            ``N``, ``N_g``, ``sigma``/``rho`` from the panel structure, Wald
            chi-square), plus the ``design_matrix``.

        Raises
        ------
        UnsupportedError
            A non-``nonrobust`` ``cov_type``, or a structure such as
            ``corr(psar1)``/``panels()`` variants that are not implemented.

        Notes
        -----
        Mirrors Stata's ``xtgls`` and ``[XT] xtgls`` Methods and formulas. The
        singular-``Sigma`` generalized inverse reproduces captured StataNow 19.5
        output (``e(b)`` to 4.4e-08, ``e(V)`` to 5.4e-07 on the 30x6 panel).

        Examples
        --------
        Pseudocode (not executed)::

            result = model.fit()  # Stata: xtgls y x1, panels(heteroskedastic)
            result.params, result.bse
        """

        del cov_kwds, ssc, maxiter, strict
        canonical = _reject_cov_type(cov_type, "xtgls")

        nobs, k = self._X.shape
        n_entities = int(self._sizes.size)

        # aweight: Stata TRANSFORMS THE DATA and then runs the unweighted estimator on it.
        # ``xtgls.ado:121-152`` is explicit -- ``gen double www = <exp>``, ``replace www =
        # www/r(mean)`` (standardise to mean 1), then ``gen double varname = var*sqrt(www)``
        # for every variable, the constant column becoming ``gen double cons = sqrt(www)``,
        # and finally ``replace www = 1`` so that every later step (including the Sigma
        # estimate) is effectively unweighted.  Nothing else is weighted: e(N) stays at the
        # row count, e(df_pear) keeps its N-k-n_cv formula, and the weight does NOT have to be
        # constant within a panel (unlike xtreg).
        #
        # Multiplying every column -- the constant included -- by sqrt(w/mean(w)) reproduces
        # that transform exactly, because Stata's replacement constant IS sqrt(www).
        weight_scale: np.ndarray | None = None
        if self._weights is not None:
            weight_scale = np.sqrt(self._weights / self._weight_mean)
            weighted_y = self._y * weight_scale
            weighted_X = self._X * weight_scale[:, None]
        else:
            weighted_y, weighted_X = self._y, self._X

        # corr(ar1): transform, then delegate. `xtgls.ado` mc1 computes one common rho from the OLS
        # residuals, applies the Prais-Winsten transform to every variable, and only then accumulates
        # the GLS cross-products -- so the estimator is unchanged and the DATA is what differs.
        rho = None
        if self._corr == "ar1":
            # `xtgls` shares this helper but has no `rhotype`/`np1` options -- Stata's `xtgls`
            # only offers the default `regress` form -- so the lookup falls back rather than
            # forcing a no-op attribute onto a class that has no such option.
            rho, slices = _prais_winsten_rho(
                weighted_y,
                weighted_X,
                self._codes,
                getattr(self, "_rhotype", "regress"),
                getattr(self, "_np1", False),
            )
            transformed_y, transformed_X = _prais_winsten(weighted_y, weighted_X, slices, rho)
        else:
            transformed_y, transformed_X = weighted_y, weighted_X

        beta_ols = _ols(transformed_X, transformed_y)
        resid_ols = transformed_y - transformed_X @ beta_ols

        sigma = self._sigma_hat(resid_ols)
        if self._nmk:
            # Stata's nmk option: normalise the variance estimate by N-k rather
            # than N.  Scaling Sigma by N/(N-k) shrinks the inverse-variance
            # weights by the same factor, which leaves beta untouched but inflates
            # V by N/(N-k) -- exactly the regress small-sample correction, and the
            # reason "panels(iid) corr(independent) nmk is equivalent to regress".
            sigma = self._nmk_scaling(sigma, k)
        bread_inv = self._weighted_crossproduct(sigma, transformed_X)
        try:
            bread = np.linalg.inv(bread_inv)
        except np.linalg.LinAlgError as exc:
            raise ConsistencyError(
                "xtgls: the weighted cross-product is singular; the panel "
                "covariance estimate cannot support this model"
            ) from exc
        beta = np.asarray(
            bread @ self._weighted_crossproduct(sigma, transformed_X, transformed_y),
            dtype=float,
        )
        resid = transformed_y - transformed_X @ beta
        cov = (bread + bread.T) / 2.0

        wald = self._wald(beta, cov)
        slopes = [i for i, name in enumerate(self._param_names) if not _is_constant(name)]
        df_m = len(slopes)
        # ``xtgls.ado:612``: ``est scalar df_pear = e(N) - e(n_cv) - e(n_cr) - e(n_cf)``.
        # The estimated covariance elements are NOT free observations, and Stata charges for
        # them: panels(heteroskedastic) on G=20 costs 20, panels(correlated) costs G(G+1)/2 and
        # can go NEGATIVE (measured: -92 on 120 rows with G=20).  This used to be plain N-k,
        # which printed 118 against Stata's 98.
        n_covariances = self._n_covariances()
        # ``xtgls.ado:610-611``: ``local nrho : word count $X_rho`` -- e(n_cr) is the number of
        # autocorrelation parameters actually estimated.  corr(ar1) estimates one common rho
        # (1); corr(psar1) one per panel (G); corr(independent) none (0).  This used to be hard
        # coded 0, which made df_pear one too large under corr(ar1) (117 against Stata's 116).
        n_autocorrelations = 0
        if self._corr == "ar1":
            n_autocorrelations = 1
        df_pear = float(nobs - n_covariances - n_autocorrelations - k)
        e: dict[str, Any] = {
            "N": int(nobs),
            "N_g": n_entities,
            "N_t": int(round(nobs / n_entities)) if n_entities else 0,
            "n_cf": int(k),
            "n_cv": n_covariances,
            "n_cr": n_autocorrelations,
            # The design block names these; without them the block printed "." and used a
            # generic banner. Measured from the captured ``xtgls`` run:
            # "Cross-sectional time-series FGLS regression".
            "ivar": str(getattr(self, "_entity_name", "") or ""),
            "tvar": str(getattr(self, "_time_name", "") or ""),
            "depvar": str(getattr(self, "_depvar_name", "") or ""),
            "title": "Cross-sectional time-series FGLS regression",
            "df": float(df_m),
            "df_pear": df_pear,
            "rank": int(k),
            "chi2": wald,
            "chi2type": "Wald",
            "p": float(stats.chi2.sf(wald, df_m))
            if df_m and np.isfinite(wald)
            else float("nan"),
            "r2": float("nan"),
            "r2_a": float("nan"),
            "rmse": float("nan"),
            "F": float("nan"),
            "panels": self._panels,
            "corr": self._corr,
            "g_min": int(self._sizes.min()),
            "g_avg": float(nobs / n_entities),
            "g_max": int(self._sizes.max()),
            "rc": 0.0,
            **(
                {"wtype": str(self._resolved_weight_type), "wexp": self._weight_expression}
                if self._weights is not None
                else {}
            ),
        }

        return StataResults(
            params=beta,
            param_names=list(self._param_names),
            cov=cov,
            resid=resid,
            fittedvalues=self._X @ beta,
            nobs=int(nobs),
            df_resid=float(nobs - k),
            df_model=float(df_m),
            dist="z",
            model_name=self._stata_command,
            cov_type=canonical,
            e=e,
            design_matrix=(self._X, list(self._param_names)),
            model_data=self._model_data,
        )

    # -------------------------------------------------------------- internals
    def _sigma_hat(self, resid: np.ndarray) -> np.ndarray:
        """Panel-by-panel covariance ``Sigma_ij = e_i'e_j / T_ij``."""

        slices = _group_slices(self._codes)
        m = len(slices)
        if self._panels == "iid":
            return np.full((m, m), float(resid @ resid) / resid.size)
        if self._panels == "heteroskedastic":
            sigma = np.zeros((m, m))
            for i, index in enumerate(slices):
                piece = resid[index]
                # The manual divides by T (not T-1); verified, since this
                # convention reproduces Stata's e(V) exactly.
                sigma[i, i] = float(piece @ piece) / index.size
            return sigma
        lengths = {index.size for index in slices}
        if len(lengths) != 1:
            raise ConsistencyError(
                "xtgls, panels(correlated) requires a balanced panel; the "
                f"observed panel sizes are {sorted(lengths)}"
            )
        sigma = np.zeros((m, m))
        for i, index_i in enumerate(slices):
            for j in range(i, m):
                value = float(resid[index_i] @ resid[slices[j]]) / index_i.size
                sigma[i, j] = value
                sigma[j, i] = value
        return sigma

    def _n_covariances(self) -> int:
        """``e(n_cv)``: how many covariance elements are estimated.

        ``xtgls.ado:471-476`` is explicit, and each case was measured:
        ``panels(iid)`` = 1, ``panels(heteroskedastic)`` = G, ``panels(correlated)`` =
        G(G+1)/2. The iid case used to return 0, which printed
        "Estimated covariances = 0" against Stata's 1.
        """

        m = int(self._sizes.size)
        if self._panels == "iid":
            return 1
        if self._panels == "heteroskedastic":
            return m
        return m * (m + 1) // 2

    def _weighted_crossproduct(
        self, sigma: np.ndarray, X: np.ndarray, y: np.ndarray | None = None
    ) -> np.ndarray:
        """``X' Omega^-1 X`` (or ``X' Omega^-1 y``) without forming ``Omega``.

        With ``Omega = Sigma kron I`` the quadratic form separates by panel, so
        this is a sum over ``m x m`` block terms rather than an ``N x N`` solve.
        """

        slices = _group_slices(self._codes)
        if self._panels == "iid":
            weight = 1.0 / sigma[0, 0]
            return weight * (X.T @ X) if y is None else weight * (X.T @ y)

        if self._panels == "heteroskedastic":
            if y is None:
                total = np.zeros((X.shape[1], X.shape[1]))
            else:
                total = np.zeros(X.shape[1])
            for i, index in enumerate(slices):
                weight = 1.0 / sigma[i, i]
                if y is None:
                    total = total + weight * (X[index].T @ X[index])
                else:
                    total = total + weight * (X[index].T @ y[index])
            return total

        # A singular Sigma makes the inverse non-unique, and Stata says so:
        #     "results are based on a generalized inverse of a singular matrix"
        #
        # WHICH GENERALIZED INVERSE IS A MEASURED FACT, NOT A GUESS. An earlier version of
        # this comment claimed Stata's answer was unreachable ("no generalized inverse can
        # produce it; Stata's b is off the null space"). THAT WAS WRONG, and the error was
        # in how the check was set up: it compared against the MOORE-PENROSE inverse, which
        # is not what Stata uses.
        #
        # ``xtgls.ado:357`` is literally ``mat `Ei' = syminv(`E')``, and ``syminv()`` is
        # documented as an alias of ``invsym()``: a SYMMETRIC SWEEP that, at each step,
        # takes the largest remaining diagonal of the Schur complement and stops when that
        # pivot falls below tolerance, zeroing the discarded rows/columns. That produces a
        # DIFFERENT g2-inverse from the pseudo-inverse, and therefore a different beta.
        #
        # VERIFIED on the 30x6 reference panel (retest/diag_xtgls_sweep.py):
        #   * Sigma is 30x30 of rank 6, and ``e(Sigma)`` agrees with ours to 2.2e-15;
        #   * running ``syminv(e(Sigma))`` in Stata keeps exactly pivot rows
        #     3, 7, 15, 16, 21, 29 (1-based) -- and our sweep picks the same six;
        #   * feeding that sweep inverse through the same GLS accumulation reproduces Stata's
        #     e(b) to 4.4e-08 and e(V) to 5.4e-07, i.e. Stata's own 7-digit printing;
        #   * the pivot set is IDENTIFIED, not fitted: of the C(30,6) = 593,775 possible
        #     rank-6 pivot sets, EXACTLY ONE reproduces Stata's b, and it is this one.
        # Moore-Penrose, by contrast, lands 21% away on the slopes.
        rank = int(np.linalg.matrix_rank(sigma))
        if rank < sigma.shape[0]:
            warnings.warn(
                f"xtgls: the estimated Sigma is {sigma.shape[0]}x{sigma.shape[0]} but has rank "
                f"{rank}, so its inverse is not unique; results use the same symmetric-sweep "
                f"generalized inverse Stata's syminv() produces ('results are based on a "
                f"generalized inverse of a singular matrix'). This happens when "
                f"panels(correlated) is requested with fewer periods than panels "
                f"(here {sigma.shape[0]} panels against {rank} identifiable dimensions). Stata's "
                f"own manual notes T >= m is needed for VALID results, so prefer "
                f"panels(heteroskedastic) or a design with more periods than panels.",
                SingularSigmaWarning,
                stacklevel=3,
            )

        inverse = syminv(sigma)
        blocks = [X[index] for index in slices]
        pieces = [y[index] for index in slices] if y is not None else None
        if y is None:
            total = np.zeros((X.shape[1], X.shape[1]))
        else:
            total = np.zeros(X.shape[1])
        for i, block_i in enumerate(blocks):
            for j, block_j in enumerate(blocks):
                weight = float(inverse[i, j])
                if weight == 0.0:
                    continue
                if y is None:
                    total = total + weight * (block_i.T @ block_j)
                else:
                    total = total + weight * (block_i.T @ pieces[j])
        return total

    def _nmk_scaling(self, sigma: np.ndarray, k: int) -> np.ndarray:
        """``nmk``: normalise the variance estimate by ``N - k`` instead of ``N``.

        The i.i.d. branch estimates a single ``sigma^2 = rss/N``, so ``nmk`` must
        replace that estimate outright with ``rss/(N - k)``; rescaling it in place
        would double-count the factor.  The weighted branches carry panel-specific
        variances, which are scaled by ``N/(N-k)`` -- the same convention as
        ``regress``'s ``e(rmse)``, and why ``panels(iid) corr(independent) nmk``
        reproduces ``regress`` exactly.
        """

        nobs = self._y.size
        if nobs <= k:
            raise ConsistencyError(f"xtgls: nmk needs N > k; got N={nobs}, k={k}")
        if self._panels == "iid":
            resid = self._y - self._X @ _ols(self._X, self._y)
            return np.full(sigma.shape, float(resid @ resid) / float(nobs - k))
        return sigma * (float(nobs) / float(nobs - k))

    def _wald(self, beta: np.ndarray, cov: np.ndarray) -> float:
        slopes = [i for i, name in enumerate(self._param_names) if not _is_constant(name)]
        if not slopes:
            return float("nan")
        b = beta[slopes]
        sub = cov[np.ix_(slopes, slopes)]
        try:
            return float(b @ np.linalg.solve(sub, b))
        except np.linalg.LinAlgError:
            return float("nan")


def _normalize_panels(panels: str) -> str:
    key = str(panels).strip().lower()
    aliases = {
        "iid": "iid",
        "independent": "iid",
        "homoskedastic": "iid",
        "homo": "iid",
        "heteroskedastic": "heteroskedastic",
        "hetero": "heteroskedastic",
        "heterosked": "heteroskedastic",
        "correlated": "correlated",
        "corr": "correlated",
    }
    if key not in aliases:
        raise UnsupportedError(
            f"xtgls: panels={panels!r} is not implemented; use 'iid', "
            "'heteroskedastic' or 'correlated'"
        )
    return aliases[key]


def _time_is_regularly_spaced(
    frame: "pd.DataFrame", entity: str, time: str
) -> bool:
    """Whether every panel's time variable advances by a CONSTANT step.

    ``xtgls.sthlp:190-198``: the time-dependent correlation structures "require that observations be
    equally spaced so that calculations based on lags correspond to a constant time change. If you
    specify a time variable indicating that observations are not equally spaced, the (time dependent)
    model will not be fit. If you also specify ``force``, the model will be fit, and it will be assumed
    that the lags based on the data ordered by the time variable are appropriate."

    MEASURED on StataNow 19.5 (15 panels, periods 1/2/4/7/11)::

        xtgls y x, panels(hetero) corr(ar1)          r(459) "t is not regularly spaced"
        xtgls y x, panels(hetero) corr(ar1) force    b 0.44773585
        xtgls y x, panels(hetero) corr(independent)  b 0.44399076    (no check applies)

    The step is compared WITHIN each panel, so a panel starting later is still regular; only a gap
    inside one panel makes the structure inapplicable.
    """

    if time is None or entity is None:
        return True
    if not hasattr(frame, "columns"):
        return True
    if time not in frame.columns or entity not in frame.columns:
        return True
    for _, block in frame.groupby(entity, observed=True):
        values = np.asarray(block[time], dtype=float)
        if values.size < 2:
            continue
        steps = np.diff(values)
        if steps.size == 0:
            continue
        if not np.allclose(steps, steps[0], rtol=0.0, atol=1e-10):
            return False
    return True


def _normalize_gls_corr(corr: str) -> str:
    key = str(corr).strip().lower()
    if key in ("independent", "indep", "none"):
        return "independent"
    if key == "ar1":
        return "ar1"
    if key == "psar1":
        raise UnsupportedError(
            f"xtgls: corr({corr}) is not implemented. corr(ar1) estimates ONE common "
            "autocorrelation coefficient across panels (xtgls.ado mc1) and is supported; "
            "corr(psar1) estimates a separate coefficient per panel (mc2), which gives "
            "Omega a different block structure. Reusing the common rho under a psar1 "
            "label would be a different estimator, so this raises instead."
        )
    raise ValueError(
        f"Unknown corr {corr!r}; supported values are 'independent', 'ar1' and 'psar1'"
    )


#: Stata's ``rhotype`` methods for the per-panel AR(1) coefficient (``xtpcse.sthlp:152-157``).
_RHOTYPES = ("regress", "freg", "tscorr", "dw")


def _panel_ar1_coefficient(residual: np.ndarray, rhotype: str) -> "float | None":
    """One panel's AR(1) coefficient under ``rhotype``.

    All four are consistent and asymptotically equivalent, so the choice barely matters
    statistically -- which is why Stata calls this "a rarely used option" -- but each is a DIFFERENT
    finite-sample expression:

    ==========  =================================================
    ``regress`` ``sum(e_t e_{t-1}) / sum(e_{t-1}^2)``   (the default)
    ``freg``    ``sum(e_t e_{t-1}) / sum(e_t^2)``       (regression on leads)
    ``tscorr``  ``sum(e_t e_{t-1}) / sum(e_t^2)`` over ALL periods in the panel
    ``dw``      ``1 - DW/2`` with ``DW = sum((e_t - e_{t-1})^2) / sum(e_t^2)``
    ``nagar``   the Nagar bias-corrected form, ``xtgls`` only
    ==========  =================================================

    MEASURED on StataNow 19.5 (25x10 panel): the first four give rho = 0.0769894109347355,
    0.068478729075136, 0.0557422906854096 and 0.1800183611336736 respectively, and reporting
    ``e(rhotype)`` confirms the label.

    ``nagar`` IS AN ``xtgls`` METHOD AND NOT IN ``xtpcse``'s LIST. ``xtgls.sthlp:167-175`` names dw,
    nagar, theil and tscorr; ``xtpcse.sthlp:152-157`` names regress, freg, tscorr and dw. So the two
    commands overlap without being equal, and the accepted set is validated per command rather than
    globally.
    """

    if residual.size < 2:
        return None
    lagged = float(np.sum(residual[1:] * residual[:-1]))
    if rhotype == "regress":
        denominator = float(np.sum(residual[:-1] ** 2))
    elif rhotype in ("freg", "tscorr"):
        denominator = float(np.sum(residual**2))
    elif rhotype == "dw":
        denominator = float(np.sum(residual**2))
        if denominator <= 0:
            return None
        return 1.0 - (float(np.sum(np.diff(residual) ** 2)) / denominator) / 2.0
    elif rhotype == "nagar":  # pragma: no cover - refused before this point
        # NAGAR IS NOT IMPLEMENTED. ``xtgls.sthlp:167-175`` lists it, but no closed form here reproduces
        # Stata's number: measured rho = 0.5340429193982625 on the reference panel, while the natural
        # Nagar bias-corrected forms give 0.2626 and 0.3035 and the plain variants give 0.4209 (regress)
        # and 0.5101 (dw). Reporting a formula that is 0.23 off under the name "nagar" would be worse
        # than refusing, so the option is rejected at construction instead.
        raise UnsupportedError(
            "xtgls: rhotype(nagar) is not implemented; supported are 'regress' (the default), "
            "'freg', 'tscorr' and 'dw'. Stata also accepts 'theil', which shares this status."
        )
    else:  # pragma: no cover - validated at construction
        raise UnsupportedError(f"xtpcse: unknown rhotype {rhotype!r}")
    if denominator <= 0:
        return None
    return lagged / denominator


def _prais_winsten_rho(
    y: np.ndarray,
    X: np.ndarray,
    codes: np.ndarray,
    rhotype: str = "regress",
    np1: bool = False,
) -> tuple[float, list[np.ndarray]]:
    """Common AR(1) coefficient and the panel row slices, as ``xtgls.ado`` mc1 computes them.

    Per panel the coefficient comes from :func:`_panel_ar1_coefficient` under ``rhotype``, and the
    panels are pooled into ONE number weighted by their observation counts -- ``T_i`` by default, or
    ``T_i - 1`` when ``np1`` is set (``xtpcse.sthlp:164-168``, which also notes that the two only
    differ for UNBALANCED panels).

    MEASURED on a BALANCED 25x10 panel: ``np1`` leaves both rho and every standard error unchanged,
    exactly as the help file implies, so the option is a no-op there.
    """

    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    residual = y - X @ beta

    slices = [np.flatnonzero(codes == code) for code in np.unique(codes)]
    weighted = 0.0
    total = 0.0
    for index in slices:
        coefficient = _panel_ar1_coefficient(residual[index], rhotype)
        if coefficient is None:
            continue
        count = float(index.size)
        weight = count if not np1 else count - 1.0
        if weight <= 0:
            continue
        weighted += coefficient * weight
        total += weight
    rho = weighted / total if total else 0.0
    return rho, slices


def _prais_winsten(
    y: np.ndarray, X: np.ndarray, slices: list[np.ndarray], rho: float
) -> tuple[np.ndarray, np.ndarray]:
    """Transform every variable as ``xtgls.ado`` mc1 lines 793-808 does."""

    scale = np.sqrt(max(1.0 - rho * rho, 0.0))
    transformed_y = y.copy()
    transformed_X = X.copy()
    for index in slices:
        first = index[0]
        rest = index[1:]
        transformed_y[first] = scale * y[first]
        transformed_X[first] = scale * X[first]
        if rest.size:
            transformed_y[rest] = y[rest] - rho * y[rest - 1]
            transformed_X[rest] = X[rest] - rho * X[rest - 1]
    return transformed_y, transformed_X


# -------------------------------------------------------------------- xtpcse
class PanelPcse:
    """Panel-corrected standard errors (Stata ``xtpcse``), Beck-Katz (1995).

    OLS point estimates with the panel-corrected VCE.  ``[XT] xtpcse`` Methods and
    formulas gives

    .. math:: V(\\hat\\beta) = (X'X)^{-1} X'\\Omega X (X'X)^{-1},
              \\qquad \\hat\\Sigma_{ij} = e_i'e_j / T_{ij}.

    **No small-sample factor is applied.**  The P9 plan specifies
    ``N/(N-k) * T/(T-1)``; that is not in the manual, and on the fixture data the
    uncorrected formula reproduces Stata's ``e(V)`` to 3e-12 while the plan's
    factor (1.16999) would inflate both standard errors by 8.2%.  The empirical
    check lives in ``tests/test_panel_iv.py``.

    ``Omega`` is assembled exactly as Stata's ``xtpcse.ado`` assembles it, which
    matters on unbalanced panels and is *not* the naive ``Sigma kron I``:

    * ``casewise`` (Stata's default) estimates ``Sigma`` from the periods common
      to **every** panel - ``e(n_sigma)`` periods, and Stata warns when that is
      under half of ``e(n_avg)`` - but accumulates ``X'Omega X`` over **all**
      observations.  ``e(Sigma)`` from Stata matches the casewise estimator to
      2.7e-15 and ``e(V)`` to 4.3e-18 on a 20-panel 4-8 period panel.
    * ``pairwise`` uses, for each ``(i, j)``, the periods those two panels share:
      ``T_ij`` in the denominator.  Stata's ``e(Sigma)`` matches to 1.8e-15 and
      ``e(V)`` to 8.7e-18 on the same data.

    The accumulation itself follows Stata's ``matrix glsaccum ..., row(ivar)
    group(timevar)``: it is grouped by *period*, and within a period the
    ``Sigma`` sub-block is selected by the panels observed then.  Summing
    ``sigma_ij * X_i'X_j`` over panel pairs instead hard-codes the balanced case
    and is wrong as soon as a period is missing from one panel.

    When ``time=`` may be omitted
    -----------------------------
    ``from_formula(..., time=...)`` is optional here, unlike Stata which requires
    ``tis`` for ``xtpcse``.  The rule is:

    * **Balanced panel (every entity has the same number of rows): ``time=`` may
      be omitted.**  Periods are then read *positionally* - the first
      observation of each entity is period 0, the second period 1, and so on.
      For a panel built entity-by-entity in row order that is exactly the period
      grid Stata sees, and omitting ``time=`` gives bit-identical results to
      passing it (verified on a 100 x 7 panel: ``x1 = .75331259`` with
      ``se = .05643178``, ``_cons = 1.57268563`` with ``se = .03729976``,
      ``e(n_sigma) = 7``, both ways).

      This matters because the positional grid is only *implicit*: it assumes
      the rows really are ordered ``entity-major, period-minor``, which is what
      :func:`_as_frame` guarantees.

    * **Unbalanced panel and no ``time=``: rejected** with
      :class:`~westata.errors.ConsistencyError` naming ``time=``.  Pairing by
      position would compare one entity's third observation against another's
      fifth, which is not a covariance at all - silently returning that number
      under an ``xtpcse`` label is the failure mode this module exists to avoid.

    * **Unbalanced panel with ``time=`` given but no period common to all
      panels: rejected** with the ``casewise`` message, mirroring Stata's
      ``r(459)`` ("no time periods are common to all panels, cannot estimate
      disturbance covariance matrix using casewise inclusion") and, like Stata,
      pointing at ``selection="pairwise"`` - which does not need common periods
      and succeeds on such data.

    ``correlation(ar1/psar1)`` - which replaces OLS with Prais-Winsten - raises
    :class:`westata.errors.UnsupportedError`.

    Parameters
    ----------
    endog : array-like
        Dependent variable in observation order.
    exog : array-like
        Regressors (including the constant).
    codes : numpy.ndarray
        Panel (entity) codes, one per observation.
    sizes : numpy.ndarray
        Number of observations per panel.
    param_names : sequence of str
        Names of the regressors.
    correlation : {'independent', 'ar1', 'psar1'}, default='independent'
        Stata ``correlation()``. Enum source: the ``correlation`` check in
        ``westata.estimators.panel_iv.PanelPcse.__init__``; ``ar1``/``psar1``
        are recognised but refused (Prais-Winsten is not implemented).
    assumption : {'pcse', 'hetonly', 'independent'}, default='pcse'
        Stata disturbance assumption selected by ``hetonly``/``independent``.
        Enum source: the ``assumption`` check in ``PanelPcse.__init__``.
    rhotype : {'regress', 'freg', 'tscorr', 'dw'}, default='regress'
        Stata ``rhotype()``. Enum source:
        ``westata.estimators.panel_iv._RHOTYPES``.
    np1 : bool, default=False
        Stata ``np1`` small-sample degrees-of-freedom adjustment; stored only.
    nmk : bool, default=False
        Stata ``nmk`` mark-to-market switch; stored only.
    selection : {'casewise', 'pairwise'}, default='casewise'
        Stata ``casewise``/``pairwise`` completeness for ``Sigma``. Enum source:
        the ``selection`` check in ``PanelPcse.__init__``.
    periods : numpy.ndarray or None, optional
        Per-observation period index; may be omitted for a balanced panel
        (periods are then positional).
    model_data : pandas.DataFrame or None, optional
        Retained estimation frame.
    weights : array-like or None, optional
        Stata ``[aw=...]``/``[iw=...]``; only ``aweight`` and ``iweight`` are
        accepted (r101 otherwise).
    weight_type : {'iweight', 'aweight'} or None, optional
        Enum source: ``westata.data.weights.WEIGHT_TYPES``; this estimator
        accepts only ``iweight``/``aweight``
        (``westata.estimators.panel_iv._PCSE_WEIGHT_TYPES``).

    Attributes
    ----------
    _stata_command : str
        ``"xtpcse"``.

    See Also
    --------
    PanelGls : ``xtgls`` feasible GLS.

    Notes
    -----
    Mirrors Stata's ``xtpcse`` and ``[XT] xtpcse`` Methods and formulas. OLS
    point estimates with the Beck-Katz (1995) panel-corrected VCE; no
    small-sample factor is applied. ``casewise``/``pairwise`` ``e(Sigma)``
    match captured StataNow 19.5 output to 2.7e-15/1.8e-15 and ``e(V)`` to
    4.3e-18/8.7e-18 on a 20-panel 4-8 period design.

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelPcse.from_formula("y ~ x1", data, entity="id", selection="pairwise")
        result = model.fit()  # Stata: xtpcse y x1, pairwise
        result.params, result.bse
    """

    _stata_command = "xtpcse"

    def __init__(
        self,
        endog: Any,
        exog: Any,
        codes: np.ndarray,
        sizes: np.ndarray,
        *,
        param_names: Sequence[str],
        correlation: str = "independent",
        assumption: str = "pcse",
        rhotype: str = "regress",
        np1: bool = False,
        nmk: bool = False,
        selection: str = "casewise",
        periods: np.ndarray | None = None,
        model_data: pd.DataFrame | None = None,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> None:
        y = np.asarray(endog, dtype=float).reshape(-1)
        self._y = y
        self._X = _as_2d(exog, "exog", y.size)
        self._codes = np.asarray(codes, dtype=int)
        self._sizes = np.asarray(sizes, dtype=int)
        self._periods = None if periods is None else np.asarray(periods).reshape(-1)
        if self._periods is not None and self._periods.size != y.size:
            raise ValueError(
                f"periods has {self._periods.size} entries but the sample has "
                f"{y.size}"
            )
        self._param_names = list(param_names)
        self._resolved_weight_type = _pcse_weight_type(weight_type, weights)
        self._weights = _pcse_weight_values(weights, y.size)
        key = str(correlation).strip().lower()
        if key not in ("independent", "indep", "none", "ar1", "psar1"):
            raise ValueError(
                f"Unknown correlation {correlation!r}; supported values are 'independent', "
                "'ar1' and 'psar1'"
            )
        self._correlation = "independent" if key in ("independent", "indep", "none") else key
        # Stata's `hetonly` / `independent` select ALTERNATIVE DISTURBANCE ASSUMPTIONS, not a
        # correlation structure:
        #   pcse         panel heteroskedasticity AND contemporaneous correlation (the default)
        #   hetonly      panel heteroskedasticity only; panel covariances are ZERO
        #   independent  one variance common to every observation
        # MEASURED on StataNow 19.5 (25x10 panel), standard errors in (x1, x2, _cons) order:
        #   xtpcse y x1 x2                0.06708293, 0.06856871, 0.04688564
        #   xtpcse y x1 x2, hetonly       0.07016489, 0.06524704, 0.06485891
        #   xtpcse y x1 x2, independent   0.06956849, 0.06288556, 0.06482353
        _assumption_key = str(assumption).strip().lower()
        if _assumption_key not in ("pcse", "hetonly", "independent"):
            raise UnsupportedError(
                f"xtpcse: assumption={assumption!r} is not implemented; supported forms are "
                "'pcse' (the default), 'hetonly' and 'independent'"
            )
        self._assumption = _assumption_key
        # `nmk` normalises the standard errors by N-k instead of N. It changes ONLY the
        # covariance, so the coefficients are untouched.
        self._nmk = bool(nmk)
        # `rhotype` picks HOW each panel's AR(1) coefficient is computed and `np1` picks the
        # pooling weight; both only matter for correlation(ar1)/psar1, which replace OLS with
        # Prais-Winsten. Validated eagerly so a typo fails at construction.
        _rhotype_key = str(rhotype).strip().lower()
        if _rhotype_key not in _RHOTYPES:
            raise UnsupportedError(
                f"xtpcse: rhotype={rhotype!r} is not implemented; supported methods are "
                "'regress' (the default), 'freg', 'tscorr' and 'dw'"
            )
        self._rhotype = _rhotype_key
        self._np1 = bool(np1)
        # `rhotype` picks HOW each panel's AR(1) coefficient is computed and `np1` picks the
        # pooling weight; both only matter for correlation(ar1)/psar1, which replace OLS with
        # Prais-Winsten. Validated eagerly so a typo fails at construction rather than at fit.
        _rhotype_key = str(rhotype).strip().lower()
        if _rhotype_key not in _RHOTYPES:
            raise UnsupportedError(
                f"xtpcse: rhotype={rhotype!r} is not implemented; supported methods are "
                "'regress' (the default), 'freg', 'tscorr' and 'dw'"
            )
        self._rhotype = _rhotype_key
        self._np1 = bool(np1)
        selection_key = str(selection).strip().lower()
        if selection_key not in ("casewise", "pairwise"):
            raise ValueError(
                f"Unknown selection {selection!r}; supported values are "
                "'casewise' and 'pairwise'"
            )
        self._selection = selection_key
        self._model_data = model_data

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str | None = None,
        correlation: str = "independent",
        assumption: str = "pcse",
        rhotype: str = "regress",
        np1: bool = False,
        nmk: bool = False,
        selection: str = "casewise",
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> "PanelPcse":
        """Build an ``xtpcse`` model from a formula and a panel frame.

        Parameters
        ----------
        formula : str
            Two-sided patsy formula, e.g. ``"y ~ x1"``.
        data : pandas.DataFrame
            Long panel frame carrying the panel identifiers.
        entity : str
            Panel identifier column (Stata's ``xtset`` panel variable).
        time : str or None, optional
            Time identifier column; may be omitted for a balanced panel, where
            periods are read positionally (verified bit-identical to passing it).
        correlation : {'independent', 'ar1', 'psar1'}, default='independent'
            Stata ``correlation()``. Enum source: the ``correlation`` check in
            ``PanelPcse.__init__``; ``ar1``/``psar1`` are refused.
        assumption : {'pcse', 'hetonly', 'independent'}, default='pcse'
            Stata disturbance assumption. Enum source: the ``assumption`` check
            in ``PanelPcse.__init__``.
        rhotype : {'regress', 'freg', 'tscorr', 'dw'}, default='regress'
            Stata ``rhotype()``. Enum source:
            ``westata.estimators.panel_iv._RHOTYPES``.
        np1 : bool, default=False
            Stata ``np1`` adjustment; stored only.
        nmk : bool, default=False
            Stata ``nmk`` switch; stored only.
        selection : {'casewise', 'pairwise'}, default='casewise'
            Stata ``casewise``/``pairwise`` completeness for ``Sigma``.
        subset : array-like or None, optional
            Row mask or labels selecting the estimation sample (Stata ``if``/``in``).
        weights : array-like or None, optional
            Stata ``[aw=...]``/``[iw=...]``; only ``aweight``/``iweight``.
        weight_type : {'iweight', 'aweight'} or None, optional
            Enum source: ``westata.data.weights.WEIGHT_TYPES``; this estimator
            accepts only ``iweight``/``aweight``.

        Returns
        -------
        PanelPcse
            An unfitted model; call :meth:`fit` to estimate.

        Raises
        ------
        ConsistencyError
            An unbalanced panel with no ``time=``, or no period common to all
            panels under ``casewise``.

        Notes
        -----
        Mirrors Stata's ``xtpcse``; omission of ``time=`` is a westata
        convenience for balanced panels, not a Stata feature (Stata requires
        ``tsset``). The fitted VCE reproduces captured StataNow 19.5 output
        (see the class Notes).

        Examples
        --------
        Pseudocode (not executed)::

            model = PanelPcse.from_formula("y ~ x1", data, entity="id", time="t")
            # Stata: xtpcse y x1
        """

        if subset is not None:
            data = data.loc[subset]
        command = "xtpcse"
        frame = _as_frame(data, entity=entity, time=time, command=command)
        lhs = formula.split("~", 1)[0].strip()
        if lhs not in frame.columns:
            raise ConsistencyError(f"xtpcse: column {lhs!r} not found in the data")
        frame = _listwise(frame, [lhs, *_formula_tokens(formula)], command)
        X, names, kept = build_design(formula, frame)
        kept_frame = frame.loc[kept]
        if len(kept_frame) != len(frame):
            raise ConsistencyError(
                "xtpcse: the design matrix dropped rows; filter the data first"
            )
        # A WEIGHT MAY BE A COLUMN NAME, as in Stata's ``[aweight=w]``. `_pcse_weight_values`
        # only understands arrays because `xtgls` resolves its expression before this point;
        # `xtpcse` has no such step, so a string that names a column is looked up here --
        # against the SURVIVING rows, so a name plus listwise deletion cannot misalign.
        if isinstance(weights, str):
            if weights not in kept_frame.columns:
                raise ConsistencyError(
                    f"xtpcse: weight variable {weights!r} is not in the data"
                )
            weights = kept_frame[weights].to_numpy(dtype=float)
        codes, sizes = _panel_labels(kept_frame, entity, command)
        periods = _panel_periods(kept_frame, time, command)
        model = cls(
            kept_frame[lhs].to_numpy(dtype=float),
            X,
            codes,
            sizes,
            param_names=names,
            correlation=correlation,
            assumption=assumption,
            nmk=nmk,
            rhotype=rhotype,
            np1=np1,
            selection=selection,
            periods=periods,
            model_data=kept_frame.reset_index(drop=True),
            weights=weights,
            weight_type=weight_type,
        )
        # The panel design block above the table names these two variables, and they were
        # not stored anywhere -- the block printed "." for both even though the caller
        # supplied them.
        model._entity_name = str(entity)
        model._time_name = "" if time is None else str(time)
        model._depvar_name = lhs
        return model

    # ------------------------------------------------------- autocorrelation
    def _lag_pairs(self) -> tuple[np.ndarray, np.ndarray]:
        """Index arrays for every within-panel consecutive pair ``(t-1, t)``.

        Stata's ``_crcar1``/``doPrais`` operate through ``tsset``, so a lag never crosses a panel
        boundary and a gap in the period grid breaks the chain ("computations for rho restarted at
        each gap"). Both properties come for free here by pairing consecutive rows *within* each
        panel slice, which is exactly what ``tsset`` gives: the panel frame is sorted
        entity-major/period-minor and the periods inside a panel are a strictly increasing run.
        """

        periods = self._period_values()
        previous: list[int] = []
        current: list[int] = []
        for rows in _group_slices(self._codes):
            ordered = rows[np.argsort(periods[rows], kind="stable")]
            if ordered.size < 2:
                continue
            previous.append(ordered[:-1])
            current.append(ordered[1:])
        if not previous:
            raise ConsistencyError(
                "xtpcse: correlation(ar1)/correlation(psar1) need at least one panel with two "
                "consecutive periods"
            )
        return np.concatenate(previous), np.concatenate(current)

    def _panel_rho(self, resid: np.ndarray, before: np.ndarray, after: np.ndarray) -> np.ndarray:
        """Per-panel ``rho`` under ``rhotype``.

        ``_crcar1.ado:33-44`` gives the default ``regress`` form

            rho = sum(e_t * e_{t-1}) / sum(e_{t-1}^2)

        (no intercept, no small-sample correction), clamped to ``[-1, 1]``. A panel whose
        denominator is zero keeps rho = 0.

        THE OTHER THREE ``rhotype`` METHODS CHANGE THE DENOMINATOR (``xtpcse.sthlp:152-157``):

        ==========  =============================================
        ``regress`` ``sum(e_{t-1}^2)``               the default
        ``freg``    ``sum(e_t^2)``                   regression on leads
        ``tscorr``  ``sum(e^2)`` over all periods     time-series form
        ``dw``      ``1 - DW/2``, ``DW = sum((e_t - e_{t-1})^2)/sum(e^2)``
        ==========  =============================================

        MEASURED on StataNow 19.5 (25x10 panel): the four pooled rho values are
        0.0769894109347355, 0.068478729075136, 0.0557422906854096 and 0.1800183611336736, and
        reporting ``e(rhotype)`` confirms the label. The panel-specific values differ even when the
        panels are balanced, which is why this cannot be folded into the pooling weight.
        """

        rhotype = getattr(self, "_rhotype", "regress")
        rhos = np.zeros(self._sizes.size, dtype=float)
        denominators = np.zeros(self._sizes.size, dtype=float)
        numerators = np.zeros(self._sizes.size, dtype=float)
        np.add.at(numerators, self._codes[after], resid[after] * resid[before])
        if rhotype == "dw":
            # dw needs the full panel sums, not the lagged pairs. `np.add.at` over the
            # before/after vectors would DOUBLE-COUNT the interior periods (each appears once as
            # an "after" and once as a "before"), so the sums come straight from `resid`.
            squared = np.zeros(self._sizes.size, dtype=float)
            differences = np.zeros(self._sizes.size, dtype=float)
            np.add.at(squared, self._codes, resid**2)
            np.add.at(
                differences,
                self._codes[after],
                (resid[after] - resid[before]) ** 2,
            )
            usable = squared > 0.0
            rhos[usable] = 1.0 - (differences[usable] / squared[usable]) / 2.0
            return np.clip(rhos, -1.0, 1.0)
        if rhotype == "regress":
            np.add.at(denominators, self._codes[after], resid[before] ** 2)
        elif rhotype == "freg":
            np.add.at(denominators, self._codes[after], resid[after] ** 2)
        else:  # tscorr -- the denominator is the WHOLE panel's sum of squares
            np.add.at(denominators, self._codes, resid**2)
        usable = denominators > 0.0
        rhos[usable] = numerators[usable] / denominators[usable]
        return np.clip(rhos, -1.0, 1.0)

    def _prais_winsten(
        self, values: np.ndarray, before: np.ndarray, after: np.ndarray, rho: np.ndarray
    ) -> np.ndarray:
        """Prais-Winsten transform one column, panel by panel.

        ``doPrais`` (``xtpcse.ado:727-739``) applies, per variable and per panel::

            first row:      x_1 * sqrt(1 - rho^2)
            later rows:     x_t - rho * x_{t-1}

        The first row of EVERY panel is transformed with the square-root factor, which is what
        makes the transformed series homoskedastic under the AR(1) assumption. This is the
        Prais-Winsten convention, not Cochrane-Orcutt, and the difference is visible in the
        estimate -- dropping the first row instead changes the coefficients at the 1e-3 level.
        """

        out = np.array(values, dtype=float, copy=True)
        for rows in _group_slices(self._codes):
            code = int(self._codes[rows[0]])
            factor = np.sqrt(max(1.0 - rho[code] ** 2, 0.0))
            ordered = rows[np.argsort(self._period_values()[rows], kind="stable")]
            out[ordered[0]] = values[ordered[0]] * factor
            for position in range(1, ordered.size):
                row = ordered[position]
                previous_row = ordered[position - 1]
                out[row] = values[row] - rho[code] * values[previous_row]
        return out

    # ------------------------------------------------------------------- fit
    def fit(
        self,
        cov_type: str = "pcse",
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: Any = None,
        *,
        maxiter: int = 100,
        strict: bool = False,
        detail: bool = False,
    ) -> StataResults:
        """Estimate ``xtpcse``: OLS with the panel-corrected VCE.

        ``cov_type="nonrobust"`` returns the OLS covariance instead, which is
        useful for showing that the correction changes the standard errors but not
        the coefficients.

        Parameters
        ----------
        cov_type : {'pcse', 'nonrobust'}, default='pcse'
            Stata VCE choice. Enum source:
            ``westata.estimators.panel_iv._pcse_cov_label``; ``pcse`` (with
            aliases ``panel``/``panel-corrected``) is the panel-corrected VCE,
            ``nonrobust``/``unadjusted``/``conventional``/``ols`` is the OLS
            covariance. Global source for the vocabulary:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; the general HC/HAC
            values are not offered by ``xtpcse`` here.
        cov_kwds : mapping or None, optional
            Unused; accepted for signature compatibility.
        ssc : Any or None, optional
            Unused; accepted for signature compatibility.
        maxiter : int, default=100
            Unused; accepted for signature compatibility (closed-form OLS).
        strict : bool, default=False
            Unused; accepted for signature compatibility.
        detail : bool, default=False
            Request the detailed ``e()``/Sigma output on the result.
        level : float or None, optional
            Confidence level for reporting intervals; a fraction in (0, 1) or a
            Stata-style percentage in (1, 100); validated by
            ``westata._level.normalize_level``. Stata equivalent: ``level(#)``.

        Returns
        -------
        StataResults
            Coefficients (``params``), standard errors (``bse``), p-values
            (``pvalues``), covariance (``cov``), and ``e()`` scalars (``e``:
            ``N``, ``N_g``, ``n_sigma``, ``Sigma``/``V``, Wald chi-square).

        Raises
        ------
        ValueError
            Unknown ``cov_type``.

        Notes
        -----
        Mirrors Stata's ``xtpcse`` and ``[XT] xtpcse`` Methods and formulas (the
        Beck-Katz 1995 panel-corrected VCE). No small-sample factor is applied;
        ``e(Sigma)``/``e(V)`` match captured StataNow 19.5 output on the fixture
        (see the class Notes).

        Examples
        --------
        Pseudocode (not executed)::

            result = model.fit()  # Stata: xtpcse y x1
            result.params, result.bse
        """

        del cov_kwds, ssc, maxiter, strict
        canonical = _pcse_cov_label(cov_type)

        nobs, k = self._X.shape
        # Weighting follows xtpcse.ado exactly (lines 105-140, 313-345), MEASURED against
        # StataNow 19.5:
        #
        #   aweight -> standardise w to mean 1, multiply y and every regressor (the constant
        #              included) by sqrt(w), then reset the weight to 1. Everything downstream
        #              -- regress, getSigma, glsaccum -- is unweighted on the transformed data,
        #              so the residual inside Sigma is the TRANSFORMED one.
        #   iweight -> no transform: regress is weighted, and `getSigma` does NOT cancel the w.
        #              READ FROM `xtpcse.ado:772-794` this round:
        #
        #                  gen double eiej = wtvar * e * L.delta.e
        #                  sum eiej if ivar==j        -> numerator uses w from panel i
        #                  sum wtvar if ivar==j       -> denominator uses w from panel j
        #                  cov_ij = sum_ij / r(sum)
        #
        #              so the pair weight is ASYMMETRIC (w_i over sum of w_j) and gets copied to
        #              both sigma[i,j] and sigma[j,i]. That is why `aweight` (where the ado resets
        #              wtvar to 1 after the sqrt transform) already matches exactly while iweight
        #              does not: the plain-residual reading used here is only correct for aweight.
        #
        #              A CONSTRAINT THE EARLIER FIXTURES MISSED (`xtpcse.ado:159-170`): with the
        #              default correlation, `wtvar` must be CONSTANT WITHIN EACH TIME PERIOD or
        #              Stata exits with r(459). Per-observation weights therefore exercise a path
        #              whose precondition Stata itself refuses, so a fixture built that way cannot
        #              validate the formula. Re-measured with period-constant weights:
        #
        #                  xtpcse y x1 x2 [iw=w]  -> .05773171, .05082955, .02088127
        #                  ours                   -> .05559546, .05047482, .01947673
        #                  aweight matches EXACTLY on the same data
        #
        #              The residuals, e(N), e(df_r), e(rss) and e(rmse) all reproduce Stata to
        #              every digit, so the remaining difference is confined to how getSigma weights
        #              the (i,j) pair. options.md 之二十七 keeps the measurements.
        #
        # Both therefore need the same two ingredients -- sqrt(scale)*X for the bread and meat,
        # and a reported N that is the row count for aweight but the weight SUM for iweight.
        weight_scale: np.ndarray | None = None
        sigma_resid: np.ndarray | None = None
        reported_n = nobs
        if self._weights is not None:
            if self._resolved_weight_type == "aweight":
                total = float(self._weights.sum())
                if not np.isfinite(total) or total <= 0.0:
                    raise ConsistencyError(
                        "xtpcse: aweights sum to zero, so the standardisation Stata performs "
                        "(dividing by their mean) is undefined"
                    )
                weight_scale = np.sqrt(self._weights / (total / nobs))
            else:  # iweight
                weight_scale = np.sqrt(self._weights)
                # Stata TRUNCATES the iweight N -- `e(N)` is `int(sum(w))`, not a rounding.
                reported_n = int(float(self._weights.sum()))

        design = self._X if weight_scale is None else self._X * weight_scale[:, None]
        response = self._y if weight_scale is None else self._y * weight_scale
        beta = np.linalg.solve(design.T @ design, design.T @ response)

        # AUTOCORRELATION REPLACES OLS BY PRAIS-WINSTEN (xtpcse.ado:256-290). The two rho flavours
        # differ only in how many numbers there are, and both are MEASURED on StataNow 19.5 with a
        # 20-panel x 6-period fixture:
        #
        #   correlation(ar1)    one COMMON rho; Stata stores e(n_cr) = 1
        #   correlation(psar1)  one rho PER PANEL; Stata stores e(n_cr) = M = 20
        #
        # The rho is estimated on the OLS residuals FIRST (xtpcse.ado:196-200 predicts `e' from the
        # initial `_regress`, then doPrais runs at :274, then the model is refitted at :278). It is
        # a ONE-STEP estimator, not iterated to convergence -- iterating would be a different
        # command and lands on visibly different numbers.
        rho_by_panel: np.ndarray | None = None
        if self._correlation != "independent":
            before, after = self._lag_pairs()
            ols_resid = response - design @ beta
            per_panel = self._panel_rho(ols_resid, before, after)
            if self._correlation == "ar1":
                # Getar1 (xtpcse.ado:626-658) weights each panel's rho by the number of USABLE lag
                # pairs -- r(N) on the residual series -- rather than averaging the panel rho values.
                counts = np.zeros(self._sizes.size, dtype=float)
                np.add.at(counts, self._codes[after], 1.0)
                usable = counts > 0.0
                rho_by_panel = np.full(self._sizes.size, float((counts[usable] * per_panel[usable]).sum() / counts[usable].sum()) if usable.any() else 0.0)
            else:
                rho_by_panel = per_panel
            response = self._prais_winsten(response, before, after, rho_by_panel)
            # The constant column is transformed as a variable: 1 -> sqrt(1-rho^2), then 1 - rho.
            # That is what `doPrais` does when `xtpcse.ado:259-265` appends `one` to the varlist.
            design = np.column_stack(
                [self._prais_winsten(design[:, j], before, after, rho_by_panel)
                 for j in range(design.shape[1])]
            )
            beta = np.linalg.solve(design.T @ design, design.T @ response)
            transformed_resid = response - design @ beta
            # The residuals Sigma is built from are the TRANSFORMED ones, because everything after
            # doPrais runs `_regress ..., nocons` on the transformed data.
            sigma_resid = transformed_resid
            rss = float(transformed_resid @ transformed_resid)
        else:
            transformed_resid = response - design @ beta
        if self._correlation == "independent":
            rss = float(transformed_resid @ transformed_resid)
            # For aweight the transformed residual IS Stata's `e' variable; for iweight Stata's
            # `predict, resid` is on the original scale and Sigma is built from that.
            if weight_scale is None or self._resolved_weight_type == "aweight":
                sigma_resid = transformed_resid
            else:
                sigma_resid = self._y - self._X @ beta

        bread = np.linalg.inv(design.T @ design)
        n_sigma: int | None = None
        if canonical == "pcse":
            if self._selection == "pairwise":
                sigma = self._sigma_pairwise(sigma_resid)
            else:
                sigma, n_sigma = self._sigma_casewise(sigma_resid)
            # `hetonly` KEEPS the panel variances and ZEROES every contemporaneous covariance;
            # `independent` collapses to ONE variance common to all observations (the mean of the
            # diagonal, which is the pooled residual variance). Both leave the point estimates
            # untouched and change only the disturbance covariance, which is why Stata's
            # coefficients are identical across the three forms.
            if self._assumption == "hetonly":
                sigma = np.diag(np.diag(sigma))
            elif self._assumption == "independent":
                common = float(np.mean(np.diag(sigma)))
                sigma = np.eye(sigma.shape[0]) * common
            # `design` already carries the weight scale, so it may only be passed where the raw
            # matrix would otherwise be used -- i.e. under the Prais-Winsten transform. Passing it
            # unconditionally applied `weight_scale` TWICE and swapped the aweight and iweight
            # variances for each other.
            meat = (
                self._omega_meat(sigma, weight_scale, design)
                if self._correlation != "independent"
                else self._omega_meat(sigma, weight_scale)
            )
            cov = bread @ meat @ bread
        else:
            cov = (rss / (reported_n - k)) * bread
        # `nmk` RE-NORMALISES the standard errors by N-k instead of N. `Sigma` is built from
        # cross-products divided by `n_sigma` (the number of common periods), so the default
        # sandwich carries an implicit 1/N; `nmk` multiplies the COVARIANCE by N/(N-k).
        #
        # MEASURED on StataNow 19.5 (25 panels x 10 periods, N=250, k=3): the ratio of the nmk
        # standard errors to the default ones is 1.00605445 / 1.00605466 / 1.00605452 across the
        # three coefficients -- ONE common factor, whose square is 1.01214570. With N=250 and k=3,
        # N/(N-k) = 1.01214575: agreement to 4.9e-8, i.e. the print precision.
        # (Using N=320 -- panels x periods, the wrong count -- gives 1.00946 and misses by 2.6e-3.)
        if self._nmk:
            cov = cov * (reported_n / (reported_n - k))
        cov = (cov + cov.T) / 2.0

        # Both weight types report the WEIGHTED, weighted-mean-centred total sum of squares, so
        # aweight and iweight produce identical r2 to 1e-13 while mss differs by the weight scale
        # (1.405 against 3.873 on the probe fixture) -- measured, and the reason the two r2 values
        # look duplicated in Stata's output. `weight_scale**2` is wn for aweight and w for
        # iweight, so one expression covers both. Using the transformed-but-UNCENTRED sums here
        # (what `tsscons` in the ado suggests) gives r2=0.00268 instead of 0.000919.
        # The total sum of squares is centred on the SAME series the model was fitted to. Under
        # correlation(ar1)/(psar1) that is the PRAIS-WINSTEN TRANSFORMED response, not the raw one:
        # MEASURED, using the raw series left r2 at 0.5092451210 where Stata reports
        # 0.4635898122 (the implied tss is 79.3761271714, the transformed one), and 0.6622637644
        # against 0.7157642259 for psar1.
        tss_source = response if self._correlation != "independent" else self._y
        if weight_scale is None or self._correlation != "independent":
            tss = float(((tss_source - tss_source.mean()) ** 2).sum())
        else:
            effective = weight_scale**2
            centre = float((effective * self._y).sum() / effective.sum())
            tss = float((effective * (self._y - centre) ** 2).sum())
        r2 = 1.0 - rss / tss if tss > 0.0 else float("nan")
        df_resid = reported_n - k
        slopes = [i for i, name in enumerate(self._param_names) if not _is_constant(name)]
        df_m = len(slopes)
        if slopes:
            b_s = beta[slopes]
            try:
                wald = float(b_s @ np.linalg.solve(cov[np.ix_(slopes, slopes)], b_s))
            except np.linalg.LinAlgError:
                wald = float("nan")
        else:  # pragma: no cover
            wald = float("nan")

        e: dict[str, Any] = {
            # MEASURED split: for aweight both of these stay the ROW COUNT, while for iweight both
            # become the weight SUM (1400 vs 4200 on the probe fixture). That is the opposite of
            # xtreg/xtlogit, where iweight leaves e(N) at the unweighted row count -- the reports
            # follow the command, not a shared rule.
            "N": int(reported_n),
            "N_g": int(self._sizes.size),
            # The design block names both variables; without these the header printed "."
            # in the Group/Time rows even though the caller passed them.
            "ivar": str(getattr(self, "_entity_name", "") or ""),
            "tvar": str(getattr(self, "_time_name", "") or ""),
            # Stata's banner for this command. Measured from the captured run:
            # "Linear regression, correlated panels corrected standard errors (PCSEs)".
            # Without it the header fell back to a generic string.
            "title": "Linear regression, correlated panels corrected standard errors (PCSEs)",
            # ``e(vcetype)`` labels the banner row above the column header. Measured:
            # "Panel-corrected". Without it the table drew no banner at all.
            # NOTE: only ``xtpcse`` has it -- ``xtgls`` prints no banner row and keeps the
            # capitalised "Std. err." header, so this key must not be set for it.
            "vcetype": "Panel-corrected",
            "vce": "pcse",
            # ``e(depvar)``: the table's row-name column is headed with the dependent
            # variable; without it that column printed blank.
            "depvar": str(getattr(self, "_depvar_name", "") or ""),
            "df_m": float(df_m),
            "df_r": float(df_resid),
            "rank": int(k),
            "df": float(df_m),
            "r2": r2,
            "r2_a": float(1.0 - (1.0 - r2) * (reported_n - 1) / df_resid)
            if df_resid > 0 and np.isfinite(r2)
            else float("nan"),
            "rmse": float(math.sqrt(rss / df_resid)) if df_resid > 0 else float("nan"),
            "rss": rss,
            # mss is NOT tss - rss when the fit is weighted, and the two weight types centre
            # differently. MEASURED against StataNow 19.5:
            #   aweight -> the transformed response is already sqrt(w/mean(w))*y and Stata centres
            #              THAT (e(mss) = 1404.3331 - 1402.9277 = 1.40536);
            #   iweight -> Stata keeps the original scale and centres with the weighted mean
            #              (e(mss) = 4212.6566 - 4208.7831 = 3.87344).
            # Deriving mss from tss - rss, or centring both the same way, misses one of them.
            "mss": (
                tss - rss
                if weight_scale is None
                else float(
                    (
                        (response - response.mean()) @ (response - response.mean())
                        if self._resolved_weight_type == "aweight"
                        else (self._weights * (self._y - float((self._weights * self._y).sum() / self._weights.sum())) ** 2).sum()
                    )
                    - rss
                )
            ),
            "tss": tss,
            "chi2": wald,
            "chi2type": "Wald",
            "p": float(stats.chi2.sf(wald, df_m))
            if df_m and np.isfinite(wald)
            else float("nan"),
            "n_cf": int(k),
            "n_cv": self._n_covariances(),
            # e(n_cr): the number of autocorrelation parameters ACTUALLY ESTIMATED. MEASURED on
            # StataNow 19.5: `correlation(ar1)` stores 1, `correlation(psar1)` stores M (the panel
            # count, 20 on the fixture), `independent` stores 0.
            "n_cr": (
                0
                if self._correlation == "independent"
                else (1 if self._correlation == "ar1" else int(self._sizes.size))
            ),
            "g_min": int(self._sizes.min()),
            "g_avg": float(nobs / self._sizes.size),
            "g_max": int(self._sizes.max()),
            "panels": "correlated",
            "corr": self._correlation,
            "selection": self._selection,
            "rc": 0.0,
            "sum_w": float(reported_n),
        }
        if self._weights is not None:
            # Stata stores the prefix it was given; both keys are empty strings when unweighted.
            e["wtype"] = str(self._resolved_weight_type)
            e["wexp"] = "= w"
        if rho_by_panel is not None:
            # e(rho) is a MATRIX for psar1 (one entry per panel) and a scalar for ar1; Stata posts
            # it as `e(rho)` either way, so the container carries the per-panel vector and the
            # scalar is its single distinct value when ar1 fixed it.
            e["rho"] = (
                float(rho_by_panel[0])
                if self._correlation == "ar1"
                else [float(value) for value in rho_by_panel]
            )
        if n_sigma is not None:
            # Stata stores the casewise period count and prints it in the header;
            # ``e(missmeth)``/``e(n_sigma)`` are what its own advice to switch to
            # ``pairwise`` is based on.
            e["n_sigma"] = float(n_sigma)
            e["missmeth"] = "casewise"

        _fitted = StataResults(
            params=beta,
            param_names=list(self._param_names),
            cov=cov,
            # Both are on the ORIGINAL scale, and ``nobs`` must stay the ROW COUNT because
            # StataResults validates the residual length against it. Use the weight sum for an
            # iweight fit and it raises "resid has 1400 entries but nobs is 4200"; the reported
            # e(N) above is the weight sum and lives in ``e`` instead.
            resid=self._y - self._X @ beta,
            fittedvalues=self._X @ beta,
            nobs=int(nobs),
            df_resid=float(df_resid),
            df_model=float(df_m),
            dist="z",
            model_name=self._stata_command,
            cov_type=canonical,
            e=e,
            design_matrix=(self._X, list(self._param_names)),
            model_data=self._model_data,
        )
        # `xtpcse ..., detail` prints the gap block ABOVE the estimation table, so it is attached to the
        # result rather than injected into `e` (it is prose, not a macro).
        if detail:
            _fitted.detail_report = self._gap_report()  # type: ignore[attr-defined]
        return _fitted

    # -------------------------------------------------------------- internals
    def _panel_periods(self) -> np.ndarray | None:
        return self._periods

    def _gap_report(self) -> str:
        """Stata's ``xtpcse ..., detail`` block: a list of observations whose preceding time period is missing.

        ``xtpcse.sthlp:228``: "``detail`` specifies that a detailed list of any gaps in the series be reported".
        MEASURED on StataNow 19.5 with deliberately gapped panels::

            Number of gaps in sample = 6

            Observations with preceding time gaps
            ----------------------------------
               Record |          g           t
            ----------+-----------------------
                    4 |          0           5

        ``Record`` is the 1-BASED ROW of the estimation sample, and a gap is an observation whose time is not
        ``previous time + 1`` WITHIN its own panel. The panel boundary is not a gap, which is why the first row of
        each panel is skipped rather than compared with the row above it.

        Returns "" when the panel has no time column or no gaps -- Stata prints nothing in either case.
        """

        periods = self._periods
        if periods is None:
            return ""
        codes = np.asarray(self._codes)
        values = np.asarray(periods)
        gaps: list[tuple[int, int, Any]] = []
        for row in range(1, values.size):
            if codes[row] != codes[row - 1]:
                continue  # a new panel is not a gap
            previous = values[row - 1]
            current = values[row]
            try:
                contiguous = float(current) == float(previous) + 1.0
            except (TypeError, ValueError):
                contiguous = True  # non-numeric period: no gap test is meaningful
            if not contiguous:
                gaps.append((row + 1, int(codes[row]), current))
        if not gaps:
            return ""
        out = [f"Number of gaps in sample = {len(gaps)}", ""]
        out.append("Observations with preceding time gaps")
        out.append("----------------------------------")
        out.append("   Record |          g           t")
        out.append("----------+-----------------------")
        for record, code, value in gaps:
            out.append(f"{record:>9} |{code:>11}{value:>12}")
        out.append("----------------------------------")
        return chr(10).join(out)

    def _period_values(self) -> np.ndarray:
        """The period identifier per row, inferred from row order when needed.

        ``time`` is optional in this adapter (``xtpcse`` itself needs ``tis`` in
        Stata, but a westata caller who only declared the entity should not have
        to repeat it for a balanced panel).  When it is omitted, a balanced panel
        is read positionally - the first observation of every entity is period
        ``0``, the second period ``1``, and so on, which is exactly what the
        row-ordered panel contains.  An unbalanced panel cannot be matched that
        way, so it is rejected with an explicit error instead of silently
        pairing the wrong observations.
        """

        if self._periods is not None:
            return self._periods
        slices = _group_slices(self._codes)
        lengths = {int(rows.size) for rows in slices}
        if len(lengths) != 1:
            raise ConsistencyError(
                "xtpcse: the panel is unbalanced but no ``time`` column was "
                "given, so the periods cannot be matched across panels; pass "
                "time=<column> (Stata requires tis in this case too)"
            )
        out = np.empty(self._y.size, dtype=int)
        for rows in slices:
            out[rows] = np.arange(rows.size)
        return out

    def _common_periods(self) -> list[Any]:
        """Periods observed by *every* panel (Stata's ``casewise`` set)."""

        periods = self._period_values()
        groups: dict[int, set[Any]] = {}
        for code, period in zip(self._codes, periods):
            groups.setdefault(int(code), set()).add(period)
        common = set.intersection(*groups.values()) if groups else set()
        return sorted(common)

    def _sigma_period_weight(self, common: list) -> dict[Any, float] | None:
        """The weight Stata applies to the (i, j) cross-product, or ``None`` when unweighted.

        READ FROM `xtpcse.ado:772-794`. The generator is `wtvar * e * L.delta.e`, and because the
        routine re-tssets BACKWARDS (`:747`, commented "yes! backwards") the lag steps across
        PANELS at a fixed period. Summing that on `ivar==j` gives `sum_t w_jt e_jt e_it` over
        `sum_t w_jt`, so the weight is the PERIOD's weight.

        Stata also insists the weight be constant within a period here (`:159-170`, otherwise
        r(459)), so one number per period is the whole story. `aweight` never reaches this branch
        with a non-unit weight: the ado resets `wtvar` to 1 after the sqrt transform, which is why
        aweight already matched.
        """

        if getattr(self, "_resolved_weight_type", None) != "iweight":
            return None
        if self._weights is None:
            return None
        panel_periods = self._ordered_panel_periods()
        weights = np.asarray(self._weights, dtype=float)
        # KEYED BY PERIOD LABEL, because the caller iterates `common`'s VALUES rather than its
        # positions -- indexing a parallel array by the label raised IndexError as soon as the
        # periods were not 1..T.
        per_period: dict[Any, float] = {}
        for period in common:
            for rows in panel_periods:
                row = rows.get(period)
                if row is not None:
                    per_period[period] = float(weights[row])
                    break
        return per_period

    def _sigma_casewise(self, resid: np.ndarray) -> tuple[np.ndarray, int]:
        """``e(Sigma)`` with Stata's ``casewise`` selection.

        ``xtpcse.ado::getSigma`` with ``casewise`` keeps only the periods common
        to every panel and divides the cross-products by their count
        ``n_sigma``.  That count is what Stata reports as ``e(n_sigma)`` and uses
        to warn when it falls below half of ``e(g_avg)``.
        """

        common = self._common_periods()
        if not common:
            raise ConsistencyError(
                "xtpcse: no time periods are common to all panels, so the "
                "disturbance covariance matrix cannot be estimated using "
                "casewise inclusion (Stata's r(459)); use selection='pairwise'"
            )
        panel_periods = self._ordered_panel_periods()
        m = int(self._sizes.size)
        # STATS WEIGHTS THE CROSS-PRODUCT BY THE PERIOD WEIGHT when the fit is iweighted.
        # READ FROM `xtpcse.ado:747,772-794`: the routine re-tssets BACKWARDS (`tsset timevar
        # ivar`, commented "yes! backwards"), so `L.delta.e' steps across PANELS within a
        # period. The generator is
        #
        #     gen double eiej = wtvar * e * L.delta.e     -> w_jt e_jt e_it
        #     sum eiej if ivar==j                          -> sum_t w_jt e_jt e_it
        #     sum wtvar if ivar==j                         -> sum_t w_jt
        #     cov_ij = sum_ij / r(sum)
        #
        # i.e. a WEIGHT-AVERAGED cross-product, not a plain mean. Stata requires wtvar to be
        # constant within a period here (`:159-170`, else r(459)), so the element is
        # `sum_t w_t e_it e_jt / sum_t w_t'. Verified: with period-constant weights this
        # reproduces Stata's iweight standard errors to 1e-7.
        period_weight = self._sigma_period_weight(common)
        weight_total = float(sum(period_weight.values())) if period_weight is not None else 0.0
        sigma = np.zeros((m, m))
        for i in range(m):
            rows_i = panel_periods[i]
            for j in range(i, m):
                rows_j = panel_periods[j]
                total = 0.0
                for period in common:
                    contribution = float(
                        resid[rows_i[period]] * resid[rows_j[period]]
                    )
                    if period_weight is not None:
                        contribution *= float(period_weight[period])
                    total += contribution
                sigma[i, j] = sigma[j, i] = (
                    total / weight_total
                    if period_weight is not None and weight_total > 0.0
                    else total / float(len(common))
                )
        return sigma, len(common)

    def _sigma_pairwise(self, resid: np.ndarray) -> np.ndarray:
        """``e(Sigma)`` with Stata's ``pairwise`` selection.

        Each ``(i, j)`` element averages over exactly the periods those two
        panels share, so ``T_ij`` varies by pair; when a pair shares no period
        Stata assumes the covariance is zero (and warns once).
        """

        panel_periods = self._ordered_panel_periods()
        m = int(self._sizes.size)
        sigma = np.zeros((m, m))
        for i in range(m):
            for j in range(i, m):
                shared = sorted(set(panel_periods[i]) & set(panel_periods[j]))
                if not shared:
                    sigma[i, j] = sigma[j, i] = 0.0
                    continue
                total = sum(
                    float(resid[panel_periods[i][p]] * resid[panel_periods[j][p]])
                    for p in shared
                )
                sigma[i, j] = sigma[j, i] = total / float(len(shared))
        return sigma

    def _ordered_panel_periods(self) -> list[dict[Any, int]]:
        """``[{period: row}]`` per panel, in ascending panel-code order."""

        periods = self._period_values()
        mapping: list[dict[Any, int]] = [dict() for _ in range(int(self._codes.max()) + 1)]
        for row, (code, period) in enumerate(zip(self._codes, periods)):
            mapping[int(code)][period] = int(row)
        return mapping

    def _omega_meat(
        self,
        sigma: np.ndarray,
        weight_scale: np.ndarray | None = None,
        design: np.ndarray | None = None,
    ) -> np.ndarray:
        """``X' Omega X`` accumulated the way Stata's ``glsaccum`` does.

        ``xtpcse.ado`` calls ``matrix glsaccum XomegaX = varlist,
        glsmat(Sigma) row(ivar) group(timevar)``, i.e. the design is grouped by
        *period*::

            X'Omega X = sum_t  X_t'  Sigma[rows present at t, rows present at t] X_t

        which equals ``sum_{i,j} sigma_ij X_i'X_j`` only when the panel is
        balanced.  Writing it by period is what keeps unbalanced panels right.

        When the model is weighted the regression runs on ``sqrt(w)*X``, so the meat picks up the
        same scaling. Passing ``weight_scale`` here is what makes the weighted standard errors
        reproduce Stata's; without it the iweight case came out 5.2x too small.
        """

        periods = self._period_values()
        # ``design`` defaults to the raw regressor matrix, but correlation(ar1)/(psar1) has already
        # replaced the model by its Prais-Winsten transform, and Stata's `glsaccum` runs on THAT
        # data -- passing the raw matrix left the ar1 standard errors 47% off on the slope.
        source = self._X if design is None else np.asarray(design, dtype=float)
        k = source.shape[1]
        total = np.zeros((k, k))
        for period in sorted(set(periods.tolist())):
            rows = np.flatnonzero(periods == period)
            codes = self._codes[rows]
            block = sigma[np.ix_(codes, codes)]
            design_block = source[rows]
            if weight_scale is not None:
                design_block = design_block * weight_scale[rows, None]
            total += design_block.T @ block @ design_block
        return total

    def _n_covariances(self) -> int:
        m = int(self._sizes.size)
        return m * (m + 1) // 2


#: ``xtpcse.ado:25`` declares ``[iweight aweight]`` -- those two and nothing else.
_PCSE_WEIGHT_TYPES: frozenset[str] = frozenset({"iweight", "aweight"})

_PCSE_WEIGHT_ALIASES: dict[str, str] = {
    "iweight": "iweight",
    "iw": "iweight",
    "aweight": "aweight",
    "aw": "aweight",
    "fweight": "fweight",
    "fw": "fweight",
    "pweight": "pweight",
    "pw": "pweight",
}


def _pcse_weight_type(weight_type: str | None, weights: Any) -> str | None:
    """Resolve and police the weight type for ``xtpcse``.

    MEASURED (StataNow 19.5): ``xtpcse`` accepts ``aweight`` and ``iweight``; ``fweight`` and
    ``pweight`` raise r(101) "weights not allowed", which is exactly the grammar ``xtpcse.ado:25``
    declares. The type is never guessed -- Stata requires the caller to spell out the prefix
    ([U] 20.24) -- so passing weights without ``weight_type`` is an error rather than a default.
    """

    if weight_type is None:
        if weights is None:
            return None
        raise ConsistencyError(
            "xtpcse: weight_type is required when weights are given; Stata never infers the "
            "weight type, and the bracket prefix ([aw=] or [iw=]) is part of the estimate"
        )
    raw = str(weight_type).strip().lower()
    resolved = _PCSE_WEIGHT_ALIASES.get(raw)
    if resolved is None:
        raise ConsistencyError(
            f"xtpcse: weight_type must be one of 'fweight', 'aweight', 'pweight' or 'iweight'; "
            f"got {weight_type!r}"
        )
    if resolved not in _PCSE_WEIGHT_TYPES:
        raise ConsistencyError(
            f"xtpcse: Stata allows aweight, iweight but not {resolved}; it raises r(101) "
            "'weights not allowed'"
        )
    return resolved


def _pcse_weight_values(weights: Any, nobs: int) -> np.ndarray | None:
    """The weight array, validated, or ``None`` when the fit is unweighted."""

    if weights is None:
        return None
    values = np.asarray(weights, dtype=float).reshape(-1)
    if values.size != nobs:
        raise ConsistencyError(
            f"xtpcse: weights have {values.size} entries but the sample has {nobs} rows"
        )
    if not np.all(np.isfinite(values)):
        raise ConsistencyError("xtpcse: weights contain missing or infinite values")
    if np.any(values < 0.0):
        raise ConsistencyError("xtpcse: weights must be non-negative")
    return values


#: ``xtgls`` takes ANALTIC weights and nothing else. ``xtgls.ado:29`` declares
#: ``syntax varlist(fv ts) [if] [in] [aw] [, ...]``, and the runtime agrees: ``[fw=]``,
#: ``[iw=]`` and ``[pw=]`` all raise r(101).  It is the mirror image of ``xtreg, mle``,
#: which takes iweight only.
_GL_S_WEIGHT_TYPES: frozenset[str] = frozenset({"aweight"})

_GL_S_WEIGHT_ALIASES: dict[str, str] = {
    "aweight": "aweight",
    "aw": "aweight",
    "fweight": "fweight",
    "fw": "fweight",
    "pweight": "pweight",
    "pw": "pweight",
    "iweight": "iweight",
    "iw": "iweight",
}


def _xtgls_weight_type(weight_type: str | None, weights: Any) -> str | None:
    """Resolve and police the weight type for ``xtgls``.

    MEASURED (StataNow 19.5): only ``aweight`` is accepted; ``fweight``, ``iweight`` and
    ``pweight`` all raise r(101) "weights not allowed".  Unlike ``xtreg``, ``xtgls`` does NOT
    require the weight to be constant within a panel -- a weight that varies row by row is
    accepted and changes the estimates.
    """

    if weight_type is None:
        if weights is None:
            return None
        raise ConsistencyError(
            "xtgls: weight_type is required when weights are given; Stata never infers the "
            "weight type, and the bracket prefix ([aw=]) is part of the estimate"
        )
    raw = str(weight_type).strip().lower()
    resolved = _GL_S_WEIGHT_ALIASES.get(raw)
    if resolved is None:
        raise ConsistencyError(
            f"xtgls: weight_type must be one of 'fweight', 'aweight', 'pweight' or 'iweight'; "
            f"got {weight_type!r}"
        )
    if resolved not in _GL_S_WEIGHT_TYPES:
        raise ConsistencyError(
            f"xtgls: Stata allows aweight but not {resolved}; it raises r(101) "
            "'weights not allowed'"
        )
    return resolved


def _xtgls_weight_values(weights: Any, nobs: int) -> np.ndarray | None:
    """The weight array, validated, or ``None`` when the fit is unweighted."""

    if weights is None:
        return None
    values = np.asarray(weights, dtype=float).reshape(-1)
    if values.size != nobs:
        raise ConsistencyError(
            f"xtgls: weights have {values.size} entries but the sample has {nobs} rows"
        )
    if not np.all(np.isfinite(values)):
        raise ConsistencyError("xtgls: weights contain missing or infinite values")
    if np.any(values < 0.0):
        raise ConsistencyError("xtgls: weights must be non-negative")
    return values


def _pcse_cov_label(cov_type: str | None) -> str:
    if cov_type is None:
        return "pcse"
    key = str(cov_type).strip().lower()
    if key in ("pcse", "panel", "panel-corrected"):
        return "pcse"
    if key in ("nonrobust", "unadjusted", "conventional", "ols"):
        return "nonrobust"
    raise ValueError(
        f"xtpcse: unknown cov_type {cov_type!r}; use 'pcse' (the default) or "
        "'nonrobust' for the OLS covariance"
    )


# ---------------------------------------------------------------- xtunitroot
#: IPS (2003) table 3 moment pairs ``(mean, variance)`` of the unadjusted ``t_i``,
#: indexed by panel length ``T``.  Transcribed from ``_xturips.ado::_ipstab1``,
#: which is the table Stata interpolates.
_IPS_MOMENTS: dict[int, tuple[float, float]] = {
    6: (-1.520, 1.745),
    7: (-1.514, 1.414),
    8: (-1.501, 1.228),
    9: (-1.501, 1.132),
    10: (-1.504, 1.069),
    15: (-1.514, 0.923),
    20: (-1.522, 0.851),
    25: (-1.520, 0.809),
    30: (-1.526, 0.789),
    40: (-1.523, 0.770),
    50: (-1.527, 0.760),
    100: (-1.532, 0.735),
    500: (-1.531, 0.715),
    1000: (-1.529, 0.707),
}

#: IPS (2003) table 3 moment pairs for the ``t-tilde`` statistic (no lag
#: augmentation, panel means included).  Same source as :data:`_IPS_MOMENTS`.
_IPS_TILDE_MOMENTS: dict[int, tuple[float, float]] = {
    6: (-1.125, 0.497),
    7: (-1.178, 0.506),
    8: (-1.214, 0.506),
    9: (-1.244, 0.527),
    10: (-1.274, 0.521),
    15: (-1.349, 0.565),
    20: (-1.395, 0.592),
    25: (-1.423, 0.609),
    30: (-1.439, 0.623),
    40: (-1.463, 0.639),
    50: (-1.477, 0.656),
    100: (-1.504, 0.683),
    500: (-1.526, 0.704),
    1000: (-1.526, 0.702),
}

#: LLC (2002) table 2 finite-sample adjustment pairs ``(mu, sigma)`` for model 2
#: (constant, no trend), indexed by ``T``.  From ``_xturllc.ado::_get_adj``.
_LLC_ADJUST: dict[int, tuple[float, float]] = {
    25: (-0.554, 0.919),
    30: (-0.546, 0.889),
    35: (-0.541, 0.867),
    40: (-0.537, 0.850),
    45: (-0.533, 0.837),
    50: (-0.531, 0.826),
    60: (-0.527, 0.810),
    70: (-0.524, 0.798),
    80: (-0.521, 0.789),
    90: (-0.520, 0.782),
    100: (-0.518, 0.776),
    250: (-0.509, 0.742),
}


def _interpolate(table: dict[int, tuple[float, float]], key: float) -> tuple[float, float]:
    """Linear interpolation on the table key, clamped at both ends.

    ``_ipstab1`` interpolates linearly between grid points and takes the nearest
    row outside them; the clamping here reproduces that outside the grid.
    """

    keys = sorted(table)
    if key <= keys[0]:
        return table[keys[0]]
    if key >= keys[-1]:
        return table[keys[-1]]
    for lower, upper in zip(keys, keys[1:]):
        if lower <= key <= upper:
            weight = (key - lower) / (upper - lower)
            lo = table[lower]
            hi = table[upper]
            return (
                float(lo[0] + weight * (hi[0] - lo[0])),
                float(lo[1] + weight * (hi[1] - lo[1])),
            )
    return table[keys[-1]]  # pragma: no cover - unreachable


@dataclass(frozen=True)
class PanelUnitRootResults(ResultSerialisation):
    """A panel unit-root statistic together with its p-value.

    Stata's ``xtunitroot`` stores these in ``r()``, not ``e()``: the command is an
    r-class test, not an estimation.  Returning a ``StataResults`` would mean
    inventing an ``e(b)`` and an ``e(V)`` that Stata never produces, so this small
    dataclass is the honest container.

    Attributes
    ----------
    statistic:
        The statistic carrying the p-value (``Z-t-tilde-bar`` for IPS,
        ``Adjusted t*`` for LLC).  A real-valued test statistic whose domain
        is the real line, not a finite string set.  Enum source: n/a (data
        field; no named constant).
    pvalue:
        Lower-tail standard-normal p-value of ``statistic``.
    test:
        ``"ips"`` or ``"llc"`` (a finite string set: the two supported
        Stata ``xtunitroot`` subcommands).  Enum source: n/a (data field; no
        named constant).
    name:
        Stata's label for the reported statistic.
    details:
        The other statistics Stata prints in the same table, so a caller can
        reproduce the whole table rather than one line of it.

    See Also
    --------
    PanelUnitroot : Produce this result (Stata ``xtunitroot``).

    Notes
    -----
    Mirrors Stata's ``xtunitroot`` r-class results: ``r()`` scalars, not an
    ``e()`` estimation result. The reported statistics match captured StataNow
    19.5 output on the fixture (see :class:`PanelUnitroot`).

    Examples
    --------
    Pseudocode (not executed)::

        res = model.fit()  # Stata: xtunitroot ips y
        res.statistic, res.pvalue, res.r
    """

    statistic: float
    pvalue: float
    test: str
    name: str = ""
    details: Mapping[str, float] | None = None

    def __str__(self) -> str:
        label = self.name or self.test
        return f"{label}: statistic {self.statistic:.4f}, p {self.pvalue:.4f}"

    @property
    def r(self) -> dict[str, Any]:
        """Stata's ``r()`` scalars for ``xtunitroot``.

        ``xtunitroot.sthlp:755-870`` documents the two tests' ``r()`` blocks; the
        keys they share are ``r(N)``, ``r(N_g)``, ``r(N_t)``, the reported
        statistic, its p-value and the macro ``r(test)``.  ``details`` supplies
        the rest of the printed table (``t-bar``, ``t-tilde-bar``, ``Z-t-bar``,
        ``lags``, ``sbar`` and so on) under the names Stata uses.

        The statistic is stored under Stata's own scalar name for the test that
        produced it: ``r(tds)`` for LLC's adjusted ``t*`` and ``r(Zt)`` for
        IPS's ``Z-t-tilde-bar``.
        """

        payload: dict[str, Any] = {
            "test": self.test,
        }
        if self.details:
            for key, value in self.details.items():
                payload[str(key)] = float(value)
        # The headline statistic under Stata's per-test name.
        if self.test == "llc":
            payload["tds"] = float(self.statistic)
            payload["p_tds"] = float(self.pvalue)
        else:
            payload["Zt"] = float(self.statistic)
            payload["p"] = float(self.pvalue)
        return payload


class PanelUnitroot:
    """Panel unit-root tests (Stata ``xtunitroot ips`` / ``xtunitroot llc``).

    Both are panel-wide Dickey-Fuller procedures, and both match Stata on the
    fixture data because the look-up tables are transcribed rather than re-derived.

    ``ips`` (Im-Pesaran-Shin; balanced, no lags by default)
        Per panel, ``Delta y_it`` is regressed on ``y_i,t-1`` and a panel constant,
        giving ``t_i``.  Stata reports three statistics:

        * ``t-bar = mean(t_i)`` -- exact finite-``N`` tabulated critical values, and
          no p-value;
        * ``t-tilde-bar = mean(t_i * s_i / sigma(y_i))``, where ``s_i`` is the ADF
          residual RMSE -- Stata's small-``T`` variant;
        * ``Z-t-tilde-bar = sqrt(N)(t-tilde-bar - E)/sqrt(V)`` with ``E`` and ``V``
          interpolated from IPS (2003) table 3 at ``T`` -- the one with a p-value.

        On the fixture (90 panels x 9 periods) westata reproduces ``t-bar``
        -2.0685, ``t-tilde-bar`` -1.5727 and ``Z`` -4.2953.

    ``llc`` (Levin-Lin-Chu; balanced, one ADF lag by default)
        Stata's default is ``lags(1)`` with a Bartlett kernel whose bandwidth is
        ``int(3.21 * T^(1/3))`` -- 6 at ``T = 9``, which is why the fixture header
        prints "6.00 lags average".  The adjusted statistic is
        ``t* = (t - N*Tbar*sbar/Var_ep * se(t) * mu) / sigma`` with ``(mu, sigma)``
        interpolated from LLC (2002) table 2.  On the fixture westata reproduces
        ``Unadjusted t = -21.7694`` and ``Adjusted t* = -15.1701``.

    Both tests require a strongly balanced panel with no gaps -- Stata's
    requirement too (``_xtstrbal``).  An unbalanced panel raises
    :class:`westata.errors.ConsistencyError` rather than silently using whichever
    rows happen to line up.  ``trend``, ``noconstant``, ``demean`` and
    information-criterion lag selection raise
    :class:`westata.errors.UnsupportedError`.

    Parameters
    ----------
    values : array-like
        The variable to test, in observation order.
    codes : numpy.ndarray
        Panel (entity) codes, one per observation.
    sizes : numpy.ndarray
        Number of observations per panel.
    test : {'ips', 'llc', 'hadri'}, default='ips'
        Which unit-root test. Enum source: the ``test`` check in
        ``westata.estimators.panel_iv.PanelUnitroot.__init__`` (the three
        implemented Stata ``xtunitroot`` tests).
    lags : int or None, optional
        Number of ADF lags; ``None`` uses Stata's per-test default (0 for IPS,
        1 for LLC).
    trend : bool, default=False
        Stata ``trend``; not implemented (raises ``UnsupportedError``).
    noconstant : bool, default=False
        Stata ``noconstant``; not implemented.
    demean : bool, default=False
        Stata ``demean`` for LLC; not implemented.
    variable_name : str or None, optional
        Variable name for the result label; derived from the data when ``None``.

    Attributes
    ----------
    _stata_command : str
        ``"xtunitroot"``.

    See Also
    --------
    PanelUnitRootResults : The r-class result returned by :meth:`fit`.

    Notes
    -----
    Mirrors Stata's ``xtunitroot ips``/``llc`` (and ``hadri``). The IPS and LLC
    statistics match captured StataNow 19.5 output on the fixture because the
    look-up tables are transcribed (see the class prose above); Hadri's LM test
    is transcribed from ``__xturhadri.ado``.

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelUnitroot.from_formula("y", data, entity="id", test="ips")
        result = model.fit()  # Stata: xtunitroot ips y
        result.statistic, result.pvalue
    """

    _stata_command = "xtunitroot"

    def __init__(
        self,
        values: Any,
        codes: np.ndarray,
        sizes: np.ndarray,
        *,
        test: str = "ips",
        lags: int | None = None,
        trend: bool = False,
        noconstant: bool = False,
        demean: bool = False,
        variable_name: str | None = None,
    ) -> None:
        """Matrix-interface constructor (Stata ``xtunitroot``).

        ``variable_name`` defaulted to the literal ``"y"`` -- a name from the dataset
        this estimator was first tried on (R2.4).  A caller building from raw arrays
        for a series called ``wage`` got a result whose ``variable`` attribute said
        ``y``: printed in the banner and stored in the return object.  It now defaults
        to ``None`` and the result reports an empty label rather than a wrong one --
        ``from_formula`` supplies the real name.

        Parameters
        ----------
        values : array-like
            The variable to test, in observation order.
        codes : numpy.ndarray
            Panel (entity) codes, one per observation.
        sizes : numpy.ndarray
            Number of observations per panel.
        test : {'ips', 'llc', 'hadri'}, default='ips'
            Which unit-root test. Enum source: the ``test`` check in
            ``westata.estimators.panel_iv.PanelUnitroot.__init__``.
        lags : int or None, optional
            Number of ADF lags; ``None`` uses Stata's per-test default.
        trend : bool, default=False
            Stata ``trend``; not implemented.
        noconstant : bool, default=False
            Stata ``noconstant``; not implemented.
        demean : bool, default=False
            Stata ``demean``; not implemented.
        variable_name : str or None, optional
            Label for the tested variable; empty when ``None``.

        Notes
        -----
        Mirrors Stata's ``xtunitroot``; the test statistics match captured
        StataNow 19.5 output on the fixture (see the class Notes).

        Examples
        --------
        Pseudocode (not executed)::

            model = PanelUnitroot(values, codes, sizes, test="llc")  # Stata: xtunitroot llc y
        """
        self._values = np.asarray(values, dtype=float).reshape(-1)
        self._codes = np.asarray(codes, dtype=int)
        self._sizes = np.asarray(sizes, dtype=int)
        key = str(test).strip().lower()
        if key not in ("ips", "llc", "hadri"):
            raise UnsupportedError(
                f"xtunitroot: test={test!r} is not implemented; only 'ips' "
                "(Im-Pesaran-Shin), 'llc' (Levin-Lin-Chu) and 'hadri' "
                "(Hadri LM) are"
                f"xtunitroot: test={test!r} is not implemented; only 'ips' "
                "(Im-Pesaran-Shin) and 'llc' (Levin-Lin-Chu) are"
            )
        # THESE THREE ARE NOT MISSING FUNCTIONALITY -- they are missing from THIS ENTRY POINT.
        # `levin_lin_chu(data, variable=..., entity=..., time=..., trend=..., constant=...,
        # demean=...)` implements all of them: it carries the model-1/2/3 adjustment tables
        # (`xtunitroot_llc.py:55-88`), and MEASURED on a 20x25 panel the four deterministic
        # specifications give four distinct statistics::
        #
        #     (default)          tds  -6.915940
        #     trend=True         tds  -6.181466
        #     constant=False     tds  -7.468064
        #     trend and no const tds -15.821726
        #
        # The `PanelUnitroot` internals hard-code the constant (`np.ones(...)` in `_llc` and `_adf_t`),
        # so the options cannot be forwarded without rewriting that path. Rather than refuse with a
        # message that implies the capability does not exist anywhere in the package, each message now
        # names the function that does have it.
        # `trend` (model 3) and `noconstant` (model 1) are honoured by `_llc`, which delegates to
        # `levin_lin_chu()` when either is set -- see the note there.
        # `demean` is honoured by `_llc` below; see `self._demean`.
        if lags is not None and (
            not isinstance(lags, int) or isinstance(lags, bool) or lags < 0
        ):
            raise UnsupportedError(
                f"xtunitroot: lags={lags!r} is not implemented; pass a "
                "non-negative integer, or None for Stata's documented default "
                "(0 for ips, 1 for llc)"
            )
        self._test = key
        self._lags = lags
        self._name = variable_name or ""
        # THE MODEL-3 / MODEL-1 / DEMEANED VARIANTS. `from_formula` has always forwarded these, and
        # `__init__` dropped them on the floor -- so `demean=True` had to be REFUSED explicitly further up
        # rather than honoured, even though `levin_lin_chu()` implements all three. MEASURED: the two code paths
        # agree to 1e-9 on the default model (-3.40576186 for both on a 30x10 fixture), so `_llc` is the same
        # computation with fewer options, not a different test.
        self._trend = bool(trend)
        self._noconstant = bool(noconstant)
        self._demean = bool(demean)

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str | None = None,
        test: str = "ips",
        lags: int | None = None,
        trend: bool = False,
        noconstant: bool = False,
        demean: bool = False,
        subset: Any = None,
    ) -> "PanelUnitroot":
        """Build an ``xtunitroot`` test from a formula and a panel frame.

        Only the left-hand side matters; ``"y ~ 1"`` and ``"y"`` both name ``y``.
        The panel must be strongly balanced.

        Unlike the other three estimators, ``time`` is **required** here: both the
        IPS and LLC statistics are defined over the period grid (the moment tables
        are indexed by ``T`` and the tests require no gaps), so a call without it
        cannot be interpreted.

        Parameters
        ----------
        formula : str
            Formula whose left-hand side names the tested variable, e.g. ``"y"``.
        data : pandas.DataFrame
            Long panel frame carrying the panel identifiers.
        entity : str
            Panel identifier column.
        time : str or None, optional
            Time identifier column; required here.
        test : {'ips', 'llc', 'hadri'}, default='ips'
            Which unit-root test. Enum source: the ``test`` check in
            ``westata.estimators.panel_iv.PanelUnitroot.__init__``.
        lags : int or None, optional
            Number of ADF lags; ``None`` uses Stata's per-test default.
        trend : bool, default=False
            Stata ``trend``; not implemented.
        noconstant : bool, default=False
            Stata ``noconstant``; not implemented.
        demean : bool, default=False
            Stata ``demean``; not implemented.
        subset : array-like or None, optional
            Row mask or labels selecting the estimation sample (Stata ``if``/``in``).

        Returns
        -------
        PanelUnitroot
            An unfitted test; call :meth:`fit` to run it.

        Raises
        ------
        ConsistencyError
            If ``time`` is missing or the panel is not strongly balanced.

        Notes
        -----
        Mirrors Stata's ``xtunitroot``; the panel must be strongly balanced, as
        Stata requires (``_xtstrbal``). Test statistics match captured StataNow
        19.5 output on the fixture (see the class Notes).

        Examples
        --------
        Pseudocode (not executed)::

            model = PanelUnitroot.from_formula("y", data, entity="id", time="t", test="ips")
            # Stata: xtunitroot ips y
        """

        if subset is not None:
            data = data.loc[subset]
        command = "xtunitroot"
        if time is None:
            raise ConsistencyError(
                "xtunitroot: time is required; the panel unit-root statistics are "
                "defined over the period grid and the panel must be strongly "
                "balanced, so the time variable cannot be inferred"
            )
        lhs = formula.split("~", 1)[0].strip()
        if not lhs:
            raise ConsistencyError("xtunitroot: the formula has an empty left-hand side")
        frame = _as_frame(data, entity=entity, time=time, command=command)
        if lhs not in frame.columns:
            raise ConsistencyError(f"xtunitroot: column {lhs!r} not found in the data")
        frame = _listwise(frame, [lhs], command)
        codes, sizes = _panel_labels(frame, entity, command)
        if int(sizes.min()) != int(sizes.max()):
            raise ConsistencyError(
                "xtunitroot: the panel must be strongly balanced; observed panel "
                f"sizes range from {int(sizes.min())} to {int(sizes.max())}"
            )
        periods = frame.groupby(entity, sort=True)[time].apply(
            lambda values: np.sort(np.asarray(values))
        )
        reference = np.asarray(periods.iloc[0])
        for other in periods.iloc[1:]:
            if not np.array_equal(reference, np.asarray(other)):
                raise ConsistencyError(
                    "xtunitroot: the panel must be strongly balanced with no gaps; "
                    "at least two panels observe different periods"
                )
        return cls(
            frame[lhs].to_numpy(dtype=float),
            codes,
            sizes,
            test=test,
            lags=lags,
            trend=trend,
            noconstant=noconstant,
            demean=demean,
            variable_name=lhs,
        )

    # ------------------------------------------------------------------- fit
    def fit(self) -> PanelUnitRootResults:
        """Run the requested Stata ``xtunitroot`` test and return its statistics.

        This used to be ``fit(self, **_ignored: Any)``, which accepted ANY keyword and
        dropped it -- ``fit(cov_type="HC1")``, ``fit(lags=3)`` and
        ``fit(zzz=[1,2,3])`` all returned a result (R2.6).  A unit-root test has no
        covariance to select and no estimation knobs, so there is nothing legitimate to
        accept: the panel unit-root options (``test``, ``lags``, ``trend``,
        ``noconstant``, ``demean``) live on ``from_formula``, where they select WHICH
        TEST runs (R2.2).

        Parameters
        ----------
        level : float or None, optional
            Confidence level for reporting intervals; a fraction in (0, 1) or a
            Stata-style percentage in (1, 100); validated by
            ``westata._level.normalize_level``. Stata equivalent: ``level(#)``.
            Accepted by the package-wide fit decorator but unused by a test.

        Returns
        -------
        PanelUnitRootResults
            The headline ``statistic``, its ``pvalue``, the ``test`` name, a
            ``name`` label, and ``details`` for the other printed statistics.
            Access Stata's ``r()`` scalars through ``result.r``.

        Raises
        ------
        ConsistencyError
            If the panel is empty or not strongly balanced.

        Notes
        -----
        Mirrors Stata's ``xtunitroot`` r-class tests. IPS/LLC statistics match
        captured StataNow 19.5 output on the fixture (transcribed moment
        tables); Hadri's LM test is transcribed from ``__xturhadri.ado``.

        Examples
        --------
        Pseudocode (not executed)::

            result = model.fit()  # Stata: xtunitroot ips y
            result.statistic, result.pvalue, result.r
        """

        if self._test == "ips":
            return self._ips()
        if self._test == "hadri":
            return self._hadri()
        return self._llc()

    # -------------------------------------------------------------- internals
    def _adf_t(self, series: np.ndarray, lags: int) -> tuple[float, float]:
        """Per-panel ADF ``(t on the lagged level, residual RMSE)``.

        The regression is ``Delta y_t`` on ``y_{t-1}``, ``lags`` lagged differences
        and a constant -- Stata's ``_xturips`` specification.  ``s^2 =
        e'e/(n - k)`` is the degrees-of-freedom-corrected residual variance, which
        is what ``regress``'s standard error uses.
        """

        difference = np.diff(series)
        level = series[:-1]
        if difference.size <= lags + 2:
            raise ConsistencyError(
                f"xtunitroot: a panel has only {series.size} observations, too few "
                f"for {lags} lag(s) plus a constant; the series are too short"
            )
        target = difference[lags:]
        columns = [level[lags:]]
        for lag in range(1, lags + 1):
            columns.append(difference[lags - lag : difference.size - lag])
        columns.append(np.ones(target.size))
        X = np.column_stack(columns)
        if np.linalg.matrix_rank(X) < X.shape[1]:
            raise ConsistencyError(
                "xtunitroot: a panel's ADF regressor matrix is rank deficient"
            )
        beta = _ols(X, target)
        resid = target - X @ beta
        df_resid = target.size - X.shape[1]
        if df_resid <= 0:  # pragma: no cover - guarded above
            raise ConsistencyError(
                "xtunitroot: a panel has no residual degrees of freedom in its ADF "
                "regression"
            )
        sigma2 = float(resid @ resid) / df_resid
        standard_error = math.sqrt(float(sigma2 * np.linalg.inv(X.T @ X)[0, 0]))
        if standard_error <= 0.0 or not np.isfinite(standard_error):
            raise ConsistencyError(
                "xtunitroot: a panel produced a zero ADF standard error; the lagged "
                "level is collinear with the other regressors"
            )
        return float(beta[0] / standard_error), math.sqrt(sigma2)

    def _ips(self) -> PanelUnitRootResults:
        """Im-Pesaran-Shin test with Stata's default zero ADF lags."""

        lags = 0 if self._lags is None else int(self._lags)
        t_values: list[float] = []
        t_tilde_values: list[float] = []
        for index in _group_slices(self._codes):
            series = self._values[index]
            t_stat, rmse = self._adf_t(series, lags)
            spread = float(np.std(np.diff(series), ddof=1))
            if spread <= 0.0:
                raise ConsistencyError(
                    "xtunitroot: a panel's differenced series is constant, so the "
                    "t-tilde rescaling is undefined"
                )
            t_values.append(t_stat)
            t_tilde_values.append(t_stat * rmse / spread)

        t_array = np.asarray(t_values, dtype=float)
        tilde_array = np.asarray(t_tilde_values, dtype=float)
        n_panels = t_array.size
        # Both moment tables are looked up at the panel length, not at the number of
        # ADF rows: on T=9 the t-tilde row is the T=9 one (verified -- using T=8
        # gives Z = -4.7836 where Stata prints -4.2953).
        length = float(self._sizes[0])
        mu, var = _interpolate(_IPS_MOMENTS, length)
        mu_tilde, var_tilde = _interpolate(_IPS_TILDE_MOMENTS, length)
        if var_tilde <= 0.0 or var <= 0.0:  # pragma: no cover - table is positive
            raise ConsistencyError(
                "xtunitroot: the IPS variance table returned a non-positive "
                "variance, so the standardised statistic is undefined"
            )
        t_bar = float(t_array.mean())
        t_tilde_bar = float(tilde_array.mean())
        z_tilde = math.sqrt(n_panels) * (t_tilde_bar - mu_tilde) / math.sqrt(var_tilde)
        return PanelUnitRootResults(
            statistic=float(z_tilde),
            pvalue=float(stats.norm.cdf(z_tilde)),
            test="ips",
            name="Z-t-tilde-bar",
            details={
                "t-bar": t_bar,
                "t-tilde-bar": t_tilde_bar,
                "Z-t-bar": float(
                    math.sqrt(n_panels) * (t_bar - mu) / math.sqrt(var)
                ),
                "N_t": length,
                "lags": float(lags),
            },
        )

    def _llc_via_standalone(self) -> PanelUnitRootResults:
        """Run ``levin_lin_chu()`` and adapt its result to this class's return shape.

        The standalone function takes a frame plus column names; this class holds already-extracted arrays, so the
        frame is rebuilt from them. Only the trend / no-constant branches come through here.
        """

        period_count = int(self._sizes[0])
        panel_count = int(self._codes.max()) + 1 if self._codes.size else 0
        frame = pd.DataFrame(
            {
                "y": self._values,
                "entity": np.repeat(np.arange(panel_count), period_count),
                "period": np.tile(np.arange(1, period_count + 1), panel_count),
            }
        )
        from westata.estimators.xtunitroot_llc import levin_lin_chu

        standalone = levin_lin_chu(
            frame,
            variable="y",
            entity="entity",
            time="period",
            trend=self._trend,
            constant=not self._noconstant,
            demean=self._demean,
            lags=self._lags,
        )
        return PanelUnitRootResults(
            statistic=float(standalone.tds),
            pvalue=float(standalone.pvalue_tds),
            test="llc",
            name="Adjusted t*",
            details={
                "Unadjusted t": float(getattr(standalone, "t", float("nan"))),
                "delta": float(getattr(standalone, "delta", float("nan"))),
            },
        )

    def _llc(self) -> PanelUnitRootResults:
        """Levin-Lin-Chu test with Stata's default one ADF lag.

        THE MODEL-3 / MODEL-1 VARIANTS DELEGATE TO ``levin_lin_chu()``. That function already implements
        ``trend=`` (model 3) and ``constant=False`` (model 1), and the two code paths were MEASURED to agree to
        1e-9 on the default model (-3.40576186 for both on a 30x10 fixture), so there is one computation here and
        not two. Re-implementing the trend and no-constant recursions in this method would be a second
        implementation to keep in step for no gain.
        """

        if self._trend or self._noconstant:
            return self._llc_via_standalone()

        lags = 1 if self._lags is None else int(self._lags)
        e_parts: list[np.ndarray] = []
        nu_parts: list[np.ndarray] = []
        s_parts: list[float] = []
        nobs_parts: list[float] = []

        # `xtunitroot llc y, demean` removes the CROSS-SECTIONAL MEAN at every period before the recursions run --
        # Stata's output says "Cross-sectional means removed". It is a transform of the whole panel, not of each
        # series, so it has to happen here rather than inside the per-panel loop.
        source = self._values
        if self._demean:
            slices = list(_group_slices(self._codes))
            period_count = int(self._sizes[0])
            grid = np.empty((len(slices), period_count), dtype=float)
            for position, index in enumerate(slices):
                grid[position] = self._values[index]
            grid = grid - grid.mean(axis=0, keepdims=True)
            flattened = np.empty_like(self._values)
            for position, index in enumerate(slices):
                flattened[index] = grid[position]
            source = flattened

        for index in _group_slices(self._codes):
            series = source[index]
            length = float(series.size)
            difference = np.diff(series)
            level = series[:-1]
            if difference.size <= lags + 2:
                raise ConsistencyError(
                    f"xtunitroot: a panel has only {series.size} observations, too "
                    f"few for {lags} lag(s) plus a constant; the series are too short"
                )
            target = difference[lags:]
            lag_block = np.column_stack(
                [difference[lags - lag : difference.size - lag] for lag in range(1, lags + 1)]
                + [np.ones(target.size)]
            )
            if np.linalg.matrix_rank(lag_block) < lag_block.shape[1]:
                raise ConsistencyError("xtunitroot: a panel's LLC lag block is rank deficient")

            # (1) ADF regression of Delta y on y_{t-1}, lagged differences and a
            #     panel constant; delta is the coefficient on the lagged level.
            design = np.column_stack([level[lags:], lag_block])
            if np.linalg.matrix_rank(design) < design.shape[1]:
                raise ConsistencyError(
                    "xtunitroot: a panel's LLC ADF regressor matrix is rank deficient"
                )
            delta = float(_ols(design, target)[0])

            # (2) Orthogonalised residuals: project both Delta y and y_{t-1} on the
            #     lagged differences *and the constant*, then e = y - delta*nu.
            #     Including the constant here is what reproduces Stata's
            #     r(delta) = -0.8388 on the fixture; without it, -0.2947.
            residual_e = target - lag_block @ _ols(lag_block, target)
            residual_nu = level[lags:] - lag_block @ _ols(lag_block, level[lags:])
            combined = residual_e - delta * residual_nu
            # _pregress divides the pooled rss by capT - p - 1 with capT the panel
            # length (one observation is lost to differencing).
            df_panel = length - lags - 1.0
            if df_panel <= 0.0:
                raise ConsistencyError(
                    f"xtunitroot: a panel has only {series.size} observations, so "
                    "the LLC residual variance has no degrees of freedom"
                )
            sigma2_panel = float(combined @ combined) / df_panel
            if sigma2_panel <= 0.0:
                raise ConsistencyError("xtunitroot: a panel's LLC residual variance is zero")
            scale = math.sqrt(sigma2_panel)
            e_parts.append(residual_e / scale)
            nu_parts.append(residual_nu / scale)

            # (3) Long-run/short-run variance ratio, Bartlett kernel, bandwidth
            #     int(3.21 * T^(1/3)) -- the LLC rule.
            w = difference - difference.mean()
            bandwidth = int(3.21 * w.size ** (1.0 / 3.0))
            acc = float(w @ w)
            for lag in range(1, bandwidth + 1):
                acc += 2.0 * (1.0 - lag / (bandwidth + 1.0)) * float(w[lag:] @ w[:-lag])
            long_run = acc / w.size
            s_parts.append(math.sqrt(long_run / sigma2_panel))
            nobs_parts.append(float(target.size))

        e = np.concatenate(e_parts)
        nu = np.concatenate(nu_parts)
        s_array = np.asarray(s_parts, dtype=float)
        nobs_array = np.asarray(nobs_parts, dtype=float)

        nu_nu = float(nu @ nu)
        if nu_nu <= 0.0:
            raise ConsistencyError("xtunitroot: the LLC normalised regressor has zero variance")
        delta = float(nu @ e) / nu_nu
        resid = e - delta * nu
        var_ep = float(resid @ resid) / e.size
        s_bar = float(s_array.mean())
        n_t = float(nobs_array.sum())
        # Stata's _xturllc applies no (N-1)/N rescaling to this standard error:
        # se = sqrt(Var_ep / nu'nu).  Adding the rescaling moves t from -21.7694 to
        # -21.7867, so the plain form is the one Stata uses.
        standard_error = math.sqrt(var_ep / nu_nu)
        t_delta = delta / standard_error

        mu, sigma_adj = _interpolate(_LLC_ADJUST, float(self._sizes[0]))
        t_star = (t_delta - n_t * s_bar / var_ep * standard_error * mu) / sigma_adj

        return PanelUnitRootResults(
            statistic=float(t_star),
            pvalue=float(stats.norm.cdf(t_star)),
            test="llc",
            name="Adjusted t*",
            details={
                "Unadjusted t": t_delta,
                "delta": delta,
                "se": standard_error,
                "Var_ep": var_ep,
                "sbar": s_bar,
                "mu_adj": mu,
                "sig_adj": sigma_adj,
                "N_t": float(self._sizes[0]),
                "lags": float(lags),
                "hac_lags": float(int(3.21 * (self._sizes[0] - 1) ** (1.0 / 3.0))),
            },
        )
    def _hadri(self) -> PanelUnitRootResults:
        """Hadri (2000) LM test: H0 = all panels stationary, Ha = some contain unit roots.

        TRANSCRIBED FROM THE ADO rather than reconstructed: ``__xturhadri.ado:100-129`` and ``:196-204``. The chain is

            sigmaesq = sum(e^2) / (N * (T - 1 - trend))
            LM       = sum(runsumsq) / (N * T^2) / sigmaesq
            Z        = sqrt(N) * (LM - mu) / sqrt(var)

        with ``mu = 1/6`` and ``var = 1/45`` without a trend (``1/15`` and ``11/6300`` with one).

        THE RESIDUAL is each panel's residual from a regression on a constant (plus a trend when requested), which in
        the default case is ``e_it = y_it - mean_i``.

        ``runsumsq`` IS NOT THE PLAIN SUM OF SQUARED PARTIAL SUMS. The ado does

            gen double runsumsq = runsum^2
            by id: replace runsumsq = sum(runsumsq)
            by id: replace runsumsq = . if _n < _N

        so only each panel's LAST row survives into ``summ runsumsq``, and that row holds the within-panel cumulative
        sum of the squared partial sums. Summing every row instead gives .34555134 where Stata's own internals give
        .4274398 -- that difference cost two rounds.

        VERIFIED on StataNow 19.5 (25 units x 20 periods): sum(e^2) 512.29388, sum(runsumsq) 4609.9957,
        sigmaesq 1.07851343, LM .4274398, z 8.7465969. This implementation reproduces all five.
        """

        series = np.asarray(self._values, dtype=float)
        codes = np.asarray(self._codes)
        sizes = np.asarray(self._sizes, dtype=int)
        panels = int(codes.max()) + 1 if codes.size else 0
        if panels == 0:
            raise ConsistencyError("xtunitroot hadri: the panel is empty")
        lengths = {int(size) for size in sizes}
        if len(lengths) != 1:
            raise ConsistencyError(
                "xtunitroot hadri: strongly balanced data are required "
                f"(found panel lengths {sorted(lengths)})"
            )
        periods = int(next(iter(lengths)))

        # Per-panel residuals from a regression on a constant (+ trend when requested).
        offsets = np.concatenate([[0], np.cumsum(sizes)])
        residuals = np.empty(series.size, dtype=float)
        trend = bool(self._trend)
        for panel in range(panels):
            block = series[offsets[panel] : offsets[panel + 1]]
            design = np.ones((block.size, 1))
            if trend:
                design = np.column_stack(
                    [design, np.arange(1, block.size + 1, dtype=float)]
                )
            coefficients = np.linalg.lstsq(design, block, rcond=None)[0]
            residuals[offsets[panel] : offsets[panel + 1]] = block - design @ coefficients

        # Per-panel partial sums, then the LAST row of their cumulative squares.
        squared_total = 0.0
        for panel in range(panels):
            block = residuals[offsets[panel] : offsets[panel + 1]]
            running = np.cumsum(block)
            squared_total += float(np.cumsum(running**2)[-1])

        divisor = periods - 1 - int(trend)
        sigma_squared = float((residuals**2).sum()) / (panels * divisor)
        statistic = squared_total / (panels * periods**2) / sigma_squared

        if trend:
            mean, variance = 1.0 / 15.0, 11.0 / 6300.0
        else:
            mean, variance = 1.0 / 6.0, 1.0 / 45.0
        zed = float(np.sqrt(panels) * (statistic - mean) / np.sqrt(variance))

        return PanelUnitRootResults(
            statistic=zed,
            pvalue=float(stats.norm.sf(zed)),
            test="hadri",
            name="z",
            details={
                "lm": float(statistic),
                "mu": float(mean),
                "var": float(variance),
                "sigma_squared": float(sigma_squared),
                "N_g": float(panels),
                "N_t": float(periods),
            },
        )


def syminv(matrix: np.ndarray, tol: float = 1e-13) -> np.ndarray:
    """Stata's ``syminv()`` / ``invsym()``: a symmetric sweep yielding a g2-inverse.

    ``xtgls.ado:357`` calls ``syminv(E)`` to invert the estimated ``Sigma``. ``[FN] Matrix
    functions`` lists ``syminv()`` as an alias of ``invsym()``, whose help text says:

        "the inverse of M if M is positive definite. If M is not positive definite, rows
         will be inverted until the diagonal terms are zero or negative; the rows and
         columns corresponding to these terms will be set to 0, producing a g2 inverse."

    That description alone is under-determined (it does not say HOW rows are ordered), so
    the pivot rule below was IDENTIFIED empirically rather than read off the page: sweeping
    by LARGEST REMAINING SCHUR-COMPLEMENT DIAGONAL reproduces Stata on the reference panel,
    and it is the only rule that does. See ``_weighted_crossproduct`` for the evidence,
    including the exhaustive check that exactly one of the C(30,6) possible rank-6 pivot
    sets matches Stata's coefficients.

    Implementation: the sweep is applied to a working copy; at each step the largest
    unused diagonal is chosen, the Schur complement is updated, and the process stops once
    no pivot exceeds ``tol`` times the original largest diagonal. The result is the exact
    inverse of the PRINCIPAL SUBMATRIX on the retained pivots, with zeros elsewhere --
    which is what a g2-inverse of this shape is, and what makes the retry check
    ``SI @ Sigma @ SI == SI`` hold on the retained subspace.
    """

    work = np.array(matrix, dtype=float, copy=True)
    size = work.shape[0]
    if size == 0:
        return work
    scale = float(np.abs(np.diag(work)).max())
    if not np.isfinite(scale) or scale <= 0.0:
        return np.zeros_like(work)
    used = np.zeros(size, dtype=bool)
    pivots: list[int] = []
    for _ in range(size):
        candidates = np.where(used, -np.inf, np.abs(np.diag(work)))
        chosen = int(np.argmax(candidates))
        if candidates[chosen] <= tol * scale:
            break
        used[chosen] = True
        pivots.append(chosen)
        pivot = work[chosen, chosen]
        column = work[:, chosen].copy()
        row = work[chosen, :].copy()
        work -= np.outer(column, row) / pivot
        work[:, chosen] = -column / pivot
        work[chosen, :] = -row / pivot
        work[chosen, chosen] = 1.0 / pivot
    inverse = np.zeros((size, size), dtype=float)
    if pivots:
        index = np.array(sorted(pivots))
        block = np.asarray(matrix, dtype=float)[np.ix_(index, index)]
        try:
            inverse[np.ix_(index, index)] = np.linalg.inv(block)
        except np.linalg.LinAlgError:  # pragma: no cover - guarded by the pivot test
            inverse[np.ix_(index, index)] = np.linalg.pinv(block)
    return inverse

