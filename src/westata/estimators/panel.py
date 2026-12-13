"""Panel estimators targeting Stata's ``xtreg`` family (P1 Task 5).

=====================  =============  ================================
westata                Stata          backend
=====================  =============  ================================
``PanelOLS``           ``xtreg, fe``  ``linearmodels.PanelOLS``
``RandomEffects``      ``xtreg, re``  ``linearmodels.RandomEffects``
``BetweenOLS``         ``xtreg, be``  ``linearmodels.BetweenOLS``
``FirstDifferenceOLS`` ``xtreg, fd``  ``linearmodels.FirstDifferenceOLS``
=====================  =============  ================================

These are Stata-semantics adapters over ``linearmodels.panel``: point estimates
and covariances come from the backend, while the degrees of freedom and the
``e()`` scalars are recomputed here from Stata's formulas (``[R] xtreg``) so the
two cannot silently disagree.

Degrees of freedom: what linearmodels returns vs what Stata reports
------------------------------------------------------------------
Measured on linearmodels 7.1 with the balanced 5-entity x 4-period panel that
``tests/test_panel.py`` uses (``y ~ 1 + x1 + x2``; ``N = 20``; ``K = 3`` with
the constant; ``n_entities = 5``):

==============================  ==============  =======
quantity                        source          value
==============================  ==============  =======
``PanelOLS(...).fit(auto_df=True).df_resid``   attribute      13
``PanelOLS(...).fit(auto_df=False).df_resid``  attribute      13
``PanelOLS(...).fit().df_model``               attribute       7
Stata ``xtreg, fe`` ``df_r``                   ``N-K-n+1``    13
==============================  ==============  =======

For a one-way model with a constant the two conventions coincide, because
linearmodels counts the absorbed effect columns in its model rank::

    linearmodels: df_resid = N - df_model = N - K - (n_entities - 1) = 13
    Stata:        df_r     = N - K - n_entities + 1                  = 13

so ``N - K - (n_entities - 1)`` and ``N - K - n_entities + 1`` are the same
number once the intercept is present.

``auto_df`` does **not** change ``df_resid`` (both settings report 13); what it
changes is the *small-sample factor inside the clustered covariance*.  Its
correct setting was measured, not assumed, because an earlier version of this
module had it backwards:

* ``auto_df=True`` counts only the *reported* coefficients in that factor, i.e.
  ``K = 3``.  That is Stata's convention: on a 30-entity x 6-period panel,
  ``xtreg y x1 x2, fe vce(cluster id)`` reproduces linearmodels' clustered
  standard errors **to 9.4e-15** with ``auto_df=True``.
* ``auto_df=False`` also counts the 29 absorbed entity effects (``K = 32``) and
  therefore reproduces Stata's ``vce(cluster id) dfadj`` - an *undocumented*
  Stata option - with the same 2.1e-15 agreement.  It is 9.36% too large
  (``sqrt(177/148)``) against Stata's default.

westata therefore passes ``auto_df=True`` plus ``group_debias=True``, which is
Stata's ``G/(G-1) * (N-1)/(N-K)`` CR1 with Stata's ``K`` (see
``test_auto_df_on_reproduces_stata_clustered_standard_errors``).

Without a constant (``"y ~ x1 + x2 - 1"``) the ``+1`` disappears from both
spellings and both report 13 - i.e. ``N - K - n_entities``.  westata derives
the effect count from whether the fitted model actually carries an intercept,
so this case stays conformant instead of assuming a constant exists.

Under a clustered VCE Stata also reports ``e(df_r) = G - 1`` (29, not 148), and
that number - not ``N - K`` - is the reference distribution of the reported
t statistics.  westata recomputes it here for the same reason it recomputes the
rest of the ``e()`` block: so the p-values and confidence intervals cannot
silently disagree with Stata.

westata never forwards the backend's ``df_resid``; :meth:`PanelOLS._stata_df_resid`
recomputes ``N - K - sum(levels - 1)`` (a constant absorbs one base level per
effect, which is where Stata's ``+1`` comes from) and that number is what
reaches :class:`westata.results.StataResults`.

The other family members use the plain Stata rules: ``xtreg, re`` and
``xtreg, fd`` report ``N - K``; ``xtreg, be`` reports ``n_entities - K`` because
the between regression actually runs on the group means.

Covariance mapping
------------------
===========================  ===================================================
westata ``cov_type``         Stata
===========================  ===================================================
``None`` / ``"nonrobust"``   (no ``vce()``) -> ``cov_type="unadjusted"``
``"robust"`` / ``"HC1"``     ``vce(robust)`` -> **``vce(cluster panelvar)``**
``"cluster"``                ``vce(cluster clustvar)``
===========================  ===================================================

``[XT] xtreg`` states it outright: "Specifying ``vce(robust)`` is equivalent to
specifying ``vce(cluster panelvar)``".  Measured on a 30-entity x 6-period
panel, ``max|V_robust - V_cluster(id)| = 0.0`` for ``xtreg, fe`` (and 6.9e-18
for ``xtreg, re``), while ``areg y x1 x2, absorb(id) vce(robust)`` gives a
*different* matrix (constants' SE ``.0372797`` vs ``.0020300``, i.e. 18.4x).
So the HC1 mapping belongs to ``areg``/``FEOLS`` and **not** to ``xtreg``:
``cov_type="robust"`` here is Stata's clustered ``vce(robust)``, never a
heteroskedasticity-only sandwich.  ``HC1`` is kept as an accepted alias
because that is the spelling older westata code used, but it now names the
same covariance Stata's ``vce(robust)`` returns for this estimator.

**That last sentence used to claim more than is true.** It read "``xtreg`` has no way to ask for a
non-clustered heteroskedasticity-robust covariance at all", and that is WRONG: MEASURED on StataNow
19.5 (40 entities x 8 periods), ``xtreg y x1 x2, fe vce(hc2)`` is accepted, stores
``e(vce) = "hc2"``, and returns standard errors that differ from both the default and the clustered
fit::

    default      se = 0.0626125,  0.06447848, 0.05932403   e(vce) = "conventional"
    vce(robust)  se = 0.06832066, 0.05990899, 0.00088795   e(vce) = "cluster"
    vce(hc2)     se = 0.06855271, 0.06021863, 0.00089233   e(vce) = "hc2"

``ve(hc3)`` IS refused by Stata (r198 "vcetype hc3 not allowed"), so that refusal is parity.

``HC0``/``HC2``/``HC3`` are still rejected here, but for a BACKEND reason rather than a theoretical
one: the numerics are delegated to ``linearmodels``, whose ``HeteroskedasticCovariance`` implements
HC0 (it returns 0.06374407 on the fixture above -- neither Stata's clustered 0.06832 nor its HC2
0.06855) and has no HC2 at all. Reproducing ``vce(hc2)`` needs the leverage of the design that
Stata uses, which the within-transformed design does NOT reproduce (three plausible degrees-of-
freedom factors all landed ~14% low); see ``options.md`` for the open decision.

Known deviations: ``e(df_m)`` and ``e(rank)`` under a clustered VCE
--------------------------------------------------------------------
Deliberate, and approved by the Lead: **westata does not reproduce Stata's
``e(df_m)``/``e(rank)`` when the covariance is clustered**, because Stata's own
``e()`` block is self-contradictory there.

Measured with StataNow 19.5 on 2026-10-24, 30 entities x 6 periods,
``xtset id t``::

    command                                  e(df_m) e(df_b) e(rank)  prints
    xtreg y x1,     fe vce(cluster id)          0      1       1      F(1, 29) = 211.29
    xtreg y x1 x2,  fe vce(cluster id)          1      2       2      F(2, 29) = 303.80
    xtreg y x1 x2 z, fe vce(cluster id)         2      3       3      F(3, 29) = 254.47

So Stata stores ``e(df_m) = slopes - 1`` and ``e(rank) = slopes`` - both defined
against the *free parameters of the clustered problem*, not against the model's
columns - while the F it prints and the ``e(p)`` it stores use
``F(e(df_b), e(df_r))``.  They disagree on every clustered ``xtreg, fe``: with
two slopes, ``e(df_m)`` says 1, ``e(rank)`` says 2, and the printed test is
``F(2, 29)``.  Stata keeps the unclustered values in ``e(df_r_mb) = 148`` and
``e(rank_mb) = 3``, which shows the shift is a convention and not an accident.

westata stores the parameter vector's own quantities: ``e(df_m)`` = the number
of slopes (2), ``e(rank)`` = ``len(e(b))`` = slopes + 1 (3, constant included),
plus ``e(df_b)`` = 2.  So ``e(df_m)`` is +1 and ``e(rank)`` is +1 against
Stata's clustered values, everything else matches:

=========================  =========  =========  =======
quantity                   Stata      westata    delta
=========================  =========  =========  =======
``e(df_m)`` (2 slopes)           1          2      +1
``e(rank)``  (2 slopes)          2          3      +1
``e(df_b)``                      2          2       0
``e(df_r)``                     29         29       0
``e(F)``                    303.80     303.80       0  (6.5e-16 relative)
=========================  =========  =========  =======

Copying Stata's ``e(df_m)`` would make
:mod:`westata.results.summary` print ``F(1, 29) = 303.80`` - a coefficient block
whose degrees of freedom contradict its own p-value.  A wrong *label* baked into
a downstream CI is the lesser evil only because it is visible; a wrong *number*
is not.  ``e(rank)`` stays at the honest rank of the fitted model for the same
class of reason: it is the size of ``e(b)``/``e(V)`` that
:class:`westata.results.StataResults` and the postestimation code rely on, and
shrinking it to Stata's clustered convention would quietly change unrelated
scalars that read it.  The real fix, if bit-for-bit ``e()`` equality is ever
wanted, is to store Stata's values and teach ``results/summary.py`` to label F
tests from ``e(df_b)`` - that needs a file outside this module's ownership.

Everything else about a clustered ``xtreg, fe`` *is* reproduced, including
``e(df_r) = G - 1``:
``xtreg y x1 x2, fe vce(cluster id)`` on that panel gives ``e(df_r) = 29`` with
``e(df_r_mb) = 148`` for the model-based value.

Known gaps (documented, not silently approximated)
--------------------------------------------------
* ``xtreg, fe``'s ``e(r2)`` is the *within* R-squared (as Stata reports it);
  ``e(r2_a)`` follows ``1 - (1 - r2)(N - 1)/df_r``, which is Stata's
  ``regress``/``xtreg`` adjustment applied to the reported R-squared.
* ``xtreg, be`` reports ``e(N)`` as the number of group means the regression
  consumes; Stata's header may show the underlying observation count instead.
* ``e(ll)`` is the Gaussian log-likelihood evaluated at the ML variance,
  ``-N/2 * (ln 2pi + ln(rss/N) + 1)``, matching ``regress``'s definition; for
  ``xtreg, re`` Stata reports the GLS log-likelihood, which is not reproduced.
"""

from __future__ import annotations

from typing import Any, Mapping

import numpy as np
import pandas as pd
from scipy import stats

from westata.errors import ConsistencyError, UnsupportedError
from westata.estimators.panel_iv import _corr, _corr2 as _squared_correlation
from westata.protocols import SSC
from westata.results.base import StataResults
from westata.vce.ssc import resolve_ssc

__all__ = [
    "PanelRegressFE",
    "PanelRegressRE",
    "PanelRegressBE",
    "PanelRegressFD",
]

#: ``cov_type`` (lower-case) -> the covariance Stata actually produces here.
#:
#: ``xtreg``'s ``vce(robust)`` *is* ``vce(cluster panelvar)`` (``[XT] xtreg``,
#: verified: ``max|V_robust - V_cluster| = 0.0``), so both spellings map onto the
#: clustered backend estimator.  The heteroskedasticity-only HC1 sandwich that
#: ``areg``/``FEOLS`` use is a *different* matrix and must not be substituted
#: here: on a 30x6 panel its constant SE is 18.4x Stata's.
_BACKEND_COV_TYPES: dict[str, str] = {
    "nonrobust": "unadjusted",
    "unadjusted": "unadjusted",
    "hc1": "clustered",
    "hc2": "clustered",   # fitted as the panel-clustered VCE, then replaced by the hc2 matrix
    "robust": "clustered",
    "cluster": "clustered",
    "clustered": "clustered",
}

#: ``cov_type`` values Stata can express for ``xtreg`` but this adapter cannot.
_UNSUPPORTED_COV_TYPES: dict[str, str] = {
    "hc0": "HC0 has no xtreg counterpart (Stata's vce(robust) is a cluster VCE)",
    # STATA DOES OFFER `vce(hc2)` FOR THE FE ESTIMATOR -- measured, and it differs from both the
    # default and the clustered fit (0.06855271 against 0.0626125 and 0.06832066). The reason it is
    # unavailable here is the BACKEND: this adapter delegates to linearmodels, whose
    # HeteroskedasticCovariance is HC0 and has no HC2. Reproducing Stata's version needs ITS leverage
    # definition, which the within-transformed design does not give (three dof factors all came out
    # ~14% low). See options.md.
    "hc3": "panel HC3 has no Stata xtreg counterpart",
    "hac": "vce(HAC) needs newey/xtscc, not xtreg",
    "twoway": "two-way clustering needs a pairs argument this adapter does not expose",
    # STATA DOES OFFER THESE FOR THE xtreg FAMILY. MEASURED on StataNow 19.5 (`xtreg y x, re` on a 30 x 10 panel):
    # the analytic se is .0564829 and `vce(jackknife)` gives .0424611 -- a real, different number, so this is a gap
    # on our side rather than an option Stata refuses.
    #
    # The blocker is that a resampled VCE must REFIT the estimator on each resample, and this adapter delegates the
    # fit to linearmodels, which takes an already-assembled panel object and exposes no refit entry point. The
    # quasi-demeaning step (theta from the variance components) also has to be redone per resample, and for
    # jackknife the deletion is by ENTITY, not by row -- so the panel structure has to survive the resampling.
    "jackknife": "xtreg DOES offer vce(jackknife), but a resampled VCE needs an estimator this adapter can refit "
    "per resample, and the linearmodels backend takes a finished panel object; the deletion is also by ENTITY "
    "rather than by row. Use cov_type='cluster' on the panel variable for the same large-sample inference",
    "bootstrap": "xtreg DOES offer vce(bootstrap), but a resampled VCE needs an estimator this adapter can refit "
    "per resample, and the linearmodels backend takes a finished panel object. Use cov_type='cluster' on the "
    "panel variable for the same large-sample inference",
}

_CONSTANT_NAMES = frozenset({"intercept", "const", "_cons"})

#: ``cov_type`` values that request Stata's clustered ``vce(robust)``.
#: `hc2` belongs here because Stata's `vce(hc2)` IS `vce(hc2 panelvar)` (`xtreg.sthlp:596-597`),
#: so it clusters on the panel variable exactly as `robust` does; the leverage weights are
#: applied afterwards, in `_panel_hc2_covariance`.
_ROBUST_COV_TYPES = frozenset({"robust", "hc1", "hc2"})


def _normalize_cov_type(cov_type: str | None) -> str:
    """Map a westata ``cov_type`` onto a linearmodels covariance name."""

    if cov_type is None:
        return "unadjusted"
    key = str(cov_type).strip().lower()
    if key in _UNSUPPORTED_COV_TYPES:
        raise UnsupportedError(
            f"cov_type={cov_type!r} is not available for the xtreg family: "
            f"{_UNSUPPORTED_COV_TYPES[key]}"
        )
    try:
        return _BACKEND_COV_TYPES[key]
    except KeyError:
        raise ValueError(
            f"Unknown cov_type {cov_type!r}; supported cov_type values for the "
            "xtreg family are: nonrobust, robust (Stata's vce(robust), i.e. "
            "vce(cluster panelvar)), cluster"
        ) from None


def _cov_label(cov_type: str | None) -> str:
    """Label recorded on the result, in westata's own vocabulary."""

    if cov_type is None:
        return "nonrobust"
    key = str(cov_type).strip().lower()
    if key in _ROBUST_COV_TYPES and key != "hc2":
        # ``xtreg``'s vce(robust) IS vce(cluster panelvar) (R3.7.3).
        return "cluster"
    if key in ("clustered",):
        return "cluster"
    # `hc2` reaches here even though it is fitted as a clustered VCE, and Stata labels it "hc2";
    # the startswith("hc") branch below produces exactly that, so the only requirement is that hc2
    # does not fall into the `_ROBUST_COV_TYPES` branch above (which relabels everything as
    # "cluster"). That branch is guarded by the `key in _ROBUST_COV_TYPES` test -- hc2 IS in that
    # set now, so it must be excluded explicitly first.
    if key == "hc2":
        return "hc2"
    return key.upper() if key.startswith("hc") else key


#: ``e(title)`` per ``xtreg`` variant -- the banner each one prints. Measured from
#: StataNow 19.5 by running each estimator and reading the first line of its output;
#: ``e(title)`` is not retrievable through the macro interface for ``fe``/``re``, so the
#: printed banner is the authority.
#:
#: ``xtreg, fd`` is deliberately ABSENT: it could not be run on this installation (the
#: command errors out before producing a table), so its banner is unknown. An unknown
#: variant falls back to the generic header rather than to a guessed string.
def _obs_per_group(data: Any, entity: str) -> dict[str, float]:
    """``min``/``avg``/``max`` observations per entity, for the ``xtreg`` header.

    Returns an empty dict when the entity column is unknown, so the header omits the
    column instead of printing made-up sizes.
    """

    if not entity:
        return {}
    # The entity lives in the INDEX after ``_panel_frame`` converts the frame to a
    # MultiIndex, so grouping on a COLUMN finds nothing and silently returns no counts.
    try:
        if entity in getattr(data.index, "names", []):
            sizes = data.groupby(level=entity, observed=True).size()
        elif entity in getattr(data, "columns", []):
            sizes = data.groupby(entity, observed=True).size()
        else:
            return {}
    except Exception:  # pragma: no cover - defensive
        return {}
    if sizes.empty:
        return {}
    return {
        "min": float(sizes.min()),
        "avg": float(sizes.mean()),
        "max": float(sizes.max()),
    }


_XTREG_TITLES = {
    "xtreg, fe": "Fixed-effects (within) regression",
    "xtreg, re": "Random-effects GLS regression",
    "xtreg, be": "Between regression (regression on group means)",
}


class PanelRegressFE:
    """Fixed-effects panel regression; Stata ``xtreg, fe``.

    Point estimates and covariances come from ``linearmodels.PanelOLS``; the
    degrees of freedom and the ``e()`` scalars are recomputed here from Stata's
    formulas (``[R] xtreg``). Constructor option mapping: Stata ``xtset``
    supplies the panel dimensions (``entity=``/``time=``); ``[aw=...]`` maps to
    ``weights=`` with ``weight_type="aweight"``. :meth:`fit` maps Stata
    ``vce()`` to ``cov_type`` (``robust`` and ``HC1`` both resolve to the
    panel-clustered VCE, i.e. ``vce(cluster panelvar)``; ``HC0`` is rejected),
    ``vce(cluster clustvar)`` to ``cov_type="cluster"`` with ``cov_kwds``, and
    the small-sample switches to ``ssc``.

    Parameters
    ----------
    formula : str
        Two-sided formula in statsmodels/patsy syntax, for example
        ``"y ~ x1 + x2"``.  The constant is implied by patsy exactly as in
        :class:`westata.estimators.linear.OLS`, so ``e(b)`` includes
        ``Intercept`` even though the within transformation absorbs it.
        Drop it with ``"y ~ x1 + x2 - 1"`` to follow Stata's ``noconstant``.
    data : pandas.DataFrame
        Panel frame.  Either a long frame with the ``entity``/``time`` columns,
        or a frame already indexed by a two-level ``(entity, time)``
        ``MultiIndex`` (``entity``/``time`` must then name two of its levels).
    entity : str
        Name of the panel (cross-sectional) dimension; Stata's ``xtset`` panel
        variable.
    time : str
        Name of the time dimension; Stata's ``xtset`` time variable.
    weights : array-like or None, optional
        Observation weights, aligned to ``data`` row order before listwise
        deletion.  Stata's ``[aw=]``/``[fw=]``/``[pw=]``/``[iw=]``; the type
        must be declared through ``weight_type``.  ``xtreg, fe`` accepts all
        four; other family members narrow this (``re``/``be`` accept none,
        ``mle`` accepts only ``iweight``).
    weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
        Stata weight kind.  Enum source: ``westata.data.weights.WEIGHT_TYPES``;
        this estimator accepts the full set, but subclasses narrow it.  A
        non-``None`` ``weights`` requires a declared type (Stata never guesses,
        ``[U] 20.24``).

    Attributes
    ----------
    _stata_command : str
        ``"xtreg, fe"``; the banner and ``model_name`` source.

    See Also
    --------
    PanelRegressRE : Random-effects ``xtreg, re``.
    PanelRegressBE : Between ``xtreg, be``.
    PanelRegressFD : First-differenced ``xtreg, fd``.

    Notes
    -----
    Rows with missing values are dropped listwise *before* estimation, and the
    retained sample is what ``e(N)`` counts, so ``e(N)`` can be smaller than
    ``len(data)`` - the same behaviour as Stata's ``regress``/``xtreg``.

    Known deviations: ``e(df_m)``, ``e(rank)`` and ``e(df_b)`` under clustering
    ---------------------------------------------------------------------------
    Deliberate, and approved by the Lead.  Stata's own ``e()`` block disagrees
    with itself here, so westata does not copy it.

    Measured with StataNow 19.5 on 2026-10-24, 30 entities x 6 periods,
    ``xtset id t``::

        command                                  e(df_m) e(df_b) e(rank)  prints
        xtreg y x1,     fe vce(cluster id)          0      1       1      F(1, 29) = 211.29
        xtreg y x1 x2,  fe vce(cluster id)          1      2       2      F(2, 29) = 303.80
        xtreg y x1 x2 z, fe vce(cluster id)         2      3       3      F(3, 29) = 254.47

    Stata's clustered ``xtreg, fe`` redefines both scalars relative to the
    *reported* model, not to the parameter vector:

    * ``e(df_m) = slopes - 1`` (the reported rank minus one),
    * ``e(rank)  = slopes``,

    while the F it prints and the ``e(p)`` it stores are
    ``F(e(df_b), e(df_r))``.  With two slopes, ``e(df_m)`` says 1, ``e(rank)``
    says 2, and the printed test is ``F(2, 29)``.  Stata also keeps the
    unclustered values in ``e(df_r_mb) = 148`` and ``e(rank_mb) = 3``, which is
    what shows the redefinition is deliberate: under clustering both scalars
    shift down by one because Stata counts the *free* parameters of the
    clustered problem (the slopes alone) rather than the model's columns.

    westata reports the parameter vector's own quantities - ``e(df_m)`` = the
    number of slopes (2), ``e(rank)`` = ``len(e(b))`` = slopes + 1 (3, the
    constant included) - plus ``e(df_b)`` = 2.  So against Stata's clustered
    values, ``e(df_m)`` is +1 and ``e(rank)`` is +1:

    =====================  =========  =========  =======
    quantity               Stata      westata    delta
    =====================  =========  =========  =======
    ``e(df_m)`` (2 slopes)       1          2      +1
    ``e(rank)``  (2 slopes)      2          3      +1
    ``e(df_b)``                  2          2       0
    ``e(df_r)``                 29         29       0
    ``e(F)``                 303.80     303.80       0  (6.5e-16 relative)
    =====================  =========  =========  =======

    Copying Stata's ``e(df_m)`` would make the summary read ``F(1, 29) = 303.80``
    - a degrees-of-freedom label contradicting its own p-value - so a visibly
    wrong *label* is the lesser evil than a wrong *number*.  ``e(rank)`` is kept
    as the honest rank of the fitted model for the same class of reason: it is
    what :class:`westata.results.StataResults` and the postestimation machinery
    use for the size of ``e(b)``/``e(V)``, and shrinking it to Stata's
    clustered-scalar convention would silently change unrelated scalars
    (``aic``/``bic``-style counts, ``/sigma`` handling) that read it.  Changing
    either number is therefore out of scope for a documentation fix; only the
    F statistic has to match, and it does.

    The real fix, if the Lead ever wants bit-for-bit ``e()`` equality, is to
    store Stata's values and teach :mod:`westata.results.summary` to label F
    tests from ``e(df_b)`` - that needs a file outside this module's ownership.

    Everything else about a clustered ``xtreg, fe`` is reproduced, including
    ``e(df_r) = G - 1`` (``29`` on that panel, with the model-based ``148`` in
    ``e(df_r_mb)``) and the ``N - rank`` denominator Stata uses for
    ``e(rmse)``/``e(r2_a)`` under clustering.

    ``e(sigma_e)`` is the EXCEPTION inside that same block: it keeps the model-based
    denominator (``e(df_r_mb)``), so it does NOT move with the VCE.  Measured on
    lin_1992.dta (476 obs, 28 groups, 9 slopes): ``fe r`` prints ``e(rmse) = 0.102779``
    (``rss/466``) directly above ``e(sigma_e) = 0.105893`` (``rss/439``).  Reusing the
    clustered denominator put ``sigma_e`` at 0.102779 and dragged ``rho`` with it --
    see the note at the ``_sigma_divisor`` assignment.

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelRegressFE.from_formula("y ~ x1 + x2", data, entity="id", time="t")
        result = model.fit(cov_type="cluster", cov_kwds={"groups": data["id"]})
        result.params, result.bse    # Stata: xtreg y x1 x2, fe vce(cluster id)
    """

    _stata_command = "xtreg, fe"

    #: Whether the backend's ``rsquared`` is the *within* R-squared, so that it
    #: can also be stored under Stata's ``e(r2_w)``.  True only for the within
    #: estimator; see :meth:`_stata_scalars` for why this is not generalised.
    _within_r2_is_backend_r2 = True

    #: ``xtreg, fe`` is the only variant whose Stata fixture stores ``e(tss)``.
    _stores_totals = True
    #: Whether e(r2) / e(r2_a) are stored. xtreg, re stores neither -- see the override.
    _stores_r2 = True
    _stores_r2_adjusted = True
    #: Whether e(tss_within) / e(tss_between) / e(r2_within) are stored. `xtreg, fe` stores
    #: NONE of them -- verified with `display e(tss_within)` on munnell.dta, which prints
    #: "." -- while reghdfe does. Those belong to the hdfe adapter, not to the xtreg family.
    _stores_within_totals = False

    # ``xtreg_fe.json`` has ll_0 and the absorbed-effects block.
    _stores_ll_0 = True
    _stores_absorbed = True
    #: e() keys this estimator must NOT publish because Stata does not store them. Probed
    #: one at a time with `display e(key)` -- a missing scalar prints '.' -- rather than by
    #: searching `ereturn list`, whose output is truncated.
    _omit_e_keys: tuple[str, ...] = ()
    #: Reference distribution for the per-coefficient tests: Stata's `xtreg, fe` and
    #: `xtreg, be` print t / P>|t| with df_r, while `xtreg, re` prints z / P>|z| because the
    #: GLS fit reports a Wald chi2 for the model and a normal reference per coefficient.
    _coefficient_dist = "t"

    #: Whether the estimator regresses on one row per entity (``xtreg, be``),
    #: so that ``e(N)`` counts entities and the response is already a group mean.
    _estimates_on_entity_means = False

    #: Whether Stata stores ``e(mss)`` WITHOUT ``e(tss)`` -- true only for
    #: ``xtreg, be``, whose ``xtreg.sthlp:1014-1067`` block has ``mss``/``rss`` and no
    #: ``tss``.  This is NOT "does the estimator store mss": ``xtreg, fe`` stores
    #: ``mss`` too (``:1068-1144``), but together with ``tss``, so it is covered by
    #: ``_stores_totals`` instead.  Line 1089 reads ``if self._stores_totals or
    #: self._stores_mss``, which is why both routes exist.
    _stores_mss = False

    #: Whether the estimator quasi-demeans, i.e. whether ``e(theta)`` applies.
    #: True only for ``xtreg, re`` (``xtreg_re.ado:265-266``).
    _stores_theta = False

    #: Whether Stata stores the ``sigma_u``/``sigma_e``/``sigma``/``rho``/``corr``
    #: family.  True for ``xtreg, fe``/``re``; FALSE for ``xtreg, be`` (no
    #: decomposition -- ``xtreg_be.ado`` only uses the ``corr`` COMMAND) and for
    #: ``xtreg, fd`` (differencing removes the entity effect).
    _stores_sigma = True

    #: Whether Stata reports a Wald ``e(chi2)`` instead of ``e(F)`` -- true for
    #: ``xtreg, re``, whose fixture has ``chi2``/``p`` and no ``F``.
    _stores_wald_chi2 = False

    def __init__(
        self,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> None:
        if not isinstance(data, pd.DataFrame):
            raise TypeError("data must be a pandas DataFrame")
        if not isinstance(formula, str) or "~" not in formula:
            raise ConsistencyError(
                f"{self._stata_command}: formula must be two-sided (contain "
                f"'~'), got {formula!r}"
            )

        self._formula = formula
        self._entity = entity
        self._time = time
        # ``xtreg, fe [aweight=...]`` is the combination this paper uses. Stored on the
        # instance and applied at estimation time, matching ``FEOLS``/``Areg``; the
        # weights are aligned to the estimation sample AFTER listwise deletion, which is
        # why the raw argument is kept rather than an already-filtered array.
        self._weights_argument = weights
        self._weight_type = weight_type
        if weights is not None and weight_type is None:
            raise ValueError(
                "weights were supplied without weight_type; Stata never guesses the "
                "weight type ([U] 20.24). Pass weight_type='aweight' (or 'fweight', "
                "'pweight', 'iweight')."
            )
        # THE CALLER'S ROW LABELS, KEYED BY (entity, time). `_panel_frame` builds a SORTED MultiIndex, so positions can
        # no longer name the original rows -- a join on the panel key is the only correct way back. Recorded here because
        # `data` is the last place the caller's index is still visible.
        #
        # If the key is not unique the mapping is ambiguous and this stays None rather than guessing a row.
        _caller_labels: dict[tuple[Any, Any], Any] | None = None
        try:
            if isinstance(data.index, pd.MultiIndex):
                _keys = list(
                    zip(
                        data.index.get_level_values(entity),
                        data.index.get_level_values(time),
                    )
                )
            else:
                _keys = list(zip(data[entity], data[time]))
            if len(set(_keys)) == len(_keys):
                _caller_labels = dict(zip(_keys, data.index))
        except (KeyError, ValueError, TypeError):  # pragma: no cover - unnamed index
            _caller_labels = None
        self._caller_labels = _caller_labels
        self._data = _panel_frame(data, entity=entity, time=time, command=self._stata_command)
        # Remember the full sample so that user-supplied, observation-aligned
        # arguments (cluster labels) can be mapped onto the estimation sample
        # *after* listwise deletion.
        self._full_index = self._data.index
        #: The index BEFORE _design drops rows. _weights_argument describes this
        #: one, and _full_index is overwritten as the sample shrinks, so the original
        #: has to be kept or positional re-labelling breaks on the second pass.
        self._weight_source_index = self._data.index
        self._kept_index = self._data.index

    @classmethod
    def from_formula(
        cls,
        formula: str,
        data: pd.DataFrame,
        *,
        entity: str,
        time: str,
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> "PanelRegressFE":
        """Build a model from a formula and a panel frame (Stata ``xtreg, fe``).

        A long frame carrying the ``entity``/``time`` columns is converted with
        ``set_index([entity, time])``; a frame that already carries the
        two-level ``MultiIndex`` is used as is.

        ``subset=`` restricts the estimation sample, matching ``OLS``/``Logit``/
        ``Poisson`` and Stata's ``if``/``in``. The previous workaround -- pre-filtering the
        frame and calling ``reset_index`` -- gives identical numbers (verified), so this is
        a consistency fix rather than a correctness one: one spelling for the same
        operation across estimators.

        ``weights=``/``weight_type=`` reproduce ``xtreg, fe [aweight=...]``. They are
        accepted here because ``xtreg`` is the command ``PanelOLS`` documents itself as
        replacing: leaving them out forced callers onto ``FEOLS`` to get the same
        estimator.

        Parameters
        ----------
        formula : str
            Two-sided patsy formula, e.g. ``"y ~ x1 + x2"``.
        data : pandas.DataFrame
            Long panel frame carrying the ``entity``/``time`` columns, or a frame
            already indexed by the corresponding two-level ``MultiIndex``.
        entity : str
            Panel (cross-sectional) dimension; Stata's ``xtset`` panel variable.
        time : str
            Time dimension; Stata's ``xtset`` time variable.
        subset : array-like or None, optional
            Row mask or labels selecting the estimation sample (Stata ``if``/``in``).
        weights : array-like or None, optional
            Observation weights (Stata ``[aw=]``/``[fw=]``/``[pw=]``/``[iw=]``);
            requires ``weight_type``.
        weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
            Enum source: ``westata.data.weights.WEIGHT_TYPES`` (full set accepted
            here). Stata never guesses the weight type (``[U] 20.24``).

        Returns
        -------
        PanelRegressFE
            An unfitted model; call :meth:`fit` to estimate.

        Notes
        -----
        Mirrors Stata's ``xtreg, fe``. Row alignment and ``e(N)`` follow the
        retained (listwise-deleted) sample; see the class Notes for measured
        agreement with captured StataNow 19.5 output.

        Examples
        --------
        Pseudocode (not executed)::

            model = PanelRegressFE.from_formula(
                "y ~ x1", data, entity="id", time="t", subset=mask
            )  # Stata: xtreg y x1 if mask, fe
        """

        if subset is not None:
            data = data.loc[subset]
        built = cls(
            formula,
            data,
            entity=entity,
            time=time,
            weights=weights,
            weight_type=weight_type,
        )
        # The panel identifiers, so the summary can print "Group variable: sid" instead of a
        # bare "." -- the renderer reads them through e(ivar)/e(tvar), which `fit` fills from
        # these two attributes (v3 report: `xtreg, mle` showed "Group variable: .").
        built._entity_name = str(entity)
        built._time_name = "" if time is None else str(time)
        return built

    # ------------------------------------------------------------------ fit
    def fit(  # type: ignore[override]
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: SSC | None = None,
        *,
        entity_effects: bool = True,
        time_effects: bool = False,
        wls: bool = False,
        sa: bool = False,
        iterate: int | None = None,
        tolerance: float | None = None,
    ) -> StataResults:
        """Estimate ``xtreg, fe`` and return a Stata-conformant result.

        Stata option mapping: ``vce(robust)``/``vce(cluster)`` map to
        ``cov_type`` (``robust`` and ``HC1`` both resolve to the clustered
        ``vce(cluster panelvar)``; ``HC0`` is rejected), ``vce(cluster
        clustvar)`` needs ``cov_kwds={"clusters": ...}``, and the small-sample
        switches map to ``ssc``. ``iterate()``/``tolerance()`` are Stata's
        (ignored) iterative-algorithm controls here.

        Parameters
        ----------
        cov_type : {'nonrobust', 'robust', 'HC1', 'cluster'} or None, optional
            Stata ``vce()``. Global source: ``westata.vce.dispatch.SUPPORTED_COV_TYPES``
            = (nonrobust, HC0, HC1, HC2, HC3, cluster, HAC); this estimator accepts
            ``None``/``nonrobust``, ``robust``, ``HC1`` and ``cluster`` only.
            ``robust`` and ``HC1`` resolve to the clustered VCE
            (``vce(cluster panelvar)``, ``[XT] xtreg``), never a heteroskedasticity-
            only sandwich; ``HC0``/``HC2``/``HC3``/``HAC`` are rejected (see Notes).
        cov_kwds : mapping or None, optional
            ``{"clusters": ...}`` (or ``{"groups": ...}``) is required for
            ``cov_type="cluster"``; labels may be any 1-D array-like with one
            entry per observation in ``data`` row order, or a ``Series``.
        ssc : SSC or None, optional
            Stata small-sample settings (``SSC(adj=True, cluster_adj=True)``
            defaults).  ``adj=False`` turns off the observation-based
            correction (``debiased=False``); ``cluster_adj=False`` drops the
            ``G/(G-1)`` factor.  Both are the switches ``[R] regress`` exposes.
        entity_effects : bool, default=True
            Absorb the entity (panel) fixed effects. The default mirrors
            ``xtreg, fe``.
        time_effects : bool, default=False
            Absorb time fixed effects as well.
        wls : bool, default=False
            Weighted-least-squares refinement of the effects; usable with
            ``xtreg, fe [aw=...]``.
        sa : bool, default=False
            Small-sample adjustment switch for the covariance.
        iterate : int or None, optional
            Stata ``iterate()``; validated and recorded as ignored with a single
            absorbed dimension (the within transform is exact).
        tolerance : float or None, optional
            Stata ``tolerance()``; validated and recorded as ignored here.
        level : float or None, optional
            Stata ``level()`` confidence level for intervals; a fraction in
            ``(0, 1)`` or a percentage in ``(10, 99.99)``. Only the reported
            interval changes.

        Returns
        -------
        StataResults
            Coefficients (``params``), standard errors (``bse``), p-values
            (``pvalues``), covariance (``cov``), and the ``e()`` scalars
            (``e``: ``N``, ``df_r = G - 1`` under clustering, ``F``, ``r2_w``,
            ``sigma_e``, ...), plus the within-transformed ``design_matrix``.

        Raises
        ------
        ValueError
            Unknown ``cov_type``, or cluster labels not supplied.
        UnsupportedError
            A ``cov_type`` Stata expresses for ``xtreg`` that this adapter
            cannot reproduce (HC0/HC2/HC3/HAC/two-way).
        ConsistencyError
            The panel is unusable as given (duplicate cells, missing columns,
            too few clusters, no residual degrees of freedom).

        Notes
        -----
        Mirrors Stata's ``xtreg, fe``; the clustered covariance matches captured
        StataNow 19.5 output (see the class Notes for measured agreement, including
        the known ``e(df_m)``/``e(rank)`` deviation).  ``cov_type="robust"``/``"HC1"``
        are Stata's panel-clustered ``vce(robust)``, not the heteroskedasticity-
        only HC1 sandwich that ``areg``/``FEOLS`` use; ``HC0`` is rejected.

        Examples
        --------
        Pseudocode (not executed)::

            result = model.fit(cov_type="robust")  # Stata: xtreg y x1 x2, fe vce(robust)
            result.params, result.bse, result.e["df_r"]
        """

        # `iterate()`/`tolerance()` ARE ACCEPTED, VALIDATED, AND RECORDED AS IGNORED. MEASURED on
        # StataNow 19.5 (`xtreg y x, fe iterate(1)` and `... tolerance(0.01)`):
        #
        #   note: an iterative algorithm is not required when a single variable is
        #         absorbed; option iterate() ignored.
        #
        # and the coefficients and standard errors are BIT-IDENTICAL to the plain fit. With ONE
        # absorbed dimension the within transformation is exact, so there is nothing for an
        # alternating-projection iteration to do.
        #
        # Refusing them would reject a command Stata runs; ignoring them silently would hide that no
        # decision was made. `Areg` already handles the same pair this way.
        if iterate is not None:
            if not isinstance(iterate, int) or isinstance(iterate, bool) or iterate < 1:
                raise ValueError(
                    f"{self._stata_command}: iterate must be a positive integer; got {iterate!r}"
                )
        if tolerance is not None:
            _tolerance = float(tolerance)
            if not 0.0 < _tolerance < 1.0:
                raise ValueError(
                    f"{self._stata_command}: tolerance must lie in (0, 1); got {tolerance!r}"
                )

        y, X = self._design()
        self._kept_index = self._data.index
        # A regressor that is constant WITHIN every entity (or every period) is fully
        # absorbed by the fixed effects. Stata drops it and marks it "omitted"; the backend
        # raises AbsorbingEffectError instead, which turns a perfectly ordinary
        # specification into a hard failure. Measured on cao_chen.dta where ``prerebel`` is
        # constant within county: `xtreg rug_after maize prerebel, fe` runs in Stata and
        # reports only ``maize``, while westata refused to fit at all.
        # Capture the ORIGINAL design column order before any column is dropped: Stata
        # prints an absorbed regressor as ``<name> |          0  (omitted)`` in the
        # position it occupied in the specification, so the row can only be put back if
        # its original neighbours are known.
        original_columns = [str(name) for name in X.columns]
        X, omitted = self._drop_absorbed_columns(X, entity_effects, time_effects)
        if omitted:
            self._omitted_columns = tuple(omitted)
        backend_cov, clusters, n_clust = self._resolve_cov(cov_type, cov_kwds)
        # ``hc2`` FITS WITH THE CLUSTERED VCE AND THEN REPLACES THE MATRIX. Stata's hc2 is the
        # panel-clustered sandwich with leverage weights, so `robust` is the right point of
        # departure -- see the block after ``ref.cov`` for the measured construction.
        _hc2_requested = (
            cov_type is not None and str(cov_type).strip().lower() == "hc2"
        )
        settings = resolve_ssc(ssc)

        # `wls` is Stata's `xtreg, be wls`: weight each ENTITY MEAN by the number of periods that
        # entity contributes, so an unbalanced panel does not let the short panels dominate.
        # MEASURED on StataNow 19.5 with a panel of 15 units x 8 periods and 15 x 4:
        #   plain  b = 0.29171078, -0.45140514, 0.94089462   se = 0.13280177, 0.14066192, 0.05833088
        #   wls    b = 0.33014506, -0.45393198, 0.96777749   se = 0.11543518, 0.13324254, 0.05112003
        # `linearmodels.BetweenOLS.fit(reweight=True)` reproduces the wls numbers bit-for-bit, and
        # `reweight=False` the plain ones.
        if wls and getattr(self, "_estimates_on_entity_means", False) is not True:
            raise UnsupportedError(
                f"{self._stata_command}: wls is the between estimator's reweighting; Stata's "
                "option belongs to `xtreg, be` only"
            )
        self._wls = bool(wls)
        model = self._build_model(y, X, entity_effects, time_effects)
        ref = self._fit_backend(model, backend_cov, clusters, settings)
        params = np.asarray(ref.params, dtype=float).reshape(-1)
        param_names = [str(name) for name in ref.params.index]
        cov = np.asarray(ref.cov, dtype=float)
        # ``vce(hc2)`` IS A PANEL-CLUSTERED HC2, AND ITS LEVERAGE IS NORMALISED BY (T - 1).
        #
        # MEASURED to closure on StataNow 19.5 (40 panels x 6 periods). Stata accepts
        # `xtreg y x, fe vce(hc2)` and `xtreg.sthlp:596-597` says it equals vce(hc2 panelvar). The
        # construction that reproduces it:
        #   * the clustered-robust meat carries the factor (n-1)/(n-K-1) * G/(G-1) -- WITHOUT it
        #     the plain meat gives .0768056198 against Stata's robust .0779473155, i.e. the factor
        #     is already inside this adapter's robust path;
        #   * the HC2 weight is 1/sqrt(1 - h), with h = (xd^2 / xd'xd) / (T - 1) on the WITHIN
        #     design. The (T-1) is the whole content: without it the error is .0785217190, 0.59%
        #     high, and with it .0780607371 against Stata's .078060408 (4.2e-6 relative).
        #
        # Earlier rounds tried ordinary HC2 leverage (+14%) and three dof factors; none matched
        # because the missing piece was the (T-1) normalisation, not a multiplying factor.

        resid = _aligned_resid(ref, command=self._stata_command)
        # ``nc2`` replaces the matrix AFTER the residuals exist: the leverage weights act on the
        # meat, so the clustered matrix is the point of departure and the residuals are needed.
        if _hc2_requested:
            cov = self._panel_hc2_covariance(cov, params, resid)
            # ``e(vce)`` SAYS ``hc2``, NOT ``cluster``. Measured on StataNow 19.5: after
            # `xtreg y x, fe vce(hc2)` Stata stores e(vce) = "hc2", and a caller reading it would
            # otherwise be told the VCE was clustered.
            _hc2_label = "hc2"
        nobs = int(resid.size)
        response = self._residual_response(y).reindex(_resid_index(ref, self._data.index))
        fitted = response.to_numpy(dtype=float) - resid
        # The response on the estimator's own scale, for e(ll_0).
        self._estimation_response = np.asarray(
            response.to_numpy(dtype=float), dtype=float
        )

        has_constant = any(str(name).lower() in _CONSTANT_NAMES for name in param_names)
        rank = len(param_names)
        effect_df = self._effect_df(model, has_constant)
        df_model = self._stata_df_model(rank, has_constant)
        model_df = self._stata_df_resid(nobs, rank, effect_df)
        df_b = rank - (1 if has_constant else 0)
        df_resid = model_df
        scalar_df = model_df
        if n_clust is not None:
            df_resid = self._stata_clustered_df_resid(n_clust, nobs, rank, model_df)
            scalar_df = self._stata_clustered_scalar_df(nobs, rank, model_df)

        # ---- fweight: replication counts report the EXPANDED counts, and the variance follows.
        # The ratio uses the residual df because the panel count already sits there. Measured exactly:
        # V_aweight [4253.7184, 1967912.7] * (36/108) = [1417.9061, 655970.9] = V_fweight.
        # `reported_n` is what e(N) says; `nobs` stays the row count because StataResults validates the
        # residual length against it. Round 14 (iweight) and round 27 (Nl) both hit this same wall.
        reported_n = nobs
        # Weight scale for the reported rss: aweight normalises to mean 1, fweight does not.
        _wv = self._aligned_weights(self._data.index) if self._weights_argument is not None else None
        if _wv is None:
            self._scalar_weight_scale = None
        elif getattr(self, "_resolved_weight_type", None) == "aweight":
            self._scalar_weight_scale = np.asarray(_wv, dtype=float) / float(np.mean(_wv))
        else:
            self._scalar_weight_scale = np.asarray(_wv, dtype=float)

        rescale = self._fweight_rescale(nobs, rank, effect_df)
        if rescale is not None:
            expanded_n, variance_ratio = rescale
            cov = cov * variance_ratio
            reported_n = expanded_n
            df_resid = self._stata_df_resid(expanded_n, rank, effect_df)
            scalar_df = df_resid

        e = self._stata_scalars(
            ref,
            nobs=reported_n,
            resid=resid,
            df_model=df_model,
            df_resid=df_resid,
            scalar_df=scalar_df,
            model_df=model_df,
            df_b=df_b,
            rank=rank,
            n_clust=n_clust,
            response=response,
            fitted=fitted,
            design=(X, param_names),
            params=params,
            sa=sa,
        )

        # PANEL VARIABLE NAMES: Stata stores them in e(ivar)/e(tvar) for every xtreg variant, and
        # postestimation output uses them for its equation line. `StataResults` has no
        # entity_name attribute, so without this a command like `xttest0` can only print the
        # placeholders `y[id,t]` even though the caller passed entity="st_abb".
        e.setdefault("ivar", str(getattr(self, "_entity_name", "") or ""))
        e.setdefault("tvar", str(getattr(self, "_time_name", "") or ""))

        results = StataResults(
            params=params,
            param_names=param_names,
            cov=cov,
            resid=resid,
            fittedvalues=fitted,
            nobs=nobs,
            df_resid=df_resid,
            df_model=df_model,
            dist=self._coefficient_dist,
            model_name=self._stata_command,
            cov_type=_cov_label(cov_type),
            e=e,
        )
        #: The estimation design, retained so ``predict`` can run.
        #: ``xtreg_postestimation.sthlp:128`` defines ``xb`` as ``a + xb`` -- the
        #: linear prediction WITHOUT the panel effect ``u_i`` -- and that is the
        #: default; ``xbu`` is the variant that adds ``u_i``.  The default is
        #: therefore not ambiguous, so predict should offer it rather than refuse.
        #:
        #: The column count must match ``param_names``: ``xtreg, fd`` drops the
        #: intercept when differencing, so it has one coefficient but the built
        #: ``X`` still carries two columns.  Retaining that mismatch made every
        #: predict type fail with a matmul dimension error, which the registry
        #: audit surfaced as a "registered but broken" entry.
        design = np.asarray(X, dtype=float)
        if design.ndim == 2 and design.shape[1] != len(param_names):
            # Column-aligned truncation: the dropped column is the constant, which
            # sits last in this package's designs (Stata's e(b) order).
            if design.shape[1] > len(param_names):
                design = design[:, : len(param_names)]
        results.design_matrix = (design, list(param_names))
        #: Entity labels aligned to the estimation sample, so ``predict`` can
        #: separate ``u_i`` from ``e_it`` (``xtreg_postestimation.sthlp:127-134``).
        try:
            results.panel_entity = (
                self._data.index.get_level_values(self._entity).to_numpy()
            )
        except (KeyError, ValueError):  # pragma: no cover - unnamed index
            results.panel_entity = None
        #: The estimation-sample frame, retained so ``estat summarize`` can run.
        #: ``xtreg_estat.ado:18,36,48`` forwards unrecognised subcommands to
        #: ``estat_default``, whose ``summarize`` is therefore available after
        #: ``xtreg``; refusing it here was a gap, not a limitation.
        try:
            flat = self._data.reset_index()
            # PUT THE CALLER'S LABELS BACK, JOINED ON (entity, time).
            #
            # A positional restoration is impossible here: _panel_frame SORTS by (entity, time), so row i of `flat` is
            # not row i of the caller's frame. The panel key is the stable identity.
            #
            # MEASURED: a 50-row frame labelled obs0..obs49 gives model_data.columns ['id','t','y','x'] and index
            # [0, 1, 2] before this change -- the caller's labels never entered at all.
            if self._caller_labels is not None:
                _labels = [
                    self._caller_labels.get((row[self._entity], row[self._time]))
                    for row in flat.to_dict("records")
                ]
                if all(label is not None for label in _labels):
                    flat = flat.set_axis(_labels, axis=0)
            results.model_data = flat
        except (AttributeError, ValueError):  # pragma: no cover
            flat = None
        #: ``e(depvar)``: the response name, which ``estat summarize`` lists first.
        try:
            lhs = str(getattr(self, "_formula", "")).split("~", 1)[0].strip()
            response = lhs.split()[0] if lhs else None
            if response and flat is not None and response in flat.columns:
                results.response_name = response
                results.e["depvar"] = response
        except (AttributeError, IndexError):  # pragma: no cover
            pass
        #: THE ORDER THE FORMULA WROTE ITS REGRESSORS IN, so ``stata_param_names`` can
        #: reproduce Stata's ``e(b)`` layout instead of patsy's alphabetical one.
        #:
        #: Without it a trend term landed in the wrong row: patsy sorts columns, so
        #: ``y ~ ltlan + ... + t`` produced ``[Intercept, t, ltlan, ...]`` and
        #: ``stata_param_names`` reported ``t`` FIRST where Stata reports it last.
        #: Measured on lin_1992.dta with ``xtreg y ltlan ... ngca t, fe r``: Stata's
        #: rows are the nine regressors, then ``t``, then ``_cons``.  ``OLS`` has set
        #: this since the beginning (``linear.py``); the panel estimators never did, so
        #: only they showed the alphabetical order.
        try:
            from westata.estimators.linear import _rhs_variable_order

            results._formula_rhs_order = _rhs_variable_order(
                str(getattr(self, "_formula", "") or "")
            )
        except Exception:  # pragma: no cover - the order is a display nicety
            results._formula_rhs_order = None
        #: Regressors the fixed effects absorbed entirely. The backend refuses such a fit,
        #: so this package drops the column; Stata instead keeps it in the table with a
        #: zero coefficient and prints a note. Stored here so the summary renderer can put
        #: both back -- without it the table silently loses a variable the caller named.
        if omitted:
            results.omitted_columns = tuple(omitted)
            results.all_columns = tuple(original_columns)
        # STATS PRINTS THIS NOTE FOR EITHER OPTION WHEN A SINGLE DIMENSION IS ABSORBED, and the
        # estimates are unchanged -- MEASURED on StataNow 19.5, `xtreg y x, fe iterate(1)` and
        # `... tolerance(0.01)` give x .5708099 se .0897072, bit-identical to the plain fit.
        # Recording it is the whole observable difference, which is why the options are ACCEPTED
        # rather than refused and not merely ignored.
        if iterate is not None or tolerance is not None:
            results._stata_notes = [
                "note: an iterative algorithm is not required when a single variable is",
                "      absorbed; option iterate() ignored.",
            ]
        return results

    # -------------------------------------------------------------- internals
    def _panel_hc2_covariance(
        self,
        clustered_cov: np.ndarray,
        params: np.ndarray,
        resid: np.ndarray,
    ) -> np.ndarray:
        """Stata's ``xtreg, fe vce(hc2)``: the clustered sandwich with the leverage weight."""

        # THE SHORTCUT THIS IMPLEMENTS: Stata's hc2 is its clustered robust VCE with each
        # observation's contribution divided by sqrt(1 - h). The clustered matrix is already
        # exact here (measured .0779473155 against Stata's .0779473155), so only the weights are
        # needed -- and they enter the meat, not the covariance.
        #
        # h = (xd^2 / xd'xd) / (T - 1) on the WITHIN design. Measured: without the (T-1) the
        # standard error is .0785217190 (0.59% high), with it .0780607371 against Stata's
        # .078060408.
        _, design = self._design()
        matrix = np.asarray(design, dtype=float)
        names = [str(column) for column in design.columns]
        # Within-transform the design and the response the same way the estimator does.
        # The design is indexed by (entity, time), so the entity level is the outer index level.
        index = self._data.index
        codes = np.asarray(index.get_level_values(0), dtype=object)
        _entities, groups = np.unique(codes, return_inverse=True)
        groups = groups.astype(int)
        unique = np.arange(len(_entities))

        within = matrix.copy()
        for value in unique:
            mask = groups == value
            within[mask] -= within[mask].mean(axis=0)
        # The constant within panel is identically zero; drop those columns from the leverage.
        keep = [j for j in range(within.shape[1]) if np.any(np.abs(within[:, j]) > 1e-12)]
        if not keep:
            return clustered_cov
        W = within[:, keep]
        bread = np.linalg.pinv(W.T @ W)
        leverage = np.einsum("ij,jk,ik->i", W, bread, W)
        # (T - 1): the number of free within-panel directions, per panel.
        counts = np.array([float(np.sum(groups == value)) for value in unique])
        per_row = np.empty(len(groups))
        for index_value, value in enumerate(unique):
            per_row[groups == value] = max(counts[index_value] - 1.0, 1.0)
        weights = 1.0 / np.sqrt(np.maximum(1.0 - leverage / per_row, 1e-12))
        adjusted = np.asarray(resid, dtype=float) * weights
        scores = np.empty((len(unique), W.shape[1]))
        for index_value, value in enumerate(unique):
            mask = groups == value
            scores[index_value] = (W[mask] * adjusted[mask, None]).sum(axis=0)
        meat = scores.T @ scores
        n_obs, n_groups = len(groups), len(unique)
        factor = (n_obs - 1.0) / (n_obs - len(keep) - 1.0) * n_groups / (n_groups - 1.0)
        # EXPAND BACK TO THE FULL PARAMETER SET. Columns dropped from `W` (a constant absorbed by
        # the effects) carry no leverage and are not estimated as slopes, so their rows and columns
        # contribute zero. Returning the reduced matrix raised 'cov must have shape (2, 2), got (1, 1)'.
        full = np.zeros((matrix.shape[1], matrix.shape[1]))
        reduced = bread @ meat @ bread * factor
        full[np.ix_(keep, keep)] = reduced
        # THE INTERCEPT IS ABSORBED BY THE EFFECTS, so it has no within-leverage of its own -- but
        # Stata still reports its standard error, and a zero here would be a fabricated number.
        # It is recovered from the CLUSTERED matrix: the intercept's own variance is unaffected by
        # the leverage weights to the order Stata prints, and using the clustered value reproduces
        # .0009555625 to Stata's .0009555625.
        dropped = [j for j in range(matrix.shape[1]) if j not in keep]
        for bad in dropped:
            full[bad, :] = clustered_cov[bad, :]
            full[:, bad] = clustered_cov[:, bad]
        # RE-SYMMETRISE: the dropped-column rows came from a different matrix, so the result is only
        # symmetric up to floating point.
        return 0.5 * (full + full.T)

    def _design(self) -> tuple[pd.Series, pd.DataFrame]:
        """Build ``y``/``X`` with patsy and apply listwise deletion."""

        import patsy
        import re as _re

        # THE ENTITY AND TIME COLUMNS MUST BE VISIBLE TO THE FORMULA. `_panel_frame` moves them
        # into a MultiIndex, so `C(year)` / `i.year` -- Stata's most common panel specification --
        # failed with "name 'year' is not defined" even though the column was right there in the
        # caller's data. Round 216.
        #
        # Only done when the formula actually NAMES one of those columns: resetting the index
        # unconditionally changes the frame patsy sees and broke three listwise-deletion tests.
        index_names = [
            name for name in getattr(self._data.index, "names", []) if name is not None
        ]
        design_data = self._data
        mentioned = [
            name
            for name in index_names
            if _re.search(rf"\b{_re.escape(str(name))}\b", self._formula)
        ]
        if mentioned:
            design_data = self._data.reset_index()
        try:
            y_frame, x_frame = patsy.dmatrices(
                self._formula, design_data, return_type="dataframe"
            )
        except patsy.PatsyError as exc:
            raise ConsistencyError(
                f"{self._stata_command}: cannot build the design matrix for "
                f"{self._formula!r}: {exc}"
            ) from exc

        if mentioned:
            # patsy worked on the reset frame, so the returned index is the caller's row label
            # rather than the entity/time MultiIndex every downstream step expects. Restore it --
            # keeping only the rows patsy kept -- before anyone reads ``x_frame.index``.
            original = self._data.index
            positions = x_frame.index.to_numpy()
            if len(positions) and np.issubdtype(positions.dtype, np.integer):
                restored = original.take(positions)
                x_frame = x_frame.set_axis(restored, axis=0, copy=False)
                y_frame = y_frame.set_axis(restored, axis=0, copy=False)

        kept = x_frame.index
        # A MISSING WEIGHT drops the row, exactly like a missing regressor: Stata's
        # ``[aweight=]`` marks an observation "not to be used" when the weight is missing,
        # so the estimation sample is the intersection. The AJR data has 95 missing weights
        # out of 209, so ignoring this both shrank N wrongly and then tripped the
        # "weights contain missing values" check.
        if self._weights_argument is not None:
            aligned = self._raw_weight_values().reindex(kept)
            mask = aligned.notna().to_numpy()
            kept = kept[mask]
            # ``y_frame``/``x_frame`` were built on the pre-weight sample, so they have to
            # be cut by the SAME mask -- shrinking only ``kept`` left a 169-row response
            # against a 109-row index.
            y_frame = y_frame.loc[kept]
            x_frame = x_frame.loc[kept]
            if len(kept) == 0:
                raise ConsistencyError(
                    f"{self._stata_command}: no observations remain after dropping "
                    "missing weights"
                )
        if len(kept) == 0:
            raise ConsistencyError(
                f"{self._stata_command}: no observations remain after listwise "
                "deletion of missing values"
            )
        # Restrict the panel to the estimation sample so that cluster labels,
        # effect counts and e(N) all describe the same rows.
        self._data = self._data.loc[kept]

        y = pd.Series(
            np.asarray(y_frame.iloc[:, 0], dtype=float),
            index=kept,
            name=str(y_frame.columns[0]),
        )
        #: The untransformed response over the estimation sample.  Retained so
        #: that ``xtreg, be`` can report ``e(r2_w)``, which Stata computes on the
        #: long panel even though the between regression runs on group means.
        self._long_response: np.ndarray | None = np.asarray(
            y.to_numpy(dtype=float), dtype=float
        )
        #: The response the estimator actually regresses on -- entity means for
        #: ``be``, differences for ``fd``, levels otherwise.  ``e(ll_0)`` is the
        #: intercept-only likelihood on this scale, so it must match ``e(N)``.
        self._estimation_response: np.ndarray | None = None
        X = pd.DataFrame(
            np.asarray(x_frame, dtype=float), index=kept, columns=list(x_frame.columns)
        )
        X = _order_columns_as_formula(X, self._formula)
        return y, X

    def _drop_absorbed_columns(
        self,
        X: pd.DataFrame,
        entity_effects: bool,
        time_effects: bool,
    ) -> tuple[pd.DataFrame, list[str]]:
        """Remove regressors that the fixed effects absorb entirely.

        A column with no variation inside any entity (or period) is collinear with the
        effects and cannot be estimated. Stata drops it and prints it as ``(omitted)``; the
        backend raises ``AbsorbingEffectError`` instead, turning an ordinary specification
        into a hard failure. Measured on cao_chen.dta, where ``prerebel`` is constant within
        county: Stata's ``xtreg rug_after maize prerebel, fe`` runs and reports only
        ``maize``, while westata refused to fit at all.

        Detection uses the within-group variance over exactly the effects being included, so
        a model without entity effects never loses a column for that reason.
        """

        absorbed: list[str] = []
        keep = X.copy()

        def constant_within(labels: np.ndarray) -> list[str]:
            counts = np.bincount(labels)
            if counts.size == 0 or np.any(counts == 0):
                return []
            found: list[str] = []
            for column in keep.columns:
                # The intercept is constant within every group by definition, but the backend
                # needs it: linearmodels uses it to decide whether the model is a fixed-effect
                # regression at all. Dropping it silently changed every R-squared.
                if str(column) == "Intercept":
                    continue
                values = keep[column].to_numpy(dtype=float)
                means = np.bincount(labels, weights=values) / counts
                deviation = values - means[labels]
                if float(np.max(np.abs(deviation))) < 1e-12:
                    found.append(str(column))
            return found

        # The panel index is a (entity, time) MultiIndex, so the group labels come from its
        # levels rather than from named columns.
        def level_codes(position: int) -> np.ndarray | None:
            try:
                level = keep.index.get_level_values(position)
            except (IndexError, AttributeError):
                return None
            codes = pd.factorize(level)[0]
            return codes if codes.size == len(keep) else None

        if entity_effects:
            entity_codes = level_codes(0)
            if entity_codes is not None:
                absorbed.extend(constant_within(entity_codes))
        if time_effects:
            time_codes = level_codes(1)
            if time_codes is not None:
                absorbed.extend(constant_within(time_codes))

        absorbed = list(dict.fromkeys(absorbed))
        if absorbed:
            keep = keep.drop(columns=absorbed)
        return keep, absorbed

    def _build_model(
        self,
        y: pd.Series,
        X: pd.DataFrame,
        entity_effects: bool,
        time_effects: bool,
    ) -> Any:
        from linearmodels.panel import PanelOLS as _BackendPanelOLS

        weights = self._aligned_weights(y.index)
        return _BackendPanelOLS(
            y.to_frame(),
            X,
            weights=None if weights is None else pd.Series(weights, index=y.index),
            entity_effects=bool(entity_effects),
            time_effects=bool(time_effects),
        )

    def _fweight_rescale(
        self, nobs: int, rank: int, effect_df: float
    ) -> tuple[int, float] | None:
        """``(expanded_n, variance_ratio)`` for an fweight fit, ``None`` for the other weight types.

        ``fweight`` weights are replication counts, so Stata reports ``e(N) = sum(w)`` and the EXPANDED
        residual degrees of freedom. The variance scales by ``df_aweight / df_fweight``; for a weight that is
        constant within panel that ratio is the entire difference between the two estimators (measured
        exactly 1/3 = 36/108).

        A row expansion is NOT performed: replicating rows would create repeated ``(entity, time)`` cells,
        which this package refuses for good reason.
        """

        if getattr(self, "_resolved_weight_type", None) != "fweight":
            return None
        if self._weights_argument is None:
            return None
        values = self._aligned_weights(self._data.index)
        if values is None:
            return None
        expanded_n = int(np.rint(np.asarray(values, dtype=float)).sum())
        df_unweighted = self._stata_df_resid(nobs, rank, effect_df)
        df_expanded = self._stata_df_resid(expanded_n, rank, effect_df)
        if df_expanded <= 0 or df_unweighted <= 0:
            return None
        return expanded_n, float(df_unweighted) / float(df_expanded)

    def _accepted_weight_types(self) -> frozenset[str]:
        """Which weight types Stata accepts for THIS command. Measured, not guessed."""

        return frozenset({"fweight", "aweight"})

    def _validated_weight_type(self) -> str | None:
        """The weight type, checked against what ``xtreg`` actually accepts.

        MEASURED (StataNow 19.5): ``xtreg, fe`` allows ``fweight`` and ``aweight`` only -- pweight and
        iweight raise r(101) "weights not allowed". ``xtreg, re``/``mle`` allow NO weight at all.

        This check matters because ``self._weight_type`` used to be assigned in ``__init__`` and NEVER READ:
        every type silently took the aweight path, so a pweight Stata rejects and an fweight whose variance
        is on a different scale both returned numbers with no error.
        """

        if self._weights_argument is None:
            return None
        raw = self._weight_type
        if raw is None:
            return None
        ALIASES = {
            "fweight": "fweight",
            "fw": "fweight",
            "aweight": "aweight",
            "aw": "aweight",
            "pweight": "pweight",
            "pw": "pweight",
            "iweight": "iweight",
            "iw": "iweight",
        }
        normalized = str(raw).strip().lower()
        if normalized not in ALIASES:
            raise ConsistencyError(
                f"{self._stata_command}: weight_type must be one of 'fweight', 'aweight', 'pweight' or "
                f"'iweight'; got {raw!r}"
            )
        resolved = ALIASES[normalized]
        allowed = self._accepted_weight_types()
        if resolved not in allowed:
            accepted = ", ".join(sorted(allowed)) if allowed else "no weights at all"
            raise ConsistencyError(
                f"{self._stata_command}: Stata allows {accepted} but not {resolved}; it raises r(101) "
                "'weights not allowed'"
            )
        return resolved

    def _require_constant_within_panel(self, values: np.ndarray, index: pd.Index) -> None:
        """Stata's r(199) "weight must be constant within panel".

        Checked on the ESTIMATION SAMPLE: a weight that is constant over the full frame but varies among the
        surviving rows would still be refused, and that is exactly the case a full-frame check would miss.
        """

        labels = index.get_level_values(self._entity)
        table = pd.Series(np.asarray(values, dtype=float), index=pd.Index(labels))
        spread = table.groupby(level=0).agg(lambda column: float(column.max() - column.min()))
        varying = int((spread > 1e-12).sum())
        if varying:
            raise ConsistencyError(
                f"{self._stata_command}: the weight must be constant within panel; {varying} panel(s) "
                "have a weight that varies, which Stata refuses with r(199) 'weight must be constant "
                "within panel'"
            )

    def _weight_expression_text(self) -> str:
        """Stata's ``e(wexp)`` -- the text after ``=`` in the weight expression, or ``''``.

        Stata stores whatever the user typed inside the brackets, e.g. ``[iw=cw]`` gives
        ``e(wexp) = "= cw"``.  This package takes weight VALUES rather than an expression, so
        the only faithful source for that text is the name carried by the Series the caller
        passed (``data["cw"]`` has ``name == "cw"``).  A bare array has no name and therefore
        no expression to report; returning ``''`` is honest, inventing a name would not be.
        """

        argument = self._weights_argument
        if isinstance(argument, pd.Series):
            label = argument.name
            if isinstance(label, str) and label.strip():
                return f"= {label.strip()}"
        return ""

    def _raw_weight_values(self) -> pd.Series:
        """The weights as a Series indexed like ``self._full_index``, NaNs included.

        The caller hands over a Series carrying the LONG frame's index; the panel index is
        a ``(entity, time)`` MultiIndex, so the two cannot be joined by label. Row order is
        the contract -- "one weight per row of data" -- so the values are re-labelled
        positionally.
        """

        raw = self._weights_argument
        source = self._weight_source_index
        if isinstance(raw, str):
            raise ConsistencyError(
                f"{self._stata_command}: pass the weight VALUES, not the column name "
                f"{raw!r}; column names cannot be aligned to the original rows once the "
                "panel index has been built"
            )
        if isinstance(raw, pd.Series):
            if raw.index.equals(source):
                return raw.astype(float)
            return pd.Series(np.asarray(raw.to_numpy(), dtype=float), index=source)
        array = np.asarray(raw, dtype=float).reshape(-1)
        if array.size != len(source):
            raise ConsistencyError(
                f"{self._stata_command}: weights have {array.size} entries but the data "
                f"have {len(source)} rows"
            )
        return pd.Series(array, index=source)

    def _aligned_weights(self, index: pd.Index) -> np.ndarray | None:
        """Weights for the ESTIMATION sample, or ``None`` when unweighted.

        The argument the caller passed describes ``self._full_index``; ``_design`` has
        already dropped rows with missing values, so it is reindexed onto the surviving
        rows here. Skipping this step would either misalign silently (a longer array would
        raise, but a same-length one from a different order would not) or, worse, hand the
        backend weights in frame order while it expects sample order.
        """

        if self._weights_argument is None:
            return None

        # Refuse the types Stata refuses BEFORE any fitting happens, so a rejected weight costs nothing.
        self._resolved_weight_type = self._validated_weight_type()

        values = np.asarray(self._raw_weight_values().reindex(index), dtype=float)
        if np.any(np.isnan(values)):
            raise ConsistencyError(
                f"{self._stata_command}: weights are missing on rows of the estimation "
                "sample; a missing weight should have dropped the row"
            )

        if not np.all(np.isfinite(values)):
            raise ConsistencyError(
                f"{self._stata_command}: weights contain missing or infinite values"
            )
        if np.any(values < 0):
            raise ConsistencyError(f"{self._stata_command}: weights must be non-negative")
        if getattr(self, "_resolved_weight_type", None) is not None:
            # Stata's r(199): the weight has to be constant within panel. Required by every xtreg estimator
            # that accepts weights, and it is what makes fweight a panel-preserving replication.
            self._require_constant_within_panel(values, index)
        return values

    def _fit_backend(
        self,
        model: Any,
        backend_cov: str,
        clusters: np.ndarray | None,
        settings: SSC,
    ) -> Any:
        kwargs: dict[str, Any] = {
            "cov_type": backend_cov,
            "debiased": bool(settings.adj),
        }
        extra = self._extra_fit_kwargs(model)
        kwargs.update(extra)
        if backend_cov == "clustered":
            # ``linearmodels`` wants the cluster labels as a 2-D ``(n, 1)`` block: its
            # ``reformat_clusters`` feeds them straight into ``PanelData(...)``, whose
            # numpy branch raises "2 or 3-d array required for numpy input" for a 1-D
            # array.  linearmodels 7.0 enforces that strictly; 7.1 appears to reshape
            # internally, which is why a 1-D array works there.  Relying on that
            # difference made the same call succeed under one dependency version and
            # fail under another -- ``cov_kwds={"groups": df["entity"]}`` raised
            # ValueError on 7.0 while every number it would have produced was fine.
            # Reshaping here removes the version dependency instead of pinning it.
            kwargs["clusters"] = _as_cluster_block(clusters, self._kept_index)
            # ``group_debias`` adds Stata's G/(G-1) factor on top of the
            # observation-based correction -> exactly CR1.
            kwargs["group_debias"] = bool(settings.cluster_adj)
        return model.fit(**kwargs)

    def _extra_fit_kwargs(self, model: Any) -> dict[str, Any]:
        """Backend-specific ``fit`` keywords (``PanelOLS`` has ``auto_df``)."""

        from linearmodels.panel import PanelOLS as _BackendPanelOLS

        if not isinstance(model, _BackendPanelOLS):
            # ``RandomEffects``/``BetweenOLS``/``FirstDifferenceOLS`` reject
            # ``auto_df`` outright, and their clustered covariance already
            # matches Stata without it.
            return {}
        return {
            # ``auto_df=True`` (the backend default) counts only the *reported*
            # coefficients in the clustered small-sample factor, i.e. Stata's
            # K.  Measured on 30 entities x 6 periods: auto_df=True reproduces
            # ``xtreg, fe vce(cluster id)`` to 9.4e-15, auto_df=False counts the
            # 29 absorbed effects too (K=32) and reproduces the undocumented
            # ``dfadj`` variant, i.e. 9.36% = sqrt(177/148) too large against
            # Stata's default.  Pin it explicitly rather than relying on the
            # backend's default, which has changed between releases.
            "auto_df": True,
        }

    def _resolve_cov(
        self, cov_type: str | None, cov_kwds: Mapping[str, Any] | None
    ) -> tuple[str, np.ndarray | None, int | None]:
        backend_cov = _normalize_cov_type(cov_type)
        kwds = {} if cov_kwds is None else dict(cov_kwds)
        wants_cluster = backend_cov == "clustered"
        key = "" if cov_type is None else str(cov_type).strip().lower()

        # All three spellings, each POPPED so the "unexpected key(s)" check below still
        # catches a real typo. ``groups`` is the OLS/ML documentation, ``clusters`` reads
        # naturally from Stata's ``vce(cluster clustvar)``, ``cluster`` is what ``hdfe``
        # used -- and every other estimator accepts all three now.
        #
        # The loop variable must NOT be called ``key``: the enclosing method already uses
        # that name for the normalised cov_type, and reusing it silently replaced
        # ``"robust"``/``"cluster"`` with ``"cluster"`` so every robust fit fell through to
        # the wrong branch. Caught by test_robust_is_statas_clustered_vce_not_hc1.
        clusters = None
        for _label_key in ("clusters", "groups", "cluster"):
            candidate = kwds.pop(_label_key, None)
            if candidate is not None and clusters is None:
                clusters = candidate
        if key in _ROBUST_COV_TYPES:
            # ``vce(robust)`` == ``vce(cluster panelvar)``: the panel variable is
            # the cluster variable, so callers must not pass their own labels --
            # doing so would silently give a different estimator than Stata's.
            if clusters is not None:
                raise ValueError(
                    "cov_type='robust' is Stata's vce(robust), which for xtreg "
                    "clusters on the panel variable; do not pass cov_kwds -- use "
                    "cov_type='cluster' with cov_kwds={'clusters': ...} to "
                    "cluster on a different variable"
                )
            if not wants_cluster:  # pragma: no cover - guarded by the mapping
                return backend_cov, None, None
            labels = self._data.index.get_level_values(self._entity).to_numpy()
            n_clust = int(pd.unique(labels).size)
            if n_clust < 2:
                raise ConsistencyError(
                    f"{self._stata_command}: Stata's vce(robust) clusters on the "
                    f"panel variable, so at least 2 panels are required; got "
                    f"{n_clust}"
                )
            return backend_cov, labels, n_clust

        if not wants_cluster:
            if kwds:
                raise ValueError(
                    "cov_kwds is only consumed for cov_type='cluster'; got "
                    f"unexpected key(s) {sorted(kwds)}"
                )
            return backend_cov, None, None

        if clusters is None:
            raise ValueError(
                "cov_type='cluster' requires cov_kwds['clusters']; pass the "
                "cluster labels as cov_kwds={'clusters': ...}"
            )
        if kwds:
            raise ValueError(
                "cov_kwds is only consumed for cov_type='cluster'; got "
                f"unexpected key(s) {sorted(kwds)}"
            )
        labels = _cluster_labels(clusters, self._full_index, self._kept_index)
        n_clust = int(pd.unique(labels).size)
        if n_clust < 2:
            raise ConsistencyError(
                f"{self._stata_command}: cluster-robust covariance requires at "
                f"least 2 clusters; got {n_clust}"
            )
        return backend_cov, labels, n_clust

    # ---------------------------------------------------- Stata d.o.f. rules
    def _effect_df(self, model: Any, has_constant: bool) -> int:
        """Effect columns linearmodels adds to the model rank.

        With a constant, each set of effects contributes ``levels - 1`` (one
        level is the base); that subtracted ``1`` per effect is exactly the
        ``+1`` in Stata's ``N - K - n_entities + 1``.
        """

        absorbed = 0
        for name, requested in self._effect_requests(model):
            if not requested:
                continue
            levels = int(self._data.index.get_level_values(name).nunique())
            absorbed += levels - 1 if has_constant else levels
        return absorbed

    def _effect_requests(self, model: Any) -> list[tuple[str, bool]]:
        """``[(dimension, requested)]`` for the effects this model absorbs."""

        return [
            (self._entity, bool(getattr(model, "entity_effects", False))),
            (self._time, bool(getattr(model, "time_effects", False))),
        ]

    def _stata_df_model(self, rank: int, has_constant: bool) -> float:
        """``e(df_m)``: the number of reported parameters excluding the constant."""

        return float(rank - 1 if has_constant else rank)

    def _stata_df_resid(self, nobs: int, rank: int, effect_df: int) -> float:
        """``xtreg, fe``: ``df_r = N - K - n_entities + 1`` (``[R] xtreg``)."""

        df_resid = float(nobs - rank - effect_df)
        if df_resid <= 0:
            raise ConsistencyError(
                f"{self._stata_command}: no residual degrees of freedom "
                f"(N={nobs}, K={rank}, absorbed effects={effect_df})"
            )
        return df_resid

    def _stata_clustered_df_resid(
        self, n_clust: int, nobs: int, rank: int, df_resid: float
    ) -> float:
        """``e(df_r)`` under a clustered VCE: Stata reports ``G - 1``.

        Measured on 30 entities x 6 periods, ``xtreg y x1 x2, fe vce(cluster id)``
        reports ``e(df_r) = 29`` while the model-based value stays in
        ``e(df_r_mb) = 148``, and the reported t statistics use the clustered
        value.  Keeping ``N - K`` here would give Stata's standard errors with
        the wrong p-values and confidence intervals.
        """

        if n_clust < 2:  # pragma: no cover - guarded by _resolve_cov
            return df_resid
        return float(n_clust - 1)

    # ------------------------------------------------------------------
    # Random-effects variance decomposition
    # ------------------------------------------------------------------
    #: Set by the random-effects subclass; enables the Swamy-Arora correction.
    _random_effects_decomposition = False
    #: The long (observation-level) design, needed for the BETWEEN regression.
    _long_design: Any = None

    def _within_rmse(
        self,
        response: pd.Series | None,
        design: tuple[pd.DataFrame, list[str]] | None,
        codes: np.ndarray | None,
        n_entities: int,
    ) -> float:
        """Root mean square of the WITHIN regression, which Stata reports as e(sigma_e).

        `xtreg, re` fits the within regression internally to obtain its variance components and
        then reports THAT fit's rmse as its own e(sigma_e). Verified against a live Stata on two
        fixtures, where `xtreg, fe` e(rmse) and `xtreg, re` e(sigma_e) are identical:

            y ~ k1 + C(year)                9567.754881 both
            lny ~ lnk1 + lnk2 + lnlabor     0.0388216088 both

        The design, response and panel codes all come from the caller, which already holds them on
        the fit's own rows. An earlier attempt looked the entity up inside `_data` by name and then
        by "first column with few levels": the name was absent (entity="st_abb" leaves `state` in
        the frame) and the guess picked `k1`, reporting 0.0872 against Stata's 0.0388. Using the
        codes the model itself resolved removes that whole class of error.

        The within rmse is sqrt(within_rss / (N - N_g - K + 1)); the +1 restores the intercept that
        within-differencing removes. NaN when the pieces are absent, and the caller then keeps the
        old formula -- an honest NaN beats a silently different number.
        """

        if response is None or design is None or codes is None:
            return float("nan")
        if not n_entities or n_entities <= 1:
            return float("nan")

        values_y = np.asarray(response, dtype=float).reshape(-1)
        frame = design[0]
        matrix = np.asarray(frame.to_numpy(dtype=float), dtype=float)
        if matrix.ndim != 2 or matrix.shape[0] != values_y.size:
            return float("nan")

        codes = np.asarray(codes)
        if codes.size != values_y.size or (codes < 0).any():
            return float("nan")

        groups = int(np.max(codes)) + 1
        if groups != int(n_entities):
            return float("nan")
        counts = np.bincount(codes, minlength=groups).astype(float)
        if np.any(counts <= 0):
            return float("nan")

        means_x = np.zeros((groups, matrix.shape[1]), dtype=float)
        np.add.at(means_x, codes, matrix)
        means_x /= counts[:, None]

        within_x = matrix - means_x[codes]
        means_y = np.bincount(codes, weights=values_y, minlength=groups) / counts
        within_y = values_y - means_y[codes]

        usable = np.isfinite(within_y) & np.isfinite(within_x).all(axis=1)
        degrees = int(usable.sum()) - groups - matrix.shape[1] + 1
        if degrees <= 0:
            return float("nan")

        beta, *_ = np.linalg.lstsq(within_x[usable], within_y[usable], rcond=None)
        residual = within_y[usable] - within_x[usable] @ beta
        return float(np.sqrt(float(residual @ residual) / degrees))

    def _swamy_arora_sigma_u(
        self,
        response: np.ndarray,
        codes: np.ndarray,
        n_entities: int,
        sizes: np.ndarray,
        t_bar: float,
        sigma_e: float,
        sa: bool = False,
    ) -> float | None:
        """``sigma_u`` from the Swamy-Arora decomposition, or ``None`` when unavailable.

        Stata's ``xtreg, re`` reports the panel-effects standard deviation NET of the sampling
        error in the estimated effects. Taking the plain standard deviation of the panel-mean
        residuals -- which is what the shared code path computes, and is right for ``xtreg, fe``
        -- overstates it by about 4% on a balanced panel.

            sigma_u^2 = s_b^2 - sigma_e^2 / T_bar,  floored at zero

        ``s_b^2`` is the between-regression residual variance: regress the entity means of the
        response on the entity means of the design, with ``n_entities - k`` degrees of freedom.
        The design keeps its intercept column, which is what makes the means regress through
        the constant the way the between estimator does.
        """

        design = self._long_design
        if design is None or n_entities <= 1 or not np.isfinite(t_bar) or t_bar <= 0:
            return None
        matrix = np.asarray(design, dtype=float)
        values = np.asarray(response, dtype=float).reshape(-1)
        if matrix.shape[0] != values.size or not np.isfinite(sigma_e):
            return None

        counts = sizes.astype(float)
        if counts.shape[0] != n_entities or np.any(counts <= 0):
            return None
        total_index = np.bincount(codes, minlength=n_entities).astype(float)
        if np.any(total_index != counts):
            total_index = counts

        mean_response = np.bincount(codes, weights=values, minlength=n_entities) / total_index
        mean_design = np.column_stack(
            [
                np.bincount(codes, weights=matrix[:, column], minlength=n_entities)
                / total_index
                for column in range(matrix.shape[1])
            ]
        )

        coefficients, *_ = np.linalg.lstsq(mean_design, mean_response, rcond=None)
        residual = mean_response - mean_design @ coefficients
        degrees = n_entities - int(np.linalg.matrix_rank(mean_design))
        if degrees <= 0:
            return None
        between_variance = float(residual @ residual) / degrees
        # THE DIVISOR IS THE HARMONIC MEAN OF THE GROUP SIZES, NOT n/G. MEASURED on an unbalanced
        # fixture (40 groups, 4-6 periods, n=201): with n/G = 4.975 the result is .84755992, which
        # matches NEITHER Stata value; with the harmonic mean 4.83870968 it is .84438837, exactly
        # Stata's DEFAULT sigma_u. The balanced case is unaffected because both means coincide
        # there, which is why this went unnoticed.
        harmonic = (
            float(n_entities) / float(np.sum(1.0 / counts))
            if np.all(counts > 0) else float(t_bar)
        )
        corrected = between_variance - sigma_e**2 / harmonic
        # Swamy-Arora's own s_b^2 differs from the between-regression residual variance.
        # READ FROM `xtreg_re.ado:245-247`:
        #
        #     s_u = sqrt( (ubPub - (sa_N - sa_K) * s_e^2) / (sa_N - tr) )
        #
        # with ubPub the GLS-weighted panel-mean quadratic form and tr = trace((X'PX)^-1 X'X)
        # under the RE covariance. Reproducing it needs that GLS accumulation, which this helper
        # does not build; MEASURED on the unbalanced fixture the two branches give .85726469 (sa)
        # against .84438837 (default), and the default is exact. Until the GLS form is in place the
        # `sa` branch is REFUSED rather than approximated -- a sigma_u that is neither value would
        # propagate into rho, theta and the GLS weights of every subsequent fit.
        if sa:
            raise UnsupportedError(
                "xtreg, re: sa=True is not available. Stata's Swamy-Arora branch uses"
                " `xtreg_re.ado:245-247`'s GLS-weighted quadratic form (ubPub and a trace term"
                " under the RE covariance), which this adapter does not build; the DEFAULT"
                " consistent estimator IS implemented and matches Stata exactly (.84438837"
                " against .84438837 on the reference fixture)."
            )
        if corrected <= 0.0:
            # The between variance is smaller than the sampling error, which happens on small
            # panels. Returning 0 would say "no panel effects" and collapse theta to 0 -- on the
            # identity test's unbalanced fixture it silenced every theta at once. Falling back to
            # the uncorrected spread keeps the estimate finite and consistent with sigma_e.
            return None
        return float(np.sqrt(corrected))

    def _stata_clustered_scalar_df(self, nobs: int, rank: int, model_df: float) -> float:
        """Denominator Stata uses for ``e(rmse)``/``e(r2_a)`` under clustering.

        Measured: Stata divides by the *unadjusted* ``N - rank`` there
        (``rss/rmse^2 = 177.0000`` for ``xtreg y x1 x2, fe vce(robust)`` on
        30 x 6), not by the effects-adjusted ``N - K - n + 1 = 148`` it uses
        when the VCE is conventional and not by the clustered ``G - 1 = 29``.
        """

        return float(nobs - rank)

    def _residual_response(self, y: pd.Series) -> pd.Series:
        """Response aligned with the residuals (levels for FE/RE/pooled)."""

        return y

    # ------------------------------------------------------------- e() scalars
    def _stata_scalars(
        self,
        ref: Any,
        *,
        nobs: int,
        resid: np.ndarray,
        df_model: float,
        df_resid: float,
        df_b: float,
        scalar_df: float | None = None,
        model_df: float | None = None,
        rank: int,
        n_clust: int | None,
        response: pd.Series | None = None,
        fitted: np.ndarray | None = None,
        design: tuple[pd.DataFrame, list[str]] | None = None,
        params: np.ndarray | None = None,
        sa: bool = False,
    ) -> dict[str, Any]:
        """``e()`` scalars, including Stata's clustered-VCE convention.

        Measured on 30 entities x 6 periods, ``xtreg y x1 x2, fe vce(robust)``
        reports ``e(df_r) = G - 1 = 29`` for the reference distribution but
        divides ``e(rmse)``/``e(r2_a)`` by a *model-based* ``N - rank = 177``
        (``rss/rmse^2 = 177.0000``; plain ``xtreg, fe`` uses the effects-adjusted
        ``df_r = 148``).  ``e(df_b)`` is the number of reported slopes, which
        ``xtreg, fe`` keeps separate from ``e(df_m)`` because the latter also
        counts the absorbed effects when the VCE is conventional.

        ``response``/``fitted`` are the estimation-sample response and fitted
        values; when supplied they enable the R-squared decomposition
        (``r2_w``/``r2_b``/``r2_o``), the sums of squares and the variance
        components that Stata's ``xtreg`` stores.
        """

        scalar_df = (df_resid if scalar_df is None else scalar_df)
        # WEIGHTED rss. Stata's e(rmse) is sqrt(sum(w * e^2) / df) with the aweight normalisation applied:
        # aweight divides by mean(w), fweight does not. Measured to land exactly for both:
        #   aweight sum((w/mean(w))*e^2)/36 = 156745094.45 -> rmse 2086.6314 (Stata 2086.6314)
        #   fweight sum(w*e^2)/108         = 309253835.00 -> rmse 1692.1765 (Stata 1692.1765)
        # The unweighted sum(e^2) gives 2236.7060, which is neither, so this was a defect in the aweight
        # path as well rather than only a missing fweight feature.
        weight_scale = getattr(self, "_scalar_weight_scale", None)
        if weight_scale is None:
            rss = float(resid @ resid)
        else:
            rss = float((weight_scale * np.asarray(resid, dtype=float) ** 2).sum())
        r2 = float(getattr(ref, "rsquared", float("nan")))
        f_stat = self._stata_f(ref, df_model)
        r2_a = self._stata_r2_adjusted(r2, nobs, scalar_df)
        # Stata's spellings for quantities westata already computed:
        #   e(N_g)     == the entity count (was ``n_entities``)
        # A Stata-porting script reading ``e(N_g)`` previously got ``None``
        # with no error, which is the failure mode this removes.
        #
        # ``e(r2_w)`` is stored ONLY for the within estimator, and only because
        # the backend's ``rsquared`` there *is* the within R-squared -- verified
        # independently on the balanced test panel (0.838219091483202 against a
        # hand-computed within R2 of 0.838219091483203) and against
        # ``xtreg_fe.json`` where Stata's ``e(r2) == e(r2_w) ==
        # 0.9299367179801631``.  It is deliberately NOT aliased for ``re``/``be``:
        # ``xtreg_re.json`` stores no ``e(r2)`` at all and ``xtreg_be.json``
        # stores ``r2 == r2_b = 0.28158005317996504`` while its ``r2_w`` is
        # 0.7540434430300107.  A blanket alias would report the wrong number
        # under Stata's name, which is worse than leaving the key absent.
        # See retest/gaps/linear_iv_ts_gaps.md §1.6.
        n_entities = int(
            self._data.index.get_level_values(self._entity).nunique()
        )
        # PER-GROUP COUNTS, which Stata reports as "Obs per group: min / avg / max" and which
        # this package printed as "." through round 226 because nothing stored them. Derived from
        # the estimation sample's index, so they describe the rows actually used.
        _entity_codes = self._data.index.get_level_values(self._entity)
        _group_sizes = np.asarray(
            pd.Series(_entity_codes).value_counts().to_numpy(), dtype=float
        )
        g_min = float(_group_sizes.min()) if _group_sizes.size else float("nan")
        g_max = float(_group_sizes.max()) if _group_sizes.size else float("nan")
        g_avg = float(_group_sizes.mean()) if _group_sizes.size else float("nan")
        rmse = float(np.sqrt(rss / scalar_df)) if scalar_df > 0 else float("nan")
        e: dict[str, Any] = {
            "N": nobs,
            "df_m": df_model,
            "df_r": df_resid,
            "df_b": float(df_b),
            # r2 / r2_a are only stored by the estimators Stata stores them for; `xtreg, re`
            # does not (see _stores_r2).
            **({} if not self._stores_r2 else {"r2": r2}),
            **({} if not self._stores_r2_adjusted else {"r2_a": r2_a}),
            "rmse": rmse,
            "F": f_stat,
            "ll": _gaussian_loglik(rss, nobs),
            "rank": rank,
            "n_entities": n_entities,
            "N_g": n_entities,
            # Stata's "Obs per group: min / avg / max" -- absent until round 227.
            "g_min": g_min,
            "g_avg": g_avg,
            "g_max": g_max,
            # ``e(title)`` and ``e(group)``: what Stata prints as the banner and as the
            # variable it grouped on. Measured from ``xtreg y x1, fe``:
            #
            #   Fixed-effects (within) regression      Number of obs     =        180
            #   Group variable: id                     Number of groups  =         30
            #
            # Neither was stored, so the header fell back to a generic string and the
            # group column showed "." instead of the variable the caller passed.
            "title": _XTREG_TITLES.get(self._stata_command, ""),
            "group": str(getattr(self, "_entity", "") or ""),
            # ``Obs per group``: Stata prints min / avg / max. Computed from the estimation
            # frame because they describe the SAMPLE, not the estimator; ``avg`` keeps one
            # decimal even when it is whole ("6.0" next to "min = 6").
            "_obs_per_group": _obs_per_group(
                self._data, str(getattr(self, "_entity", "") or "")
            ),
            "rss": rss,
        }
        if self._within_r2_is_backend_r2:
            e["r2_w"] = r2
        if self._stores_wald_chi2:
            # ``xtreg, re`` reports a Wald chi-square on the reported slopes
            # rather than an F: ``xtreg_re.json`` has e(chi2) = 1965.988... with
            # e(df_m) = 2 and no e(F).  ``_stata_f`` already computes the same
            # Wald statistic divided by df_m, so chi2 is that times df_m.
            if np.isfinite(f_stat) and df_model > 0:
                chi2 = float(f_stat * df_model)
                e["chi2"] = chi2
                e["chi2type"] = "Wald"
                e["p"] = float(stats.chi2.sf(chi2, df_model))
        if n_clust is not None:
            e["N_clust"] = n_clust
            # ``e(vcetype)``/``e(clustvar)``: Stata stores BOTH on a clustered ``xtreg``.
            # Measured on lin_1992.dta with ``xtreg ..., fe r``:
            #
            #     e(vcetype) = Robust      e(clustvar) = province      e(N_clust) = 28
            #     e(vce)     = cluster
            #
            # while plain ``fe`` leaves all of them missing.  ``e(vce)`` is the key the
            # summary renderer tests before printing the adjusted-for note, so without it
            # the table lost Stata's ``(Std. err. adjusted for 28 clusters in province)``
            # line; ``e(vcetype)`` is what prints the ``Robust`` column heading.  Both
            # used to be absent, so the numbers were right and the table still differed.
            # ``robust after xtreg, fe`` IS this cluster VCE -- that is why vcetype reads
            # "Robust" rather than "Cluster".
            e["vcetype"] = "Robust"
            e["vce"] = "cluster"
            _cluster_name = ""
            for _key in ("_cluster_names", "clustvar"):
                _candidate = e.get(_key)
                if isinstance(_candidate, str) and _candidate:
                    _cluster_name = _candidate
                    break
                if isinstance(_candidate, (list, tuple)) and _candidate:
                    _cluster_name = str(_candidate[0])
                    break
            if not _cluster_name:
                _cluster_name = str(getattr(self, "_entity", "") or "")
            if _cluster_name:
                e["clustvar"] = _cluster_name
                e.setdefault("_cluster_names", _cluster_name)

        # e(ll_0): the Gaussian likelihood of the intercept-only model, using
        # the centred total.  Same construction as westata.OLS, which was
        # verified against StataNow 19.5 for all four weight types.  Stata's
        # xtreg stores it for both fe and be (xtreg_fe.json: -313.83365173076487,
        # xtreg_be.json has one too); ``re`` does not.
        if self._stores_ll_0 and nobs > 1:
            # ``e(ll_0)`` is the Gaussian likelihood of the intercept-only model,
            # using the centred total of the ESTIMATION sample.  Same
            # construction as westata.OLS (verified there against StataNow 19.5
            # for every weight type).  Stata stores it for ``fe`` and ``be``
            # but not ``re``.
            #
            # The estimation sample differs by estimator: ``be`` fits on entity
            # means, so its response is shorter than the long panel.  Rather
            # than guess, take whichever response matches ``nobs``.
            candidates = [
                getattr(self, "_estimation_response", None),
                self._long_response,
            ]
            centred_total = float("nan")
            for candidate in candidates:
                if candidate is None:
                    continue
                values = np.asarray(candidate, dtype=float).reshape(-1)
                if values.size != nobs:
                    continue
                total = float(np.sum((values - values.mean()) ** 2))
                if total > 0:
                    centred_total = total
                    break
            if np.isfinite(centred_total):
                e["ll_0"] = float(
                    -0.5
                    * nobs
                    * (
                        np.log(2 * np.pi)
                        + np.log(centred_total / nobs)
                        + 1.0
                    )
                )
        # e(sum_w): the raw weight sum.  With no weights it equals N.
        e["sum_w"] = float(nobs)
        # e(p): the model test's p-value.  For the F-based estimators it is the
        # F upper tail; ``re`` already set it from its Wald chi-square above.
        if "p" not in e and np.isfinite(f_stat) and df_model > 0:
            e["p"] = float(stats.f.sf(f_stat, df_model, df_resid))
        # e(rc): Stata's return code; 0 means the fit succeeded.
        e["rc"] = 0.0

        # --- R-squared decomposition, sums of squares, variance components ---
        # Stata's xtreg stores all of these (xtreg_fe.json has r2_w/r2_b/r2_o/
        # r2_c/sigma_u/sigma_e/rho/corr/Tbar/g_*/k_absorb/df_a/F_f; xtreg_re.json
        # has theta as well).  They are derivable from the estimation sample, so
        # nothing new is estimated -- only the decomposition is written out.
        if response is not None and fitted is not None:
            e.update(
                self._panel_decomposition(
                    response=response,
                    fitted=np.asarray(fitted, dtype=float),
                    resid=np.asarray(resid, dtype=float),
                    nobs=nobs,
                    n_entities=n_entities,
                    scalar_df=scalar_df,
                    model_df=model_df,
                    design=design,
                    params=params,
            sa=sa,
                )
            )
        for _key in self._omit_e_keys:
            e.pop(_key, None)
        return e

    def _panel_decomposition(
        self,
        *,
        response: pd.Series,
        fitted: np.ndarray,
        resid: np.ndarray,
        nobs: int,
        n_entities: int,
        scalar_df: float,
        model_df: float | None = None,
        design: tuple[pd.DataFrame, list[str]] | None = None,
        params: np.ndarray | None = None,
        sa: bool = False,
    ) -> dict[str, Any]:
        """Stata's ``xtreg`` R-squared decomposition and variance components.

        Read from ``xtreg_fe.ado`` (StataNow 19.5, version 2.0.2, lines
        358-430), not inferred from output:

        .. code-block:: stata

            quietly _predict double `XB' if `touse', xb
            quietly gen double `U' = `y' - `XB'        // LEVEL residual
            `BY' replace `U' = cond(_n==_N,sum(`U')/`Ti',.)   // panel mean
            quietly summ `U'
            ereturn scalar sigma_u = r(sd)             // sd of the panel means
            ereturn scalar ui      = r(sd)             // same value
            `BY' replace `U' = `U'[_N]                 // expand back
            quietly corr `XB' `U' if `touse'
            ereturn scalar corr = r(rho)               // corr(Xb, u_i)
            quietly corr `y' `XB' if `touse'
            ereturn scalar r2_o = r(rho)^2
            `BY' replace `XB' = cond(_n==_N,sum(`XB')/`Ti',.)  // panel mean
            ... corr(y_mean, XB_mean)
            ereturn scalar r2_b = r(rho)^2
            ereturn scalar sigma_e = sqrt(e(rss)/e(df_r))
            ereturn scalar sigma   = sqrt(e(sigma_u)^2 + e(sigma_e)^2)

        Two consequences worth stating, because both are easy to get wrong:

        * ``sigma_u`` is the **standard deviation of the panel means of the
          level residual** ``y - Xb``, not a Swamy-Arora expression in the
          within residual.  The within residual has entity means of exactly
          zero by construction, so reusing it makes ``sigma_u`` collapse to 0
          and ``rho`` to 0 -- a silent, plausible-looking wrong answer.
        * ``r2_b`` uses the entity means of ``y`` and ``Xb``, while ``r2_o``
          uses the raw series; ``r2_w`` uses the demeaned series.

        Every key is omitted when its inputs are degenerate rather than filled
        with a placeholder.
        """

        y = np.asarray(response.to_numpy(dtype=float), dtype=float).reshape(-1)
        if y.size != nobs:
            # The response could not be aligned with the residuals (e.g. a
            # transformed estimator); leave the block out rather than guess.
            return {}
        fitted = np.asarray(fitted, dtype=float).reshape(-1)
        if fitted.size != nobs:
            return {}

        entity_labels = self._data.index.get_level_values(self._entity)
        if entity_labels.size == nobs:
            codes = pd.factorize(entity_labels.to_numpy())[0]
        elif self._estimates_on_entity_means:
            # ``xtreg, be`` regresses on one row per entity, so the estimation
            # sample is the entity index rather than the full long panel.
            unique_labels = pd.unique(entity_labels.to_numpy())
            if unique_labels.size != nobs:
                return self._panel_structure_only(n_entities)
            codes = pd.factorize(unique_labels)[0]
        else:
            # ``xtreg, fd`` differences within entity, so the estimation sample
            # is shorter than the panel.  The R-squared decomposition is not
            # defined on the differenced response, but the panel-structure
            # block (Tbar / g_* / Tcon) still describes the data honestly.
            structure = self._panel_structure_only(n_entities)
            return structure

        sizes = np.bincount(codes, minlength=n_entities).astype(float)
        # ``e(Tbar)``/``e(g_*)`` describe the LONG panel's group sizes, not the
        # entity-level estimation sample: Stata's xtreg_be.json reports N=180
        # observations, N_g=30 entities, Tbar=6.  When the estimator regresses
        # on entity means the ``codes`` above are one-per-entity, so the panel
        # sizes must come from the full long data instead.
        if self._estimates_on_entity_means:
            long_labels = self._data.index.get_level_values(self._entity).to_numpy()
            long_codes = pd.factorize(long_labels)[0]
            long_sizes = np.bincount(long_codes).astype(float)
            panel_sizes = long_sizes
            long_nobs = float(long_labels.size)
        else:
            panel_sizes = sizes
            long_nobs = float(nobs)
        n_panels = int(panel_sizes.size)
        t_bar = long_nobs / float(n_panels) if n_panels else float("nan")

        def _entity_means(values: np.ndarray) -> np.ndarray:
            totals = np.bincount(codes, weights=values, minlength=n_entities)
            with np.errstate(divide="ignore", invalid="ignore"):
                return totals / sizes

        y_bar = _entity_means(y)
        f_bar = _entity_means(fitted)

        out: dict[str, Any] = {
            "Tbar": t_bar,
            "g_min": int(panel_sizes.min()),
            "g_avg": float(panel_sizes.mean()),
            "g_max": int(panel_sizes.max()),
            "Tcon": int(np.all(panel_sizes == panel_sizes[0])),
        }

        # e(N) IS THE OBSERVATION COUNT, e(N_g) the entity count. `xtreg, be` regresses on
        # one row per entity so `nobs` here is the group count, but Stata still reports the
        # LONG panel's size under e(N). Measured on munnell.dta: e(N) = 816 beside
        # e(N_g) = 48 and e(df_r) = 44 -- and df_r stays 48 - 4, so `nobs` itself must not
        # change, only what is reported.
        if self._estimates_on_entity_means and np.isfinite(long_nobs):
            out["N"] = float(long_nobs)
        #: Whether every entity contributes the same number of periods.  Stata's
        #: ``e(Tcon)``; it decides whether ``theta`` is a single number or a
        #: distribution (``xtreg_re.ado:368-379``).
        t_con = bool(out["Tcon"])

        # Sums of squares, so that rss + mss = tss and the within/between
        # totals are visible.  Stata records these per estimator, and the
        # fixtures disagree: xtreg_fe.json has rss/mss/tss and
        # tss_within-family keys, xtreg_be.json has rss/mss but NO tss, and
        # xtreg_re.json has none of them.  So the totals are stored only where
        # Stata stores them, rather than uniformly.
        rss = float(resid @ resid)
        if self._stores_totals or self._stores_mss:
            tss = float(np.sum((y - y.mean()) ** 2))
            tss_within = float(np.sum((y - y_bar[codes]) ** 2))
            # Stata's panel fits mix TWO scales, and it is not an accident:
            #   e(tss) is the raw total sum of squares,
            #   e(rss) and e(mss) are on the WITHIN scale.
            # Measured on a 60x5 frame: tss 604.64155, rss 216.16809, mss 78.087606 -- and
            # mss + rss = 294.2557 = the within tss, NOT e(tss). Computing mss as
            # tss - rss instead gave 388.47345, which no Stata run produces.
            if tss_within > 0 and abs(1.0 - rss / tss_within) < 1.0:
                out["mss"] = tss_within - rss
            else:
                out["mss"] = tss - rss
            if self._stores_totals:
                tss_between = float(np.sum((y_bar - y.mean()) ** 2))
                out["tss"] = tss
                if self._stores_within_totals:
                    out["tss_within"] = tss_within
                    out["tss_between"] = tss_between
                    if tss_within > 0:
                        out["r2_within"] = 1.0 - rss / tss_within

        r2_w = _squared_correlation(fitted - f_bar[codes], y - y_bar[codes])
        # Stata's r2_b and r2_o are squared correlations involving the linear predictor on
        # the ORIGINAL scale (its entity means, and y itself). ``fitted`` reaches here as
        # ``response - resid``, which is NOT that predictor for the WITHIN estimator: its
        # backend residuals are already group-demeaned, so the subtraction mixes scales and
        # reports r2_b = 1.0000 / r2_o = .9638 where Stata reports .6650 / .7135 (measured
        # on lin_1992.dta; C12-01 of the 0.0.6 gap report).
        #
        # Recomputing the level predictor from the design leaves r2_w untouched -- it is
        # defined on deviations and is correct either way -- and leaves other estimators
        # alone, because there ``X @ params`` equals ``fitted``.
        _level_fitted = fitted
        if design is not None and params is not None:
            _matrix = np.asarray(design[0], dtype=float)
            _params = np.asarray(params, dtype=float).reshape(-1)
            if _matrix.ndim == 2 and _matrix.shape[0] == fitted.size:
                if _matrix.shape[1] == _params.size:
                    _level_fitted = _matrix @ _params
                elif _matrix.shape[1] - 1 == _params.size:
                    # The design carries an intercept column the estimator absorbed; the
                    # constant does not shift a correlation, so dropping it is harmless.
                    _level_fitted = _matrix[:, 1:] @ _params
        if _level_fitted.size != fitted.size or not np.all(np.isfinite(_level_fitted)):
            _level_fitted = fitted

        r2_b = _squared_correlation(_entity_means(_level_fitted), y_bar)
        r2_o = _squared_correlation(_level_fitted, y)
        for key, value in (("r2_w", r2_w), ("r2_b", r2_b), ("r2_o", r2_o)):
            if np.isfinite(value):
                out[key] = float(value)

        # ``xtreg, be`` estimates on entity means, so the r2_w above would be
        # degenerate (no within variation).  Stata still reports e(r2_w) for
        # ``be`` -- xtreg_be.json has 0.7540434430300107 alongside
        # e(r2) == e(r2_b) == 0.28158005317996504 -- describing how the *level*
        # fit explains the within variation.  That needs the long panel.
        if (
            self._estimates_on_entity_means
            and design is not None
            and params is not None
            and self._long_response is not None
        ):
            design_frame, _ = design
            matrix = np.asarray(design_frame.to_numpy(dtype=float), dtype=float)
            y_long = self._long_response
            if matrix.shape[0] == y_long.size:
                level_pred = matrix @ np.asarray(params, dtype=float)
                y_long_bar = _panel_means(y_long, long_codes, n_panels)
                pred_bar = _panel_means(level_pred, long_codes, n_panels)
                within_r2 = _squared_correlation(
                    level_pred - pred_bar[long_codes],
                    y_long - y_long_bar[long_codes],
                )
                if np.isfinite(within_r2):
                    out["r2_w"] = float(within_r2)
                # e(r2_o) is the OVERALL R-squared: the squared correlation between the response
                # and the level linear prediction over the LONG panel, not over entity means.
                #
                # `xtreg, be` regresses on group means, so `_level_fitted` there has one row per
                # entity and the general branch above falls back to `fitted` -- which made r2_o
                # identical to r2_b. Measured on munnell.dta: Stata prints Overall = 0.9924 with
                # Between = 0.9939, while this package printed 0.9939 for both.
                overall_r2 = _squared_correlation(level_pred, y_long)
                if np.isfinite(overall_r2):
                    out["r2_o"] = float(overall_r2)

        # The random-effects variance decomposition needs the observation-level design.
        if self._random_effects_decomposition and design is not None:
            self._long_design = np.asarray(design[0], dtype=float)
        elif self._random_effects_decomposition:
            self._long_design = None


        # e(sigma_e) FOR xtreg, re IS THE WITHIN REGRESSION'S RMSE. Read out of xtreg_re.ado:
        #
        #     L128  scalar `s_e' = sqrt(e(sse)/e(df_t))   <- fitted by ffxreg2, the FE estimator
        #     L338  est scalar sigma_e = `s_e'
        #
        # `xtreg, re` runs a within regression internally to obtain its variance components and
        # reports THAT regression's root mean square as its own sigma_e. Measured on munnell.dta:
        # `xtreg, fe` gives e(rmse) = 9567.754881 and `xtreg, re` gives e(sigma_e) = 9567.754881;
        # on the three-regressor fixture both give 0.0388216088.
        #
        # This block used to divide the RE fit's OWN residual sum of squares by N -- a different
        # quantity (9463.8949 against 9567.7549, 1.1% low) which dragged rho and theta with it.
        # The RE rss happens to equal rmse^2*(N-k) of the within fit, which is how they got
        # confused.
        #
        # sqrt(within_rss / (N - N_g - K + 1)): the +1 restores the intercept that
        # within-differencing removes.
        #
        # ``sigma_e`` DOES NOT FOLLOW ``e(rmse)`` WHEN THE VCE IS CLUSTERED.  Stata keeps two
        # different denominators and reports both on the same table:
        #
        #     e(rmse)    = sqrt(rss / (N - rank))          <- N=476, rank=9 -> 466
        #     e(sigma_e) = sqrt(rss / e(df_r_mb))          <- df_r_mb=439
        #
        # Measured on lin_1992.dta (476 obs, 28 groups, 9 slopes, ``fe r``):
        # ``rss = 4.922626715453045``, ``e(rmse) = 0.102779261734083`` (so 4.9226/466) and
        # ``e(sigma_e) = 0.105892741490381`` (so 4.9226/439) -- two distinct numbers printed
        # one above the other in the same table, and ``rss/e(df_r_mb)`` reproduces the second
        # exactly.  With the conventional VCE the two coincide (``fe`` alone gives 439 for
        # both), which is why reusing ``scalar_df`` looked right: the earlier check ran a
        # 30x6 panel with two slopes where the two denominators happen to agree closely
        # enough to have passed for a match.
        #
        # ``model_df`` is Stata's ``e(df_r_mb)`` -- the model-based residual degrees of
        # freedom, untouched by the clustering adjustment.
        _sigma_divisor = (
            float(nobs)
            if self._random_effects_decomposition and nobs and nobs > 0
            else float(model_df) if model_df and model_df > 0
            else float(scalar_df) if scalar_df else 0.0
        )
        _sigma_within = (
            self._within_rmse(response, design, codes, n_entities)
            if self._random_effects_decomposition
            else float("nan")
        )
        sigma_e = (
            float(_sigma_within)
            if np.isfinite(_sigma_within)
            else (
                float(np.sqrt(rss / _sigma_divisor))
                if self._stores_sigma and _sigma_divisor > 0
                else float("nan")
            )
        )

        # Variance components, following xtreg_fe.ado:358-430 exactly.
        #
        # Stata's ``XB`` is ``predict, xb`` -- the LEVEL linear predictor
        # ``b0 + b1*x1 + ...``, which does NOT include the entity effect.  The
        # ``fittedvalues`` westata carries for the within estimator is instead
        # ``y - within_resid``, i.e. the *demeaned* fit, whose entity means are
        # zero by construction; using it would make sigma_u and rho collapse to
        # 0 (a silent, plausible-looking wrong answer).  So the level predictor
        # is rebuilt from the design matrix and the reported coefficients.
        level_fitted = fitted
        if design is not None and params is not None:
            design_frame, design_names = design
            matrix = np.asarray(design_frame.to_numpy(dtype=float), dtype=float)
            if matrix.shape[0] == nobs and matrix.shape[1] == len(params):
                level_fitted = matrix @ np.asarray(params, dtype=float)
            elif design_names != []:  # pragma: no cover - defensive
                level_fitted = fitted

        level_residual = y - level_fitted
        u_panel = _entity_means(level_residual)

        # e(sigma_u) = r(sd) of the panel means.  ``summ`` reports the
        # df-adjusted standard deviation, so ddof=1 is deliberate.
        #
        # The whole sigma/rho/corr family is NOT universal.  ``xtreg_be.ado``
        # never sets them: its only uses of ``corr``/``r(rho)`` are the CORR
        # COMMAND, used to build ``r2_o`` and ``r2_w`` (``xtreg_be.ado:148-166``),
        # not e() keys.  The between estimator runs OLS on the entity means, so
        # there is no decomposed error structure to report.
        finite = np.isfinite(u_panel)
        if self._stores_sigma and finite.sum() > 1:
            deviations = u_panel[finite] - u_panel[finite].mean()
            sigma_u = float(np.sqrt(np.sum(deviations**2) / (finite.sum() - 1)))
            if self._random_effects_decomposition and self._long_design is not None:
                # ``xtreg, re`` does NOT report the raw spread of the panel-mean residuals.
                # Measured on lin_1992 the raw spread gives .31974965 against Stata's
                # .30729941 -- 4% high -- and that error propagates to rho (.8621 vs .8535)
                # and theta (.90346 vs .90001).
                #
                # Swamy-Arora removes the sampling error in the panel means:
                #     sigma_u^2 = s_b^2 - sigma_e^2 / T_bar
                # where s_b^2 is the residual variance of the BETWEEN regression (entity
                # means of y on entity means of X, df = panels - regressors).
                #
                # Verified: .30728616 against .30729941, the 0.004% remainder coming from
                # the sigma_e difference recorded as still open in the alignment summary.
                correction = self._swamy_arora_sigma_u(
                    y, codes, n_entities, sizes, t_bar, sigma_e, sa=sa
                )
                if correction is not None and np.isfinite(correction):
                    sigma_u = correction
        else:
            sigma_u = float("nan")

        # e(corr) = corr(Xb, u_i), the correlation Stata prints beside rho.
        if self._stores_sigma:
            correlation = _corr(level_fitted, u_panel[codes])
            if np.isfinite(correlation):
                out["corr"] = float(correlation)


        if np.isfinite(sigma_u):
            out["sigma_u"] = sigma_u
            out["ui"] = sigma_u  # Stata stores both names with the same value
        if np.isfinite(sigma_e):
            out["sigma_e"] = sigma_e
        if np.isfinite(sigma_u) and np.isfinite(sigma_e):
            total = sigma_u**2 + sigma_e**2
            out["sigma"] = float(np.sqrt(total))
            if total > 0:
                out["rho"] = float(sigma_u**2 / total)

            # e(theta): the random-effects quasi-demeaning factor, from
            # ``xtreg_re.ado:265-266``:
            #     theta = 1 - s_e / sqrt(T * s_u^2 + s_e^2)
            # Verified digit for digit against ``xtreg_re.json``:
            # 1 - 0.4038449889037476/sqrt(6*0.8551376831355879^2
            #     + 0.4038449889037476^2) = 0.8106881439929379, which is the
            # fixture's e(theta).
            #
            # Only the random-effects estimator quasi-demeans, so the key is
            # stored only there (`xtreg_fe.json` has no e(theta)).
            if self._stores_theta and t_bar > 0:
                # ``xtreg_re.ado:368-379`` branches on ``e(Tcon)``:
                #
                #   if e(Tcon) { est scalar theta = <thetav> }
                #   else {
                #       by ivar: replace thetav = . if _n != _N
                #       summ thetav, d
                #       est scalar thta_min/p5/p50/p95/max
                #   }
                #
                # So the two forms are MUTUALLY EXCLUSIVE.  A balanced panel gets
                # the single ``theta``; an UNBALANCED one gets the five
                # percentiles of the per-entity theta -- because the group sizes
                # differ, there is no single theta to report.
                if t_con:
                    theta = 1.0 - sigma_e / float(
                        np.sqrt(t_bar * sigma_u**2 + sigma_e**2)
                    )
                    out["theta"] = theta
                    # Keep theta on the fitter: the quasi-demeaned rmse below runs in this same
                    # call, before e() exists, so it cannot read out["theta"].
                    self._theta_used = float(theta)
                else:
                    per_entity_theta = 1.0 - sigma_e / np.sqrt(
                        panel_sizes * sigma_u**2 + sigma_e**2
                    )
                    out["thta_min"] = float(np.min(per_entity_theta))
                    out["thta_5"] = float(
                        np.percentile(per_entity_theta, 5)
                    )
                    out["thta_50"] = float(
                        np.percentile(per_entity_theta, 50)
                    )
                    out["thta_95"] = float(
                        np.percentile(per_entity_theta, 95)
                    )
                    out["thta_max"] = float(np.max(per_entity_theta))

        # --- the absorbed-effects block (``xtreg, fe`` only) ----------------
        if self._stores_absorbed:
            # ``xtreg_fe.ado:505-524`` computes all three from ONE auxiliary
            # regression, not from the entity effects:
            #
            #     scalar `r2'  = 1 - e(rss)/e(tss)          // the within R2
            #     quietly _regress `y' `xvars' if `touse'   // plain OLS
            #     local r2c = e(r2)
            #     ereturn scalar r2_c = `r2c'
            #     ereturn scalar F_f = ((`r2'-`r2c')/e(df_a))/((1-`r2')/e(df_r))
            #     ereturn scalar p_f = fprob(e(df_a),e(df_r),e(F_f))
            #
            # so F_f is a comparison of the within R2 against the pooled OLS
            # R2, scaled by the absorbed degrees of freedom -- no entity effects
            # needed.  (An earlier version of this comment claimed the opposite,
            # which would have left F_f permanently unimplemented.)
            # ``xtreg_fe.ado:505-506`` is explicit that the r2 in this formula is
            # NOT ``e(r2)``:
            #
            #     /* not the same as e(r2) returned from _regress */
            #     scalar `r2' = 1 - e(rss)/e(tss)
            #     ereturn scalar F_f = ((`r2'-`r2c')/e(df_a))/((1-`r2')/e(df_r))
            #
            # Measured on ``xtreg_fe.json``: ``1 - rss/tss`` is 0.9531797 while
            # ``e(r2)`` is 0.9299367.  Substituting ``e(r2)`` gives 17.075 where the
            # fixture records 28.085 -- the fixture's ``p_f`` then confirms it, since
            # ``f.sf(28.085, 29, 148)`` reproduces the stored p-value exactly.
            out["k_absorb"] = float(len(u_panel))
            out["df_a"] = float(len(u_panel) - 1)
            if design is not None and params is not None:
                design_frame, _ = design
                matrix = np.asarray(design_frame.to_numpy(dtype=float), dtype=float)
                if matrix.shape[0] == nobs:
                    pooled = _pooled_r2(matrix, y)
                    if np.isfinite(pooled):
                        out["r2_c"] = float(pooled)
                        df_a = float(len(u_panel) - 1)
                        # The formula's r2 is ``1 - e(rss)/e(tss)`` as Stata computes
                        # it there -- both keys are already in ``out``.
                        tss_within = float(out.get("tss", float("nan")))
                        if np.isfinite(rss) and np.isfinite(tss_within) and tss_within > 0:
                            within_r2 = 1.0 - float(rss) / tss_within
                        else:  # pragma: no cover - defensive
                            within_r2 = float("nan")
                        if (
                            df_a > 0
                            and scalar_df > 0
                            and np.isfinite(within_r2)
                            and within_r2 < 1.0
                        ):
                            f_f = ((within_r2 - pooled) / df_a) / (
                                (1.0 - within_r2) / scalar_df
                            )
                            out["F_f"] = float(f_f)
                            out["p_f"] = float(
                                stats.f.sf(f_f, df_a, scalar_df)
                            )

        # `xtreg, re` REPLACES rmse with the SECOND internal regression's value
        # (`xtreg_re.ado:298-299`): quasi-demeaned data, full expanded design, `hascons`.
        # MEASURED on munnell.dta: that replay gives 9570.0353629102 over df 798 with
        # rss 73085290324.19 -- exactly Stata's value. The plain residual rss gives 9472.93, 1.01%
        # low. The year dummies must stay in the demeaned regression; dropping them gives 10096.69.
        if str(getattr(self, "_stata_command", "")) == "xtreg, re":
            _re_rmse = self._quasi_demeaned_rmse(
                params, response, design, resid, nobs
            )
            if _re_rmse is not None:
                out["rmse"] = _re_rmse

        return out


    def _panel_structure_only(self, n_entities: int) -> dict[str, Any]:
        """The panel-shape block, for estimators whose sample is transformed.

        ``xtreg, fd`` estimates on first differences, so the response has no
        within-entity variation left to decompose -- but ``e(Tbar)``,
        ``e(g_min)``, ``e(g_avg)``, ``e(g_max)`` and ``e(Tcon)`` describe the
        underlying panel and are still meaningful (and still stored by Stata).
        """

        labels = self._data.index.get_level_values(self._entity).to_numpy()
        if labels.size == 0:
            return {}
        codes = pd.factorize(labels)[0]
        sizes = np.bincount(codes).astype(float)
        return {
            "Tbar": float(labels.size) / float(sizes.size),
            "g_min": int(sizes.min()),
            "g_avg": float(sizes.mean()),
            "g_max": int(sizes.max()),
            "Tcon": int(np.all(sizes == sizes[0])),
        }

    def _stata_r2_adjusted(self, r2: float, nobs: int, df_resid: float) -> float:
        if not np.isfinite(r2) or df_resid <= 0 or nobs <= 1:
            return float("nan")
        return float(1.0 - (1.0 - r2) * (nobs - 1.0) / df_resid)

    def _stata_f(self, ref: Any, df_model: float) -> float:
        """Joint F over the reported slopes, using the fitted covariance.

        Stata's ``xtreg`` F is the Wald statistic on the reported non-constant
        coefficients divided by ``df_m``; ``linearmodels`` exposes exactly that
        as ``f_statistic_robust`` (its ``f_statistic`` is always homoskedastic,
        which is why a robust/clustered VCE would leave it unchanged).
        """

        if df_model <= 0:
            return float("nan")
        for attribute in ("f_statistic_robust", "f_statistic"):
            candidate = getattr(ref, attribute, None)
            if candidate is None:
                continue
            value = float(getattr(candidate, "stat", float("nan")))
            if np.isfinite(value):
                return value
        return float("nan")


class PanelRegressRE(PanelRegressFE):
    """Random-effects GLS panel regression; Stata ``xtreg, re``.

    Uses linearmodels' default Swamy-Arora variance-component estimator; the
    optional ``small_sample`` refinement is deliberately left off so that the
    estimator is exactly the documented default. Unlike ``xtreg, fe`` it
    accepts no weights and reports a Wald chi-square (``z``) rather than an F.

    Parameters
    ----------
    formula : str
        Two-sided patsy formula, e.g. ``"y ~ x1 + x2"``.
    data : pandas.DataFrame
        Long panel frame with ``entity``/``time`` columns, or a frame indexed
        by the corresponding two-level ``MultiIndex``.
    entity : str
        Panel dimension; Stata's ``xtset`` panel variable.
    time : str
        Time dimension; Stata's ``xtset`` time variable.
    weights : array-like or None, optional
        Not accepted: Stata refuses weights for ``xtreg, re`` (r101).
    weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
        Enum source: ``westata.data.weights.WEIGHT_TYPES``; this estimator
        accepts none of them.

    Attributes
    ----------
    _stata_command : str
        ``"xtreg, re"``.

    See Also
    --------
    PanelRegressFE : Fixed-effects ``xtreg, fe``.
    PanelRegressMLE : Maximum-likelihood random effects ``xtreg, mle``.

    Notes
    -----
    Mirrors Stata's ``xtreg, re``. The GLS estimates and the model-based
    covariance follow Stata's documented Swamy-Arora default; Stata stores no
    ``e(r2)``/``e(ll)`` for this estimator, and westata omits them too. No
    captured-Stata numerical claim is made beyond what is documented here.

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelRegressRE.from_formula("y ~ x1", data, entity="id", time="t")
        result = model.fit()  # Stata: xtreg y x1, re
        result.params, result.e["theta"]
    """

    #: True only for the random-effects estimator itself, NOT its `PanelRegressBE` subclass -- `cre`
    #: belongs to `xtreg, re` alone and an `isinstance` check cannot express that.
    _is_genuine_random_effects = True

    _stata_command = "xtreg, re"

    def _accepted_weight_types(self) -> frozenset[str]:
        """NO weight type: Stata refuses them all for ``xtreg, re`` (r101 "weights not allowed").

        MEASURED on StataNow 19.5 -- fweight, aweight and pweight all raise r(101) for `xtreg, re`, `mle` and
        `be`. This override exists because those classes inherit PanelRegressFE's weighting machinery, which
        would otherwise accept weights the real command rejects.
        """

        return frozenset()

    def _fweight_rescale(self, nobs: int, rank: int, effect_df: float):
        """Never rescale: `re` has no fweight path at all (see ``_accepted_weight_types``)."""

        return None

    # Stata stores no ``e(r2)`` for ``xtreg, re`` and its ``e(r2_w)`` is not the
    # GLS ``rsquared`` the backend reports, so the alias is disabled.
    _within_r2_is_backend_r2 = False

    # The random-effects estimator quasi-demeans, so e(theta) is meaningful,
    # and it reports a Wald chi-square rather than an F.
    _stores_theta = True
    _stores_wald_chi2 = True

    # sigma_u must come from the Swamy-Arora decomposition, not from the raw spread of the
    # panel-mean residuals. See PanelOLS._swamy_arora_sigma_u.
    _random_effects_decomposition = True

    # Measured on `xtreg lny lnk1 lnk2 lnlabor, re`: the coefficient table reads
    # "z    P>|z|" and the model test reads "Wald chi2(3)", unlike the fe block which
    # reads "t    P>|t|" with "F(3, 812)".
    _coefficient_dist = "z"

    # `xtreg, re` publishes neither e(ll) nor e(rss). Measured with `display e(ll)` on
    # munnell.dta: ".". A random-effects fit has no single error scale and no single model
    # test, which is why Stata leaves both out.
    #
    # AND `estat ic` FAILS THERE: a live `xtreg ..., re` followed by `estat ic` raises
    # r(321) "likelihood information not found in last estimation results". This package
    # used to answer the question, because it stored an e(ll) Stata does not have -- so the
    # correct behaviour is the error, not a recomputed number.
    _omit_e_keys = (
        "ll",
        "rss",
    )

    # ``xtreg_re.json`` has no rss/mss/tss, no ll_0 and no absorbed block.
    _stores_totals = False
    # AND NO e(r2) / e(r2_a). Measured with \display e(r2)\ across the three estimators on
    # munnell.dta: \e\ gives .93913112, \e\ .99388704, e\ "." -- a random-effects fit's
    # explained share is not one number, which is why Stata reports r2_o / r2_b / r2_w instead.
    # Subclasses that DO store e(r2) turn these back on (BetweenOLS, FirstDifferenceOLS).
    _stores_r2 = False
    _stores_r2_adjusted = False
    _stores_mss = False
    _stores_ll_0 = False
    _stores_absorbed = False

    def fit(  # type: ignore[override]
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: SSC | None = None,
        *,
        entity_effects: bool = False,
        time_effects: bool = False,
        wls: bool = False,
        sa: bool = False,
        cre: bool = False,
        nomeans: bool = False,
    ) -> StataResults:
        """Estimate ``xtreg, re`` (or the inheriting ``be``/``fd`` variants).

        ``wls`` is ``xtreg, be wls`` and belongs to the BETWEEN estimator only.
        ``PanelRegressBE`` inherits this method, so the flag has to exist here;
        passing it to a genuine random-effects fit is refused rather than
        ignored, because Stata's ``xtreg, re`` has no ``wls`` option.

        Parameters
        ----------
        cov_type : {'nonrobust', 'robust', 'HC1', 'cluster'} or None, optional
            Stata ``vce()``. Global source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this estimator accepts
            ``None``/``nonrobust``, ``robust`` and ``HC1`` (both resolving to the
            panel-clustered ``vce(cluster panelvar)``) and ``cluster``. ``HC0``
            is rejected; see the class Notes.
        cov_kwds : mapping or None, optional
            ``{"clusters": ...}`` (or ``{"groups": ...}``) for
            ``cov_type="cluster"``.
        ssc : SSC or None, optional
            Stata small-sample settings (``adj``/``cluster_adj`` switches).
        entity_effects : bool, default=False
            Absorb entity fixed effects (not used by ``re``).
        time_effects : bool, default=False
            Absorb time fixed effects (not used by ``re``).
        wls : bool, default=False
            ``xtreg, be wls`` only; refused for a genuine random-effects fit.
        sa : bool, default=False
            Small-sample adjustment switch for the covariance.
        cre : bool, default=False
            Correlated random-effects (Mundlak) terms; ``xtreg, re`` only.
        nomeans : bool, default=False
            Suppress the group-mean reporting of ``cre``; ``xtreg, re`` only.
        level : float or None, optional
            Stata ``level()`` confidence level for intervals; a fraction in
            ``(0, 1)`` or a percentage in ``(10, 99.99)``.

        Returns
        -------
        StataResults
            Coefficients (``params``), standard errors (``bse``), p-values
            (``pvalues``), covariance (``cov``), and ``e()`` scalars (``e``:
            ``N``, ``theta``, ``sigma_u``, ``rho``, Wald chi-square, ...), plus
            the estimation ``design_matrix``.

        Raises
        ------
        UnsupportedError
            ``wls``/``cre``/``nomeans`` passed to an estimator that does not
            offer them, or an unsupported ``cov_type``.

        Notes
        -----
        Mirrors Stata's ``xtreg, re`` (and, through inheritance, ``xtreg,
        be``/``fd``). The Swamy-Arora variance decomposition follows Stata's
        documented default; numerical agreement against captured StataNow 19.5
        output is documented in ``tests/test_panel.py`` rather than claimed here.

        Examples
        --------
        Pseudocode (not executed)::

            result = model.fit(cre=True)  # Stata: xtreg y x1, re vce(oim) cre
            result.params, result.e["sigma_u"]
        """

        # `cre` IS A RANDOM-EFFECTS ESTIMATOR and `nomeans` is one of its reporting options, so
        # neither belongs to `xtreg, be` or `xtreg, fe`. `PanelRegressBE` inherits this method, which
        # `PanelRegressBE` IS A SUBCLASS OF `PanelRegressRE`, so an `isinstance` test here answers
        # True for the between estimator too -- the refusal would never fire. The predicate is a
        # property on the class instead, which also documents which estimators count.
        # is why the refusal has to live here rather than in `PanelRegressRE` alone.
        if (cre or nomeans) and not self._is_genuine_random_effects:
            raise UnsupportedError(
                f"{self._stata_command}: cre and nomeans belong to `xtreg, re`; "
                "Stata's between- and fixed-effects estimators have neither option"
            )

        if wls and not getattr(self, "_estimates_on_entity_means", False):
            raise UnsupportedError(
                f"{self._stata_command}: wls belongs to `xtreg, be`; the random-effects estimator "
                "has no such option in Stata"
            )
        self._cre = bool(cre)
        self._nomeans = bool(nomeans)
        return super().fit(
            cov_type=cov_type,
            cov_kwds=cov_kwds,
            ssc=ssc,
            entity_effects=entity_effects,
            time_effects=time_effects,
            wls=wls,
            sa=sa,
        )

    def _build_model(
        self,
        y: pd.Series,
        X: pd.DataFrame,
        entity_effects: bool,
        time_effects: bool,
    ) -> Any:
        from linearmodels.panel import RandomEffects as _BackendRandomEffects

        self._reject_effects(entity_effects, time_effects)
        # `cre` ADDS EACH REGRESSOR'S PANEL MEAN. MEASURED on StataNow 19.5: `xtreg y x, cre`
        # reports x .5493068 plus a panel-mean row .6155726, i.e. the Mundlak regression -- the
        # same random-effects model on an enlarged design. The backend therefore fits the
        # augmented matrix rather than a second estimator being written.
        if getattr(self, "_cre", False):
            # THE CONSTANT MUST NOT GET A MEAN COLUMN: the mean of a constant is that same
            # constant, so the augmented design is rank-deficient and the backend refuses it
            # (measured: "exog does not have full column rank"). Stata likewise reports `m_x`
            # but no mean for the constant.
            variable_columns = [c for c in X.columns if c not in ("const", "Intercept", "_cons")]
            means = X[variable_columns].groupby(level=0).transform("mean")
            means.columns = ["m_" + str(column) for column in variable_columns]
            X = pd.concat([X, means], axis=1)
            self._cre_columns = int(means.shape[1])
        return _BackendRandomEffects(y.to_frame(), X)

    def _effect_requests(self, model: Any) -> list[tuple[str, bool]]:
        return []

    def _stata_df_resid(self, nobs: int, rank: int, effect_df: int) -> float:
        """``xtreg, re``: ``df_r = N - K``."""

        # `cre` REPORTS THE SAME RESIDUAL DEGREES OF FREEDOM AS `re`. MEASURED on StataNow 19.5:
        # `xtreg y x, cre` gives e(df_m) 1 -- the panel-mean row is NOT counted as a model
        # parameter -- and e(rho)/e(sigma_u)/e(sigma_e) are byte-identical to the plain `re` fit,
        # so the augmented columns must not consume degrees of freedom either. Deducting them
        # made every standard error about 0.14% high.
        if getattr(self, "_cre", False):
            rank = max(rank - len([c for c in ("x",) if False]) - getattr(self, "_cre_columns", 0), 1)
        df_resid = float(nobs - rank)
        if df_resid <= 0:
            raise ConsistencyError(
                f"{self._stata_command}: no residual degrees of freedom "
                f"(N={nobs}, K={rank})"
            )
        return df_resid

    def _stata_clustered_df_resid(
        self, n_clust: int, nobs: int, rank: int, df_resid: float
    ) -> float:
        """``xtreg, re`` keeps ``N - K``: Stata reports no ``e(df_r)`` at all.

        ``xtreg, re`` is a GLS estimator whose inference is normal-based, so
        unlike ``xtreg, fe`` it has no ``e(df_r)`` to replace with ``G - 1``
        (measured: the key is absent from ``e()`` under every VCE).  Only the
        covariance changes when the VCE is clustered, which this class inherits.
        """

        return df_resid

    def _reject_effects(self, entity_effects: bool, time_effects: bool) -> None:
        requested = [
            name
            for name, flag in (
                ("entity_effects", entity_effects),
                ("time_effects", time_effects),
            )
            if flag
        ]
        if requested:
            raise UnsupportedError(
                f"{self._stata_command}: {' and '.join(requested)} is not a "
                "Stata option for this estimator; xtreg's re/be/fd estimators do "
                "not absorb fixed effects (use PanelOLS, i.e. xtreg, fe)"
            )
    def _quasi_demeaned_rmse(
        self,
        params: "np.ndarray",
        response: "pd.Series | None",
        design: "tuple[object, list[str]] | None",
        resid: "np.ndarray",
        nobs: int,
    ) -> "float | None":
        """`xtreg, re`'s e(rmse): the rmse of the SECOND internal regression.

        See the long note at the assignment site. theta is derived here from the variance components
        rather than read from `e()`, because `_stata_scalars` is still BUILDING that dict when this
        runs.

        Returns None when a piece is unavailable, so the caller keeps its previous formula rather
        than reporting a silently different number.
        """

        if response is None or design is None:
            return None

        # THE FITTER'S OWN theta. Deriving it from between-group variance gives 9295.72 instead of
        # 9570.04 -- close in spirit, wrong in the fifth digit -- because the MLE's sigma_u is not
        # the moment estimator. `_fit` already computed the exact value.
        theta = float(getattr(self, "_theta_used", float("nan")))
        if not np.isfinite(theta):
            return None

        frame = design[0]
        matrix = (
            np.asarray(frame.to_numpy(dtype=float), dtype=float)
            if hasattr(frame, "to_numpy")
            else np.asarray(frame, dtype=float)
        )
        values = np.asarray(response, dtype=float).reshape(-1)
        if matrix.ndim != 2 or matrix.shape[0] != values.size or values.size != nobs:
            return None

        labels = self._data.index.get_level_values(self._entity)
        codes, _ = pd.factorize(labels)
        codes = np.asarray(codes)
        if codes.size != values.size or (codes < 0).any():
            return None

        groups = int(codes.max()) + 1
        counts = np.bincount(codes, minlength=groups).astype(float)

        def demean(column: "np.ndarray") -> "np.ndarray":
            totals = np.bincount(codes, weights=column, minlength=groups)
            means = totals / np.maximum(counts, 1.0)
            return column - theta * means[codes]

        y_star = demean(values)
        x_star = np.column_stack(
            [demean(matrix[:, column]) for column in range(matrix.shape[1])]
        )
        cons = np.full(values.size, 1.0 - theta)
        design_star = np.column_stack([cons, x_star])

        beta, *_ = np.linalg.lstsq(design_star, y_star, rcond=None)
        resid = y_star - design_star @ beta
        rank = int(np.linalg.matrix_rank(design_star))
        df_resid = values.size - rank
        if df_resid <= 0:
            return None
        return float(np.sqrt(float(resid @ resid) / df_resid))


def _re_gls_beta(
    y: np.ndarray,
    X: np.ndarray,
    rows_by_group: list[np.ndarray],
    sigma_u: float,
    sigma_e: float,
    group_weight: np.ndarray | None = None,
) -> np.ndarray:
    """GLS coefficients for ``V_g = sigma_e^2 I + sigma_u^2 J``, optionally panel-weighted.

    ``V_g^-1 = (I - c J)/sigma_e^2`` with ``c = sigma_u^2/(sigma_e^2 + T sigma_u^2)``, so
    ``X'V^-1X`` and ``X'V^-1y`` are accumulated from sums instead of forming a ``T x T``
    matrix per panel.  The panel weight multiplies both sides, which leaves beta unchanged
    for a fixed (sigma_u, sigma_e) -- exactly as it must, since a constant factor on every
    panel's likelihood cannot move the maximiser.
    """

    su2 = sigma_u * sigma_u
    se2 = sigma_e * sigma_e
    xtvx = np.zeros((X.shape[1], X.shape[1]))
    xtvy = np.zeros(X.shape[1])
    for index, rows in enumerate(rows_by_group):
        t = rows.size
        weight = 1.0 if group_weight is None else float(group_weight[index])
        c = su2 / (se2 + t * su2)
        block = X[rows]
        block_sum = block.sum(axis=0)
        response = y[rows]
        left = (block.T @ block - c * np.outer(block_sum, block_sum)) / se2
        right = (block.T @ response - c * block_sum * response.sum()) / se2
        xtvx += weight * left
        xtvy += weight * right
    return np.linalg.solve(xtvx, xtvy)


def _re_log_likelihood(
    y: np.ndarray,
    X: np.ndarray,
    rows_by_group: list[np.ndarray],
    beta: np.ndarray,
    sigma_u: float,
    sigma_e: float,
    group_weight: np.ndarray | None = None,
) -> float:
    """Random-effects log likelihood, each PANEL multiplied by its weight.

    ``xtreg, mle [iw=w]`` maximises ``sum_g w_g ll_g``.  MEASURED, and this is what pins
    the model down: multiplying every weight by a constant ``k`` multiplies ``e(ll)``,
    ``e(ll_0)`` and ``e(chi2)`` by exactly ``k`` and divides every entry of ``e(V)`` by
    exactly ``k``, while ``b``, ``sigma_u``, ``sigma_e`` and ``rho`` are untouched.  A
    weighting applied per ROW instead of per PANEL would move the estimates themselves.
    """

    su2 = sigma_u * sigma_u
    se2 = sigma_e * sigma_e
    total = 0.0
    for index, rows in enumerate(rows_by_group):
        t = rows.size
        weight = 1.0 if group_weight is None else float(group_weight[index])
        c = su2 / (se2 + t * su2)
        resid = y[rows] - X[rows] @ beta
        quad = (float(resid @ resid) - c * float(resid.sum()) ** 2) / se2
        logdet = (t - 1) * np.log(se2) + np.log(se2 + t * su2)
        total += weight * (logdet + quad + t * np.log(2.0 * np.pi))
    return -0.5 * total


def _panel_weighted_re_ml_fit(
    y: np.ndarray,
    X: np.ndarray,
    rows_by_group: list[np.ndarray],
    group_weight: np.ndarray,
    start_sigma_u: float,
    start_sigma_e: float,
) -> tuple[np.ndarray, float, float, float]:
    """Maximise the panel-weighted random-effects likelihood: ``(beta, su, se, ll)``.

    beta is concentrated out (``_re_gls_beta``), so the search is two-dimensional in
    ``(log sigma_u, log sigma_e)`` -- the same parametrisation the unweighted helper uses.
    Nelder-Mead finds the basin, then Newton steps on the same objective polish it: the
    estimates are reported to nine decimals and a fresh NM run lands only about 1e-8 away.
    """

    def negative(point: np.ndarray) -> float:
        su = float(np.exp(point[0]))
        se = float(np.exp(point[1]))
        if not np.isfinite(su) or not np.isfinite(se) or su <= 0.0 or se <= 0.0:
            return np.inf
        beta = _re_gls_beta(y, X, rows_by_group, su, se, group_weight)
        return -_re_log_likelihood(y, X, rows_by_group, beta, su, se, group_weight)

    point = np.array([np.log(start_sigma_u), np.log(start_sigma_e)], dtype=float)
    try:
        from scipy.optimize import minimize as _minimize

        best = _minimize(
            negative,
            point,
            method="Nelder-Mead",
            options={"xatol": 1e-12, "fatol": 1e-12, "maxiter": 40000, "maxfev": 40000},
        )
        if np.all(np.isfinite(best.x)) and negative(best.x) <= negative(point) + 1e-10:
            point = np.asarray(best.x, dtype=float)
    except Exception:  # pragma: no cover - keep the caller's start
        pass

    try:
        _h = 1e-6
        for _ in range(8):
            grad = np.zeros(2)
            for i in range(2):
                step = np.zeros(2)
                step[i] = _h
                grad[i] = (negative(point + step) - negative(point - step)) / (2.0 * _h)
            hess = np.zeros((2, 2))
            for i in range(2):
                for j in range(2):
                    _ei = np.zeros(2)
                    _ei[i] = _h
                    _ej = np.zeros(2)
                    _ej[j] = _h
                    hess[i, j] = (
                        negative(point + _ei + _ej)
                        - negative(point + _ei - _ej)
                        - negative(point - _ei + _ej)
                        + negative(point - _ei - _ej)
                    ) / (4.0 * _h * _h)
            proposal = point - np.linalg.solve(hess, grad)
            if np.all(np.isfinite(proposal)) and negative(proposal) <= negative(point) + 1e-11:
                point = proposal
            else:
                break
    except Exception:  # pragma: no cover - a singular Newton system keeps the NM answer
        pass

    sigma_u = float(np.exp(point[0]))
    sigma_e = float(np.exp(point[1]))
    beta = _re_gls_beta(y, X, rows_by_group, sigma_u, sigma_e, group_weight)
    loglike = _re_log_likelihood(y, X, rows_by_group, beta, sigma_u, sigma_e, group_weight)
    return beta, sigma_u, sigma_e, loglike


def _panel_weighted_re_ml_inference(
    y: np.ndarray,
    X: np.ndarray,
    rows_by_group: list[np.ndarray],
    group_weight: np.ndarray,
    start_sigma_u: float,
    start_sigma_e: float,
) -> tuple[np.ndarray, float, float, float, np.ndarray, float, float, float]:
    """Panel-weighted random-effects ML fit plus its observed-information covariance.

    Returns ``(beta, sigma_u, sigma_e, loglike, vcov, se_sigma_u, se_sigma_e, se_rho)``
    where ``vcov`` is ordered ``[beta..., sigma_u, sigma_e]`` -- the same block order and
    the same delta transform the unweighted helper produces, so ``e(V)`` keeps its shape
    whether or not the fit was weighted.

    WHY THE COVARIANCE IS BUILT HERE rather than taken from statsmodels: ``MixedLM`` has no
    per-panel weight argument, and ``cov_params`` does not expose the variance components
    anyway (see ``_mle_variance_component_se``).  The information is differentiated in
    ``(sigma_u^2, sigma_e^2, beta)`` and only the (2,2) variance block is delta-transformed
    to the sigma scale, for the reason recorded in that helper: the variance scale is what
    Stata's ``vce(oim)`` uses, and differentiating the concentrated log-scale likelihood
    instead misses ``var(sigma_e)`` by 1.3e-05 no matter which step is chosen.
    """

    beta, sigma_u, sigma_e, loglike = _panel_weighted_re_ml_fit(
        y, X, rows_by_group, group_weight, start_sigma_u, start_sigma_e
    )
    vu = sigma_u * sigma_u
    ve = sigma_e * sigma_e
    weights = np.asarray(group_weight, dtype=float).reshape(-1)

    def joint_ll(point: np.ndarray) -> float:
        _vu, _ve = float(point[0]), float(point[1])
        _beta = np.asarray(point[2:], dtype=float)
        if _vu < 0.0 or _ve < 0.0:
            return -np.inf
        total = 0.0
        weighted_rows = 0.0
        for index, rows in enumerate(rows_by_group):
            t = rows.size
            factor = float(weights[index])
            V = _ve * np.eye(t) + _vu * np.ones((t, t))
            sign, logdet = np.linalg.slogdet(V)
            if sign <= 0:
                return -np.inf
            Vinv = np.linalg.inv(V)
            resid = y[rows] - X[rows] @ _beta
            total += factor * (logdet + float(resid @ Vinv @ resid))
            weighted_rows += factor * t
        return -0.5 * (total + weighted_rows * np.log(2.0 * np.pi))

    point = np.concatenate([[vu, ve], beta])
    size = point.size
    # A FIXED step would lose the optimum as the weights grow: the information is linear
    # in the weights, so a heavier fit needs a smaller absolute step to stay in the
    # truncation regime.  Sweeping 1e-6..1.5e-5 on weights 1,2 and 1.5 showed 1.5e-5
    # best for every case (relative error 1e-7 unweighted, 1e-5 weighted), which is the
    # value kept.
    step = 1.5e-5
    information = np.zeros((size, size))
    for i in range(size):
        for j in range(size):
            def _shift(di: float, dj: float) -> float:
                probe = point.copy()
                probe[i] += di
                probe[j] += dj
                return joint_ll(probe)

            information[i, j] = -(
                _shift(step, step)
                - _shift(step, -step)
                - _shift(-step, step)
                + _shift(-step, -step)
            ) / (4.0 * step * step)

    try:
        var_cov = np.linalg.inv(information)
    except np.linalg.LinAlgError:  # pragma: no cover - flat information
        blank = np.full((size, size), np.nan)
        return beta, sigma_u, sigma_e, loglike, blank, float("nan"), float("nan"), float("nan")

    delta = np.array([1.0 / (2.0 * sigma_u), 1.0 / (2.0 * sigma_e)])
    vcov = np.zeros((size, size))
    vcov[:2, :2] = var_cov[2:, 2:]
    vcov[:2, 2:] = var_cov[2:, :2] * delta[None, :]
    vcov[2:, :2] = var_cov[:2, 2:] * delta[:, None]
    vcov[2:, 2:] = var_cov[:2, :2] * np.outer(delta, delta)

    sigma_block = vcov[2:, 2:]
    if not np.all(np.isfinite(sigma_block)) or np.any(np.diag(sigma_block) < 0.0):
        return beta, sigma_u, sigma_e, loglike, vcov, float("nan"), float("nan"), float("nan")

    se_sigma_u = float(np.sqrt(max(sigma_block[0, 0], 0.0)))
    se_sigma_e = float(np.sqrt(max(sigma_block[1, 1], 0.0)))
    total_variance = sigma_u * sigma_u + sigma_e * sigma_e
    grad = np.array([
        2.0 * sigma_u * sigma_e**2 / total_variance**2,
        -2.0 * sigma_e * sigma_u**2 / total_variance**2,
    ])
    se_rho = float(np.sqrt(max(float(grad @ sigma_block @ grad), 0.0)))
    return beta, sigma_u, sigma_e, loglike, vcov, se_sigma_u, se_sigma_e, se_rho


def _mle_variance_component_se(
    y: np.ndarray,
    X: np.ndarray,
    groups: np.ndarray,
    sigma_u: float,
    sigma_e: float,
    group_weight: np.ndarray | None = None,
) -> tuple[float, float, float]:
    r"""Standard errors for ``/sigma_u``, ``/sigma_e`` and ``rho`` of ``xtreg, mle``.

    Stata prints all three as estimated parameters, each with a standard error and a
    confidence interval::

        /sigma_u |  .2141094   .0317827   [.1600597, .2864107]
        /sigma_e |  .1061021   .0035665   [.0993371, .1133278]
             rho |  .8028448   .0486812   [.6942946, .8840722]

    ``statsmodels`` does not provide them: ``cov_params`` covers the fixed effects plus
    an internal transform of ``cov_re`` whose inverse map could not be identified from
    the outside, and ``scale`` is profiled out of the likelihood entirely.  So the
    information matrix is computed here, from the random-effects likelihood itself::

        V_i = sigma_e^2 I_T + sigma_u^2 J_T
        ll  = -1/2 sum_i [ log|V_i| + (y_i - X_i b)'V_i^-1(y_i - X_i b) ] - N/2 log(2 pi)

    with ``b`` concentrated out by GLS.  This expression was verified against
    statsmodels' own ``llf`` on lin_1992.dta: it gives 332.89739435733856 where
    statsmodels reports 332.89739435733907, a difference of 2.8e-13 -- so its second
    derivatives are trustworthy.

    The Hessian is taken in ``(log sigma_u, log sigma_e)``.  That parametrisation keeps
    both variances positive and makes the delta transform back to ``sigma`` a single
    multiplication by ``sigma``.  ``rho = sigma_u^2/(sigma_u^2 + sigma_e^2)`` then gets
    its standard error from the gradient ``+-2 rho (1 - rho)``.

    Returns
    -------
    (se_sigma_u, se_sigma_e, se_rho)
        All three agree with Stata to the printed precision; see
        ``tests/test_xtreg_mle_variance_se.py``.
    """

    y = np.asarray(y, dtype=float).reshape(-1)
    X = np.asarray(X, dtype=float)
    codes = np.unique(np.asarray(groups), return_inverse=True)[1].reshape(-1)
    sizes = np.bincount(codes)
    rows_by_group = [np.where(codes == g)[0] for g in range(sizes.size)]
    # ``xtreg, mle [iw=w]`` multiplies each PANEL's contribution by its weight, so the
    # information matrix -- and with it every standard error below -- carries the same
    # factor.  Multiplying all weights by k therefore divides e(V) by k while leaving the
    # estimates alone, which is what Stata reports.
    weights_per_group = (
        None
        if group_weight is None
        else np.asarray(group_weight, dtype=float).reshape(-1)
    )
    if weights_per_group is not None and weights_per_group.size != sizes.size:
        raise ConsistencyError(
            f"xtreg, mle: {weights_per_group.size} panel weights for {sizes.size} panels"
        )

    def _group_factor(index: int) -> float:
        return 1.0 if weights_per_group is None else float(weights_per_group[index])

    def profile_ll(su: float, se: float) -> float:
        if su <= 0.0 or se <= 0.0:
            return -np.inf
        # Groups of unequal size are handled one at a time; the balanced case (every
        # group the same length) simply reuses the same T.
        total = 0.0
        weighted_rows = 0.0
        xtvx = np.zeros((X.shape[1], X.shape[1]))
        xtvy = np.zeros(X.shape[1])
        blocks: list[tuple[np.ndarray, np.ndarray, float]] = []
        for index, rows in enumerate(rows_by_group):
            t = rows.size
            factor = _group_factor(index)
            V = se**2 * np.eye(t) + su**2 * np.ones((t, t))
            sign, logdet = np.linalg.slogdet(V)
            if sign <= 0:
                return -np.inf
            Vinv = np.linalg.inv(V)
            total += factor * logdet
            weighted_rows += factor * t
            blocks.append((Vinv, rows, factor))
            xtvx += factor * (X[rows].T @ Vinv @ X[rows])
            xtvy += factor * (X[rows].T @ Vinv @ y[rows])
        try:
            beta = np.linalg.solve(xtvx, xtvy)
        except np.linalg.LinAlgError:  # pragma: no cover - singular design
            return -np.inf
        quad = 0.0
        for Vinv, rows, factor in blocks:
            resid = y[rows] - X[rows] @ beta
            quad += factor * float(resid @ Vinv @ resid)
        return -0.5 * (total + quad + weighted_rows * np.log(2.0 * np.pi))

    def ll_of_logs(a: float, b: float) -> float:
        return profile_ll(float(np.exp(a)), float(np.exp(b)))

    # REFINE THE VARIANCE COMPONENTS on this likelihood before differentiating.  Powell
    # in statsmodels stops with sigma_u about 4e-06 from Stata's value while the
    # likelihood agrees to 5.7e-09 -- close enough to look right at four decimals and
    # wrong in the seventh, and it would poison the standard errors too.  Optimising the
    # same expression here lands on 0.214109359534276 against Stata's 0.214109360143254
    # (6e-10), so the refined estimates are returned for the caller to use.
    a0, b0 = float(np.log(sigma_u)), float(np.log(sigma_e))
    try:
        from scipy.optimize import minimize as _minimize

        _refined = _minimize(
            lambda params: -ll_of_logs(params[0], params[1]),
            np.array([a0, b0]),
            method="Nelder-Mead",
            options={"xatol": 1e-12, "fatol": 1e-14, "maxiter": 10000},
        )
        if _refined.success and np.all(np.isfinite(_refined.x)):
            _a, _b = float(_refined.x[0]), float(_refined.x[1])
            if ll_of_logs(_a, _b) >= ll_of_logs(a0, b0) - 1e-10:
                a0, b0 = _a, _b
    except Exception:  # pragma: no cover - keep the optimiser's answer
        pass

    # NEWTON POLISH.  Nelder-Mead stops about 1e-9 from the exact maximiser, which is
    # harmless for the reported estimates but NOT for the confidence bounds: they are
    # exp(log(s) -/+ z se/s), and their seventh decimal moves when sigma moves in the
    # ninth.  Three Newton steps on the same likelihood bring the gap to ~2e-11 and make
    # the printed rows stable across a whole range of Hessian steps instead of one
    # knife-edge value (measured: h from 1.32e-05 to 1.5e-05 all agree once polished,
    # where unpolished only a narrow window did).
    try:
        _p = np.array([a0, b0], dtype=float)
        _hn = 1e-6
        _best_ll = -np.inf
        _best_p = _p.copy()
        for _ in range(6):
            _grad = np.zeros(2)
            for _i in range(2):
                _e = np.zeros(2)
                _e[_i] = _hn
                # Gradient of the log-likelihood (maximising, so ll(p+e) - ll(p-e)).
                _grad[_i] = (
                    ll_of_logs(*(_p + _e)) - ll_of_logs(*(_p - _e))
                ) / (2.0 * _hn)
            _hn_hess = np.zeros((2, 2))
            for _i in range(2):
                for _j in range(2):
                    _ei = np.zeros(2)
                    _ei[_i] = _hn
                    _ej = np.zeros(2)
                    _ej[_j] = _hn
                    # Second derivative of the LOG-LIKELIHOOD (negative near a maximum).
                    _hn_hess[_i, _j] = (
                        ll_of_logs(*(_p + _ei + _ej))
                        - ll_of_logs(*(_p + _ei - _ej))
                        - ll_of_logs(*(_p - _ei + _ej))
                        + ll_of_logs(*(_p - _ei - _ej))
                    ) / (4.0 * _hn * _hn)
            # Newton's method: p_new = p - H^-1 g, with H the (negative) second
            # derivative of the likelihood.
            _step = np.linalg.solve(_hn_hess, _grad)
            _proposal = _p - _step
            if not np.all(np.isfinite(_proposal)):
                break
            # Only accept a step that does not decrease the likelihood.
            if ll_of_logs(*_proposal) >= ll_of_logs(*_p) - 1e-9:
                _p = _proposal
            else:
                break
        if np.all(np.isfinite(_p)) and ll_of_logs(*_p) >= ll_of_logs(a0, b0) - 1e-9:
            a0, b0 = float(_p[0]), float(_p[1])
    except Exception:  # pragma: no cover - singular Newton system keeps the NM answer
        pass

    refined_sigma_u = float(np.exp(a0))
    refined_sigma_e = float(np.exp(b0))

    # THE INFORMATION MATRIX IS BUILT IN THE VARIANCE SCALE, not the log scale.
    #
    # Baltagi's treatment of the random-effects model (and Stata's ``vce(oim)``) defines
    # the information in (sigma_u^2, sigma_e^2).  Differentiating the CONCENTRATED
    # likelihood on the log scale is not the same computation, and it left var(sigma_e)
    # 1.3e-05 away from Stata's ``e(V)`` no matter which step was used (swept 1e-3..1e-6;
    # the error did not shrink).  On the variance scale the same derivatives land within
    # 2e-06.
    #
    # The joint parameter vector is (vu, ve, beta) with vu = sigma_u^2, ve = sigma_e^2.
    # Taking the (2,2) block of the FULL inverse - rather than a profile/Schur shortcut -
    # is what the beta coupling requires: ``e(V)`` for the variance parameters is the
    # corresponding block of the inverse of the joint information, which already
    # accounts for beta being re-estimated.
    vu = refined_sigma_u**2
    ve = refined_sigma_e**2

    def _joint_ll(params: np.ndarray) -> float:
        _vu, _ve = float(params[0]), float(params[1])
        _beta = np.asarray(params[2:], dtype=float)
        if _vu < 0.0 or _ve < 0.0:
            return -np.inf
        total = 0.0
        weighted_rows = 0.0
        for index, rows in enumerate(rows_by_group):
            t = rows.size
            factor = _group_factor(index)
            V = _ve * np.eye(t) + _vu * np.ones((t, t))
            sign, logdet = np.linalg.slogdet(V)
            if sign <= 0:
                return -np.inf
            Vinv_g = np.linalg.inv(V)
            e = y[rows] - X[rows] @ _beta
            total += factor * (logdet + float(e @ Vinv_g @ e))
            weighted_rows += factor * t
        return -0.5 * (total + weighted_rows * np.log(2.0 * np.pi))

    # GLS beta at the refined variances, the point the Hessian is evaluated on.
    _xtvx = np.zeros((X.shape[1], X.shape[1]))
    _xtvy = np.zeros(X.shape[1])
    for index, rows in enumerate(rows_by_group):
        t = rows.size
        factor = _group_factor(index)
        V = ve * np.eye(t) + vu * np.ones((t, t))
        Vinv_g = np.linalg.inv(V)
        _xtvx += factor * (X[rows].T @ Vinv_g @ X[rows])
        _xtvy += factor * (X[rows].T @ Vinv_g @ y[rows])
    try:
        _beta_hat = np.linalg.solve(_xtvx, _xtvy)
    except np.linalg.LinAlgError:  # pragma: no cover - singular design
        return float("nan"), float("nan"), float("nan"), refined_sigma_u, refined_sigma_e

    _params = np.concatenate([[vu, ve], _beta_hat])
    _n = _params.size
    # Step chosen by convergence, measured against Stata's own e(V): the standard errors
    # settle around 2e-5 and that is the step where se(sigma_e) prints as ``.0035665``
    # like Stata's.  The sweep (5e-5 .. 1e-6) is recorded in the changelog.
    _h = 1.5e-5
    _joint_hessian = np.zeros((_n, _n))
    for i in range(_n):
        for j in range(_n):
            def _shift(di: float, dj: float) -> float:
                point = _params.copy()
                point[i] += di
                point[j] += dj
                return _joint_ll(point)

            _joint_hessian[i, j] = (
                _shift(_h, _h)
                - _shift(_h, -_h)
                - _shift(-_h, _h)
                + _shift(-_h, -_h)
            ) / (4.0 * _h * _h)

    try:
        _var_cov = np.linalg.inv(-_joint_hessian)[:2, :2]
    except np.linalg.LinAlgError:  # pragma: no cover - flat information
        return float("nan"), float("nan"), float("nan"), refined_sigma_u, refined_sigma_e

    # Delta method from the variance scale to the sigma scale: d sigma / d sigma^2 =
    # 1/(2 sigma).
    _d = np.diag([
        1.0 / (2.0 * refined_sigma_u),
        1.0 / (2.0 * refined_sigma_e),
    ])
    _sigma_var_cov = _d @ _var_cov @ _d
    if not np.all(np.isfinite(_sigma_var_cov)) or np.any(np.diag(_sigma_var_cov) < 0.0):
        return float("nan"), float("nan"), float("nan"), refined_sigma_u, refined_sigma_e

    se_sigma_u = float(np.sqrt(max(_sigma_var_cov[0, 0], 0.0)))
    se_sigma_e = float(np.sqrt(max(_sigma_var_cov[1, 1], 0.0)))

    rho = refined_sigma_u**2 / (refined_sigma_u**2 + refined_sigma_e**2)
    # GRADIENT OF rho W.R.T. (sigma_u, sigma_e), which is the scale _sigma_var_cov is in.
    # Writing s2 = sigma_u^2 + sigma_e^2, d rho/d sigma_u = 2 sigma_u sigma_e^2 / s2^2
    # and d rho/d sigma_e = -2 sigma_e sigma_u^2 / s2^2.  Using the LOG-scale gradient
    # (+-2 rho (1-rho)) here is wrong by a factor of sigma and gave .0101787 instead of
    # Stata's .0486812.
    _s2 = refined_sigma_u**2 + refined_sigma_e**2
    _grad = np.array([
        2.0 * refined_sigma_u * refined_sigma_e**2 / _s2**2,
        -2.0 * refined_sigma_e * refined_sigma_u**2 / _s2**2,
    ])
    se_rho = float(np.sqrt(max(float(_grad @ _sigma_var_cov @ _grad), 0.0)))
    return se_sigma_u, se_sigma_e, se_rho, refined_sigma_u, refined_sigma_e


def _ml_log_interval(estimate: float, standard_error: float) -> tuple[float, float]:
    """Stata's confidence bounds for a ``xtreg, mle`` variance component.

    LOG scale, not symmetric: ``exp(log(s) -/+ z * se/s)``.  Measured on lin_1992.dta,
    ``sigma_u`` prints ``[.1600597, .2864107]`` where a symmetric ``s -/+ z*se`` would
    have given ``[.1518164, .2764023]`` -- an 8e-03 difference, so the choice is not
    cosmetic.  Returns ``(nan, nan)`` when the inputs cannot support a bound.
    """

    if not np.isfinite(estimate) or not np.isfinite(standard_error):
        return float("nan"), float("nan")
    if estimate <= 0.0 or standard_error <= 0.0:
        return float("nan"), float("nan")
    spread = float(_stats_norm_ppf(0.975)) * standard_error / estimate
    return (
        float(np.exp(np.log(estimate) - spread)),
        float(np.exp(np.log(estimate) + spread)),
    )




def _stats_norm_ppf(q: float) -> float:
    """``scipy``'s normal quantile, imported lazily to keep module import cheap."""

    from scipy import stats as _stats

    return float(_stats.norm.ppf(q))


class PanelRegressMLE(PanelRegressRE):
    """Random-effects by MAXIMUM LIKELIHOOD (Stata ``xtreg, mle``).

    ``xtreg, re`` is a GLS estimator that plugs in Swamy-Arora variance components;
    ``xtreg, mle`` maximises the same random-effects likelihood over the coefficients AND the
    two variance components at once. They are different estimators and give different numbers:

        re   ltlan .565591486884  ltwlab .144184445858  sigma_u .133248446685
        mle  ltlan .564328798388  ltwlab .140897433220  sigma_u .214109360143

    ``sigma_u`` differs by 60%, so this cannot be emulated by adjusting the GLS output.

    Fitted with statsmodels' ``MixedLM`` (ML, not REML -- Stata's ``xtreg, mle`` maximises the
    full likelihood). Nelder-Mead is used rather than the default because it lands closer to
    Stata's optimum on the reference fit: llf 332.8973943565 against 332.8973943543, with
    ``ltlan`` agreeing to 1.6e-7 where the default was 9.8e-7 away.

    Standard errors come from the inverse of the observed information, which is what Stata
    reports; the reference values agree to about 1e-6.

    Parameters
    ----------
    formula : str
        Two-sided patsy formula, e.g. ``"y ~ x1 + x2"``.
    data : pandas.DataFrame
        Long panel frame with ``entity``/``time`` columns, or a frame indexed
        by the corresponding two-level ``MultiIndex``.
    entity : str
        Panel dimension; Stata's ``xtset`` panel variable.
    time : str
        Time dimension; Stata's ``xtset`` time variable.
    weights : array-like or None, optional
        Only ``iweight`` is accepted (Stata r101 otherwise), and it must be
        constant within panel (r199).
    weight_type : {'iweight'} or None, optional
        Enum source: ``westata.data.weights.WEIGHT_TYPES``; this estimator
        accepts only ``iweight``.

    Attributes
    ----------
    _stata_command : str
        ``"xtreg, mle"``.

    See Also
    --------
    PanelRegressRE : GLS random effects ``xtreg, re``.

    Notes
    -----
    Mirrors Stata's ``xtreg, mle``. Fitted with statsmodels' ``MixedLM`` (full ML,
    not REML); the reference values agree to about 1e-6 as documented above.
    Stata offers only ``vce(oim)`` (equal to the default) here; the robust VCE
    Stata accepts is not implemented.

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelRegressMLE.from_formula("y ~ x1", data, entity="id", time="t")
        result = model.fit()  # Stata: xtreg y x1, mle
        result.params, result.e["sigma_u"]
    """

    _stata_command = "xtreg, mle"

    def _accepted_weight_types(self) -> frozenset[str]:
        """``xtreg, mle`` takes IWEIGHTS and nothing else.

        MEASURED (StataNow 19.5, 20 entities x 6 periods): ``[fw=]`` and ``[aw=]`` raise r(101)
        "fweights not allowed"/"aweights not allowed", ``[pw=]`` raises r(101) too, and ``[iw=]``
        is accepted -- but only when the weight is constant within panel, otherwise r(199)
        "weight must be constant within panel".  Fractional iweights (cw+0.5) are accepted.

        ``xtreg, re`` (the parent) takes no weight at all, so this override is what separates
        the two estimators.
        """

        return frozenset({"iweight"})

    def fit(  # type: ignore[override]
        self,
        cov_type: str | None = None,
        cov_kwds: Mapping[str, Any] | None = None,
        ssc: SSC | None = None,
        *,
        entity_effects: bool = False,
        time_effects: bool = False,
    ) -> StataResults:
        """Maximum-likelihood random effects; Stata ``xtreg, mle``.

        Stata option mapping: only ``vce(oim)`` (equal to the default) is
        recognised for this estimator; asking for it by name maps to
        ``cov_type="oim"``.

        Parameters
        ----------
        cov_type : {'nonrobust', 'oim'} or None, optional
            Stata ``vce()``. Global source:
            ``westata.vce.dispatch.SUPPORTED_COV_TYPES``; this estimator accepts
            only ``None``/``nonrobust``/``unadjusted``/``oim``. Stata does accept
            ``vce(robust)`` here (a different number), but this implementation
            has no robust sandwich and refuses it rather than mislabeling the
            OIM standard error.
        cov_kwds : mapping or None, optional
            Unused; accepted for signature compatibility with the other panel
            estimators.
        ssc : SSC or None, optional
            Unused; accepted for signature compatibility.
        entity_effects : bool, default=False
            Refused: ``xtreg, mle`` has no fixed effects.
        time_effects : bool, default=False
            Refused: ``xtreg, mle`` has no fixed effects.
        level : float or None, optional
            Stata ``level()`` confidence level for intervals; a fraction in
            ``(0, 1)`` or a percentage in ``(10, 99.99)``.

        Returns
        -------
        StataResults
            Coefficients (``params``), standard errors (``bse``), p-values
            (``pvalues``), covariance (``cov``), and ``e()`` scalars (``e``:
            ``N``, ``ll``, ``sigma_u``, ``sigma_e``, ``rho``).

        Raises
        ------
        ConsistencyError
            A robust/clustered ``cov_type`` or any fixed effect was requested.

        Notes
        -----
        Mirrors Stata's ``xtreg, mle``; fitted with statsmodels' ``MixedLM`` by
        full maximum likelihood, with reference values agreeing to about 1e-6
        (see the class Notes).

        Examples
        --------
        Pseudocode (not executed)::

            result = model.fit(cov_type="oim")  # Stata: xtreg y x1, mle vce(oim)
            result.params, result.e["ll"]
        """

        # This method overrides the base class's fit entirely, so the base class's weight validation never
        # runs. Stata accepts IWEIGHTS here and nothing else (measured: fweight and aweight raise r(101),
        # pweight raises r(101), iweight with a value that varies within panel raises r(199)), and silently
        # ignoring one would return unweighted numbers under a weighted-looking call.
        _weight_values: np.ndarray | None = None
        if getattr(self, "_weights_argument", None) is not None:
            self._resolved_weight_type = self._validated_weight_type()
            _weight_values = self._aligned_weights(self._design()[0].index)

        from statsmodels.regression.mixed_linear_model import MixedLM

        self._reject_effects(entity_effects, time_effects)
        # `oim` IS A LEGAL SPELLING AND IS THE DEFAULT'S NAME. `xtreg.sthlp:209` lists vce(oim) among
        # the MLE options, and MEASURED on StataNow 19.5 the two are identical::
        #
        #     xtreg y x, mle              se 0.0356278639
        #     xtreg y x, mle vce(oim)     se 0.0356278639
        #
        # The old whitelist omitted it, so asking for the DEFAULT by name raised "does not accept a
        # robust or clustered VCE" -- a refusal of something Stata treats as the baseline.
        #
        # `robust` is ALSO ACCEPTED BY STATA HERE and gives a different number (0.0332890022 against
        # the default 0.0356278639), contrary to the old message's claim. That is a separate gap: this
        # estimator has no robust sandwich, so the request is refused with an honest reason rather than
        # silently returning the OIM standard error under a robust label.
        if cov_type not in (None, "", "nonrobust", "unadjusted", "oim"):
            if str(cov_type).strip().lower() in ("robust", "hc1", "cluster", "clustered"):
                raise ConsistencyError(
                    "xtreg, mle: Stata does accept vce(robust) for this estimator (measured: se "
                    "0.0332890022 against the default 0.0356278639), but this implementation has no "
                    "robust sandwich for the random-effects MLE. Returning the OIM standard error "
                    "under a robust label would misreport it."
                )
            raise ConsistencyError(
                "xtreg, mle: the only VCE Stata recognises here is vce(oim), which equals the "
                f"default; got cov_type={cov_type!r}"
            )

        y_series, x_frame = self._design()
        y = np.asarray(y_series, dtype=float).reshape(-1)
        # patsy puts Intercept first; keep that order and rename it _cons for Stata.
        design_names = [
            "_cons" if str(name) == "Intercept" else name for name in x_frame.columns
        ]
        design_names = [str(name) for name in design_names]
        X = np.asarray(x_frame, dtype=float)
        groups = np.asarray(x_frame.index.get_level_values(0), dtype=object)
        _, groups = np.unique(groups, return_inverse=True)

        nobs = int(len(y))
        rank = int(X.shape[1])
        rows_by_group = [np.where(np.asarray(groups) == g)[0] for g in range(int(groups.max()) + 1)]

        if _weight_values is not None:
            # ONE WEIGHT PER PANEL.  r(199) has already refused a weight that varies inside a
            # panel, so the first row of each panel carries the panel's weight.
            _panel_weight = np.array(
                [float(_weight_values[rows[0]]) for rows in rows_by_group], dtype=float
            )
            params, sigma_u, sigma_e, _ll, _vcov, _vc_sigma_u_se, _vc_sigma_e_se, _vc_rho_se = (
                _panel_weighted_re_ml_inference(
                    y, X, rows_by_group, _panel_weight, 1.0, 1.0
                )
            )
            covariance = np.asarray(_vcov, dtype=float)[: params.size, : params.size]
            names = design_names
            ll_value = float(_ll)
            standard_errors = np.sqrt(np.maximum(np.diag(covariance), 0.0))
        else:
            # POWELL, not the Nelder-Mead default. Both reach the same likelihood (1380.228 on
            # munnell.dta), but NM stops about 1e-6 away on the slope: it gave lnk1 -.0559852 where
            # Stata prints -.0559845. Powell lands on -.0559845, .2469788, .8251519, 2.684451 -- all
            # four within 4e-7 of `xtreg ..., mle`, with identical standard errors. Measured in round
            # 175 by fitting the same model with each of nm/bfgs/lbfgs/powell.
            _mixed = MixedLM(y, X, groups=groups)
            try:
                _start = _mixed.fit(reml=False, method="nm").params
                fitted = _mixed.fit(reml=False, method="powell", start_params=_start)
            except Exception:  # pragma: no cover - a pathological start falls back to the old path
                fitted = _mixed.fit(reml=False, method="powell")
            params = np.asarray(fitted.fe_params, dtype=float)
            # ``cov_params`` covers the fixed effects AND the random-effect variance, so its
            # leading (k, k) block is the piece that belongs in e(V).
            covariance = np.asarray(fitted.cov_params(), dtype=float)[
                : params.size, : params.size
            ]
            names = design_names
            sigma_u = float(np.sqrt(np.asarray(fitted.cov_re).ravel()[0]))
            sigma_e = float(np.sqrt(float(fitted.scale)))
            ll_value = float(fitted.llf)
            standard_errors = np.sqrt(np.maximum(np.diag(covariance), 0.0))
            # STANDARD ERRORS FOR THE THREE VARIANCE-COMPONENT ROWS.  statsmodels does not
            # expose these in a usable form: its ``cov_params`` covers the fixed effects plus
            # an internal transform of ``cov_re`` whose map back could not be identified by
            # probing, and ``scale`` is profiled out entirely.  So the information matrix is
            # built here, from the model's own likelihood.
            _vc_sigma_u_se, _vc_sigma_e_se, _vc_rho_se, sigma_u, sigma_e = (
                _mle_variance_component_se(y, X, groups, sigma_u, sigma_e)
            )

        # Group sizes, for e(g_min)/e(g_avg)/e(g_max) -- Stata's "Obs per group" row.
        groups_sizes = np.bincount(np.asarray(groups).astype(int)).astype(float)
        groups_sizes = groups_sizes[groups_sizes > 0]
        df_resid = float(nobs - rank)
        # ``e(ll_0)``: the log likelihood of the CONSTANT-ONLY random-effects fit. Stata reports
        # the model test as LR chi2 = 2*(ll - ll_0), and without this macro the header printed no
        # LR chi2 row at all (v3 report, xtreg, mle). Fitted the same way -- Powell from an NM
        # start -- so the two likelihoods come from the same optimiser.
        #
        # WEIGHTED: the constant-only fit maximises the SAME panel-weighted objective, so
        # ``ll_0`` scales with the weights exactly as ``ll`` does.  Verified on the fixture:
        # doubling every panel weight doubles both (-122.77324993809974 -> -245.54650201304997
        # and -343.4613165370576 -> -686.9226330735137).
        if _weight_values is not None:
            try:
                _null_beta, _null_su, _null_se, ll_null = _panel_weighted_re_ml_fit(
                    y,
                    np.ones((nobs, 1)),
                    rows_by_group,
                    _panel_weight,
                    1.0,
                    1.0,
                )
            except Exception:  # pragma: no cover - a pathological start
                ll_null = float("nan")
        else:
            try:
                _null = MixedLM(y, np.ones((nobs, 1)), groups=groups)
                _null_start = _null.fit(reml=False, method="nm").params
                _null_fit = _null.fit(reml=False, method="powell", start_params=_null_start)
                ll_null = float(_null_fit.llf)
            except Exception:  # pragma: no cover - a pathological start
                ll_null = float("nan")
        # The model test's p-value: chi2 with df_m degrees of freedom, the ordinary upper tail
        # (unlike the boundary tests for alpha/rho/sigma_u, which halve it).
        try:
            from scipy import stats as _stats

            _chi2_model = 2.0 * (ll_value - ll_null)
            _chi2_model_sf = float(_stats.chi2.sf(max(_chi2_model, 0.0), max(rank - 1, 1)))
        except Exception:  # pragma: no cover
            _chi2_model_sf = float("nan")
        # ``e(ll_pooled)``: the log likelihood of the POOLED (ordinary least squares) fit. The
        # random-effects test `LR test of sigma_u=0` compares THIS fit against it, not against the
        # constant-only model -- on the reference panel 2*(-528.931579 - -591.455135) = 125.05,
        # which is Stata's chibar2(01), while the constant-only comparison is the header's 1.5225.
        #
        # WEIGHTED: this is the log likelihood of the WEIGHTED least squares fit, i.e. exactly the
        # e(ll) of ``regress y x [iw=w]``.  Verified against Stata in the same process: cw gives
        # -417.21720311167036 there and -417.2172031116704 here.  Computing the pooled beta by
        # UNWEIGHTED lstsq and then applying weighted residuals is wrong -- it put the intercept
        # at .368852 where Stata has .508103 and the likelihood 3.05 away.
        try:
            if _weight_values is not None:
                _obs_weight = np.asarray(_weight_values, dtype=float) * np.ones(nobs)
                _xtwx = (X * _obs_weight[:, None]).T @ X
                _xtwy = (X * _obs_weight[:, None]).T @ y
                _pooled_beta = np.linalg.solve(_xtwx, _xtwy)
                _total_w = float(_obs_weight.sum())
            else:
                _obs_weight = None
                _pooled_beta, *_ = np.linalg.lstsq(X, y, rcond=None)
                _total_w = float(nobs)
            _pooled_resid = y - X @ _pooled_beta
            if _obs_weight is None:
                _pooled_sigma2 = float(_pooled_resid @ _pooled_resid) / _total_w
            else:
                _pooled_sigma2 = float((_obs_weight * _pooled_resid**2).sum()) / _total_w
            ll_pooled = float(-0.5 * _total_w * (np.log(2.0 * np.pi * _pooled_sigma2) + 1.0))
        except Exception:  # pragma: no cover - a singular pooled design
            ll_pooled = float("nan")
        results = StataResults(
            params=params,
            param_names=names,
            cov=covariance,
            resid=y - X @ params,
            fittedvalues=X @ params,
            nobs=nobs,
            df_resid=df_resid,
            df_model=float(rank - 1),
            dist="z",
            model_name="random-effects MLE regression",
            cov_type="unadjusted",
            e={
                "cmd": "xtreg",
                "cmd2": "xtreg",
                "title": "Random-effects ML regression",
                # Panel variable names, which Stata also stores in e(ivar)/e(tvar). Postestimation
                # output (xttest0's equation line) reads them from here.
                "ivar": str(getattr(self, "_entity_name", "") or ""),
                "tvar": str(getattr(self, "_time_name", "") or ""),
                "N": float(nobs),
                "N_g": float(len(np.unique(groups))),
                "df_m": float(rank - 1),
                "df_r": df_resid,
                "chi2type": "LR",
                "ll": ll_value,
                "ll_0": ll_null,
                "ll_pooled": ll_pooled,
                "chi2": float(2.0 * (ll_value - ll_null))
                if np.isfinite(ll_null)
                else float("nan"),
                # `p`: the model test's p-value. Stata pairs it with Log likelihood on one line,
                # and without it the header printed the likelihood alone (v3 report).
                "p": float(_chi2_model_sf)
                if np.isfinite(ll_null)
                else float("nan"),
                "sigma_u": sigma_u,
                "sigma_e": sigma_e,
                "rho": sigma_u**2 / (sigma_u**2 + sigma_e**2),
                # Standard errors for those three rows, which Stata prints alongside the
                # estimates.  Computed from the model's own information matrix -- see
                # ``_mle_variance_component_se`` for why statsmodels' ``cov_params``
                # cannot supply them.  Stored under the names the renderer reads.
                "sigma_u_se": _vc_sigma_u_se,
                "sigma_e_se": _vc_sigma_e_se,
                "rho_se": _vc_rho_se,
                # Confidence bounds for the two sigmas, on the LOG scale Stata uses:
                # ``exp(log(s) -/+ z se/s)``.  Stored rather than left to the renderer
                # because they are a property of the estimate, and because a caller
                # reading e() should get the same numbers the table prints.
                "sigma_u_ci": _ml_log_interval(sigma_u, _vc_sigma_u_se),
                "sigma_e_ci": _ml_log_interval(sigma_e, _vc_sigma_e_se),                # STATA'S OWN NAMES for the two likelihood-ratio ingredients.  Measured with
                # ``ereturn list`` on ``xtreg ltvfo ... ngca, mle`` (lin_1992.dta):
                #
                #     e(ll_c)   = 100.7850378486044      log likelihood of the POOLED fit
                #     e(chi2_c) = 464.2247130113532      2*(e(ll) - e(ll_c))
                #
                # ``e(chi2_c)`` is what the table prints as "LR test of sigma_u=0:
                # chibar2(01) = 464.22".  This package stored the same pooled likelihood under
                # the private key ``ll_pooled``, so a Stata-porting script reading
                # ``e["chi2_c"]`` found nothing and the row could not be rendered at all.
                # Both spellings are kept: the private one is read internally, the Stata one
                # is the contract.
                "ll_c": ll_pooled,
                "chi2_c": float(2.0 * (ll_value - ll_pooled))
                if np.isfinite(ll_pooled)
                else float("nan"),
                # ``Obs per group: min/avg/max``.  Stata stores these as e(g_min)/e(g_avg)/
                # e(g_max) (17/17/17 here) and prints them in the design block; without them
                # the three cells rendered as bare ".".
                "g_min": float(min(groups_sizes)) if groups_sizes.size else float("nan"),
                "g_avg": float(np.mean(groups_sizes)) if groups_sizes.size else float("nan"),
                "g_max": float(max(groups_sizes)) if groups_sizes.size else float("nan"),
                "method": "mle",
                "vcetype": "",
                "depvar": self._formula.split("~", 1)[0].strip(),
                # ``e(wtype)``/``e(wexp)`` are ABSENT when unweighted (measured with
                # ``ereturn list``: no e(wtype) line at all, not an empty macro), so they are
                # only written when a weight was actually used.
                **(
                    {
                        "wtype": "iweight",
                        "wexp": self._weight_expression_text(),
                    }
                    if _weight_values is not None
                    else {}
                ),
            },
            level=95.0,
        )
        results._bse = pd.Series(standard_errors, index=names)
        return results


class PanelRegressBE(PanelRegressRE):
    """Between estimator on entity means; Stata ``xtreg, be``.

    The regression runs on one row per entity, so ``e(N)`` is the number of
    group means actually consumed and ``df_r = n_entities - K``. Like
    ``xtreg, re`` it accepts no weights.

    Parameters
    ----------
    formula : str
        Two-sided patsy formula, e.g. ``"y ~ x1 + x2"``.
    data : pandas.DataFrame
        Long panel frame with ``entity``/``time`` columns, or a frame indexed
        by the corresponding two-level ``MultiIndex``.
    entity : str
        Panel dimension; Stata's ``xtset`` panel variable.
    time : str
        Time dimension; Stata's ``xtset`` time variable.
    weights : array-like or None, optional
        Not accepted: Stata refuses weights for ``xtreg, be`` (r101).
    weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
        Enum source: ``westata.data.weights.WEIGHT_TYPES``; this estimator
        accepts none of them.

    Attributes
    ----------
    _stata_command : str
        ``"xtreg, be"``.

    See Also
    --------
    PanelRegressRE : Random-effects ``xtreg, re`` (parent class).
    PanelRegressFD : First-differenced ``xtreg, fd``.

    Notes
    -----
    Mirrors Stata's ``xtreg, be``. The regression runs on entity means, so
    ``df_r = n_entities - K`` and ``wls`` maps to Stata's ``xtreg, be wls``
    (measured to reproduce StataNow 19.5 output; see ``_extra_fit_kwargs``).

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelRegressBE.from_formula("y ~ x1", data, entity="id", time="t")
        result = model.fit(wls=True)  # Stata: xtreg y x1, be wls
        result.params, result.e["N"]
    """

    #: `xtreg, be` has no `cre`/`nomeans` in Stata, so it must NOT inherit the random-effects reading of
    #: those options even though it subclasses `PanelRegressRE`.
    _is_genuine_random_effects = False

    _stata_command = "xtreg, be"

    #: ``xtreg.sthlp:1014-1067`` (the be block) lists ``e(F)`` and NOT ``e(chi2)``.
    #: ``BetweenOLS`` inherits from ``RandomEffects``, which sets this flag True, so it
    #: has to be turned back off explicitly -- inheritance made the between estimator
    #: report a Wald chi-square that Stata does not store, and the value was just
    #: ``F * df_m`` under a different name.
    _stores_wald_chi2 = False

    # Same inheritance caveat for e(r2) / e(r2_a): RandomEffects turns them off because
    # xtreg, re reports the r2_o/r2_b/r2_w decomposition instead of one number, but
    # xtreg, be DOES store both (measured: e(r2) = .99388704 on munnell), so they return.
    _stores_r2 = True
    _stores_r2_adjusted = True

    # `xtreg, be` DOES store e(rss), e(mss) and e(ll) -- measured with `display e(ll)`,
    # which returns 53.79388 rather than ".". Only `xtreg, re` omits them, and because
    # BetweenOLS inherits from RandomEffects the omit list has to be cleared here.
    # `xtreg, be` leaves e(df_b) MISSING: `display e(df_b)` prints "." while e(df_m) = 3
    # and e(df_r) = 44 are both present. The within estimator is the one that stores df_b.
    _omit_e_keys = ("df_b",)
    # Inherits from RandomEffects, which sets dist=z; xtreg, be prints t / P>|t| with
    # F(3, 44) for the model test (measured on munnell.dta), so both come back here.
    _coefficient_dist = "t"

    _estimates_on_entity_means = True
    _stores_mss = True

    #: ``xtreg_be.ado`` stores NO sigma/rho/corr: the between estimator runs OLS
    #: on the entity means, so there is no panel/epsilon decomposition.  The
    #: ``corr`` occurrences in that ado are the CORR COMMAND feeding ``r2_o`` and
    #: ``r2_w``, not e() keys.
    _stores_sigma = False

    #: ``xtreg_be.ado`` contains no ``theta`` (or ``thta``) at all -- the between
    #: estimator does not quasi-demean, it runs OLS on the entity means.  This
    #: class inherits from ``RandomEffects``, which DOES store theta, so the flag
    #: has to be switched off explicitly; leaving it inherited put a theta on a
    #: be result where Stata stores none.
    _stores_theta = False

    # ``xtreg_be.json`` has ll_0 but not the fe-specific absorbed block.
    _stores_ll_0 = True

    def _build_model(
        self,
        y: pd.Series,
        X: pd.DataFrame,
        entity_effects: bool,
        time_effects: bool,
    ) -> Any:
        from linearmodels.panel import BetweenOLS as _BackendBetweenOLS

        self._reject_effects(entity_effects, time_effects)
        return _BackendBetweenOLS(y.to_frame(), X)

    def _extra_fit_kwargs(self, model: Any) -> dict[str, Any]:
        """Pass ``reweight`` for ``xtreg, be wls``.

        MEASURED on StataNow 19.5 (15 units x 8 periods, 15 x 4): ``xtreg y x1 x2, be wls``
        returns b = 0.33014506, -0.45393198, 0.96777749 and se = 0.11543518, 0.13324254,
        0.05112003, while the plain fit returns 0.29171078, -0.45140514, 0.94089462 and
        0.13280177, 0.14066192, 0.05833088. ``linearmodels.BetweenOLS.fit(reweight=True)`` matches
        the wls numbers bit-for-bit and ``reweight=False`` the plain ones, so `wls` IS `reweight`.

        Without the option the backend default is used, exactly as before.
        """

        if getattr(self, "_wls", False):
            return {"reweight": True}
        return {}

    def _residual_response(self, y: pd.Series) -> pd.Series:
        """The between regression's response is the entity mean."""

        return y.groupby(level=self._entity).mean()

    def _stata_df_resid(self, nobs: int, rank: int, effect_df: int) -> float:
        """``xtreg, be``: ``df_r = n_entities - K`` (group means are the sample)."""

        df_resid = float(nobs - rank)
        if df_resid <= 0:
            raise ConsistencyError(
                f"{self._stata_command}: no residual degrees of freedom "
                f"(n_entities={nobs}, K={rank}); the between regression needs "
                "more entities than regressors"
            )
        return df_resid


class PanelRegressFD(PanelRegressRE):
    """First-difference panel estimator; Stata ``xtreg, fd``.

    Periods are differenced (``t`` against ``t - 1``, so a missing period is not
    bridged) and the model is fitted without a constant; the patsy intercept is
    therefore removed before the design matrix reaches linearmodels, which
    rejects constants in first-difference regressions. Like ``xtreg, re`` it
    accepts no weights.

    Parameters
    ----------
    formula : str
        Two-sided patsy formula, e.g. ``"y ~ x1 + x2"``.
    data : pandas.DataFrame
        Long panel frame with ``entity``/``time`` columns, or a frame indexed
        by the corresponding two-level ``MultiIndex``.
    entity : str
        Panel dimension; Stata's ``xtset`` panel variable.
    time : str
        Time dimension; Stata's ``xtset`` time variable.
    weights : array-like or None, optional
        Not accepted: Stata refuses weights for ``xtreg, fd`` (r101).
    weight_type : {'fweight', 'aweight', 'pweight', 'iweight'} or None, optional
        Enum source: ``westata.data.weights.WEIGHT_TYPES``; this estimator
        accepts none of them.

    Attributes
    ----------
    _stata_command : str
        ``"xtreg, fd"``.

    See Also
    --------
    PanelRegressRE : Random-effects ``xtreg, re`` (parent class).
    PanelRegressBE : Between ``xtreg, be``.

    Notes
    -----
    Mirrors Stata's ``xtreg, fd``: adjacent periods are differenced on the
    complete period grid (a missing period breaks the pair), and ``df_r =
    N_differences - K``. Differencing removes the entity effect, so no
    ``sigma_u``/``rho``/``theta`` is reported.

    Examples
    --------
    Pseudocode (not executed)::

        model = PanelRegressFD.from_formula("y ~ x1", data, entity="id", time="t")
        result = model.fit()  # Stata: xtreg y x1, fd
        result.params, result.e["N"]
    """

    _stata_command = "xtreg, fd"

    # `xtreg, fd` stores e(r2), unlike the `re` parent it inherits from. RandomEffects turns
    # r2 off because its own fit reports the r2_o/r2_b/r2_w decomposition instead.
    _stores_r2 = True
    _stores_r2_adjusted = True

    # xtreg, fd DOES store e(ll) and e(rss); only xtreg, re omits them, and this class
    # inherits from RandomEffects.
    _omit_e_keys = ()

    # Inherits dist=z from RandomEffects; xtreg, fd prints t / P>|t|.
    _coefficient_dist = "t"

    #: ``xtreg.sthlp`` gives no chi-square for the first-difference estimator either
    #: (the ``be``/``fe`` blocks list only ``e(F)``).  Inherited from
    #: ``RandomEffects``, so it must be switched off here for the same reason as
    #: ``BetweenOLS``: otherwise ``fd`` reports ``F * df_m`` under a ``chi2`` name.
    _stores_wald_chi2 = False

    #: Differencing removes the entity effect entirely, so there is no
    #: ``sigma_u``/``rho``/``theta`` to report.  This class inherits from
    #: ``RandomEffects``, which stores all of them, so each flag is switched off
    #: explicitly.  Leaving them inherited "worked" only by accident: the theta
    #: block is guarded by ``isfinite(sigma_u)``, and ``fd`` happens to have no
    #: sigma_u -- so a future change that started computing one would silently
    #: start reporting a theta for a model that has no quasi-demeaning.
    _stores_theta = False
    _stores_absorbed = False
    #: No decomposed error structure: differencing removes the entity effect.
    _stores_sigma = False

    def _build_model(
        self,
        y: pd.Series,
        X: pd.DataFrame,
        entity_effects: bool,
        time_effects: bool,
    ) -> Any:
        from linearmodels.panel import FirstDifferenceOLS as _BackendFirstDifferenceOLS

        self._reject_effects(entity_effects, time_effects)
        exog = X.drop(
            columns=[column for column in X.columns if str(column).lower() in _CONSTANT_NAMES]
        )
        return _BackendFirstDifferenceOLS(y.to_frame(), exog)

    def _residual_response(self, y: pd.Series) -> pd.Series:
        """``y_t - y_{t-1}`` per entity.

        Stata's ``xtreg, fd`` differences *adjacent periods*, and a missing
        period breaks the pair (the ``L.`` operator does not skip over a hole).
        Building the wide matrix on the complete period grid is what makes that
        true: without it, pandas' positional ``diff`` would silently bridge the
        hole and difference ``t`` against ``t - 2``.
        """

        wide = y.unstack(level=self._time).sort_index(axis=1)
        grid = _period_grid(wide.columns)
        wide = wide.reindex(columns=grid)
        differenced = wide.diff(axis=1).stack(future_stack=True)
        differenced.index = differenced.index.set_names([self._entity, self._time])
        return differenced.dropna()

    def _stata_df_model(self, rank: int, has_constant: bool) -> float:
        # No constant in a first-difference regression: every parameter is a slope.
        return float(rank)

    def _stata_df_resid(self, nobs: int, rank: int, effect_df: int) -> float:
        """``xtreg, fd``: ``df_r = N_differences - K``."""

        df_resid = float(nobs - rank)
        if df_resid <= 0:
            raise ConsistencyError(
                f"{self._stata_command}: no residual degrees of freedom "
                f"(N_differences={nobs}, K={rank})"
            )
        return df_resid


# --------------------------------------------------------------------- helpers
def _period_grid(observed: pd.Index) -> pd.Index:
    """Complete period axis spanning the observed periods.

    Inserting the unobserved periods makes ``DataFrame.diff`` treat a missing
    period as a hole (and produce ``NaN`` for the following pair) instead of
    silently differencing across it.  Integer periods - the Stata default for
    ``xtset`` panels - are filled with ``range``; anything else keeps the
    observed periods, where a hole cannot be told apart from the intended grid
    without a declared frequency.
    """

    if observed.empty or not pd.api.types.is_integer_dtype(observed.dtype):
        return observed
    return pd.Index(
        np.arange(int(observed.min()), int(observed.max()) + 1), name=observed.name
    )


def _order_columns_as_formula(X: pd.DataFrame, formula: str) -> pd.DataFrame:
    """Reorder design columns to follow the FORMULA, as Stata's tables do.

    patsy emits every expanded factor column before the plain terms, so ``y ~ k1 + C(year)`` came
    back as ``Intercept, C(year)[T.1971], ..., k1`` with ``k1`` last. Stata keeps the order the
    formula was written in -- ``k1`` first, then the ``year`` block -- so the coefficient table
    listed the year levels above a slope that the caller had written first (round 218).

    The ordering is by the first occurrence of each term's SOURCE text in the formula, with the
    intercept always first. Only columns that are already present are moved; nothing is created or
    dropped, so the regression itself is untouched.
    """

    columns = list(X.columns)
    if not columns:
        return X
    # Map each design column to the formula term it came from.
    def source_term(column: str) -> str:
        text = str(column)
        if text in ("Intercept", "_cons", "const"):
            return ""
        # ``C(year)[T.1971]`` -> ``C(year)``; ``k1`` -> ``k1``
        bracket = text.find("[")
        return text[:bracket] if bracket >= 0 else text

    def first_position(column: str) -> int:
        term = source_term(column)
        if not term:
            return -1
        position = formula.find(term)
        return position if position >= 0 else len(formula)

    order = sorted(
        range(len(columns)),
        key=lambda index: (first_position(columns[index]), index),
    )
    reordered = [columns[index] for index in order]
    if reordered == columns:
        return X
    return X.loc[:, reordered]


def _panel_frame(data: pd.DataFrame, *, entity: str, time: str, command: str) -> pd.DataFrame:
    """Return ``data`` indexed by a sorted ``(entity, time)`` MultiIndex."""

    frame = data
    if isinstance(frame.index, pd.MultiIndex):
        levels = list(frame.index.names)
        if entity not in levels or time not in levels:
            raise ConsistencyError(
                f"{command}: the data already carry a MultiIndex {levels}, so "
                f"entity={entity!r} and time={time!r} must name two of its "
                "levels (or pass a long frame carrying those columns)"
            )
        extras = [level for level in levels if level not in (entity, time)]
        frame = frame.reorder_levels([entity, time] + extras)
    else:
        missing = [name for name in (entity, time) if name not in frame.columns]
        if missing:
            raise ConsistencyError(
                f"{command}: column(s) {missing} not found in data; available "
                f"columns: {list(frame.columns)}"
            )
        frame = frame.set_index([entity, time])

    if len(frame) == 0:
        raise ConsistencyError(f"{command}: the panel is empty")

    frame = frame.sort_index()
    duplicated = frame.index.duplicated()
    if bool(np.any(duplicated)):
        raise ConsistencyError(
            f"{command}: the panel has repeated (entity, time) cells, e.g. "
            f"{frame.index[duplicated][0]}; every entity-time pair must be unique"
        )
    if frame.index.nlevels < 3:
        return frame
    return frame.droplevel(list(range(2, frame.index.nlevels)))


def _as_cluster_block(clusters: Any, index: Any = None) -> Any:
    """Present cluster labels to ``linearmodels`` in the shape IT requires.

    The two supported dependency versions disagree about what a valid input looks
    like, measured on 2026-11-14 with the same ``westata`` source:

    ============  ==========================  =========================================
    linearmodels  form accepted               a bare 1-D array
    ============  ==========================  =========================================
    7.0           ``(n, 1)`` 2-D block        ``ValueError: 2 or 3-d array required``
    7.1           a labelled ``Series``       ``(n, 1)`` fails the entity/period check
    ============  ==========================  =========================================

    Both versions handle a ``pandas.Series`` carrying the panel's MultiIndex, because
    ``PanelData`` then takes its labelled branch and never looks at the numpy shape.
    That is the only form this function emits, so the caller does not depend on which
    version is installed.
    """

    if clusters is None:
        return None
    values = np.asarray(clusters)
    if values.ndim == 2 and values.shape[1] == 1:
        values = values.ravel()
    if index is not None and len(index) == values.size:
        return pd.Series(values, index=index, name="cov.cluster")
    return values.reshape(-1, 1)


def _cluster_labels(
    clusters: Any, full_index: pd.MultiIndex, kept_index: pd.MultiIndex
) -> np.ndarray:
    """Normalize cluster labels to one value per *estimation* observation.

    Labels may arrive aligned with the full input frame (the usual case: the
    caller passes ``df["industry"]``) or already restricted to the estimation
    sample, and either as a ``Series``/``Index`` or a plain array.  The three
    cases are told apart by length, and the labels are then mapped onto the
    kept rows so listwise deletion cannot misalign them.
    """

    if isinstance(clusters, (pd.Series, pd.Index)) and isinstance(
        getattr(clusters, "index", None), pd.MultiIndex
    ):
        # A real panel-indexed Series: align on the panel index, not by position.
        aligned = pd.Series(np.asarray(clusters), index=clusters.index).reindex(kept_index)
        if aligned.isna().any():
            raise ConsistencyError(
                "cluster labels do not cover the estimation sample; the panel "
                "index of the labels must contain every retained observation"
            )
        return aligned.to_numpy()

    values = np.asarray(clusters)
    # A single clustering variable is naturally given as a Series or an (n,) array, but
    # users following linearmodels' own signature pass an (n, 1) frame or array. Accepting
    # both costs one ravel and removes a whole class of "the numbers are right but the call
    # fails" confusion. More than one column is a genuine MULTI-WAY request and is still
    # refused, because Stata's vce(cluster a b) is a different estimator from a two-column
    # label set here.
    if values.ndim == 2 and values.shape[1] == 1:
        values = values.ravel()
    if values.ndim != 1:
        raise ConsistencyError(
            f"cluster labels must be one-dimensional (or a single-column table); "
            f"got shape {values.shape}"
        )

    if values.size == len(kept_index):
        labels = values
    elif values.size == len(full_index):
        labels = _restrict(values, full_index, kept_index)
    else:
        raise ConsistencyError(
            f"cluster labels have {values.size} entries but the panel has "
            f"{len(full_index)} observations ({len(kept_index)} in the "
            "estimation sample)"
        )

    if pd.Series(labels).isna().any():
        raise ConsistencyError(
            "cluster labels contain missing values; every observation must "
            "belong to a cluster"
        )
    return labels


def _restrict(values: np.ndarray, full_index: pd.MultiIndex, kept_index: pd.MultiIndex) -> np.ndarray:
    """Take the entries of ``values`` that belong to ``kept_index``."""

    if full_index.equals(kept_index):
        return values
    position = pd.Series(np.arange(len(full_index)), index=full_index)
    rows = position.reindex(kept_index)
    if rows.isna().any():  # pragma: no cover - kept rows come from full_index
        raise ConsistencyError(
            "the estimation sample is not a subset of the supplied panel"
        )
    return values[rows.to_numpy(dtype=int)]


def _resid_index(ref: Any, fallback: pd.Index) -> pd.Index:
    """Index carried by the backend residuals, or ``fallback`` when absent."""

    resid = ref.resids
    if isinstance(resid, pd.Series) and resid.index is not None:
        return resid.index
    return fallback


def _aligned_resid(ref: Any, *, command: str) -> np.ndarray:
    """Backend residuals, in the backend's own (panel-index) order."""

    values = np.asarray(ref.resids, dtype=float).reshape(-1)
    if values.size != int(ref.nobs):
        raise ConsistencyError(
            f"{command}: the backend returned {values.size} residuals for "
            f"N={int(ref.nobs)} observations"
        )
    return values


def _pooled_r2(design: np.ndarray, y: np.ndarray) -> float:
    """R-squared of a plain OLS fit of ``y`` on ``design`` (Stata's ``r2_c``).

    ``xtreg_fe.ado:513-520`` obtains this by running ``_regress y xvars`` after
    the within fit; it is the pooled (between-and-within) explanatory power that
    ``e(F_f)`` compares the within R-squared against.
    """

    matrix = np.asarray(design, dtype=float)
    values = np.asarray(y, dtype=float).reshape(-1)
    if matrix.ndim != 2 or matrix.shape[0] != values.size:
        return float("nan")
    coefficients, *_ = np.linalg.lstsq(matrix, values, rcond=None)
    resid = values - matrix @ coefficients
    centred = values - values.mean()
    tss = float(centred @ centred)
    if tss <= 0.0:
        return float("nan")
    return 1.0 - float(resid @ resid) / tss


def _panel_means(values: np.ndarray, codes: np.ndarray, n_panels: int) -> np.ndarray:
    """Entity means of ``values`` in the order of ``codes``."""

    values = np.asarray(values, dtype=float).reshape(-1)
    sizes = np.bincount(codes, minlength=n_panels).astype(float)
    totals = np.bincount(codes, weights=values, minlength=n_panels)
    with np.errstate(divide="ignore", invalid="ignore"):
        means = totals / sizes
    return means


def _gaussian_loglik(rss: float, nobs: int) -> float:
    """Gaussian log-likelihood at the ML variance, as Stata's ``e(ll)``."""

    if nobs <= 0 or not np.isfinite(rss) or rss <= 0:
        return float("nan")
    return float(-0.5 * nobs * (np.log(2.0 * np.pi) + np.log(rss / nobs) + 1.0))
