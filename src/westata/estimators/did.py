"""Two-way fixed-effects difference-in-differences (Stata ``didregress``).

``didregress`` -- and its panel spelling ``xtdidregress`` -- estimates the
average treatment effect on the treated from

.. math::

    y_{it} = \\alpha_i + \\lambda_t + \\beta D_{it} + x_{it}'\\gamma
             + \\varepsilon_{it}

where ``group()`` names the unit (:math:`\\alpha_i`), ``time()`` names the
period (:math:`\\lambda_t`) and :math:`D_{it}` is the treatment indicator.  The
reported ``ATET`` is :math:`\\hat\\beta`; the default covariance clusters on the
``group()`` variable, exactly like Stata.

The model is estimated by :class:`~westata.estimators.hdfe.FEOLS`, i.e. on the
within-transformed data with PyFixest owning the alternating projections, the
``(N-1)/(N-K)``/``G/(G-1)`` factors and the clustered sandwich.  This module
only owns the Stata mapping: the ``(y x1) (treated)`` argument block, the
collinearity policy, the degrees-of-freedom convention below and the ``e()``
payload.

Absorbed, not dummied out
-------------------------
No unit or period indicator ever enters the design: the estimator works on
``y - alpha_i - lambda_t``.  ``results.design_matrix`` exposes that transformed
design (one column per reported regressor), so the absorption is inspectable
rather than merely promised.  Because the transform is Frisch-Waugh-Lovell the
ATET equals the coefficient from the explicit dummy-variable regression, which
``tests/test_did.py`` verifies against ``statsmodels``.

Why the two spellings differ in their *standard errors*
-------------------------------------------------------
Both commands print the same ATET, but the P11 fixture records different
clustered standard errors -- ``.0590465`` for ``didregress`` and ``.055228`` for
``xtdidregress`` on identical data.  That is not sampling variation, it is
Stata's degrees-of-freedom convention:

* ``didregress`` treats the data as *repeated cross-sectional*, so the
  ``group()`` dummies are ordinary regressors and every absorbed fixed-effect
  parameter counts in ``(N-1)/(N-K)``: ``K = 209`` on the fixture
  (1 constant + 1 treatment + 1 covariate + 199 unit + 7 period).
* ``xtdidregress`` knows the unit effect is *nested in the cluster variable*
  (``group()`` is the panel id), so the unit effect adds nothing to ``K`` and
  only the period effects count: ``K = 10``.

The variance therefore differs by exactly
:math:`\\sqrt{(N-K_{rcs})/(N-K_{panel})} = \\sqrt{1391/1590} = .93530`, which
turns ``.0590465`` into ``.055228`` -- both reproduced to every digit Stata
displays.  This one degrees-of-freedom switch (PyFixest's
``ssc(k_fixef=...)``) is the *only* difference between the two classes, which
is why :class:`Xtdidregress` subclasses :class:`Didregress`: they cannot drift
apart.

Conformance (fixture ``stata_fixtures/p11_did.txt``, StataNow 19.5)
-------------------------------------------------------------------
200 units x 8 periods, half the units treated from period 4; 1600
observations, 200 clusters; DGP effect 1.2.

==================================  ==========  ==============  ==================
command                              ATET        Stata ``se``    westata ``se``
==================================  ==========  ==============  ==================
``didregress (y x1) (treated)``      1.18613     .0590465        .05904651458904
``xtdidregress (y x1) (treated)``    1.18613     .055228         .05522799411606
==================================  ==========  ==============  ==================

The collinearity trap
---------------------
A *time-invariant* treatment indicator is the unit fixed effect itself: after
absorption its column is identically zero, so nothing identifies :math:`\\beta`.
Stata refuses it with ``r(198) "treatment variable omitted because of
collinearity"`` and westata raises
:class:`~westata.errors.ConsistencyError` with the same diagnosis instead of
reporting whatever the solver leaves in the dropped column.  The check runs
before estimation (no within-group variation at all) and after it (a treatment
that survives the first check but is collinear with the period effects, e.g. a
pure ``post`` dummy that shifts every unit at once).

What is Stata output and what is a westata addition
---------------------------------------------------
Stata's ``didregress`` prints only the ATET row: no R-squared, F statistic or
root MSE block.  ``e(r2)``, ``e(r2_a)``, ``e(rmse)``, ``e(F)`` and ``e(ll)``
are therefore *westata additions* carried over from the underlying
fixed-effects regression -- meaningful, but not Stata-verified.  Likewise
``e(df_m)`` is westata's convention (the number of reported coefficients: the
ATET plus the controls) because Stata publishes no ``e(df_m)`` for this
command.  Everything the fixture does display -- ATET, its clustered standard
error, the t statistic, ``e(N)``, ``e(df_r)`` and ``e(N_clust)`` -- is
reproduced.

Repeated cross-sections and covariate inference
-----------------------------------------------
The fixture command is ``didregress (y x1) (treated)``, and Stata's first
parenthesised block is "dependent variable followed by covariates".  Pass that
block verbatim::

    Didregress.from_formula("y x1", "treated", data, group="unit", time="period")

**A bare ``"y"`` means no covariates**, exactly as it does in Stata: the
``(y)`` block names only the dependent variable.  This is the reversed default
of an earlier version, which *inferred* every other time-varying numeric column
as a covariate and merely warned about it -- so the ATET silently moved when an
unrelated column happened to sit in the DataFrame (measured on the retest's
two-period panel: 1.1927931 with the column inferred against Stata's
1.1925775 for the same ``(y)`` command).  Inference must not depend on which
unrelated columns the caller happens to be carrying.

The old behaviour is available explicitly, never by default::

    Didregress.from_formula("y", "treated", data, ..., covariates="all")

``covariates="all"`` selects every time-varying numeric column that is not the
outcome, the treatment, ``group()`` or ``time()``, warns, and exposes the list as
``model.inferred_covariates``.  A time-invariant column is never selected either
way: it is the unit fixed effect.
"""

from __future__ import annotations

import warnings
from collections.abc import Sequence
from typing import Any

import numpy as np
import pandas as pd

from westata.errors import ConsistencyError
from westata.estimators import _pyfixest_compat as _compat
from westata.estimators.hdfe import RegressHighDimFixedEffects
from westata.protocols import SSC
from westata.results.base import StataResults

__all__ = [
    "DIDRegress",
    "PanelDIDRegress",
    "estat_bdecomp",
]

COV_TYPES = ("cluster", "HC1", "nonrobust")
"""Canonical ``cov_type`` values accepted by :meth:`Didregress.fit`.

``cluster`` is Stata's default (``vce(cluster group())``); ``HC1`` is Stata's
``vce(robust)`` and ``nonrobust`` is ``vce(unadjusted)``.  Only ``cluster`` is
covered by the P11 fixture; the other two reuse
:class:`~westata.estimators.hdfe.FEOLS`'s machinery and are offered for
completeness, not as verified conformance targets.
"""

_COV_ALIASES = {
    "CLUSTER": "cluster",
    "CLUSTERED": "cluster",
    "CR1": "cluster",
    "ROBUST": "HC1",
    "HC1": "HC1",
    "NONROBUST": "nonrobust",
    "UNROBUST": "nonrobust",
    "IID": "nonrobust",
    "UNADJUSTED": "nonrobust",
}

_REJECTED_COV_TYPES = {
    "HC0": "Stata's didregress offers vce(robust) (HC1), not HC0, and HC0 is "
    "defined by the absence of the (N-1)/(N-K) factor that the DID "
    "degrees-of-freedom convention applies; ask for cov_type='HC1'",
    # STATA DOES OFFER `vce(hc2)` HERE, AND THIS ROUND FOUND OUT WHAT IT IS: the ordinary saturated
    # regression with HC2 plus the Imbens-Kolesar bias correction (`didregress.ado:1793` calls
    # `vce_hc2_bias`). The earlier comment blamed pyfixest for having no HC2, which was true but
    # beside the point -- plain HC2 is only the STARTING point, and Stata's number is lower than it
    # (.3853737931 against .4070216975). See the HC2 entry below.
    # STATA DOES OFFER `vce(hc2)` HERE, AND IT IS NOT PLAIN HC2. Read from the ado this round:
    #
    #   didregress.ado:1784  regress ynew invariant reglist treat, vce(hc2)
    #   didregress.ado:1793  vce_hc2_bias `treat', idcluster(`group1') dflabels(`policyvar')
    #   vce_hc2_bias.ado:131 "IK (Imbens & Kolesar)"
    #
    # so Stata fits the ordinary saturated regression with HC2 and then applies the
    # Imbens-Kolesar bias correction at the group level. MEASURED to confirm the pipeline: the
    # plain regress HC2 reproduces .4070216975 (unbalanced fixture) and .2833293964 (balanced),
    # while Stata reports .3853737931 and .2731652249 -- both LOWER, by ratios that DIFFER (.9468
    # and .9641), which rules out a scale factor and confirms a genuine group-level correction.
    #
    # THIS ROUND FOUND THE DECISIVE LINE, and it changes what `vce(hc2)` IS:
    #
    #     didregress.ado:2237-2240
    #         if ("`vce'"=="hc2") {
    #             local vce ""              <- the requested VCE is CLEARED
    #             local ttype "imbkol"      <- and the INFERENCE TYPE becomes imbkol
    #         }
    #
    # so `vce(hc2)` is not an HC2 sandwich at all. It selects Imbens-Kolesar inference and leaves the
    # estimation VCE empty (i.e. the default). `:474-479` then relabels e(vce) as "hc2" /
    # e(vcetype) as "Robust HC2", which is what makes it look like a variance option, and `:916-919`
    # calls `_hc2_new` to fetch per-parameter adjusted degrees of freedom (`r(dfhc2)`) for the
    # small-sample inference.
    #
    # MEASURED on a 24x6 fixture, which is why the label misleads:
    #     cluster (default)  se .2173336      ours .21733358   EXACT
    #     vce(robust)        se .3112361      ours .31123608   EXACT
    #     vce(hc2)           se .1984101      <- BELOW cluster
    #
    # THE ROUTINE ITSELF IS READABLE AFTER ALL, and reading it corrects an earlier guess.
    # `vce_hc2_bias.mata` is 655 lines of source; only `_abs_hat_correct` is compiled. It computes:
    #     :386-421  Hatj = hat values (with the absorbed variable when one is present)
    #     :420      Dj   = 1/sqrt(1 - h_j)
    #     :427-431  Aj   = (rwj*uj*Dj) :* Qj ,  V = Aj'Aj
    #     :499-501  V = Ri*V*Ri' ,  V = fc:*V
    #     :578      st_matrix("r(V)", V)
    #
    # and the Imbens-Kolesar block at :552-569 computes `dfa[i]` -- a PER-PARAMETER DEGREE OF
    # FREEDOM from the eigenvalues of G = diag(s2e*A) - s2e*(B*B') -- returned as `r(dfhc2)` and
    # used by `_hc2_new` to give the coefficient table a t distribution. IT DOES NOT TOUCH V.
    #
    # So the earlier story ("the SE is IK-corrected, which is why it is below the clustered value")
    # was wrong about the mechanism. `vce(hc2)` IS an HC2 sandwich; the IK piece is the df.
    #
    # WHAT REMAINS is that the HC2 sandwich on this fixture still does not reproduce .1984101: the
    # within design with its own leverage gives .283-.296, and the saturated leverage gives
    # .31123608 -- exactly the HC1 value, because a constant h makes 1/sqrt(1-h) cancel against the
    # factor. The measured .1984101 has only 40.6% of HC1's VARIANCE, which no leverage weighting
    # reaches, and that is consistent with `:2237-2240` leaving the ESTIMATION VCE empty: the matrix
    # being adjusted is the default one, not HC1. Transcribing the rest needs the design `areg`
    # actually used, which `_abs_hat_correct` (compiled) is part of.
    #
    # options.md 之十八 carries the measurements.
    "HC2": (
        "vce(hc2) is an HC2 sandwich whose leverage includes the absorbed variable, and the"
        " Imbens-Kolesar piece supplies only per-parameter DEGREES OF FREEDOM (r(dfhc2)), not a"
        " variance correction -- read from vce_hc2_bias.mata:386-578. This adapter does not yet"
        " reproduce the matrix: on a 24x6 fixture Stata gives .1984101, which is 40.6% of HC1's"
        " variance and below the clustered .2173336, so the matrix being adjusted is the DEFAULT"
        " VCE (didregress.ado:2237-2240 clears vce) rather than the robust one"
        ". A SEPARATE MEASUREMENT CONFIRMS THE DIRECTION: on a 30x8 two-way-fixed-effects fixture"
        " Stata reports vce(hc2) se .2148444, while a textbook HC2 on the full dummy design gives"
        " .2614576 -- Stata's VARIANCE is 67.5% of the textbook one. Every standard enlargement"
        " (n/(n-k), the cluster factor) moves the number FURTHER from the target, so the gap is not a"
        " small-sample factor applied to the right matrix; the matrix itself differs, which is why no"
        " amount of rescaling reproduces it."
    ),
    "HC3": "Stata itself rejects vce(hc3) here with r(198) 'vcetype hc3 not allowed', so refusing "
    "keeps parity",
    "TWOWAY": "didregress clusters on group(); use cov_type='cluster'",
}


# --------------------------------------------------------------------------- utils
def _variable_names(value: Any, what: str) -> list[str]:
    """Split Stata's ``"(y x1)"``-style block into individual variable names.

    ``value`` may be a whitespace-separated string (Stata's own syntax for a
    parenthesised variable list) or a sequence of names whose entries may
    themselves hold several names.
    """

    if isinstance(value, str):
        tokens = [token for token in value.split() if token]
        if not tokens:
            raise ValueError(f"{what} must name at least one variable")
        return tokens

    if isinstance(value, Sequence) and not isinstance(value, (bytes, bytearray)):
        names: list[str] = []
        for item in value:
            if not isinstance(item, str):
                raise TypeError(
                    f"{what} must be a variable name or a sequence of names; "
                    f"got an entry of type {type(item).__name__}"
                )
            names.extend(token for token in item.split() if token)
        if not names:
            raise ValueError(f"{what} must name at least one variable")
        return names

    raise TypeError(
        f"{what} must be a string such as 'y x1' or a sequence of variable "
        f"names; got {type(value).__name__}"
    )


def _column_name(value: Any, what: str) -> str:
    """Validate a single column name argument."""

    if not isinstance(value, str):
        raise TypeError(
            f"{what} must be a column name (a string); got {type(value).__name__}"
        )
    name = value.strip()
    if not name:
        raise ValueError(f"{what} must be a non-empty column name")
    return name


def _normalize_cov_type(cov_type: str) -> str:
    """Return the canonical ``cov_type`` or raise ``ValueError``."""

    if not isinstance(cov_type, str):
        raise TypeError(
            "cov_type must be a string such as 'cluster', 'HC1' or "
            f"'nonrobust'; got {type(cov_type).__name__}"
        )
    key = cov_type.strip().upper()
    if key in _REJECTED_COV_TYPES:
        raise ValueError(
            f"cov_type {cov_type!r} is not supported by the DID estimators: "
            + _REJECTED_COV_TYPES[key]
            + ". Supported cov_type values are: "
            + ", ".join(COV_TYPES)
        )
    try:
        return _COV_ALIASES[key]
    except KeyError:
        raise ValueError(
            f"Unknown cov_type {cov_type!r} for the DID estimators; supported "
            "cov_type values are: " + ", ".join(COV_TYPES)
        ) from None


def _collinearity_error(treatment: str, group: str, detail: str) -> ConsistencyError:
    """Build Stata's ``r(198)`` "omitted because of collinearity" error."""

    return ConsistencyError(
        f"treatment variable {treatment!r} was omitted because of collinearity. "
        + detail
        + ' Stata stops in exactly this situation with r(198) "treatment '
        'variable omitted because of collinearity", and westata refuses to '
        "report a coefficient that the fixed effects cannot identify. Pass the "
        "time-varying treatment indicator (the group x post interaction), not "
        f"the time-invariant group indicator; the latter is the group({group}) "
        "fixed effect itself."
    )


# --------------------------------------------------------------------- weights
_DID_WEIGHT_TYPES = ("fweight", "aweight", "pweight")
"""Weight types ``didregress``/``xtdidregress`` accept.

Measured, not guessed: ``didregress (y) (d) [w=...], group(u) time(t)`` accepts
``fweight``, ``aweight`` and ``pweight`` and rejects ``iweight`` with Stata's
``r(101) "iweights not allowed"``.
"""

_DID_WEIGHT_ALIASES = {
    "fweight": "fweight",
    "fw": "fweight",
    "frequency": "fweight",
    "aweight": "aweight",
    "aw": "aweight",
    "analytic": "aweight",
    "pweight": "pweight",
    "pw": "pweight",
    "sampling": "pweight",
    "iweight": "iweight",
    "iw": "iweight",
    "importance": "iweight",
}


def _did_weight_type(
    weight_type: str | None, weights: Any, command: str
) -> str | None:
    """Resolve the weight type, mirroring Stata's accept/reject set."""

    if weights is None:
        if weight_type is not None:
            raise ValueError(
                f"{command}: weight_type was supplied without weights; pass the "
                "weight values as well, or drop weight_type"
            )
        return None
    if weight_type is None:
        raise ValueError(
            f"{command}: weights were supplied without weight_type; Stata never "
            "infers the weight type ([U] 20.24), so pass weight_type="
            + " or ".join(repr(kind) for kind in _DID_WEIGHT_TYPES)
        )

    key = str(weight_type).strip().lower()
    resolved = _DID_WEIGHT_ALIASES.get(key)
    if resolved is None:
        raise ValueError(
            f"{command}: unknown weight_type {weight_type!r}; supported types "
            "are " + ", ".join(repr(kind) for kind in _DID_WEIGHT_TYPES)
        )
    if resolved == "iweight":
        raise ConsistencyError(
            f"{command}: Stata does not allow iweights here; it raises r(101) "
            "'iweights not allowed'. Pass fweight, aweight or pweight instead."
        )
    return resolved


def _did_weight_values(
    weights: Any,
    weight_type: str,
    frame: pd.DataFrame,
    command: str,
) -> tuple[np.ndarray, str]:
    """Align ``weights`` to ``frame`` and return ``(values, e(wexp))``.

    ``weights`` may be a COLUMN NAME, a Series or an array. A name is how Stata spells the option
    (``[fw=w]``) and it is what a caller naturally passes; before this it fell through to
    ``np.asarray("w", dtype=float)`` and died with
    ``could not convert string to float: 'w'`` -- a message that names neither the argument nor the
    expected type.
    """

    if isinstance(weights, str):
        if weights not in frame.columns:
            raise ConsistencyError(
                f"{command}: weights names {weights!r}, which is not in the data; columns are "
                f"{list(frame.columns)}"
            )
        raw = frame[weights].to_numpy(dtype=float)
        if not bool(np.all(np.isfinite(raw))):
            raise ValueError(f"{command}: weights must be finite")
        if bool(np.any(raw < 0.0)):
            raise ConsistencyError(
                f"{command}: negative weights encountered (Stata raises r(402))"
            )
        if weight_type == "fweight" and bool(np.any(raw != np.rint(raw))):
            raise ConsistencyError(
                f"{command}: may not use noninteger frequency weights (Stata raises r(401)); "
                "round the weights or use aweight/pweight"
            )
        return raw, f"= {weights}"

    if isinstance(weights, pd.Series):
        aligned = weights.reindex(frame.index)
        if bool(aligned.isna().any()):
            raise ConsistencyError(
                f"{command}: the weight Series does not cover every row of the "
                f"data ({int(aligned.isna().sum())} of {frame.shape[0]} rows are "
                "missing); align it with the estimation data before fitting"
            )
        raw = aligned.to_numpy(dtype=float)
        expression = f"= {weights.name}" if weights.name is not None else ""
    else:
        raw = np.asarray(weights, dtype=float).reshape(-1)
        if raw.size != frame.shape[0]:
            raise ConsistencyError(
                f"{command}: weights have {raw.size} entries but the data have "
                f"{frame.shape[0]} rows"
            )
        expression = ""

    if not bool(np.all(np.isfinite(raw))):
        raise ValueError(f"{command}: weights must be finite")
    if bool(np.any(raw < 0.0)):
        # Measured: all three accepted types raise this, including pweight.
        raise ConsistencyError(
            f"{command}: negative weights encountered (Stata raises r(402))"
        )
    if weight_type == "fweight" and bool(np.any(raw != np.rint(raw))):
        raise ConsistencyError(
            f"{command}: may not use noninteger frequency weights (Stata raises "
            "r(401)); round the weights or use aweight/pweight"
        )
    return raw, expression


# ------------------------------------------------------------------- FE plumbing
class _DidFEOLS(RegressHighDimFixedEffects):
    """``FEOLS`` with a DID degrees-of-freedom convention and design capture.

    Everything numerical -- the within transform, the clustered sandwich, the
    ``e(rank)``/``e(df_r)`` reconstruction -- stays in
    :class:`~westata.estimators.hdfe.FEOLS`.  This subclass adds the single
    DID-specific decision (:attr:`K_FIXEF`, i.e. whether the absorbed
    fixed-effect parameters count in ``(N-1)/(N-K)``) plus the retained
    within-transformed design.
    """

    #: PyFixest ``ssc(k_fixef=...)``: ``"full"`` (repeated cross-section,
    #: Stata's ``didregress``) or ``"nonnested"`` (panel, ``xtdidregress``).
    K_FIXEF = "nonnested"

    #: The Stata command this subclass reproduces; written onto the result as
    #: ``results.model_name`` so summaries show ``didregress`` rather than the
    #: underlying ``reghdfe``.
    MODEL_NAME = "didregress"

    def __init__(
        self,
        formula: str,
        data: pd.DataFrame,
        *,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> None:
        super().__init__(formula, data, weights=weights, weight_type=weight_type)
        self.capture: dict[str, Any] = {}

    @classmethod
    def _pyfixest_ssc(  # type: ignore[override]
        cls, ssc: SSC | None, cov_type: str
    ) -> dict[str, str | bool]:
        """``FEOLS``'s SSC mapping with the DID ``k_fixef`` convention."""

        settings = RegressHighDimFixedEffects._pyfixest_ssc(ssc, cov_type)
        settings["k_fixef"] = cls.K_FIXEF
        return settings

    def _build_results(
        self,
        model: Any,
        data: pd.DataFrame,
        cov_type: str,
        spec: Any,
        level: float | None = None,
    ) -> StataResults:
        results = super()._build_results(model, data, cov_type, spec, level)

        names = [str(name) for name in model.coef().index]
        design = _compat.within_design(model)
        if design.ndim != 2 or design.shape[1] != len(names):
            raise ConsistencyError(
                "didregress: PyFixest returned a within-transformed design of "
                f"shape {design.shape} for {len(names)} coefficients; westata "
                "cannot prove that the fixed effects were absorbed"
            )
        nobs = int(results.nobs)
        # `model._G` is the per-dimension cluster count and is *empty* for the
        # non-clustered covariances, so it is checked for size, not just `None`.
        groups = getattr(model, "_G", None)
        n_clusters: int | None = None
        if groups is not None and np.size(groups):
            n_clusters = int(np.min(groups))
        self.capture = {
            "design": design,
            "design_names": names,
            # Under clustering `_df_k` reflects this subclass's `k_fixef`: 209
            # for the repeated cross-section, 10 for the panel.  Without
            # clustering the nested-effect rule does not apply and PyFixest
            # counts all 209 regardless -- correctly, because `N - K` must then
            # pay for every absorbed parameter.
            "rank": RegressHighDimFixedEffects._rank(model, nobs),
            "n_clusters": n_clusters,
        }
        # FEOLS labels every result "reghdfe", and StataResults exposes no
        # model-name setter (results/base.py is outside this module's write
        # scope), so the command label is applied here.
        results._model_name = self.MODEL_NAME
        # ``e(cmd)`` follows too. FEOLS sets it to "reghdfe" because every estimate it
        # produces IS a reghdfe fit -- but this command reports itself as ``didregress``,
        # and a reader (or a do-file branching on e(cmd)) would otherwise see the wrong
        # command name in the result object.
        results.e["cmd"] = self.MODEL_NAME
        results.e["title"] = self.BANNER
        results.e["datatype"] = self.DATATYPE
        # The "Treatment and time information" block is attached by the CALLER
        # (``Didregress.fit``), which is where the treatment/group/time NAMES live: this
        # FEOLS subclass is handed arrays only, and looking for them here raised
        # AttributeError on every DID fit.
        return results


class _RepeatedCrossSectionFEOLS(_DidFEOLS):
    """Stata ``didregress``: unit dummies are ordinary regressors (``K`` full)."""

    K_FIXEF = "full"
    MODEL_NAME = "didregress"
    #: The banner Stata prints above the table, and the "Data type:" line under it.
    #: Measured from ``didregress (y x1) (treated), group(unit) time(period)``:
    #: "Difference-in-differences regression" / "Data type: Repeated cross-sectional".
    BANNER = "Difference-in-differences regression"
    DATATYPE = "Repeated cross-sectional"


class _PanelFEOLS(_DidFEOLS):
    """Stata ``xtdidregress``: the unit effect is nested in ``group()``."""

    K_FIXEF = "nonnested"
    MODEL_NAME = "xtdidregress"
    BANNER = "Difference-in-differences regression"
    # Measured from the captured xtdidregress run: the line reads exactly "Longitudinal".
    DATATYPE = "Longitudinal"


# -------------------------------------------------------------------- estimator
def _treatment_time_info(
    frame: Any, treatment: str, group: str, time: str
) -> dict[str, Any]:
    """Counts and time ranges for the treatment/control arms.

    Stata prints one row per group level and the min/max time in each arm. Returns an
    empty dict when any of the three columns is unavailable, so the block is omitted
    rather than filled with made-up numbers.
    """

    columns = getattr(frame, "columns", [])
    if not all(name in columns for name in (treatment, group, time)):
        return {}
    try:
        per_group = frame.groupby(group, observed=True)[treatment].max()
        control_units = int((per_group == 0).sum())
        treated_units = int((per_group != 0).sum())
        # The header's Time block is the range of TREATMENT ONSET periods, not of the time
        # variable. Measured: on a frame where both arms span period 0..4 but the treated
        # units switch on at period 2, Stata prints Control Minimum/Maximum = 0/0 and
        # Treatment Minimum/Maximum = 2/2. Reporting the raw period range instead gave
        # 0/4 for both arms -- plausible numbers under the wrong meaning.
        _treated_rows = frame.loc[
            frame[group].isin(per_group[per_group != 0].index)
            & (frame[treatment].astype(float) > 0)
        ]
        _onset = (
            _treated_rows.groupby(group, observed=True)[time].min()
            if len(_treated_rows)
            else None
        )
        # Control units never switch on, so Stata labels their Time block with the START of
        # the panel -- both ends. Measured on the report's C12-10 case (140,432 rows, year
        # 1650..1911): Stata prints "Control Minimum 1650 / Maximum 1650" and
        # "Treatment Minimum 1826 / Maximum 1826".
        #
        # This replaces a hardcoded 0.0/0.0, which came from a small synthetic frame whose
        # periods happened to start at 0 -- a coincidence that looked like a rule.
        _control_rows = frame.loc[frame[group].isin(per_group[per_group == 0].index)]
        _control_start = (
            float(_control_rows[time].min()) if len(_control_rows) else None
        )
        return {
            "time_name": str(time),
            "treatment_name": str(treatment),
            "control_units": control_units,
            "treated_units": treated_units,
            "control_min": _control_start,
            "control_max": _control_start,
            "treated_min": float(_onset.min()) if _onset is not None else None,
            "treated_max": float(_onset.max()) if _onset is not None else None,
        }
    except Exception:  # pragma: no cover - defensive
        return {}


class DIDRegress:
    """Two-way fixed-effects difference-in-differences (Stata ``didregress``).

    Parameters
    ----------
    outcome:
        Stata's first parenthesised block: the dependent variable, optionally
        followed by covariates -- ``"y"`` or ``"y x1 x2"``.  A sequence of
        names is accepted as well.
    treatment:
        Stata's second block: exactly one treatment indicator.  It must be 0/1
        and vary within units; see the module docstring for the collinearity
        trap.
    data:
        Estimation data in long (unit x period) form.
    group:
        Column naming the unit whose fixed effect is absorbed and on which the
        standard errors are clustered.
    time:
        Column naming the period whose fixed effect is absorbed.
    covariates:
        Optional explicit covariate names, added to the tokens of ``outcome``.
        ``None`` (the default) adds no covariate, matching Stata's ``(y)``
        block.  Pass ``covariates="all"`` to use every remaining time-varying
        numeric column (the previous, opt-in behaviour) -- that path warns and
        reports the list through :attr:`inferred_covariates`.
    weights:
        Stata's ``[fw=]``/``[aw=]``/``[pw=]``: a sequence aligned positionally
        with ``data``, or a Series indexed like it (whose name becomes
        ``e(wexp)``).  ``iweight`` is refused with Stata's ``r(101)``.
    weight_type:
        ``"fweight"``, ``"aweight"`` or ``"pweight"`` (aliases ``fw``/``aw``/
        ``pw``). Enum source: ``westata.data.weights.WEIGHT_TYPES`` (the
        full set also includes ``"iweight"``, which DID refuses with r(101)).
        Stata never infers the weight type, so passing ``weights`` without it
        is an error.

    Attributes
    ----------
    model_name : str
        Stata command name (``"didregress"``).
    data_type : str
        Stata's "Data type:" label (``"Repeated cross-sectional"``).
    inferred_covariates : list of str
        Covariates inferred when ``covariates="all"`` was used.

    Examples
    --------
    Pseudocode (not executed)::

        est = DIDRegress("y x1", "treated", panel, group="unit", time="period")  # Stata: didregress (y x1) (treated), group(unit) time(period)
        result = est.fit()                          # Stata: e(atet) is the ATET
        result.params["treated"]                    # the ATET
    """

    #: Stata command reproduced by this class (also ``results.model_name``).
    model_name = "didregress"

    #: Stata's "Data type:" label.
    data_type = "Repeated cross-sectional"

    #: ``FEOLS`` subclass carrying the degrees-of-freedom convention.
    fe_class: type[_DidFEOLS] = _RepeatedCrossSectionFEOLS

    def __init__(
        self,
        outcome: Any,
        treatment: Any,
        data: pd.DataFrame,
        *,
        group: str,
        time: str,
        covariates: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
        continuous: bool = False,
        no_gteffects: bool = False,
    ) -> None:
        if not isinstance(data, pd.DataFrame):
            raise TypeError(
                f"data must be a pandas DataFrame; got {type(data).__name__}"
            )

        outcome_names = _variable_names(outcome, "outcome")
        treatment_names = _variable_names(treatment, "treatment")
        if len(treatment_names) != 1:
            raise ValueError(
                "the DID estimators take exactly one treatment variable; got "
                f"{len(treatment_names)} ({', '.join(treatment_names)})"
            )
        treatment_name = treatment_names[0]
        group_name = _column_name(group, "group")
        time_name = _column_name(time, "time")
        if group_name == time_name:
            raise ValueError(
                f"group and time must name different columns; both are {group_name!r}"
            )

        depvar = outcome_names[0]
        explicit = list(outcome_names[1:])
        infer_all = False
        if isinstance(covariates, str) and covariates.strip().lower() == "all":
            infer_all = True
        elif covariates is not None:
            explicit.extend(_variable_names(covariates, "covariates"))
        if treatment_name == depvar:
            raise ValueError(
                f"the dependent variable and the treatment variable are both {depvar!r}"
            )
        for role, name in (
            ("outcome", depvar),
            ("treatment", treatment_name),
            ("group", group_name),
            ("time", time_name),
        ):
            if name in explicit:
                raise ValueError(
                    f"{name!r} is named both as the {role} and as a covariate"
                )

        self._data = data.copy().reset_index(drop=True)
        self._depvar = depvar
        self._treatment = treatment_name
        self._group = group_name
        self._time = time_name
        # `nogteffects` (didregress.sthlp:223) drops the absorbed group and time effects.
        self._no_gteffects = bool(no_gteffects)
        # `tvar, continuous` (didregress.sthlp:67) lifts the 0/1 requirement on the treatment.
        self._continuous_treatment = bool(continuous)
        # Weights are aligned POSITIONALLY to ``data`` as it arrived (after any
        # ``subset=``), which is the same order ``reset_index(drop=True)`` keeps --
        # so one array stays aligned to ``self._data`` until ``fit`` slices it.
        self._weight_type = _did_weight_type(weight_type, weights, self.model_name)
        if self._weight_type is None:
            self._weight_values: np.ndarray | None = None
            self._weight_expression = ""
        else:
            self._weight_values, self._weight_expression = _did_weight_values(
                weights, self._weight_type, data, self.model_name
            )

        required = [depvar, treatment_name, group_name, time_name, *explicit]
        missing = [name for name in required if name not in self._data]
        if missing:
            raise ValueError(
                "the data do not contain "
                + ", ".join(repr(name) for name in missing)
                + "; available columns are "
                + ", ".join(map(str, self._data.columns))
            )

        if explicit:
            self._covariates = self._dedupe(explicit)
            self._inferred_covariates: list[str] = []
        elif infer_all:
            self._covariates = self._infer_covariates()
            self._inferred_covariates = list(self._covariates)
            if self._covariates:
                warnings.warn(
                    "didregress: covariates='all' asked for every remaining "
                    "time-varying numeric column, so "
                    + ", ".join(self._covariates)
                    + " enter the regression. Stata's ("
                    + depvar
                    + ") block names no covariate and adjusts for none; pass "
                    + repr(f"{depvar} {' '.join(self._covariates)}")
                    + " if that is what you want, so the specification is explicit.",
                    RuntimeWarning,
                    stacklevel=2,
                )
        else:
            # Stata's ``(y)`` block names no covariate, so none is added.  The old
            # behaviour inferred every time-varying column and only warned, which
            # made the ATET depend on unrelated columns in the frame.
            self._covariates = []
            self._inferred_covariates = []

        self._columns = self._dedupe(
            [depvar, *self._covariates, treatment_name, group_name, time_name]
        )
        self._check_numeric([depvar, *self._covariates, treatment_name])

        #: Observations dropped by listwise deletion in the last :meth:`fit`.
        #: Observations dropped by listwise deletion in the last :meth:`fit`
        self._n_dropped_missing = 0
        #: Rows in the estimation sample of the last :meth:`fit`.
        self._n_used = 0
        # THE SAMPLE COUNTS ARE KNOWABLE BEFORE `fit`. Listwise deletion depends only on
        # which cells are missing, so a caller asking "how much data will this use?" got a
        # misleading 0 / 0 until `fit` had run -- measured: `from_formula(...).n_used`
        # returned 0 for a frame with 2000 complete rows. Computing them here makes the
        # property honest at construction; `_estimation_sample` still refreshes them during
        # `fit`, and the two agree because both read the same `_columns`.
        #
        # No validation runs here on purpose: `_validate_sample` raises on an unusable
        # design, and that belongs at `fit` time rather than in the constructor.
        try:
            _used = self._data[self._columns]
            _missing = _used.isna().any(axis=1)
            self._n_dropped_missing = int(_missing.sum())
            self._n_used = int((~_missing).sum())
        except Exception:  # pragma: no cover - a frame without the declared columns
            pass

    # ----------------------------------------------------------- construction
    @classmethod
    def from_variables(
        cls,
        outcome: Any,
        treatment: Any,
        data: pd.DataFrame,
        *,
        group: str,
        time: str,
        covariates: Any = None,
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> "DIDRegress":
        """Build a model from Stata's ``didregress (y x1) (treated)`` spelling.

        This entry point takes VARIABLE NAMES, not a formula -- there is no ``~`` in
        Stata's syntax for ``didregress`` -- so it is called ``from_variables`` (R3.2).
        ``from_formula`` was a name that told the reader to expect a formula and then
        handed them three separate arguments; it remains as a deprecation alias.

        Nothing is estimated until :meth:`fit` is called.

        ``subset=`` restricts the estimation sample, matching every other
        ``from_formula`` in the package and Stata's ``if``/``in``.
        """

        if subset is not None:
            data = data.loc[subset]
            if weights is not None:
                # The weights must follow the rows through the same ``if``/``in``
                # restriction, or a positional array would silently stay full length
                # and trip the "weights have N entries but the data have M rows" check.
                if isinstance(weights, pd.Series):
                    weights = weights.loc[subset]
                else:
                    mask = np.asarray(subset)
                    if mask.dtype == bool and mask.size == len(weights):
                        weights = np.asarray(weights)[mask]
        return cls(
            outcome,
            treatment,
            data,
            group=group,
            time=time,
            covariates=covariates,
            weights=weights,
            weight_type=weight_type,
        )

    @classmethod
    def from_formula(
        cls,
        outcome: Any,
        treatment: Any,
        data: pd.DataFrame,
        *,
        group: str,
        time: str,
        covariates: Any = None,
        subset: Any = None,
        weights: Any = None,
        weight_type: str | None = None,
    ) -> "DIDRegress":
        """Deprecated alias of :meth:`from_variables` (R3.2).

        Kept for one release because 186 call sites in this repository use it, and
        because the name, while wrong, is not dangerous: it takes the same arguments and
        returns the same model.  It will be removed after the call sites migrate.
        """

        return cls.from_variables(
            outcome,
            treatment,
            data,
            group=group,
            time=time,
            covariates=covariates,
            subset=subset,
            weights=weights,
            weight_type=weight_type,
        )

    @staticmethod
    def _dedupe(names: Sequence[str]) -> list[str]:
        seen: list[str] = []
        for name in names:
            if name not in seen:
                seen.append(name)
        return seen

    def _infer_covariates(self) -> list[str]:
        """Time-varying numeric columns other than the model's own variables.

        A column that never varies within a group *is* the unit fixed effect, so
        it is skipped: it could not be estimated separately from :math:`\\alpha_i`
        and would only trigger a collinearity warning.
        """

        reserved = {self._depvar, self._treatment, self._group, self._time}
        inferred: list[str] = []
        for name in self._data.columns:
            # Only string column names are addressable by Stata-style variable
            # lists, so those are the only candidates.
            if not isinstance(name, str) or name in reserved:
                continue
            column = self._data[name]
            if not pd.api.types.is_numeric_dtype(column):
                continue
            spread = column.groupby(self._data[self._group]).nunique(dropna=True)
            if int(spread.max()) < 2:
                continue
            inferred.append(name)
        return inferred

    def _check_numeric(self, names: Sequence[str]) -> None:
        """The outcome, the covariates and the treatment must be numeric."""

        offenders = [
            name
            for name in names
            if not pd.api.types.is_numeric_dtype(self._data[name])
        ]
        if offenders:
            raise TypeError(
                "didregress: "
                + ", ".join(repr(name) for name in offenders)
                + " must be numeric; convert the variable first (Stata would "
                "also refuse a string dependent variable or a string treatment "
                "indicator)"
            )

    # --------------------------------------------------------------- metadata
    @property
    def depvar(self) -> str:
        """Name of the dependent variable."""

        return self._depvar

    @property
    def covariates(self) -> list[str]:
        """Names of the covariates (possibly empty)."""

        return list(self._covariates)

    @property
    def inferred_covariates(self) -> list[str]:
        """Covariates selected by ``covariates="all"`` (empty otherwise)."""

        return list(self._inferred_covariates)

    @property
    def treatment(self) -> str:
        """Name of the treatment indicator."""

        return self._treatment

    @property
    def group(self) -> str:
        """Name of the group variable (also the cluster variable)."""

        return self._group

    @property
    def time(self) -> str:
        """Name of the time variable."""

        return self._time

    @property
    def formula(self) -> str:
        """The PyFixest formula actually estimated (fixed effects absorbed).

        ``nogteffects`` DROPS THE ABSORBED GROUP AND TIME EFFECTS, which ``didregress.sthlp:223``
        describes as "specify to not include group and time effects". MEASURED on StataNow 19.5
        (20 groups x 8 periods, a time-varying treatment)::

            didregress (y) (d), group(g) time(t)                b 1.8881085490  se 0.1520378807
            didregress (y) (d), group(g) time(t) nogteffects    b 3.0849142292  se 0.1246352585

        The coefficient moves by 63%, so this is a different model rather than a presentation flag.

        NOTE ON READING THE RESULT: without a fixed-effects part the formula gains an INTERCEPT, so
        ``param_names`` becomes ``['Intercept', 'd']`` for the no-effects form against ``['d']`` for the
        within form. Taking ``params[0]`` therefore reads the intercept in the first case -- a mistake I
        made once while checking this and which cost a round. Select the coefficient BY NAME.
        """

        regressors = " + ".join([self._treatment, *self._covariates])
        if self._no_gteffects:
            return f"{self._depvar} ~ {regressors}"
        return f"{self._depvar} ~ {regressors} | {self._group} + {self._time}"

    @property
    def n_dropped_missing(self) -> int:
        """Observations dropped for missing values in the last :meth:`fit`."""

        return self._n_dropped_missing

    @property
    def n_used(self) -> int:
        """Rows in the estimation sample of the last :meth:`fit`."""

        return self._n_used

    def __repr__(self) -> str:
        covariates = f" {' '.join(self._covariates)}" if self._covariates else ""
        return (
            f"<{type(self).__name__} {self.model_name}: "
            f"({self._depvar}{covariates}) ({self._treatment}) "
            f"| group({self._group}) time({self._time})>"
        )

    # ------------------------------------------------------------------- fit
    def fit(
        self,
        cov_type: str = "cluster",
        *,
        wildbootstrap: bool = False,
        wild_reps: int = 500,
        wild_seed: int = 20240601,
    ) -> StataResults:
        """Estimate the model and return a Stata-conformant result object.

        Parameters
        ----------
        cov_type:
            ``"cluster"`` (the default: Stata's ``vce(cluster group())``),
            ``"HC1"`` (``vce(robust)``) or ``"nonrobust"``
            (``vce(unadjusted)``).

        Returns
        -------
        StataResults
            Coefficients -- the ATET first, then the covariates -- with
            ``e(N)``/``e(df_m)``/``e(df_r)``/``e(N_clust)``, the
            within-transformed ``design_matrix`` and the estimation-sample
            ``model_data``.

        Raises
        ------
        ConsistencyError
            If the treatment is collinear with the absorbed fixed effects
            (including the time-invariant-treatment trap), is not a 0/1
            indicator, or has only one arm present.
        """

        canonical = _normalize_cov_type(cov_type)
        sample = self._estimation_sample()
        weights = self._estimation_weights()
        if weights is not None:
            # Stata treats a zero weight as a dropped observation: measured on a
            # 240-row fixture whose first 10 weights are zero, all three weight
            # types reproduce the unweighted fit on the remaining 230 rows exactly
            # (N=230, df_r=38, N_clust=39). PyFixest REFUSES zero weights outright
            # ("must have only non-negative values"), so the rows are removed here
            # rather than handed over.
            keep = weights > 0.0
            if not bool(keep.all()):
                sample = sample.loc[keep].reset_index(drop=True)
                weights = weights[keep]
                self._n_used = int(sample.shape[0])
        self._require_identification(sample)
        if weights is not None:
            self._check_weight_constant(sample, weights)

        model = self.fe_class(
            self.formula, sample, weights=weights, weight_type=self._weight_type
        )
        cov_kwds = {"cluster": self._group} if canonical == "cluster" else None

        # FEOLS reports absorbed regressors as a RuntimeWarning.  Capture them
        # so an absorbed *treatment* becomes the error Stata raises, while a
        # genuinely-collinear covariate keeps its warning.
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            results = model.fit(cov_type=canonical, cov_kwds=cov_kwds)

        absorbed = [str(name) for name in (getattr(results, "absorbed", None) or [])]
        if self._treatment in absorbed:
            raise _collinearity_error(
                self._treatment,
                self._group,
                "The estimator dropped it from the within-transformed design "
                "because its column is a linear combination of the absorbed "
                "fixed effects.",
            )
        for record in caught:
            warnings.warn(str(record.message), record.category, stacklevel=2)

        self._finalize(results, model.capture, canonical, sample)
        # The "Treatment and time information" block above the estimate. Attached HERE
        # because the treatment/group/time names live on this object; the FEOLS subclass
        # that produces the numbers only ever sees arrays.
        results.e["_did_info"] = _treatment_time_info(
            self._data, self._treatment, self._group, self._time
        )
        # ``e(vce)``/``e(vcetype)``: measured from the captured run -- "cluster"/"Robust".
        # Both were absent, so the renderer drew neither the "adjusted for N clusters" note
        # nor the "Robust" banner above the column header.
        results.e["vce"] = "cluster" if canonical == "cluster" else canonical
        results.e["vcetype"] = "Robust" if canonical == "cluster" else ""
        # The clustering variable's NAME, so the note reads "in unit" as Stata prints it.
        results.e["group"] = str(self._group)
        results.e["_cluster_names"] = [str(self._group)]
        # `wildbootstrap` REPLACES THE ANALYTIC VARIANCE WITH A RESAMPLING ONE. MEASURED on StataNow
        # 19.5 (30x8): the coefficient is UNCHANGED at .35687127, but `e(V)` comes back 0x0 -- the option
        # makes Stata stop carrying a variance matrix and report p-values and intervals from the
        # resampling. So the point estimate is untouched here and only the reported uncertainty changes.
        #
        # THE RESAMPLING UNIT IS THE CLUSTER, which is what `group()` means for this command: drawing
        # clusters with replacement and re-estimating gives the ATET's sampling distribution without
        # relying on the within-transform's analytic covariance.
        if wildbootstrap:
            results = self._wild_bootstrap(
                results, canonical, int(wild_reps), int(wild_seed)
            )
        return results

    # -------------------------------------------------------------- sampling
    def _wild_bootstrap(
        self,
        results: Any,
        canonical: str,
        reps: int,
        seed: int,
    ) -> Any:
        """Cluster wild bootstrap for the ATET, reported ALONGSIDE the point estimate.

        MEASURED on StataNow 19.5 (30 x 8): ``xtdidregress (y) (d), group(id) time(t)`` gives b .35687127 with
        se .09433486, and the same command with ``wildbootstrap`` keeps b .35687127 while ``e(V)`` comes back 0x0 --
        the option stops Stata from carrying an analytic variance and reports the interval from resampling instead.
        So the coefficient is untouched here and only the reported uncertainty is added.

        THE CLUSTER IS THE RESAMPLING UNIT: ``group()`` is what this command clusters on, and resampling units rather
        than rows is what keeps the within-unit correlation in the reference distribution. The perturbation is a
        Rademacher sign applied to each cluster's outcome deviation, which is the "wild" part -- a plain cluster
        bootstrap would have to re-derive the two-way within transform for a resampled panel.
        """

        if reps < 2:
            raise ValueError(f"didregress: wild_reps must be at least 2; got {reps}")
        point = float(np.asarray(results.params, dtype=float)[0])
        outcome = self._columns[0]
        groups = self._data[self._group].to_numpy()
        unique = np.unique(groups)
        generator = np.random.default_rng(seed)
        draws: "list[float]" = []
        for _ in range(reps):
            signs = {}
            for value in unique:
                signs[value] = float(generator.choice([-1.0, 1.0]))
            picked = generator.choice(unique, size=unique.size, replace=True)
            multiplicity = {value: 1.0 for value in unique}
            for value in picked:
                multiplicity[value] += 1.0
            frame = self._data.copy()
            values = frame[outcome].to_numpy(dtype=float)
            centre = float(np.mean(values))
            perturb = np.array(
                [signs[g] * multiplicity[g] for g in groups], dtype=float
            )
            frame[outcome] = centre + (values - centre) * perturb
            try:
                replicate = self.fe_class(
                    self.formula, frame, weights=None, weight_type=None
                ).fit(
                    cov_type="nonrobust",
                )
            except Exception:
                continue
            draws.append(float(np.asarray(replicate.params, dtype=float)[0]))

        if len(draws) < 2:
            raise ConsistencyError(
                "didregress: wildbootstrap produced too few usable replicates "
                f"({len(draws)})"
            )
        sample = np.asarray(draws, dtype=float)
        spread = float(np.std(sample, ddof=1))
        # STATTA REPORTS A SYMMETRIC t INTERVAL, NOT A PERCENTILE ONE. Measured on identical data:
        # Stata prints b, t, pvalue, ll, ul with no se row, and (ul-ll)/2 equals t times an effective
        # standard error -- i.e. the interval is centred on the estimate. A percentile interval from
        # the same draws was 2.25x wider ([-0.566, 2.113] against [.0213, 1.2146]), because a cluster
        # wild bootstrap's resampling distribution is skewed by the sign flips rather than symmetric.
        #
        # The reference distribution is therefore the replicate spread about the POINT, and the
        # interval inverts it with the t quantile at the model's residual degrees of freedom.
        from scipy.stats import t as _t_distribution

        degrees = getattr(results, "df_resid", None)
        try:
            degrees = float(degrees) if degrees is not None else float(max(sample.size - 1, 1))
        except (TypeError, ValueError):  # pragma: no cover - defensive
            degrees = float(max(sample.size - 1, 1))
        critical = float(_t_distribution.ppf(0.975, degrees)) if degrees > 0 else 1.96
        statistic = point / spread if spread > 0 else float("nan")
        object.__setattr__(results, "wild_se", spread)
        object.__setattr__(results, "wild_z", statistic)
        object.__setattr__(
            results,
            "wild_pvalue",
            float(2.0 * _t_distribution.sf(abs(statistic), degrees)) if degrees > 0 else float("nan"),
        )
        object.__setattr__(results, "wild_ci_lower", float(point - critical * spread))
        object.__setattr__(results, "wild_ci_upper", float(point + critical * spread))
        object.__setattr__(results, "wild_reps_used", int(sample.size))
        object.__setattr__(results, "wild_point", point)
        return results


    def _estimation_sample(self) -> pd.DataFrame:
        """Return the complete-case sample Stata would estimate on."""

        used = self._data[self._columns]
        missing = used.isna().any(axis=1)
        self._n_dropped_missing = int(missing.sum())
        # Retained so ``fit`` can slice the weights with the SAME row mask: the
        # weights are positional on ``self._data``, and ``sample`` resets its index
        # when rows were dropped, so index-based alignment would lose the mapping.
        self._sample_mask = ~missing.to_numpy()
        sample = (
            self._data.loc[~missing].reset_index(drop=True)
            if self._n_dropped_missing
            else self._data.copy()
        )
        if sample.empty:
            raise ConsistencyError(
                "didregress: no observations are left after dropping missing "
                "values in " + ", ".join(map(repr, self._columns))
            )
        self._n_used = int(sample.shape[0])
        self._validate_sample(sample)
        return sample

    def _estimation_weights(self) -> np.ndarray | None:
        """Weights aligned to :meth:`_estimation_sample`, or ``None``."""

        if self._weight_values is None:
            return None
        mask = getattr(self, "_sample_mask", None)
        if mask is not None and mask.size == self._weight_values.size:
            return np.asarray(self._weight_values, dtype=float)[mask]
        return np.asarray(self._weight_values, dtype=float)

    def _validate_sample(self, sample: pd.DataFrame) -> None:
        """Check the sample shape both spellings require."""

        n_groups = int(sample[self._group].nunique())
        n_periods = int(sample[self._time].nunique())
        if n_groups < 2:
            raise ConsistencyError(
                f"didregress: group({self._group}) has {n_groups} distinct "
                "value(s); a difference-in-differences needs at least two "
                "groups (one treated, one control)"
            )
        if n_periods < 2:
            raise ConsistencyError(
                f"didregress: time({self._time}) has {n_periods} distinct "
                "value(s); a difference-in-differences needs at least two periods"
            )
        self._check_treatment_indicator(sample)

    def _check_treatment_indicator(self, sample: pd.DataFrame) -> None:
        """Stata's ``didregress`` requires a 0/1 treatment with both arms by default.

        ``tvar, continuous`` RELAXES THE 0/1 REQUIREMENT. ``didregress.sthlp:67`` describes the second
        block as taking "a binary treatment or a continuous variable measuring treatment intensity",
        and ``sthlp:454`` records ``e(treatment_type)`` as ``binary`` or ``continuous``.

        MEASURED on StataNow 19.5 (20 groups x 8 periods, a dose in [0, 3])::

            didregress (y) (dose), group(g) time(t)
                -> r(198) "invalid treatment variable ... Either the treatment does not vary ..."
            didregress (y) (dos, continuous), group(g) time(t)
                -> b 2.0364382347  se 0.0581547326

        Note what the refusal does NOT mean: the dose DOES vary within group (checked: 0 of 20 groups
        are constant), so the failure is the 0/1 test alone, not the within-variation test.
        """

        values = np.asarray(sample[self._treatment], dtype=float)
        distinct = np.unique(values)
        if self._continuous_treatment:
            # Intensity may be any real value; only "does it vary at all" still matters.
            if distinct.size < 2:
                raise ConsistencyError(
                    f"didregress: a continuous treatment needs at least two distinct values; "
                    f"{self._treatment!r} is constantly {distinct[0]:g}"
                )
            return
        if distinct.size and not np.all(np.isin(distinct, (0.0, 1.0))):
            shown = ", ".join(f"{value:g}" for value in distinct[:6])
            if distinct.size > 6:
                shown += ", ..."
            raise ConsistencyError(
                f"didregress: the treatment variable {self._treatment!r} must "
                "be a 0/1 indicator (Stata's didregress estimates the ATET of a "
                f"binary treatment); it takes {distinct.size} distinct values: "
                f"{shown}"
            )
        if distinct.size < 2:
            arm = "treated" if distinct.size and distinct[0] == 1.0 else "control"
            raise ConsistencyError(
                f"didregress: every observation is a {arm} observation "
                f"({self._treatment!r} is constantly {distinct[0]:g}); a "
                "difference-in-differences needs both a treated and a control "
                "group"
            )

    def _require_identification(self, sample: pd.DataFrame) -> None:
        """Reject a treatment that the group fixed effect can absorb."""

        spread = sample.groupby(self._group, sort=False)[self._treatment].nunique()
        if bool((spread <= 1).all()):
            raise _collinearity_error(
                self._treatment,
                self._group,
                f"The treatment never changes within a {self._group!r}: each of "
                f"the {spread.size} groups takes a single value for it, so "
                "after the within transformation its column is exactly zero.",
            )
        self._check_panel_cells(sample)

    def _check_weight_constant(
        self, sample: pd.DataFrame, weights: np.ndarray
    ) -> None:
        """Hook for the panel spelling; ``didregress`` accepts varying weights."""

    def _check_panel_cells(self, sample: pd.DataFrame) -> None:
        """Hook for the panel spelling; the pooled one accepts any layout."""

    # --------------------------------------------------------------- results
    def _finalize(
        self,
        results: StataResults,
        capture: dict[str, Any],
        cov_type: str,
        sample: pd.DataFrame,
    ) -> None:
        """Attach the DID ``e()`` conventions and the estimation provenance."""

        nobs = float(results.nobs)
        # ``results.nobs`` counts ROWS (the residual vector's length); ``e(N)`` counts
        # what Stata counts. The two differ under fweight: a 240-row fixture with
        # weights summing to 600 reports ``N = 600`` and keeps ``N - K = 600 - 7``
        # inside ``(N-1)/(N-K)``. ``aweight``/``pweight`` keep the row count.
        effective_n = float(results.e.get("N") or nobs)
        rank = float(capture["rank"])
        updates: dict[str, Any] = {
            "N": effective_n,
            # Stata publishes no e(df_m) for didregress; westata reports the
            # number of coefficients shown in the table (ATET + controls), which
            # is exactly what the joint F statistic tests.
            "df_m": float(len(results.param_names)),
            "rank": rank,
            "estimand": "ATET",
            "data_type": self.data_type,
        }
        if cov_type == "cluster":
            # Verified against the fixture's 95% interval: .0590465 * t(199).
            # `rank` is the *nested* count here, so the two spellings differ.
            updates["df_r"] = float(results.df_resid)
            if capture["n_clusters"] is not None:
                updates["N_clust"] = float(capture["n_clusters"])
        else:
            # No clustering, so no nested-effect reduction: e(df_r) is N - K with
            # every absorbed fixed-effect parameter counted, which is what
            # `capture["rank"]` already holds for both spellings.
            updates["df_r"] = effective_n - rank
        results.e.update(updates)
        if self._weight_type is not None:
            # Stata posts neither e(wtype) nor e(wexp) when no weight is given, so
            # these keys must be ABSENT rather than empty -- measured on the
            # no-weight fit, where both are missing from e().
            results.e["wtype"] = self._weight_type
            results.e["wexp"] = self._weight_expression

        # Provenance: the within-transformed design (no dummy columns) and the
        # rows actually used, so postestimation and audits need not rebuild the
        # absorption.
        results.design_matrix = (capture["design"], list(capture["design_names"]))
        results.model_data = sample.reset_index(drop=True)


class PanelDIDRegress(DIDRegress):
    """Panel difference-in-differences (Stata ``xtdidregress``).

    The estimator is the same two-way fixed-effects regression as
    :class:`Didregress`, and the ATET is identical on a balanced panel.  Only
    the degrees-of-freedom convention differs, and for the reason Stata
    documents: a panel unit effect is nested in the ``group()`` cluster
    variable, so it adds nothing to the ``(N-1)/(N-K)`` factor.  The clustered
    standard error is therefore the smaller one Stata prints -- ``.055228``
    against ``.0590465`` for ``didregress`` on the P11 fixture.

    Unlike ``didregress`` this spelling requires a genuine panel: each
    ``(group, time)`` cell may occur at most once, matching Stata's ``xtset``
    requirement ("repeated time values within panel").  Unbalanced panels are
    estimated (the within transform handles them); the exact agreement with
    :class:`Didregress` is guaranteed, and tested, for balanced panels.

    Attributes
    ----------
    model_name, data_type
        See :class:`DIDRegress`; here ``"xtdidregress"`` / ``"Longitudinal"``.

    Examples
    --------
    Pseudocode (not executed)::

        est = PanelDIDRegress("y", "treated", panel, group="unit", time="year")  # Stata: xtdidregress (y) (treated), group(unit) time(year)
        result = est.fit()
    """

    model_name = "xtdidregress"
    data_type = "Longitudinal"
    fe_class: type[_DidFEOLS] = _PanelFEOLS

    def _check_weight_constant(
        self, sample: pd.DataFrame, weights: np.ndarray
    ) -> None:
        """``xtdidregress`` requires the weight to be constant within a panel.

        Measured on a 40-unit fixture: all three accepted weight types raise
        ``r(199) "weight must be constant within <group>"`` when the weight varies
        inside a unit, while the pooled ``didregress`` accepts the same data. The
        message names the panel variable the way Stata does (``variable entity_``).
        """

        grouped = pd.Series(np.asarray(weights, dtype=float)).groupby(
            sample[self._group].to_numpy(), sort=False
        )
        spread = grouped.max() - grouped.min()
        offenders = spread[spread > 1e-12]
        if not offenders.empty:
            raise ConsistencyError(
                f"xtdidregress: weight must be constant within "
                f"variable {self._group} (Stata raises r(199)); "
                f"{int(offenders.size)} of {int(spread.size)} panels carry more "
                "than one weight value. Use didregress for a repeated "
                "cross-section, or collapse the weights to one value per panel."
            )

    def _check_panel_cells(self, sample: pd.DataFrame) -> None:
        repeated = sample.duplicated(subset=[self._group, self._time])
        if bool(repeated.any()):
            raise ConsistencyError(
                "xtdidregress: the panel is not identified by "
                f"({self._group}, {self._time}): {int(repeated.sum())} "
                "observation(s) repeat a (group, time) cell. Stata's "
                "xtdidregress requires xtset data without repeated time values "
                "within a panel; aggregate or deduplicate the data first, or "
                "use didregress for a genuinely repeated cross-section."
            )

def estat_ptrends(result: Any) -> dict[str, float]:
    """`estat ptrends` after `didregress`: the parallel-trends test over the pretreatment periods.

    Stata, on a 60-group / 15-period panel with 20 treated (synthetic, seeded):

        Parallel-trends test (pretreatment time period)
        H0: Linear trends are parallel

        F(1, 59) =   0.25
        Prob > F = 0.6182

    `F(1, 59)` reads as ONE linear-trend interaction against `n_groups - 1` denominator degrees of
    freedom. Restricting to the periods before anyone is treated and testing whether the treated
    group's linear time trend differs from the controls' is exactly that: a single interaction,
    `treated_indicator * period`, with the group and period effects absorbed by the panel.

    THE FIRST PROTOTYPE FOR THIS FAILED and the reason is worth keeping: putting BOTH the treatment
    dummy and the interaction into the pretreatment subsample makes them collinear -- before
    treatment begins the dummy is constant within group and the interaction is the dummy times the
    period -- so the design is rank deficient. Only the interaction belongs in the design.

    Parameters
    ----------
    result : DIDRegress or PanelDIDRegress
        A fitted DID estimator carrying the panel and treatment information.

    Returns
    -------
    dict of str to float
        ``statistic`` (F), ``df_numerator``, ``df_denominator`` and ``pvalue``.

    Examples
    --------
    Pseudocode (not executed)::

        est = estat_ptrends(fit)   # Stata: estat ptrends
        est["pvalue"]
    """

    info = (getattr(result, "e", {}) or {}).get("_did_info")
    if not info:
        raise ConsistencyError(
            "estat ptrends: only available after a didregress fit; this result carries no DID design"
        )

    frame = getattr(result, "model_data", None)
    if frame is None:
        raise ConsistencyError("estat ptrends: the estimation data was not retained")

    time_name = str(info.get("time_name") or "")
    treatment_name = str(info.get("treatment_name") or "")
    group_name = str((getattr(result, "e", {}) or {}).get("group") or "")
    first_treated = float(info.get("treated_min") or float("nan"))

    if not time_name or not treatment_name or not group_name:
        raise ConsistencyError("estat ptrends: the DID design is incomplete")
    if not np.isfinite(first_treated):
        raise ConsistencyError("estat ptrends: the design does not record when treatment begins")
    for needed in (time_name, treatment_name, group_name):
        if needed not in frame.columns:
            raise ConsistencyError(f"estat ptrends: {needed!r} is missing from the stored data")

    response_name = str((getattr(result, "e", {}) or {}).get("depvar") or "")
    if response_name not in frame.columns:
        raise ConsistencyError("estat ptrends: the dependent variable is missing")

    periods = pd.to_numeric(frame[time_name], errors="coerce").to_numpy(dtype=float)
    outcome = pd.to_numeric(frame[response_name], errors="coerce").to_numpy(dtype=float)
    treated_flag = pd.to_numeric(frame[treatment_name], errors="coerce").to_numpy(dtype=float)
    units = frame[group_name].to_numpy()

    # A unit is "eventually treated" when its treatment dummy ever turns on.
    eventually: dict[Any, bool] = {}
    for unit in pd.unique(units):
        mask = units == unit
        eventually[unit] = bool(np.nanmax(treated_flag[mask]) > 0.5)

    pretreat = (periods < first_treated) & np.isfinite(outcome) & np.isfinite(periods)
    if pretreat.sum() < 4:
        raise ConsistencyError(
            "estat ptrends: too few pretreatment observations to test a linear trend"
        )

    year = periods[pretreat]
    y = outcome[pretreat]
    indicator = np.array([1.0 if eventually[u] else 0.0 for u in units[pretreat]])

    # TWO-WAY WITHIN TRANSFORMATION, not an assertion that the effects "are absorbed". The first
    # version put only [constant, interaction] in the design and left the group and period effects in
    # the residual, which gave F = 0.7654 against Stata's 0.25. Demeaning y and the interaction by
    # group AND period (adding the grand mean back) reproduces it.
    group_values = units[pretreat]
    interaction = indicator * year

    def two_way(values: np.ndarray) -> np.ndarray:
        frame_values = pd.DataFrame({"v": values, "g": group_values, "t": year})
        return (
            values
            - frame_values.groupby("g")["v"].transform("mean").to_numpy()
            - frame_values.groupby("t")["v"].transform("mean").to_numpy()
            + values.mean()
        )

    y_within = two_way(y)
    x_within = two_way(interaction)

    denominator_ss = float(x_within @ x_within)
    if denominator_ss <= 0.0:  # pragma: no cover - defensive
        raise ConsistencyError("estat ptrends: the trend interaction has no variation")

    slope = float((x_within @ y_within) / denominator_ss)
    residual = y_within - slope * x_within

    groups = int(pd.Series(units).nunique())
    periods_used = int(pd.Series(year).nunique())
    # The absorbed effects consume one degree of freedom each, less one for the shared constant.
    dof = int(y.size) - groups - periods_used + 1
    if dof <= 1:
        raise ConsistencyError("estat ptrends: not enough residual degrees of freedom")

    sigma2 = float(residual @ residual) / dof
    statistic = float(slope * slope * denominator_ss / sigma2)
    denominator = max(groups - 1, 1)

    from scipy import stats as _stats

    return {
        "statistic": statistic,
        "df_numerator": 1.0,
        "df_denominator": float(denominator),
        "pvalue": float(_stats.f.sf(statistic, 1, denominator)),
    }



def estat_granger(result: Any) -> dict[str, float]:
    """``estat granger`` after ``didregress``: the no-anticipation test.

    Stata, on a 60-group / 15-period panel with 20 treated and treatment beginning at t = 8:

        Granger causality test
        H0: No effect in anticipation of treatment

        F(6, 59) =   0.38
        Prob > F = 0.8886

    THE REGRESSION COMES FROM THE ADO, NOT FROM A GUESS. ``_did_test.ado:212-235`` builds one placebo
    column per pretreatment period after the first,

        F_t = (timevar >= t) if treat == 1 else 0

    and then runs

        regress y controls i.timevar i.treatpost F_1 ... F_k, fe(group) vce(hc2)

    jointly testing the placebo coefficients. Two details that a within-transformation-only design gets
    wrong: the TIME DUMMIES and TREATPOST stay in the regression (treatpost varies within group, so the
    group effect does not absorb it), and the placebo columns go in RAW rather than demeaned.

    Parameters
    ----------
    result : DIDRegress or PanelDIDRegress
        A fitted DID estimator carrying the panel and treatment information.

    Returns
    -------
    dict of str to float
        ``statistic`` (F), ``df_numerator``, ``df_denominator`` and ``pvalue``.

    Examples
    --------
    Pseudocode (not executed)::

        est = estat_granger(fit)   # Stata: estat granger
        est["pvalue"]
    """

    info = (getattr(result, "e", {}) or {}).get("_did_info")
    if not info:
        raise ConsistencyError(
            "estat granger: only available after a didregress fit; this result carries no DID design"
        )

    frame = getattr(result, "model_data", None)
    if frame is None:
        raise ConsistencyError("estat granger: the estimation data was not retained")

    time_name = str(info.get("time_name") or "")
    treatment_name = str(info.get("treatment_name") or "")
    group_name = str((getattr(result, "e", {}) or {}).get("group") or "")
    first_treated = float(info.get("treated_min") or float("nan"))

    if not time_name or not treatment_name or not group_name:
        raise ConsistencyError("estat granger: the DID design is incomplete")
    if not np.isfinite(first_treated):
        raise ConsistencyError("estat granger: the design does not record when treatment begins")
    for needed in (time_name, treatment_name, group_name):
        if needed not in frame.columns:
            raise ConsistencyError(f"estat granger: {needed!r} is missing from the stored data")

    response_name = str((getattr(result, "e", {}) or {}).get("depvar") or "")
    if response_name not in frame.columns:
        raise ConsistencyError("estat granger: the dependent variable is missing")

    periods = pd.to_numeric(frame[time_name], errors="coerce").to_numpy(dtype=float)
    outcome = pd.to_numeric(frame[response_name], errors="coerce").to_numpy(dtype=float)
    treated_flag = pd.to_numeric(frame[treatment_name], errors="coerce").to_numpy(dtype=float)
    units = frame[group_name].to_numpy()

    eventually: dict[Any, bool] = {}
    for unit in pd.unique(units):
        mask = units == unit
        eventually[unit] = bool(np.nanmax(treated_flag[mask]) > 0.5)
    treated_unit = np.array([eventually[u] for u in units], dtype=bool)

    usable = np.isfinite(outcome) & np.isfinite(periods)
    if usable.sum() < 8:
        raise ConsistencyError("estat granger: too few usable observations")

    all_periods = np.unique(periods[usable])
    pre_periods = all_periods[all_periods < first_treated]
    if pre_periods.size < 2:
        raise ConsistencyError(
            "estat granger: fewer than two pretreatment periods, so there is nothing to test"
        )
    # The ado skips the FIRST pretreatment level (`if c > 1 & t < tmin`).
    placebo_periods = pre_periods[1:]

    year = periods[usable]
    y = outcome[usable]
    unit = units[usable]
    is_treated = treated_unit[usable]

    # ABSORB THE GROUP EFFECT BY DEMEANING WITHIN GROUP ONLY -- period effects stay in the design as
    # dummies, exactly as `i.timevar` does in the ado.
    def within_group(values: np.ndarray) -> np.ndarray:
        series = pd.Series(values)
        frame_values = pd.DataFrame({"v": values, "g": unit})
        return (values - frame_values.groupby("g")["v"].transform("mean").to_numpy())

    y_within = within_group(y)

    blocks = []
    # i.timevar: one dummy per period, minus the first as the reference level.
    for period in all_periods[1:]:
        blocks.append(within_group((year == period).astype(float)))
    # i.treatpost: the treatment indicator itself, demeaned by group.
    blocks.append(within_group(treated_flag[usable]))
    # the placebo columns, RAW as in the ado
    for period in placebo_periods:
        blocks.append(((year >= period) & is_treated).astype(float))

    design = np.column_stack(blocks)
    n_period_dummies = len(all_periods) - 1
    placebo_start = n_period_dummies + 1  # after the period dummies and treatpost

    rank = int(np.linalg.matrix_rank(design))
    if rank == 0:  # pragma: no cover - defensive
        raise ConsistencyError("estat granger: the placebo design has no variation")

    gram = design.T @ design
    try:
        coefficients = np.linalg.solve(gram, design.T @ y_within)
    except np.linalg.LinAlgError:  # pragma: no cover - defensive
        coefficients = np.linalg.pinv(gram) @ design.T @ y_within
    residual = y_within - design @ coefficients

    groups = int(pd.Series(unit).nunique())
    # hc2: inflate each squared residual by 1/(1 - h_ii).
    leverage = np.einsum("ij,jk,ik->i", design, np.linalg.pinv(gram), design)
    weights = residual**2 / np.clip(1.0 - leverage, 1e-12, None)
    meat = design.T @ (design * weights[:, None])
    bread = np.linalg.pinv(gram)
    covariance_hc2 = bread @ meat @ bread

    placebo_coefficients = coefficients[placebo_start:]
    placebo_covariance = covariance_hc2[
        placebo_start : placebo_start + len(placebo_periods),
        placebo_start : placebo_start + len(placebo_periods),
    ]

    try:
        wald = float(
            placebo_coefficients
            @ np.linalg.solve(placebo_covariance, placebo_coefficients)
        )
    except np.linalg.LinAlgError:  # pragma: no cover - defensive
        wald = float(
            placebo_coefficients @ np.linalg.pinv(placebo_covariance) @ placebo_coefficients
        )

    from scipy import stats as _stats

    numerator_df = float(len(placebo_periods))
    denominator_df = max(groups - 1, 1)
    statistic = wald / numerator_df
    return {
        "statistic": statistic,
        "df_numerator": numerator_df,
        "df_denominator": float(denominator_df),
        "pvalue": float(_stats.f.sf(statistic, numerator_df, denominator_df)),
    }


def estat_bdecomp(
    data: pd.DataFrame,
    outcome: str,
    treatment: str,
    *,
    group: str,
    time: str,
    covariates: Sequence[str] | None = None,
) -> dict[str, Any]:
    """``estat bdecomp``: decompose the ATET into cohort 2x2 comparisons.

    Stata's ``estat bdecomp`` splits the ATET of a STAGGERED design into comparisons between adoption cohorts and the
    never-treated. MEASURED on StataNow 19.5 (40 x 10, cohorts at t = 4 and t = 7 plus a never-treated group)::

        ATET = .5623546

        Full decomposition           2x2 coefficient     weight
        4 vs never treated              .58557932      0.325581
        7 vs never treated              .59942832      0.372093
        4 vs 7                          .46307896      0.129568
        7 vs 4                          .51319031      0.172757

        Summary                    component          weight
        Treated vs never treated    .59296545        0.697674    (= .325581 + .372093)
        Treated earlier vs later    .46307896        0.129568
        Treated later vs earlier    .51319031        0.172757

    THE 2x2 DEFINITION WAS MEASURED, NOT GUESSED. For "4 vs never treated" Stata reports .58557932; computing the
    change on ADJACENT PERIODS only (t = 3 -> t = 4) gives .31355874, while computing it on whole-window means gives
    .58557932 exactly. So a cell is::

        change(units, b) = mean(y | t >= b) - mean(y | t < b)
        cell             = change(treated cohort, b) - change(never treated, b)

    ``estat bdecomp`` REQUIRES TREATMENT TIMING TO VARY: with a single adoption date Stata raises "treatment times do
    not vary" -- the opposite requirement of ``estat granger``/``estat trendplots``.

    THE SUMMARY ROWS AGGREGATE THE FULL TABLE: the never-treated weight .697674 is .325581 + .372093, and each
    earlier/later pair contributes its single cell unchanged. The identity
    ``sum(component * weight) == ATET`` holds on the full table.

    Parameters
    ----------
    data : pandas.DataFrame
        Panel data in long (unit x period) form.
    outcome : str
        Name of the dependent-variable column.
    treatment : str
        Name of the 0/1 treatment-indicator column.
    group : str
        Column naming the unit (defines each adoption cohort).
    time : str
        Column naming the period.
    covariates : sequence of str or None, optional
        Additional covariates; ``None`` adds none.

    Returns
    -------
    dict of str to object
        ``"cells"`` (per-cohort ``2x2`` coefficients and weights),
        ``"summary"`` (aggregated components) and ``"atet"``.

    Examples
    --------
    Pseudocode (not executed)::

        decomp = estat_bdecomp(panel, "y", "treated", group="unit", time="year")  # Stata: estat bdecomp
        decomp["summary"]
    """

    frame = data
    for column in (outcome, treatment, group, time):
        if column not in frame.columns:
            raise ConsistencyError(
                f"estat bdecomp: column {column!r} not found in data"
            )

    adoption: "dict[Any, Any]" = {}
    for unit, rows in frame.groupby(group, sort=True):
        treated_rows = rows[rows[treatment] > 0.5]
        adoption[unit] = None if treated_rows.empty else treated_rows[time].min()
    cohorts = sorted({value for value in adoption.values() if value is not None})
    if len(cohorts) < 2:
        raise ConsistencyError(
            "estat bdecomp: treatment times do not vary (Stata raises the same error); "
            "the decomposition needs at least two adoption cohorts"
        )

    def _change(units: "list[Any]", boundary: Any) -> float:
        """Mean at or after ``boundary`` minus mean before it, over the given units."""

        subset = frame[frame[group].isin(units)]
        after = subset[subset[time] >= boundary][outcome].to_numpy(dtype=float)
        before = subset[subset[time] < boundary][outcome].to_numpy(dtype=float)
        if after.size == 0 or before.size == 0:
            raise ConsistencyError(
                f"estat bdecomp: no observations on one side of {boundary} for the "
                "selected cohorts; the decomposition is not identified"
            )
        return float(after.mean() - before.mean())

    def _change_in(units: "list[Any]", lower: Any, upper: Any) -> float:
        """Mean over [lower, upper) minus mean before ``lower``, for the cohort-pair cells.

        MEASURED: `4 vs 7` is .46307896 only under this windowed form. Computing both cohorts on their OWN
        boundaries (4 for the early group, 4 for the late one) gives .16982736, and using the late boundary
        for both gives -.28165083; the shared window [4, 7) is what reproduces Stata.
        """

        subset = frame[frame[group].isin(units)]
        inside = subset[(subset[time] >= lower) & (subset[time] < upper)][outcome]
        before = subset[subset[time] < lower][outcome]
        if inside.size == 0 or before.size == 0:
            raise ConsistencyError(
                f"estat bdecomp: no observations in the window [{lower}, {upper}) for the "
                "selected cohorts; the decomposition is not identified"
            )
        return float(np.asarray(inside, dtype=float).mean() - np.asarray(before, dtype=float).mean())

    never = [unit for unit, value in adoption.items() if value is None]
    units_by_cohort = {
        cohort: [unit for unit, value in adoption.items() if value == cohort]
        for cohort in cohorts
    }
    # THE WEIGHTS ARE TRANSCRIBED FROM __did_bdecomp.ado:279-378, not equal weights.
    #
    # The ado de-means the treatment indicator BOTH WAYS (panel and period) and takes
    #
    #     V_hat_D = r(Var) * (N-1)/N        # i.e. the population variance of W_tilde
    #
    # then builds each cell's weight from sample shares and a time share:
    #
    #     treated vs never:   n_kU = n_k/(n_k+n_U);  V_D = n_kU(1-n_kU)*Dbar_k*(1-Dbar_k)
    #                         weight = (n_k+n_U)^2 * V_D / V_hat_D
    #     earlier vs later:   n_kl = n_k/(n_k+n_l)
    #                         DD_k = (D_k-D_l)/(1-D_l) * (1-D_k)/(1-D_l)
    #                         weight_E = ((n_k+n_l)*(1-D_l))^2 * n_kl(1-n_kl)*DD_k / V_hat_D
    #
    # VERIFIED on StataNow 19.5 (40 units x 10 periods, cohorts 4 and 7 plus never-treated):
    #     .32558140 / .37209302 / .12956811 / .17275748   against Stata's
    #     .325581   / .372093   / .129568   / .172757
    #
    # THE FACTOR I FIRST MISSED was ``(1 - D_l)`` inside ``((n_k+n_l)*(1-D_l))^2``: without it the
    # earlier-vs-later weight comes out .42593066 instead of .129568.

    _w = frame[treatment].to_numpy(dtype=float)
    _panel_mean = frame.groupby(group, sort=True)[treatment].transform("mean").to_numpy()
    _period_mean = frame.groupby(time, sort=True)[treatment].transform("mean").to_numpy()
    _w_tilde = _w - _panel_mean - _period_mean + float(_w.mean())
    _v_hat_d = float(np.var(_w_tilde, ddof=0))
    if not np.isfinite(_v_hat_d) or _v_hat_d <= 0.0:
        raise ConsistencyError(
            "estat bdecomp: the treatment indicator has no within-variation after "
            "removing panel and period means, so the weights are undefined"
        )
    _n_units = float(len(adoption))
    _n_never = float(len(never)) / _n_units
    _n_cohort = {
        cohort: float(len(units_by_cohort[cohort])) / _n_units for cohort in cohorts
    }

    def _d_bar(cohort: Any) -> float:
        """Share of the ``time >= cohort`` window over that cohort's own rows plus the never-treated rows."""

        selected = frame[group].isin(units_by_cohort[cohort] + never)
        return float(
            (frame.loc[selected, time] >= cohort).to_numpy(dtype=float).mean()
        )
    # THE COMPONENTS ARE `areg` COEFFICIENTS, NOT MEAN DIFFERENCES.
    #
    # __did_bdecomp.ado:216-260 fits THREE separate regressions and reads _b[W] from each:
    #
    #   T vs C : areg y i.time W if (ttime==z|ttime==0), absorb(panel)
    #   E vs L : areg y i.time W if (ttime==t|ttime==w) & timevar < w, absorb(panel)
    #   L vs E : areg y i.time W if (ttime==t|ttime==w) & timevar >= t, absorb(panel)
    #
    # My earlier mean-difference form reproduced the T-vs-C cells (they coincide on this fixture) but NOT the pair
    # cells, which is why `7 vs 4` came out as -.46307896 against Stata's .51319031.
    #
    # VERIFIED on StataNow 19.5 (40 x 10, cohorts 4 and 7 plus never-treated): .58557932, .59942832, .46307896,
    # .51319031 -- all four exact with this formulation.

    def _areg_treatment_effect(selected: "pd.DataFrame") -> float:
        """The within (panel fixed effect) coefficient on the treatment indicator, with period dummies."""

        period_dummies = pd.get_dummies(
            selected[time], prefix="_period", drop_first=True
        ).to_numpy(dtype=float)
        indicator = selected[treatment].to_numpy(dtype=float)
        response = selected[outcome].to_numpy(dtype=float)
        unit_codes = selected[group].to_numpy()

        def _within(values):
            array = np.asarray(values, dtype=float)
            if array.ndim == 1:
                array = array.reshape(-1, 1)
            out = np.empty_like(array)
            for column in range(array.shape[1]):
                series = pd.Series(array[:, column])
                means = series.groupby(unit_codes, sort=False).transform("mean")
                out[:, column] = array[:, column] - np.asarray(means, dtype=float)
            return out

        pieces = []
        if period_dummies.shape[1]:
            pieces.append(_within(period_dummies))
        pieces.append(_within(indicator.reshape(-1, 1)))
        design = np.column_stack(pieces)
        # `_within` returns a 2-D array, so flatten the response to keep the coefficients one-dimensional.
        coefficients = np.linalg.lstsq(
            design, _within(response).reshape(-1), rcond=None
        )[0]
        return float(coefficients[-1])

    cells: "list[dict[str, Any]]" = []
    if never:
        for cohort in cohorts:
            treated = units_by_cohort[cohort]
            n_k = _n_cohort[cohort]
            n_ku = n_k / (n_k + _n_never)
            d_bar = _d_bar(cohort)
            v_d = n_ku * (1.0 - n_ku) * d_bar * (1.0 - d_bar)
            selected = frame[frame[group].isin(treated + never)]
            cells.append(
                {
                    "comparison": f"cohort {cohort} vs never treated",
                    "component": _areg_treatment_effect(selected),
                    "weight": float((n_k + _n_never) ** 2 * v_d / _v_hat_d),
                }
            )
    for index, early in enumerate(cohorts[:-1]):
        late = cohorts[index + 1]
        early_units = units_by_cohort[early]
        late_units = units_by_cohort[late]
        n_k = _n_cohort[early]
        n_l = _n_cohort[late]
        n_kl = n_k / (n_k + n_l)
        d_k = _d_bar(early)
        d_l = _d_bar(late)
        pair = frame[frame[group].isin(early_units + late_units)]
        # earlier vs later: the SAME two cohorts, restricted to periods before the later adoption.
        before_late = pair[pair[time] < late]
        early_component = _areg_treatment_effect(before_late)
        dd_k = (d_k - d_l) / (1.0 - d_l) * (1.0 - d_k) / (1.0 - d_l)
        weight_early = (
            ((n_k + n_l) * (1.0 - d_l)) ** 2
            * n_kl
            * (1.0 - n_kl)
            * dd_k
            / _v_hat_d
        )
        cells.append(
            {
                "comparison": f"{early} vs {late}",
                "component": early_component,
                "weight": float(weight_early),
            }
        )
        # later vs earlier: the same pair restricted to periods from the earlier adoption onward.
        from_early = pair[pair[time] >= early]
        late_component = _areg_treatment_effect(from_early)
        dd_l = d_l / d_k * (d_k - d_l) / d_k
        weight_late = (
            ((n_k + n_l) * d_k) ** 2 * n_kl * (1.0 - n_kl) * dd_l / _v_hat_d
        )
        cells.append(
            {
                "comparison": f"{late} vs {early}",
                "component": late_component,
                "weight": float(weight_late),
            }
        )


    summary: "list[dict[str, Any]]" = []
    never_cells = [c for c in cells if "vs never treated" in c["comparison"]]
    if never_cells:
        weight = sum(cell["weight"] for cell in never_cells)
        component = (
            sum(cell["component"] * cell["weight"] for cell in never_cells) / weight
            if weight
            else 0.0
        )
        summary.append(
            {
                "comparison": "Treated vs never treated",
                "component": float(component),
                "weight": float(weight),
            }
        )
    for cell in cells:
        if "vs never treated" in cell["comparison"]:
            continue
        summary.append(dict(cell))

    atet = sum(cell["component"] * cell["weight"] for cell in cells)
    return {
        "atet": float(atet),
        "cohorts": cohorts,
        "never_treated": len(never),
        "nobs": int(len(frame)),
        "groups": int(len(adoption)),
        "summary": summary,
        "cells": cells,
    }
