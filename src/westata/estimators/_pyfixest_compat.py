"""Read PyFixest fitted-model state through ONE version-tolerant door.

Why this module exists
----------------------
``pyproject.toml`` used to say ``pyfixest>=0.30`` with no upper bound, so CI
installed whatever was newest -- 0.70.0 -- while the development machine kept
0.60.0.  PyFixest 0.70 deleted the 0.60 private attributes and replaced them
with typed components, so the SAME source tree passed locally and failed 138
tests in CI with::

    AttributeError: `fit._collin_vars` was a private attribute in pyfixest 0.60
    and is not supported in 0.70.0

That asymmetry is the whole reason CI stayed red for nine days: no local run
could ever see the breakage.

The mapping (verified against pyfixest 0.60.0 and 0.70.0 side by side)
----------------------------------------------------------------------
=================================  ==========================================================
0.60 private attribute             0.70 typed component
=================================  ==========================================================
``fit._collin_vars``               ``fit.collinearity.dropped_coef_names``
``fit._df_t``                      ``fit.variance_covariance.df_t``
``fit._df_k``                      ``fit.variance_covariance.df_k``
``fit._k_fe``                      ``fit.fixef_counts.n_levels_by_fe`` (indexed by effect)
``fit._na_index``                  ``fit.sample_info.dropped_row_index``
``fit._vcov``                      ``fit.variance_covariance.vcov``
``fit._fml``                       ``fit.model.formula``
=================================  ==========================================================

Design rule: every helper tries the modern component FIRST and falls back to the
0.60 private name.  Reading the new API first means a future pyfixest that drops
the compatibility aliases keeps working; the fallback keeps 0.60 supported for
the pinned floor.

Type normalisation is the subtle part.  ``_k_fe`` was a ``pandas.Series``
indexed by ``__fixed_effect__(<var>)``; ``fixef_counts.n_levels_by_fe`` is a
plain tuple of counts.  ``_collin_vars`` was a list/Series; the replacement is a
tuple.  In both cases the two shapes differ enough that returning one or the
other unchanged would break the caller, so each accessor normalises to ONE
documented shape.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

__all__ = [
    "absorbed_regressor_names",
    "dropped_row_index",
    "estimation_frame",
    "fixed_effect_level_counts",
    "parameter_count",
    "residual_df",
    "variance_covariance",
    "within_design",
]


def _component(model: Any, name: str) -> Any | None:
    """One typed component, or ``None`` when this PyFixest does not publish it."""

    return getattr(model, name, None)


def absorbed_regressor_names(model: Any) -> list[str]:
    """Names of regressors dropped for collinearity with absorbed effects (no Stata equivalent).

    Reads the collinear-dropped regressor names out of a fitted PyFixest model
    through one version-tolerant door, trying the typed 0.70 component first
    and falling back to the 0.60 private attribute.  westata uses this when it
    renders a Stata-style high-dimensional fixed-effects result (``reghdfe``),
    where Stata shows a "omitted because of collinearity" note for these names.

    Parameters
    ----------
    model : fitted PyFixest model
        A model fitted under PyFixest 0.60 or 0.70. 0.60 publishes
        ``fit._collin_vars`` (a list/Series of names); 0.70 publishes
        ``fit.collinearity.dropped_coef_names`` (a tuple).

    Returns
    -------
    list of str
        The dropped regressor names; an empty list means nothing was dropped.
        Both source shapes are normalised to a list of ``str``.

    See Also
    --------
    fixed_effect_level_counts : Level counts for the absorbed effects.

    Notes
    -----
    Stata correspondence: none directly. This helper supports westata's
    ``reghdfe``-style reporting, which mirrors Stata's collinearity note for
    absorbed fixed effects. No numerical comparison against Stata applies:
    the helper only normalises state already stored on the fitted model, and
    the mapping was verified against PyFixest 0.60.0 and 0.70.0 side by side.

    Examples
    --------
    Pseudocode (not executed)::

        names = absorbed_regressor_names(fit)   # Stata: (reghdfe collinearity note)
        names  # e.g. ["x1"] or []
    """

    collinearity = _component(model, "collinearity")
    if collinearity is not None:
        names = getattr(collinearity, "dropped_coef_names", None)
        if names is not None:
            return [str(name) for name in names]

    legacy = getattr(model, "_collin_vars", None)
    if legacy is None:
        return []
    return [str(name) for name in legacy]


def variance_covariance(model: Any) -> np.ndarray:
    """Coefficient covariance matrix of a fitted PyFixest model (no Stata equivalent).

    Returns the small-sample-adjusted variance-covariance matrix ``e(V)``,
    trying the typed 0.70 component before the 0.60 private attribute.

    Parameters
    ----------
    model : fitted PyFixest model
        0.60 publishes ``fit._vcov``; 0.70 publishes
        ``fit.variance_covariance.vcov``.

    Returns
    -------
    numpy.ndarray
        The coefficient covariance matrix as a float array.

    See Also
    --------
    residual_df : Reference distribution degrees of freedom paired with this matrix.

    Notes
    -----
    Stata correspondence: this matrix is what westata reports as Stata's
    ``e(V)``. No independent numerical comparison is made here: the helper
    reads the covariance already computed by PyFixest; the 0.60/0.70 mapping
    was verified side by side.

    Examples
    --------
    Pseudocode (not executed)::

        V = variance_covariance(fit)   # Stata: e(V) after reghdfe
        V.shape
    """

    component = _component(model, "variance_covariance")
    if component is not None:
        covariance = getattr(component, "vcov", None)
        if covariance is not None:
            return np.asarray(covariance, dtype=float)
    return np.asarray(model._vcov, dtype=float)


def residual_df(model: Any) -> float:
    """Reference-distribution residual degrees of freedom ``df_t`` (no Stata equivalent).

    Under clustering PyFixest reports ``G - 1`` here, which is why westata
    keeps it separate from ``nobs - rank``; both quantities are needed and
    they differ.

    Parameters
    ----------
    model : fitted PyFixest model
        0.60 publishes ``fit._df_t``; 0.70 publishes
        ``fit.variance_covariance.df_t``.

    Returns
    -------
    float
        The residual degrees of freedom used by the reference distribution
        (``G - 1`` under clustering).

    See Also
    --------
    parameter_count : The counted parameter total ``df_k``.

    Notes
    -----
    Stata correspondence: this is the ``df_r`` that Stata reports under
    ``vce(cluster)`` (``G - 1``). No numerical comparison is made here: the
    helper only reads PyFixest's own value; the 0.60/0.70 mapping was verified
    side by side.

    Examples
    --------
    Pseudocode (not executed)::

        df_t = residual_df(fit)   # Stata: e(df_r) with vce(cluster)
    """

    component = _component(model, "variance_covariance")
    if component is not None:
        value = getattr(component, "df_t", None)
        if value is not None:
            return float(value)
    return float(model._df_t)


def parameter_count(model: Any) -> float | None:
    """Counted parameter total ``df_k`` of a PyFixest fit (no Stata equivalent).

    Parameters
    ----------
    model : fitted PyFixest model
        0.60 publishes ``fit._df_k``; 0.70 publishes
        ``fit.variance_covariance.df_k``.

    Returns
    -------
    float or None
        The counted parameter total, or ``None`` when neither source is
        available (callers keep their "information not recorded" behaviour).

    See Also
    --------
    residual_df : The reference-distribution degrees of freedom ``df_t``.

    Notes
    -----
    Stata correspondence: none directly; this value relates to Stata's
    ``e(rank)``. No numerical comparison is made here: the helper reads
    PyFixest's own count, with the 0.60/0.70 mapping verified side by side.

    Examples
    --------
    Pseudocode (not executed)::

        k = parameter_count(fit)   # Stata: (related to e(rank))
    """

    component = _component(model, "variance_covariance")
    if component is not None:
        value = getattr(component, "df_k", None)
        if value is not None:
            return float(value)
    legacy = getattr(model, "_df_k", None)
    return None if legacy is None else float(legacy)


def fixed_effect_level_counts(model: Any) -> dict[str, int] | None:
    """Absorbed fixed-effect level counts, keyed by effect name (no Stata equivalent).

    Normalises two very different 0.60/0.70 shapes into one dict. A value is
    never invented from an unnamed count: guessing an attribution would be
    worse than reporting "unknown".

    Parameters
    ----------
    model : fitted PyFixest model
        0.60 publishes ``fit._k_fe`` -- a ``Series`` indexed
        ``__fixed_effect__(firm)`` (the wrapper is stripped so callers can
        look a column up directly). 0.70 publishes
        ``fit.fixef_counts.n_levels_by_fe`` -- a tuple of counts paired
        positionally with ``model.fixef`` (a ``+``-joined string).

    Returns
    -------
    dict of str to int, or None
        Effect-name to level-count mapping, or ``None`` when neither source
        shape is available, so callers keep their previous "information not
        recorded" behaviour.

    See Also
    --------
    absorbed_regressor_names : Regressor names dropped for collinearity.

    Notes
    -----
    Stata correspondence: none directly; these are the absorbed-group counts
    behind a ``reghdfe``-style result. No numerical comparison against Stata
    applies: the helper normalises PyFixest's own state, with the two shapes
    verified against PyFixest 0.60.0 and 0.70.0 side by side.

    Examples
    --------
    Pseudocode (not executed)::

        counts = fixed_effect_level_counts(fit)   # Stata: (reghdfe absorbed groups)
        counts  # e.g. {"firm": 100, "year": 20}
    """

    counts = _component(model, "fixef_counts")
    if counts is not None:
        levels = getattr(counts, "n_levels_by_fe", None)
        if levels is not None:
            # `model.fixef` names the absorbed effects in the same order, e.g.
            # "firm" or "firm+year". An unnamed count cannot be attributed to a
            # column, and guessing would be worse than saying "unknown".
            effects = getattr(getattr(model, "model", None), "fixef", None)
            names = [part for part in str(effects or "").split("+") if part]
            values = [int(value) for value in levels]
            if len(names) == len(values):
                return dict(zip(names, values))
            return None

    legacy = getattr(model, "_k_fe", None)
    if legacy is None:
        return None
    try:
        items = list(legacy.items()) if hasattr(legacy, "items") else list(enumerate(legacy))
    except (AttributeError, TypeError, ValueError):
        return None
    normalised: dict[str, int] = {}
    for raw_name, raw_count in items:
        name = str(raw_name)
        if name.startswith("__fixed_effect__(") and name.endswith(")"):
            name = name[len("__fixed_effect__(") : -1]
        normalised[name] = int(raw_count)
    return normalised


def dropped_row_index(model: Any) -> Any | None:
    """Positions of rows PyFixest dropped: missing values and singletons (no Stata equivalent).

    This is the authoritative description of the estimation sample:
    re-deriving it by filtering on "level has more than one row" loses rows,
    because singleton removal interacts across absorbed dimensions and is
    applied iteratively.

    Parameters
    ----------
    model : fitted PyFixest model
        0.60 publishes ``fit._na_index``; 0.70 publishes
        ``fit.sample_info.dropped_row_index``.

    Returns
    -------
    array-like or None
        Positions of the dropped rows, or ``None`` when the model publishes
        neither source.

    See Also
    --------
    estimation_frame : The retained estimation sample.

    Notes
    -----
    Stata correspondence: this is the complement of Stata's ``e(sample)``
    for a ``reghdfe``-style fit. No numerical comparison applies: the helper
    reads PyFixest's own dropped-row record, with the 0.60/0.70 mapping
    verified side by side.

    Examples
    --------
    Pseudocode (not executed)::

        dropped = dropped_row_index(fit)   # Stata: rows outside e(sample)
    """

    sample_info = _component(model, "sample_info")
    if sample_info is not None:
        index = getattr(sample_info, "dropped_row_index", None)
        if index is not None:
            return index
    return getattr(model, "_na_index", None)


def estimation_frame(model: Any) -> pd.DataFrame:
    """PyFixest's own frame for the estimation sample (no Stata equivalent).

    Parameters
    ----------
    model : fitted PyFixest model
        A model whose estimation frame is ``fit._data`` in both 0.60 and 0.70.

    Returns
    -------
    pandas.DataFrame
        The estimation-sample frame, or an empty DataFrame when the model
        does not expose one.

    See Also
    --------
    dropped_row_index : Rows excluded from this sample.

    Notes
    -----
    Stata correspondence: the frame whose rows correspond to Stata's
    ``e(sample)``. No numerical comparison applies: the helper returns
    PyFixest's own stored frame.

    Examples
    --------
    Pseudocode (not executed)::

        frame = estimation_frame(fit)   # Stata: data in e(sample)
        frame.shape
    """

    frame = getattr(model, "_data", None)
    return frame if isinstance(frame, pd.DataFrame) else pd.DataFrame()


def within_design(model: Any) -> np.ndarray:
    """Within-transformed (fixed-effects-removed) design matrix (no Stata equivalent).

    Callers use this to PROVE the fixed effects were absorbed (one column per
    reported coefficient), so it must be the demeaned design and not the raw
    model matrix; substituting the latter would make that check vacuous.

    Parameters
    ----------
    model : fitted PyFixest model
        0.60 publishes ``fit._X`` -- an ``ndarray`` of demeaned regressors;
        0.70 publishes ``fit.within_data.design``.

    Returns
    -------
    numpy.ndarray
        The demeaned design matrix as a float array.

    See Also
    --------
    absorbed_regressor_names : Names absorbed into the fixed effects.

    Notes
    -----
    Stata correspondence: the within transform behind Stata's
    ``reghdfe``/``xtreg, fe`` estimation. No numerical comparison applies:
    the helper returns PyFixest's own demeaned design, with the 0.60/0.70
    mapping verified side by side.

    Examples
    --------
    Pseudocode (not executed)::

        X_within = within_design(fit)   # Stata: demeaned X after reghdfe
        X_within.shape
    """

    within = getattr(model, "within_data", None)
    if within is not None:
        design = getattr(within, "design", None)
        if design is not None:
            return np.asarray(design, dtype=float)
    return np.asarray(model._X, dtype=float)
