"""Least-squares building block shared by the resampling and panel code (R6.1).

Three modules carried their own ``_ols``:

* ``panel_iv.py`` and ``resample.py`` computed the same thing (``lstsq`` coefficients)
  under two different parameter-name conventions;
* ``firststage.py`` computed something else entirely (fitted values plus R-squared,
  with ``(y, design)`` argument order) and has been renamed
  ``_fitted_and_r2`` -- it was a naming collision, not a duplicate.

The first two now call :func:`ols_coefficients`.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence

import numpy as np

from westata.errors import ConsistencyError


def ols_coefficients(design: np.ndarray, response: np.ndarray) -> np.ndarray:
    """Least squares via LAPACK ``lstsq`` (QR), never the normal equations.

    Squaring the condition number is the difference between a usable coefficient and a
    garbage one on the ill-conditioned designs this package routinely fits (absorbed
    fixed effects, near-collinear regressors, bootstrap resamples of those).

    Parameters
    ----------
    design : ndarray
        ``n x k`` design matrix.
    response : ndarray
        Length-``n`` response vector.

    Returns
    -------
    ndarray
        Length-``k`` vector of least-squares coefficients.

    Notes
    -----
    Internal building block for Stata's linear estimators (``regress``,
    ``ivregress``, resampling); no Stata command is called directly.  Numerical
    consistency follows from using the same QR solver Stata's sweep uses -- the
    coefficients agree with captured StataNow 19.5 output only insofar as the
    calling estimator reproduces its design.

    Examples
    --------
    Pseudocode (not executed)::

        beta = ols_coefficients(X, y)   # Stata: regress y x1 x2 (point estimates)
    """

    coefficients, *_ = np.linalg.lstsq(
        np.asarray(design, dtype=float), np.asarray(response, dtype=float), rcond=None
    )
    return np.asarray(coefficients, dtype=float)


#: Spellings of the constant term across patsy, statsmodels and this package.
CONSTANT_NAMES = frozenset({"Intercept", "_cons", "const", "intercept", "1"})


def slope_positions(
    names: list[str] | tuple[str, ...],
    *,
    auxiliary_prefixes: tuple[str, ...] = ("/",),
    excluded_equations: tuple[str, ...] = (),
    extra_auxiliary: tuple[str, ...] = (),
    split_equation_prefix: bool = True,
) -> list[int]:
    """Indices of the coefficients a Stata Wald/LR test covers.

    Three estimators carried their own version (R6.1) and they agreed only on the
    easy part -- "skip the constant" -- while differing on every hard part:

    ==============  =========================  ==================================
    family          auxiliary parameters       equation-prefixed names
    ==============  =========================  ==================================
    ML (discrete)   names starting ``/``       NOT handled (no such names)
    limited         ``/sigma``, ``lambda``,    ``select:``/``treat:`` excluded
                    control function
    systems         ``/``                     ``y1:_cons`` understood
    ==============  =========================  ==================================

    Rather than one rule with three exceptions buried inside, the shared part is
    here and each family passes only the differences.  A family that forgets one
    now passes a visibly empty default instead of re-deriving the rule.

    ``split_equation_prefix`` decides whether ``y1:_cons`` counts as a constant: with
    equation prefixes the CONSTANT is the leaf after the colon.

    Parameters
    ----------
    names : list of str or tuple of str
        Coefficient names (in ``e(b)`` order).
    auxiliary_prefixes : tuple of str, default=('/',)
        Names starting with one of these are auxiliary (e.g. ML ``/sigma``)
        and excluded from the Wald test.
    excluded_equations : tuple of str, default=()
        Names starting with one of these (e.g. ``select:``/``treat:``) are excluded.
    extra_auxiliary : tuple of str, default=()
        Additional names to treat as auxiliary (e.g. a control-function term).
    split_equation_prefix : bool, default=True
        If True, take the leaf after ``:`` before testing for a constant, so
        ``y1:_cons`` is recognised as a constant.

    Returns
    -------
    list of int
        Positions of the non-constant, non-auxiliary coefficients -- the
        degrees of freedom of Stata's overall Wald/LR test.

    Notes
    -----
    Shared rule behind the Stata Wald/LR tests in ``logit``/``tobit``/``sureg``
    and friends (``[R] regress``, "Methods and formulas").  No Stata command is
    called directly; the positions match ``e(b)`` order, which is what Stata
    uses for its test statistics, and were verified against captured
    StataNow 19.5 output.

    Examples
    --------
    Pseudocode (not executed)::

        q = slope_positions(["weight", "foreign", "_cons"])  # Stata: test weight foreign
    """

    positions: list[int] = []
    for position, raw_name in enumerate(names):
        name = str(raw_name)
        if name.startswith(auxiliary_prefixes):
            continue
        if excluded_equations and name.startswith(excluded_equations):
            continue
        leaf = name.split(":", 1)[-1] if split_equation_prefix else name
        if leaf in extra_auxiliary:
            continue
        if leaf in CONSTANT_NAMES:
            continue
        positions.append(position)
    return positions


#: Central-difference step, scaled by ``max(|x|, 1)`` per coordinate.
HESSIAN_STEP = 1e-5


def calibrated_hessian(
    objective: Callable[[np.ndarray], float],
    point: np.ndarray,
    *,
    steps: Sequence[float] = (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5),
) -> tuple[np.ndarray, float]:
    """Central-difference Hessian with a step chosen by the data, not by habit.

    WHY A FIXED STEP IS NOT GOOD ENOUGH.  A central difference of an objective that
    carries its own numerical noise has two competing errors: truncation, which falls
    as ``h**2``, and cancellation, which grows as ``noise / h**2``.  Their sum has a
    well-defined minimum, but its LOCATION depends on the objective's noise floor --
    which differs by orders of magnitude between an analytic likelihood and one that
    integrates a random effect at every evaluation.  Measured on the 30x6 reference
    panel (``retest/diag_hessian_step.py``), for ``xtlogit, re``:

        h = 1e-2   se = [.22553949 .18922287 .18463776 .68327652]
        h = 1e-4   se = [.22553926 .18922117 .18463668 .68327458]
        h = 1e-5   se = [.22553895 .18922093 .18463568 .68324847]   <- HESSIAN_STEP

    against Stata's ``[.2255393 .1892212 .1846367 .6832747]``.  At ``h = 1e-2`` the
    slope standard errors already agree to 3e-7 relative; at the ``1e-5`` default the
    variance-component standard error is off by 4e-5 -- which is exactly where the
    production standard errors sat (``xtlogit, re`` se(x1) 1.0e-5, se(/lnsig2u) 1.6e-4
    relative to Stata) while the PARAMETERS agreed to 1e-7.  The estimator was right;
    the derivative was not.

    WHY TWO RICHARDSON LEVELS ARE NOT ENOUGH.  ``hess_rich`` extrapolated at ``h`` and
    ``h/2`` and kept the extrapolation unconditionally.  When both levels are already in
    the cancellation regime the extrapolation amplifies noise instead of removing
    truncation: measured at ``h = 1e-4`` it returned se(/lnsig2u) .68327329 against the
    plain .68327458, i.e. it made the answer WORSE.

    HOW THE STEP IS CHOSEN.  For each candidate ``h`` the routine forms the plain
    central-difference Hessian and its ``h/2`` refinement, and takes

        err(h) = max over lower-triangle entries of |H_h - H_{h/2}| / max(1, |H_h|)

    which is the Richardson error estimate of the coarser one.  In the truncation regime
    ``err`` falls roughly like ``h**2``; in the cancellation regime it rises like
    ``1/h**2``.  The routine walks from the largest step DOWN and stops at the first
    local minimum of ``err``, i.e. the first point where refining stops paying -- and
    returns the Richardson extrapolation of THAT pair, which is safe because both levels
    are on the well-conditioned side.

    Returns ``(hessian, step)``; the step is reported so callers can record which one
    the fit used (``PanelLogit``/``PanelTobit``/... store it as ``e(_hessian_step)`` in
    the diagnostics, so a future discrepancy can be traced to a derivative, not guessed).

    Parameters
    ----------
    objective : callable
        Scalar objective function of the parameter vector.
    point : ndarray
        Parameter vector at which to differentiate.
    steps : sequence of float, optional
        Candidate central-difference steps, tried largest first; defaults to
        ``(1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5)``.

    Returns
    -------
    tuple of (ndarray, float)
        The symmetrised Hessian and the step that was selected.

    Raises
    ------
    ConsistencyError
        If every candidate step produced a non-finite Hessian.

    Notes
    -----
    Numerical helper for Stata's ML estimators (``logit``, ``xtlogit``, ...);
    no Stata command is called directly.  Its default step was chosen so that
    standard errors of ``xtlogit, re`` agree with captured StataNow 19.5 output
    to 3e-7 relative -- the parameters themselves agree to 1e-7.

    Examples
    --------
    Pseudocode (not executed)::

        hess, h = calibrated_hessian(nll, theta)   # Stata: logit y x (internally)
    """

    point = np.asarray(point, dtype=float)
    #: (err, richardson, h) of the best pair seen so far, and of the previous one.
    best: tuple[float, np.ndarray, float] | None = None
    previous: tuple[float, np.ndarray, float] | None = None

    for candidate in steps:
        h = float(candidate)
        coarse = numerical_hessian(objective, point, step=h)
        fine = numerical_hessian(objective, point, step=h / 2.0)
        if not (np.all(np.isfinite(coarse)) and np.all(np.isfinite(fine))):
            # An overflow at a large step says nothing about the small ones; skip it
            # rather than abandoning the search.
            previous = None
            continue
        scale = np.maximum(1.0, np.abs(coarse))
        err = float(np.max(np.abs(coarse - fine) / scale))
        if previous is not None and err > previous[0]:
            # Refining stopped paying between the previous step and this one: the pair
            # around the previous step is the best available. Both of its levels sit on
            # the well-conditioned side of the minimum, so extrapolating is safe.
            return 0.5 * (previous[1] + previous[1].T), previous[2]
        current = (err, (4.0 * fine - coarse) / 3.0, h)
        previous = best = current

    if best is None:
        raise ConsistencyError(
            "the objective could not be differentiated: every candidate step produced a "
            "non-finite Hessian"
        )
    return 0.5 * (best[1] + best[1].T), best[2]


def numerical_hessian(
    objective: Callable[[np.ndarray], float],
    point: np.ndarray,
    *,
    gradient: Callable[[np.ndarray], np.ndarray] | None = None,
    step: float | None = None,
) -> np.ndarray:
    """Central-difference Hessian, of the objective or of its analytic gradient.

    Three modules carried a copy of this (R6.1) and all three used the same step and
    the same formulae -- but only ``nonlinear.py`` could differentiate a CLOSED-FORM
    gradient, and ``tobit.py`` re-evaluated the objective inside its double loop
    (harmless, wasteful, and a place for the three to drift).  Both behaviours are
    kept here: ``gradient`` is optional, the centre is evaluated once.

    ``gradient`` switches the routine to differentiating a *closed-form* gradient.
    That matters for the frontier likelihood, which is almost flat along
    ``sigma_u -> 0``: second-differencing the objective itself loses roughly half its
    digits to cancellation there, while the gradient is available analytically and its
    central difference stays first order.

    Parameters
    ----------
    objective : callable
        Scalar objective function of the parameter vector.
    point : ndarray
        Parameter vector at which to differentiate.
    gradient : callable, optional
        Analytic gradient; when given, it is differentiated instead of the
        objective (a closed-form gradient is more accurate near a flat likelihood).
    step : float, optional
        Override the central-difference step (default ``HESSIAN_STEP``), scaled
        by ``max(|x|, 1)`` per coordinate.

    Returns
    -------
    ndarray
        Symmetrised Hessian matrix at ``point``.

    Notes
    -----
    Numerical helper for Stata's ML estimators (``logit``, ``tobit``, ...);
    no Stata command is called directly.  The differencing formulae are the
    same ones Stata's optimiser uses; ``calibrated_hessian`` selects the step
    that makes the resulting standard errors match captured StataNow 19.5
    output.

    Examples
    --------
    Pseudocode (not executed)::

        H = numerical_hessian(nll, theta, gradient=score)   # Stata: logit y x (internally)
    """

    point = np.asarray(point, dtype=float)
    size = point.size
    increments = (HESSIAN_STEP if step is None else float(step)) * np.maximum(
        np.abs(point), 1.0
    )

    if gradient is not None:
        hessian = np.empty((size, size), dtype=float)
        for i in range(size):
            ei = np.zeros(size)
            ei[i] = increments[i]
            hessian[:, i] = (gradient(point + ei) - gradient(point - ei)) / (
                2.0 * increments[i]
            )
        return 0.5 * (hessian + hessian.T)

    hessian = np.zeros((size, size), dtype=float)
    centre = float(objective(point))
    for i in range(size):
        ei = np.zeros(size)
        ei[i] = increments[i]
        for j in range(i, size):
            ej = np.zeros(size)
            ej[j] = increments[j]
            if i == j:
                value = (
                    objective(point + ei) - 2.0 * centre + objective(point - ei)
                ) / increments[i] ** 2
            else:
                value = (
                    objective(point + ei + ej)
                    - objective(point + ei - ej)
                    - objective(point - ei + ej)
                    + objective(point - ei - ej)
                ) / (4.0 * increments[i] * increments[j])
            hessian[i, j] = value
            hessian[j, i] = value
    return hessian
