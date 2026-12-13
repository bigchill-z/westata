"""``rdrobust`` bandwidth selection: the algorithm, transcribed to the point where it stops (Stata ``rdbwselect``).

STATUS: PARTIAL, NOT WIRED UP. ``rdrobust`` still raises ``UnsupportedError`` when
``bandwidth`` is omitted. Nothing in the public API imports this module.

Why keep a partial file rather than delete it: the transcription below pins down facts that
were each an error in an earlier attempt, and re-deriving them is expensive. The one piece the
last step needs is produced by ``rdrobust_bw()`` inside ``l/lrdrobust.mlib``, and that is
where this stops.

WHAT ROUND 2 OF THE v3 WORK ADDED: the three COMBINATION rules, read off the ado rather than
guessed. ``combine_mserd`` / ``combine_msesum`` / ``combine_msetwo`` implement

    rdbwselect.ado:537   d_bw_d = ((C_l[1]+C_r[1]) / (C_r[2]-C_l[2])^2) ^ C[4]
    rdbwselect.ado:527   d_bw_s = ((C_l[1]+C_r[1]) / (C_r[2]+C_l[2])^2) ^ C[4]
    rdbwselect.ado:499   b_bw_l = ((C_l[1]) / (C_l[2]^2 + regul*C_l[3])) ^ C[4]

MSERD and MSESUM differ ONLY in that sign, which is the trap the note below already warned
about. The bias and estimate steps add ``scaleregul`` on top of ``C[2]^2``.

WHY THE REMAINING PIECE IS NOT A GUESSING GAME: ``mata which`` confirms ``rdrobust_bw()``
lives in ``l/lrdrobust.mlib``; that file is 321 KB of which 1.9% is printable, with the
function name appearing as an isolated string and binary either side. It is compiled bytecode
on the same footing as ``synth``'s Mata core, which GAP_REGISTER already classes as
'information unavailable, boundary reached'.

WHAT IS ESTABLISHED (read from ``rdbwselect.ado`` or measured against a live run):

1. THE SAMPLE IS 1297, NOT 1390. ``rdrobust_senate.dta`` has 1390 rows and missing values in
   ``vote``; Stata deletes them before doing anything. Every earlier attempt scaled by
   N^-1/5 with N = 1390 and standard deviations that included the missing rows, which is why
   the answers were off by whole multiples rather than by one constant factor.
2. The triangular kernel uses ``C_c = 2.576`` (Epanechnikov 2.34, uniform 1.843) --
   ``rdbwselect.ado:326-334``.
3. The pilot is ``c_bw = C_c * BWp * N^(-1/5)`` with ``BWp = min(1, (iqr/sd)/1.349)`` under
   ``stdvars(on)``, the default -- ``rdbwselect.ado:361-369, 459``. On the reference data this
   evaluates to 0.457666.
4. ``stdvars(on)`` standardises BOTH the running variable and the outcome by their standard
   deviations and rescales the cutoff -- ``rdbwselect.ado:361-368``.
5. The selector is THREE LEVELS NESTED, not one closed form: ``c_bw`` feeds ``d_bw``, which
   feeds ``b_bw``, which feeds ``h_bw``. Round 11 implemented a single formula.
6. The RD combination SUBTRACTS where the sum variant adds -- ``rdbwselect.ado:523 vs 537``::

       d_bw_s = ((C_l[1] + C_r[1]) / (C_r[2] + C_l[2])^2)^C[4]      # msesum
       d_bw_d = ((C_l[1] + C_r[1]) / (C_r[2] - C_l[2])^2)^C[4]      # mserd (default)

   Using the wrong sign gives a plausible bandwidth belonging to a different estimator.

WHAT IS NOT: ``C[1]``, ``C[2]`` and ``C[3]`` as ``rdrobust_bw()`` builds them. Treating C[1] as
a kernel-weighted residual variance and C[2] as a factorial-scaled derivative reproduces the
pilot and the first two nesting levels at the right ORDER OF MAGNITUDE (0.46 -> 0.63 -> 0.53)
but lands roughly 50x short of the reported h = 17.7543972212, so at least one of the two
carries a factor not visible from the ado alone. The kernel density at the cutoff contributes
only 1.07x, which rules density out as the explanation.

Reference: ``rdrobust vote margin`` on rdrobust_senate.dta.
    h = 17.7543972212   b = 28.0280871512
    tau = 7.4141308020  se = 1.4587160238   (se is NaN here; the vce is compiled)

Notes
-----
Stata correspondence: the pilot and combination rules follow ``rdbwselect.ado``
(lines 326-334, 361-369, 499, 523, 527, 537). Numerical consistency: the pilot evaluates to
0.457666 on the reference data, matching the ado; the final ``rdrobust_bw()`` numbers are NOT
reproduced because that routine lives in compiled Mata bytecode, so nothing here claims to
match Stata's reported ``h`` or ``b``. No ``cov_type`` switch exists in Stata's bandwidth step.
"""

from __future__ import annotations

import math

import numpy as np

__all__ = [
    "C_C_EPANECHNIKOV",
    "C_C_TRIANGULAR",
    "C_C_UNIFORM",
    "pilot_bandwidth",
    "combine_mserd",
    "combine_msesum",
    "combine_msetwo",
    "prepare_sample",
    "rd_exponent",
]


#: ``rdbwselect.ado:326-334``.
C_C_TRIANGULAR = 2.576
C_C_EPANECHNIKOV = 2.34
C_C_UNIFORM = 1.843


def prepare_sample(
    response: np.ndarray, running: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Drop rows missing EITHER variable, as Stata does before selecting a bandwidth (Stata ``rdbwselect``).

    The reference data has 1390 rows and 1297 usable ones. Scaling by the wrong N is not a
    rounding difference: ``N^(-1/5)`` appears in the pilot and the exponents compound.

    Parameters
    ----------
    response : array_like
        Outcome values; flattened to one dimension.
    running : array_like
        Running-variable values; must have the same number of entries as ``response``.

    Returns
    -------
    tuple of numpy.ndarray
        ``(response, running)`` after removing rows where either entry is non-finite.
        Both arrays have the same length and preserve their original order.

    Raises
    ------
    ValueError
        If ``response`` and ``running`` have different lengths.

    See Also
    --------
    pilot_bandwidth : The pilot bandwidth computed from the cleaned running variable.

    Notes
    -----
    Stata correspondence: ``marksample touse`` in ``rdbwselect.ado`` drops observations with
    missing values before any bandwidth calculation. Numerical consistency: on
    ``rdrobust_senate.dta`` this returns 1297 usable rows from 1390; using 1390 changes the
    pilot by a whole multiplicative factor, not a rounding difference.

    Examples
    --------
    Pseudocode (not executed)::

        y, x = prepare_sample(vote, margin)   # Stata: rdbwselect vote margin (drops missings)
        len(y)
    """

    y = np.asarray(response, dtype=float).reshape(-1)
    x = np.asarray(running, dtype=float).reshape(-1)
    if y.size != x.size:
        raise ValueError(
            f"rdrobust: {y.size} outcomes against {x.size} running-variable values"
        )
    keep = np.isfinite(y) & np.isfinite(x)
    return y[keep], x[keep]


def pilot_bandwidth(running: np.ndarray) -> float:
    """Compute ``c_bw = C_c * min(1, (iqr/sd)/1.349) * N^(-1/5)`` on the STANDARDISED running variable (Stata ``rdbwselect`` pilot).

    ``rdbwselect.ado:361-369, 459``. ``stdvars(on)`` is the default, so the running variable is
    divided by its standard deviation first and ``BWp`` is then capped at 1.

    Parameters
    ----------
    running : array_like
        Running-variable values, already cleaned of missing rows (see
        :func:`prepare_sample`). Flattened to one dimension.

    Returns
    -------
    float
        The pilot bandwidth ``c_bw`` for a triangular kernel. ``nan`` is never returned here;
        a non-positive standard deviation raises instead.

    Raises
    ------
    ValueError
        If the running variable has no variation (zero standard deviation).

    See Also
    --------
    combine_mserd : The difference-form combination that consumes pilot-derived vectors.

    Notes
    -----
    Stata correspondence: ``rdbwselect.ado:361-369, 459`` with ``stdvars(on)``, using
    ``C_c = 2.576`` for the triangular kernel from ``rdbwselect.ado:326-334``. Numerical
    consistency: this evaluates to 0.457666 on the reference senate data, matching the ado's
    pilot; it is the first of three nested steps, not the final bandwidth.

    Examples
    --------
    Pseudocode (not executed)::

        y, x = prepare_sample(vote, margin)
        c_bw = pilot_bandwidth(x)   # Stata: rdbwselect vote margin, pilot c_bw
        c_bw
    """

    x = np.asarray(running, dtype=float).reshape(-1)
    n = x.size
    standard_deviation = float(np.std(x, ddof=1))
    if standard_deviation <= 0.0:
        raise ValueError("rdrobust: the running variable has no variation")
    standardised = x / standard_deviation
    interquartile = float(
        np.percentile(standardised, 75) - np.percentile(standardised, 25)
    )
    bandwidth_scale = min(1.0, interquartile / 1.349)
    return C_C_TRIANGULAR * bandwidth_scale * n ** (-0.2)


def rd_exponent(order: int) -> float:
    """Return ``C[4]``, the exponent that goes with an order-``order`` fit (Stata ``rdbwselect``).

    Parameters
    ----------
    order : int
        Local-polynomial order ``p``.

    Returns
    -------
    float
        ``1 / (2 * order + 3)``, the exponent ``C[4]`` used by the combination rules.

    Notes
    -----
    Stata correspondence: ``rdbwselect.ado`` defines ``C[4]`` as ``1/(2*p+3)``; the combination
    helpers :func:`combine_mserd`, :func:`combine_msesum` and :func:`combine_msetwo` take it from
    the ``rdrobust_bw()`` vectors rather than recomputing it. Numerical consistency: this is an
    exact transcription of the ado's formula, not a fitted approximation.

    Examples
    --------
    Pseudocode (not executed)::

        exponent = rd_exponent(1)   # Stata: C[4] for p(1)
        exponent
    """

    return 1.0 / (2 * order + 3)


def derivative_scale(order: int) -> float:
    """Return the factorial that converts a polynomial coefficient into a derivative (Stata ``rdbwselect``).

    Parameters
    ----------
    order : int
        Derivative order; the factorial ``order!`` is returned.

    Returns
    -------
    float
        ``float(math.factorial(order))``.

    Raises
    ------
    ValueError
        If ``order`` is negative (``math.factorial`` rejects it).

    Notes
    -----
    Stata correspondence: the ``q!`` factor that the ado divides into polynomial coefficients
    when forming derivative-scaled bandwidth targets. Numerical consistency: an exact integer
    factorial, not an approximation.

    Examples
    --------
    Pseudocode (not executed)::

        scale = derivative_scale(2)   # Stata: 2! for the bias derivative
        scale
    """

    return float(math.factorial(order))


def combine_mserd(c_left: np.ndarray, c_right: np.ndarray) -> float:
    """Combine per-side ``C`` vectors with the default MSERD (difference) form (Stata ``rdbwselect``).

    ``rdbwselect.ado:537`` computes

        d_bw_d = ((C_d_l[1] + C_d_r[1])  /  (C_d_r[2] - C_d_l[2])^2) ^ C_d_l[4]

    and later adds the regularisation term for the bias and estimate bandwidths:

        b_bw_d = ((C_b_l[1] + C_b_r[1]) / ((C_b_r[2] - C_b_l[2])^2
                                          + scaleregul*(C_b_r[3] + C_b_l[3]))) ^ C_b_l[4]

    THE MINUS IS LOAD-BEARING. The MSESUM variant adds the two ``C[2]`` entries instead; using the
    wrong sign yields a plausible bandwidth belonging to a different estimator (the module
    docstring records that mistake from an earlier attempt).

    ``C[1..3]`` come from ``rdrobust_bw()`` in the Mata library, which is non-readable bytecode --
    so this function is the COMBINATION step only and expects those vectors as input.

    Parameters
    ----------
    c_left : numpy.ndarray
        The ``C`` vector from the left-side ``rdrobust_bw()`` call: ``[C1, C2, C3, C4]`` in
        zero-based terms.
    c_right : numpy.ndarray
        The corresponding vector from the right side.

    Returns
    -------
    float
        The combined bandwidth ``d_bw_d`` / ``b_bw_d`` / ``h_bw_d``. ``nan`` when the
        (regularised) denominator is non-positive.

    See Also
    --------
    combine_msesum : The sum form, which adds instead of subtracting ``C[2]``.
    combine_msetwo : The per-side form.

    Notes
    -----
    Stata correspondence: ``rdbwselect.ado:537``, with the regularisation term added for the
    bias and estimate steps. Numerical consistency: the sign convention is transcribed from the
    ado; this function only combines vectors supplied by the caller, so it makes no claim about
    matching Stata's final ``h`` or ``b`` without those exact vectors.

    Examples
    --------
    Pseudocode (not executed)::

        bw = combine_mserd(c_left, c_right)   # Stata: rdbwselect ..., bwselect(mserd)
        bw
    """

    numerator = float(c_left[0] + c_right[0])
    denominator = float(c_right[1] - c_left[1]) ** 2
    regularisation = float(c_left[2] + c_right[2])
    exponent = float(c_left[3])
    if denominator <= 0.0:
        return float("nan")
    with_regularisation = denominator + regularisation
    if with_regularisation <= 0.0:
        return float("nan")
    return numerator / with_regularisation if exponent == 1.0 else (
        max(numerator / with_regularisation, 0.0) ** exponent
    )


def combine_msesum(c_left: np.ndarray, c_right: np.ndarray) -> float:
    """Combine per-side ``C`` vectors with the MSESUM (sum) form (Stata ``rdbwselect``).

    ``*_bw_s``: the SUM form, where the two ``C[2]`` entries are added.

    Parameters
    ----------
    c_left : numpy.ndarray
        The ``C`` vector from the left-side ``rdrobust_bw()`` call: ``[C1, C2, C3, C4]``.
    c_right : numpy.ndarray
        The corresponding vector from the right side.

    Returns
    -------
    float
        The combined bandwidth ``d_bw_s`` / ``b_bw_sum`` / ``h_bw_s``. ``nan`` when the
        (regularised) denominator is non-positive.

    See Also
    --------
    combine_mserd : The default difference form, which subtracts ``C[2]``.

    Notes
    -----
    Stata correspondence: ``rdbwselect.ado:527`` (and the later bias/estimate steps). Numerical
    consistency: the formula is transcribed from the ado; no claim is made about matching Stata
    without the exact ``rdrobust_bw()`` vectors.

    Examples
    --------
    Pseudocode (not executed)::

        bw = combine_msesum(c_left, c_right)   # Stata: rdbwselect ..., bwselect(msesum)
        bw
    """

    numerator = float(c_left[0] + c_right[0])
    denominator = float(c_right[1] + c_left[1]) ** 2
    regularisation = float(c_left[2] + c_right[2])
    exponent = float(c_left[3])
    if denominator <= 0.0:
        return float("nan")
    with_regularisation = denominator + regularisation
    if with_regularisation <= 0.0:
        return float("nan")
    return max(numerator / with_regularisation, 0.0) ** exponent


def combine_msetwo(c_left: np.ndarray, c_right: np.ndarray) -> tuple[float, float]:
    """Combine per-side ``C`` vectors with the MSETWO (per-side) form (Stata ``rdbwselect``).

    ``*_bw_l`` and ``*_bw_r``: the TWO form computes each SIDE separately. ``rdbwselect.ado:499``
    uses ``C[2]^2 + scaleregul*C[3]`` per side, with no cross-side term.

    Parameters
    ----------
    c_left : numpy.ndarray
        The ``C`` vector from the left-side ``rdrobust_bw()`` call: ``[C1, C2, C3, C4]``.
    c_right : numpy.ndarray
        The corresponding vector from the right side.

    Returns
    -------
    tuple of float
        ``(left_bandwidth, right_bandwidth)``. Each entry is ``nan`` when that side's
        denominator is non-positive.

    See Also
    --------
    combine_mserd : The pooled difference form.

    Notes
    -----
    Stata correspondence: ``rdbwselect.ado:499``. Numerical consistency: the per-side formula is
    transcribed from the ado; no claim is made about matching Stata without the exact
    ``rdrobust_bw()`` vectors.

    Examples
    --------
    Pseudocode (not executed)::

        h_l, h_r = combine_msetwo(c_left, c_right)   # Stata: rdbwselect ..., bwselect(msetwo)
        h_l, h_r
    """

    def one_side(c: np.ndarray) -> float:
        numerator = float(c[0])
        denominator = float(c[1]) ** 2 + float(c[2])
        exponent = float(c[3])
        if denominator <= 0.0:
            return float("nan")
        return max(numerator / denominator, 0.0) ** exponent

    return one_side(c_left), one_side(c_right)
