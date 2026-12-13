"""Stock-Yogo critical values for the Cragg-Donald statistic: Stata's ``r(mineigcv)``.

Transcribed verbatim from ``ivregress_estat.ado:2483-2641`` (``Calcmineigcv``).

``Calcmineigcv`` selects rows/columns from three hard-coded tables and stacks
them::

    mat `cv' = `relbias' \\ `tsls' \\ `liml'

so the returned matrix is **3 x 4**:

=====================  ==========================================================
row                    four columns
=====================  ==========================================================
1  relative bias       worst-case bias 5%, 10%, 20%, 30%
2  TSLS size           10%, 15%, 20%, 25% worst-case rejection rate
3  LIML size           10%, 15%, 20%, 25%
=====================  ==========================================================

Row selection by the number of endogenous regressors and of excluded instruments
(``ado:2642-2668``):

* ``nendog > 3`` or ``ninst > 30``          -> all missing (``J(2,4,.)`` / ``J(1,4,.)``)
* ``nendog == 1``                           -> columns 1..4
* ``nendog == 2``                           -> columns 5..8
* ``nendog == 3`` (bias table only)         -> columns 9..12
* ``tslsize``/``limlsize`` with ``nendog > 2`` -> missing

The tables are reproduced literally rather than re-derived: they are Stock and
Yogo's published simulation values, and any closed form for them would be an
approximation of an approximation.
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "STOCK_YOGO_RELATIVE_BIAS",
    "STOCK_YOGO_TSLS_SIZE",
    "STOCK_YOGO_LIML_SIZE",
    "mineig_critical_values",
    "MAX_INSTRUMENTS",
]

#: Beyond this many excluded instruments Stata reports no critical values
#: (``ado:2642``).
MAX_INSTRUMENTS = 30

#: Rows = number of excluded instruments (1..30); columns = the eight slots that
#: ``tslssize`` carries -- worst-case rejection 10/15/20/25% at 1 endogenous
#: regressor (1-4) and at 2 (5-8).  ``nan`` marks Stata's ``.``.
STOCK_YOGO_TSLS_SIZE = np.array(
    [
        [16.38, 8.96, 6.66, 5.53, np.nan, np.nan, np.nan, np.nan],
        [19.93, 11.59, 8.75, 7.25, 7.03, 4.58, 3.95, 3.63],
        [22.30, 12.83, 9.54, 7.80, 13.43, 8.18, 6.40, 5.45],
        [24.58, 13.96, 10.26, 8.31, 16.87, 9.93, 7.54, 6.28],
        [26.87, 15.09, 10.98, 8.84, 19.45, 11.22, 8.38, 6.89],
        [29.18, 16.23, 11.72, 9.38, 21.68, 12.33, 9.10, 7.42],
        [31.50, 17.38, 12.48, 9.93, 23.72, 13.34, 9.77, 7.91],
        [33.84, 18.54, 13.24, 10.50, 25.64, 14.31, 10.41, 8.39],
        [36.19, 19.71, 14.01, 11.07, 27.51, 15.24, 11.03, 8.85],
        [38.54, 20.88, 14.78, 11.65, 29.32, 16.16, 11.65, 9.31],
        [40.90, 22.06, 15.56, 12.23, 31.11, 17.06, 12.25, 9.77],
        [43.27, 23.24, 16.35, 12.82, 32.88, 17.95, 12.86, 10.22],
        [45.64, 24.42, 17.14, 13.41, 34.62, 18.84, 13.45, 10.68],
        [48.01, 25.61, 17.93, 14.00, 36.36, 19.72, 14.05, 11.13],
        [50.39, 26.80, 18.72, 14.60, 38.08, 20.60, 14.65, 11.58],
        [52.77, 27.99, 19.51, 15.19, 39.80, 21.48, 15.24, 12.03],
        [55.15, 29.19, 20.31, 15.79, 41.51, 22.35, 15.83, 12.49],
        [57.53, 30.38, 21.10, 16.39, 43.22, 23.22, 16.42, 12.94],
        [59.92, 31.58, 21.90, 16.99, 44.92, 24.09, 17.02, 13.39],
        [62.30, 32.77, 22.70, 17.60, 46.62, 24.96, 17.61, 13.84],
        [64.69, 33.97, 23.50, 18.20, 48.31, 25.82, 18.20, 14.29],
        [67.07, 35.17, 24.30, 18.80, 50.01, 26.69, 18.79, 14.74],
        [69.46, 36.37, 25.10, 19.41, 51.70, 27.56, 19.38, 15.19],
        [71.85, 37.57, 25.90, 20.01, 53.39, 28.42, 19.97, 15.64],
        [74.24, 38.77, 26.71, 20.61, 55.07, 29.29, 20.56, 16.10],
        [76.62, 39.97, 27.51, 21.22, 56.76, 30.15, 21.15, 16.55],
        [79.01, 41.17, 28.31, 21.83, 58.45, 31.02, 21.74, 17.00],
        [81.40, 42.37, 29.12, 22.43, 60.13, 31.88, 22.33, 17.45],
        [83.79, 43.57, 29.93, 23.04, 61.81, 32.75, 22.93, 17.90],
        [86.18, 44.77, 30.74, 23.65, 63.49, 33.61, 23.52, 18.35],
    ],
    dtype=float,
)

#: Rows = excluded instruments; columns 1-4 bias at 1 endogenous regressor,
#: 5-8 at 2, 9-12 at 3 (``ado:2611-2641``).  The first two rows are all ``nan``.
STOCK_YOGO_RELATIVE_BIAS = np.array(
    [
        [np.nan] * 12,
        [np.nan] * 12,
        [13.91, 9.08, 6.46, 5.39, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan],
        [16.85, 10.27, 6.71, 5.34, 11.04, 7.56, 5.57, 4.73, np.nan, np.nan, np.nan, np.nan],
        [18.37, 10.83, 6.77, 5.25, 13.97, 8.78, 5.91, 4.79, 9.53, 6.61, 4.99, 4.30],
        [19.28, 11.12, 6.76, 5.15, 15.72, 9.48, 6.08, 4.78, 12.20, 7.77, 5.35, 4.40],
        [19.86, 11.29, 6.73, 5.07, 16.88, 9.92, 6.16, 4.76, 13.95, 8.50, 5.56, 4.44],
        [20.25, 11.39, 6.69, 4.99, 17.70, 10.22, 6.20, 4.73, 15.18, 9.01, 5.69, 4.46],
        [20.53, 11.46, 6.65, 4.92, 18.30, 10.43, 6.22, 4.69, 16.10, 9.37, 5.78, 4.46],
        [20.74, 11.49, 6.61, 4.86, 18.76, 10.58, 6.23, 4.66, 16.80, 9.64, 5.83, 4.45],
        [20.90, 11.51, 6.56, 4.80, 19.12, 10.69, 6.23, 4.62, 17.35, 9.85, 5.87, 4.44],
        [21.01, 11.52, 6.53, 4.75, 19.40, 10.78, 6.22, 4.59, 17.80, 10.01, 5.90, 4.42],
        [21.10, 11.52, 6.49, 4.71, 19.64, 10.84, 6.21, 4.56, 18.17, 10.14, 5.92, 4.41],
        [21.18, 11.52, 6.45, 4.67, 19.83, 10.89, 6.20, 4.53, 18.47, 10.25, 5.93, 4.39],
        [21.23, 11.51, 6.42, 4.63, 19.98, 10.93, 6.19, 4.50, 18.73, 10.33, 5.94, 4.37],
        [21.28, 11.50, 6.39, 4.59, 20.12, 10.96, 6.17, 4.48, 18.94, 10.41, 5.94, 4.36],
        [21.31, 11.49, 6.36, 4.56, 20.23, 10.99, 6.16, 4.45, 19.13, 10.47, 5.94, 4.34],
        [21.34, 11.48, 6.33, 4.53, 20.33, 11.00, 6.14, 4.43, 19.29, 10.52, 5.94, 4.32],
        [21.36, 11.46, 6.31, 4.51, 20.41, 11.02, 6.13, 4.41, 19.44, 10.56, 5.94, 4.31],
        [21.38, 11.45, 6.28, 4.48, 20.48, 11.03, 6.11, 4.39, 19.56, 10.60, 5.93, 4.29],
        [21.39, 11.44, 6.26, 4.46, 20.54, 11.04, 6.10, 4.37, 19.67, 10.63, 5.93, 4.28],
        [21.40, 11.42, 6.24, 4.43, 20.60, 11.05, 6.08, 4.35, 19.77, 10.65, 5.92, 4.27],
        [21.41, 11.41, 6.22, 4.41, 20.65, 11.05, 6.07, 4.33, 19.86, 10.68, 5.92, 4.25],
        [21.41, 11.40, 6.20, 4.39, 20.69, 11.05, 6.06, 4.32, 19.94, 10.70, 5.91, 4.24],
        [21.42, 11.38, 6.18, 4.37, 20.73, 11.06, 6.05, 4.30, 20.01, 10.71, 5.90, 4.23],
        [21.42, 11.37, 6.16, 4.35, 20.76, 11.06, 6.03, 4.29, 20.07, 10.73, 5.90, 4.21],
        [21.42, 11.36, 6.14, 4.34, 20.79, 11.06, 6.02, 4.27, 20.13, 10.74, 5.89, 4.20],
        [21.42, 11.34, 6.13, 4.32, 20.82, 11.05, 6.01, 4.26, 20.18, 10.75, 5.88, 4.19],
        [21.42, 11.33, 6.11, 4.31, 20.84, 11.05, 6.00, 4.24, 20.23, 10.76, 5.88, 4.18],
        [21.42, 11.32, 6.09, 4.29, 20.86, 11.05, 5.99, 4.23, 20.27, 10.77, 5.87, 4.17],
    ],
    dtype=float,
)

#: Same layout as ``STOCK_YOGO_TSLS_SIZE`` but the LIML size table
#: (``ado:2570-2601``).
STOCK_YOGO_LIML_SIZE = np.array(
    [
        [16.38, 8.96, 6.66, 5.53, np.nan, np.nan, np.nan, np.nan],
        [8.68, 5.33, 4.42, 3.92, 7.03, 4.58, 3.95, 3.63],
        [6.46, 4.36, 3.69, 3.32, 5.44, 3.81, 3.32, 3.09],
        [5.44, 3.87, 3.30, 2.98, 4.72, 3.39, 2.99, 2.79],
        [4.84, 3.56, 3.05, 2.77, 4.32, 3.13, 2.78, 2.60],
        [4.45, 3.34, 2.87, 2.61, 4.06, 2.95, 2.63, 2.46],
        [4.18, 3.18, 2.73, 2.49, 3.90, 2.83, 2.52, 2.35],
        [3.97, 3.04, 2.63, 2.39, 3.78, 2.73, 2.43, 2.27],
        [3.81, 2.93, 2.54, 2.32, 3.70, 2.66, 2.36, 2.20],
        [3.68, 2.84, 2.46, 2.25, 3.64, 2.60, 2.30, 2.14],
        [3.58, 2.76, 2.40, 2.19, 3.60, 2.55, 2.25, 2.09],
        [3.50, 2.69, 2.34, 2.14, 3.58, 2.52, 2.21, 2.05],
        [3.42, 2.63, 2.29, 2.10, 3.56, 2.48, 2.17, 2.02],
        [3.36, 2.57, 2.25, 2.06, 3.55, 2.46, 2.14, 1.99],
        [3.31, 2.52, 2.21, 2.03, 3.54, 2.44, 2.11, 1.96],
        [3.27, 2.48, 2.18, 2.00, 3.55, 2.42, 2.09, 1.93],
        [3.24, 2.44, 2.14, 1.97, 3.55, 2.41, 2.07, 1.91],
        [3.20, 2.41, 2.11, 1.94, 3.56, 2.40, 2.05, 1.89],
        [3.18, 2.37, 2.09, 1.92, 3.57, 2.39, 2.03, 1.87],
        [3.21, 2.34, 2.06, 1.90, 3.58, 2.38, 2.02, 1.86],
        [3.39, 2.32, 2.04, 1.88, 3.59, 2.38, 2.01, 1.84],
        [3.57, 2.29, 2.02, 1.86, 3.60, 2.37, 1.99, 1.83],
        [3.68, 2.27, 2.00, 1.84, 3.62, 2.37, 1.98, 1.81],
        [3.75, 2.25, 1.98, 1.83, 3.64, 2.37, 1.98, 1.80],
        [3.79, 2.24, 1.96, 1.81, 3.65, 2.37, 1.97, 1.79],
        [3.82, 2.22, 1.95, 1.80, 3.67, 2.38, 1.96, 1.78],
        [3.85, 2.21, 1.93, 1.78, 3.74, 2.38, 1.96, 1.77],
        [3.86, 2.20, 1.92, 1.77, 3.87, 2.38, 1.95, 1.77],
        [3.87, 2.19, 1.90, 1.76, 4.02, 2.39, 1.95, 1.76],
        [3.88, 2.18, 1.89, 1.75, 4.12, 2.39, 1.95, 1.75],
    ],
    dtype=float,
)

#: Column labels Stata prints, per row of the stacked matrix.
RELATIVE_BIAS_LABELS = ("5%", "10%", "20%", "30%")
SIZE_LABELS = ("10%", "15%", "20%", "25%")


def mineig_critical_values(n_endog: int, n_instruments: int) -> np.ndarray:
    """Stata's ``r(mineigcv)`` Stock-Yogo 3x4 critical-value matrix.

    Transcribed verbatim from ``ivregress_estat.ado:2483-2641``
    (``Calcmineigcv``), which selects rows/columns from three hard-coded
    tables of Stock and Yogo's published simulation values and stacks them.
    The tables are reproduced literally rather than re-derived.

    Parameters
    ----------
    n_endog : int
        Number of endogenous regressors (1..3 supported; beyond 3 the
        matrix is all ``nan``).
    n_instruments : int
        Number of EXCLUDED instruments (1..30; ``MAX_INSTRUMENTS``). Beyond
        30 the matrix is all ``nan``.

    Returns
    -------
    numpy.ndarray
        Shape ``(3, 4)``: row 0 relative bias (worst-case 5/10/20/30%),
        row 1 TSLS size (10/15/20/25% rejection), row 2 LIML size. Entries
        Stata leaves as ``.`` are ``nan``.

    Raises
    ------
    (none)
        Invalid shapes are not errors: they return an all-``nan`` matrix,
        as Stata's ``Calcmineigcv`` leaves the result missing.

    See Also
    --------
    estat_firststage : Uses this matrix for Stock-Yogo weak-instrument diagnostics.

    Notes
    -----
    Mirrors Stata's ``r(mineigcv)`` from ``ivregress estat firststage``
    (``ivregress_estat.ado:2483-2668``). Values are transcribed verbatim,
    not measured or re-derived, so they equal Stata's published tables by
    construction; no independent numerical match is claimed. Selection
    follows the ado exactly, including missing rows: ``n_endog > 3`` or
    ``n_instruments > 30`` gives all ``nan``; TSLS/LIML size rows are
    missing for ``n_endog > 2``; the bias row's third block (columns 9-12)
    exists only for ``n_endog == 3``.

    Examples
    --------
    Pseudocode (not executed)::

        matrix = mineig_critical_values(n_endog=1, n_instruments=2)
        # Stata: r(mineigcv) after ivregress estat firststage with 1 endog, 2 excluded instruments
        matrix[0]
    """

    result = np.full((3, 4), np.nan)

    if n_endog < 1 or n_instruments < 1:
        return result
    if n_endog > 3 or n_instruments > MAX_INSTRUMENTS:
        return result

    row = n_instruments - 1  # tables are indexed 1..30 in Stata

    # Row 0: relative bias.  n_endog > 3 is already excluded above.
    if n_endog == 1:
        result[0] = STOCK_YOGO_RELATIVE_BIAS[row, 0:4]
    elif n_endog == 2:
        result[0] = STOCK_YOGO_RELATIVE_BIAS[row, 4:8]
    else:
        result[0] = STOCK_YOGO_RELATIVE_BIAS[row, 8:12]

    # Rows 1 and 2: the size tables cover only one or two endogenous regressors.
    if n_endog <= 2:
        offset = 0 if n_endog == 1 else 4
        result[1] = STOCK_YOGO_TSLS_SIZE[row, offset : offset + 4]
        result[2] = STOCK_YOGO_LIML_SIZE[row, offset : offset + 4]

    return result
