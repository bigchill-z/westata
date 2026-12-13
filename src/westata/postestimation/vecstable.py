"""VECM stability: Stata's ``vecstable``.

``vecstable.ado`` is six lines long -- it forwards to ``varstable_w2, vec`` -- so the real work
is in ``varstable_w.ado:95-150``, which builds the companion matrix ``bigAP`` from the VECM's
short-run matrices rather than from a VAR.

The companion for a VECM with ``lags = 2`` and ``k`` equations is ``2k x 2k``::

    A = [ I + alpha beta' + Gamma_1    -Gamma_1 ]
        [ I                            0        ]

and its eigenvalues include the unit modulus the specification imposes. That is not a defect:
Stata prints "The VECM specification imposes a unit modulus." beneath the table.

Reference from a live ``vecstable`` after ``vec dinf unem, lags(2) rank(1)``::

    Eigenvalue              Modulus
     1                       1
    -.2233155 + .6276579i    .666201
    -.2233155 - .6276579i    .666201
     .6305164                .630516

Building the companion from the VAR's ``coefs`` instead gives .82182 / .797022 / .668533 /
.668533 -- the VAR(2) eigenvalues, which are the WRONG object here and look plausible anyway.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from westata.errors import ConsistencyError
from westata.results.summary import stata_number

__all__ = ["VecStableResults", "vec_stable"]


@dataclass(frozen=True)
class VecStableResults:
    """Stata's ``vecstable``: eigenvalues of a VECM's companion matrix.

    Returned by :func:`vec_stable`. The VECM companion always imposes ``K -
    r`` unit-modulus roots, so ``stable`` allows moduli at 1 and flags only
    roots strictly outside the unit circle.

    Attributes
    ----------
    eigenvalues : tuple of complex
        Companion eigenvalues in descending order of modulus. Includes the
        imposed unit roots.
    modulus : tuple of float
        Absolute values of ``eigenvalues`` in the same order; ``stable`` is
        true when all are at most 1 (up to tolerance).

    See Also
    --------
    vec_stable : Build this result from a fitted VECM.
    VarStableResults : Companion eigenvalues for a VAR (``varstable``).

    Notes
    -----
    Mirrors Stata's ``vecstable`` (``vecstable.ado`` forwarding to
    ``varstable_w2, vec``). Reference eigenvalues after
    ``vec dinf unem, lags(2) rank(1)`` on ``macro_swatson.dta`` were measured
    from StataNow 19.5 (1, -.2233155 +/- .6276579i modulus .666201,
    .6305164); values agree at the printed digits only.

    Examples
    --------
    Pseudocode (not executed)::

        result = vec_stable(fit)  # Stata: vecstable
        result.stable, result.modulus[0]
    """

    eigenvalues: tuple[complex, ...]
    modulus: tuple[float, ...]

    @property
    def stable(self) -> bool:
        """True when every modulus is at most one, apart from the imposed unit roots."""

        return all(value <= 1.0 + 1e-9 for value in self.modulus)

    def to_frame(self) -> Any:
        import pandas as pd

        return pd.DataFrame(
            {"Eigenvalue": list(self.eigenvalues), "Modulus": list(self.modulus)}
        )

    def plot(
        self,
        *,
        ax: Any = None,
        figsize: tuple[float, float] | None = None,
        title: str | None = None,
        grid: bool = False,
        unit_circle: bool = True,
        **scatter_kwds: Any,
    ) -> Any:
        """Draw VECM companion eigenvalues -- Stata's ``vecstable, graph``.

        Each eigenvalue is one point in the complex plane with the unit
        circle behind it. A VECM puts ``K - r`` moduli exactly on the circle
        (the imposed unit roots); a root strictly outside means explosive
        short-run dynamics. Stata draws both ``vecstable`` and ``varstable``
        with ``_vec_grcroots.ado``, so the two figures share one look.

        Parameters
        ----------
        ax : matplotlib axis or None, optional
            Draw into this ``Axes`` instead of building a figure.
        figsize : tuple of float or None, optional
            Size of the figure built when ``ax`` is omitted.
        title : str or None, optional
            Override the default ``"Eigenvalues of the companion matrix"``.
        grid : bool, default=False
            Light grid behind the points.
        unit_circle : bool, default=True
            Draw the reference circle. ``False`` leaves only the points.
        **scatter_kwds : Any
            Forwarded to ``Axes.scatter``; ``color`` defaults to the
            package's house blue so the figure matches other plots.

        Returns
        -------
        matplotlib.figure.Figure
            The figure with eigenvalues in the complex plane.

        See Also
        --------
        vec_stable : Produce the eigenvalue result this plots.
        VarStableResults.plot : The VAR counterpart.

        Notes
        -----
        Mirrors Stata's ``vecstable, graph`` (``_vec_grcroots.ado``). Layout
        was measured against StataNow 19.5 output; no claim of exact figure
        equality is made.

        Examples
        --------
        Pseudocode (not executed)::

            result = vec_stable(fit)  # Stata: vecstable, graph
            figure = result.plot(unit_circle=True, grid=True)
        """

        from westata.plotting import apply_style, make_figure

        real = np.array([complex(value).real for value in self.eigenvalues], dtype=float)
        imaginary = np.array([complex(value).imag for value in self.eigenvalues], dtype=float)

        if ax is None:
            figure, ax = make_figure(figsize=figsize)
        else:
            figure = ax.figure

        if unit_circle:
            theta = np.linspace(0.0, 2.0 * np.pi, 512)
            ax.plot(
                np.cos(theta),
                np.sin(theta),
                color="0.7",
                linewidth=0.9,
                alpha=0.75,
                zorder=1,
            )

        style: dict[str, Any] = dict(scatter_kwds)
        style.setdefault("zorder", 3)
        ax.scatter(real, imaginary, **style)

        # A little beyond the circle so a point ON the boundary is not clipped in half.
        extent = max(1.0, float(np.max(np.abs(np.concatenate([real, imaginary])))) if real.size else 1.0)
        limit = extent * 1.08
        ax.set_xlim(-limit, limit)
        ax.set_ylim(-limit, limit)
        ax.set_aspect(1.0)

        ax.axhline(0.0, color="0.7", linewidth=0.6, zorder=0)
        ax.axvline(0.0, color="0.7", linewidth=0.6, zorder=0)
        ax.set_xlabel("Real")
        ax.set_ylabel("Imaginary")
        apply_style(ax, grid=grid)
        ax.set_title(
            title
            if title is not None
            else "Eigenvalues of the companion matrix",
            fontsize=9,
        )
        return figure

    def __str__(self) -> str:
        # STATA BOXES THIS TABLE. Measured from `vecstable` on a rank-1, lags(2) system: every line
        # is 44 characters with the pipes at columns 2, 29 and 43, so the fields are 26 and 13.
        #
        #     '  +----------------------------------------+'
        #     '  |        Eigenvalue        |   Modulus   |'
        #     '  |--------------------------+-------------|'
        #     '  |          1               |         1   |'
        #     '  |   .2681229               |   .268123   |'
        #     '  |  -.1557235 +  .0329841i  |   .159178   |'
        #     '  +----------------------------------------+'
        #
        # THE CELL RULE, derived by measuring each row rather than trying alignments: a value is
        # right-aligned to column 11 and then padded to the 26-wide field. That single rule explains
        # `1` (ten leading spaces), `.2681229` (three) and the modulus column alike. Values LONGER
        # than 11 start at the field's two-space inset instead, which is what the complex pair does.
        def _cell(text_value: str, width: int = 26, pivot: int = 11) -> str:
            if len(text_value) > pivot:
                return ("  " + text_value).ljust(width)[:width]
            return text_value.rjust(pivot).ljust(width)

        _rule = "+" + "-" * 40 + "+"
        lines = [
            "",
            "   Eigenvalue stability condition",
            "  " + _rule,
            "  |" + f"{'Eigenvalue':^26}" + "|" + f"{'Modulus':^13}" + "|",
            "  |" + "-" * 26 + "+" + "-" * 13 + "|",
        ]
        for value, magnitude in zip(self.eigenvalues, self.modulus):
            lines.append(
                "  |"
                + _cell(_format_complex(value), 26, 11)
                + "|"
                + _cell(_modulus_text(magnitude), 13, 10)
                + "|"
            )
        lines.append("  " + _rule)
        if self.stable:
            # THE COUNT IS THE NUMBER OF UNIT MODULI, and the wording agrees with it. MEASURED
            # on `vec logmr logy r, lags(2) rank(1)` (three variables, rank 1): Stata prints
            # "The VECM specification imposes 2 unit moduli." -- K - r = 3 - 1 = 2. A hard-coded
            # singular sentence printed "a unit modulus" for every specification.
            unit_moduli = sum(1 for magnitude in self.modulus if abs(magnitude - 1.0) <= 1e-8)
            if unit_moduli == 1:
                lines.append("   The VECM specification imposes a unit modulus.")
            elif unit_moduli > 1:
                lines.append(
                    f"   The VECM specification imposes {unit_moduli} unit moduli."
                )
            else:
                lines.append("   The VECM specification imposes a unit modulus.")
        else:
            lines.append("   At least one eigenvalue lies outside the unit circle.")
        return "\n".join(lines)


def _modulus_text(value: float) -> str:
    """A VECM eigenvalue modulus, on the same rule `varstable` uses.

    Measured against a live `vecstable` at three sample sizes:

        0.0583546   -> .058355
        0.03402721  -> .034027
        1.0009273   -> 1.00093
        0.96023366  -> .960234
        0.0936159   -> .093616

    SIX SIGNIFICANT FIGURES at or above 0.1 and SIX DECIMALS below it -- the same threshold that governs
    `varstable`'s modulus column, because both tables are printed by the same `_tab` machinery into a
    13-wide field. Six decimals throughout gave .0583546 where Stata prints .058355.
    """

    number = float(value)
    magnitude = abs(number)
    if magnitude >= 0.1:
        text_value = f"{magnitude:.6g}"
    else:
        text_value = f"{magnitude:.6f}"
        if "." in text_value:
            text_value = text_value.rstrip("0").rstrip(".")
    if text_value.startswith("0."):
        text_value = text_value[1:]
    return ("-" if number < 0 else "") + text_value


def _stata_number(value: float, *args: Any, **kwargs: Any) -> str:
    """Delegate to the one implementation (R6.1); see results.summary.stata_number."""

    return stata_number(value, precision_cap=6)


def _format_complex(value: complex) -> str:
    real = float(value.real)
    imaginary = float(value.imag)
    if abs(imaginary) < 1e-12:
        text = f"{real:.7g}"
        if text.startswith("0."):
            return text[1:]
        if text.startswith("-0."):
            return "-" + text[2:]
        return text
    sign = "+" if imaginary >= 0 else "-"

    def _trim(value: float) -> str:
        text = f"{value:.7g}"
        if text.startswith("0."):
            return text[1:]
        if text.startswith("-0."):
            return "-" + text[2:]
        return text

    # Stata prints `-.1557235 +  .0329841i`: one space before the sign, two after it.
    return _trim(real) + " " + sign + "  " + _trim(abs(imaginary)) + "i"


def vec_stable(result: Any) -> VecStableResults:
    """Stata's ``vecstable``: eigenvalues of a VECM's companion matrix.

    Builds the companion ``bigAP`` from the VECM's short-run matrices
    ``alpha``, ``beta`` and ``gamma``, not from a fitted VAR's ``coefs``.
    Using the VAR coefficients would return the wrong object: .82182 /
    .797022 / .668533 instead of Stata's 1 / .666201 / .666201 / .630516.

    Parameters
    ----------
    result : fitted VECM result
        A fit exposing ``alpha``, ``beta``, ``gamma`` and ``neqs``, with at
        least one short-run block.

    Returns
    -------
    VecStableResults
        ``eigenvalues`` and ``modulus`` in descending modulus order;
        ``stable`` is true when all moduli are at most 1 (unit roots allowed).

    Raises
    ------
    ConsistencyError
        When ``alpha``/``beta``/``gamma``/``neqs`` are absent, their shapes
        disagree, or there are no short-run blocks.

    See Also
    --------
    var_stable : Companion eigenvalues for a VAR (``varstable``).
    vec_rank : Cointegration rank selection (``vecrank``).

    Notes
    -----
    Mirrors Stata's ``vecstable`` (``vecstable.ado`` forwarding to
    ``varstable_w2, vec`` at ``varstable_w.ado:95-150``). After
    ``vec dinf unem, lags(2) rank(1)`` on ``macro_swatson.dta`` the measured
    StataNow 19.5 eigenvalues are 1, -.2233155 +/- .6276579i (modulus
    .666201) and .6305164; values agree at the printed digits only.

    Examples
    --------
    Pseudocode (not executed)::

        fit = VECM.from_formula(["dinf", "unem"], data, lags=2, rank=1).fit()
        result = vec_stable(fit)  # Stata: vecstable
        result.eigenvalues[0]
    """

    alpha = getattr(result, "alpha", None)
    beta = getattr(result, "beta", None)
    gamma = getattr(result, "gamma", None)
    equations = getattr(result, "neqs", None)
    if alpha is None or beta is None or gamma is None or equations is None:
        raise ConsistencyError(
            "vecstable: the result does not expose alpha, beta, gamma and neqs"
        )
    alpha = np.asarray(alpha, dtype=float)
    beta = np.asarray(beta, dtype=float)
    gamma = np.asarray(gamma, dtype=float)
    k = int(equations)
    if alpha.shape[0] != k or beta.shape[0] != k:
        raise ConsistencyError(
            f"vecstable: alpha {alpha.shape} / beta {beta.shape} do not match {k} equations"
        )

    # ``gamma`` holds the short-run blocks; how many depends on the lag order.
    if gamma.size % (k * k) != 0:
        raise ConsistencyError(
            f"vecstable: gamma has {gamma.size} entries, not a multiple of {k * k}"
        )
    blocks = gamma.reshape(-1, k, k)
    short_run = blocks.shape[0]
    if short_run < 1:
        raise ConsistencyError("vecstable: the VECM has no short-run blocks")

    # The companion is ALWAYS k x (k * (short_run + 1)), never k x k: even a VECM with one
    # short-run block has the state vector (Y_t, Y_{t-1}), whose dimension is 2k. Building a
    # k x k matrix in that case gave 1.6204 / 0.4365 instead of Stata's 1 / .666201 /
    # .666201 / .630516.
    # The state vector is (Y_t, Y_{t-1}, ..., Y_{t-short_run}), so the companion is always
    # k x (k * (short_run + 1)). Even a VECM with ONE short-run block has a 2k-dimensional
    # state: building a k x k matrix there gave 1.6204 / 0.4365 instead of Stata's
    # 1 / .666201 / .666201 / .630516.
    #
    # Row 1: [ I + alpha beta' + Gamma_1 , -Gamma_2, ..., -Gamma_short_run ]
    # Rows below: shift blocks [ I 0 ... ].
    long_run = np.eye(k) + alpha @ beta.T
    first_block = long_run + blocks[0]
    later_blocks = [-block for block in blocks[1:]]
    # ``-Gamma_1`` occupies the second column block: the differenced left-hand side depends
    # on Y_{t-1} through BOTH the error-correction term and the first lag of the difference,
    # and the two combine into (I + ab' + Gamma_1) on the first block and -Gamma_1 on the
    # second. That second block is what the short-run matrix contributes when there is only
    # one; with more blocks the remaining lags sit to its right.
    first_row = np.hstack([first_block, -blocks[0]] + later_blocks[1:]) if short_run == 1 else np.hstack([first_block] + later_blocks)
    lower_rows = k * short_run
    companion = np.vstack(
        [
            first_row,
            np.hstack([np.eye(lower_rows), np.zeros((lower_rows, k))]),
        ]
    )

    values = np.linalg.eigvals(companion)
    magnitudes = np.abs(values)
    order = np.argsort(-magnitudes, kind="stable")
    return VecStableResults(
        eigenvalues=tuple(complex(values[i]) for i in order),
        modulus=tuple(float(magnitudes[i]) for i in order),
    )
