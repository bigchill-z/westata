"""VAR stability: Stata's ``varstable``.

Reference from a live ``varstable`` after ``var dinf unem, lags(1/2)`` on macro_swatson.dta::

          Eigenvalue        |   Modulus
    ------------------------+-------------
         .82182             |    .82182
         .7970223           |    .797022
        -.2258777 + .6292178i |  .668533
        -.2258777 - .6292178i |  .668533

    All the eigenvalues lie inside the unit circle.
    VAR satisfies stability condition.

The eigenvalues are those of the COMPANION matrix, not of the per-equation coefficient
matrices. ``np.linalg.eigvals(result.coefs)`` returns 2 values for a bivariate VAR(2) while
``varstable`` lists 4 -- one per ``lags * equations`` -- and they are different numbers.

Stata prints the eigenvalues in DESCENDING ORDER OF MODULUS, which is why the two complex
pair members come last rather than being sorted by their real parts.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from westata.plotting import make_figure
from westata.errors import ConsistencyError

__all__ = ["VarStableResults", "var_stable"]


@dataclass(frozen=True)
class VarStableResults:
    """Stata's ``varstable``: eigenvalues of a VAR's companion matrix.

    Returned by :func:`var_stable`. The eigenvalues are those of the
    companion matrix -- ``lags * equations`` values, sorted by descending
    modulus -- not those of the per-equation coefficient matrices.

    Attributes
    ----------
    eigenvalues : tuple of complex
        Companion-matrix eigenvalues, in descending order of modulus. Ties
        keep NumPy's order.
    modulus : tuple of float
        Absolute values of ``eigenvalues``, in the same order. ``stable`` is
        true when all are strictly below 1.

    See Also
    --------
    var_stable : Build this result from a fitted VAR.
    VecStableResults : Companion eigenvalues for a VECM (``vecstable``).

    Notes
    -----
    Mirrors Stata's ``varstable``. Reference eigenvalues after
    ``var dinf unem, lags(1/2)`` on ``macro_swatson.dta`` were measured from
    StataNow 19.5 (.82182, .7970223, -.2258777 +/- .6292178i); values agree
    at the printed digits. No stronger equality is claimed.

    Examples
    --------
    Pseudocode (not executed)::

        result = var_stable(fit)  # Stata: varstable
        result.stable, result.modulus[0]
    """

    eigenvalues: tuple[complex, ...]
    modulus: tuple[float, ...]

    @property
    def stable(self) -> bool:
        """True when every eigenvalue lies strictly inside the unit circle."""

        return all(value < 1.0 for value in self.modulus)

    def to_frame(self) -> Any:
        import pandas as pd

        return pd.DataFrame(
            {
                "Eigenvalue": list(self.eigenvalues),
                "Modulus": list(self.modulus),
            }
        )

    def plot(
        self,
        *,
        ax: Any = None,
        figsize: tuple[float, float] | None = None,
        labels: bool | str = False,
        title: str | None = None,
        grid: bool = False,
        unit_circle: bool = True,
        **scatter_kwds: Any,
    ) -> Any:
        """Draw companion-matrix roots, the figure Stata's ``varstable, graph`` makes.

        Each eigenvalue is one point in the complex plane (real part on x,
        imaginary part on y) with the unit circle behind it; a point strictly
        inside is stable. Because this is the companion spectrum, a bivariate
        VAR(2) contributes four points, not two. ``matplotlib`` is imported
        here rather than at module scope, so a user who never plots need not
        install it.

        Parameters
        ----------
        ax : matplotlib axis or None, optional
            Existing axis to draw into. When omitted, a square figure is
            created with ``aspect=1`` so the unit circle is a circle.
        figsize : tuple of float or None, optional
            Figure size, default ``(5.0, 5.0)``.
        labels : bool or str, default=False
            Annotate each point. ``True`` writes the modulus (Stata's
            ``modlabel``), ``"distance"`` writes ``1 - |eigenvalue|``
            (Stata's ``dlabel``); any other string is a format spec. The two
            string values are the accepted enum candidates.
        title : str or None, optional
            Override the default ``"Roots of the companion matrix"``.
        grid : bool, default=False
            Draw a light grid. Off by default, matching Stata's ``nogrid``.
        unit_circle : bool, default=True
            Draw the unit circle. ``False`` leaves only the points.
        **scatter_kwds : Any
            Forwarded to ``Axes.scatter``.

        Returns
        -------
        matplotlib.figure.Figure
            The figure with the roots in the complex plane.

        Raises
        ------
        ImportError
            When ``matplotlib`` is not installed; the message points to
            ``pip install 'westata[plot]'``.

        See Also
        --------
        var_stable : Produce the eigenvalue result this plots.

        Notes
        -----
        Mirrors Stata's ``varstable, graph`` (``_vec_grcroots.ado``), which
        draws the same companion roots against a unit circle. Layout was
        measured against StataNow 19.5 output; no claim of exact figure
        equality is made.

        Examples
        --------
        Pseudocode (not executed)::

            result = var_stable(fit)  # Stata: varstable, graph
            figure = result.plot(labels=True, unit_circle=True)
        """

        try:
            import matplotlib.pyplot as plt
        except ImportError as exc:  # pragma: no cover - exercised only without the extra
            raise ImportError(
                "VarStableResult.plot() needs matplotlib: pip install 'westata[plot]'"
            ) from exc

        real = np.asarray([value.real for value in self.eigenvalues], dtype=float)
        imaginary = np.asarray([value.imag for value in self.eigenvalues], dtype=float)
        modulus = np.asarray(self.modulus, dtype=float)

        if ax is None:
            if figsize is None:
                figsize = (5.0, 5.0)
            figure, ax = make_figure(figsize=figsize)
        else:
            figure = ax.figure

        # THE UNIT CIRCLE IS THE REFERENCE, so it is drawn first and stays behind the points.
        # Stata builds it from `y = ±sqrt(1-x^2)` over x in [-1, 1] (`_vec_grcroots.ado`), which is
        # the same curve as the parametric form used here; the parametric one avoids the two
        # vertical tangents where the sqrt form needs a degenerate `function` plot.
        if unit_circle:
            theta = np.linspace(0.0, 2.0 * np.pi, 512)
            ax.plot(
                np.cos(theta),
                np.sin(theta),
                color="black",
                linewidth=0.9,
                alpha=0.75,
                zorder=1,
            )

        style: dict[str, Any] = dict(scatter_kwds)
        style.setdefault("zorder", 3)
        ax.scatter(real, imaginary, **style)

        if labels:
            # LABELS RADIATE OUTWARD FROM THE CENTRE, and ROOTS SHARING A RAY ARE STACKED VERTICALLY.
            # A fixed up-and-right offset put two nearly-coincident roots into the same few pixels
            # (moduli .82182 and .7970223 both sit at angle 0, 0.025 apart), printing them as one
            # smeared string; a purely radial offset then did the same thing because both angles are
            # identical. Near-coincident roots are the NORMAL case -- a stable VAR(2) usually has a
            # pair close together -- so this needs handling, not a tidier dataset.
            angles = np.arctan2(imaginary, real)
            radius = 15.0
            placed: list[float] = []
            for x_value, y_value, magnitude, angle in zip(real, imaginary, modulus, angles):
                if labels == "distance":
                    text = f"{1.0 - magnitude:.3f}"
                elif isinstance(labels, str):
                    text = format(magnitude, labels)
                else:
                    text = f"{magnitude:.3f}"
                dx = radius * float(np.cos(angle))
                dy = radius * float(np.sin(angle))
                # A RADIAL OFFSET PUSHES A ROOT NEAR |1| OFF THE CANVAS, which is exactly where the
                # unstable ones sit -- the case a reader most needs to see. Points in the outer part
                # of the plot get their label on the INWARD side instead.
                base_limit = max(1.0, float(np.max(np.abs(np.concatenate([real, imaginary])))))
                if abs(x_value) > 0.5 * base_limit:
                    dx = -abs(dx) if x_value > 0 else abs(dx)
                # Space the label away from any already-placed label that would collide with it.
                for _ in range(len(placed)):
                    if any(abs(dy - taken) < 11.0 and abs(dx) < 40.0 for taken in placed):
                        dy += 11.0 * (1.0 if dy >= 0 else -1.0)
                    else:
                        break
                placed.append(dy)
                ax.annotate(
                    text,
                    xy=(x_value, y_value),
                    xytext=(dx, dy),
                    textcoords="offset points",
                    fontsize=8,
                    ha="center",
                    va="center",
                )

        # The axes span a little beyond the unit circle so a root on the boundary is not clipped.
        # Stata pins both axes to -1..1 with `range(-1 1)`; a root at exactly 1 would be cut in half
        # there, so the margin is deliberate rather than cosmetic. With labels on, the margin has to
        # grow as well or the outermost annotation is drawn outside the axes.
        values_extent = float(np.max(np.abs(np.concatenate([real, imaginary])))) if real.size else 1.0
        extent = max(1.0, values_extent)
        limit = extent * (1.20 if labels else 1.05)
        ax.set_xlim(-limit, limit)
        ax.set_ylim(-limit, limit)
        ax.set_aspect(1.0)

        ax.axhline(0.0, color="grey", linewidth=0.6, alpha=0.6, zorder=0)
        ax.axvline(0.0, color="grey", linewidth=0.6, alpha=0.6, zorder=0)
        if grid:
            ax.grid(True, alpha=0.3, linewidth=0.6)
        ax.set_xlabel("Real")
        ax.set_ylabel("Imaginary")
        ax.set_title(title if title is not None else "Roots of the companion matrix", fontsize=10)

        return figure

    def __str__(self) -> str:
        """Stata's boxed eigenvalue table.

        Captured from a live ``varstable`` after a bare ``var dinf unem``::

               Eigenvalue stability condition
              +----------------------------------------+
              |        Eigenvalue        |   Modulus   |
              |--------------------------+-------------|
              |     .82182               |    .82182   |
              |   .7970223               |   .797022   |
              |  -.2258777 +  .6292178i  |   .668533   |
              +----------------------------------------+

        The bar positions are 2, 29 and 43, so the eigenvalue cell spans 3-28 and the modulus
        30-42. Within those cells:

        * a SHORT eigenvalue is right-aligned to offset 11
        * a LONG one (the complex row) starts at offset 2 with its own leading spaces
        * the modulus is right-aligned to offset 10

        Getting this to match took measuring all three rows: an earlier attempt right-aligned
        every value to the same column and missed the complex row by one space, and another
        left-aligned the whole cell and missed the short rows.
        """

        def _bare(number: float) -> str:
            """The MODULUS column: six significant figures at or above 0.1, six DECIMALS below it.

            arstable_w.ado:254 sets .numfmt %10.7g . %8.7g and _tab prints into a 13-wide field.
            Measured against r(Modulus) and the printed table together:

                1.0009273   -> 1.00093      six significant figures
                .95675429   -> .956754
                .0936159    -> .093616      SIX DECIMALS here; "%6g" gives .0936159
                .044383756  -> .044384
                .03918892   -> .039189

            EIGHT OF EIGHT match under this threshold, while a fixed six decimals and a fixed six
            significant figures each match only five. The fixed WIDTH is what makes it switch: above 0.1
            the leading digit consumes a column, so precision drops to significant figures.
            """

            value_abs = abs(float(number))
            if value_abs >= 0.1:
                text_value = f"{value_abs:.6g}"
            else:
                text_value = f"{value_abs:.6f}"
                if "." in text_value:
                    text_value = text_value.rstrip("0").rstrip(".")
            if text_value.startswith("0."):
                text_value = text_value[1:]
            return ("-" if float(number) < 0 else "") + text_value

        result = [
            "   Eigenvalue stability condition",
            "  +----------------------------------------+",
            "  |        Eigenvalue        |   Modulus   |",
            "  |--------------------------+-------------|",
        ]
        for value, magnitude in zip(self.eigenvalues, self.modulus):
            eigenvalue_text = _format_complex(value)
            # COLUMN ENDS MEASURED ON A LIVE CAPTURE, then verified in a standalone script before this
            # edit -- the previous round corrupted this file by rewriting the block in place.
            #
            #     '  |   1.000927               |   1.00093   |'       real: value ends at 13
            #     '  | -.09055651 + .02373722i  |   .093616   |'      complex: real ends 13,
            #                                                              sign at 15, imaginary 26
            #
            # Both shapes therefore end their left field at column 13; a complex value additionally puts
            # its sign at 15 and its imaginary part at 17..26.
            if "i" in eigenvalue_text:
                body = [" "] * 44
                body[2] = "|"
                body[29] = "|"
                body[43] = "|"
                real_part, _, rest = eigenvalue_text.partition(" ")
                sign = rest.strip()[0]
                imaginary = rest.strip()[1:].strip()
                for offset, character in enumerate(real_part):
                    body[14 - len(real_part) + offset] = character
                body[15] = sign
                for offset, character in enumerate(imaginary):
                    body[27 - len(imaginary) + offset] = character
                cell = "".join(body)[:29]
            else:
                body = [" "] * 29
                body[2] = "|"
                for offset, character in enumerate(eigenvalue_text):
                    body[14 - len(eigenvalue_text) + offset] = character
                cell = "".join(body)
            result.append(
                f"{cell}|{_bare(magnitude).rjust(10).ljust(13)}|"
            )
        result.append("  +----------------------------------------+")
        if self.stable:
            result.append("   All the eigenvalues lie inside the unit circle.")
            result.append("   VAR satisfies stability condition.")
        else:
            result.append("   At least one eigenvalue is at least 1.0.")
            result.append("   VAR does not satisfy stability condition.")
        return "\n".join(result)


def _format_complex(value: complex) -> str:
    """Render an eigenvalue the way Stata does: real part, then ``± .xxxxi``."""

    def _bare(number: float) -> str:
        """Seven significant figures with the leading zero dropped: .82182, -.2258777.

        Stata never prints the zero; "0.82182" appeared in every row before this.
        """

        text_value = f"{float(number):.7g}"
        if text_value.startswith("0."):
            text_value = text_value[1:]
        elif text_value.startswith("-0."):
            text_value = "-" + text_value[2:]
        return text_value

    real = float(value.real)
    imaginary = float(value.imag)
    if abs(imaginary) < 1e-12:
        return _bare(real)
    sign = "+" if imaginary >= 0 else "-"
    return f"{_bare(real)} {sign}  {_bare(abs(imaginary))}i"


def var_stable(result: Any) -> VarStableResults:
    """Stata's ``varstable``: eigenvalues of a VAR's companion matrix.

    Builds the companion matrix from the fitted coefficient matrices and
    returns its spectrum in descending order of modulus. The eigenvalues of
    the per-equation coefficient matrices are a different object: a bivariate
    VAR(2) has four companion eigenvalues, not two.

    Parameters
    ----------
    result : fitted VAR result
        A fit exposing ``coefs`` with shape ``(lags, K, K)``, either directly
        or on its ``_result`` wrapper.

    Returns
    -------
    VarStableResults
        ``eigenvalues`` and ``modulus`` in descending modulus order;
        ``stable`` is true when every modulus is strictly below 1.

    Raises
    ------
    ConsistencyError
        When ``coefs`` is absent, not 3-D, or the VAR has no lags.

    See Also
    --------
    vec_stable : Companion eigenvalues for a VECM (``vecstable``).
    var_select_order : Lag selection before stability analysis.

    Notes
    -----
    Mirrors Stata's ``varstable``. Reference values after
    ``var dinf unem, lags(1/2)`` on ``macro_swatson.dta`` were measured from
    captured StataNow 19.5 output (.82182, .7970223, the complex pair
    .668533); values agree at the printed digits only.

    Examples
    --------
    Pseudocode (not executed)::

        fit = VAR.from_formula(["dinf", "unem"], data, lags=2).fit()
        result = var_stable(fit)  # Stata: varstable
        result.stable
    """

    inner = getattr(result, "_result", result)
    coefficients = getattr(inner, "coefs", None)
    if coefficients is None:
        raise ConsistencyError(
            "varstable: the result does not expose the VAR coefficient matrices"
        )

    coefs = np.asarray(coefficients, dtype=float)
    if coefs.ndim != 3:
        raise ConsistencyError(
            f"varstable: expected coefficient matrices shaped (lags, K, K); got {coefs.shape}"
        )
    lags, equations, _ = coefs.shape
    if lags < 1:
        raise ConsistencyError("varstable: the VAR has no lags")

    top = np.hstack([coefs[index] for index in range(lags)])
    if lags == 1:
        companion = top
    else:
        lower_rows = equations * (lags - 1)
        companion = np.vstack(
            [
                top,
                np.hstack(
                    [
                        np.eye(lower_rows),
                        np.zeros((lower_rows, equations)),
                    ]
                ),
            ]
        )

    values = np.linalg.eigvals(companion)
    magnitudes = np.abs(values)
    # Stata lists them by DESCENDING modulus; ties keep the numpy order.
    order = np.argsort(-magnitudes, kind="stable")
    ordered_values = tuple(complex(values[i]) for i in order)
    ordered_modulus = tuple(float(magnitudes[i]) for i in order)

    return VarStableResults(
        eigenvalues=ordered_values, modulus=ordered_modulus
    )
