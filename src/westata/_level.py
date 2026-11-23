"""A single place that teaches every estimator Stata's ``level(#)`` option.

WHY THIS EXISTS
---------------
``level(#)`` is one of Stata's *estimation options* (``[R] estimation options``): it appears in the
syntax diagram of essentially every ``e()``-class command and changes ONLY the reported confidence
interval. ``StataResults`` has honoured it since the covariance work -- it stores ``_level`` and
``conf_int()`` derives the critical value from it -- but only 16 of this package's 116 estimators
exposed the argument on ``fit()``. The other 100 raised

    TypeError: Tobit.fit() got an unexpected keyword argument 'level'

which is a *shape* problem rather than a per-command omission: the option means the same thing
everywhere, so it belongs in one place instead of being retyped into thirty modules.

WHAT IT DOES
------------
:func:`add_level_option` wraps ``cls.fit`` so that it accepts ``level=`` and, after the original
call returns, sets ``result._level``. That attribute is exactly what :class:`StataResults` already
uses, so the interval responds without touching any estimator's own arithmetic.

The wrapper is a no-op for a class whose ``fit`` already declares ``level`` -- those keep their own
implementation, so nothing that works today changes shape.

WHY POST-HOC AND NOT A PARAMETER THREADED THROUGH EVERY FIT
-----------------------------------------------------------
Because ``level`` provably cannot affect anything but the interval. MEASURED on StataNow 19.5:
``sureg (y1 x1) (y2 x2)`` with and without ``level(99)`` returns bit-identical ``e(b)`` and ``e(V)``;
the same holds for the discrete family. Setting the attribute after the fact is therefore not a
shortcut around a real computation -- there is no computation to do. The alternative (a keyword on
100 ``fit`` methods, each forwarding it into its own ``StataResults(...)`` call) adds 100 chances to
forget one, which is exactly the defect being repaired.

VALIDATION STILL HAPPENS
------------------------
A bad value must fail loudly rather than silently produce a 95% interval, so the wrapper checks the
range itself: ``level`` must be a fraction in ``(0, 1)`` or a percentage in ``(1, 100)``. That is the
same rule ``StataResults`` applies, so the error appears at the same point in the call.
"""

from __future__ import annotations

import functools
import inspect
from typing import Any

__all__ = ["add_level_option", "normalize_level"]


def normalize_level(level: Any) -> float | None:
    """Turn Stata's ``level(#)`` into a fraction, rejecting anything unusable.

    ``None`` stays ``None`` so the estimator's own default applies. Stata spells the option as a
    PERCENTAGE (``level(99)``), while a Python caller naturally writes a fraction; both are accepted
    because reading ``99`` as a fraction would give the absurd ``0.5 + 0.99 / 2`` interval. The rule
    is the one ``StataResults`` already implements: a value above 1 is a percentage.
    """

    if level is None:
        return None
    try:
        value = float(level)
    except (TypeError, ValueError):
        raise ValueError(
            f"level must be a number (Stata writes level(95), Python callers may write 0.95); got "
            f"{level!r}"
        ) from None
    fraction = value / 100.0 if value > 1.0 else value
    if not 0.0 < fraction < 1.0:
        raise ValueError(
            f"level must be a fraction in (0, 1) or a percentage in (1, 100); got {level!r}"
        )
    # STATA REFUSES A LEVEL OUTSIDE [10, 99.99]. MEASURED on StataNow 19.5: `regress y x, level(10)` and
    # `level(99.99)` are accepted, while `level(9.99)`, `level(100)`, `level(1.5)` and `level(150)` all return
    # r(198) "level() must be between 10 and 99.99 inclusive".
    #
    # The earlier check only required 0 < fraction < 1, so `level=1.5` was read as a 1.5 PERCENT interval and
    # silently produced a near-zero-width one -- a value Stata rejects outright. Applying Stata's own range is
    # what makes an absurd request an error rather than a plausible-looking table.
    if not 0.10 <= fraction <= 0.9999:
        raise ValueError(
            f"level must lie between 10 and 99.99 (Stata's own range); got {level!r} "
            f"({fraction * 100:g}%)"
        )
    return fraction


def add_level_option(cls: type) -> type:
    """Make ``cls.fit`` accept ``level=``, applying it to the returned result.

    Idempotent: a class whose ``fit`` already declares ``level`` is returned untouched, so an
    estimator that implements the option itself keeps its own behaviour.
    """

    fit = getattr(cls, "fit", None)
    if fit is None:
        return cls

    # ALREADY DONE? Judge by the SIGNATURE, not by a marker on the function. A marker survives a
    # half-completed import and then blocks the real wrap on the next one: measured, `Tobit.fit`
    # carried `_westata_level_option = True` while its signature still had no `level`, so every
    # later install was skipped and the option never appeared.
    try:
        parameters = inspect.signature(fit).parameters
    except (TypeError, ValueError):  # pragma: no cover - builtins/C functions
        return cls
    if "level" in parameters:
        return cls
    if getattr(fit, "_westata_level_option", False):
        # A wrapper that did not take effect (stale marker): fall through and wrap again.
        pass

    @functools.wraps(fit)
    def wrapper(*args: Any, **kwargs: Any) -> Any:
        level = kwargs.pop("level", None)
        result = fit(*args, **kwargs)
        fraction = normalize_level(level)
        if fraction is not None:
            # `StataResults.conf_int` reads `_level`; setting it here is what makes the interval
            # respond, and it leaves every estimate and standard error untouched.
            try:
                result._level = fraction
            except AttributeError:  # pragma: no cover - non-StataResults return
                pass
        return result

    wrapper._westata_level_option = True  # type: ignore[attr-defined]

    # `functools.wraps` copies the WRAPPED function's `__signature__`/`__wrapped__`, so
    # `inspect.signature` kept reporting the ORIGINAL parameter list with no `level` -- the wrap
    # succeeded but was invisible to introspection, and every later install skipped the class.
    # Publishing an explicit signature makes the option discoverable, which is also what lets the
    # test suite assert coverage.
    try:
        signature = inspect.signature(fit)
        added = signature.replace(
            parameters=list(signature.parameters.values())
            + [
                inspect.Parameter(
                    "level",
                    inspect.Parameter.KEYWORD_ONLY,
                    default=None,
                    annotation="float | None",
                )
            ]
        )
        wrapper.__signature__ = added  # type: ignore[attr-defined]
    except (TypeError, ValueError):  # pragma: no cover
        pass

    cls.fit = wrapper  # type: ignore[method-assign]
    return cls


def install_level_option(classes: Any) -> int:
    """Apply :func:`add_level_option` to every estimator reachable from ``classes``.

    ``classes`` is an iterable of classes (the package namespace's estimator objects). Returns the
    number of classes that gained the option, which the test suite asserts is non-trivial so a
    regression in discovery cannot silently strip the option from everything.
    """

    added = 0
    for cls in classes:
        # Only estimators: a namespace holds every exported class, including data containers such as
        # `WeightSpec` that have no `fit` at all.
        if not isinstance(cls, type) or getattr(cls, "fit", None) is None:
            continue
        try:
            current = inspect.signature(cls.fit).parameters
        except (TypeError, ValueError):
            continue
        if "level" in current:
            continue
        add_level_option(cls)
        try:
            now = inspect.signature(cls.fit).parameters
        except (TypeError, ValueError):
            continue
        if "level" in now:
            added += 1
    return added
