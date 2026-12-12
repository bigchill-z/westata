"""Replace the GARCH class docstring's stale attribution with the measured one.

The passage claiming Stata's recursion yields -824.3780305032 at Stata's own
estimates is backwards: that value is the ``arch`` PACKAGE's recursion, and it is
exactly why the backend path cannot be tuned into agreement.  The replacement
records the three measured quantities and keeps the ``presample="arch"`` escape
hatch documented.
"""

from __future__ import annotations

import io

PATH = "src/westata/estimators/tseries.py"

OLD_START = "    Neither of these makes the estimates identical to Stata's, and the reason is"
OLD_END = '    decomposition and ``retest/fix/tseries/FIXES.md`` for the residual table.'

NEW = '''    Neither of these makes the estimates identical to Stata's ON THE BACKEND PATH,
    and the reason is now measured rather than inferred.  The remaining residual
    there is ~1.8e-4 relative in the parameters and ~1.5e-4 in the standard errors
    on the reference GARCH(1,1) series, and it is a RECURSION difference, not a
    stopping point:

    * ``arch`` the package starts the recursion at
      ``h_1 = omega + sum(alpha + gamma/2) e^2 + omega/(1 - beta)``; Stata starts at
      ``h_1 = omega + (arch + garch) * e(archi)`` with ``e(archi) = mean(residual^2)``
      recomputed at every parameter vector.  Evaluated at STATA's own estimates the
      package's recursion gives ``-824.3780305032`` where Stata reports
      ``e(ll) = -824.3779300106``, so the package cannot reach Stata's value by
      searching harder: it is maximising a different function.

    THE DEFAULT PATH THEREFORE RUNS ON STAT'S RECURSION.  For a constant-mean
    GARCH(p,o,q) with normal innovations, ``fit(presample="stata")`` maximises
    :func:`_stata_garch_loglik` -- Stata's recursion written term for term -- and
    takes its standard errors from analytic BHHH scores on that same recursion.
    MEASURED against StataNow 19.5 at full precision: ``e(ll)`` to 3.8e-10,
    parameters to 1.9e-05, standard errors to 3.8e-06 relative on the 600-observation
    reference series; 3.3e-07 / 6.5e-04 / 5.9e-04 on a 1200-observation series with
    no volatility dynamics.  ``presample="arch"`` keeps the package's path for
    callers who want it, and EGARCH, ``t``/GED innovations, a non-constant mean and
    ``tarch`` asymmetry still use it because Stata's recursion for those has not been
    verified against a capture.'''


def main() -> None:
    with io.open(PATH, encoding="utf-8") as handle:
        text = handle.read()
    start = text.index(OLD_START)
    end = text.index(OLD_END) + len(OLD_END)
    replaced = text[:start] + NEW + text[end:]
    with io.open(PATH, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(replaced)
    print("replaced %d chars with %d" % (end - start, len(NEW)))


if __name__ == "__main__":
    main()
