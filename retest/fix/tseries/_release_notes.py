"""Prepend the arch/GARCH entry to CHANGELOG's Unreleased section and bump the version."""

from __future__ import annotations

import io
import re

CHANGELOG = "CHANGELOG.md"
PYPROJECT = "pyproject.toml"
OLD_VERSION = "0.7.11"
NEW_VERSION = "0.7.12"

ENTRY = """## [0.7.12] - 2026-12-12

### Fixed

- **`GARCH` now estimates on Stata's own variance recursion, not the `arch` package's.** Stata's
  `arch y, arch(1) garch(1)` and the backend write two different recursions for the same model:
  the package starts at `h_1 = omega + sum(alpha + gamma/2) e^2 + omega/(1 - beta)`, while Stata
  starts at `h_1 = omega + (arch + garch) * e(archi)` with `e(archi) = mean(residual^2)` recomputed
  at every parameter vector, and estimates `omega` in logs. Evaluated at Stata's OWN estimates the
  package's recursion gives `ll = -824.3780305032` where Stata reports `-824.3779300106`, so no
  amount of optimiser tuning could close the gap -- it was maximising a different function.

  A constant-mean GARCH(p,o,q) with normal innovations is now fitted on Stata's recursion
  (`_stata_garch_loglik`), with standard errors from analytic BHHH scores on that same recursion.
  Measured against StataNow 19.5 at full precision, on the 600-observation reference series:

  | quantity | before | after |
  |---|---|---|
  | parameters (max rel.) | `1.07e-02` | `1.9e-05` |
  | standard errors (max rel.) | `2.78e-01` | `3.8e-06` |
  | `e(ll)` |  | `3.8e-10` |

  On a 1200-observation series with no volatility dynamics the gaps are `3.3e-07` / `6.5e-04` /
  `5.9e-04`. EGARCH, `t`/GED innovations, a non-constant mean and `tarch` asymmetry keep the
  backend path, and `presample="arch"` restores it explicitly.

  The previous module docstring traced the residual to "Stata's first-observation
  (`e(condobs) = 0`) handling". That attribution was wrong: it compared the package's recursion
  against itself. The contradiction was that `arch_reference.dta` at Stata's own `e(b)` reproduces
  Stata's `e(ll)` to `0.0` with the correct `h_1`, which no residual theory survives.

### Changed

- `e(archi)` on the exact path is recomputed from the reported `mu`, so it satisfies
  `e(archi) == mean((y - mu)^2)` for the estimates actually returned.

### Notes

- On data where the variance parameters are not identified (constant variance), the two estimators
  stop at different arbitrary points and the likelihoods differ by ~1.0 on the fixture in
  `tests/test_arch_failure_signalling.py`. Both points evaluate each other's recursion correctly, so
  this is a stopping point, not a formula difference; the test now records the disagreement instead
  of asserting agreement that the data cannot support.

"""


def main() -> None:
    with io.open(CHANGELOG, encoding="utf-8") as handle:
        text = handle.read()
    anchor = "## [Unreleased]"
    if "## [0.7.12]" in text:
        print("changelog already carries 0.7.12")
    else:
        index = text.index(anchor) + len(anchor)
        text = text[:index] + "\n\n" + ENTRY + text[index:]
        with io.open(CHANGELOG, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(text)
        print("changelog updated")

    with io.open(PYPROJECT, encoding="utf-8") as handle:
        project = handle.read()
    updated = re.sub(r'^version = "%s"' % re.escape(OLD_VERSION), 'version = "%s"' % NEW_VERSION,
                     project, count=1, flags=re.M)
    if updated == project:
        print("pyproject already at", NEW_VERSION)
    else:
        with io.open(PYPROJECT, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(updated)
        print("pyproject bumped to", NEW_VERSION)


if __name__ == "__main__":
    main()
