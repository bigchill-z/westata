#!/usr/bin/env python
"""Append a section to a project document, then VERIFY it landed.

WHY THIS EXISTS. Twice in the last few rounds an append silently did nothing:

* a nested triple-quote inside a triple-quoted string made the *script* a SyntaxError, so nothing was
  written and nothing was reported -- the command exited non-zero but the output scrolled past;
* a read-modify-write append once duplicated a whole file (round 114, +10435 lines).

Both failure modes are invisible unless the write is checked afterwards. This script makes the check part of
the operation: it appends, re-reads the file, and exits non-zero with a clear message if the marker is absent
or the line count did not grow by the expected amount.

USAGE
-----
    python scripts/append_doc.py --file error.md --content _section.md --marker "## 393."
    python scripts/append_doc.py --file docs/OPTION_COVERAGE_AUDIT.md --content _s.md --marker "### 13.174"

The content file is the ONLY source of text, so no quoting escapes it: the triple-quote problem disappears
because the text never appears inside a Python string literal.

EXIT CODES
----------
0   appended and verified
1   the marker is already present (refusing to duplicate)
2   the write did not take effect, or the line count did not grow as expected
3   bad arguments / missing content file
"""

from __future__ import annotations

import argparse
import io
import os
import sys


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--file", required=True, help="document to append to")
    parser.add_argument("--content", required=True, help="file holding the text to append")
    parser.add_argument(
        "--marker",
        required=True,
        help="unique string that must appear in the appended text, used to verify the write",
    )
    parser.add_argument(
        "--allow-existing",
        action="store_true",
        help="do not refuse when the marker is already present (still verifies line growth)",
    )
    args = parser.parse_args()

    if not os.path.isfile(args.file):
        print(f"ERROR: {args.file} does not exist", file=sys.stderr)
        return 3
    if not os.path.isfile(args.content):
        print(f"ERROR: {args.content} does not exist", file=sys.stderr)
        return 3

    # `utf-8-sig` STRIPS a byte-order mark if the content file has one. PowerShell's
    # `Set-Content -Encoding utf8` writes a BOM, and appending it verbatim puts an invisible U+FEFF in the
    # middle of the document -- which then shows up as a stray glyph in rendered markdown.
    section = io.open(args.content, encoding="utf-8-sig").read()
    if not section.strip():
        print(f"ERROR: {args.content} is empty", file=sys.stderr)
        return 3
    if args.marker not in section:
        print(
            f"ERROR: the marker {args.marker!r} does not appear in {args.content}; "
            "it cannot verify the write",
            file=sys.stderr,
        )
        return 3

    before = io.open(args.file, encoding="utf-8").read()
    if args.marker in before and not args.allow_existing:
        print(
            f"REFUSED: {args.marker!r} is already in {args.file}. Appending again would duplicate the "
            "section; pass --allow-existing if that is really intended.",
            file=sys.stderr,
        )
        return 1

    before_lines = len(before.split("\n"))
    expected_growth = len(section.split("\n"))

    # APPEND MODE ONLY. A read-modify-write is how the whole file got duplicated once.
    with io.open(args.file, "a", encoding="utf-8", newline="\n") as handle:
        handle.write(section)

    after = io.open(args.file, encoding="utf-8").read()
    after_lines = len(after.split("\n"))

    if args.marker not in after:
        print(
            f"ERROR: the write did not take effect -- {args.marker!r} is absent from {args.file}",
            file=sys.stderr,
        )
        return 2
    growth = after_lines - before_lines
    if growth < expected_growth - 1:
        print(
            f"ERROR: {args.file} grew by {growth} lines, expected about {expected_growth}. "
            "The append was partial or was overwritten.",
            file=sys.stderr,
        )
        return 2

    print(
        f"OK: appended {expected_growth} lines to {args.file} "
        f"({before_lines} -> {after_lines}); marker {args.marker!r} verified."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
