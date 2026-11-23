"""``scripts/append_doc.py``: append to a project document and PROVE the write landed.

Two silent failures motivated this tool, both from the last few rounds:

1. a nested triple-quote inside a triple-quoted string made the append SCRIPT a SyntaxError, so nothing was
   written and nothing was reported -- the section simply never appeared, and I only noticed because a later
   verification looked for its marker;
2. a read-modify-write append once duplicated an entire file (round 114, +10435 lines).

This script removes the first by taking the text from a FILE rather than a Python string literal, and catches
both by re-reading the document afterwards: it exits non-zero when the marker is absent or the line count did
not grow. Tests below cover each exit path.
"""

from __future__ import annotations

import io
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "append_doc.py"


def _run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *args],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def test_a_normal_append_lands_and_is_verified(tmp_path: Path) -> None:
    section = _write(tmp_path / "sec.md", "\n## TEST-A\n\nbody\n")
    document = _write(tmp_path / "doc.md", "existing\n")
    result = _run(
        "--file", str(document), "--content", str(section), "--marker", "## TEST-A"
    )
    assert result.returncode == 0, result.stderr
    assert "TEST-A" in document.read_text(encoding="utf-8")
    assert "OK" in result.stdout


def test_a_duplicate_append_is_refused(tmp_path: Path) -> None:
    """The guard against the round-114 duplication: the marker is already there, so refuse."""

    section = _write(tmp_path / "sec.md", "\n## TEST-A\n\nbody\n")
    document = _write(tmp_path / "doc.md", "existing\n## TEST-A\n")
    result = _run(
        "--file", str(document), "--content", str(section), "--marker", "## TEST-A"
    )
    assert result.returncode == 1
    assert "REFUSED" in result.stderr
    # And the file is untouched.
    assert document.read_text(encoding="utf-8").count("TEST-A") == 1


def test_allow_existing_permits_the_duplicate(tmp_path: Path) -> None:
    section = _write(tmp_path / "sec.md", "\n## TEST-A\n\nbody\n")
    document = _write(tmp_path / "doc.md", "existing\n## TEST-A\n")
    result = _run(
        "--file",
        str(document),
        "--content",
        str(section),
        "--marker",
        "## TEST-A",
        "--allow-existing",
    )
    assert result.returncode == 0, result.stderr
    assert document.read_text(encoding="utf-8").count("TEST-A") == 2


def test_a_marker_absent_from_the_content_is_refused(tmp_path: Path) -> None:
    """A marker the content does not contain cannot verify anything, so the call is rejected BEFORE writing --
    otherwise the verification would always fail after the file had already grown."""

    section = _write(tmp_path / "sec.md", "\n## SOMETHING ELSE\n")
    document = _write(tmp_path / "doc.md", "existing\n")
    before = document.read_text(encoding="utf-8")
    result = _run(
        "--file", str(document), "--content", str(section), "--marker", "## TEST-A"
    )
    assert result.returncode == 3
    assert document.read_text(encoding="utf-8") == before


def test_empty_content_is_refused(tmp_path: Path) -> None:
    section = _write(tmp_path / "sec.md", "\n   \n")
    document = _write(tmp_path / "doc.md", "existing\n")
    result = _run(
        "--file", str(document), "--content", str(section), "--marker", "## TEST-A"
    )
    assert result.returncode == 3


def test_a_missing_document_is_refused(tmp_path: Path) -> None:
    section = _write(tmp_path / "sec.md", "\n## TEST-A\n")
    result = _run(
        "--file",
        str(tmp_path / "nope.md"),
        "--content",
        str(section),
        "--marker",
        "## TEST-A",
    )
    assert result.returncode == 3


def test_a_missing_content_file_is_refused(tmp_path: Path) -> None:
    document = _write(tmp_path / "doc.md", "existing\n")
    result = _run(
        "--file",
        str(document),
        "--content",
        str(tmp_path / "nope.md"),
        "--marker",
        "## TEST-A",
    )
    assert result.returncode == 3


def test_a_byte_order_mark_in_the_content_does_not_reach_the_document(tmp_path: Path) -> None:
    """PowerShell's `Set-Content -Encoding utf8` writes a BOM. Appended verbatim it becomes an invisible U+FEFF
    in the middle of the document, which renders as a stray glyph. The script reads with `utf-8-sig`."""

    section = tmp_path / "sec.md"
    section.write_bytes("\ufeff## TEST-B\n\nbody\n".encode("utf-8"))
    document = _write(tmp_path / "doc.md", "existing\n")
    result = _run(
        "--file", str(document), "--content", str(section), "--marker", "## TEST-B"
    )
    assert result.returncode == 0, result.stderr
    text = document.read_text(encoding="utf-8")
    assert "TEST-B" in text
    # The BOM must not have been carried into the middle of the file.
    assert text.count("\ufeff") == 0


def test_a_triple_quote_in_the_content_is_harmless(tmp_path: Path) -> None:
    """THE MOTIVATING FAILURE. Text containing `\"\"\"` broke the inline append scripts; taken from a file it is
    just text."""

    section = _write(
        tmp_path / "sec.md",
        '\n## TEST-C\n\n```python\ndef f():\n    """docstring"""\n```\n',
    )
    document = _write(tmp_path / "doc.md", "existing\n")
    result = _run(
        "--file", str(document), "--content", str(section), "--marker", "## TEST-C"
    )
    assert result.returncode == 0, result.stderr
    text = document.read_text(encoding="utf-8")
    assert '"""docstring"""' in text
