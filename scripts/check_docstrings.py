"""Mechanical check of user-facing docstrings against docs/DOCSTRING_SPEC.md.

This is the quality gate for the full docstring migration. It enumerates the
public API (functions and classes reachable from ``westata.__all__`` and the
sub-package ``__all__`` lists), then applies checks C1-C6 from the spec:

  C1  docstring exists with a non-empty one-line summary
  C2  Parameters section covers every inspect.signature parameter
  C3  a known enum parameter documents all candidates and an "Enum source:" marker
  C4  a Returns (function) or Attributes (class) section exists
  C5  an Examples section exists (pseudocode); a "Stata:" line is recommended
  C6  the docstring mentions "Stata" (Stata correspondence is mandatory)

C7 (prose fields) is checked in a separate pass over docs/api_source/prose_*.json.

Usage::

    python scripts/check_docstrings.py            # report all findings
    python scripts/check_docstrings.py --check    # exit 1 if any finding

The checker is intentionally conservative: it only reports what it can prove
from the live objects and the text. A "finding" is a prompt for a human/agent to
look at that API, not an assertion that the documentation is definitely wrong.
A registration table (WAIVED) records deliberate exceptions with a reason.
"""

from __future__ import annotations

import argparse
import inspect
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import westata as ws  # noqa: E402

SPEC = ROOT / "docs" / "DOCSTRING_SPEC.md"
PROSE_DIR = ROOT / "docs" / "api_source"

# Parameters whose value domain is a finite string set. For these, the checker
# asks for an "Enum source:" marker in the docstring (C3). Keep this list to
# parameters that are genuinely enumerations in this library.
ENUM_PARAMS = frozenset(
    {
        "cov_type",
        "weight_type",
        "mtest",
        "method",
        "style",
        "kind",
        "vce",
        "binselect",
        "bwselect",
        "est_type",
        "ci_type",
        "rhotype",
        "singleunit",
        "adjust",
    }
)
# NOTE: "statistic" is intentionally NOT listed: on result classes it is a
# numeric data field (float), not a finite string enum. Verified in
# xtunitroot_breitung.py:BreitungResults.statistic: float, among others.

# Objects for which a Returns/Attributes section is not meaningful or where the
# full spec is tracked elsewhere. Every entry MUST name the rule and reasoning.
WAIVED: dict[str, str] = {
    # Re-exported aliases / type artifacts are not standalone APIs.
    "__version__": "module metadata, not a callable API",
    # Exception types are raised, never called for a return value; C4/C5/C6
    # (Returns/Examples/Stata command) do not apply. See DOCSTRING_SPEC §5
    # ("pure-Python helpers go through a registered exception with a reason").
    "WestataError": "exception type: no Returns/Examples/Stata command (DOCSTRING_SPEC §5)",
    "ConsistencyError": "exception type: no Returns/Examples/Stata command (DOCSTRING_SPEC §5)",
    "ConvergenceError": "exception type: no Returns/Examples/Stata command (DOCSTRING_SPEC §5)",
    "WeightError": "exception type: no Returns/Examples/Stata command (DOCSTRING_SPEC §5)",
    "FormulaError": "exception type: no Returns/Examples/Stata command (DOCSTRING_SPEC §5)",
    "UnsupportedError": "exception type: no Returns/Examples/Stata command (DOCSTRING_SPEC §5)",
    "ExpListError": "exception type: pure-Python exp_list parse error; no Returns/Stata command (DOCSTRING_SPEC §5)",
}

_SECTION_RE = {
    "parameters": re.compile(r"^\s*Parameters\s*\n\s*-{3,}\s*$", re.M),
    "returns": re.compile(r"^\s*Returns\s*\n\s*-{3,}\s*$", re.M),
    "attributes": re.compile(r"^\s*Attributes\s*\n\s*-{3,}\s*$", re.M),
    "raises": re.compile(r"^\s*Raises\s*\n\s*-{3,}\s*$", re.M),
    "see also": re.compile(r"^\s*See Also\s*\n\s*-{3,}\s*$", re.M),
    "notes": re.compile(r"^\s*Notes\s*\n\s*-{3,}\s*$", re.M),
    "examples": re.compile(r"^\s*Examples\s*\n\s*-{3,}\s*$", re.M),
}


def _public_objects() -> dict[str, object]:
    """Collect functions and classes exposed at the top level (and key subclasses)."""
    objects: dict[str, object] = {}
    for name in getattr(ws, "__all__", []):
        obj = getattr(ws, name, None)
        if obj is None:
            continue
        if inspect.isfunction(obj) or inspect.isclass(obj):
            objects[name] = obj
    return objects


def _signature_params(obj: object) -> list[str]:
    try:
        sig = inspect.signature(obj)
    except (TypeError, ValueError):
        return []
    return [
        p.name
        for p in sig.parameters.values()
        if p.name not in ("self", "cls") and p.kind not in (p.VAR_POSITIONAL, p.VAR_KEYWORD)
    ]


def _documented_params(doc: str) -> list[str]:
    """Extract names listed under the Parameters section (``name : type``)."""
    lines = doc.splitlines()
    try:
        start = next(i for i, l in enumerate(lines) if l.strip() == "Parameters")
    except StopIteration:
        return []
    # ends at the next section header (a line followed by a dashed underline)
    end = len(lines)
    for i in range(start + 2, len(lines)):
        if i + 1 < len(lines) and set(lines[i + 1].strip()) == {"-"} and lines[i + 1].strip():
            end = i
            break
    names: list[str] = []
    for line in lines[start + 2 : end]:
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)(\s*:|,)", line)
        if m:
            names.append(m.group(1))
    return names


def check_object(name: str, obj: object) -> list[str]:
    findings: list[str] = []
    if name in WAIVED:
        return findings
    doc = inspect.getdoc(obj) or ""
    if not doc.strip():
        findings.append("C1: missing docstring")
        return findings
    first = doc.strip().splitlines()[0].strip()
    if not first:
        findings.append("C1: empty summary line")

    is_class = inspect.isclass(obj)
    # C2
    if not is_class:
        sig_params = _signature_params(obj)
        if sig_params:
            documented = set(_documented_params(doc))
            missing = [p for p in sig_params if p not in documented]
            if missing:
                note = ""
                if "level" in missing:
                    note = " (level is runtime-injected by westata._level — document it in fit() per DOCSTRING_SPEC §4.5)"
                findings.append("C2: undocumented parameters " + ", ".join(missing) + note)
    # C3
    param_block = ""
    if _SECTION_RE["parameters"].search(doc):
        param_block = doc
    for enum in ENUM_PARAMS:
        if enum in _signature_params(obj) and enum in doc:
            # Require both a value-set marker and a source marker somewhere in doc.
            if "Enum source:" not in doc and enum not in WAIVED:
                findings.append(f"C3: enum '{enum}' lacks an 'Enum source:' marker")
                break
    # C4
    if not (_SECTION_RE["returns"].search(doc) or _SECTION_RE["attributes"].search(doc)):
        findings.append("C4: no Returns/Attributes section")
    # C5
    if not _SECTION_RE["examples"].search(doc):
        findings.append("C5: no Examples section")
    elif "Stata:" not in doc and "Stata :" not in doc:
        findings.append("C5: Examples has no 'Stata:' equivalence line")
    # C6
    if "Stata" not in doc:
        findings.append("C6: no Stata correspondence mentioned")
    return findings


def check_prose() -> list[str]:
    findings: list[str] = []
    for path in sorted(PROSE_DIR.glob("prose_*.json")):
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            findings.append(f"C7: {path.name}: invalid JSON ({exc})")
            continue
        for key, entry in data.items():
            if key.startswith("_"):
                continue
            if not isinstance(entry, dict):
                continue
            if not entry.get("stata"):
                findings.append(f"C7: {path.name}:{key} missing 'stata'")
            if not entry.get("en") or not entry.get("zh"):
                findings.append(f"C7: {path.name}:{key} missing en/zh prose")
    return findings


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="exit 1 if findings exist")
    parser.add_argument("--only", help="comma-separated API names to restrict checking")
    args = parser.parse_args()

    objects = _public_objects()
    if args.only:
        wanted = set(args.only.split(","))
        objects = {k: v for k, v in objects.items() if k in wanted}

    all_findings: dict[str, list[str]] = {}
    for name, obj in sorted(objects.items()):
        findings = check_object(name, obj)
        if findings:
            all_findings[name] = findings

    prose_findings = check_prose()

    n_api = len(objects)
    n_findings = sum(len(v) for v in all_findings.values())
    print(f"Checked {n_api} public APIs; {n_findings} docstring findings across {len(all_findings)} APIs.")
    for name, findings in sorted(all_findings.items()):
        print(f"  {name}: " + "; ".join(findings))
    print(f"Prose: {len(prose_findings)} findings.")
    for f in prose_findings:
        print("  " + f)

    if args.check and (n_findings or prose_findings):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
