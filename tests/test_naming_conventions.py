"""The naming-contract checker must be self-consistent AND every rule must fire.

Two failure modes matter here, and neither is "the contract reports nothing":

1. **A dead rule.** A rule that can never fire reports zero forever and looks healthy.
   ``test_every_rule_can_fire`` injects a deliberate violation into each rule's
   inputs and asserts the rule reports it -- the same discipline as
   ``test_every_rule_can_fire_on_a_synthetic_module`` in test_api_conventions.py.

2. **A contract that silently drifts from the decisions.** The discussion flipped
   the result suffix twice and mis-read the ``estat_*`` rule once. The semantic
   anchor tests pin those decisions in the machine-readable contract so a future
   edit cannot quietly undo them.

The contract itself is expected to be clean: no findings, all renames pending
(the source has not been renamed yet).  ``--strict`` must therefore pass today.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import check_naming as checker  # noqa: E402
import naming_map as nm  # noqa: E402


def test_contract_is_clean_and_everything_is_done() -> None:
    """Post-migration: every contract entry has its NEW name in the source tree.

    Before the 0.3.41 migration this asserted "all pending". A contract that still reported
    pending after a completed migration would mean the checker stopped seeing the result
    renames -- exactly what happened when result classes went from singular to plural and the
    derivation lost them.
    """

    report = checker.collect()
    assert report.blocking() == [], [f.where for f in report.blocking()]
    info = report.info["migration"]
    assert info["contract_total"] > 100, "the contract is suspiciously small"
    # 2026-11-29: the estat_* suffix-expansion reversal is applied to source; all done.
    assert info["pending"] == 0, f"renames still pending: {info['pending']}"
    assert info["done"] == info["contract_total"], "every rename should be applied"
    assert info["stale_old_missing"] == 0, "no contract entry may reference a nonexistent name"


def test_deprecated_aliases_cover_every_rename() -> None:
    """R-N5: one release of old-name compatibility, bound directly (classes must stay classes)."""

    import westata as ws
    from westata._compat import RENAMED, RESULT_RENAMED

    # Not every renamed definition was part of the public top-level namespace in 0.3.40
    # (e.g. PanelDpd lives in estimators.panel_dynamic but was never exported at ws level).
    # The alias promise covers exactly those names that ARE public -- a private helper that
    # gets renamed needs no compat alias.
    for old, new in RENAMED + RESULT_RENAMED:
        if not hasattr(ws, new):
            continue
        assert hasattr(ws, old), f"deprecated alias {old} missing for public {new}"

    # A class alias must BE the class, not a wrapper function: `OLS.from_formula()` and
    # `isinstance(x, OLS)` must keep working for code written against the old name.
    assert ws.OLS is ws.Regress
    assert ws.AucResult is ws.AucResults


def test_every_rule_can_fire(monkeypatch: pytest.MonkeyPatch) -> None:
    """Inject one violation per rule; each check must report that rule."""

    defs = checker._source_defs()

    # R-N1: a new name expands a familiar acronym.
    monkeypatch.setattr(nm, "CLASS_RENAMES", nm.CLASS_RENAMES + [
        nm.Rename("Foo", "InstrumentalVariablesRegress", "class"),
    ])
    rep = checker.Report()
    checker.check_rn1(rep)
    assert "R-N1" in rep.findings
    monkeypatch.undo()

    # R-N2: a no-op rename and a rename whose old name is absent from source.
    monkeypatch.setattr(nm, "FUNCTION_RENAMES", nm.FUNCTION_RENAMES + [
        nm.Rename("noop", "noop", "function"),
        nm.Rename("ghost_function", "real_function", "function"),
    ])
    rep = checker.Report()
    checker.check_rn2(rep, defs)
    assert "R-N2" in rep.findings
    monkeypatch.undo()

    # R-N3: a broken result derivation (target is not plural). Inject a singular name into
    # the defs view so the check has something to test even after migration pluralised them.
    singular_defs = dict(defs)
    singular_defs["FakeSingularResult"] = ["tests/fake.py:1"]
    monkeypatch.setattr(nm, "result_rename", lambda old: nm.Rename(old, old, "result"))
    rep = checker.Report()
    checker.check_rn3(rep, singular_defs)
    assert "R-N3" in rep.findings
    monkeypatch.undo()

    # R-N4: remove all spelling-fix registrations -> defects become uncovered.
    monkeypatch.setattr(nm, "RESULT_NAME_FIXES", {})
    monkeypatch.setattr(nm, "ALL_RENAMES", [r for r in nm.ALL_RENAMES if r.new != "RDRobust"])
    rep = checker.Report()
    checker.check_rn4(rep)
    assert "R-N4" in rep.findings
    monkeypatch.undo()

    # R-N5: an estat alias whose canonical target drops the estat_ prefix.
    bad = dict(nm.ESTAT_REVERSE)
    bad["estat_esize_bad"] = "effect_size"
    monkeypatch.setattr(nm, "ESTAT_REVERSE", bad)
    rep = checker.Report()
    checker.check_rn5(rep, defs)
    assert "R-N5" in rep.findings
    monkeypatch.undo()

    # R-N6: two old names mapping to the same new name.
    monkeypatch.setattr(nm, "ALL_RENAMES", nm.ALL_RENAMES + [
        nm.Rename("extra_old", "Regress", "class"),
    ])
    rep = checker.Report()
    checker.check_rn6(rep, defs)
    assert "R-N6" in rep.findings
    monkeypatch.undo()

    # R-N7: a stale contract entry (neither old nor new exists in source).
    monkeypatch.setattr(nm, "ALL_RENAMES", nm.ALL_RENAMES + [
        nm.Rename("gone_old", "gone_new", "class"),
    ])
    rep = checker.Report()
    checker.check_rn7(rep, defs)
    assert "R-N7" in rep.findings
    monkeypatch.undo()


# ----- semantic anchors: pin the decisions that were flip-flopped during discussion -----

def test_estat_prefix_and_suffix_are_both_kept_short() -> None:
    """2026-11-29: estat_ stays AND the Stata short suffix is canonical.

    The 0.3.41 suffix-expansion (estat_esize -> estat_effect_size, ...) is reversed.
    """
    reverse = nm.ESTAT_REVERSE
    assert reverse["estat_effect_size"] == "estat_esize"
    assert reverse["estat_first_stage"] == "estat_firststage"
    assert reverse["estat_weak_instrument_robust"] == "estat_weakrobust"
    assert reverse["estat_parallel_trends"] == "estat_ptrends"
    assert all(new.startswith("estat_") for new in reverse.values())
    assert not any(new.startswith("estimate_") for new in reverse.values())
    # canonical set contains only short Stata forms, never expanded ones
    assert not (set(reverse) & nm.ESTAT_CANONICAL)


def test_estat_person_names_and_familiar_acronyms_are_canonical() -> None:
    for name in ("estat_bgodfrey", "estat_moran", "estat_dwatson", "estat_vce", "estat_vif"):
        assert name in nm.ESTAT_CANONICAL
        assert name not in nm.ESTAT_REVERSE


def test_results_are_uniformly_plural_with_collision_exception() -> None:
    """The final decision: *Result -> *Results, except the two semantic opposites."""
    assert nm.RESULT_COLLISION_KEEP == {"ContrastResult", "ContrastResults"}
    assert nm.result_rename("AucResult").new == "AucResults"
    assert nm.result_rename("XtSerialResult").new == "PanelSerialResults"
    assert nm.result_rename("TefectsRaResult").new == "TreatmentEffectsRaResults"


def test_familiar_acronyms_are_not_expanded() -> None:
    new_names = {r.new for r in nm.CLASS_RENAMES}
    assert "InstrumentalVariablesRegress" not in new_names
    assert "DifferenceInDifferencesRegress" not in new_names
    assert "Regress" in new_names  # OLS -> Regress is the explicit special case
    assert "RDRobust" in new_names  # RD kept as a familiar acronym
