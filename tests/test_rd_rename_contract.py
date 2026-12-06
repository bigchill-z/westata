"""The rename contract must not contain a reversed entry, and `__all__` must be importable.

Two failures this guards against, both of which survived a long time because every individual lookup
succeeded:

1. A reversed contract entry. `Rename("rdrobust", "rd_robust")` says Stata's own spelling is the OLD
   name. Both names exist in the source, so nothing looks broken -- but the migration report shows one
   permanently-pending rename, and `_compat.RENAMED` ends up containing both directions, making a name
   simultaneously old and new.

   The fingerprint of a reversed entry is that a name appears in BOTH the old-name set and the
   new-name set. No existing rule checked that intersection; they all check within a set.

2. `__all__` naming something the module does not define. `import westata` does not touch `__all__`,
   so a normal test suite passes while `from westata import *` raises AttributeError. One line of
   verification separates them.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))


def test_no_name_is_both_an_old_and_a_new_name() -> None:
    """The intersection is empty iff no contract entry is reversed."""

    from westata._compat import RENAMED

    old_names = {old for old, _ in RENAMED}
    new_names = {new for _, new in RENAMED}
    overlap = old_names & new_names
    assert not overlap, f"these names are recorded as both old and new: {sorted(overlap)}"


def test_the_contract_has_no_duplicate_old_names() -> None:
    from westata._compat import RENAMED

    old_names = [old for old, _ in RENAMED]
    duplicates = {name for name in old_names if old_names.count(name) > 1}
    assert not duplicates, f"duplicate old names: {sorted(duplicates)}"


def test_star_import_binds_every_name_in_all() -> None:
    """`import westata` does not execute `__all__`; `from westata import *` does."""

    import westata as ws

    namespace: dict[str, object] = {}
    exec("from westata import *", namespace)          # noqa: S102 - the point is the import
    missing = [name for name in ws.__all__ if name not in namespace]
    assert not missing, f"__all__ names not bound by star import: {missing}"


def test_every_name_in_all_exists_on_the_module() -> None:
    import westata as ws

    missing = [name for name in ws.__all__ if not hasattr(ws, name)]
    assert not missing, f"__all__ names the module does not define: {missing}"


def test_rdrobust_is_the_canonical_spelling() -> None:
    """R1.2: Stata's command is `rdrobust`; `rd_robust` is the alias, not the reverse."""

    import westata as ws

    assert "rdrobust" in ws.__all__
    assert ws.rd_robust is ws.rdrobust
    assert ws.rdrobust.__name__ == "rdrobust"


def test_the_result_class_uses_the_all_caps_rd_prefix() -> None:
    """R1.3: RDRobust, RDFuzzy, RDBWSelectResults -- so RDRobustResults, not RdRobustResults."""

    import westata as ws

    assert "RDRobustResults" in ws.__all__
    assert ws.RdRobustResults is ws.RDRobustResults
    assert ws.RDRobustResults.__name__ == "RDRobustResults"


def test_the_migration_has_no_pending_renames() -> None:
    """A pending rename means the source still uses the old name -- or the contract points backwards."""

    import check_naming as checker

    report = checker.collect()
    assert report.info["migration"]["pending"] == 0, report.info["migration"]
    assert report.info["migration"]["stale_old_missing"] == 0, report.info["migration"]
