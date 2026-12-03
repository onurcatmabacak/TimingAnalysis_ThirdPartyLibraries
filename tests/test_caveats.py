"""Cross-check caveated UNRESOLVED_ITEMS rows against the registry and matrix.

Every row in the main status table of ``docs/UNRESOLVED_ITEMS.md`` whose status
contains "caveated" names one or more tools.  Those tools must carry a real
``Tool.caveat`` in ``pipeline/tool_registry.py`` and a per-tool row with a
non-empty caveat in ``docs/CAVEAT_MATRIX.md``.  The test is data-driven: it
parses both documents and the registry, so adding a caveated tool without
documenting it fails here instead of drifting silently.

It is deliberately fast: three small file reads and no subprocesses.
"""
from __future__ import annotations

import re
from pathlib import Path

from pipeline.tool_registry import TOOLS

ROOT = Path(__file__).resolve().parents[1]
UNRESOLVED = ROOT / "docs" / "UNRESOLVED_ITEMS.md"
CAVEAT_MATRIX = ROOT / "docs" / "CAVEAT_MATRIX.md"

# Documented aliases for tools that the prose names by project rather than by
# registry id.  Keep this minimal: a new alias should be a deliberate decision.
ALIASES = {
    "HENDRICS": "hendrics_pds",
    "XRONOS": "xronos_pds",
    "XSPEC": "xspec_fit",
}


def _cells(line: str) -> list[str]:
    return [cell.strip() for cell in line.strip().strip("|").split("|")]


def _main_status_rows(text: str) -> list[list[str]]:
    """Rows of the first ``| id | problem | impact | status |`` table only.

    The archived-items table further down has no status column; restricting the
    parse to the first table keeps this test about the live status vocabulary.
    """
    lines = text.splitlines()
    for index, line in enumerate(lines):
        if _cells(line)[:4] == ["id", "problem", "impact", "status"]:
            rows = []
            for row_line in lines[index + 2:]:  # skip the separator line
                if not row_line.strip().startswith("|"):
                    break
                rows.append(_cells(row_line))
            return rows
    raise AssertionError("could not find the main status table in UNRESOLVED_ITEMS.md")


def _tool_names(cell: str) -> set[str]:
    names = {tool.name for tool in TOOLS}
    found: set[str] = set()
    for name in names:
        if re.search(rf"(?<![\w-]){re.escape(name)}(?![\w-])", cell):
            found.add(name)
    for alias, name in ALIASES.items():
        if re.search(rf"(?<![\w-]){re.escape(alias)}(?![\w-])", cell, re.IGNORECASE):
            found.add(name)
    return found


def _matrix_caveats(text: str) -> dict[str, str]:
    """Map ``tool`` -> ``main caveat`` for the per-tool table in the matrix."""
    caveats = {}
    for line in text.splitlines():
        if not line.strip().startswith("| `"):
            continue
        cells = _cells(line)
        if len(cells) >= 3 and cells[0].startswith("`") and cells[0].endswith("`"):
            caveats[cells[0].strip("`")] = cells[2]
    return caveats


def test_every_caveated_row_has_a_documented_tool_caveat():
    rows = _main_status_rows(UNRESOLVED.read_text())
    caveated = [
        (cells[0], cells[1], cells[3])
        for cells in rows
        if len(cells) >= 4 and "caveated" in cells[3].lower()
    ]
    assert caveated, "parser drift: the status table has no 'caveated' rows"

    registry = {tool.name: tool for tool in TOOLS}
    matrix = _matrix_caveats(CAVEAT_MATRIX.read_text())

    errors: list[str] = []
    for row_id, problem, status in caveated:
        tools = _tool_names(f"{problem} {status}")
        if not tools:
            errors.append(f"{row_id}: status is caveated but no registry tool is named")
            continue
        for name in sorted(tools):
            tool = registry.get(name)
            if tool is None:
                errors.append(f"{row_id}: {name} is not in pipeline/tool_registry.py")
                continue
            if not tool.caveat.strip():
                errors.append(f"{row_id}: {name} has an empty Tool.caveat")
            if name not in matrix:
                errors.append(f"{row_id}: {name} has no row in docs/CAVEAT_MATRIX.md")
            elif not matrix[name].strip():
                errors.append(f"{row_id}: {name} has an empty caveat in CAVEAT_MATRIX.md")

    assert not errors, "caveated rows and documentation disagree:\n  " + "\n  ".join(errors)
