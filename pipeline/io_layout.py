"""Canonical source-keyed layout for timing products.

Inputs
------
``inputs/<source_key>/source.json``
    One manifest per science source.  ``raw/`` holds the canonical, unmodified
    data (event list, light curve, or both).
``inputs/catalog.json``
    Cross-source catalogue of curated public QPO sources (class, band,
    archive recipe, literature reference).

Outputs
-------
``outputs/<tool>/<source_key>/``
    Every result file for one source and one tool.  The tree is keyed by tool
    first so a tool's products across all sources sit together.

Prepared canonical light curves live in
``work/prepared/<source_key>/`` and are deliberately not committed.
"""
from __future__ import annotations

import json
import math
import re
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INPUT_ROOT = ROOT / "inputs"
OUTPUT_ROOT = ROOT / "outputs"
WORK_ROOT = ROOT / "work"
PREPARED_ROOT = WORK_ROOT / "prepared"
LOG_ROOT = WORK_ROOT / "logs"
CONFIG_ROOT = ROOT / "configs"
SCHEMA_ROOT = ROOT / "schemas"


def slug(text: str) -> str:
    """Filesystem-safe token that keeps the science name readable."""
    text = str(text).strip().replace(" ", "_")
    text = text.replace("+", "p").replace("/", "_").replace("(", "").replace(")", "")
    text = re.sub(r"[^A-Za-z0-9_.-]+", "_", text)
    return text.strip("._") or "source"


def source_key(name: str, band: str) -> str:
    """Return the canonical ``<name>_<band>`` key.

    Timing keys do not encode redshift: the same AGN observed in X-rays and in
    the optical is two datasets with different systematics, and the band must
    stay in the key.  A manifest may override the key explicitly.
    """
    return f"{slug(name)}_{slug(band)}"


def source_dir(key: str) -> Path:
    return INPUT_ROOT / key


def output_dir(key: str, tool: str) -> Path:
    return OUTPUT_ROOT / slug(tool) / key


def prepared_dir(key: str) -> Path:
    return PREPARED_ROOT / key


def log_dir(key: str) -> Path:
    return LOG_ROOT / key


def load_source(key: str) -> dict:
    p = source_dir(key) / "source.json"
    if not p.exists():
        raise FileNotFoundError(f"no source manifest: {p}")
    d = json.loads(p.read_text())
    d["_path"] = str(p.parent)
    d.setdefault("key", key)
    return d


def iter_sources() -> list[dict]:
    if not INPUT_ROOT.exists():
        return []
    out = []
    for p in sorted(INPUT_ROOT.glob("*/source.json")):
        try:
            d = json.loads(p.read_text())
        except Exception:
            continue
        d.setdefault("key", p.parent.name)
        d["_path"] = str(p.parent)
        out.append(d)
    return out


def iter_output_dirs() -> list[tuple[str, str, Path]]:
    """Return ``(tool, source_key, path)`` for every product tree."""
    if not OUTPUT_ROOT.exists():
        return []
    out: list[tuple[str, str, Path]] = []
    for tool_dir in sorted(OUTPUT_ROOT.iterdir()):
        if not tool_dir.is_dir() or tool_dir.name.startswith("."):
            continue
        for src_dir in sorted(tool_dir.iterdir()):
            if not src_dir.is_dir() or src_dir.name.startswith("."):
                continue
            out.append((tool_dir.name, src_dir.name, src_dir))
    return out


def ensure_output(key: str, tool: str, clean: bool = False) -> Path:
    out = output_dir(key, tool)
    if clean and out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True, exist_ok=True)
    return out


def ensure_prepared(key: str, clean: bool = False) -> Path:
    out = prepared_dir(key)
    if clean and out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True, exist_ok=True)
    return out


def write_source(key: str, data: dict) -> Path:
    p = source_dir(key) / "source.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    return p


def format_seconds(value: float | None) -> str:
    if value is None or not math.isfinite(float(value)):
        return "unknown"
    return f"{float(value):.6g}"
