"""Fail if the registry, Dockerfiles, configs, runners and docs drift apart."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout
from pipeline.tool_registry import TOOLS


def main():
    errors = []
    build = (io_layout.ROOT / "pipeline/runners/build_images.sh").read_text()
    matrix = (io_layout.ROOT / "docs/TOOL_MATRIX.md").read_text()
    digests = {}
    dp = io_layout.ROOT / "docs/image_digests.json"
    if dp.exists():
        digests = json.loads(dp.read_text())
    for t in TOOLS:
        if t.status == "external":
            continue
        tool_dir = io_layout.ROOT / "Tools" / t.name
        if not (tool_dir / "Dockerfile").exists():
            errors.append(f"{t.name}: missing Dockerfile")
        if not (tool_dir / "README.md").exists():
            errors.append(f"{t.name}: missing README")
        if not (io_layout.ROOT / t.config).exists():
            errors.append(f"{t.name}: missing config {t.config}")
        if t.runner.startswith("pipeline/") and not (io_layout.ROOT / t.runner).exists():
            errors.append(f"{t.name}: missing runner {t.runner}")
        if t.name not in build:
            errors.append(f"{t.name}: not in build_images.sh")
        if f"`{t.name}`" not in matrix:
            errors.append(f"{t.name}: not mentioned in docs/TOOL_MATRIX.md")
        if digests and f"qpo/{t.name}:latest" not in digests:
            errors.append(f"{t.name}: no image digest")
    if errors:
        print("registry/docs drift:")
        for e in errors:
            print("  -", e)
        return 1
    print(f"registry/docs consistent ({len(TOOLS)} tools)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
