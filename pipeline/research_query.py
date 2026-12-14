"""Run a bounded physics-intern research query and archive its answer.

This is an optional sidecar: it never writes a QPO number into ``outputs/``.
The deterministic pipeline is the authority for measurements; physics-intern
is used for derivations, literature audits and adversarial method review.

Examples::

    python pipeline/research_query.py --dry-run
    python pipeline/research_query.py --max-iterations 8 \
        --max-total-output-tokens 60000
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import io_layout

DEFAULT_HOME = Path(
    os.environ.get("PHYSICS_INTERN_HOME")
    or (Path.home() / "Documents" / "physics-intern")
).expanduser()
DEFAULT_PROBLEM = io_layout.ROOT / "research" / "qpo_method_audit.yaml"
DEFAULT_CONFIG = io_layout.ROOT / "research" / "config.deepseek-flash.yaml"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--problem", default=str(DEFAULT_PROBLEM))
    ap.add_argument("--config", default=str(DEFAULT_CONFIG))
    ap.add_argument("--workspace", default="work/research/qpo_method_audit_flash")
    ap.add_argument("--physics-intern", default=os.environ.get("PHYSICS_INTERN_HOME", str(DEFAULT_HOME)))
    ap.add_argument("--model", default=None)
    ap.add_argument("--max-iterations", type=int, default=8)
    ap.add_argument("--max-total-output-tokens", type=int, default=60000)
    ap.add_argument("--max-wall-seconds", type=int, default=1200)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    home = Path(args.physics_intern)
    exe = home / ".venv" / "bin" / "physics_intern"
    if not exe.exists():
        raise SystemExit(f"physics-intern CLI not found at {exe}; pass --physics-intern")
    problem = Path(args.problem)
    config = Path(args.config)
    workspace = Path(args.workspace)
    if not workspace.is_absolute():
        workspace = io_layout.ROOT / workspace
    cmd = [str(exe), str(problem), "--config", str(config),
           "--workspace-dir", str(workspace),
           "--max-iterations", str(args.max_iterations),
           "--max-total-output-tokens", str(args.max_total_output_tokens),
           "--max-wall-seconds", str(args.max_wall_seconds)]
    if args.model:
        cmd += ["--model", args.model]
    print(" ".join(cmd))
    if args.dry_run:
        return 0
    res = subprocess.run(cmd, cwd=str(home))
    answer = workspace / "ANSWER.md"
    if answer.exists():
        out = io_layout.ROOT / "docs" / "research" / "physics_intern_answer.md"
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(answer, out)
        print(f"[ok] answer copied to {out.relative_to(io_layout.ROOT)}")
    else:
        print("[note] no ANSWER.md; inspect the workspace for the research state")
    return res.returncode


if __name__ == "__main__":
    raise SystemExit(main())
