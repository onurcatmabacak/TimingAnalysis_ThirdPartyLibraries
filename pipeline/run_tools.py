"""Run one or more registered tools on a prepared source and record provenance.

Usage::

    python pipeline/run_tools.py --source SYNTH_QPO_X-ray --auto
    python pipeline/run_tools.py --source REJ1034+396_X-ray --tools stingray_pds,astropy_lsp
    python pipeline/run_tools.py --all --auto --jobs 2
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import json
import os
import shlex
import subprocess
import sys
import time
import uuid
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import ingest, io_layout, plan_analysis, tool_capabilities
from pipeline.tool_registry import BY_NAME, get


def _command(tool, lc_path, product_path, out_dir, config, name):
    """Every analysis runs in its own image; there is no host fallback."""
    entry = get(tool)
    if entry.status == "external":
        raise RuntimeError(
            f"{tool} is external (no verified image): see docs/HEAVY_TOOLS.md")
    image = f"qpo/{tool}:latest"
    inspect = subprocess.run(["docker", "image", "inspect", image],
                             stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if inspect.returncode != 0:
        raise RuntimeError(
            f"image {image} is not built; run: bash pipeline/runners/build_images.sh {tool}")

    def rel(p):
        return str(Path(p).resolve().relative_to(io_layout.ROOT))

    cmd = [
        "docker", "run", "--rm", "--pull", "never", "--network", "none",
        "--name", name,
        "--user", f"{os.getuid()}:{os.getgid()}",
        "-e", "HOME=/tmp", "-e", "MPLCONFIGDIR=/tmp/mpl",
        "-e", "XDG_CACHE_HOME=/tmp/.cache", "-e", "QPO_IN_CONTAINER=1",
        "-e", f"OMP_NUM_THREADS={tool_capabilities.threads_for(tool)}",
        "-v", f"{io_layout.ROOT}:/work", "-w", "/work",
    ]
    caldb = os.environ.get("QPO_CALDB")
    if caldb:
        cmd += ["-v", f"{caldb}:/caldb:ro", "-e", "CALDB=/caldb"]
    cmd += [
        image,
        "--lc", rel(lc_path), "--product", rel(product_path), "--out", rel(out_dir),
    ]
    if config and Path(config).exists():
        cmd += ["--config", rel(config)]
    return cmd, "docker"


def run_one(source_key: str, tool: str, *, force=False, dry_run=False, timeout=3600,
            quiet=False, config_override: str | None = None) -> dict:
    src = io_layout.load_source(source_key)
    prod_dir = io_layout.prepared_dir(source_key)
    lc_path = prod_dir / "lightcurve.fits"
    product_path = prod_dir / "product.json"
    if not lc_path.exists():
        from pipeline.prepare_inputs import prepare
        prepare(source_key, force=False, quiet=quiet)
    out_dir = io_layout.ensure_output(source_key, tool, clean=force)
    entry = get(tool)
    analysis = (src.get("analysis") or {}).get(tool, {})
    cfg_rel = config_override or analysis.get("config") or entry.config
    cfg_path = io_layout.ROOT / cfg_rel if cfg_rel else None
    name = f"qpo-{tool}-{uuid.uuid4().hex[:8]}"
    record = {
        "tool": tool, "source": source_key, "runner": entry.runner, "status": entry.status,
        "licence": entry.licence, "started": time.time(), "output": str(out_dir),
        "input": str(lc_path), "input_sha256": ingest._sha256(lc_path),
        "image": f"qpo/{tool}:latest",
    }
    try:
        record["image_id"] = subprocess.run(
            ["docker", "image", "inspect", "--format", "{{.Id}}", f"qpo/{tool}:latest"],
            capture_output=True, text=True, timeout=10).stdout.strip() or None
    except Exception:
        record["image_id"] = None
    cmd, kind = _command(tool, lc_path, product_path, out_dir, cfg_path, name)
    record["command"] = " ".join(shlex.quote(c) for c in cmd)
    record["kind"] = kind
    if dry_run:
        record["dry_run"] = True
        return record
    log = io_layout.log_dir(source_key)
    log.mkdir(parents=True, exist_ok=True)
    log_path = log / f"{tool}.log"
    env = os.environ.copy()
    nthreads = tool_capabilities.threads_for(tool)
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[var] = str(nthreads)
    env["QPO_TOOL"] = tool
    env["QPO_SOURCE"] = source_key
    timed_out = False
    try:
        with open(log_path, "w") as fh:
            fh.write(f"# {' '.join(cmd)}\n")
            fh.flush()
            res = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, env=env,
                                 timeout=timeout, cwd=str(io_layout.ROOT))
        record["exit_code"] = res.returncode
    except subprocess.TimeoutExpired:
        timed_out = True
        subprocess.run(["docker", "kill", name], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)
        record["exit_code"] = -9
        record["error"] = f"timeout after {timeout}s; container killed"
    except Exception as exc:
        record["exit_code"] = -1
        record["error"] = f"{type(exc).__name__}: {exc}"
    finally:
        if timed_out:
            subprocess.run(["docker", "rm", "-f", name], stdout=subprocess.DEVNULL,
                           stderr=subprocess.DEVNULL)
    record["finished"] = time.time()
    record["wall_time_s"] = round(record["finished"] - record["started"], 2)
    record["log"] = str(log_path.relative_to(io_layout.ROOT))
    summary = out_dir / "qpo_summary.json"
    record["summary"] = str(summary.relative_to(io_layout.ROOT)) if summary.exists() else None
    envelope_status = None
    if summary.exists():
        try:
            envelope_status = json.loads(summary.read_text()).get("status")
        except Exception:
            envelope_status = "unreadable"
    record["envelope_status"] = envelope_status
    record["ok"] = bool(summary.exists() and record.get("exit_code", 1) == 0
                        and envelope_status != "error")
    (out_dir / "run.json").write_text(json.dumps(record, indent=2) + "\n")
    if not quiet:
        flag = "ok" if record["ok"] else "FAIL"
        print(f"[{flag}] {source_key} / {tool} ({record['wall_time_s']:.1f} s)")
    return record


def run_many(source_key: str, tools: list[str], *, jobs=1, force=False, dry_run=False,
             timeout=3600, quiet=False) -> list[dict]:
    if jobs <= 1:
        return [run_one(source_key, t, force=force, dry_run=dry_run, timeout=timeout, quiet=quiet)
                for t in tools]
    with cf.ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = [pool.submit(run_one, source_key, t, force=force, dry_run=dry_run,
                               timeout=timeout, quiet=quiet) for t in tools]
        return [f.result() for f in futures]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", action="append", default=None)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--tools", default=None, help="comma-separated tool names")
    ap.add_argument("--auto", action="store_true", help="use the planner's recommendation")
    ap.add_argument("--goal", default="auto", choices=("auto", "quick", "qpo", "all", "sensitivity"))
    ap.add_argument("--include-expensive", action="store_true")
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--timeout", type=int, default=3600)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    keys = list(args.source or [])
    if args.all:
        keys += [s["key"] for s in io_layout.iter_sources()]
    keys = list(dict.fromkeys(keys))
    if not keys:
        ap.error("pass --source KEY or --all")
    records = []
    for key in keys:
        if args.tools:
            tools = [t.strip() for t in args.tools.split(",") if t.strip()]
        elif args.auto:
            p = plan_analysis.plan(key, goal=args.goal, include_expensive=args.include_expensive)
            tools = [c["tool"] for c in p["recommended"]]
        else:
            ap.error("pass --tools or --auto")
        print(f"== {key}: {len(tools)} tools: {', '.join(tools)}")
        records += run_many(key, tools, jobs=args.jobs, force=args.force,
                            dry_run=args.dry_run, timeout=args.timeout)
    manifest = io_layout.OUTPUT_ROOT / "run_manifest.json"
    manifest.parent.mkdir(parents=True, exist_ok=True)
    manifest.write_text(json.dumps(records, indent=2) + "\n")
    n_ok = sum(1 for r in records if r.get("ok") or r.get("dry_run"))
    print(f"\n{n_ok}/{len(records)} succeeded; manifest: {manifest.relative_to(io_layout.ROOT)}")
    return 0 if n_ok == len(records) else 1


if __name__ == "__main__":
    raise SystemExit(main())
