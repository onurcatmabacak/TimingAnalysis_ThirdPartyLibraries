"""CI smoke test: images + one container per family + consensus + upper limit."""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout, upper_limits

IMAGES = ["qpo/base:latest", "qpo/pds_lorentz:latest", "qpo/astropy_lsp:latest",
          "qpo/gp_celerite:latest", "qpo/hendrics_pds:latest",
          "qpo/phase_resolved:latest", "qpo/multiband_timing:latest",
          "qpo/vmd4qpo:latest", "qpo/badmet:latest", "qpo/spectral_fit:latest"]


def _check_images():
    for image in IMAGES:
        r = subprocess.run(["docker", "image", "inspect", image],
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if r.returncode:
            raise SystemExit(f"missing image {image}; run: make images")


def _run(cmd):
    print("$ " + " ".join(str(c) for c in cmd))
    r = subprocess.run([str(c) for c in cmd], cwd=str(io_layout.ROOT))
    if r.returncode:
        raise SystemExit(f"command failed: {' '.join(str(c) for c in cmd)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", default="SMOKE_QPO_X-ray")
    ap.add_argument("--jobs", type=int, default=2)
    args = ap.parse_args()
    _check_images()
    py = sys.executable
    _run([py, "pipeline/simulate.py", "--key", args.source, "--duration", "10000",
          "--dt", "0.1", "--qpo-freq", "1.5", "--qpo-rms", "0.15", "--qpo-q", "8",
          "--red-rms", "0.0", "--seed", "7"])
    _run([py, "pipeline/prepare_inputs.py", "--source", args.source, "--force"])
    _run([py, "pipeline/run_tools.py", "--source", args.source,
          "--tools", "pds_lorentz,astropy_lsp,gp_celerite,hendrics_pds",
          "--jobs", str(args.jobs), "--force", "--timeout", "900"])
    _run([py, "pipeline/collect_results.py"])
    _run([py, "pipeline/compare_qpo_tools.py", "--source", args.source])
    comp = json.loads((io_layout.OUTPUT_ROOT / "comparison" / args.source / "comparison.json").read_text())
    if not comp["summary"]["consensus"]:
        raise SystemExit("smoke: no cross-family consensus on the strong QPO")
    _run([py, "pipeline/upper_limits.py", "--source", args.source, "--frequencies", "1.5"])
    lim = json.loads((io_layout.OUTPUT_ROOT / "upper_limits" / args.source / "upper_limits.json").read_text())
    if not any(r.get("rms_fraction_90") for r in lim["results"]):
        raise SystemExit("smoke: no upper-limit product")
    _run([py, "pipeline/validate_outputs.py"])

    # BADMET: bounded-time catalogue run, then a structural check of the mass.
    out = io_layout.WORK_ROOT / "smoke_badmet"
    _run(["docker", "run", "--rm", "--pull", "never", "--network", "none",
          "--user", f"{__import__('os').getuid()}:{__import__('os').getgid()}",
          "-e", "HOME=/tmp", "-e", "QPO_IN_CONTAINER=1",
          "-v", f"{io_layout.ROOT}:/work", "-w", "/work",
          "qpo/badmet:latest", "--out", str(out.relative_to(io_layout.ROOT)),
          "--config", "configs/badmet/default.json"])
    bad = json.loads((out / "qpo_summary.json").read_text())
    est = (bad.get("model") or {}).get("mass_estimates") or {}
    if bad.get("status") != "ok" or not est.get("mass_estimates"):
        raise SystemExit("smoke: BADMET did not produce a mass posterior")
    print("BADMET OK:", est["best"]["median"], "dex")

    print("SMOKE OK: consensus", comp["summary"]["consensus_frequency_hz"],
          "Hz, families", comp["summary"]["consensus_n_families"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
