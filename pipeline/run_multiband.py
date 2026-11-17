"""Run the multiband coherence/lag container on two prepared sources."""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import uuid
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source1", required=True)
    ap.add_argument("--source2", required=True)
    ap.add_argument("--config", default="configs/multiband_timing/default.json")
    ap.add_argument("--frequency", type=float, default=None)
    args = ap.parse_args()
    p1 = io_layout.prepared_dir(args.source1)
    p2 = io_layout.prepared_dir(args.source2)
    out = io_layout.OUTPUT_ROOT / "multiband" / f"{args.source1}__{args.source2}"
    out.mkdir(parents=True, exist_ok=True)
    image = "qpo/multiband_timing:latest"
    if subprocess.run(["docker", "image", "inspect", image], capture_output=True).returncode:
        raise SystemExit(f"{image} not built; run: bash pipeline/runners/build_images.sh multiband_timing")
    name = f"qpo-multiband-{uuid.uuid4().hex[:8]}"
    cmd = ["docker", "run", "--rm", "--pull", "never", "--network", "none", "--name", name,
           "--user", f"{os.getuid()}:{os.getgid()}",
           "-e", "HOME=/tmp", "-e", "MPLCONFIGDIR=/tmp/mpl", "-e", "XDG_CACHE_HOME=/tmp/.cache",
           "-e", "QPO_IN_CONTAINER=1",
           "-v", f"{io_layout.ROOT}:/work", "-w", "/work", image,
           "--lc1", str((p1 / "lightcurve.fits").relative_to(io_layout.ROOT)),
           "--product1", str((p1 / "product.json").relative_to(io_layout.ROOT)),
           "--lc2", str((p2 / "lightcurve.fits").relative_to(io_layout.ROOT)),
           "--product2", str((p2 / "product.json").relative_to(io_layout.ROOT)),
           "--out", str(out.relative_to(io_layout.ROOT)),
           "--config", args.config]
    if args.frequency is not None:
        # The tool reads frequency_hz from the config; pass a temporary one.
        cfg = json.loads((io_layout.ROOT / args.config).read_text())
        cfg["frequency_hz"] = args.frequency
        tmp = io_layout.ROOT / "configs" / "multiband_timing" / "_run.json"
        tmp.write_text(json.dumps(cfg, indent=2))
        cmd[-1] = str(tmp.relative_to(io_layout.ROOT))
    print(" ".join(cmd))
    res = subprocess.run(cmd)
    if res.returncode:
        raise SystemExit(res.returncode)
    record = {"kind": "docker", "image": image,
              "image_id": subprocess.run(["docker", "image", "inspect", "--format", "{{.Id}}", image],
                                         capture_output=True, text=True).stdout.strip() or None,
              "command": " ".join(cmd), "source_1": args.source1,
              "source_2": args.source2, "output": str(out.relative_to(io_layout.ROOT))}
    (out / "run.json").write_text(json.dumps(record, indent=2) + "\n")
    print((out / "multiband.json").read_text())


if __name__ == "__main__":
    raise SystemExit(main())
