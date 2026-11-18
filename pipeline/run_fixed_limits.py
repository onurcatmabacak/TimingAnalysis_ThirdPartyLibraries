"""Run WWZ and GP at a fixed frequency, then report 90% upper limits."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout, run_tools, upper_limits


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", required=True)
    ap.add_argument("--frequency", type=float, required=True)
    ap.add_argument("--tools", default="wwz_libwwz,gp_celerite")
    args = ap.parse_args()
    tools = [t.strip() for t in args.tools.split(",") if t.strip()]
    for tool in tools:
        base = json.loads((io_layout.ROOT / f"configs/{tool}/default.json").read_text())
        base["frequency_hz"] = float(args.frequency)
        cfg = io_layout.ROOT / f"configs/{tool}/_fixed_auto.json"
        cfg.write_text(json.dumps(base, indent=2) + "\n")
        run_tools.run_one(args.source, tool, force=True, timeout=1200,
                          config_override=str(cfg.relative_to(io_layout.ROOT)))
    res = upper_limits.limits_for_source(args.source, tools=tools,
                                         frequencies=[args.frequency])
    for row in res["results"]:
        print(f"{row['tool']:16s} {row['frequency_hz']:.6g} Hz  "
              f"rms90={row.get('rms_fraction_90')}")


if __name__ == "__main__":
    raise SystemExit(main())
