"""Compare the 512/1024/2048/4096/8192 s coadded-PDS results."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout

SOURCES = {"AQLX1": "Aql X-1", "4U1608": "4U 1608-52",
           "4U1636": "4U 1636-53", "4U1728": "4U 1728-34"}
SCALES = ["512", "1024", "2048", "4096", "8192"]


def main():
    out = {}
    for key, name in SOURCES.items():
        path = io_layout.OUTPUT_ROOT / "archival_survey" / key / "multiscale_survey.json"
        if not path.exists():
            continue
        data = json.loads(path.read_text())
        by_scale = {s: {"n": 0, "obs": set(), "freqs": [], "rms": [], "dbic": []}
                    for s in SCALES}
        for r in data["results"]:
            for seg, v in r.get("scales", {}).items():
                for c in v["candidates"]:
                    d = by_scale.setdefault(seg, {"n": 0, "obs": set(), "freqs": [], "rms": [], "dbic": []})
                    d["n"] += 1
                    d["obs"].add(r["obsid"])
                    d["freqs"].append(c["frequency_hz"])
                    d["rms"].append(c["rms_fraction"])
                    d["dbic"].append(c["delta_bic"])
        rows = []
        for s in SCALES:
            d = by_scale.get(s)
            if not d or not d["n"]:
                rows.append({"scale_s": int(s), "n_candidates": 0})
                continue
            rows.append({
                "scale_s": int(s), "n_candidates": d["n"], "n_observations": len(d["obs"]),
                "freq_min": float(np.min(d["freqs"])), "freq_max": float(np.max(d["freqs"])),
                "rms_median": float(np.median(d["rms"])),
                "dbic_median": float(np.median(d["dbic"])),
            })
        out[key] = {"source": name, "scales": rows}
    target = io_layout.OUTPUT_ROOT / "archival_survey" / "multiscale_comparison.json"
    target.write_text(json.dumps(out, indent=2) + "\n")
    for key, v in out.items():
        print(f"== {v['source']}")
        for r in v["scales"]:
            if r["n_candidates"]:
                print(f"  {r['scale_s']:5d} s  n={r['n_candidates']:3d}  "
                      f"obs={r['n_observations']:3d}  "
                      f"f={r['freq_min']:.0f}-{r['freq_max']:.0f} Hz  "
                      f"rms={r['rms_median']:.3f}  dBIC={r['dbic_median']:.0f}")
            else:
                print(f"  {r['scale_s']:5d} s  n=0")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
