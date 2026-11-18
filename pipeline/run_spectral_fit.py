"""Run spectral_timing then the RMF/ARF-aware phase-spectrum fit.

    python pipeline/run_spectral_fit.py --source SYNTH_PHASE_X-ray

The first step writes one PHA per QPO phase bin; the second folds a continuum
model through the response and recovers the soft/hard rms and lag.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import io_layout, run_tools


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", default="SYNTH_PHASE_X-ray")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    source = args.source
    src = io_layout.load_source(source)
    if not (src.get("files") or {}).get("events"):
        raise SystemExit(f"{source}: need an event list (files.events)")

    run_tools.run_one(source, "spectral_timing", force=args.force, timeout=1800)

    cfg_dir = io_layout.WORK_ROOT / "configs"
    cfg_dir.mkdir(parents=True, exist_ok=True)
    cfg = json.loads((io_layout.CONFIG_ROOT / "spectral_fit" / "default.json").read_text())
    cfg["phase_spectra_dir"] = f"outputs/spectral_timing/{source}/phase_spectra"
    cfg_path = cfg_dir / f"spectral_fit_{source}.json"
    cfg_path.write_text(json.dumps(cfg, indent=2) + "\n")

    record = run_tools.run_one(source, "spectral_fit", force=args.force,
                               timeout=3600,
                               config_override=str(cfg_path.relative_to(io_layout.ROOT)))
    if record.get("exit_code") not in (0, None):
        raise SystemExit(f"spectral_fit failed; see {record.get('log')}")

    summary = json.loads((io_layout.OUTPUT_ROOT / "spectral_fit" / source / "qpo_summary.json").read_text())
    if summary.get("status") != "ok":
        raise SystemExit(f"spectral_fit did not produce a valid envelope: {summary.get('warnings')}")
    payload = summary["model"]["spectral_fit"]
    truth = payload.get("truth") or {}
    recovered = payload.get("recovered") or {}
    print(json.dumps({"source": source, "recovered": recovered, "truth": truth,
                      "lag_deg": payload.get("lag_deg")}, indent=2))
    # Hard assertions: a 30%/10% injected modulation must be recovered to 0.05.
    if truth.get("soft_rms") is not None:
        if abs(recovered["soft_rms"] - truth["soft_rms"]) > 0.05:
            raise SystemExit("spectral_fit: soft-band rms not recovered")
    if truth.get("hard_rms") is not None:
        if abs(recovered["hard_rms"] - truth["hard_rms"]) > 0.05:
            raise SystemExit("spectral_fit: hard-band rms not recovered")
    if truth.get("lag_cycles") is not None:
        if abs(abs(recovered["lag_cycles"]) - abs(truth["lag_cycles"])) > 0.05:
            raise SystemExit("spectral_fit: soft/hard phase lag not recovered")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
