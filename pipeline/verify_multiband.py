"""Verify the multiband layer on synthetic and real simultaneous data.

Synthetic pair: coherence is recovered and detected.
RE J1034+396 PN+OM: only a 99% shift-null candidate, never a 99.9% detection.
XMM fast datasets (Mrk 766, 3C 120, 1ES 1028+511): gapped-segmented analysis;
if the raw products are present, assert a null at 99.9% with many segments.

Real datasets are skipped when ``inputs/<key>/raw`` is absent, so this runs in
CI without the large archives.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout

CASES = [
    # key1, key2, config, expectation
    ("SYNTH_MB_X-ray", "SYNTH_MB_optical", "configs/multiband_timing/default.json", "detect"),
    ("REJ1034_X-ray", "REJ1034_optical", "configs/multiband_timing/default.json", "candidate99"),
    ("MKN766_X-ray", "MKN766_optical", "configs/multiband_timing/gapped.json", "null"),
    ("3C120_X-ray", "3C120_optical", "configs/multiband_timing/gapped.json", "null"),
    ("1ES1028_X-ray", "1ES1028_optical", "configs/multiband_timing/gapped.json", "null"),
]


def _raw_present(key):
    return (io_layout.source_dir(key) / "raw").exists() and any(
        (io_layout.source_dir(key) / "raw").glob("*.fits"))


def _run(k1, k2, cfg):
    subprocess.run([sys.executable, "pipeline/prepare_inputs.py", "--source", k1],
                   cwd=io_layout.ROOT, check=True)
    subprocess.run([sys.executable, "pipeline/prepare_inputs.py", "--source", k2],
                   cwd=io_layout.ROOT, check=True)
    subprocess.run([sys.executable, "pipeline/run_multiband.py", "--source1", k1,
                    "--source2", k2, "--config", cfg], cwd=io_layout.ROOT, check=True,
                   stdout=subprocess.DEVNULL)
    return json.loads((io_layout.OUTPUT_ROOT / "multiband" / f"{k1}__{k2}" / "multiband.json").read_text())


def main():
    report = {"cases": [], "skipped": []}
    for k1, k2, cfg, expectation in CASES:
        if not (_raw_present(k1) and _raw_present(k2)):
            report["skipped"].append(f"{k1}+{k2}")
            continue
        d = _run(k1, k2, cfg)
        row = {"pair": f"{k1}+{k2}", "expectation": expectation,
               "coherence": d["coherence"], "frequency_hz": d["frequency_hz"],
               "n_segments": d["n_segments"], "claim_level": d["claim_level"],
               "candidate_99pct": d["candidate_99pct"], "detected": d["detected"]}
        report["cases"].append(row)
        if expectation == "detect" and not d["detected"]:
            raise SystemExit(f"{row['pair']}: expected a detection")
        if expectation == "candidate99" and not d["candidate_99pct"]:
            raise SystemExit(f"{row['pair']}: expected a 99% candidate")
        if expectation == "null" and d["claim_level"] != "null":
            raise SystemExit(f"{row['pair']}: expected a null, got {d['claim_level']}")
        if expectation == "null" and d["n_segments"] < 20:
            raise SystemExit(f"{row['pair']}: too few segments ({d['n_segments']})")
    out = io_layout.OUTPUT_ROOT / "multiband_verification.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
