"""PyLCSIM-style simulation runner.

This tool does not analyse a light curve: it generates one from a PSD model and
records the ground truth.  It exists so injection/recovery can be driven through
the same orchestration as the detectors.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from astropy.table import Table

from Tools import common
from pipeline import simulate


def run(lc, meta, cfg, warnings):
    sim = simulate.simulate(
        duration=float(cfg.get("duration_s", lc.duration or 10000.0)),
        dt=float(cfg.get("dt_s", lc.dt or 0.1)),
        mean_rate=float(cfg.get("mean_rate", 100.0)),
        red_rms=float(cfg.get("red_rms", 0.05)),
        beta=float(cfg.get("beta", 1.0)),
        qpo_freq=float(cfg.get("qpo_freq_hz", 1.0)),
        qpo_rms=float(cfg.get("qpo_rms", 0.1)),
        qpo_q=float(cfg.get("qpo_q", 8.0)),
        seed=int(cfg.get("seed", 42)),
    )
    out = Path(cfg["_out"])
    table = Table()
    table["TIME"] = sim["time"]
    table["RATE"] = sim["rate"]
    table["ERROR"] = sim["error"]
    table["COUNTS"] = sim["counts"]
    table.write(out / "simulated_lightcurve.fits", overwrite=True)
    (out / "truth.json").write_text(json.dumps(sim["truth"], indent=2) + "\n")
    warnings.append("simulator: the 'qpo' block is the injected truth, not a detection")
    return {
        "method": {"name": "PyLCSIM-style PSD simulation", "family": "simulation"},
        "qpo": {"detected": False, "n_candidates": 0, "best": None, "candidates": []},
        "model": {"simulation": sim["truth"],
                  "note": "a simulator is never a detector in the comparison table"},
        "artifacts": {"simulated_lightcurve": "simulated_lightcurve.fits",
                      "truth": "truth.json"},
        "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("pylcsim", run, description=__doc__, version=common.package_version("pylcsim"))


if __name__ == "__main__":
    main()
