"""Calibrate the BADMET adapter against the published 1000-row mock catalogue.

The paper's mock table carries the true mass and the three measured indicators
for every row, so this is an end-to-end check of the relations and of the
Gaussian likelihood: run the BADMET estimator's posterior mode on all 1000
rows and report the bias, scatter and 0.3-dex containment per method.

    docker run --rm --network none -v "$PWD:/work" -w /work \
      --entrypoint python qpo/badmet:latest -m Tools.badmet.verify \
      --out outputs/badmet_verification
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy import optimize

from Tools.badmet.run import (DATA, LX_REL_ERR, NXV_REL_ERR, TAU_REL_ERR,
                              expected_log_tau, expected_lx, mass_from_nxv)

METHODS = ("Timescale", "X-ray luminosity", "Excess variance", "Combination")


def _estimator(row, method):
    from badmet import MassEstimator
    est = MassEstimator()
    want = METHODS[:-1] if method == "Combination" else (method,)
    for name in want:
        if name == "Timescale":
            est.add_tau(float(row["LOGTAU_EST"]), float(row["baseline"]),
                        float(row["ncadence"]), expected_log_tau, TAU_REL_ERR,
                        args=[float(row["z"])], args_err=[0.0])
        elif name == "X-ray luminosity":
            est.add_param(float(row["LOGLX_EST"]), 0.0, expected_lx, LX_REL_ERR)
        elif name == "Excess variance":
            est.add_Mparam(mass_from_nxv, NXV_REL_ERR,
                           args=[float(row["log_sigma2_NXV_EST"])], args_err=[0.0])
    return est


def _mode(est):
    res = optimize.minimize_scalar(
        lambda m: -float(est.log_likelihood(np.array([m]))),
        bounds=(4.0, 12.0), method="bounded", options={"xatol": 1e-4})
    return float(res.x)


def _summary(truth, estimate):
    truth = np.asarray(truth, float)
    estimate = np.asarray(estimate, float)
    delta = estimate - truth
    return {
        "n": int(truth.size),
        "bias_dex": float(np.median(delta)),
        "scatter_dex": float(1.4826 * np.median(np.abs(delta - np.median(delta)))),
        "rms_dex": float(np.sqrt(np.mean(delta ** 2))),
        "mae_dex": float(np.median(np.abs(delta))),
        "within_0p3_dex": float(np.mean(np.abs(delta) < 0.3)),
        "within_0p5_dex": float(np.mean(np.abs(delta) < 0.5)),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default="outputs/badmet_verification")
    ap.add_argument("--limit", type=int, default=0, help="0 = all rows")
    args = ap.parse_args()
    with open(DATA / "badmet_mock1000.csv", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if args.limit:
        rows = rows[:args.limit]
    truth = np.array([float(r["LOGMBH_TRUE"]) for r in rows])
    estimates = {m: [] for m in METHODS}
    for row in rows:
        for method in METHODS:
            estimates[method].append(_mode(_estimator(row, method)))
    report = {"n_rows": len(rows), "methods": {},
              "caveat": "posterior mode, not the MCMC median; the paper table's "
                        "mock indicators are used exactly as published"}
    for method in METHODS:
        report["methods"][method] = _summary(truth, estimates[method])
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "badmet_mock_calibration.json").write_text(json.dumps(report, indent=2) + "\n")
    with open(out / "badmet_mock_estimates.csv", "w") as fh:
        fh.write("LOGMBH_TRUE," + ",".join(m.replace(" ", "_") for m in METHODS) + "\n")
        for i, t in enumerate(truth):
            fh.write(f"{t:.8f}," + ",".join(f"{estimates[m][i]:.8f}" for m in METHODS) + "\n")
    print(json.dumps(report, indent=2))
    worst = max(v["scatter_dex"] for v in report["methods"].values())
    if worst > 1.5:
        raise SystemExit(f"BADMET mock calibration scatter too large: {worst:.2f} dex")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
