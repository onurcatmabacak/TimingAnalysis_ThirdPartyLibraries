"""HENDRICS HENfspec adapter: a real third-party PDS on the canonical light curve.

HENDRICS expects a Stingray-style light-curve FITS (TIME/RATE/ERROR plus a GTI
extension and TIMEUNIT).  The canonical product is close but not identical, so
this adapter writes a temporary compatible copy, runs HENfspec, reads the
resulting PDS, and fits it with the shared maximum-likelihood model.
"""
from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table

from Tools import common
from pipeline import statistics


def _write_hendrics_lc(lc, path: Path):
    t = np.asarray(lc.time, float)
    counts = np.asarray(lc.counts(), float)
    table = Table()
    table["TIME"] = t
    table["RATE"] = np.asarray(lc.rate, float)
    table["ERROR"] = np.asarray(lc.error, float) if lc.error is not None else np.sqrt(np.maximum(counts, 1)) / lc.dt
    table["COUNTS"] = counts
    table["counts"] = counts          # HENDRICS' table recognition looks for lower-case
    table.meta.update({
        "TSTART": float(t[0]), "TSTOP": float(t[-1]), "TIMEDEL": float(lc.dt),
        "TIMEUNIT": "s", "TIMESYS": "TT", "MJDREF": 0.0,
        "TELESCOP": "SYNTH", "INSTRUME": "SYNTH",
    })
    table.write(path, overwrite=True)
    with fits.open(path, mode="append") as hdul:
        gti = fits.BinTableHDU.from_columns([
            fits.Column(name="START", format="D", array=[float(t[0])]),
            fits.Column(name="STOP", format="D", array=[float(t[-1])]),
        ], name="GTI")
        hdul.append(gti)


def run(lc, meta, cfg, warnings):
    from hendrics.io import load_pds

    out = Path(cfg["_out"])
    fftlen = float(cfg.get("fftlen_s") or max(64.0, min(512.0, lc.duration / 8.0)))
    fftlen = min(fftlen, lc.duration)
    norm = cfg.get("norm", "rms")
    lcfile = out / "_hendrics_input.fits"
    _write_hendrics_lc(lc, lcfile)

    for old in out.glob("*_pds.p"):
        old.unlink()
    for old in out.glob("*_pds.nc"):
        old.unlink()

    cmd = ["HENfspec", "-f", f"{fftlen:g}", "--norm", norm, "--kind", "PDS",
           "--bintime", f"{lc.dt:g}", str(lcfile)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    (out / "hendrics.log").write_text((res.stdout or "") + "\n" + (res.stderr or ""))
    if res.returncode != 0:
        raise RuntimeError(f"HENfspec failed: {res.stderr.strip()[-800:]}")

    candidates = sorted(list(out.glob("*_pds.p")) + list(out.glob("*_pds.nc")))
    if not candidates:
        raise RuntimeError("HENfspec produced no *_pds.p/nc product")
    pds_path = candidates[-1]
    ps = load_pds(str(pds_path))
    freq = np.asarray(ps.freq, float)
    power = np.asarray(ps.power, float)
    m = int(np.atleast_1d(getattr(ps, "m", 1))[0])
    mean_rate = float(np.asarray(lc.counts()).sum() / (lc.time.size * lc.dt))
    floor = statistics.poisson_floor(m, mean_rate)

    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    fmin = max(fmin, float(freq[0]))
    fmax = min(fmax, float(freq[-1]))
    keep = (freq >= fmin) & (freq <= fmax)
    freq, power = freq[keep], power[keep]
    if freq.size < 20:
        raise ValueError("HENDRICS PDS has too few bins in the requested band")

    null_fit, qpo_fit, family = statistics.fit_qpo_psd(
        freq, power, m=m, null=cfg.get("null_model", "auto"),
        n_starts=int(cfg.get("n_starts", 4)), floor=floor)
    summary = statistics.qpo_summary_from_fits(null_fit, qpo_fit)
    q = qpo_fit.params
    model_curve = statistics.qpo_model(freq, qpo_fit, null_fit, family, float(freq[0]), floor)

    peaks = statistics.cluster_peaks(freq, power, n_max=int(cfg.get("n_candidates", 5)))
    best = dict(summary)
    best["power"] = float(power[np.argmin(np.abs(freq - q["f0"]))]) if np.isfinite(q["f0"]) else None
    # Keep the upstream PDS product, remove HENDRICS' temporary input tree.
    kept = out / f"hendrics_pds{pds_path.suffix}"
    shutil.copyfile(pds_path, kept)
    for tmp in out.glob("_hendrics_input*"):
        if tmp.is_dir():
            shutil.rmtree(tmp, ignore_errors=True)
        else:
            tmp.unlink()
    art = {
        "periodogram": common.save_series(out, "periodogram",
                                          {"frequency_hz": freq, "power": power}),
        "hendrics_log": "hendrics.log",
        "pds_pickle": kept.name,
    }
    if cfg.get("figure", True):
        fig = common.plot_periodogram(out, freq, power, q["f0"],
                                      ylabel="Fractional rms power", model=model_curve)
        if fig:
            art["figure"] = fig
    return {
        "method": {
            "name": "HENDRICS HENfspec (PDS) + shared Lorentzian fit",
            "normalization": norm, "fftlen_s": fftlen, "n_segments": m,
            "frequency_grid": {"f_min_hz": fmin, "f_max_hz": fmax, "n": int(freq.size)},
            "significance": "boundary-corrected likelihood ratio + Delta BIC",
        },
        "qpo": {"detected": bool(summary["detected"]), "n_candidates": len(peaks),
                "best": best,
                "candidates": [{"frequency_hz": float(a), "power": float(b)} for a, b, _ in peaks]},
        "model": {"null": {**null_fit.info(), "family": family},
                  "alternative": qpo_fit.info(),
                  "comparison": {"delta_bic": summary["delta_bic"],
                                 "delta_aic": summary["delta_aic"],
                                 "delta_loglike": summary["delta_loglike"]}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("hendrics_pds", run, description=__doc__,
             version=common.package_version("hendrics"))


if __name__ == "__main__":
    main()
