"""Energy-resolved timing: rms spectrum, covariance spectrum and lags.

This is the multi-band X-ray spectral-timing layer.  It bins an event list in
several energy bands, measures the fractional rms in each band, and computes
the coherence, covariance and phase lag of every band relative to a reference
band at the QPO frequency.  It also writes phase-resolved PHA spectra that can
be fitted with XSPEC once a response is supplied.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy import signal

from Tools import common
from Tools.phase_resolved.run import _read_events, phase_bin_exposure
from pipeline import missions


def _pha(path: Path, channel, counts, exposure, telescope, instrument):
    pha = fits.BinTableHDU.from_columns([
        fits.Column(name="CHANNEL", format="J", array=np.asarray(channel, int)),
        fits.Column(name="COUNTS", format="J", array=np.asarray(counts, int)),
        fits.Column(name="STAT_ERR", format="E", array=np.sqrt(np.maximum(counts, 0))),
        fits.Column(name="EXPOSURE", format="E", array=np.full(len(channel), exposure)),
        fits.Column(name="BACKSCAL", format="E", array=np.ones(len(channel))),
    ], name="SPECTRUM")
    h = pha.header
    h["TELESCOP"] = telescope
    h["INSTRUME"] = instrument
    h["HDUCLASS"] = "OGIP"
    h["HDUCLAS1"] = "SPECTRUM"
    h["HDUCLAS2"] = "TOTAL"
    h["HDUVERS"] = "1.2.1"
    h["DETCHANS"] = len(channel)
    h["CHANTYPE"] = "PI"
    h["EXPOSURE"] = float(exposure)
    h["AREASCAL"] = 1.0
    h["BACKSCAL"] = 1.0
    h["POISSERR"] = True
    h["BACKFILE"] = "none"
    h["RESPFILE"] = "none"
    h["ANCRFILE"] = "none"
    fits.HDUList([fits.PrimaryHDU(), pha]).writeto(path, overwrite=True)


def run(lc, meta, cfg, warnings):
    raw = meta.get("raw_events")
    if not raw:
        raise ValueError("spectral_timing needs an event list")
    path = common.ROOT / raw
    time, pi, gtis = _read_events(path)
    mission = cfg.get("mission") or meta.get("mission")
    scale = float(cfg.get("pi_scale_kev") or meta.get("pi_scale_kev") or missions.pi_scale_kev(mission) or 0)
    if scale <= 0:
        raise ValueError("no PI calibration for spectral_timing")
    energy = pi * scale
    f0 = float(cfg.get("frequency_hz") or meta.get("expected_qpo_hz") or 0)
    if f0 <= 0:
        raise ValueError("spectral_timing needs frequency_hz or expected_qpo_hz")
    dt = float(cfg.get("dt_s") or meta.get("bin_time_s") or 0.1)
    bands = cfg.get("bands_kev") or [[0.5, 1.0], [1.0, 2.0], [2.0, 4.0], [4.0, 10.0]]
    t0, t1 = float(time.min()), float(time.max())
    edges = np.arange(t0, t1 + dt, dt)
    if edges.size < 64:
        raise ValueError("too few bins for spectral timing")
    centers = 0.5 * (edges[:-1] + edges[1:])
    exposure = float(sum(b - a for a, b in gtis)) if gtis else t1 - t0
    rates, rmss, counts_all = [], [], []
    for lo, hi in bands:
        sel = (energy >= lo) & (energy <= hi)
        counts, _ = np.histogram(time[sel], bins=edges)
        counts = counts.astype(float)
        rate = counts / dt
        mean = float(rate.mean())
        rms = float(np.sqrt(max(np.var(rate) - mean / dt, 0.0)) / mean) if mean > 0 else float("nan")
        rates.append(rate - mean)
        rmss.append(rms)
        counts_all.append(counts)
    ref = int(cfg.get("reference_band", 0))
    nperseg = int(min(cfg.get("nperseg", 1024), max(256, centers.size // 4)))
    fs = 1.0 / dt
    rows = []
    for i, (lo, hi) in enumerate(bands):
        if i == ref:
            continue
        f, coh = signal.coherence(rates[ref], rates[i], fs=fs, nperseg=nperseg)
        _, pxy = signal.csd(rates[ref], rates[i], fs=fs, nperseg=nperseg)
        idx = int(np.argmin(np.abs(f - f0)))
        rows.append({"band_kev": [float(lo), float(hi)],
                     "coherence": float(coh[idx]),
                     "lag_s": float(np.angle(pxy[idx]) / (2 * np.pi * f[idx])),
                     "lag_deg": float(np.degrees(np.angle(pxy[idx]))),
                     "covariance": float(np.real(pxy[idx])),
                     "rms_fraction": float(rmss[i])})
    # Phase-resolved PHA spectra (one file per phase bin).
    out = Path(cfg["_out"])
    pha_dir = out / "phase_spectra"
    pha_dir.mkdir(parents=True, exist_ok=True)
    n_phase = int(cfg.get("n_phase_bins", 8))
    phase = ((time - t0) * f0) % 1.0
    pidx = np.clip((phase * n_phase).astype(int), 0, n_phase - 1)
    channels = np.arange(1, int(max(pi)) + 1)
    bin_exposure = phase_bin_exposure(gtis, f0, n_phase, t0) if gtis else np.full(n_phase, exposure / n_phase)
    bin_exposure = np.maximum(bin_exposure, 1e-9)
    for b in range(n_phase):
        sel = pidx == b
        counts = np.bincount(pi[sel].astype(int), minlength=channels.size)[:channels.size]
        _pha(pha_dir / f"phase_{b:02d}.pha", channels, counts,
             float(bin_exposure[b]), str(meta.get("mission") or "SYNTH"),
             str(meta.get("instrument") or "SYNTH"))
    payload = {"frequency_hz": f0, "dt_s": dt, "bands_kev": bands,
               "reference_band": ref, "rms_fraction": rmss,
               "phase_spectra": f"{n_phase} PHA files in phase_spectra/",
               "exposure_per_phase_bin_s": bin_exposure.tolist(),
               "relative": rows}
    (out / "spectral_timing.json").write_text(json.dumps(payload, indent=2) + "\n")
    art = {"spectral_timing": "spectral_timing.json", "phase_spectra": "phase_spectra"}
    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            mids = [0.5 * (a + b) for a, b in bands]
            fig, (ax, ax2) = plt.subplots(2, 1, figsize=(7.0, 5.4), dpi=140, sharex=True)
            ax.errorbar(mids, rmss, fmt="o", color="#0ea5e9")
            ax.set_ylabel("fractional rms")
            ax2.errorbar([0.5 * sum(r["band_kev"]) for r in rows],
                         [r["lag_deg"] for r in rows], fmt="o", color="#f97316")
            ax2.axhline(0, color="#334155", lw=0.8)
            ax2.set_xlabel("Energy [keV]")
            ax2.set_ylabel("lag vs reference [deg]")
            fig.tight_layout()
            fig.savefig(out / "spectral_timing.png")
            plt.close(fig)
            art["figure"] = "spectral_timing.png"
        except Exception:
            warnings.append("spectral-timing figure could not be rendered")
    return {
        "method": {"name": "energy-resolved rms/covariance/lag + phase-resolved PHA",
                   "family": "spectral_timing", "frequency_hz": f0,
                   "bands_kev": bands, "reference_band": ref,
                   "significance": "diagnostic (not a QPO search)"},
        "qpo": {"detected": False, "n_candidates": 0, "best": None, "candidates": []},
        "model": {"spectral_timing": payload,
                  "comparison": {"note": "diagnostic layer; no detection test"}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("spectral_timing", run, description=__doc__, version="1.0")


if __name__ == "__main__":
    main()
