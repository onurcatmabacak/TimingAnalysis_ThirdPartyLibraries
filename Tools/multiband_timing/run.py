"""Cross-band coherence and phase lag between two aligned light curves."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import signal, stats

from Tools import common


def _bin_average(time, rate, grid, dt):
    """Average samples inside each grid bin instead of interpolating.

    Interpolating a 0.12 s PN light curve onto a 10 s OM grid manufactures
    coherence: neighbouring interpolated points are not independent.  Bin
    averaging preserves the real 10 s samples and leaves empty bins as NaN.
    """
    idx = np.floor((time - grid[0]) / dt).astype(int)
    ok = (idx >= 0) & (idx < grid.size)
    sums = np.bincount(idx[ok], weights=rate[ok], minlength=grid.size)
    counts = np.bincount(idx[ok], minlength=grid.size)
    out = np.full(grid.size, np.nan)
    good = counts > 0
    out[good] = sums[good] / counts[good]
    return out


def _resample(lc, grid, dt):
    src_dt = float(np.median(np.diff(lc.time)))
    if src_dt <= 1.5 * dt:
        return _bin_average(lc.time, lc.rate, grid, dt)
    # A coarser series can only be interpolated; flag it in the payload.
    return np.interp(grid, lc.time, lc.rate)


def _align(lc1, lc2):
    dt = max(float(np.median(np.diff(lc1.time))), float(np.median(np.diff(lc2.time))))
    t0 = max(float(lc1.time[0]), float(lc2.time[0]))
    t1 = min(float(lc1.time[-1]), float(lc2.time[-1]))
    grid = np.arange(t0, t1, dt)
    x = _resample(lc1, grid, dt)
    y = _resample(lc2, grid, dt)
    good = np.isfinite(x) & np.isfinite(y)
    grid, x, y = grid[good], x[good], y[good]
    if x.size < 2:
        raise ValueError("no overlapping finite samples")
    return grid, x - np.mean(x), y - np.mean(y), dt


def _contiguous_runs(grid, dt):
    """Split an aligned grid into runs separated by real gaps."""
    breaks = np.where(np.diff(grid) > 2.0 * dt)[0] + 1
    return np.split(np.arange(grid.size), breaks)


def _segmented_csd(x, y, runs, nperseg, detrend="linear"):
    """Welch cross-spectra over contiguous chunks; returns f, coh, phase, nseg."""
    freqs = None
    sxy = sxx = syy = 0.0
    nseg = 0
    for idx in runs:
        if idx.size < nperseg:
            continue
        for start in range(0, idx.size - nperseg + 1, nperseg):
            sl = idx[start:start + nperseg]
            xx = np.asarray(x[sl], float)
            yy = np.asarray(y[sl], float)
            if detrend == "linear":
                xx = xx - np.polyval(np.polyfit(np.arange(xx.size), xx, 1), np.arange(xx.size))
                yy = yy - np.polyval(np.polyfit(np.arange(yy.size), yy, 1), np.arange(yy.size))
            else:
                xx = xx - xx.mean()
                yy = yy - yy.mean()
            if np.std(xx) == 0 or np.std(yy) == 0:
                continue
            win = np.hanning(nperseg)
            X = np.fft.rfft(xx * win)
            Y = np.fft.rfft(yy * win)
            if freqs is None:
                freqs = np.fft.rfftfreq(nperseg, 1.0)
            sxy = sxy + np.conj(X) * Y
            sxx = sxx + np.abs(X) ** 2
            syy = syy + np.abs(Y) ** 2
            nseg += 1
    if nseg == 0 or freqs is None:
        raise ValueError("no complete segment in the overlapping data")
    coh = np.abs(sxy) ** 2 / np.maximum(sxx * syy, 1e-30)
    phase = np.angle(sxy)
    return freqs, coh, phase, nseg


def _phase_randomised_max(x, y, runs, nperseg, freqs, n_surr, rng):
    """Max coherence from phase-randomised chunks (preserves each PSD)."""
    maxima = []
    for _ in range(n_surr):
        sxy = sxx = syy = 0.0
        for idx in runs:
            if idx.size < nperseg:
                continue
            for start in range(0, idx.size - nperseg + 1, nperseg):
                sl = idx[start:start + nperseg]
                xx = np.asarray(x[sl], float); yy = np.asarray(y[sl], float)
                xx = xx - xx.mean(); yy = yy - yy.mean()
                win = np.hanning(nperseg)
                X = np.fft.rfft(xx * win)
                Y = np.fft.rfft(yy * win)
                phase = rng.uniform(0, 2 * np.pi, Y.size)
                phase[0] = 0.0
                if Y.size % 2 == 0:
                    phase[-1] = 0.0
                Yr = np.abs(Y) * np.exp(1j * phase)
                sxy = sxy + np.conj(X) * Yr
                sxx = sxx + np.abs(X) ** 2
                syy = syy + np.abs(Yr) ** 2
        c = np.abs(sxy) ** 2 / np.maximum(sxx * syy, 1e-30)
        maxima.append(float(c.max()))
    return np.asarray(maxima)


def run(lc1, lc2, cfg):
    grid, x, y, dt = _align(lc1, lc2)
    if grid.size < 256:
        raise ValueError("fewer than 256 aligned samples")
    # Non-overlapping segments keep the Beta null honest: overlapping segments
    # are not independent, and counting them inflates n_segments.
    nperseg = int(min(cfg.get("nperseg") or max(64, grid.size // 8),
                      max(64, grid.size // 3)))
    nperseg = max(64, min(nperseg, grid.size))
    detrend = cfg.get("detrend", "linear")
    fs = 1.0 / dt
    runs = _contiguous_runs(grid, dt)
    gapped = len(runs) > 1
    if gapped:
        f, coh, phase, n_segments = _segmented_csd(x, y, runs, nperseg, detrend=detrend)
        pxy = None
        coh_phase = phase
    else:
        f, coh = signal.coherence(x, y, fs=fs, nperseg=nperseg,
                                  noverlap=0, detrend=detrend)
        _, pxy = signal.csd(x, y, fs=fs, nperseg=nperseg,
                            noverlap=0, detrend=detrend)
        coh_phase = np.angle(pxy)
        n_segments = max(1, int(grid.size // nperseg))
    fmin = float(cfg.get("f_min_hz") or max(1.0 / (grid[-1] - grid[0]), f[1]))
    fmax = float(cfg.get("f_max_hz") or 0.5 * fs)
    band = (f >= fmin) & (f <= fmax)
    if not band.any():
        raise ValueError("no coherence bins in the requested band")
    f_peak = cfg.get("frequency_hz")
    if f_peak is not None:
        idx = int(np.argmin(np.abs(f - float(f_peak))))
    else:
        sub = np.where(band)[0]
        idx = int(sub[np.argmax(coh[sub])])
    lag_s = float(coh_phase[idx] / (2 * np.pi * f[idx])) if f[idx] > 0 else float("nan")
    # Under the null, coherence ~ Beta(1, n_seg-1).
    if n_segments < 2:
        raise ValueError("need at least two independent segments")
    p_value = float(stats.beta.sf(float(coh[idx]), 1, n_segments - 1))
    coh_threshold = float(1.0 - 0.001 ** (1.0 / (n_segments - 1)))
    coh_threshold_99 = float(1.0 - 0.01 ** (1.0 / (n_segments - 1)))

    # Time-shift null: interpolation and slow trends can create coherence at
    # zero lag.  Shifting one series by a fraction of a segment keeps those
    # effects but destroys a physical simultaneity, so the empirical p-value is
    # a conservative check on the Beta approximation.
    rng = np.random.default_rng(int(cfg.get("seed", 42)))
    n_shift = int(cfg.get("n_shift", 200))
    if gapped:
        maxima = _phase_randomised_max(x, y, runs, nperseg, f, n_shift, rng)
        p_shift = float((1 + np.sum(maxima >= coh[idx])) / (n_shift + 1))
        shift_coh = maxima
    else:
        shift_coh = []
        for _ in range(n_shift):
            k = int(rng.integers(nperseg // 4, max(nperseg // 4 + 1, grid.size - nperseg // 4)))
            y_shift = np.roll(y, k)
            _, c_shift = signal.coherence(x, y_shift, fs=fs, nperseg=nperseg,
                                          noverlap=0, detrend=detrend)
            j = int(np.argmin(np.abs(f - f[idx])))
            shift_coh.append(float(c_shift[j]))
        shift_coh = np.asarray(shift_coh)
        p_shift = float((1 + np.sum(shift_coh >= coh[idx])) / (n_shift + 1))
    detected = bool(coh[idx] >= coh_threshold and p_shift < 0.01)
    # A weaker, explicitly labelled claim: 99% Beta threshold plus a shift-null
    # p<0.01.  It is a candidate, never a 99.9% detection.
    candidate_99 = bool(coh[idx] >= coh_threshold_99 and p_shift < 0.01 and not detected)
    claim = ("detection_99.9pct" if detected else
             "candidate_99pct" if candidate_99 else "null")
    payload = {
        "source_1": cfg.get("source_1"), "source_2": cfg.get("source_2"),
        "resampling": "bin-average" if float(np.median(np.diff(lc1.time))) <= 1.5 * dt
                      and float(np.median(np.diff(lc2.time))) <= 1.5 * dt else "mixed/interpolated",
        "detrend": detrend,
        "coherence_mode": "gapped-segmented" if gapped else "contiguous-welch",
        "frequency_hz": float(f[idx]),
        "coherence": float(coh[idx]),
        "lag_s": lag_s,
        "lag_deg": float(np.degrees(coh_phase[idx])),
        "n_points": int(grid.size), "dt_s": float(dt),
        "nperseg": nperseg, "n_segments": n_segments,
        "coherence_threshold_99.9": coh_threshold,
        "coherence_threshold_99": coh_threshold_99,
        "candidate_99pct": candidate_99,
        "claim_level": claim,
        "coherence_p_value": p_value,
        "coherence_p_value_shift": p_shift,
        "coherence_shift_median": float(np.median(shift_coh)) if shift_coh.size else None,
        "detected": detected,
        "band_hz": [fmin, fmax],
        "note": "lag is positive when source_2 lags source_1 under the CSD convention",
    }
    out = Path(cfg["_out"])
    out.mkdir(parents=True, exist_ok=True)
    (out / "multiband.json").write_text(json.dumps(payload, indent=2) + "\n")
    common.save_series(out, "coherence", {"frequency_hz": f, "coherence": coh})
    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, (ax, ax2) = plt.subplots(2, 1, figsize=(7.2, 5.0), dpi=140, sharex=True)
            ax.plot(f, coh, lw=0.8, color="#334155")
            ax.axvline(f[idx], color="#0ea5e9", ls="--", lw=1)
            ax.set_ylabel("coherence")
            ax2.plot(f, np.degrees(coh_phase), lw=0.8, color="#f97316")
            ax2.axvline(f[idx], color="#0ea5e9", ls="--", lw=1)
            ax2.set_xlabel("Frequency [Hz]")
            ax2.set_ylabel("cross-spectral phase [deg]")
            fig.tight_layout()
            fig.savefig(out / "multiband.png")
            plt.close(fig)
        except Exception:
            pass
    return payload


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lc1", required=True)
    ap.add_argument("--product1", default=None)
    ap.add_argument("--lc2", required=True)
    ap.add_argument("--product2", default=None)
    ap.add_argument("--out", required=True)
    ap.add_argument("--config", default=None)
    args = ap.parse_args()
    cfg = common.load_config(args.config)
    cfg["_out"] = args.out
    lc1, meta1 = common.load_inputs(args.lc1, args.product1)
    lc2, meta2 = common.load_inputs(args.lc2, args.product2)
    cfg["source_1"] = meta1.get("key", lc1.source_key)
    cfg["source_2"] = meta2.get("key", lc2.source_key)
    payload = run(lc1, lc2, cfg)
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
