"""Archival timing explorer for RXTE, XMM-Newton, NICER and similar data.

The tool reads the raw event list (not the coarse canonical light curve) and
performs a QPO search tuned for neutron-star kHz QPOs, plus the diagnostics
needed to decide whether a feature is real:

* Leahy PDS with GTI-aware segment averaging;
* greedy multi-Lorentzian fit (0-3 components) with Delta-BIC;
* frequency-resolved (dynamical) PDS and a frequency track;
* energy-resolved PDS, fractional rms and soft/hard lag at the best frequency;
* a coarse burst/transient scan.

The input is an archival event list: RXTE PCA ``XTE_SE`` (TIME/PHA/Event),
XMM EPIC ``EVENLI`` (TIME/PI) or NICER (TIME/PI).  Times are barycentred with
astropy using the source coordinates from the manifest.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy import optimize, signal, stats

from Tools import common
from Tools.events import Events, gti_mask, read_events
from pipeline import statistics


# ------------------------------------------------------------------ utilities
def _select(ev: Events, *, bands=None, keV=None):
    if bands is not None:
        if ev.channel is None:
            raise ValueError("PHA/channel bands requested but the event list has no channel column")
        keep = np.zeros(ev.channel.size, bool)
        for lo, hi in bands:
            keep |= (ev.channel >= lo) & (ev.channel <= hi)
        return ev.time[keep]
    if keV is not None:
        if ev.energy is None:
            raise ValueError("keV bands requested but the event list has no PI/energy column")
        keep = np.zeros(ev.energy.size, bool)
        for lo, hi in keV:
            keep |= (ev.energy >= lo) & (ev.energy <= hi)
        return ev.time[keep]
    return ev.time


def _bin(time, gtis, dt):
    if gtis:
        t0 = min(a for a, _ in gtis)
        t1 = max(b for _, b in gtis)
    else:
        t0, t1 = float(time.min()), float(time.max())
    edges = np.arange(t0, t1 + dt, dt)
    counts, _ = np.histogram(time, bins=edges)
    live = np.zeros(counts.size, float)
    for a, b in (gtis or [(t0, t1)]):
        # Restrict the overlap computation to this GTI's bin range; the old
        # full-array form was O(n_gti * n_bins) and dominated long runs.
        i0 = max(0, int(np.floor((a - t0) / dt)))
        i1 = min(counts.size, int(np.ceil((b - t0) / dt)) + 1)
        if i1 <= i0:
            continue
        e = edges[i0:i1 + 1]
        overlap = np.clip(np.minimum(e[1:], b) - np.maximum(e[:-1], a), 0.0, None)
        live[i0:i1] += overlap
    good = live > 0.5 * dt
    centers = 0.5 * (edges[:-1] + edges[1:])
    return centers[good], counts[good].astype(float), live[good]


def _pds(counts, dt, segment_s):
    """Fractional-rms PDS averaged over contiguous segments.

    The Leahy power is divided by the mean count rate, so the Poisson floor is
    ``2 / mean_rate`` and a Lorentzian with integrated rms**2 has the usual
    fractional-rms normalisation.
    """
    nseg = int(segment_s / dt)
    nseg = max(64, min(nseg, counts.size))
    m = counts.size // nseg
    if m < 1:
        raise ValueError("series shorter than one PDS segment")
    mean_rate = float(counts.sum() / (counts.size * dt))
    # Leahy normalisation: 2|X|^2 / (N * mean_counts), then divide by the mean
    # rate for fractional rms.  Omitting mean_counts was a factor
    # mean_rate*dt error and suppressed every real QPO.
    mean_counts = max(mean_rate * dt, 1e-12)
    power = np.zeros(nseg // 2 + 1)
    for i in range(m):
        x = counts[i * nseg:(i + 1) * nseg]
        x = x - x.mean()
        fft = np.fft.rfft(x)
        power += 2.0 * np.abs(fft) ** 2 / (max(x.size, 1) * mean_counts)
    power /= max(m, 1) * max(mean_rate, 1e-9)
    freq = np.fft.rfftfreq(nseg, dt)
    return freq, power, m, mean_rate


def _model(freq, params, ncomp):
    model = np.full_like(freq, max(params[0], 1e-12), float)
    df = float(freq[1] - freq[0]) if freq.size > 1 else 1e-6
    for i in range(ncomp):
        f0, q, rms = params[1 + 3 * i:4 + 3 * i]
        hwhm = max(f0 / (2.0 * max(q, 0.1)), 1.5 * df)
        peak = rms ** 2 / (np.pi * hwhm)
        model += peak / (1.0 + ((freq - f0) / hwhm) ** 2)
    return model


def _fit(freq, power, m, fmin, fmax, ncomp, seeds):
    bounds = [(1e-4, 10.0)]
    for _ in range(ncomp):
        bounds += [(fmin, fmax), (0.1, 1e6), (0.0, 2.0)]
    p0 = [max(float(np.median(power)), 1e-6)]
    for f, q, rms in seeds[:ncomp]:
        p0 += [float(np.clip(f, fmin, fmax)), float(np.clip(q, 0.1, 100)),
               float(np.clip(rms, 1e-3, 2.0))]
    while len(p0) < 1 + 3 * ncomp:
        p0 += [0.5 * (fmin + fmax), 5.0, 0.01]

    # Gamma likelihood for an averaged periodogram.  A few bins can be zero
    # after mean subtraction; replace only those with a small floor so they do
    # not dominate the likelihood (the original 1e-30 clamp did).
    positive = power[power > 0]
    floor = float(np.median(positive) * 1e-6) if positive.size else 1e-12
    pwr = np.maximum(power, floor)

    def nll(p):
        return -statistics.psd_loglike(pwr, _model(freq, p, ncomp), m)

    res = optimize.minimize(nll, np.asarray(p0, float), method="L-BFGS-B",
                            bounds=bounds, options={"maxiter": 2000, "ftol": 1e-10})
    return res


def _bic(res, ncomp, n):
    return 2.0 * res.fun + (1 + 3 * ncomp) * np.log(max(n, 2))


def _find_seeds(freq, power, fmin, fmax, n, exclude=()):
    band = (freq >= fmin) & (freq <= fmax)
    if not band.any():
        return []
    p = np.where(band, power, -np.inf)
    # Only a tiny smoothing: a coherent kHz QPO can occupy a single PDS bin.
    k = 3
    smooth = np.convolve(p, np.ones(k) / k, mode="same")
    order = np.argsort(smooth)[::-1]
    seeds, used = [], []
    for idx in order:
        f = float(freq[idx])
        if f <= fmin or f >= fmax:
            continue
        if any(abs(f - u) < 0.02 * f for u in used):
            continue
        if any(abs(f - e) < 0.05 * f for e in exclude):
            continue
        # local width from the half-maximum span
        half = max(smooth[idx] / 2.0, 1e-9)
        left = idx
        while left > 0 and smooth[left] > half:
            left -= 1
        right = idx
        while right < smooth.size - 1 and smooth[right] > half:
            right += 1
        df = float(freq[1] - freq[0])
        width = max(float(freq[right] - freq[left]), df)
        q = float(np.clip(f / max(width, 1e-9), 0.5, 1e5))
        hwhm = max(f / (2.0 * q), 0.5 * float(freq[1] - freq[0]))
        rms = float(np.clip(np.sqrt(max(power[idx] * np.pi * hwhm, 0.0)), 1e-4, 1.0))
        seeds.append((f, q, rms))
        used.append(f)
        if len(seeds) >= n:
            break
    return seeds


def _lag(t1, c1, t2, c2, f0, dt):
    """Cross-spectral phase lag and coherence at f0 between two binned series."""
    n = min(c1.size, c2.size)
    nperseg = min(4096, max(256, n // 8))
    x = c1[:n] - c1[:n].mean()
    y = c2[:n] - c2[:n].mean()
    f, coh = signal.coherence(x, y, fs=1.0 / dt, nperseg=nperseg,
                              noverlap=0, detrend="linear")
    _, pxy = signal.csd(x, y, fs=1.0 / dt, nperseg=nperseg,
                        noverlap=0, detrend="linear")
    j = int(np.argmin(np.abs(f - f0)))
    phase = float(np.angle(pxy[j]))
    nseg = max(1, n // nperseg)
    threshold = float(1.0 - 0.001 ** (1.0 / (nseg - 1))) if nseg > 1 else None
    return {"frequency_hz": float(f[j]), "lag_deg": float(np.degrees(phase)),
            "lag_s": float(phase / (2 * np.pi * f[j])) if f[j] > 0 else None,
            "coherence": float(coh[j]), "n_segments": nseg,
            "coherence_threshold_99.9": threshold}


def _bursts(time, gtis, sigma=6.0):
    t, c, _ = _bin(time, gtis, 1.0)
    if c.size < 16:
        return []
    med = float(np.median(c))
    mad = float(1.4826 * np.median(np.abs(c - med))) or 1.0
    hot = (c - med) / mad >= sigma
    out, i = [], 0
    while i < c.size:
        if not hot[i]:
            i += 1
            continue
        j = i
        while j + 1 < c.size and hot[j + 1]:
            j += 1
        peak = int(np.argmax(c[i:j + 1])) + i
        out.append({"start_s": float(t[i]), "peak_s": float(t[peak]),
                    "duration_s": float(t[j] - t[i] + 1), "peak_counts": float(c[peak]),
                    "sigma": float((c[peak] - med) / mad)})
        i = j + 1
    return out[:50]


def run(lc, meta, cfg, warnings):
    raw = meta.get("raw_events")
    if not raw:
        raise ValueError("archival_timing needs an event list (meta.raw_events)")
    path = common.ROOT / raw
    if not path.exists():
        raise FileNotFoundError(path)
    ev = read_events(path, ra_deg=meta.get("ra_deg"), dec_deg=meta.get("dec_deg"),
                     barycenter=False)
    if not ev.time.size:
        raise ValueError("no events selected")

    dt = float(cfg.get("dt_s") or 1.0 / 2048.0)
    fmin = float(cfg.get("f_min_hz") or 100.0)
    fmax = float(cfg.get("f_max_hz") or min(1500.0, 0.5 / dt))
    fmax = min(fmax, 0.5 / dt)
    segment_s = float(cfg.get("segment_s") or 256.0)
    ncomp_max = int(cfg.get("max_components") or 3)
    bands = cfg.get("bands_pha")
    keV = cfg.get("bands_kev")
    time = _select(ev, bands=bands, keV=keV)
    time = time[gti_mask(time, ev.gtis)]
    if time.size < 100:
        raise ValueError("fewer than 100 selected events")

    # Long archival exposures are analysed in one contiguous chunk: a kHz QPO
    # is a short-timescale feature and a 50 ks series at 1/4096 s is enormous.
    max_duration = float(cfg.get("max_duration_s") or 0)
    if max_duration and (time.max() - time.min()) > max_duration:
        edges = np.arange(time.min(), time.max() + 10.0, 10.0)
        counts, _ = np.histogram(time, bins=edges)
        win = int(max_duration / 10.0)
        if counts.size > win:
            sums = np.convolve(counts, np.ones(win), mode="valid")
            i0 = int(np.argmax(sums))
            t0 = float(edges[i0])
            t1 = t0 + max_duration
            keep = (time >= t0) & (time <= t1)
            time = time[keep]
            ev.gtis = [(t0, t1)]
            warnings.append(f"selected a {max_duration:.0f} s chunk with the most events")
        else:
            time = time[time <= time.min() + max_duration]
            ev.gtis = [(float(time.min()), float(time.max()))]

    if cfg.get("barycenter", True) and meta.get("ra_deg") is not None:
        from Tools.events import barycenter_linear
        try:
            time, ev.gtis, bary = barycenter_linear(
                time, ev.gtis, ra_deg=meta.get("ra_deg"), dec_deg=meta.get("dec_deg"),
                mjdref=ev.meta.get("mjdref", 49353.0), timezero=ev.meta.get("timezero", 0.0))
            ev.barycentric = bary
        except Exception as exc:
            warnings.append(str(exc))

    t, counts, live = _bin(time, ev.gtis, dt)
    freq, power, m, mean_rate = _pds(counts, dt, segment_s)
    band = (freq >= fmin) & (freq <= fmax)
    if band.sum() < 20:
        raise ValueError("too few PDS bins in the search band")

    # Greedy multi-Lorentzian fit.
    res_null = _fit(freq, power, m, fmin, fmax, 0, [])
    best = res_null
    best_k = 0
    seeds = []
    components = []
    bic_prev = _bic(res_null, 0, band.sum())
    for k in range(1, ncomp_max + 1):
        new_seeds = _find_seeds(freq, power, fmin, fmax, 1 + len(seeds),
                                exclude=[s[0] for s in seeds])
        if not new_seeds:
            break
        seeds.append(new_seeds[-1])
        fit = _fit(freq, power, m, fmin, fmax, k, seeds)
        bic = _bic(fit, k, band.sum())
        if bic_prev - bic < 10.0:
            break
        best, best_k, bic_prev = fit, k, bic
        components = []
        for i in range(k):
            f0, q, rms = fit.x[1 + 3 * i:4 + 3 * i]
            components.append({"frequency_hz": float(f0), "quality_factor": float(q),
                               "rms_fraction": float(rms),
                               "fwhm_hz": float(f0 / q) if q > 0 else None})
    dBIC = float(_bic(res_null, 0, band.sum()) - _bic(best, best_k, band.sum())) if best_k else 0.0
    sigma = float(np.sqrt(max(2.0 * max(dBIC, 0.0), 0.0)))
    # The strongest high-frequency component is the kHz candidate.
    kk = max(components, key=lambda c: c["rms_fraction"]) if components else None
    detected = bool(kk is not None and dBIC > 10 and kk["rms_fraction"] > 0.005)
    if kk is None:
        kk = {"frequency_hz": None, "quality_factor": None, "rms_fraction": None}
        # 90% upper limit at the strongest smoothed peak.
        s = _find_seeds(freq, power, fmin, fmax, 1)
        if s:
            f0 = float(s[0][0])
        else:
            masked = np.where(band, power, -np.inf)
            f0 = float(freq[int(np.argmax(masked))])
        df = float(freq[1] - freq[0])
        f0 = float(np.clip(f0, fmin + 5 * df, fmax - 5 * df))
        kk["upper_limit_frequency_hz"] = f0
        try:
            from pipeline.upper_limits import pds_line_limit
            lim = pds_line_limit(freq, power, f0, q=10.0, m=m)
            kk["upper_limit"] = {"frequency_hz": lim["frequency_hz"],
                                 "rms_fraction_90": lim["rms_fraction_90"],
                                 "method": "analytic integrated-excess limit"}
        except Exception as exc:
            warnings.append(f"upper limit failed: {exc}")
    best_f = float(kk.get("frequency_hz") or 0)

    # Dynamical PDS / frequency track.
    dyn = []
    dyn_seg = float(cfg.get("dynamic_segment_s") or 64.0)
    if cfg.get("dynamic", True) and counts.size * dt > 2 * dyn_seg:
        nseg = int(dyn_seg / dt)
        step = max(1, nseg // 2)
        for start in range(0, counts.size - nseg + 1, step):
            try:
                f2, p2, m2, _mr = _pds(counts[start:start + nseg], dt, dyn_seg)
                b2 = (f2 >= fmin) & (f2 <= fmax)
                j = int(np.argmax(np.where(b2, p2, -np.inf)))
                dyn.append({"time_s": float(t[start]), "frequency_hz": float(f2[j]),
                            "power": float(p2[j])})
            except Exception:
                continue
    # Segment-by-segment search: a kHz QPO can be transient, so the averaged
    # 2000 s PDS is not always the most sensitive statistic.
    scan = []
    if cfg.get("scan_segments", True) and counts.size * dt > 2 * segment_s:
        nseg = int(segment_s / dt)
        step = max(1, nseg // 2)
        for start in range(0, counts.size - nseg + 1, step):
            try:
                f2, p2, m2, _mr2 = _pds(counts[start:start + nseg], dt, segment_s)
                b2 = (f2 >= fmin) & (f2 <= fmax)
                if b2.sum() < 10:
                    continue
                r0 = _fit(f2, p2, m2, fmin, fmax, 0, [])
                seeds2 = _find_seeds(f2, p2, fmin, fmax, 1)
                if not seeds2:
                    continue
                r1 = _fit(f2, p2, m2, fmin, fmax, 1, seeds2)
                db = _bic(r0, 0, int(b2.sum())) - _bic(r1, 1, int(b2.sum()))
                scan.append({"time_s": float(t[start]), "frequency_hz": float(r1.x[1]),
                             "quality_factor": float(r1.x[2]),
                             "rms_fraction": float(r1.x[3]),
                             "delta_bic": float(db)})
            except Exception:
                continue
    scan_best = max(scan, key=lambda r: r["delta_bic"]) if scan else None
    if scan_best and scan_best["delta_bic"] > 10.0:
        f_best = float(scan_best["frequency_hz"])
        near = [w for w in scan
                if abs(w["frequency_hz"] - f_best) <= 0.03 * f_best
                and abs(w["time_s"] - scan_best["time_s"]) <= 3 * segment_s
                and w["delta_bic"] > 5.0]
        stacked_db = None
        if len(near) >= 2:
            powers = []
            for w in near:
                sl = (t >= w["time_s"]) & (t < w["time_s"] + segment_s)
                if not sl.any():
                    continue
                _, cseg, _ = _bin(t[sl], [(w["time_s"], w["time_s"] + segment_s)], dt)
                _, pseg, _, _ = _pds(cseg, dt, segment_s)
                powers.append(pseg)
            if len(powers) >= 2:
                pstack = np.mean(powers, axis=0)
                r0s = _fit(freq, pstack, len(powers), fmin, fmax, 0, [])
                r1s = _fit(freq, pstack, len(powers), fmin, fmax, 1,
                           [(f_best, 20.0, 0.03)])
                bar = (freq >= fmin) & (freq <= fmax)
                stacked_db = _bic(r0s, 0, int(bar.sum())) - _bic(r1s, 1, int(bar.sum()))
        if stacked_db is not None and stacked_db > 10.0:
            detected = True
            kk = {"frequency_hz": scan_best["frequency_hz"],
                  "quality_factor": scan_best["quality_factor"],
                  "rms_fraction": scan_best["rms_fraction"]}
            best_f = f_best
            dBIC = float(stacked_db)
            sigma = float(np.sqrt(max(2.0 * dBIC, 0.0)))
            warnings.append(f"segment scan + stacked check: {best_f:.2f} Hz, dBIC {dBIC:.1f} "
                            f"({len(near)} windows)")
        else:
            warnings.append(f"segment candidate {f_best:.2f} Hz rejected by the stacked-PDS check "
                            f"(stacked dBIC={stacked_db})")

    if dyn:
        df = np.asarray([d["frequency_hz"] for d in dyn])
        warnings.append(f"dynamic PDS: {len(dyn)} segments, "
                        f"frequency range {df.min():.1f}-{df.max():.1f} Hz")

    # Energy-resolved rms and lag at the best frequency.
    energy = {}
    if cfg.get("energy_resolved", True) and ev.channel is not None and bands and len(bands) >= 2:
        band_lcs = []
        for lo, hi in bands[:3]:
            tb = ev.time[(ev.channel >= lo) & (ev.channel <= hi)]
            tb = tb[gti_mask(tb, ev.gtis)]
            _, cb, _ = _bin(tb, ev.gtis, dt)
            if cb.size < 1024:
                continue
            fb, pb, mb, _mrb = _pds(cb, dt, segment_s)
            b = (fb >= fmin) & (fb <= fmax)
            j = int(np.argmax(np.where(b, pb, -np.inf)))
            band_lcs.append((lo, hi, cb, float(fb[j])))
            energy[f"{lo}-{hi}"] = {"peak_frequency_hz": float(fb[j]),
                                    "peak_power": float(pb[j]),
                                    "counts": int(cb.sum())}
        if len(band_lcs) >= 2 and best_f:
            energy["lag"] = _lag(None, band_lcs[0][2], None, band_lcs[1][2], best_f, dt)

    bursts = _bursts(time, ev.gtis, float(cfg.get("burst_sigma", 6.0))) if cfg.get("bursts", True) else []

    out = Path(cfg["_out"])
    art = {}
    art["pds"] = common.save_series(out, "pds", {"frequency_hz": freq, "power": power})
    if dyn:
        art["dynamic"] = common.save_series(out, "dynamic", {
            "time_s": [d["time_s"] for d in dyn],
            "frequency_hz": [d["frequency_hz"] for d in dyn],
            "power": [d["power"] for d in dyn]})
    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(7.4, 4.2), dpi=140)
            ax.loglog(freq, power, lw=0.6, color="#334155")
            if best_k:
                ax.plot(freq, _model(freq, best.x, best_k), lw=1.0, color="#dc2626")
            if best_f:
                ax.axvline(best_f, color="#0ea5e9", ls="--", lw=1)
            ax.set_xlabel("Frequency [Hz]")
            ax.set_ylabel("Leahy power")
            fig.tight_layout()
            fig.savefig(out / "pds.png")
            plt.close(fig)
            art["figure"] = "pds.png"
        except Exception:
            warnings.append("PDS figure could not be rendered")

    payload = {
        "event_file": raw, "dt_s": dt, "segment_s": segment_s, "n_segments": m,
        "search_band_hz": [fmin, fmax], "n_events": int(time.size),
        "barycentric": bool(ev.barycentric), "bands": bands or keV,
        "components": components, "delta_bic": dBIC,
        "dynamic": dyn[:500], "segment_scan": scan[:500],
        "segment_scan_best": scan_best, "energy": energy, "bursts": bursts,
        "time_span_s": float(t[-1] - t[0]) if t.size else 0.0,
    }
    return {
        "method": {"name": "archival multi-Lorentzian kHz-QPO search",
                   "family": "archival_timing", "search_band_hz": [fmin, fmax],
                   "significance": "Delta-BIC with a Poisson/Gamma PDS likelihood, averaged PDS and segment scan"},
        "qpo": {"detected": detected, "n_candidates": len(components),
                "best": {"frequency_hz": kk.get("frequency_hz"),
                         "quality_factor": kk.get("quality_factor"),
                         "rms_fraction": kk.get("rms_fraction"),
                         "frequency_err_hz": None,
                         "significance_sigma": sigma,
                         "significance_method": "Delta-BIC",
                         "delta_bic": dBIC, "detected": detected,
                         "upper_limit": kk.get("upper_limit"),
                         "upper_limit_frequency_hz": kk.get("upper_limit_frequency_hz"),
                         "segment_time_s": (scan_best or {}).get("time_s") if detected else None},
                "candidates": components},
        "model": {"archival_timing": payload,
                  "comparison": {"note": "multi-Lorentzian fit; not a timing-lag search"}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    common.run_main("archival_timing", run, description=__doc__, version="1.0")


if __name__ == "__main__":
    main()
