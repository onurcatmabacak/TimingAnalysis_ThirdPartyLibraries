"""Sub-second QPO scans for Aql X-1 and 4U 1728-34.

Why sub-second segments cannot resolve kHz QPO lines
----------------------------------------------------
A PDS built from segments of length ``T`` has frequency resolution
``df = 1/T``.  A Lorentzian line with FWHM ``Gamma`` is resolved only when
``T >~ 1/Gamma``.  For the kHz QPOs of these sources a representative width is
``Q ~ 20`` at ``~800 Hz``, i.e. ``Gamma ~ 40 Hz`` and ``1/Gamma ~ 25 ms``:

    T >= 2/Gamma  -> FWHM spans >= 2 PDS bins : **resolved**  fit f0, Q, rms
    T ~  1/Gamma  -> FWHM spans ~1 PDS bin    : **marginal**   fit f0 only
    T <  1/Gamma  -> FWHM narrower than a bin : **unresolved** no frequency,
                                                single/two-bin excess only

With ``Gamma = 40 Hz`` that splits the scan at ``T ~ 1/40 s``; the mandated
mode boundary is ``T = 1/64 s`` (``1/64 s`` is marginal, every longer scale is
fitted with a Lorentzian, everything shorter is an excess-power search).

Physics of the signal-to-noise ratio: once ``T < 1/Gamma`` the whole line fits
in one resolution element, so the per-segment signal power is proportional to
``T`` (coherent integration) while the noise of an averaged PDS falls only as
``1/sqrt(m) = sqrt(T/T_total)``.  The integrated detection S/N therefore
*falls* as ``sqrt(T)`` below ``1/Gamma``: going from ``1/64 s`` to
``1/1024 s`` costs a factor ``4`` in S/N.  The script reports the measured
candidate counts versus scale so that this prediction can be checked.

Timing resolution
-----------------
``dt = max(event TIMEDEL, 1/8192 s)`` (the native PCA event-mode resolution)
and the segment length is *never* clamped: ``nseg = T/dt`` runs from 4096 bins
(``T = 1/2 s``) down to 8 bins (``T = 1/1024 s``).  Resolved scales use the
native (uncorrelated) FFT bins; unresolved scales are zero-padded 4x so the
line cannot fall between grid points (scalloping loss < 1 %).

Data
----
Every cached orbit file ``work/multiscale/<KEY>/<obsid>/*.evt.gz`` is read with
``event_bit=0`` (all PCUs), the per-file GTI mask is applied, the GTIs are
merged, and the returned (shifted) GTIs of ``barycenter_linear`` are used for
binning, as in the corrected 1-128 s multiscale survey.  PHA 0-36 is selected
to match that survey.

Usage
-----
    # scan a few observations
    python pipeline/subsecond_scan.py --key AQLX1 --obsids 40047-02-05-00,...

    # the bright subsample used for the deliverable
    python pipeline/subsecond_scan.py --sample deliverable --workers 4

    # injection recovery of a known line
    python pipeline/subsecond_scan.py --key AQLX1 --obsids 50049-02-15-04 \
        --inject-freq 750 --inject-rms 0.05 --inject-seed 1 \
        --scales 1/2,1/8,1/32,1/128

Output JSON: ``work/subsecond/subsecond_scan.json`` (override with ``--out``).
Nothing is committed or pushed.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Tools.archival_timing.run import _bic, _fit
from Tools.events import barycenter_linear, gti_mask, read_events
from pipeline import io_layout

# ------------------------------------------------------------------ constants
SCALES = (1.0 / 2, 1.0 / 4, 1.0 / 8, 1.0 / 16, 1.0 / 32, 1.0 / 64,
          1.0 / 128, 1.0 / 256, 1.0 / 512, 1.0 / 1024)
SCALE_LABELS = ("1/2", "1/4", "1/8", "1/16", "1/32", "1/64",
                "1/128", "1/256", "1/512", "1/1024")
DT_FLOOR = 1.0 / 8192.0            # native RXTE PCA event-mode resolution
FIT_MODE_MIN_SCALE = 1.0 / 64.0    # mandated fit/excess boundary
LINE_FWHM_HZ = 40.0                # Q ~ 20 at ~800 Hz
RESOLVED_RHO = 2.0                 # FWHM spans >= 2 PDS bins
MARGINAL_RHO = 0.5                 # FWHM spans >= 0.5 PDS bins
PAD_UNRESOLVED = 4                 # zero-padding factor for the excess search
PHA_MIN, PHA_MAX = 0.0, 36.0

SOURCES = {
    "AQLX1": {"source": "Aql X-1", "ra_deg": 287.81690471389,
              "dec_deg": 0.58496339797},
    "4U1728": {"source": "4U 1728-34", "ra_deg": 262.9917, "dec_deg": -33.8329},
}

# Bright subsample of the deliverable.  "aql-lines" are the four lines
# highlighted in outputs/archival_survey/AQLX1/aql_multiscale_report.md plus the
# two next-strongest Aql lines; "aql-bright" is the ten highest-rate Aql
# pointings with cached files (a null control); "u1728" is the 20083 observation
# with the corrected 847 Hz short-scale line plus the other strong 4U 1728-34
# short-scale detections.
SAMPLE_OBSIDS = {
    "deliverable": [
        # four highlighted Aql lines
        "40047-02-05-00", "50049-02-15-04", "50049-02-15-03", "70069-03-03-14",
        # next-strongest Aql lines (best candidate + 717 Hz)
        "30072-01-01-01", "50049-02-15-06",
        # ten brightest Aql pointings (control sample)
        "50049-02-07-02", "50049-01-05-00", "50049-02-07-01", "50049-02-03-01",
        "50049-02-06-00", "50049-01-05-02", "30073-04-01-00", "50049-02-06-02",
        "30188-03-13-00", "50049-02-03-00",
        # 4U 1728-34: required 20083-01-04-00 + three other strong pointings
        "20083-01-04-00", "20083-01-03-00", "10073-01-03-00", "20083-01-03-02",
    ],
    "aql-lines": ["40047-02-05-00", "50049-02-15-04", "50049-02-15-03",
                  "70069-03-03-14"],
    "aql-bright": ["50049-02-07-02", "50049-01-05-00", "50049-02-07-01",
                   "50049-02-03-01", "50049-02-06-00", "50049-01-05-02",
                   "30073-04-01-00", "50049-02-06-02", "30188-03-13-00",
                   "50049-02-03-00"],
    "u1728": ["20083-01-04-00", "20083-01-03-00", "10073-01-03-00",
              "20083-01-03-02"],
}
SAMPLE_KEYS = {"deliverable": ("AQLX1", "4U1728"), "aql-lines": ("AQLX1",),
               "aql-bright": ("AQLX1",), "u1728": ("4U1728",)}


# ------------------------------------------------------------------ config
@dataclass
class ScanConfig:
    """Parameters of one sub-second scan."""

    scales: tuple = SCALES
    dt_floor: float = DT_FLOOR
    f_min: float = 100.0
    f_max: float = 1200.0
    pha_min: float = PHA_MIN
    pha_max: float = PHA_MAX
    pad_unresolved: int = PAD_UNRESOLVED
    n_peaks: int = 3
    dbic_candidate: float = 20.0
    dbic_reliable: float = 50.0
    sigma_threshold: float = 4.0
    min_segments: int = 10
    fwhm_hz: float = LINE_FWHM_HZ

    def __post_init__(self):
        self.scales = tuple(float(s) for s in self.scales)


# ------------------------------------------------------------------ helpers
def parse_scale(token: str) -> float:
    """Parse ``"1/8"`` or ``"0.125"`` into seconds."""
    tok = str(token).strip()
    if "/" in tok:
        num, den = tok.split("/", 1)
        return float(num) / float(den)
    return float(tok)


def scale_label(scale_s: float) -> str:
    """Human label ``1/8`` for a scale in seconds when it is 1/n."""
    inv = 1.0 / scale_s
    if abs(inv - round(inv)) < 1e-6:
        return f"1/{int(round(inv))}"
    return f"{scale_s:g}"


def classify_scale(scale_s: float, fwhm_hz: float = LINE_FWHM_HZ):
    """Classify a scale from ``rho = FWHM / df = FWHM * T``.

    Returns ``(label, rho)`` with label in resolved / marginal / unresolved.
    ``rho`` is the number of PDS resolution elements per line FWHM.
    """
    rho = float(scale_s) * float(fwhm_hz)
    if rho >= RESOLVED_RHO:
        return "resolved", rho
    if rho >= MARGINAL_RHO:
        return "marginal", rho
    return "unresolved", rho


def scale_mode(scale_s: float) -> str:
    """Primary search mode mandated by the task: fit vs excess."""
    return "lorentzian_fit" if scale_s >= FIT_MODE_MIN_SCALE * (1 - 1e-9) \
        else "bin_excess"


def merge_gtis(gtis, tol: float = 1e-3):
    """Sort and merge overlapping/contiguous GTIs (as in multiscale_survey)."""
    if not gtis:
        return []
    g = sorted((float(a), float(b)) for a, b in gtis if b > a)
    out = [list(g[0])]
    for a, b in g[1:]:
        if a <= out[-1][1] + tol:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def gamma_sf(ratio: float, m: float) -> float:
    """Upper tail of Gamma(shape=m, scale=1/m) at ``ratio`` (Wilson-Hilferty).

    The averaged PDS value ``P/C`` (C = continuum) of one bin is
    Gamma(m, 1/m) distributed under the null, so this is the single-trial
    p-value of an excess.  ``m`` is the number of averaged segments and can be
    millions, where the exact distribution would underflow.
    """
    ratio = max(float(ratio), 1e-12)
    m = max(float(m), 1.0)
    z = (ratio ** (1.0 / 3.0) - (1.0 - 2.0 / (9.0 * m))) / np.sqrt(2.0 / (9.0 * m))
    return float(stats.norm.sf(z))


def sigma_from_p(p: float) -> float:
    """One-sided Gaussian-equivalent significance of a p-value.

    A p-value above 0.5 carries no positive evidence and is reported as zero
    (never a negative significance).
    """
    p = min(max(float(p), 1e-300), 1.0)
    if p >= 0.5:
        return 0.0
    return float(stats.norm.isf(p))


# ------------------------------------------------------------------ binning
class BinnedObservation:
    """Per-GTI binned light curve, binned once and reused for every scale."""

    def __init__(self, time, gtis, dt):
        self.dt = float(dt)
        self.bins = []          # list of int32 count arrays, one per merged GTI
        time = np.asarray(time, float)
        order = np.argsort(time, kind="stable")
        time = time[order]
        for a, b in gtis:
            if b <= a:
                continue
            n = int(np.floor((b - a) / self.dt))
            if n < 2:
                continue
            i0 = int(np.searchsorted(time, a, side="left"))
            i1 = int(np.searchsorted(time, b, side="right"))
            if i1 > i0:
                idx = np.floor((time[i0:i1] - a) / self.dt).astype(np.int64)
                np.clip(idx, 0, n - 1, out=idx)
                counts = np.bincount(idx, minlength=n).astype(np.int32)
            else:
                counts = np.zeros(n, np.int32)
            self.bins.append(counts)
        self.total_bins = int(sum(c.size for c in self.bins))
        self.total_counts = float(sum(float(c.sum()) for c in self.bins))
        self.n_events = int(self.total_counts)

    @property
    def live_s(self) -> float:
        return self.total_bins * self.dt

    @property
    def mean_rate(self) -> float:
        return self.total_counts / max(self.live_s, 1e-12)

    def averaged_pds(self, scale_s, pad=1, chunk_points=8_000_000):
        """GTI-aware averaged PDS with no minimum-bin clamp.

        Returns ``(freq, power, m, mean_rate, valid)``; ``power`` uses the
        fractional-rms normalisation of the rest of the repository (Poisson
        floor 2/rate, integrated signal power = rms**2).  ``pad > 1`` zero-pads
        each segment for the unresolved excess search; the per-bin level is
        then corrected for the frequency-dependent power removed by the
        per-segment mean subtraction (which matters once a segment is only a
        few bins long), and ``valid`` flags the bins where that correction is
        well defined.
        """
        nseg = int(round(scale_s / self.dt))
        if nseg < 4:
            raise ValueError(f"scale {scale_s} too short for dt={self.dt}")
        nfft = nseg * int(pad)
        acc = np.zeros(nfft // 2 + 1, float)
        m_total = 0
        for counts in self.bins:
            m = counts.size // nseg
            if m < 1:
                continue
            m_total += m
            rows = max(1, chunk_points // nfft)
            start = 0
            while start < m:
                rows_i = min(rows, m - start)
                x = counts[start * nseg:(start + rows_i) * nseg].reshape(rows_i, nseg)
                x = x.astype(float)
                x -= x.mean(axis=1, keepdims=True)
                ft = np.fft.rfft(x, n=nfft, axis=1)
                acc += (ft.real ** 2 + ft.imag ** 2).sum(axis=0)
                start += rows_i
        if m_total < 1:
            raise ValueError(f"no complete {scale_s:g} s segments")
        mean_rate = self.mean_rate
        mean_counts = mean_rate * self.dt
        norm = (2.0 / (nseg * mean_counts)) / (m_total * max(mean_rate, 1e-12))
        freq = np.fft.rfftfreq(nfft, self.dt)
        if nfft == nseg:
            # Native (orthogonal) bins: mean subtraction nulls only the DC bin.
            power = acc * norm
            valid = freq > 0
        else:
            # Zero-padded DFT of a mean-subtracted segment: removing the
            # segment mean removes |W_k|**2 / nseg**2 of the white-noise power
            # at padded bin k, where W_k is the window sum.  The correction is
            # exact in expectation; bins where it is large are unusable.
            kk = np.arange(freq.size)
            nn = np.arange(nseg)
            window = np.abs(np.exp(-2j * np.pi * np.outer(kk, nn) / nfft).sum(axis=1))
            factor = 1.0 - window ** 2 / nseg ** 2
            valid = factor >= 0.5
            power = np.zeros_like(acc)
            power[valid] = acc[valid] / factor[valid] * norm
        return freq, power, m_total, mean_rate, valid


# ------------------------------------------------------------------ statistics
def _local_lorentzian_fit(freq, power, f0, m, df_native, cfg, scale_s,
                          classification="resolved"):
    """Local continuum + one-Lorentzian fit around ``f0`` (resolved mode).

    Window half width is at least ``6 df`` so that marginal scales still have a
    local continuum, and at least ``0.10 f0`` for resolved scales (a Q=20 line
    at 800 Hz is 40 Hz wide and its wings must stay outside the integration
    band).  Bins are averaged (not summed) when decimating.
    """
    half = max(8.0, 0.10 * f0, 6.0 * df_native)
    lo = max(cfg.f_min, f0 - half)
    hi = min(cfg.f_max, f0 + half)
    mask = (freq >= lo) & (freq <= hi)
    if int(mask.sum()) < 8:
        return None
    f = np.asarray(freq[mask], float)
    p = np.asarray(power[mask], float)
    k = max(1, f.size // 1500)
    if k > 1:
        n = (f.size // k) * k
        f = f[:n].reshape(-1, k).mean(axis=1)
        p = p[:n].reshape(-1, k).mean(axis=1)
    local_m = max(1, int(round(m * k)))
    ndf = float(f[1] - f[0]) if f.size > 1 else df_native
    r0 = _fit(f, p, local_m, float(f[0]), float(f[-1]), 0, [])
    best = None
    for q in (5.0, 10.0, 20.0, 50.0, 100.0):
        rms0 = max(np.sqrt(max(p.max() * np.pi * f0 / (2.0 * q), 0.0)) * 0.1, 1e-3)
        r1 = _fit(f, p, local_m, float(f[0]), float(f[-1]), 1, [(f0, q, rms0)])
        db = _bic(r0, 0, p.size) - _bic(r1, 1, p.size)
        if best is None or db > best[0]:
            best = (db, r1)
    db, res = best
    fpk = float(res.x[1])
    qpk = float(res.x[2])
    rms_fit = float(res.x[3])
    hwhm = fpk / (2.0 * max(qpk, 1e-9))
    # At a marginal scale (FWHM <= ~2 df) the fitted width is set by the bin
    # width, not by the line, so the width and the fitted rms are not
    # trustworthy there; the integrated excess is quoted instead.
    width_constrained = bool((2.0 * hwhm) > 2.0 * ndf) and classification == "resolved"
    # integrated excess with a sideband continuum (prior multiscale estimator)
    W = 2.0 * max(2.0 * hwhm, 2.0 * ndf)
    lo2, hi2 = max(float(f[0]), fpk - W), min(float(f[-1]), fpk + W)
    inband = (f >= lo2) & (f <= hi2)
    side = (((f - fpk) >= 1.5 * W) | ((fpk - f) >= 1.5 * W))
    if int(side.sum()) >= 8:
        cont_data = float(np.mean(p[side]))
        cont_method = "sideband_mean"
    else:
        # No room for sidebands inside the fit window: use the fitted
        # continuum of the Lorentzian model itself.
        cont_data = max(float(res.x[0]), 1e-12)
        cont_method = "fit_constant"
    eps = (np.arctan((hi2 - fpk) / max(hwhm, 1e-9))
           + np.arctan((fpk - lo2) / max(hwhm, 1e-9))) / np.pi
    eps = max(float(eps), 1e-3)
    excess = float(np.sum(p[inband] - cont_data) * ndf)
    rms_int = float(np.sqrt(max(excess, 0.0) / eps))
    # Peak significance from the Gamma null of an m-segment averaged PDS.
    cont_fit = max(float(res.x[0]), 1e-12)
    peak_ratio = float(p.max() / cont_fit)
    p_one = gamma_sf(peak_ratio, local_m)
    n_trials = max(1, int(np.ceil((cfg.f_max - cfg.f_min) * scale_s)))
    sigma_one = sigma_from_p(p_one)
    sigma_trials = sigma_from_p(p_one * n_trials)
    rms = rms_fit if width_constrained else rms_int
    return {
        "mode": "lorentzian_fit",
        "frequency_hz": fpk,
        "frequency_err_hz": 1.0 / scale_s,
        "quality_factor": qpk,
        "fwhm_hz": float(2.0 * hwhm),
        "rms_fraction": float(rms),
        "rms_fitted": rms_fit,
        "rms_integrated": rms_int,
        "rms_method": "lorentzian_fit" if width_constrained else "integrated_excess",
        "width_constrained": width_constrained,
        "delta_bic": float(db),
        "peak_ratio": peak_ratio,
        "continuum": cont_fit,
        "continuum_method": cont_method,
        "epsilon": eps,
        "sigma_one_trial": sigma_one,
        "sigma_trials": sigma_trials,
        "n_trials": n_trials,
        "n_segments": int(local_m),
    }


def _top_peaks(freq, power, f_min, f_max, n=3):
    """Top ``n`` peaks in the band, separated by >= 2 PDS bins (or 2 %)."""
    band = (freq >= f_min) & (freq <= f_max)
    idx = np.where(band)[0]
    if idx.size == 0:
        return []
    order = idx[np.argsort(power[idx])[::-1]]
    df = float(freq[1] - freq[0]) if freq.size > 1 else 1.0
    out = []
    for j in order:
        f = float(freq[j])
        if all(abs(f - p) > max(2.0 * df, 0.02 * f) for p in out):
            out.append(f)
        if len(out) >= n:
            break
    return out


def search_fit_mode(freq, power, m, scale_s, cfg, classification="resolved"):
    """Blind local-Lorentzian search for a resolved/marginal scale.

    Two fitted lines closer than ``max(2.5 df, 0.75 FWHM)`` are one blended
    feature: a line of FWHM 40 Hz cannot be resolved into two components at a
    separation of a fraction of its width, and a fit seeded on the shoulder of
    a stronger line otherwise reports a spurious second candidate with the
    stronger line's significance.  The weaker of each overlapping pair is
    dropped; ``n_fits`` records how many candidate fits existed before that.
    """
    df_native = 1.0 / scale_s
    rows = []
    for f0 in _top_peaks(freq, power, cfg.f_min, cfg.f_max, cfg.n_peaks):
        fit = _local_lorentzian_fit(freq, power, f0, m, df_native, cfg,
                                    scale_s, classification)
        if fit is None:
            continue
        if fit["delta_bic"] >= cfg.dbic_candidate:
            fit["reliable"] = bool(fit["delta_bic"] >= cfg.dbic_reliable)
            fit["seeded_at_hz"] = float(f0)
            rows.append(fit)
    n_fits = len(rows)
    rows.sort(key=lambda r: -r["delta_bic"])
    kept = []
    for row in rows:
        blended = False
        for stronger in kept:
            fwhm = max(float(stronger["fwhm_hz"] or 0.0), cfg.fwhm_hz)
            sep = max(2.5 * df_native, 0.75 * fwhm)
            if abs(row["frequency_hz"] - stronger["frequency_hz"]) < sep:
                blended = True
                break
        if blended:
            continue
        kept.append(row)
    kept.sort(key=lambda r: r["frequency_hz"])
    return {"candidates": kept, "n_fits": n_fits}


def search_excess_mode(freq, power, valid, m, mean_rate, scale_s, cfg):
    """Single/two-bin excess search with a local continuum (unresolved mode).

    An unresolved line fits inside one resolution element ``df = 1/T``, so the
    only statement the data support is "excess power in the element containing
    f", with a frequency uncertainty of ``+-1/T``.  The PDS is zero-padded so
    the element is sampled densely; the local continuum is the median of the
    out-of-band bins (the underlying PDS density is scale independent) or, if
    too few out-of-band bins are usable, the Poisson floor ``2/rate``.
    """
    df_native = 1.0 / scale_s
    df_pad = float(freq[1] - freq[0]) if freq.size > 1 else df_native
    nyquist = float(freq[-1])
    out_band = valid & (freq > cfg.f_max) & (freq <= 0.95 * nyquist)
    if int(out_band.sum()) >= 4:
        continuum = float(np.median(power[out_band]))
        cont_method = "out_of_band_median"
    else:
        continuum = 2.0 / max(mean_rate, 1e-9)
        cont_method = "poisson_floor"
    if continuum <= 0:
        return []
    in_band = valid & (freq >= cfg.f_min) & (freq <= cfg.f_max)
    idx = np.where(in_band)[0]
    if idx.size == 0:
        return []
    ratios = power[idx] / continuum
    pvals = np.array([gamma_sf(r, m) for r in ratios])
    best = int(np.argmin(pvals))
    jbest = int(idx[best])
    fpk = float(freq[jbest])
    p_one = float(pvals[best])
    n_trials = max(1, int(np.ceil((cfg.f_max - cfg.f_min) * scale_s)))
    sigma_one = sigma_from_p(p_one)
    sigma_trials = sigma_from_p(p_one * n_trials)
    # integrate the power in the resolution element centred on the peak; the
    # window response of a sub-bin line spans about +-1/T, so integrating
    # +-1/T (two native bins) captures the line's windowed power.
    lo = max(float(freq[0]), fpk - df_native)
    hi = min(float(freq[-1]), fpk + df_native)
    region = valid & (freq >= lo) & (freq <= hi)
    excess_power = float(np.sum(power[region] - continuum) * df_pad)
    rms_int = float(np.sqrt(max(excess_power, 0.0)))
    row = {
        "mode": "bin_excess",
        "frequency_hz": fpk,
        "frequency_err_hz": df_native,
        "bin_lo_hz": fpk - df_native,
        "bin_hi_hz": fpk + df_native,
        "quality_factor": None,
        "fwhm_hz": None,
        "rms_fraction": rms_int,
        "rms_fitted": None,
        "rms_integrated": rms_int,
        "rms_method": "integrated_excess",
        "width_constrained": False,
        "delta_bic": None,
        "excess_ratio": float(ratios[best]),
        "continuum": continuum,
        "continuum_method": cont_method,
        "sigma_one_trial": sigma_one,
        "sigma_trials": sigma_trials,
        "n_trials": n_trials,
        "n_segments": int(m),
        "reliable": bool(sigma_trials >= cfg.sigma_threshold + 1.0),
    }
    if sigma_trials < cfg.sigma_threshold or ratios[best] <= 1.0:
        return []
    return [row]


# ------------------------------------------------------------------ core scan
def scan_events(time, gtis, cfg, *, inject=None, dt=None):
    """Scan one already barycentred event list at every configured scale.

    Parameters
    ----------
    time, gtis : array, list of (start, stop)
        Events and GTIs in the same (barycentric) time system.
    cfg : ScanConfig
    inject : dict or None
        ``{"freq_hz", "rms", "seed"}`` modulation applied before binning.
    dt : float or None
        Override the bin width (default ``max(TIMEDEL, 1/8192)`` from caller).
    """
    time = np.asarray(time, float)
    if inject:
        time = modulate_events(time, inject["freq_hz"], inject["rms"],
                               np.random.default_rng(inject["seed"]))
    dt = float(dt) if dt else cfg.dt_floor
    obs = BinnedObservation(time, gtis, dt)
    out = {
        "n_events": obs.n_events,
        "live_s": obs.live_s,
        "mean_rate": obs.mean_rate,
        "dt_s": dt,
        "scales": {},
    }
    for scale_s in cfg.scales:
        label, rho = classify_scale(scale_s, cfg.fwhm_hz)
        mode = scale_mode(scale_s)
        pad = cfg.pad_unresolved if mode == "bin_excess" else 1
        try:
            freq, power, m, mean_rate, valid = obs.averaged_pds(scale_s, pad=pad)
        except ValueError as exc:
            out["scales"][scale_label(scale_s)] = {
                "scale_s": scale_s, "classification": label, "rho": rho,
                "mode": mode, "skipped": str(exc),
            }
            continue
        if m < cfg.min_segments:
            out["scales"][scale_label(scale_s)] = {
                "scale_s": scale_s, "classification": label, "rho": rho,
                "mode": mode, "skipped": f"only {m} segments",
            }
            continue
        if mode == "lorentzian_fit":
            found = search_fit_mode(freq, power, m, scale_s, cfg, label)
            rows = found["candidates"]
            n_fits = found["n_fits"]
        else:
            rows = search_excess_mode(freq, power, valid, m, mean_rate,
                                      scale_s, cfg)
            n_fits = len(rows)
        out["scales"][scale_label(scale_s)] = {
            "scale_s": scale_s,
            "classification": label,
            "rho": rho,
            "mode": mode,
            "df_hz": 1.0 / scale_s,
            "nseg_bins": int(round(scale_s / dt)),
            "pad": pad,
            "nyquist_hz": float(freq[-1]),
            "n_segments": int(m),
            "mean_rate": float(mean_rate),
            "n_valid_bins": int(valid.sum()),
            "n_fits": int(n_fits),
            "candidates": rows,
            "n_candidates": len(rows),
            "n_reliable": sum(1 for r in rows if r.get("reliable")),
        }
    return out


def modulate_events(time, freq_hz, rms, rng):
    """Inject a fractional-rms sinusoidal modulation into an event list.

    Each event is dropped with probability ``-w`` where ``w = sqrt(2) rms
    sin(2 pi f t) < 0`` and duplicated with probability ``w`` where ``w > 0``.
    This realises an inhomogeneous Poisson process of intensity
    ``rate * (1 + sqrt(2) rms sin)``, i.e. fractional rms exactly ``rms``.
    """
    t = np.asarray(time, float)
    amp = float(rms) * np.sqrt(2.0)
    w = amp * np.sin(2.0 * np.pi * float(freq_hz) * t)
    keep = np.ones(t.size, bool)
    dup = np.zeros(t.size, bool)
    u = rng.random(t.size)
    neg = w < 0
    keep[neg & (u < -w)] = False
    pos = w > 0
    dup[pos & (u < w)] = True
    out = np.concatenate([t[keep], t[dup]]) if dup.any() else t[keep]
    out.sort()
    return out


# ------------------------------------------------------------------ I/O
def obs_dir(key, obsid):
    return io_layout.WORK_ROOT / "multiscale" / key / str(obsid)


def load_observation(key, obsid, cfg):
    """Read every cached orbit file of one observation and barycentre it.

    Mirrors the corrected multiscale loader: per-file TIMEZERO is applied to
    the events *and* the GTIs, the per-file GTI mask is applied, the GTIs are
    merged, and ``barycenter_linear`` is called with ``timezero=0`` because the
    offset is already in the times.  The returned (shifted) GTIs are kept.
    """
    paths = sorted(obs_dir(key, obsid).glob("*.evt.gz"))
    if not paths:
        raise FileNotFoundError(f"no cached events for {key}/{obsid}")
    times, channels, gtis = [], [], []
    timedel = 0.0
    mjdref = 49353.0
    for path in paths:
        ev = read_events(str(path), barycenter=False, event_bit=0)
        mjdref = float(ev.meta.get("mjdref", mjdref))
        timedel = max(timedel, float(ev.meta.get("timedel_s") or 0.0))
        tz = float(ev.meta.get("timezero", 0.0))
        t_abs = ev.time + tz
        g_abs = [(a + tz, b + tz) for a, b in ev.gtis]
        good = gti_mask(t_abs, g_abs)
        times.append(t_abs[good])
        channels.append(ev.channel[good])
        gtis.extend(g_abs)
    t = np.concatenate(times)
    ch = np.concatenate(channels)
    order = np.argsort(t, kind="stable")
    t, ch = t[order], ch[order]
    if t.size > 1:
        keep = np.ones(t.size, bool)
        keep[1:] = np.diff(t) > 0
        t, ch = t[keep], ch[keep]
    gtis = merge_gtis(gtis)
    if t.size < 5000:
        raise ValueError(f"too few events ({t.size})")
    t, gtis, _ = barycenter_linear(
        t, gtis, ra_deg=SOURCES[key]["ra_deg"], dec_deg=SOURCES[key]["dec_deg"],
        mjdref=mjdref, timezero=0.0)
    pha = (ch >= cfg.pha_min) & (ch <= cfg.pha_max)
    dt = max(cfg.dt_floor, timedel)
    return {
        "time": t[pha],
        "gtis": gtis,
        "dt": dt,
        "timedel_s": timedel,
        "n_events": int(t.size),
        "n_events_pha": int(pha.sum()),
        "mjdref": mjdref,
        "n_event_files": len(paths),
    }


def analyse_observation(key, obsid, cfg, inject=None):
    """Load and scan one observation; returns a JSON-serialisable record."""
    t0 = time.time()
    rec = {
        "key": key, "obsid": str(obsid),
        "source": SOURCES[key]["source"],
        "ra_deg": SOURCES[key]["ra_deg"], "dec_deg": SOURCES[key]["dec_deg"],
        "injection": inject,
    }
    try:
        loaded = load_observation(key, obsid, cfg)
    except Exception as exc:  # noqa: BLE001 - recorded, not raised
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["elapsed_s"] = time.time() - t0
        return rec
    rec.update({k: v for k, v in loaded.items()
                if k not in ("time", "gtis")})
    try:
        scan = scan_events(loaded["time"], loaded["gtis"], cfg,
                           inject=inject, dt=loaded["dt"])
    except Exception as exc:  # noqa: BLE001 - recorded, not raised
        rec["error"] = f"{type(exc).__name__}: {exc}"
        rec["elapsed_s"] = time.time() - t0
        return rec
    rec.update(scan)
    rec["elapsed_s"] = time.time() - t0
    return rec


# ------------------------------------------------------------------ reporting
def summarise(results, cfg):
    """Per-scale aggregate table over a list of observation records."""
    rows = []
    for scale_s, label in zip(cfg.scales, [scale_label(s) for s in cfg.scales]):
        classification, rho = classify_scale(scale_s, cfg.fwhm_hz)
        mode = scale_mode(scale_s)
        n_obs = n_cand = n_rel = n_obs_cand = 0
        n_seg = 0
        n_fits = 0
        freqs = []
        for rec in results:
            scale = rec.get("scales", {}).get(label)
            if scale is None or "skipped" in scale:
                continue
            n_obs += 1
            n_seg += int(scale["n_segments"])
            n_fits += int(scale.get("n_fits", len(scale["candidates"])))
            nc = len(scale["candidates"])
            n_cand += nc
            n_rel += int(scale.get("n_reliable", 0))
            if nc:
                n_obs_cand += 1
            freqs.extend(c["frequency_hz"] for c in scale["candidates"])
        rows.append({
            "scale_s": scale_s, "scale": label,
            "classification": classification, "rho": rho, "mode": mode,
            "df_hz": 1.0 / scale_s,
            "n_obs": n_obs, "n_segments": n_seg, "n_fits": n_fits,
            "n_candidates": n_cand, "n_reliable": n_rel,
            "n_obs_with_candidate": n_obs_cand,
            "freq_min_hz": min(freqs) if freqs else None,
            "freq_max_hz": max(freqs) if freqs else None,
        })
    return rows


def prior_candidates(key):
    """Candidates of the corrected 1-128 s multiscale survey, per obsid."""
    path = (io_layout.OUTPUT_ROOT / "archival_survey" / key /
            "multiscale_survey.json")
    if not path.exists():
        return {}
    try:
        data = json.loads(path.read_text())
    except Exception:  # noqa: BLE001 - comparison is optional
        return {}
    out = {}
    for rec in data.get("results", []):
        rows = []
        for scale, val in rec.get("scales", {}).items():
            try:
                seg = float(scale)
            except ValueError:
                continue
            if seg < 1.0 or seg > 128.0:
                continue
            for cand in val.get("candidates", []):
                rows.append({"scale_s": seg, "frequency_hz":
                             float(cand["frequency_hz"]),
                             "delta_bic": float(cand.get("delta_bic", 0.0))})
        out[str(rec.get("obsid"))] = rows
    return out


def annotate_prior(results, cfg, keys):
    """Attach the nearest prior 1-128 s candidate to every sub-second row.

    The tolerance is the sub-second resolution element (``2 df`` for a fitted
    scale, ``1/T`` for an unresolved excess) merged with the prior scale's own
    resolution.  A match therefore means "the same line was already seen in the
    1-128 s scan" for resolved/marginal scales, but only "compatible with a
    known line within the element" for unresolved scales.
    """
    priors = {}
    for key in keys:
        priors[key] = prior_candidates(key)
    for rec in results:
        rows = priors.get(rec.get("key"), {}).get(rec["obsid"], [])
        for label, scale in rec.get("scales", {}).items():
            sub_scale = float(scale["scale_s"])
            for cand in scale.get("candidates", []):
                f = cand["frequency_hz"]
                if scale["classification"] == "unresolved":
                    tol_sub = 1.0 / sub_scale
                    match_kind = "within_resolution_element"
                else:
                    tol_sub = max(2.0 / sub_scale, 0.01 * f)
                    match_kind = "resolved_frequency"
                best = None
                for row in rows:
                    tol = max(tol_sub, 2.0 / row["scale_s"])
                    delta = abs(row["frequency_hz"] - f)
                    if delta <= tol and (best is None or delta < best[1]):
                        best = (row, delta)
                if best is None:
                    cand["prior_match"] = None
                    cand["prior_status"] = "no_1-128s_match"
                    cand["prior_match_kind"] = None
                else:
                    cand["prior_match"] = {"scale_s": best[0]["scale_s"],
                                           "frequency_hz": best[0]["frequency_hz"],
                                           "delta_bic": best[0]["delta_bic"],
                                           "delta_hz": float(best[1])}
                    cand["prior_status"] = "matches_1-128s"
                    cand["prior_match_kind"] = match_kind
    return results


# ------------------------------------------------------------------ CLI
def _serialise(obj):
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    raise TypeError(f"not serialisable: {type(obj)}")


def _resolve_obsids(args):
    """Return list of (key, obsid) pairs from the CLI request."""
    pairs = []
    keys = [k.strip() for k in args.keys.split(",") if k.strip()]
    for key in keys:
        if key not in SOURCES:
            raise SystemExit(f"unknown key {key!r}; choose from {list(SOURCES)}")
    if args.sample:
        if args.obsids:
            raise SystemExit("use either --obsids or --sample, not both")
        for key in SAMPLE_KEYS[args.sample]:
            for obsid in SAMPLE_OBSIDS[args.sample]:
                if obs_dir(key, obsid).is_dir():
                    pairs.append((key, obsid))
    else:
        if not args.obsids:
            raise SystemExit("pass --obsids or --sample")
        for obsid in [o.strip() for o in args.obsids.split(",") if o.strip()]:
            found = [k for k in keys if obs_dir(k, obsid).is_dir()]
            if not found:
                raise SystemExit(f"no cached events for {obsid} under {keys}")
            pairs.append((found[0], obsid))
    if args.limit:
        pairs = pairs[:args.limit]
    return pairs


def build_parser():
    ap = argparse.ArgumentParser(
        description="Sub-second (1/2 - 1/1024 s) QPO scans for Aql X-1 and "
                    "4U 1728-34.", formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--keys", default="AQLX1,4U1728",
                    help="cached source keys (default: AQLX1,4U1728)")
    ap.add_argument("--obsids", default=None, help="comma-separated obsids")
    ap.add_argument("--sample", default=None, choices=sorted(SAMPLE_OBSIDS),
                    help="predefined bright subsample")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--scales", default=None,
                    help="comma-separated scales in s, e.g. '1/2,1/8,1/128'")
    ap.add_argument("--f-min", type=float, default=100.0)
    ap.add_argument("--f-max", type=float, default=1200.0)
    ap.add_argument("--pha-min", type=float, default=PHA_MIN)
    ap.add_argument("--pha-max", type=float, default=PHA_MAX)
    ap.add_argument("--dt", type=float, default=DT_FLOOR,
                    help="bin width floor (default 1/8192 s; event TIMEDEL wins)")
    ap.add_argument("--dbic", type=float, default=20.0,
                    help="Delta-BIC candidate threshold for fitted scales")
    ap.add_argument("--sigma", type=float, default=4.0,
                    help="trials-corrected sigma threshold for excess scales")
    ap.add_argument("--workers", type=int,
                    default=max(1, min(5, (os.cpu_count() or 2) - 2)))
    ap.add_argument("--out", default=None)
    ap.add_argument("--inject-freq", type=float, default=None)
    ap.add_argument("--inject-rms", type=float, default=None)
    ap.add_argument("--inject-seed", type=int, default=0)
    ap.add_argument("--no-prior", action="store_true",
                    help="do not annotate with the 1-128 s multiscale survey")
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    scales = (tuple(parse_scale(x) for x in args.scales.split(","))
              if args.scales else SCALES)
    cfg = ScanConfig(scales=scales, dt_floor=args.dt, f_min=args.f_min,
                     f_max=args.f_max, pha_min=args.pha_min,
                     pha_max=args.pha_max, dbic_candidate=args.dbic,
                     sigma_threshold=args.sigma)
    pairs = _resolve_obsids(args)
    inject = None
    if args.inject_freq is not None or args.inject_rms is not None:
        if args.inject_freq is None or args.inject_rms is None:
            raise SystemExit("--inject-freq and --inject-rms go together")
        inject = {"freq_hz": float(args.inject_freq), "rms": float(args.inject_rms),
                  "seed": int(args.inject_seed)}
    out_path = Path(args.out) if args.out else (
        io_layout.WORK_ROOT / "subsecond" / "subsecond_scan.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"scanning {len(pairs)} observations, scales="
          f"{[scale_label(s) for s in cfg.scales]}", flush=True)
    results = []
    if args.workers > 1 and len(pairs) > 1:
        import concurrent.futures as cf
        with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
            futs = {pool.submit(analyse_observation, key, obsid, cfg, inject):
                    (key, obsid) for key, obsid in pairs}
            for i, fut in enumerate(cf.as_completed(futs), 1):
                rec = fut.result()
                results.append(rec)
                print(f"[{i}/{len(pairs)}] {rec['key']}/{rec['obsid']} "
                      f"rate={rec.get('mean_rate', float('nan')):.0f} "
                      f"live={rec.get('live_s', 0):.0f}s "
                      f"cand={sum(s.get('n_candidates', 0) for s in rec.get('scales', {}).values())} "
                      f"err={rec.get('error')} {rec.get('elapsed_s', 0):.1f}s",
                      flush=True)
    else:
        for i, (key, obsid) in enumerate(pairs, 1):
            rec = analyse_observation(key, obsid, cfg, inject)
            results.append(rec)
            print(f"[{i}/{len(pairs)}] {key}/{obsid} "
                  f"rate={rec.get('mean_rate', float('nan')):.0f} "
                  f"live={rec.get('live_s', 0):.0f}s "
                  f"cand={sum(s.get('n_candidates', 0) for s in rec.get('scales', {}).values())} "
                  f"err={rec.get('error')} {rec.get('elapsed_s', 0):.1f}s", flush=True)
    order = {f"{k}/{o}": i for i, (k, o) in enumerate(pairs)}
    results.sort(key=lambda r: order.get(f"{r['key']}/{r['obsid']}", 10 ** 9))
    if not args.no_prior and not inject:
        annotate_prior(results, cfg, sorted({r["key"] for r in results}))
    summary = summarise(results, cfg)
    payload = {
        "description": "sub-second QPO scan (resolved Lorentzian fits for "
                       "T >= 1/64 s, excess-power searches below)",
        "config": {
            "scales_s": [float(s) for s in cfg.scales],
            "dt_floor_s": cfg.dt_floor, "f_min_hz": cfg.f_min,
            "f_max_hz": cfg.f_max, "pha_min": cfg.pha_min,
            "pha_max": cfg.pha_max, "dbic_candidate": cfg.dbic_candidate,
            "dbic_reliable": cfg.dbic_reliable,
            "sigma_threshold": cfg.sigma_threshold,
            "line_fwhm_hz": cfg.fwhm_hz,
            "pad_unresolved": cfg.pad_unresolved,
        },
        "injection": inject,
        "results": results,
        "summary": summary,
    }
    tmp = out_path.with_suffix(out_path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=1, default=_serialise) + "\n")
    os.replace(tmp, out_path)
    print("\nper-scale summary:", flush=True)
    print(f"{'scale':>7s} {'class':>10s} {'mode':>14s} {'df':>7s} "
          f"{'nobs':>5s} {'nseg':>9s} {'ncand':>6s} {'rel':>4s} "
          f"{'obs+':>5s} freq-range", flush=True)
    for row in summary:
        fr = (f"{row['freq_min_hz']:.0f}-{row['freq_max_hz']:.0f} Hz"
              if row["freq_min_hz"] is not None else "-")
        print(f"{row['scale']:>7s} {row['classification']:>10s} "
              f"{row['mode']:>14s} {row['df_hz']:>7.1f} {row['n_obs']:>5d} "
              f"{row['n_segments']:>9d} {row['n_candidates']:>6d} "
              f"{row['n_reliable']:>4d} {row['n_obs_with_candidate']:>5d} {fr}",
              flush=True)
    print("->", out_path, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
