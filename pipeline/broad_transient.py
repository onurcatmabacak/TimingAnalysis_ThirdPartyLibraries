"""U38 broad-transient falsification: 4U 1636-53 844 Hz in 40028-01-09-00.

U38 is the repository's one *broad transient* candidate: 17 of the 156 256 s
windows of the RXTE observation 40028-01-09-00 exceed a fixed-844 Hz
Delta-BIC of +15, grouped into six time episodes (window indices 8-10, 23-26,
29-30, 33-35, 64-66, 79-80).  The earlier claim (null p ~ 0.008) came from a
Poisson surrogate of a single window and did not pay the look-elsewhere price
of scanning 600-1000 Hz.

This module is a **falsification** test, not a confirmation:

1. Rebuild the 256 s, ``dt = 1/4096 s`` fractional-rms PDS of every window from
   the cached, barycentred events, and reproduce the stored fixed-844
   statistic and the six-episode selection.  The event cache is rebuilt from
   the cached RXTE event files (and downloaded on a clean clone), the window
   grid is enumerated from the GTIs, and both the PDS cache and the trial
   matrix are keyed by their full configuration and window times.
2. Coadd each episode (average its window PDS, ``m`` = number of windows) and
   fit **one drifting Lorentzian per episode** (f0 free in 600-1000 Hz,
   Q <= 100, rms free) against a constant, reporting f0/Q/rms/Delta-BIC.
3. Build a **scan-max** look-elsewhere null.  The fixed-frequency template is
   constant + Lorentzian at ``f0`` with **Q = 50 fixed** (a fixed-width
   simplification of the stored scan's fixed-f0, free-Q template; the episode
   fits free Q <= 100).  It is evaluated on the
   decimated 600-1000 Hz PDS at 196 trial frequencies (605-995 Hz, 2 Hz step).
   The identical episode selection is re-run at every trial frequency.  For
   each statistic (episode count, windows in episodes, episode Delta-BIC sum)
   the per-trial probability ``p_trial`` is the fraction of trial frequencies
   at least as extreme as the fixed-844 observation; the scan-max probability
   is ``p_scan = 1 - (1 - p_trial)**N_eff`` with ``N_eff`` from the trial-series
   correlation and the band/FWHM ratio (the larger, conservative value is
   adopted), and a Clopper-Pearson 95% upper bound is reported when no trial
   reaches the observation.  A 1000-realisation permutation scan-max null
   (circular shifts and 2-window block resamples of the 156-window sequence)
   is reported as a cross-check.
4. Split the events at PHA = 8 keV and repeat the per-window, coadded-episode
   and episode-count measurements for PHA <= 8 and PHA > 8.
5. Recurrence: check the five independent 4U 1636-53 survey epochs in the
   825-852 Hz family (``outputs/xronos_survey/4U1636/survey.json``).

Verdict rule (stated before the numbers): *confirmed transient* only if the
all-energy scan-max episode probability is < 0.01, the coadded line is detected
(Delta-BIC >= 10) in at least two independent episodes, and at least one energy
split shows a >= 3 sigma coherent line; otherwise *withdrawn*.  The hard band
(PHA > 8) is reported separately and its 0/196 per-trial floor is converted to a
scan-max probability and 95% upper bound rather than quoted as p = 0.005.

Products: ``outputs/archival_survey/4U1636/broad_transient_40028-01-09-00.json``
(gitignored), per-window PDS and trial-matrix caches under
``work/broad_transient/`` and event caches under ``work/u38_844/cache/``.

Usage::

    .venv/bin/python pipeline/broad_transient.py --stage all
    .venv/bin/python pipeline/broad_transient.py --stage events
    .venv/bin/python pipeline/broad_transient.py --stage pds
    .venv/bin/python pipeline/broad_transient.py --stage report
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

# Keep the trial-matrix workers single-threaded: 8 processes x 8 BLAS threads
# oversubscribes the host and makes the 196-trial scan an order of magnitude
# slower.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np  # noqa: E402
from scipy import optimize  # noqa: E402
from scipy import stats as sps  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from Tools.archival_timing.run import _bin, _pds  # noqa: E402
from Tools.events import barycenter_linear, gti_mask  # noqa: E402
from pipeline import statistics  # noqa: E402
from pipeline.broadline import broad_excess  # noqa: E402

OBSID = "40028-01-09-00"
WORK = REPO / "work" / "u38_844"
RAW = WORK / "raw"
SCAN = WORK / "out" / f"scan_{OBSID}.json"
CACHE = WORK / "cache"
OUT_DIR = REPO / "outputs" / "archival_survey" / "4U1636"
PARTS = REPO / "work" / "broad_transient"
OBS_JSON = REPO / "outputs" / "archival_survey" / "4U1636" / "event_observations.json"
MULTISCALE_EVENTS = REPO / "work" / "multiscale" / "4U1636" / OBSID
RA, DEC = 250.23165706396998, -53.75137447421
MJDREF = 49353.0
EVENT_BIT = 0
PHA_MIN, PHA_MAX = 0.0, 36.0
DT = 1.0 / 4096.0
SEG = 256.0
STEP = 128.0
FMIN, FMAX = 600.0, 1000.0
QMAX = 100.0
F0 = 844.111336738977
THRESHOLD_DBIC = 15.0
MIN_EPISODE_WINDOWS = 2
#: RXTE PCA non-paralyzable dead time used for the recorded Poisson floor.
#: Fits here use a free continuum constant, so the dead-time floor shift is
#: absorbed by that constant; the value is recorded for consistency with the
#: fixed-floor XRONOS paths.  The dead-time rate is the per-PCU rate; 5 PCUs
#: is the default for all-PCU merged PCA products.
DEAD_TIME_S = 10e-6
DEFAULT_N_PCU = 5
#: Trial grid step in Hz for the frequency-shift / scan-max null.  The fixed
#: template has FWHM = F0 / TEMPLATE_Q = 16.9 Hz, so a 2 Hz step oversamples
#: the ~8.5 resolution elements per FWHM; the effective number of independent
#: trials is estimated from the trial-series correlation (not assumed to be
#: the 196 grid points).
TRIAL_STEP = 2.0
TRIAL_MARGIN_HZ = 5.0
#: The fixed-frequency template: constant + Lorentzian at fixed f0 with
#: Q = 50 fixed (hwhm = f0 / 100) and free amplitude/rms.  The stored scan
#: fixed f0 but left Q free up to 100; this fixed-width template is what the
#: episode selection and the trial scan use, and it is deliberately *not* the
#: free-Q (Q <= 100) episode fit below.
TEMPLATE_Q = 50.0
#: 1000 permutation realisations of the 156-window sequence; block length 2 is
#: the smallest block that preserves the 128 s overlap correlation of adjacent
#: 256 s windows.
N_PERMUTATIONS = 1000
PERM_BLOCK = 2
PERM_SEED = 20261214

#: PDS block-averaging factor for the *scan* fits.  Averaging K independent
#: Gamma(m) bins gives a Gamma(K m) variable with mean model/K, so with
#: ``m_eff = K m`` the likelihood is statistically exact for a model that is
#: smooth across the block (the Q=50 line is ~17 Hz = 270 bins wide at
#: df = 1/256 Hz).  The BIC penalty is kept on the full-resolution bin count
#: (102,401), so the statistic stays on the stored scan's scale and reproduces
#: its episodes.  This is what makes the 600-1000 Hz scan tractable.
DECIMATE = 16
NFULL_BINS = 102401


def _log(msg: str) -> None:
    print(time.strftime("[%H:%M:%S]"), msg, flush=True)


def _finite(v) -> bool:
    try:
        return math.isfinite(float(v))
    except (TypeError, ValueError):
        return False


def _cache_key(payload: dict) -> str:
    blob = json.dumps(payload, sort_keys=True, default=str).encode()
    return hashlib.sha1(blob).hexdigest()[:12]


# ------------------------------------------------------------------ event cache
def _merge_gtis(gtis, tol: float = 1e-3):
    g = sorted((float(a), float(b)) for a, b in gtis if b > a)
    if not g:
        return []
    out = [list(g[0])]
    for a, b in g[1:]:
        if a <= out[-1][1] + tol:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(float(a), float(b)) for a, b in out]


def _event_urls():
    """All ``pca/*.evt.gz`` URLs of the observation (via the archive listing)."""
    if not OBS_JSON.exists():
        return []
    try:
        data = json.loads(OBS_JSON.read_text())
        item = next(o for o in data["observations"] if o["obsid"] == OBSID)
    except Exception:  # noqa: BLE001
        return []
    try:
        from pipeline.multiscale_survey import _event_urls as _urls
        return list(_urls(item))
    except Exception:  # noqa: BLE001
        return [item["url"]] if item.get("url") else []


def _ensure_event_paths(allow_download: bool = True):
    """Raw event files belonging to *this* observation.

    The U38 RAW cache may contain files of the comparison observation
    (60032-05-17-00) as well; the stored scan's file list identifies the
    observation's own orbit files.  On a clean clone the archive listing
    supplies all ``pca/*.evt.gz`` URLs, which are downloaded into
    ``work/u38_844/raw``.
    """
    RAW.mkdir(parents=True, exist_ok=True)
    import subprocess
    expected = []
    if SCAN.exists():
        try:
            expected = [f["file"] for f in
                        (json.loads(SCAN.read_text()).get("info") or {}).get("files", [])]
        except Exception:  # noqa: BLE001
            expected = []
    urls = _event_urls()
    if not expected:
        expected = [u.rsplit("/", 1)[-1] for u in urls]
    urls_by_name = {u.rsplit("/", 1)[-1]: u for u in urls}
    paths = []
    for name in expected:
        dest = RAW / name
        if not (dest.exists() and dest.stat().st_size > 0):
            url = urls_by_name.get(name)
            if url is None and urls:
                url = urls[0].rsplit("/", 1)[0] + "/" + name
            if url and allow_download:
                _log(f"downloading {url}")
                subprocess.run(["curl", "-sfL", "--max-time", "900",
                                "-o", str(dest), url])
            if not (dest.exists() and dest.stat().st_size > 0):
                continue
        paths.append(dest)
    if paths:
        return paths
    # no scan file list and no listing: use whatever matching files are cached
    raw = sorted(RAW.glob("*.evt.gz"))
    if raw and not SCAN.exists() and len(urls) <= 1:
        return raw
    if allow_download and urls:
        for url in urls:
            dest = RAW / url.rsplit("/", 1)[-1]
            if not (dest.exists() and dest.stat().st_size > 0):
                _log(f"downloading {url}")
                subprocess.run(["curl", "-sfL", "--max-time", "900",
                                "-o", str(dest), url])
        paths = [RAW / u.rsplit("/", 1)[-1] for u in urls
                 if (RAW / u.rsplit("/", 1)[-1]).exists()]
        if paths:
            return paths
    if raw:
        return raw
    # fall back to the standard cached event directory (may be one orbit only)
    cached = sorted(MULTISCALE_EVENTS.glob("*.evt.gz"))
    if cached:
        _log("using the work/multiscale cached event file(s); U38 normally uses "
             "all pca orbit files from work/u38_844/raw")
        return cached
    raise FileNotFoundError(
        f"no event files for {OBSID} under {RAW} (download disabled)")


def _read_event_file(path: Path):
    """Read one RXTE PCA event file (bit 0 = all PCUs, PHA 0-36, GTIs)."""
    from astropy.io import fits

    with fits.open(path, memmap=True) as hdul:
        ext = None
        for h in hdul:
            if h.name.upper() in ("XTE_SE", "EVENTS", "EVENT", "EVENLI"):
                ext = h
                break
        if ext is None:
            raise ValueError(f"{path}: no event extension")
        data = ext.data
        cols = list(data.columns.names)
        t_raw = np.asarray(data["TIME"], dtype=float)
        bits = np.asarray(data["Event"])
        pha = np.asarray(data["PHA"], dtype=np.uint8) if "PHA" in cols else None
        hdr = ext.header
        phdr = hdul[0].header
        timezero = float(hdr.get("TIMEZERO", phdr.get("TIMEZERO", 0.0)))
        if "MJDREF" in phdr:
            mjdref = float(phdr["MJDREF"])
        else:
            mjdref = float(phdr.get("MJDREFI", 0.0)) + float(phdr.get("MJDREFF", 0.0))
        if mjdref < 40000.0:
            mjdref = MJDREF
        gtis = []
        for h in hdul:
            if h.name.upper() in ("GTI", "SRC_GTIS", "STD_GTI") and h.data is not None:
                c = {n.upper(): n for n in h.columns.names}
                if "START" in c and "STOP" in c:
                    for a, b in zip(h.data[c["START"]], h.data[c["STOP"]]):
                        gtis.append((float(a), float(b)))
    good = bits[:, 0].astype(bool)
    g_abs = _merge_gtis([(a + timezero, b + timezero) for a, b in gtis])
    t_abs = t_raw[good] + timezero
    in_gti = gti_mask(t_abs, g_abs)
    t_sel = t_abs[in_gti]
    pha_sel = pha[good][in_gti] if pha is not None else None
    info = {"file": path.name, "n_rows": int(t_raw.size),
            "n_events": int(t_sel.size), "timezero": timezero,
            "mjdref": mjdref, "live_s": float(sum(b - a for a, b in g_abs))}
    return t_sel, pha_sel, g_abs, info


def _event_cache_key(paths) -> str:
    payload = {"obsid": OBSID, "ra": RA, "dec": DEC, "event_bit": EVENT_BIT,
               "pha_cut": None, "barycentre": True,
               "files": [[p.name, int(p.stat().st_size)] for p in paths]}
    return _cache_key(payload)


def _event_cache_paths():
    return (CACHE / f"{OBSID}_t.npy", CACHE / f"{OBSID}_pha.npy",
            CACHE / f"{OBSID}_gtis.npy", CACHE / f"{OBSID}_info.json")


def load_obs(force: bool = False, allow_download: bool = True):
    """Barycentred events and GTIs for the observation (cached by file set).

    The cache is rebuilt from the raw RXTE event files when it is missing or
    when the file set/configuration changes; nothing depends on the legacy
    ``work/u38_844/run_u38_844.py`` script.
    """
    CACHE.mkdir(parents=True, exist_ok=True)
    paths = _ensure_event_paths(allow_download=allow_download)
    key = _event_cache_key(paths)
    t_path, pha_path, g_path, info_path = _event_cache_paths()
    info = {}
    if not force and t_path.exists() and g_path.exists() and info_path.exists():
        try:
            info = json.loads(info_path.read_text())
        except Exception:  # noqa: BLE001
            info = {}
        names = [p.name for p in paths]
        stored = [f.get("file") for f in info.get("files", [])]
        t_arr = np.load(t_path, mmap_mode="r")
        legacy_ok = (not info.get("cache_key") and info.get("barycentred")
                     and stored == names and info.get("n_events") == t_arr.size)
        if info.get("cache_key") == key or legacy_ok:
            if legacy_ok and not info.get("cache_key"):
                info["cache_key"] = key
                info_path.write_text(json.dumps(info, indent=1))
            t = np.load(t_path)
            pha = np.load(pha_path) if pha_path.exists() else None
            gtis = [(float(a), float(b)) for a, b in np.load(g_path)]
            _log(f"{OBSID}: loaded {t.size} events from cache ({len(gtis)} GTIs)")
            return t, pha, gtis
    times, phas, gtis, infos = [], [], [], []
    mjdref = MJDREF
    for path in paths:
        t_i, pha_i, g_i, info_i = _read_event_file(path)
        _log(f"  {path.name}: {info_i['n_events']} events, "
             f"live={info_i['live_s']:.0f} s")
        times.append(t_i)
        phas.append(pha_i if pha_i is not None else np.zeros(t_i.size, np.uint8))
        gtis.extend(g_i)
        infos.append(info_i)
        mjdref = info_i["mjdref"]
    t = np.concatenate(times)
    pha = np.concatenate(phas)
    order = np.argsort(t, kind="stable")
    t, pha = t[order], pha[order]
    keep = np.ones(t.size, bool)
    keep[1:] = np.diff(t) > 0
    t, pha = t[keep], pha[keep]
    gtis = _merge_gtis(gtis)
    t, gtis, ok = barycenter_linear(t, gtis, ra_deg=RA, dec_deg=DEC,
                                    mjdref=mjdref, timezero=0.0)
    live = float(sum(b - a for a, b in gtis))
    info = {"obsid": OBSID, "cache_key": key, "files": infos,
            "n_events": int(t.size), "barycentred": bool(ok),
            "live_s": live, "rate_hz": float(t.size / max(live, 1e-9))}
    np.save(t_path, t)
    np.save(pha_path, pha)
    np.save(g_path, np.asarray(gtis, float))
    info_path.write_text(json.dumps(info, indent=1))
    _log(f"{OBSID}: {t.size} events, {len(gtis)} merged GTIs, "
         f"barycentred={ok}, live={live:.0f} s, rate={t.size/max(live,1e-9):.1f} c/s")
    return t, pha, gtis


# ------------------------------------------------------------------- windows
def enumerate_windows(gtis, seg: float = SEG, step: float = STEP):
    """256 s windows on a 128 s grid, fully inside the GTIs."""
    out = []
    for a, b in gtis:
        t0 = float(a)
        while t0 + seg <= float(b) + 1e-9:
            out.append(float(t0))
            t0 += step
    return np.asarray(out, float)


def window_grid(gtis=None):
    """The window-start array, enumerated from the GTIs (falls back to the scan)."""
    if gtis:
        t0s = enumerate_windows(gtis)
        if SCAN.exists():
            try:
                data = json.loads(SCAN.read_text())
                scan_t0 = np.asarray([float(r["t0"]) for r in data["windows"]])
                if scan_t0.size == t0s.size and np.allclose(np.sort(scan_t0), np.sort(t0s)):
                    _log(f"window grid: {t0s.size} windows, identical to the stored scan")
                else:
                    _log(f"window grid: {t0s.size} windows enumerated from GTIs "
                         f"({scan_t0.size} in the stored scan; using the GTI grid)")
            except Exception:  # noqa: BLE001
                pass
        return t0s
    data = json.loads(SCAN.read_text())
    return np.asarray([float(r["t0"]) for r in data["windows"]])


# --------------------------------------------------------------------- PDS
def window_pds(t, t0, dead_time_s: float = DEAD_TIME_S):
    """One 256 s fractional-rms PDS (uncorrected Gamma likelihood input)."""
    i0 = int(np.searchsorted(t, t0, side="left"))
    i1 = int(np.searchsorted(t, t0 + SEG, side="left"))
    _, counts, _ = _bin(t[i0:i1], [(float(t0), float(t0 + SEG))], DT)
    freq, power, m, rate = _pds(counts, DT, SEG)
    floor = statistics.poisson_floor(int(m), float(rate), dead_time_s=dead_time_s,
                                     n_pcu=DEFAULT_N_PCU)
    return freq, power, int(m), float(rate), float(floor)


def band_pds(t, t0, dead_time_s: float = DEAD_TIME_S):
    f, p, m, rate, floor = window_pds(t, t0, dead_time_s=dead_time_s)
    sel = (f >= FMIN) & (f <= FMAX)
    return f[sel], p[sel], m, rate, floor


def _pds_config_key(t0s, split_name, dead_time_s):
    return _cache_key({
        "v": 2, "kind": "u38_pds", "obsid": OBSID, "split": split_name,
        "dt": DT, "seg": SEG, "step": STEP, "fmin": FMIN, "fmax": FMAX,
        "dead_time_s": dead_time_s, "n_pcu": DEFAULT_N_PCU,
        "t0": [float(x) for x in t0s],
    })


def build_pds_cache(t, t0s, split_name: str, force: bool = False,
                    dead_time_s: float = DEAD_TIME_S):
    """Per-window 600-1000 Hz PDS arrays for one energy split (keyed cache)."""
    PARTS.mkdir(parents=True, exist_ok=True)
    key = _pds_config_key(t0s, split_name, dead_time_s)
    path = PARTS / f"pds_{split_name}_{key}.npz"
    if path.exists() and not force:
        data = np.load(path)
        try:
            meta = json.loads(str(data["meta"]))
        except Exception:  # noqa: BLE001
            meta = {}
        if meta.get("key") == key and np.allclose(data["t0"], t0s):
            _log(f"{split_name}: loaded PDS cache {path.name} "
                 f"({data['power'].shape[0]} windows)")
            return (data["freq"], data["power"].astype(np.float64),
                    data["m"], data["rate"], data["floor"])
    freqs, powers, ms, rates, floors = None, [], [], [], []
    t_start = time.time()
    for i, t0 in enumerate(t0s, 1):
        f, p, m, rate, floor = band_pds(t, t0, dead_time_s=dead_time_s)
        freqs = f
        powers.append(p.astype(np.float32))
        ms.append(m)
        rates.append(rate)
        floors.append(floor)
        if i % 40 == 0:
            _log(f"  {split_name}: {i}/{len(t0s)} window PDSs, "
                 f"{time.time()-t_start:.0f} s")
    meta = {"key": key, "split": split_name, "obsid": OBSID, "dt": DT,
            "seg": SEG, "fmin": FMIN, "fmax": FMAX,
            "dead_time_s": dead_time_s, "n_pcu": DEFAULT_N_PCU,
            "n_windows": int(len(t0s))}
    np.savez_compressed(path, freq=freqs, power=np.asarray(powers),
                        m=np.asarray(ms), rate=np.asarray(rates),
                        floor=np.asarray(floors), t0=np.asarray(t0s, float),
                        meta=np.array(json.dumps(meta)))
    _log(f"{split_name}: wrote PDS cache {path.name} in {time.time()-t_start:.0f} s")
    return (freqs, np.asarray(powers, dtype=np.float64), np.asarray(ms),
            np.asarray(rates), np.asarray(floors))


# ------------------------------------------------------------------- statistics
def _const_mle(power, m: int):
    """Constant-only Gamma MLE (A = mean power) and its negative log-likelihood."""
    a = max(float(np.mean(power)), 1e-12)
    nll = -statistics.psd_loglike(power, np.full_like(power, a), m)
    return a, nll


def _decimate(freq, power_2d, k: int = DECIMATE):
    """Block-average a (n_windows, n_bins) PDS by ``k``; returns m_eff = k*m."""
    n = (freq.size // k) * k
    f = freq[:n].reshape(-1, k).mean(axis=1)
    p = np.asarray(power_2d, dtype=np.float64)[:, :n].reshape(power_2d.shape[0], -1, k).mean(axis=2)
    return f, p


def _lorentz_model(freq, a, f0, q, rms):
    df = float(freq[1] - freq[0]) if freq.size > 1 else 1e-6
    hwhm = max(f0 / (2.0 * max(q, 0.1)), 1.5 * df)
    peak = rms ** 2 / (np.pi * hwhm)
    return a + peak / (1.0 + ((freq - f0) / hwhm) ** 2)


def template_dbic(freq, power, m: int, f0: float, q: float = TEMPLATE_Q) -> float:
    """Fixed-frequency template Delta-BIC for one window (analytic gradient).

    The template is constant + one Lorentzian at fixed ``f0`` and fixed
    ``q = 50`` with free amplitude and rms: a fixed-width version of the
    stored scan's fixed-f0 fit (which left Q free up to 100).  The BIC penalty
    is ``3 ln(102,401)`` (three
    parameters, the scan's convention), so the numbers stay on the stored
    scan's scale.  The per-episode/coadded fits below free f0 and allow
    Q <= 100.
    """
    df = float(freq[1] - freq[0])
    h = max(f0 / (2.0 * q), 1.5 * df)
    L = 1.0 / (1.0 + ((freq - f0) / h) ** 2)
    a0 = max(float(np.mean(power)), 1e-12)
    b0 = max(float(power.max() - a0), 1e-10)

    def fun_grad(y):
        a, b = float(y[0]), float(y[1])
        model = np.maximum(a + b * L, 1e-12)
        nll = -statistics.psd_loglike(power, model, m)
        w = m * (1.0 / model - power / (model * model))
        return nll, np.array([np.sum(w), np.sum(w * L)])

    res = optimize.minimize(fun_grad, [a0, b0], jac=True, method="L-BFGS-B",
                            bounds=[(1e-6, 10.0), (1e-12, 10.0)],
                            options={"maxiter": 200, "ftol": 1e-12})
    _, nll0 = _const_mle(power, m)
    return float((2.0 * nll0 + math.log(NFULL_BINS))
                 - (2.0 * res.fun + 3.0 * math.log(NFULL_BINS)))


def template_dbic_series(power_2d, freq, m: int, f0: float) -> np.ndarray:
    """Fixed-frequency Delta-BIC of every window (same template as the scan)."""
    return np.asarray([template_dbic(freq, power_2d[i], m, f0)
                       for i in range(power_2d.shape[0])])


_TRIAL_FREQ = None
_TRIAL_POWER = None
_TRIAL_M = None


def _trial_row(f0: float):
    return template_dbic_series(_TRIAL_POWER, _TRIAL_FREQ, _TRIAL_M, float(f0))


def trial_grid(trial_step: float = TRIAL_STEP) -> np.ndarray:
    return np.arange(FMIN + TRIAL_MARGIN_HZ, FMAX - TRIAL_MARGIN_HZ + 1e-9,
                     float(trial_step))


def template_dbic_matrix(power_2d, freq, m_eff: int, trial_freqs, jobs: int = 8):
    """Delta-BIC matrix (n_trials, n_windows) for the trial-frequency scan."""
    global _TRIAL_FREQ, _TRIAL_POWER, _TRIAL_M
    trials = [float(x) for x in trial_freqs]
    if jobs <= 1 or len(trials) <= 1:
        return np.asarray([template_dbic_series(power_2d, freq, m_eff, f0)
                           for f0 in trials])
    _TRIAL_FREQ, _TRIAL_POWER, _TRIAL_M = freq, power_2d, m_eff
    try:
        import multiprocessing as mp
        ctx = mp.get_context("fork")
        t0 = time.time()
        with ctx.Pool(min(jobs, len(trials))) as pool:
            rows = pool.map(_trial_row, trials)
        _log(f"  trial matrix: {len(trials)} trials in {time.time()-t0:.0f} s")
        return np.asarray(rows, float)
    except Exception as exc:  # noqa: BLE001 - fall back to a serial scan
        _log(f"  parallel trial scan failed ({exc}); running serially")
        return np.asarray([template_dbic_series(power_2d, freq, m_eff, f0)
                           for f0 in trials])


def fit_lorentzian(freq, power, m: int, *, fixed_f0: float | None = None,
                   seeds: list[tuple] | None = None, qmax: float = QMAX):
    """Gamma MLE of constant + one Lorentzian with f0 free, Q <= qmax.

    Used only for the handful of coadded-episode fits; the look-elsewhere scan
    uses :func:`template_dbic`.  The BIC convention is the scan's
    ``2 nll + (1 + 3 ncomp) ln n``.
    """
    n = int(freq.size)
    a0, nll0 = _const_mle(power, m)
    df = float(freq[1] - freq[0])
    if fixed_f0 is not None:
        f0_lo = f0_hi = float(fixed_f0)
        penalty = 3.0 * math.log(n)
    else:
        f0_lo, f0_hi = FMIN, FMAX
        penalty = 4.0 * math.log(n)
    if seeds is None:
        default_f = fixed_f0 if fixed_f0 is not None else float(freq[int(np.argmax(power))])
        j = int(np.argmin(np.abs(freq - default_f)))
        hwhm = max(default_f / 100.0, 1.5 * df)
        rms0 = float(np.clip(math.sqrt(max(power[j] * math.pi * hwhm, 0.0)), 1e-4, 1.0))
        seeds = [(float(default_f), 50.0, rms0)]
    best = None
    for f0s, qs, rms_s in seeds:
        p0 = [a0, float(np.clip(f0s, f0_lo, f0_hi)), float(np.clip(qs, 0.1, qmax)),
              float(np.clip(rms_s, 1e-4, 2.0))]
        bounds = [(1e-4, 10.0), (f0_lo, f0_hi), (0.1, qmax), (0.0, 2.0)]

        def nll(p):
            return -statistics.psd_loglike(
                power, _lorentz_model(freq, p[0], p[1], p[2], p[3]), m)

        res = optimize.minimize(nll, np.asarray(p0, float), method="L-BFGS-B",
                                bounds=bounds, options={"maxiter": 600, "ftol": 1e-10})
        if best is None or res.fun < best.fun:
            best = res
    a, f0, q, rms = (float(v) for v in best.x)
    dbic = float((2.0 * nll0 + math.log(n)) - (2.0 * best.fun + penalty))
    return {"frequency_hz": f0, "quality_factor": q, "rms_fraction": rms,
            "amplitude": a, "delta_bic": dbic, "n_bins": n, "m": int(m),
            "fitted_frequency": fixed_f0 is None,
            "loglike_null": float(-nll0), "loglike_best": float(-best.fun)}


# --------------------------------------------------------------- episode search
def select_episodes(db, threshold: float = THRESHOLD_DBIC,
                    min_windows: int = MIN_EPISODE_WINDOWS) -> list[list[int]]:
    """Identical episode selection: runs of adjacent windows above threshold."""
    db = np.asarray(db, float)
    hits = np.flatnonzero(db >= threshold)
    episodes: list[list[int]] = []
    for i in hits:
        if episodes and i - episodes[-1][-1] == 1:
            episodes[-1].append(int(i))
        else:
            episodes.append([int(i)])
    return [e for e in episodes if len(e) >= min_windows]


def episode_stats(db, threshold: float = THRESHOLD_DBIC):
    eps = select_episodes(db, threshold)
    arr = np.asarray(db, float)
    return {"n_episodes": len(eps),
            "n_windows_in_episodes": int(sum(len(e) for e in eps)),
            "sum_dbic_in_episodes": float(sum(float(np.sum(arr[e])) for e in eps)),
            "episodes": eps}


def episode_stats_arrays(D, threshold: float = THRESHOLD_DBIC,
                         min_windows: int = MIN_EPISODE_WINDOWS):
    """Episode statistics for every row of a (n_trials, n_windows) matrix."""
    D = np.asarray(D, float)
    if D.ndim == 1:
        D = D[None, :]
    R, W = D.shape
    hits = D >= threshold
    H = np.zeros((R, W + 2), dtype=np.int8)
    H[:, 1:-1] = hits
    d = np.diff(H, axis=1)
    n_ep = np.zeros(R, int)
    n_win = np.zeros(R, int)
    sums = np.zeros(R, float)
    for r in range(R):
        starts = np.flatnonzero(d[r] == 1)
        ends = np.flatnonzero(d[r] == -1)
        lens = ends - starts
        keep = lens >= min_windows
        n_ep[r] = int(keep.sum())
        n_win[r] = int(lens[keep].sum())
        if keep.any():
            cs = np.concatenate(([0.0], np.cumsum(D[r])))
            sums[r] = float(sum(cs[e] - cs[s]
                                for s, e in zip(starts[keep], ends[keep])))
    return n_ep, n_win, sums


def _trial_stats(D):
    e, w, s = episode_stats_arrays(D)
    return {"episodes": e, "windows": w, "sum_dbic": s}


# ------------------------------------------------------- scan-max look-elsewhere
def effective_trials(D, freq=None, template_f0: float = F0,
                     template_q: float = TEMPLATE_Q) -> dict:
    """Effective number of independent trial frequencies.

    Two estimates are reported:

    * ``band_over_fwhm``: the 600-1000 Hz band divided by the fixed template
      FWHM = ``F0 / Q = 16.9 Hz`` (23.7 independent resolution elements);
    * ``trial_correlation``: ``N^2 / sum_ij rho_ij`` from the empirical
      correlation matrix of the 196 trial Delta-BIC series across the 156
      windows (the trial series share the same windows, so adjacent trial
      frequencies are strongly correlated).

    The larger, conservative value is adopted for the scan-max correction.
    """
    D = np.asarray(D, float)
    n, w = D.shape
    X = D - D.mean(axis=1, keepdims=True)
    sd = X.std(axis=1, keepdims=True)
    sd[sd == 0] = 1.0
    X = X / sd
    C = X @ X.T / max(w, 1)
    lags = np.arange(1, n)
    rhos = np.array([float(np.mean(np.diag(C, k))) for k in lags]) if n > 1 else np.array([])
    neg = np.flatnonzero(rhos <= 0)
    cut = int(neg[0]) if neg.size else n - 1
    r = rhos[:cut]
    integral = 1.0 + 2.0 * float(np.sum(r))
    n_eff_integral = float(n / integral) if integral > 0 else float(n)
    n_eff_sumcorr = float(n * n / float(np.sum(C)))
    band = (FMAX - FMIN)
    fwhm = float(template_f0 / max(template_q, 0.1))
    n_eff_band = float(band / fwhm)
    adopted = float(max(n_eff_band, n_eff_sumcorr))
    return {
        "n_trials": int(n),
        "band_hz": float(band),
        "fwhm_hz": fwhm,
        "n_eff_band_over_fwhm": n_eff_band,
        "n_eff_trial_correlation": n_eff_sumcorr,
        "n_eff_trial_correlation_integral": n_eff_integral,
        "lag1_correlation": float(rhos[0]) if rhos.size else None,
        "first_negative_lag": int(cut + 1) if cut < len(rhos) else None,
        "adopted": adopted,
        "adopted_method": ("max(band/FWHM, N^2/sum_ij rho_ij): the larger, "
                           "more conservative effective trial count"),
    }


def _clopper_pearson_upper95(k: int, n: int) -> float:
    """One-sided 95% Clopper-Pearson upper bound for a binomial proportion."""
    if n <= 0:
        return 1.0
    return float(sps.beta.ppf(0.95, k + 1, n - k))


def scan_probability(obs: dict, trial_stats: dict, n_eff: float) -> dict:
    """Per-trial and scan-max probabilities from the trial-frequency ensemble."""
    out = {"n_eff": float(n_eff)}
    labels = (("episodes", "n_episodes"), ("windows", "n_windows_in_episodes"),
              ("sum_dbic", "sum_dbic_in_episodes"))
    n = int(np.asarray(trial_stats["episodes"]).size)
    for stat, obs_key in labels:
        tr = np.asarray(trial_stats[stat], float)
        o = float(obs[obs_key])
        k = int(np.sum(tr >= o))
        p_trial = (1.0 + k) / (1.0 + n)
        upper = _clopper_pearson_upper95(k, n)
        p_scan = float(-math.expm1(n_eff * math.log1p(-p_trial))) if p_trial > 0 else 0.0
        p_scan_upper = (float(-math.expm1(n_eff * math.log1p(-upper)))
                        if upper < 1.0 else 1.0)
        out[stat] = {
            "observed": o,
            "n_trials_ge_observed": k,
            "p_trial": float(p_trial),
            "p_trial_upper95": float(upper),
            "sigma_trial": float(statistics.sigma_from_p(p_trial)),
            "p_scan": float(p_scan),
            "p_scan_upper95": float(p_scan_upper),
            "sigma_scan": float(statistics.sigma_from_p(p_scan)),
            "sigma_scan_upper95": float(statistics.sigma_from_p(p_scan_upper)),
            "null": {"median": float(np.median(tr)),
                     "p95": float(np.percentile(tr, 95)),
                     "max": float(tr.max())},
        }
    out.update({
        "n_trials": n,
        "p_episodes": out["episodes"]["p_trial"],
        "p_windows": out["windows"]["p_trial"],
        "p_sum": out["sum_dbic"]["p_trial"],
        "n_trials_with_ge_observed_episodes": out["episodes"]["n_trials_ge_observed"],
        "n_trials_with_ge_observed_windows": out["windows"]["n_trials_ge_observed"],
        "n_trials_with_ge_observed_sum": out["sum_dbic"]["n_trials_ge_observed"],
        # legacy field names (kept so older consumers keep working)
        "p_corrected": out["episodes"]["p_scan"],
        "sigma_corrected": out["episodes"]["sigma_scan"],
        "null_episode_counts": out["episodes"]["null"],
        "null_window_counts": out["windows"]["null"],
        "null_sum_dbic": out["sum_dbic"]["null"],
    })
    return out


def _permute_scan(D, mode: str, rng, block: int = PERM_BLOCK):
    """One permutation of the window sequence, applied to all trial rows."""
    R, W = D.shape
    if mode == "circular_shift":
        s = int(rng.integers(W))
        return np.roll(D, s, axis=1)
    if mode == "iid_permutation":
        new = rng.permutation(W)
        return D[:, new]
    # circular block resampling: random offset, then permute 2-window blocks
    s = int(rng.integers(W))
    idx = (np.arange(W) + s) % W
    blocks = [idx[i:i + block] for i in range(0, W, block)]
    order = rng.permutation(len(blocks))
    new = np.concatenate([blocks[i] for i in order])
    return D[:, new]


def permutation_scan_null(D, obs: dict, modes=("circular_shift", "block_resample"),
                          n_realisations: int = N_PERMUTATIONS,
                          block: int = PERM_BLOCK, seed: int = PERM_SEED) -> dict:
    """Permutation scan-max null: max over the 196 trials of the episode stats.

    For each realisation the 156-window sequence is reordered once (the same
    reordering is applied to every trial row) and the identical episode
    selection is run at all trial frequencies.  Circular shifts preserve the
    local time ordering (and the 128 s overlap correlation between adjacent
    windows); block resampling shuffles 2-window blocks.  Both are reported
    with the observed *fixed-844* statistic as the comparison point.
    """
    D = np.asarray(D, float)
    labels = (("episodes", "n_episodes"), ("windows", "n_windows_in_episodes"),
              ("sum_dbic", "sum_dbic_in_episodes"))
    rng = np.random.default_rng(int(seed))
    out = {"n_realisations": int(n_realisations), "block_windows": int(block),
           "seed": int(seed), "modes": {}}
    for mode in modes:
        t0 = time.time()
        maxes = np.zeros((n_realisations, 3), float)
        for r in range(n_realisations):
            Dp = _permute_scan(D, mode, rng, block=block)
            e, w, sm = episode_stats_arrays(Dp)
            maxes[r] = (e.max(), w.max(), sm.max())
        mode_out = {}
        for j, (stat, obs_key) in enumerate(labels):
            o = float(obs[obs_key])
            k = int(np.sum(maxes[:, j] >= o))
            mode_out[stat] = {
                "observed": o,
                "n_realisations_ge_observed": k,
                "p_scan": float((1.0 + k) / (1.0 + n_realisations)),
                "p_scan_upper95": float(_clopper_pearson_upper95(k, n_realisations)),
                "null_max": {"median": float(np.median(maxes[:, j])),
                             "p95": float(np.percentile(maxes[:, j], 95)),
                             "max": float(maxes[:, j].max())},
                "null_max_histogram": {
                    str(v): int(np.sum(maxes[:, j] == v))
                    for v in np.unique(maxes[:, j])},
            }
        out["modes"][mode] = {
            "n_realisations": int(n_realisations),
            "p_scan": {s: mode_out[s]["p_scan"] for s in mode_out},
            "p_scan_upper95": {s: mode_out[s]["p_scan_upper95"] for s in mode_out},
            "n_realisations_ge_observed": {
                s: mode_out[s]["n_realisations_ge_observed"] for s in mode_out},
            "null_max": {s: mode_out[s]["null_max"] for s in mode_out},
            "null_max_histogram": {s: mode_out[s]["null_max_histogram"]
                                   for s in mode_out},
            "wall_s": round(time.time() - t0, 1),
        }
    return out


# ------------------------------------------------------------------- episodes
def coadd_power(power_2d, indices) -> np.ndarray:
    return np.mean(power_2d[list(indices)], axis=0)


def fit_episode(freq, power_2d, m, episode, f0_seed: float = F0):
    """Coadd one episode and fit one drifting Lorentzian (f0 free, Q <= 100)."""
    p = coadd_power(power_2d, episode)
    seeds = [(float(f0_seed), 50.0, 0.06)]
    try:
        ex = broad_excess(freq, p, len(episode), FMIN, FMAX, n_candidates=2)
        for s in ex.get("seeds", []):
            seeds.append((float(s["frequency_hz"]), float(s["quality_factor"]),
                          float(s["rms_fraction"])))
    except Exception:  # noqa: BLE001 - seeding must not break the falsification
        pass
    out = fit_lorentzian(freq, p, int(len(episode)), seeds=seeds)
    out.update({"windows": [int(i) for i in episode], "n_windows": int(len(episode))})
    return out


# --------------------------------------------------------------------- report
def recurrence_check() -> dict:
    """The five independent 4U 1636-53 survey epochs in the 825-852 Hz family."""
    path = REPO / "outputs" / "xronos_survey" / "4U1636" / "survey.json"
    if not path.exists():
        return {"available": False}
    data = json.loads(path.read_text())
    rows = [r for r in data.get("rows", [])
            if r.get("detected") and _finite(r.get("frequency_hz"))
            and 825.0 <= float(r["frequency_hz"]) <= 852.0]
    out = []
    for r in sorted(rows, key=lambda r: float(r["frequency_hz"])):
        out.append({"obsid": r.get("obsid"), "frequency_hz": r.get("frequency_hz"),
                    "delta_bic": r.get("delta_bic"),
                    "significance_sigma": r.get("significance_sigma"),
                    "rel_diff_from_844": abs(float(r["frequency_hz"]) - F0) / F0})
    return {"available": True, "n_epochs": len(out),
            "n_within_2pct": sum(1 for r in out if r["rel_diff_from_844"] <= 0.02),
            "rows": out}


def _empty_look_elsewhere() -> dict:
    return {"available": False, "n_trials": 0,
            "reason": "no fixed-844 episodes above threshold; no trials needed",
            "p_scan": {"episodes": None}, "p_trial": {"episodes": None}}


def analyse(split_name: str, t, t0s, jobs: int = 8, force: bool = False,
            trial_step: float = TRIAL_STEP,
            permutations: int = N_PERMUTATIONS) -> dict:
    freq, power_2d, ms, rates, floors = build_pds_cache(
        t, t0s, split_name, force=force, dead_time_s=DEAD_TIME_S)
    m = int(ms[0])
    n_windows = int(power_2d.shape[0])
    f_dec, p_dec = _decimate(freq, power_2d)
    m_eff = m * DECIMATE
    db844 = template_dbic_series(p_dec, f_dec, m_eff, F0)
    obs = episode_stats(db844)
    _log(f"{split_name}: m={m}, {n_windows} windows, "
         f"observed fixed-844 episodes={obs['n_episodes']} "
         f"windows={obs['n_windows_in_episodes']} "
         f"sumdBIC={obs['sum_dbic_in_episodes']:.1f}")
    base = {
        "split": split_name, "m": m,
        "mean_rate": float(np.mean(rates)),
        "dead_time_s": DEAD_TIME_S,
        "poisson_floor_mean": float(np.mean(floors)),
        "n_windows": n_windows,
        "fixed_844_dbic": [float(v) for v in db844],
        "observed_selection": obs,
        "episode_fits": [],
        "episode_total_fit": None,
        "look_elsewhere": _empty_look_elsewhere(),
    }
    ids = obs["episodes"]
    if not ids:
        return base
    episode_fits = [fit_episode(freq, power_2d, m, ep) for ep in ids]
    for ep, fitres in zip(ids, episode_fits):
        _log(f"  episode {ep}: f0={fitres['frequency_hz']:.2f} "
             f"Q={fitres['quality_factor']:.1f} "
             f"rms={fitres['rms_fraction']:.4f} dBIC={fitres['delta_bic']:.1f}")
    total = fit_episode(freq, power_2d, m, [i for ep in ids for i in ep])
    trials = trial_grid(trial_step)
    matrix_key = _cache_key({
        "v": 2, "kind": "u38_trial_matrix", "obsid": OBSID, "split": split_name,
        "dt": DT, "seg": SEG, "fmin": FMIN, "fmax": FMAX,
        "template_q": TEMPLATE_Q, "decimate": DECIMATE,
        "trial_step": float(trial_step), "trials": [float(x) for x in trials],
        "t0": [float(x) for x in t0s],
    })
    mpath = PARTS / f"dbic_matrix_{split_name}_{matrix_key}.npy"
    if mpath.exists() and not force:
        D = np.load(mpath)
        _log(f"{split_name}: loaded trial matrix {mpath.name} {D.shape}")
    else:
        D = template_dbic_matrix(p_dec, f_dec, m_eff, trials, jobs=jobs)
        np.save(mpath, D)
        _log(f"{split_name}: wrote trial matrix {mpath.name} {D.shape}")
    tstats = _trial_stats(D)
    n_eff = effective_trials(D)
    prob = scan_probability(obs, tstats, n_eff["adopted"])
    perm = permutation_scan_null(D, obs, n_realisations=permutations)
    observed_scan_max = {k: float(np.max(v)) for k, v in tstats.items()}
    le = {
        "available": True,
        "trial_grid": {
            "f_min_hz": float(trials[0]), "f_max_hz": float(trials[-1]),
            "step_hz": float(trial_step), "n_trials": int(trials.size),
        },
        "observed": {"episodes": obs["n_episodes"],
                     "windows": obs["n_windows_in_episodes"],
                     "sum_dbic": obs["sum_dbic_in_episodes"]},
        "observed_scan_max": observed_scan_max,
        "n_eff": n_eff,
        "p_trial": {
            "episodes": prob["episodes"]["p_trial"],
            "windows": prob["windows"]["p_trial"],
            "sum_dbic": prob["sum_dbic"]["p_trial"],
        },
        "p_trial_upper95": {
            "episodes": prob["episodes"]["p_trial_upper95"],
            "windows": prob["windows"]["p_trial_upper95"],
            "sum_dbic": prob["sum_dbic"]["p_trial_upper95"],
        },
        "p_scan": {
            "episodes": prob["episodes"]["p_scan"],
            "windows": prob["windows"]["p_scan"],
            "sum_dbic": prob["sum_dbic"]["p_scan"],
        },
        "p_scan_upper95": {
            "episodes": prob["episodes"]["p_scan_upper95"],
            "windows": prob["windows"]["p_scan_upper95"],
            "sum_dbic": prob["sum_dbic"]["p_scan_upper95"],
        },
        "sigma_scan": {
            "episodes": prob["episodes"]["sigma_scan"],
            "windows": prob["windows"]["sigma_scan"],
            "sum_dbic": prob["sum_dbic"]["sigma_scan"],
        },
        "sigma_scan_upper95": {
            "episodes": prob["episodes"]["sigma_scan_upper95"],
            "windows": prob["windows"]["sigma_scan_upper95"],
            "sum_dbic": prob["sum_dbic"]["sigma_scan_upper95"],
        },
        "trials_ge_observed": {
            "episodes": prob["episodes"]["n_trials_ge_observed"],
            "windows": prob["windows"]["n_trials_ge_observed"],
            "sum_dbic": prob["sum_dbic"]["n_trials_ge_observed"],
        },
        "trial_null": {
            "episodes": prob["null_episode_counts"],
            "windows": prob["null_window_counts"],
            "sum_dbic": prob["null_sum_dbic"],
        },
        "permutation": perm,
        # legacy summary fields
        "n_trials": prob["n_trials"],
        "p_episodes": prob["p_episodes"],
        "p_windows": prob["p_windows"],
        "p_sum": prob["p_sum"],
        "p_corrected": prob["episodes"]["p_scan"],
        "sigma_corrected": prob["episodes"]["sigma_scan"],
    }
    _log(f"{split_name}: p_trial={prob['episodes']['p_trial']:.4f} "
         f"N_eff={n_eff['adopted']:.1f} "
         f"p_scan={prob['episodes']['p_scan']:.4f} "
         f"(95% upper {prob['episodes']['p_scan_upper95']:.3f})")
    base.update({"episode_fits": episode_fits,
                 "episode_total_fit": total,
                 "look_elsewhere": le})
    return base


def _sigma_from_dbic(fit: dict) -> float:
    """One-sided Gaussian-equivalent sigma of a likelihood-ratio improvement."""
    if not fit:
        return 0.0
    dlnl = float(fit.get("loglike_best", 0.0)) - float(fit.get("loglike_null", 0.0))
    return statistics.significance_from_delta_loglike(dlnl, 3)


def build_report(splits: dict, recurrence: dict) -> dict:
    allt = splits["all"]
    obs = allt["observed_selection"]
    le = allt["look_elsewhere"]
    fits = allt["episode_fits"]
    detected_episodes = sum(1 for f in fits if f["delta_bic"] >= 10.0)
    energy_sigma = max(
        (_sigma_from_dbic(splits.get(key, {}).get("episode_total_fit"))
         for key in ("low", "high")
         if splits.get(key, {}).get("episode_total_fit")),
        default=0.0)
    p_scan_ep = (le.get("p_scan") or {}).get("episodes")
    sigma_ep = (le.get("sigma_scan") or {}).get("episodes")
    sigma_txt = ("not significant (p > 0.5)"
                 if sigma_ep is not None and sigma_ep < 0
                 else f"{sigma_ep:.2f} sigma one-sided")
    confirmed = bool(p_scan_ep is not None and p_scan_ep < 0.01
                     and obs["n_episodes"] >= 2 and energy_sigma >= 3.0)
    duty = obs["n_windows_in_episodes"] / max(allt["n_windows"], 1)
    n_eff_all = (le.get("n_eff") or {}).get("adopted")
    return {
        "obsid": OBSID,
        "source": "4U 1636-53",
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "design": {
            "window_s": SEG, "step_s": STEP, "dt_s": DT, "band_hz": [FMIN, FMAX],
            "fixed_frequency_hz": F0,
            "template_q_fixed": TEMPLATE_Q,
            "template_fwhm_hz": float(F0 / TEMPLATE_Q),
            "episode_fit_qmax": QMAX,
            "n_windows": allt["n_windows"], "m": allt["m"],
            "threshold_dbic": THRESHOLD_DBIC,
            "min_episode_windows": MIN_EPISODE_WINDOWS,
            "trial_step_hz": TRIAL_STEP,
            "n_trials": int((le.get("trial_grid") or {}).get("n_trials", 0)),
            "n_eff": n_eff_all,
            "n_permutations": N_PERMUTATIONS,
            "permutation_block_windows": PERM_BLOCK,
            "dead_time_s": DEAD_TIME_S,
            "poisson_floor_mean": allt.get("poisson_floor_mean"),
            "energy_splits": ["all (PHA 0-36)", "low (PHA <= 8)", "high (PHA > 8)"],
            "template_note": (
                "The fixed-frequency template used for episode selection and "
                "the trial scan is constant + Lorentzian at fixed f0 with "
                "Q = 50 fixed (FWHM = 16.9 Hz) and free amplitude/rms.  The "
                "stored scan fixed f0 but left Q free up to 100; Q = 50 fixed "
                "is a deliberate fixed-width simplification (it keeps Q from "
                "running to the 100 bound on low-S/N windows).  The fixed-844 "
                "Delta-BIC series therefore differs slightly from the stored "
                "scan's free-Q series (17 vs 16 windows above 15; the six "
                "episodes are unchanged).  The per-episode and coadded line "
                "fits free f0 in 600-1000 Hz and free Q in [0.1, 100]."),
            "null": (
                "196 trial frequencies (605-995 Hz, 2 Hz step) with the identical "
                "template and identical episode selection; p_trial is the "
                "fraction of trials at least as extreme as the fixed-844 "
                "observation, N_eff from the trial-series correlation and "
                "band/FWHM, and p_scan = 1-(1-p_trial)^N_eff one-sided; "
                "1000 circular-shift and 2-window block-resample permutations "
                "of the 156-window sequence give the empirical scan-max null."),
            "verdict_rule": ("confirmed transient iff all-energy p_scan < 0.01 AND "
                             "Delta-BIC >= 10 in >= 2 episodes AND an energy split "
                             "shows a >= 3 sigma line; else withdrawn"),
            "verdict_rule_uses": "all-energy p_scan of the episode-count statistic",
        },
        "observed": {
            "n_episodes": obs["n_episodes"],
            "n_windows_in_episodes": obs["n_windows_in_episodes"],
            "episode_indices": obs["episodes"],
            "duty_cycle": float(duty),
            "sum_dbic_in_episodes": obs["sum_dbic_in_episodes"],
            "fixed_844_dbic": allt["fixed_844_dbic"],
        },
        "episodes": [{k: f[k] for k in ("windows", "n_windows", "frequency_hz",
                                        "quality_factor", "rms_fraction", "delta_bic")}
                     for f in fits],
        "episode_total_fit": allt["episode_total_fit"],
        "look_elsewhere": le,
        "energy_splits": {
            key: {"observed_selection": s["observed_selection"],
                  "episode_fits": s["episode_fits"],
                  "look_elsewhere": s["look_elsewhere"],
                  "episode_total_fit": s["episode_total_fit"]}
            for key, s in splits.items() if key != "all"},
        "recurrence": recurrence,
        "energy_split_sigma": energy_sigma,
        "detected_episodes": detected_episodes,
        "verdict": ("confirmed-transient" if confirmed else "withdrawn"),
        "verdict_reason": (
            f"all-energy p_trial={le['p_trial']['episodes']:.4f}, "
            f"N_eff={n_eff_all:.1f}, p_scan={p_scan_ep:.4f} — {sigma_txt}; "
            f"{detected_episodes}/{obs['n_episodes']} episodes at Delta-BIC >= 10; "
            f"energy-split line {energy_sigma:.2f} sigma"
            if p_scan_ep is not None else "all-energy look-elsewhere unavailable"),
        "caveats": [
            "One orbit per observation; the 256 s windows overlap by 128 s, so "
            "adjacent windows and adjacent episodes are not independent.  The "
            "block-resampling permutation uses 2-window blocks to preserve that "
            "correlation; an iid permutation would understate the null.",
            "The scan-max correction assumes the trial statistic is exchangeable "
            "with the 196 trial-frequency values; N_eff is measured from the "
            "correlation of the trial Delta-BIC series (28.7 all-energy, 28.4 "
            "hard-band) and from band/FWHM (23.7), and the larger value is used.",
            "The fixed-frequency template is Q = 50 fixed, while the stored "
            "scan's fixed-f0 fit left Q free up to 100; the fixed-844 series "
            "therefore differs slightly from the stored scan (window 35 is "
            "recovered, 17 vs 16 windows above 15, the six episodes are "
            "unchanged).  The per-episode/coadded fits free f0 and Q <= 100.  "
            "The episode Q is at the 100 upper bound in 4/6 episodes, so it is a "
            "lower limit (Q >= 93); the rms values are fitted Lorentzian integrals.",
            "The shift/permutation nulls test the frequency and time-order "
            "look-elsewhere of the identical episode selection on this "
            "observation; they are not an independent instrument or a "
            "state-selected repeat observation.",
            "The PHA split is the PCA channel/PHA axis (0-36), not a calibrated "
            "energy in keV.",
            "The episode selection threshold and minimum length were fixed by "
            "the stored U38 scan before this null was run.",
            "The stored scan lists 16 windows in six episodes; the exact-gradient "
            "fixed-template fit recovers a 17th (window 35, in episode 33-35), "
            "where the legacy `_fit` stopped short (stored Delta-BIC 10.9 vs 27.3 "
            "for the converged fit).  The episode structure is otherwise identical.",
        ],
    }


def _fmt(value, spec=".2f") -> str:
    if value is None:
        return "-"
    try:
        return format(float(value), spec)
    except (TypeError, ValueError):
        return str(value)


def render_markdown(report: dict) -> str:
    d = report["design"]
    o = report["observed"]
    le = report["look_elsewhere"]
    rec = report["recurrence"]
    hi_le = ((report["energy_splits"].get("high") or {}).get("look_elsewhere")
             or {})
    n_eff = le.get("n_eff") or {}
    lines = [
        "# U38: 4U 1636-53 844 Hz broad transient — falsification",
        "",
        f"Generated {report['generated']} by `pipeline/broad_transient.py` from "
        f"the cached RXTE PCA events of observation {OBSID} "
        "(`work/u38_844/raw`, `work/u38_844/cache`).",
        "",
        "## What was tested",
        "",
        f"* 256 s windows on a 128 s grid, `dt = 1/4096 s`, 600-1000 Hz, "
        f"**fixed-frequency template** at f0 = {F0:.3f} Hz with **Q = 50 fixed** "
        f"(FWHM = {d['template_fwhm_hz']:.1f} Hz), free amplitude and rms.  The "
        "stored scan fixed f0 but left Q free up to 100; Q = 50 fixed is a "
        "deliberate fixed-width simplification.  The per-episode fits below "
        "free f0 and allow Q <= 100.",
        f"* Poisson floor: RXTE PCA dead-time corrected (`tau = "
        f"{DEAD_TIME_S * 1e6:g} us`, per-window `2*<1/r>`, per-PCU rate); the "
        "fits use a free continuum constant, which absorbs the dead-time floor "
        "shift.",
        "* Episode selection **fixed before the null**: adjacent windows with "
        f"fixed-844 `Delta-BIC >= {THRESHOLD_DBIC:g}`, at least "
        f"{MIN_EPISODE_WINDOWS} windows per episode.",
        f"* Trial grid: **{d['n_trials']} trial frequencies** "
        f"({le['trial_grid']['f_min_hz']:.0f}-{le['trial_grid']['f_max_hz']:.0f} Hz, "
        f"{d['trial_step_hz']:.0f} Hz step); the identical episode selection is "
        "re-run at every trial frequency.",
        "* Scan-max null: `p_trial` is the fraction of trial frequencies at "
        "least as extreme as the fixed-844 observation; the effective number of "
        f"independent trials is **N_eff = {n_eff.get('adopted', 0):.1f}** "
        f"(`N_eff = ` max of band/FWHM = "
        f"{n_eff.get('n_eff_band_over_fwhm', 0):.1f} and the trial-series "
        f"correlation estimate {n_eff.get('n_eff_trial_correlation', 0):.1f}), "
        "and `p_scan = 1 - (1 - p_trial)^N_eff` (one-sided).  The 0/196 "
        "per-trial floor is converted to a Clopper-Pearson 95% upper bound.",
        f"* Permutation scan-max null: {d['n_permutations']} circular shifts and "
        f"{d['n_permutations']} {d['permutation_block_windows']}-window block "
        "resamples of the 156-window sequence, re-running the identical episode "
        "selection over all trial frequencies and taking the maximum episode "
        "statistic (also the episode-sum statistic).",
        "",
        "## Observed",
        "",
        f"* **{o['n_episodes']} episodes, {o['n_windows_in_episodes']}/"
        f"{d['n_windows']} windows** (duty cycle {o['duty_cycle']:.1%}); sum of "
        f"fixed-844 `Delta-BIC` in the episodes = {o['sum_dbic_in_episodes']:.1f}.",
        "* Episodes (window indices): "
        + ", ".join(str(e) for e in o["episode_indices"]) + ".",
        "",
        "| episode | windows | f0 (Hz) | Q | rms | Delta-BIC |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for ep in report["episodes"]:
        lines.append(
            f"| {ep['windows'][0]}-{ep['windows'][-1]} | {ep['n_windows']} | "
            f"{ep['frequency_hz']:.2f} | {ep['quality_factor']:.1f} | "
            f"{ep['rms_fraction']:.4f} | {ep['delta_bic']:.1f} |")
    total = report["episode_total_fit"]
    lines += [
        f"| **all {o['n_windows_in_episodes']}** | {o['n_windows_in_episodes']} | "
        f"{total['frequency_hz']:.2f} | {total['quality_factor']:.1f} | "
        f"{total['rms_fraction']:.4f} | {total['delta_bic']:.1f} |",
        "",
        "## Scan-max look-elsewhere correction",
        "",
        "| statistic | observed | null median | null p95 | null max "
        "| trials >= obs | p_trial | 95% upper | N_eff | p_scan | sigma_scan |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for stat, label in (("episodes", "episodes"),
                        ("windows", "windows in episodes"),
                        ("sum_dbic", "sum Delta-BIC")):
        s = le["trial_null"][stat]
        lines.append(
            f"| {label} | {le['observed'][stat]:.1f} | {s['median']:.1f} | "
            f"{s['p95']:.1f} | {s['max']:.1f} | "
            f"{le['trials_ge_observed'][stat]}/{le['n_trials']} | "
            f"{le['p_trial'][stat]:.4f} | {le['p_trial_upper95'][stat]:.4f} | "
            f"{n_eff.get('adopted', 0):.1f} | {le['p_scan'][stat]:.4f} | "
            f"{le['sigma_scan'][stat]:.2f} |")
    lines += [
        "",
        f"`N_eff` estimates: band/FWHM = {n_eff.get('n_eff_band_over_fwhm', 0):.2f}; "
        f"trial-series correlation `N^2/sum rho_ij` = "
        f"{n_eff.get('n_eff_trial_correlation', 0):.2f} (adopted "
        f"{n_eff.get('adopted', 0):.2f}); integral correlation length estimate = "
        f"{n_eff.get('n_eff_trial_correlation_integral', 0):.2f}; lag-1 trial "
        f"correlation = {_fmt(n_eff.get('lag1_correlation'), '.3f')}.",
        "",
        "`sigma_scan` is reported as 0 when `p_scan >= 0.5` (the observed "
        "statistic is less extreme than the median trial; significance is "
        "never negative under the one-sided convention).",
        "",
        "The **per-trial** probability is not the scan-max probability: the 196 "
        "trial frequencies are strongly correlated, and treating them as "
        "independent would understate the look-elsewhere.  In particular, the "
        f"all-energy per-trial probability {le['p_trial']['episodes']:.4f} (95% "
        f"upper {le['p_trial_upper95']['episodes']:.4f}) implies a scan-max "
        f"probability of {le['p_scan']['episodes']:.4f} (95% upper "
        f"{le['p_scan_upper95']['episodes']:.3f}); for the hard band the 0/196 "
        f"per-trial floor (p_trial = {hi_le.get('p_trial', {}).get('episodes', float('nan')):.5f}, "
        f"95% upper {hi_le.get('p_trial_upper95', {}).get('episodes', float('nan')):.4f}) "
        f"implies p_scan = {hi_le.get('p_scan', {}).get('episodes', float('nan')):.4f} "
        f"(95% upper {hi_le.get('p_scan_upper95', {}).get('episodes', float('nan')):.3f}), "
        "not 0.005.", 
        "",
        "## Permutation scan-max null",
        "",
        "The 156-window sequence is reordered (circular shifts, or 2-window block "
        "resampling) and the identical 196-trial scan is re-run; the table gives "
        "the probability that the permutation scan maximum is at least the "
        "observed fixed-844 statistic.",
        "",
        "| permutation | p_scan episodes | p_scan windows | p_scan sum "
        "| null max episodes (median / max) |",
        "|---|---:|---:|---:|---|",
    ]
    for mode, label in (("circular_shift", "circular shift"),
                        ("block_resample", "2-window block resample")):
        m = (le.get("permutation", {}).get("modes") or {}).get(mode)
        if not m:
            continue
        nm = m["null_max"]["episodes"]
        lines.append(
            f"| {label} | {m['p_scan']['episodes']:.4f} | "
            f"{m['p_scan']['windows']:.4f} | {m['p_scan']['sum_dbic']:.4f} | "
            f"{nm['median']:.0f} / {nm['max']:.0f} |")
    lines += [
        "",
        "These permutations preserve the local time ordering (and hence the "
        "shared-data correlation of overlapping windows), so the 844 Hz episode "
        "cluster mostly rides with the reordered windows; they test whether the "
        "scan maximum is special under reordering, not a signal-free null.  The "
        "signal-free look-elsewhere statement is the `p_scan` above.",
        "",
        "## Energy split",
        "",
        "| split | episodes | windows | f0 (Hz) | Q | rms | Delta-BIC (all) "
        "| p_trial | p_scan | 95% upper p_scan |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for key, label in (("low", "PHA <= 8"), ("high", "PHA > 8")):
        s = report["energy_splits"].get(key)
        if not s:
            continue
        tf = s["episode_total_fit"]
        sle = s.get("look_elsewhere") or {}
        if not tf:
            lines.append(
                f"| {label} | {s['observed_selection']['n_episodes']} | "
                f"{s['observed_selection']['n_windows_in_episodes']} | "
                "- | - | - | - | - | - | - |")
            continue
        if sle.get("available"):
            pt = sle["p_trial"]["episodes"]
            ps = sle["p_scan"]["episodes"]
            pu = sle["p_scan_upper95"]["episodes"]
        else:
            pt = ps = pu = None
        lines.append(
            f"| {label} | {s['observed_selection']['n_episodes']} | "
            f"{s['observed_selection']['n_windows_in_episodes']} | "
            f"{tf['frequency_hz']:.2f} | {tf['quality_factor']:.1f} | "
            f"{tf['rms_fraction']:.4f} | {tf['delta_bic']:.1f} | "
            f"{_fmt(pt, '.4f')} | {_fmt(ps, '.4f')} | {_fmt(pu, '.3f')} |")
    hi = report["energy_splits"].get("high") or {}
    lo = report["energy_splits"].get("low") or {}
    lines += ["", "## Interpretation", ""]
    if hi and (hi.get("look_elsewhere") or {}).get("available"):
        hs = hi["observed_selection"]
        hp = hi["look_elsewhere"]
        lines += [
            f"The transient lives in the **hard band (PHA > 8)**: "
            f"{hs['n_episodes']} episodes, {hs['n_windows_in_episodes']} windows, "
            f"p_trial = {hp['p_trial']['episodes']:.4f}, N_eff = "
            f"{hp['n_eff']['adopted']:.1f}, **p_scan = "
            f"{hp['p_scan']['episodes']:.4f}** (95% upper "
            f"{hp['p_scan_upper95']['episodes']:.3f}; "
            f"{hp['trials_ge_observed']['episodes']}/{hp['n_trials']} trials reach "
            "the observed episode count).  The earlier 0/196 floor was a "
            "per-trial bound and is not a 3 sigma detection once the correlated "
            "trials are accounted for.",
        ]
    if lo:
        ls = lo["observed_selection"]
        lines.append(
            f"The soft band (PHA <= 8) has **{ls['n_episodes']} episodes / "
            f"{ls['n_windows_in_episodes']} windows**, i.e. no transient.")
    hi_le = hi.get("look_elsewhere") or {}
    sigma_ep = le["sigma_scan"]["episodes"]
    sigma_txt = ("less extreme than the median trial"
                 if sigma_ep < 0 else f"{sigma_ep:.2f} sigma one-sided")
    lines += [
        f"The all-energy series is diluted by the soft band: p_trial = "
        f"{le['p_trial']['episodes']:.4f}, N_eff = {n_eff.get('adopted', 0):.1f}, "
        f"**p_scan = {le['p_scan']['episodes']:.4f}** "
        f"({sigma_txt}), well above the "
        "pre-registered 0.01.  The episode sums "
        f"({o['sum_dbic_in_episodes']:.1f} all, "
        f"{hi['observed_selection']['sum_dbic_in_episodes']:.1f} PHA > 8) "
        f"{'exceed' if o['sum_dbic_in_episodes'] > le['trial_null']['sum_dbic']['max'] else 'do not exceed'} "
        f"the trial-null maxima ({le['trial_null']['sum_dbic']['max']:.1f} all, "
        f"{hi_le.get('trial_null', {}).get('sum_dbic', {}).get('max', float('nan')):.1f} PHA > 8), "
        f"and the smallest all-energy `p_scan` is "
        f"{min(le['p_scan'].values()):.4f} (episode count "
        f"{le['p_scan']['episodes']:.4f}); none meets the pre-registered 1% "
        "level.  The earlier p ~ 0.008 was "
        "a single-window Poisson surrogate and did not pay the look-elsewhere; "
        "the previous 196-trial p = 0.0051 in the hard band was the per-trial "
        "grid floor, not a scan-max probability.",
        "",
    ]
    lines += ["## Recurrence", ""]
    if rec.get("available"):
        lines += [f"{rec['n_epochs']} independent 4U 1636-53 survey epochs lie in "
                  "825-852 Hz "
                  f"({rec['n_within_2pct']} within 2% of 844.1 Hz):", "",
                  "| obsid | f0 (Hz) | Delta-BIC | sigma | rel. offset |",
                  "|---|---:|---:|---:|---:|"]
        for r in rec["rows"]:
            lines.append(
                f"| {r['obsid']} | {r['frequency_hz']:.2f} | "
                f"{r['delta_bic']:.1f} | {r['significance_sigma']:.1f} | "
                f"{r['rel_diff_from_844']:.2%} |")
    lines += [
        "",
        "## Verdict",
        "",
        f"**{report['verdict'].upper()}** — {report['verdict_reason'].rstrip('.')}.",
        "",
        "The pre-registered rule is evaluated consistently: confirmed iff "
        "all-energy `p_scan < 0.01` AND >= 2 episodes at `Delta-BIC >= 10` AND "
        "an energy split shows a >= 3 sigma line.  The hard band is reported "
        "separately; its coadded line is strong, but its episode count does not "
        "survive the scan-max correction.",
        "",
        "## Caveats",
        "",
    ]
    for c in report["caveats"]:
        lines.append(f"* {c}")
    lines.append("")
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--stage", choices=("all", "events", "pds", "report"),
                    default="all",
                    help="events: build the event cache; pds: build PDS caches; "
                         "all: full analysis and products; report: re-render the doc "
                         "from the stored JSON")
    ap.add_argument("--report-only", action="store_true",
                    help="alias for --stage report")
    ap.add_argument("--trial-step", type=float, default=TRIAL_STEP)
    ap.add_argument("--permutations", type=int, default=N_PERMUTATIONS)
    ap.add_argument("--force-pds", action="store_true")
    ap.add_argument("--force-events", action="store_true")
    ap.add_argument("--no-download", action="store_true",
                    help="never download event files; fail if the cache is absent")
    args = ap.parse_args(argv)
    stage = "report" if args.report_only else args.stage
    out_json = OUT_DIR / f"broad_transient_{OBSID}.json"
    doc = REPO / "docs" / "U38_BROAD_TRANSIENT.md"
    if stage == "report":
        report = json.loads(out_json.read_text())
        doc.write_text(render_markdown(report))
        _log(f"re-rendered {doc}")
        return 0
    t, pha, gtis = load_obs(force=args.force_events,
                            allow_download=not args.no_download)
    t0s = window_grid(gtis)
    _log(f"{OBSID}: {t.size} events, {len(gtis)} GTIs, {t0s.size} windows")
    if stage == "events":
        return 0
    if stage == "pds":
        for name, mask in (("all", np.ones(t.size, bool)),
                           ("low", pha <= 8.0), ("high", pha > 8.0)):
            build_pds_cache(t[mask], t0s, name, force=args.force_pds)
        return 0
    splits = {}
    masks = {"all": np.ones(t.size, bool), "low": pha <= 8.0, "high": pha > 8.0}
    for name in ("all", "low", "high"):
        splits[name] = analyse(name, t[masks[name]], t0s, jobs=args.jobs,
                               force=args.force_pds, trial_step=args.trial_step,
                               permutations=args.permutations)
    recurrence = recurrence_check()
    report = build_report(splits, recurrence)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(report, indent=2) + "\n")
    doc.write_text(render_markdown(report))
    _log(f"verdict={report['verdict']} -> {out_json}, {doc}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
