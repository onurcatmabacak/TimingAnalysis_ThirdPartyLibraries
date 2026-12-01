"""Broad-line seeding and fitting for the archival Lorentzian free scan.

The archival scan (:mod:`Tools.archival_timing.run`,
:mod:`pipeline.scan_archival`) seeds a single Lorentzian from the argmax of a
3-bin boxcar-smoothed PDS and derives the rms seed from the *peak* power::

    rms = sqrt(power[argmax] * pi * hwhm)   # run._find_seeds

That is a narrow-line initializer.  A broad line (Q ~ 20-100) adds only a small
fraction to the continuum in any single bin, so a 3-bin smoother is structurally
blind to it: the argmax lands on a one-bin noise spike, the seeded rms is ~30x
too small, and L-BFGS converges to rms -> 0 at the ``-3 ln n`` Delta-BIC floor.

Reproduced evidence (4U 1636-53, 40028-01-09-00, window t0=176765175.87,
256 s, dt=1/4096 s, 600-1000 Hz, n=102400 bins)::

    legacy single seed        Delta-BIC = -34.29   (seed 876.21 Hz, rms 0.0067)
    properly re-seeded        Delta-BIC = +33.96   (844.12 Hz, Q=50, rms 0.0716)
    broad matched-filter seed Delta-BIC = +42.74   (846.88 Hz, Q=51.7, rms 0.0748)

This module implements a multi-scale matched filter for broad excesses and a
multi-start fit:

1. :func:`continuum` - smooth, line-insensitive continuum from block means plus
   an iteratively clipped polynomial in log f.  Block means are unbiased for a
   Gamma periodogram; clipping removes line-contaminated blocks.
2. :func:`broad_excess` - convolves ``power - continuum`` with unit-area
   Lorentzian kernels for a log grid of widths, normalises by the Gamma/Poisson
   noise of the kernel average (``sqrt(df / (2 pi h m)) * continuum``), and
   keeps every scale whose maximum exceeds an approximate look-elsewhere
   threshold ``sqrt(2 ln N_eff) + margin``.  For each candidate it returns the
   half-maximum region of the matched-filtered excess: its weighted *centroid*
   seeds f0, its half-max span minus the kernel width seeds Q, and the
   *integrated excess over the line window* (with a local continuum) seeds the
   rms.  This is the opposite of the peak-height seed: a broad low-contrast
   line is recovered by averaging thousands of bins, not by looking at one bin.
3. :func:`fit_broad_line` - builds an f0/Q/rms seed cloud around every broad
   candidate (spanning the half-maximum region), ranks the seeds by their
   Gamma-likelihood at the seed, guarantees one fit start per candidate, and
   runs multi-start L-BFGS with the legacy optimizer and penalties.  Returns
   the best component and its Delta-BIC.
4. :func:`compare_seeds` - runs the legacy single-seed fit and the new
   multi-seed fit on the same PDS, which is how the catalogue impact is
   measured window by window (see ``work/broadline/``).

Known holes (measured in ``work/broadline/impact_report.md``):

* the matched filter has a frequency x width trials factor, so the fitted
  Delta-BIC is a maximised statistic; the catalogue's threshold does not pay a
  look-elsewhere penalty and neither does this module;
* the rms seed from a fixed line window is only unbiased to ~5-10% and Q/rms
  are partly degenerate - a broader line at lower rms can fit a noisy excess
  almost as well, so Q is a width scale and not a precise measurement;
* the legacy L-BFGS-B settings stop after a handful of iterations and barely
  move f0/Q, so the seed effectively selects the local optimum.  The seed cloud
  therefore spans the half-maximum frequency region instead of trusting a
  single starting point.
"""
from __future__ import annotations

import numpy as np
from scipy import optimize, signal

from Tools.archival_timing.run import _bic, _fit, _find_seeds, _model
from pipeline import statistics

#: Delta-BIC above which a component is called a detection (same as the scan).
DETECTION_DBIC = 10.0
#: Minimum matched-filter S/N for a broad candidate to enter the fit seed cloud.
MIN_SEED_SNR = 3.5
#: Q at or below this value is reported as a broad line (the catalogue-era bound
#: on the kHz QPO quality factor was Q <= 100).
BROAD_Q = 100.0
#: Number of fit starts actually sent to L-BFGS after ranking the seed cloud.
N_STARTS = 6
#: Width grid of the matched filter: narrowest FWHM in PDS bins, widest FWHM as
#: a fraction of the search band, number of log-spaced widths.
FWHM_MIN_BINS = 6.0
FWHM_MAX_FRAC = 0.25
N_SCALES = 24
#: Margin (in sigma) added to the per-scale look-elsewhere threshold.
SEED_SNR_MARGIN = 0.7


def _band(freq, power, fmin, fmax):
    """Select and validate the search band."""
    freq = np.asarray(freq, dtype=float)
    power = np.asarray(power, dtype=float)
    if freq.ndim != 1 or freq.shape != power.shape:
        raise ValueError("freq and power must be 1-D arrays of equal length")
    if freq.size < 16:
        raise ValueError("need at least 16 PDS bins")
    if not np.all(np.diff(freq) > 0):
        raise ValueError("freq must be strictly ascending")
    if not fmin < fmax:
        raise ValueError("fmin must be below fmax")
    sel = (freq >= fmin) & (freq <= fmax)
    n = int(sel.sum())
    if n < 16:
        raise ValueError("fewer than 16 PDS bins in the search band")
    return freq[sel], np.maximum(power[sel], 0.0), n


def continuum(freq, power, *, n_blocks=256, degree=1, n_clip=3):
    """Smooth continuum estimate that a line cannot pull up.

    Block means are unbiased estimators of the local mean power of an
    exponential/Gamma periodogram; the robust polynomial fit in log f removes
    red-noise curvature and iteratively clips line-contaminated blocks.
    """
    f = np.asarray(freq, dtype=float)
    p = np.asarray(power, dtype=float)
    n = f.size
    if n < 16:
        return np.full(n, max(float(np.mean(p)), 1e-12))
    block = max(4, n // int(n_blocks))
    nb = n // block
    if nb < 6 or not np.isfinite(p).all() or np.allclose(p, p[0]):
        return np.full(n, max(float(np.nanmean(p)), 1e-12))
    bm = p[: nb * block].reshape(nb, block).mean(axis=1)
    bc = f[: nb * block].reshape(nb, block).mean(axis=1)
    x = np.log(np.maximum(bc, 1e-12))
    deg = int(min(max(degree, 0), 2))
    keep = np.ones(nb, dtype=bool)
    coef = np.polyfit(x, bm, deg)
    for _ in range(int(max(n_clip, 0))):
        k = int(keep.sum())
        if k < deg + 2:
            break
        coef = np.polyfit(x[keep], bm[keep], deg)
        res = bm - np.polyval(coef, x)
        med = float(np.median(res[keep]))
        mad = float(np.median(np.abs(res[keep] - med)))
        scale = 1.4826 * mad
        if not np.isfinite(scale) or scale <= 0.0:
            break
        new = np.abs(res - med) <= 3.0 * scale
        if int(new.sum()) < deg + 2 or np.array_equal(new, keep):
            break
        keep = new
    cont = np.polyval(coef, np.log(np.maximum(f, 1e-12)))
    return np.maximum(cont, 1e-12)


def _kernel(h, df):
    """Unit-area Lorentzian kernel on the PDS bin grid (half-width ``h`` Hz)."""
    radius = max(2, int(np.ceil(6.0 * h / df)))
    u = np.arange(-radius, radius + 1) * df
    kern = (h / np.pi) / (u * u + h * h)
    # Normalise to unit area: sum(kern) * df == 1.
    kern /= kern.sum() * df
    return radius, kern


def _filtered_excess(f, p, cont, m, h):
    """Unit-area Lorentzian average of ``p - cont`` and its noise sigma."""
    df = float(np.median(np.diff(f)))
    radius, kern = _kernel(h, df)
    if 2 * radius + 1 > f.size:
        return None, None
    sm = signal.fftconvolve(np.pad(p - cont, radius, mode="reflect"), kern,
                            mode="same")
    exc = sm[radius:radius + f.size] * df
    # Variance of the kernel average of a Gamma(m) periodogram: the per-bin
    # relative variance is 1/m and the band-averaged kernel has sum(kern^2).
    sigma = float(np.sqrt(np.sum(kern * kern))) * df * max(float(np.median(cont)), 1e-12)
    sigma *= 1.0 / np.sqrt(max(m, 1))
    return exc, np.full(f.size, max(sigma, 1e-300))


def _scale_threshold(span, h):
    """Approximate look-elsewhere threshold for one matched-filter width."""
    n_eff = max(span / max(2.0 * h, 1e-9), 2.0)
    return float(np.sqrt(2.0 * np.log(n_eff)) + SEED_SNR_MARGIN)


def _seed_from_peak(f, p, cont, m, i, h, exc):
    """Half-maximum centroid seed for the broad excess peaking at index ``i``."""
    df = float(np.median(np.diff(f)))
    peak = float(exc[i])
    if not np.isfinite(peak) or peak <= 0.0:
        return None
    half = 0.5 * peak
    lo = i
    while lo > 0 and exc[lo] > half:
        lo -= 1
    hi = i
    while hi < f.size - 1 and exc[hi] > half:
        hi += 1
    seg = slice(lo, hi + 1)
    wgt = np.clip(exc[seg], 0.0, None)
    wsum = float(wgt.sum())
    if wsum <= 0.0:
        return None
    f0 = float(np.sum(f[seg] * wgt) / wsum)
    fwhm_smooth = float(f[hi] - f[lo])
    # A Lorentzian of half-width h_line smoothed with a Lorentzian of half-width
    # h is a Lorentzian of half-width h_line + h, so the measured half-max span
    # exceeds the intrinsic one by the kernel width.
    h_line = max(fwhm_smooth / 2.0 - h, 0.5 * df)
    q = float(np.clip(f0 / (2.0 * h_line), 1.0, 1e6))
    # Integrated excess over the line window with a local continuum: the
    # unbiased rms seed (the legacy peak-height seed is 30x low for broad lines).
    w = 2.0 * max(fwhm_smooth, 2.0 * df)
    win = np.abs(f - f0) <= w
    if int(win.sum()) < 3:
        win = np.abs(f - f0) <= 6.0 * df
    cont0 = float(np.median(cont[win]))
    area = float(np.trapz(p[win] - cont0, f[win]))
    rms_int = float(np.sqrt(max(area, 1e-8)))
    # Matched-filter amplitude: for a matched Lorentzian the kernel average is
    # E = rms^2 / (2 pi h), so rms = sqrt(2 pi h E).
    rms_peak = float(np.sqrt(max(2.0 * np.pi * h_line * peak, 1e-10)))
    return {
        "frequency_hz": f0,
        "peak_frequency_hz": float(f[i]),
        "quality_factor": q,
        "fwhm_hz": float(2.0 * h_line),
        "rms_fraction": rms_int,
        "rms_peak": rms_peak,
        "half_max_width_hz": fwhm_smooth,
        "f_low_hz": float(f[lo]),
        "f_high_hz": float(f[hi]),
        "peak_excess": peak,
        "hwhm_kernel_hz": float(h),
    }


def _local_maxima(values, min_distance, threshold=-np.inf):
    """Indices of local maxima above ``threshold``, spaced ``min_distance``."""
    n = values.size
    if n < 3:
        return []
    v = np.asarray(values, dtype=float)
    hits = np.flatnonzero((v[1:-1] >= v[:-2]) & (v[1:-1] >= v[2:])
                          & (v[1:-1] > threshold)) + 1
    if hits.size == 0:
        return []
    order = hits[np.argsort(-v[hits])]
    keep = []
    for j in order:
        if all(abs(int(j) - k) >= min_distance for k in keep):
            keep.append(int(j))
    return keep


def broad_excess(freq, power, m, fmin, fmax, *, n_scales=N_SCALES,
                 min_fwhm_bins=FWHM_MIN_BINS, max_fwhm_frac=FWHM_MAX_FRAC,
                 n_candidates=3, cont=None):
    """Multi-scale matched-filter search for broad excess power.

    Parameters
    ----------
    freq, power : array-like
        Frequency (Hz) and fractional-rms PDS power.
    m : int
        Number of averaged PDS segments (Gamma shape of the periodogram).
    fmin, fmax : float
        Search band in Hz.
    n_scales : int
        Number of Lorentzian widths in the matched-filter grid.
    min_fwhm_bins, max_fwhm_frac : float
        Narrowest tested FWHM (in PDS bins) and widest tested FWHM as a
        fraction of the search band.
    n_candidates : int
        Maximum number of broad-excess candidates returned.
    cont : array, optional
        Pre-computed continuum; ``continuum(freq, power)`` by default.

    Returns
    -------
    dict
        ``freq``, ``power``, ``continuum``, ``snr`` (maximum over widths at
        each frequency), ``hwhm`` (kernel half-width at that maximum),
        ``fwhm_grid``, ``peak_index``, ``peak_snr`` and ``seeds``: half-maximum
        centroid seeds sorted by significance, each with ``frequency_hz``,
        ``quality_factor``, ``fwhm_hz``, ``rms_fraction``, ``rms_peak``,
        ``snr`` and bookkeeping fields.
    """
    f, p, n = _band(freq, power, fmin, fmax)
    df = float(np.median(np.diff(f)))
    span = float(f[-1] - f[0])
    if cont is None:
        cont = continuum(f, p)
    else:
        cont = np.asarray(cont, dtype=float)
        if cont.shape != f.shape:
            raise ValueError("continuum must match the search-band shape")
    lo = max(2.5 * df, float(min_fwhm_bins) * df)
    hi = max(2.0 * lo, float(max_fwhm_frac) * span)
    fwhm_grid = np.geomspace(lo, hi, int(max(n_scales, 4)))
    m = max(int(m), 1)

    snr_best = np.full(n, -np.inf)
    hwhm_best = np.zeros(n)
    candidates = []
    for fwhm in fwhm_grid:
        h = 0.5 * float(fwhm)
        exc, sigma = _filtered_excess(f, p, cont, m, h)
        if exc is None:
            continue
        radius = max(2, int(np.ceil(6.0 * h / df)))
        s = exc / sigma
        valid = np.zeros(n, dtype=bool)
        valid[radius:n - radius] = True
        take = valid & (s > snr_best)
        snr_best[take] = s[take]
        hwhm_best[take] = h
        thr = _scale_threshold(span, h)
        v = np.where(valid, s, -np.inf)
        min_dist = max(2, int(round(2.0 * h / df)))
        for j in _local_maxima(v, min_dist, threshold=thr):
            candidates.append({"z": float(v[j] / thr), "snr": float(v[j]),
                               "index": int(j), "hwhm": h, "exc": exc[j]})
    # Keep the strongest candidates, merging ones closer than the candidate
    # width: several scales light up the same line.
    candidates.sort(key=lambda c: -c["z"])
    kept = []
    for cand in candidates:
        sep = max(4.0 * df, cand["hwhm"])
        if any(abs(f[cand["index"]] - f[k["index"]]) < sep for k in kept):
            continue
        kept.append(cand)
        if len(kept) >= int(max(n_candidates, 1)):
            break
    seeds = []
    for cand in kept:
        exc, _ = _filtered_excess(f, p, cont, m, cand["hwhm"])
        if exc is None:
            continue
        seed = _seed_from_peak(f, p, cont, m, cand["index"], cand["hwhm"], exc)
        if seed is None:
            continue
        seed["snr"] = float(cand["snr"])
        seed["scale_z"] = float(cand["z"])
        seeds.append(seed)
    seeds.sort(key=lambda s: (-s["scale_z"], -s["snr"]))
    finite = np.isfinite(snr_best)
    peak_index = int(np.argmax(np.where(finite, snr_best, -np.inf))) if finite.any() else None
    return {"freq": f, "power": p, "continuum": cont, "snr": snr_best,
            "hwhm": hwhm_best, "fwhm_grid": fwhm_grid,
            "peak_index": peak_index,
            "peak_snr": float(snr_best[peak_index]) if peak_index is not None else float("nan"),
            "seeds": seeds}


def _nll_at(f, pwr, m, params):
    """Gamma negative log-likelihood of a single Lorentzian + constant."""
    return -statistics.psd_loglike(pwr, _model(f, np.asarray(params, float), 1), m)


def _gamma_floor(power):
    positive = power[power > 0]
    return float(np.median(positive) * 1e-6) if positive.size else 1e-12


def _fit_null(fit_freq, fit_power, m, fmin, fmax):
    return _fit(fit_freq, fit_power, m, fmin, fmax, 0, [])


def _fit_lorentzian(f, pwr, m, fmin, fmax, seed, *, qmax=1e6, rms_lo=1e-4,
                    maxiter=400):
    """Gamma MLE of a constant + one Lorentzian with an analytic gradient.

    The legacy :func:`Tools.archival_timing.run._fit` uses L-BFGS-B with default
    finite-difference steps and stops after a handful of iterations; f0 and Q
    barely move from the seed (measured: 7 iterations, d f0 < 1e-3 Hz), so the
    seed effectively selects the local optimum.  This fitter parameterises
    ``(A, f0, ln Q, ln rms)`` and supplies the exact gradient of
    ``-ln L = sum(m ln model + m p / model)``, so the returned parameters are a
    genuine multi-start MLE.  ``m`` is the number of averaged PDS segments.

    Returns a scipy ``OptimizeResult`` whose ``x`` is ``[A, f0, Q, rms]`` and
    ``fun`` is the Gamma negative log-likelihood, identical in convention to
    :func:`pipeline.statistics.psd_loglike` (so Delta-BIC is valid for m>1).
    """
    df = float(np.median(np.diff(f)))
    h_floor = 1.5 * df
    a0, f00, q0, rms0 = seed
    m = max(int(m), 1)
    y0 = np.array([max(float(a0), 1e-6), float(np.clip(f00, fmin, fmax)),
                   np.log(max(float(q0), 0.1)), np.log(max(float(rms0), rms_lo))])
    bounds = [(1e-6, 10.0), (fmin, fmax),
              (np.log(0.1), np.log(max(float(qmax), 0.11))),
              (np.log(rms_lo), np.log(2.0))]

    def fun_grad(y):
        f0 = float(y[1])
        q = float(np.exp(y[2]))
        rms = float(np.exp(y[3]))
        h_nat = f0 / (2.0 * q)
        h = max(h_nat, h_floor)
        active = h_nat > h_floor
        u = (f - f0) / h
        d = 1.0 + u * u
        peak = rms * rms / (np.pi * h)
        model = np.maximum(float(y[0]) + peak / d, 1e-12)
        # Full Gamma(shape=m, scale=model/m) negative log-likelihood, the same
        # convention as ``statistics.psd_loglike``.  The (m-1) ln P, m ln m
        # and gammaln(m) terms are constant in the parameters but MUST be
        # included for a Delta-BIC against the null fit (m>1); the gradient
        # below is unchanged by them.
        nll = float(-statistics.psd_loglike(pwr, model, m))
        w = m * (1.0 / model - pwr / (model * model))
        dl_df0 = peak * (2.0 * (f - f0) / (h * h * d * d))
        if active:
            dl_df0 = dl_df0 + peak * ((f - f0) ** 2 / (q * h ** 3 * d * d)
                                      - 1.0 / (f0 * d))
            dl_dlq = peak * (1.0 / d - 2.0 * (f - f0) ** 2 / (h * h * d * d))
        else:
            dl_dlq = np.zeros_like(f)
        dl_dlr = 2.0 * peak / d
        grad = np.array([np.sum(w), np.sum(w * dl_df0),
                         np.sum(w * dl_dlq), np.sum(w * dl_dlr)])
        return nll, grad

    res = optimize.minimize(fun_grad, y0, jac=True, method="L-BFGS-B",
                            bounds=bounds,
                            options={"maxiter": int(maxiter),
                                     "ftol": 1e-12, "gtol": 1e-8})
    a, f0, lq, lr = (float(v) for v in res.x)
    res.x = np.array([a, f0, float(np.exp(lq)), float(np.exp(lr))])
    return res


def _seed_cloud(seed, df, f0_spread=0.5):
    """(f0, Q, rms) starts spanning the candidate's half-maximum region."""
    f0 = float(seed["frequency_hz"])
    fwhm = max(float(seed["fwhm_hz"]), 2.0 * df)
    q = float(seed["quality_factor"])
    r_int = float(seed["rms_fraction"])
    r_peak = float(seed["rms_peak"])
    rms_hi = float(max(r_int, r_peak))
    starts = []
    for off in (-f0_spread, 0.0, f0_spread):
        fs = f0 + off * fwhm
        for qq in (q, 0.5 * q, 2.0 * q):
            starts.append((fs, float(qq), r_int))
            if rms_hi > 1.1 * r_int:
                starts.append((fs, float(qq), rms_hi))
    starts.append((float(seed["peak_frequency_hz"]), q, r_int))
    return starts


def _component(res, i):
    f0, q, rms = (float(v) for v in res.x[1 + 3 * i:4 + 3 * i])
    return {"frequency_hz": f0, "quality_factor": q, "rms_fraction": rms,
            "fwhm_hz": (f0 / q) if q > 0 else None}


def _as_result(band_only, n_fit, n_bins, null_fun, res, det_dbic, detection_dbic):
    component = _component(res, 0) if res is not None else None
    db = float(det_dbic)
    return {
        "detected": bool(db >= detection_dbic),
        "broad": bool(component is not None and component["quality_factor"] <= BROAD_Q),
        "delta_bic": db,
        "frequency_hz": component["frequency_hz"] if component else None,
        "quality_factor": component["quality_factor"] if component else None,
        "rms_fraction": component["rms_fraction"] if component else None,
        "fwhm_hz": component["fwhm_hz"] if component else None,
        "components": [component] if component else [],
        "n_bins": int(n_bins),
        "n_fit_bins": int(n_fit),
        "band_only": bool(band_only),
        "null_loglike": float(-null_fun) if null_fun is not None else None,
        "best_loglike": float(-res.fun) if res is not None else None,
        "n_starts": 0,
        "n_fits": 0,
        "starts": [],
        "seeds": [],
        "peak_snr": None,
    }


def _rank_cloud(fit_freq, fit_power, m, cloud):
    """Order (f0, Q, rms) starts by the likelihood evaluated at the seed."""
    floor = _gamma_floor(fit_power)
    pwr = np.maximum(fit_power, floor)
    a0 = max(float(np.median(fit_power)), 1e-6)
    rows = []
    for f0, q, rms in cloud:
        params = np.array([a0, float(f0), float(q), float(rms)])
        rows.append((float(_nll_at(fit_freq, pwr, m, params)), f0, q, rms))
    rows.sort(key=lambda row: row[0])
    return rows


def _dedupe_starts(rows, limit):
    if limit <= 0:
        return []
    starts, seen = [], set()
    for _, f0, q, rms in rows:
        key = (round(float(f0), 6), round(float(q), 6), round(float(rms), 9))
        if key in seen:
            continue
        seen.add(key)
        starts.append((float(f0), float(q), float(rms)))
        if len(starts) >= limit:
            break
    return starts


def fit_broad_line(freq, power, m, fmin, fmax, *, band_only=True, n_starts=N_STARTS,
                   min_seed_snr=MIN_SEED_SNR, detection_dbic=DETECTION_DBIC,
                   legacy_seeds=None, n_candidates=3, optimizer="mle",
                   _null_fit=None):
    """Fit one Lorentzian with broad-line aware seeding and multi-start L-BFGS.

    Parameters
    ----------
    freq, power : array-like
        Frequency (Hz) and fractional-rms PDS power (the full PDS).
    m : int
        Number of averaged PDS segments.
    fmin, fmax : float
        Search band in Hz.
    band_only : bool
        If True (default) the likelihood is evaluated on the search-band bins
        only, matching the banded free-scan reproduction.  If False the full
        PDS is used in the likelihood exactly like the catalogue scan
        (:func:`pipeline.scan_archival._analyse`), with the BIC penalty still
        counted over the search-band bins.
    n_starts : int
        Number of ranked seeds handed to L-BFGS-B after the cheap ranking pass.
    min_seed_snr : float
        Minimum matched-filter S/N for a broad candidate seed cloud; weaker
        candidates are only covered by the legacy narrow-line seed.
    detection_dbic : float
        Delta-BIC detection threshold used for the ``detected`` flag.
    legacy_seeds : sequence, optional
        Legacy seeds to include (default: ``_find_seeds`` on the fit arrays).
    n_candidates : int
        Broad-excess candidates considered.
    optimizer : {"mle", "legacy"}
        ``"mle"`` (default) uses the analytic-gradient Gamma MLE of this module;
        ``"legacy"`` uses the pipeline's ``_fit`` so the effect of seeding alone
        can be isolated from the effect of the optimiser.
    _null_fit : optional
        Pre-computed null fit (internal; avoids a duplicate L-BFGS run).

    Returns
    -------
    dict
        JSON-friendly result with ``delta_bic``, ``frequency_hz``,
        ``quality_factor``, ``rms_fraction``, ``fwhm_hz``, ``components``,
        ``detected``, ``broad``, the ranked ``seeds``, the fitted ``starts``
        and bookkeeping.  Invalid input raises ``ValueError``.
    """
    freq = np.asarray(freq, dtype=float)
    power = np.asarray(power, dtype=float)
    if band_only:
        fit_freq, fit_power, _ = _band(freq, power, fmin, fmax)
    else:
        fit_freq, fit_power = freq, np.maximum(power, 0.0)
    f, p, n_bins = _band(freq, power, fmin, fmax)
    m = max(int(m), 1)
    df = float(np.median(np.diff(f)))

    null_fit = _fit_null(fit_freq, fit_power, m, fmin, fmax) if _null_fit is None else _null_fit
    bic_null = _bic(null_fit, 0, n_bins)

    seed_info = broad_excess(f, p, m, fmin, fmax, n_candidates=n_candidates)
    if legacy_seeds is None:
        try:
            legacy_seeds = _find_seeds(fit_freq, fit_power, fmin, fmax, 1)
        except Exception:
            legacy_seeds = []

    # Rank every candidate's seed cloud, but guarantee one start per candidate
    # so a strong line in a secondary candidate is not crowded out by a noisy
    # narrow spike in the primary one.
    chosen = []
    for seed in seed_info["seeds"]:
        if seed["snr"] < min_seed_snr:
            continue
        cloud = _seed_cloud(seed, df)
        ranked = _rank_cloud(fit_freq, fit_power, m, cloud)
        if not ranked:
            continue
        chosen.append((ranked[0], ranked))
    chosen.sort(key=lambda item: item[0][0])
    starts = []
    for best, ranked in chosen:
        starts.extend(_dedupe_starts([best], 1))
    pool = [row for _, ranked in chosen for row in ranked]
    pool.sort(key=lambda row: row[0])
    starts.extend(_dedupe_starts(pool, max(int(n_starts), 1) - len(starts)))
    starts = _dedupe_starts([(0.0, f0, q, rms) for f0, q, rms in starts],
                            max(int(n_starts), 1))
    for f0, q, rms in legacy_seeds:
        starts.append((float(np.clip(f0, fmin, fmax)), float(np.clip(q, 0.1, 1e6)),
                       float(np.clip(rms, 1e-3, 2.0))))

    pwr = np.maximum(fit_power, _gamma_floor(fit_power))
    a0 = max(float(np.median(fit_power)), 1e-6)
    best_res, best_db, fit_rows = None, -np.inf, []
    for f0, q, rms in starts:
        if optimizer == "legacy":
            res = _fit(fit_freq, fit_power, m, fmin, fmax, 1, [(f0, q, rms)])
        elif optimizer == "mle":
            res = _fit_lorentzian(fit_freq, pwr, m, fmin, fmax, (a0, f0, q, rms))
        else:
            raise ValueError("optimizer must be 'mle' or 'legacy'")
        db = float(bic_null - _bic(res, 1, n_bins))
        fit_rows.append({"frequency_hz": f0, "quality_factor": q,
                         "rms_fraction": rms, "delta_bic": db,
                         "fit_frequency_hz": float(res.x[1]),
                         "fit_quality_factor": float(res.x[2]),
                         "fit_rms_fraction": float(res.x[3]),
                         "nit": int(getattr(res, "nit", -1))})
        if db > best_db:
            best_res, best_db = res, db

    out = _as_result(band_only, fit_freq.size, n_bins, null_fit.fun, best_res,
                     best_db, detection_dbic)
    out["n_starts"] = len(starts)
    out["optimizer"] = optimizer
    out["n_fits"] = len(starts) + 1  # + null fit
    out["starts"] = fit_rows
    out["peak_snr"] = float(seed_info["peak_snr"])
    out["seeds"] = seed_info["seeds"]
    out["bic_null"] = float(bic_null)
    out["n_candidates"] = len(seed_info["seeds"])
    return out


def _old_fit(fit_freq, fit_power, m, fmin, fmax, n_bins, bic_null):
    """The legacy single-seed free fit (``_find_seeds`` + ``_fit``)."""
    seeds = _find_seeds(fit_freq, fit_power, fmin, fmax, 1)
    if not seeds:
        return None, float("-inf"), None
    res = _fit(fit_freq, fit_power, m, fmin, fmax, 1, seeds)
    db = float(bic_null - _bic(res, 1, n_bins))
    return res, db, seeds[0]


def compare_seeds(freq, power, m, fmin, fmax, *, band_only=True,
                  detection_dbic=DETECTION_DBIC, **kwargs):
    """Run the legacy single-seed and the new multi-seed fit on one PDS.

    Parameters
    ----------
    freq, power, m, fmin, fmax :
        As for :func:`fit_broad_line`.
    band_only : bool
        Use band-only likelihood for both fits (default) or the full PDS.
    detection_dbic : float
        Detection threshold used for the ``old_missed_*`` flags.
    **kwargs :
        Forwarded to :func:`fit_broad_line`.

    Returns
    -------
    dict
        ``old`` (legacy) and ``new`` (multi-seed) results, ``delta_delta_bic``,
        ``old_missed_line`` (legacy below threshold, new detected) and
        ``old_missed_broad_line`` (same, and the new component is broad).
    """
    freq = np.asarray(freq, dtype=float)
    power = np.asarray(power, dtype=float)
    if band_only:
        fit_freq, fit_power, _ = _band(freq, power, fmin, fmax)
    else:
        fit_freq, fit_power = freq, np.maximum(power, 0.0)
    _, _, n_bins = _band(freq, power, fmin, fmax)
    m = max(int(m), 1)
    null_fit = _fit_null(fit_freq, fit_power, m, fmin, fmax)
    bic_null = _bic(null_fit, 0, n_bins)

    old_res, old_db, old_seed = _old_fit(fit_freq, fit_power, m, fmin, fmax,
                                         n_bins, bic_null)
    old_component = _component(old_res, 0) if old_res is not None else None
    old = {
        "delta_bic": float(old_db),
        "frequency_hz": old_component["frequency_hz"] if old_component else None,
        "quality_factor": old_component["quality_factor"] if old_component else None,
        "rms_fraction": old_component["rms_fraction"] if old_component else None,
        "fwhm_hz": old_component["fwhm_hz"] if old_component else None,
        "seed": ({"frequency_hz": float(old_seed[0]),
                  "quality_factor": float(old_seed[1]),
                  "rms_fraction": float(old_seed[2])} if old_seed else None),
        "detected": bool(old_db >= detection_dbic),
        "best_loglike": float(-old_res.fun) if old_res is not None else None,
        "n_bins": int(n_bins),
        "band_only": bool(band_only),
    }
    new = fit_broad_line(freq, power, m, fmin, fmax, band_only=band_only,
                         detection_dbic=detection_dbic,
                         _null_fit=null_fit, **kwargs)
    missed = bool((not old["detected"]) and new["detected"])
    return {
        "old": old,
        "new": new,
        "delta_delta_bic": float(new["delta_bic"] - old_db),
        "old_missed_line": missed,
        "old_missed_broad_line": bool(missed and new["broad"]),
        "detection_dbic": float(detection_dbic),
    }
