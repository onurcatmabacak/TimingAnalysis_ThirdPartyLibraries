"""Shared statistics for QPO detection and model comparison.

Everything here is explicit about units and conventions because the point of
this repository is to compare codes that use different ones.

Conventions
-----------
* Times are seconds (relative to the first bin); frequencies are Hz.
* A Lorentzian is ``1 / (1 + ((f - f0)/hwhm)**2)``; its integral over positive
  frequencies is ``pi * hwhm`` for a narrow line.
* Leahy-normalised powers have a Poisson mean of 2 and an integrated signal
  power of ``N_ph * rms**2``.

Significance convention
-----------------------
All Gaussian-equivalent significances in this repository are **one-sided**.
For a nested extension with ``k_extra > 0`` extra parameters, the
boundary-corrected likelihood-ratio p-value is

    p = 0.5 * chi2.sf(max(2 * dlnL, 0), k_extra)

and its Gaussian-equivalent significance is ``sigma = norm.isf(p)``, with
inverse ``p = norm.sf(sigma)``.  A zero improvement gives ``p = 0.5`` and
``sigma = 0``; ``p = 0.05`` gives 1.6449 sigma and ``p = 1.35e-3`` gives
3.0 sigma.  Do not divide ``p`` by two a second time when converting to
sigma: that was the historical mis-calibration (zero improvement mapped to
0.674 sigma and a nominal 3 sigma was 2.78 sigma one-sided).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy import optimize, stats
from scipy.special import gammaln


# --------------------------------------------------------------------------- PDS
def leahy_pds(counts, dt: float) -> tuple[np.ndarray, np.ndarray, float]:
    """One-sided Leahy PDS of binned counts.

    The DC and Nyquist bins are removed: a one-sided PDS must not double the
    Nyquist term, and the DC term carries the mean.
    """
    x = np.asarray(counts, dtype=float)
    n = x.size
    if n < 8:
        raise ValueError("need at least 8 bins for a PDS")
    n_ph = float(np.sum(x))
    if n_ph <= 0:
        raise ValueError("light curve has no counts")
    fft = np.fft.rfft(x - x.mean())
    power = 2.0 * np.abs(fft) ** 2 / n_ph
    freq = np.fft.rfftfreq(n, d=dt)
    stop = -1 if n % 2 == 0 else None
    return freq[1:stop], power[1:stop], n_ph


def fractional_pds(counts, dt: float) -> tuple[np.ndarray, np.ndarray]:
    """One-sided fractional-rms PDS; Poisson floor is ``2*dt/mean_rate``."""
    x = np.asarray(counts, dtype=float)
    freq, power, _ = leahy_pds(x, dt)
    mean_rate = float(x.sum() / (x.size * dt))
    if mean_rate <= 0:
        raise ValueError("non-positive mean count rate")
    return freq, power / mean_rate


def averaged_leahy_pds(counts, dt: float, n_segments: int) -> tuple[np.ndarray, np.ndarray, int]:
    """Average ``n_segments`` contiguous Leahy PDS segments of equal length."""
    x = np.asarray(counts, dtype=float)
    n_seg = x.size // int(n_segments)
    if n_seg < 8:
        raise ValueError("segments too short; reduce n_segments")
    powers, freq = [], None
    for i in range(int(n_segments)):
        freq, p, _ = leahy_pds(x[i * n_seg:(i + 1) * n_seg], dt)
        powers.append(p)
    return freq, np.mean(powers, axis=0), int(n_segments)


def gapped_fractional_pds(time, counts, dt, gti, segment_length_s=None,
                          expected_qpo_hz=None):
    """Fractional PDS averaged inside GTIs (no zero filling).

    Segments never cross a gap.  The segment length defaults to ten cycles of
    the expected QPO (or 1/8 of the baseline) and is capped by the longest GTI.
    """
    time = np.asarray(time, float)
    counts = np.asarray(counts, float)
    gtis = list(gti) if gti else [(float(time[0]), float(time[-1]))]
    if segment_length_s is None:
        segment_length_s = (max(10.0 / float(expected_qpo_hz), (time[-1] - time[0]) / 8.0)
                            if expected_qpo_hz else (time[-1] - time[0]) / 8.0)
    longest = max(b - a for a, b in gtis)
    segment_length_s = min(float(segment_length_s), longest)
    seg_bins = int(max(32, min(segment_length_s / dt, counts.size // 2)))
    powers, freq = [], None
    used_counts, used_time = 0.0, 0.0
    for a, b in gtis:
        idx = (time >= a) & (time <= b)
        chunk = counts[idx]
        n_full = chunk.size // seg_bins
        for j in range(n_full):
            f, p, _ = leahy_pds(chunk[j * seg_bins:(j + 1) * seg_bins], dt)
            if freq is None:
                freq = f
            elif f.size != freq.size:
                continue
            powers.append(p)
            used_counts += float(np.sum(chunk[j * seg_bins:(j + 1) * seg_bins]))
            used_time += seg_bins * dt
    if not powers:
        raise ValueError("no full PDS segment fits inside the GTIs; reduce segment_length_s")
    m = len(powers)
    mean_rate = used_counts / max(used_time, 1e-12)
    return np.asarray(freq), np.mean(powers, axis=0) / mean_rate, m, mean_rate


def averaged_fractional_pds(counts, dt: float, n_segments: int):
    """Fractional-rms PDS (Poisson floor ``2/mean_rate``), averaged over segments."""
    x = np.asarray(counts, dtype=float)
    mean_rate = float(x.sum() / (x.size * dt))
    freq, power, m = averaged_leahy_pds(x, dt, n_segments)
    return freq, power / mean_rate, m, mean_rate


def poisson_floor(m: int = 1, mean_rate: float = 1.0, dead_time_s: float = 0.0,
                  rate_samples=None, n_pcu: float = 1.0) -> float:
    """Expected fractional-rms PDS floor for a counting experiment.

    ``m`` is accepted for callers that think in averaged spectra; the expected
    floor is independent of the number of averaged segments.  If one observed
    count rate per averaged PDS window is supplied in ``rate_samples``, the
    per-window convention ``2 * mean(1 / r_i)`` is used (each window's
    fractional PDS has its own ``2 / r_i`` floor before averaging); otherwise
    the floor is ``2 / mean_rate``.

    RXTE PCA dead time suppresses the Poisson white-noise level (Belloni's
    prescription).  For a non-paralyzable detector the suppression is
    ``1 - 2 * rate_detector * tau``.  The light curves here sum all active
    PCUs, so the detector rate is ``rate_mean / n_pcu``: for ``N`` PCUs with
    rates ``r_i`` and total ``R = sum r_i`` the fractional-PDS white level of
    the summed stream is suppressed by ``1 - 2*tau*(sum r_i**2 / R)``, which is
    ``1 - 2*(R/N)*tau`` for equal rates.  Using the total rate (``n_pcu=1``)
    over-corrects by a factor of ``N``: on 4U 1608-52 30062-02-01-00
    (R = 1598 cts/s, merged all-PCU file) the measured 900-1000 Hz floor is
    1.250e-3, matching ``2/R = 1.252e-3`` (5 PCUs -> 0.64% suppression),
    whereas the unphysical total-rate formula predicts 1.212e-3 and drives the
    fixed-floor null fit below the data median.  With ``tau = 10 us`` and five
    PCUs the range is 0.2-1.2% at 0.5-3.07 kcts/s total.

    ``n_pcu`` defaults to 1 so the literal single-stream formula is still
    available for tests/callers that pass a detector (not summed) rate.  The
    default ``dead_time_s = 0`` keeps the historical Python reference tools
    unchanged.
    """
    rates = None
    if rate_samples is not None:
        rates = np.asarray(rate_samples, dtype=float)
        rates = rates[np.isfinite(rates) & (rates > 0)]
    if rates is not None and rates.size:
        rate_mean = float(np.mean(rates))
        base = 2.0 * float(np.mean(1.0 / rates))
    else:
        rate_mean = float(mean_rate)
        base = 2.0 / rate_mean
    pcu = max(float(n_pcu), 1.0)
    factor = max(0.0, 1.0 - 2.0 * (rate_mean / pcu) * float(dead_time_s))
    return float(base * factor)


def floor_guard(floor: float, freq, power, tolerance: float = 0.05,
                tail_fraction: float = 0.2, tail_tolerance: float = 0.02) -> dict:
    """Sanity-check a fixed Poisson floor against the measured band PDS.

    The fixed-floor fit must not run silently with a floor well below the
    measured white level: such a floor makes the Gamma likelihood favour a
    spurious broad component (or breaks the null seed).  The guard compares
    ``floor`` with

    * the median power of the band (the literal ``tolerance`` rule; a Gamma
      median is ~4% below its mean, so this is deliberately lenient), and
    * the mean of the highest-frequency ``tail_fraction`` of the band, which
      is the closest empirical proxy for the white-noise level and where a kHz
      QPO/red-noise contribution is smallest (``tail_tolerance`` default 2%).

    On 4U 1608-52 30062-02-01-00 the total-rate floor is 3.0% below the
    high-frequency mean and triggers; the per-PCU floor is 0.5% below and does
    not.  Callers should warn and retry with a safe floor (e.g. the uncorrected
    ``2/mean_rate``) when the guard fires or the null fit reports failure.
    """
    p = np.asarray(power, dtype=float)
    f = np.asarray(freq, dtype=float)
    good = np.isfinite(p) & (p > 0) & np.isfinite(f)
    out = {"floor": float(floor), "median_power": float("nan"),
           "tail_mean_power": float("nan"), "floor_over_median": float("nan"),
           "floor_over_tail_mean": float("nan"), "warn_median": False,
           "warn_tail": False, "warn": False}
    if not good.any():
        return out
    p = p[good]
    f = f[good]
    median = float(np.median(p))
    f_lo = float(f.min())
    f_hi = float(f.max())
    tail_sel = f >= f_lo + (1.0 - float(tail_fraction)) * (f_hi - f_lo)
    tail = p[tail_sel] if tail_sel.any() else p
    tail_mean = float(np.mean(tail))
    warn_median = bool(median > 0 and floor < (1.0 - float(tolerance)) * median)
    warn_tail = bool(tail_mean > 0
                     and floor < (1.0 - float(tail_tolerance)) * tail_mean)
    out.update({
        "median_power": median,
        "tail_mean_power": tail_mean,
        "floor_over_median": float(floor / median) if median > 0 else float("nan"),
        "floor_over_tail_mean": float(floor / tail_mean) if tail_mean > 0 else float("nan"),
        "warn_median": warn_median,
        "warn_tail": warn_tail,
        "warn": bool(warn_median or warn_tail),
    })
    return out


def lorentzian(freq, f0, hwhm):
    return 1.0 / (1.0 + ((np.asarray(freq) - f0) / hwhm) ** 2)


def red_powerlaw(freq, amp, alpha, fref):
    return amp * (np.asarray(freq) / fref) ** (-alpha)


def bent_powerlaw(freq, amp, alpha_lo, f_bend, alpha_hi, fref):
    f = np.asarray(freq) / fref
    return amp * f ** (-alpha_lo) / (1.0 + (f / f_bend) ** (alpha_hi - alpha_lo))


def null_model(freq, fit: "FitResult", family: str, fref: float, floor: float):
    p = fit.params
    if family == "powerlaw":
        return floor + red_powerlaw(freq, p["amp"], p["alpha"], fref)
    return floor + bent_powerlaw(freq, p["amp"], p["alpha_low"], p["f_bend"], p["alpha_high"], fref)


def qpo_model(freq, qpo_fit: "FitResult", null_fit: "FitResult", family: str,
              fref: float, floor: float):
    """Fractional-rms model: frozen null + Lorentzian with integral ``rms**2``."""
    p = qpo_fit.params
    hwhm = p["f0"] / (2.0 * p["q"])
    peak = p["rms"] ** 2 / (math.pi * hwhm) if hwhm > 0 else 0.0
    return null_model(freq, null_fit, family, fref, floor) + peak * lorentzian(freq, p["f0"], hwhm)


# ------------------------------------------------------------------ likelihood
def psd_loglike(power, model, m: int = 1) -> float:
    """Log-likelihood of a PDS built from ``m`` averaged segments.

    Each bin is Gamma(shape=m, scale=model/m) distributed, so E[P]=model.
    """
    power = np.asarray(power, dtype=float)
    model = np.clip(np.asarray(model, dtype=float), 1e-12, None)
    if m <= 1:
        return float(np.sum(-np.log(model) - power / model))
    # Gamma(shape=m, scale=model/m) written out directly: stats.gamma.logpdf
    # is ~10x slower and this is the inner loop of every Lorentzian fit.
    lp = np.log(np.maximum(power, 1e-300))
    return float(np.sum((m - 1.0) * lp
                        - m * (np.log(model) - np.log(m))
                        - gammaln(m)
                        - power * m / model))


def _num_hessian(func, x, rel=1e-3):
    """Five-point finite-difference Hessian (adequate for 2-7 parameters)."""
    x = np.asarray(x, dtype=float)
    n = x.size
    h = np.maximum(np.abs(x) * rel, 1e-6)
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            xpp = x.copy(); xpp[i] += h[i]; xpp[j] += h[j]
            xpm = x.copy(); xpm[i] += h[i]; xpm[j] -= h[j]
            xmp = x.copy(); xmp[i] -= h[i]; xmp[j] += h[j]
            xmm = x.copy(); xmm[i] -= h[i]; xmm[j] -= h[j]
            H[i, j] = H[j, i] = (func(xpp) - func(xpm) - func(xmp) + func(xmm)) / (4 * h[i] * h[j])
    return H


@dataclass
class FitResult:
    params: dict
    errors: dict
    loglike: float
    n_params: int
    n_bins: int
    success: bool
    message: str = ""

    def info(self) -> dict:
        n = int(self.n_bins)
        k = int(self.n_params)
        return {
            "params": {a: float(v) for a, v in self.params.items()},
            "errors": {a: (float(v) if v is not None and np.isfinite(v) else None) for a, v in self.errors.items()},
            "loglike": float(self.loglike),
            "n_params": k,
            "n_bins": n,
            "aic": float(2 * k - 2 * self.loglike),
            "bic": float(k * math.log(max(n, 2)) - 2 * self.loglike),
            "success": bool(self.success),
            "message": self.message,
        }


def _fit(params0, bounds, objective):
    return optimize.minimize(
        objective, np.asarray(params0, dtype=float), method="L-BFGS-B",
        bounds=[tuple(b) for b in bounds],
        options={"maxiter": 8000, "ftol": 1e-12, "gtol": 1e-10},
    )


def _robust_slope(freq, power, floor):
    """Slope of the red-noise part from bins that actually exceed the floor."""
    mask = power > 1.5 * floor
    if mask.sum() < 6:
        return 0.0
    x = np.log10(np.asarray(freq)[mask])
    y = np.log10(np.maximum(np.asarray(power)[mask] - floor, 1e-30))
    slope = np.polyfit(x, y, 1)[0]
    return float(np.clip(-slope, 0.0, 4.0))


def fit_null_psd(freq, power, m: int = 1, model: str = "bent", floor: float = 1e-3) -> FitResult:
    """Fit a power-law or bent-power-law red-noise null to a fractional PDS."""
    freq = np.asarray(freq, float)
    power = np.asarray(power, float)
    fref = float(freq[0])

    if model == "powerlaw":
        a0 = _robust_slope(freq, power, floor)
        best = None
        for alpha in np.unique(np.clip(np.linspace(max(0, a0 - 1.5), min(4.0, a0 + 1.5), 13), 0.0, 4.0)):
            g = (freq / fref) ** (-alpha)
            ratio = (power - floor) / np.maximum(g, 1e-30)
            A0 = max(float(np.median(np.clip(ratio, 1e-12, None))), 1e-10)
            res = optimize.minimize_scalar(
                lambda la: -psd_loglike(power, floor + 10 ** la * g, m),
                bounds=(math.log10(A0) - 4, math.log10(A0) + 4), method="bounded")
            if best is None or res.fun < best[0]:
                best = (res.fun, alpha, 10 ** res.x)
        _, alpha, amp = best
        p0 = [amp, alpha]
        bounds = [(1e-10, 1e8), (0.0, 4.0)]
        names = ["amp", "alpha"]

        def maker(p):
            return floor + red_powerlaw(freq, p[0], p[1], fref)
    else:
        pl = fit_null_psd(freq, power, m, "powerlaw", floor)
        a0 = pl.params["alpha"]
        above = freq[power > 2 * floor]
        fb0 = float(np.sqrt(max(above[0], freq[0] * 2) * max(above[-1], freq[-1] * 0.5))) if above.size else float(np.sqrt(freq[0] * freq[-1]))
        p0 = [pl.params["amp"], max(0.0, a0 - 0.5), float(np.clip(fb0, freq[1], freq[-1] * 0.5)), min(4.0, a0 + 1.0)]
        bounds = [(1e-10, 1e8), (0.0, 4.0), (freq[1], freq[-1]), (0.0, 8.0)]
        names = ["amp", "alpha_low", "f_bend", "alpha_high"]

        def maker(p):
            return floor + bent_powerlaw(freq, p[0], p[1], p[2], p[3], fref)

    def obj(p):
        return -psd_loglike(power, maker(p), m)

    res = _fit(p0, bounds, obj)
    params = {n: float(v) for n, v in zip(names, res.x)}
    errors = {n: None for n in names}
    try:
        cov = np.linalg.inv(_num_hessian(obj, res.x))
        for i, n in enumerate(names):
            if cov[i, i] > 0:
                errors[n] = float(np.sqrt(cov[i, i]))
    except Exception:
        pass
    return FitResult(params, errors, -float(res.fun), len(names), freq.size, bool(res.success), str(res.message))


def fit_qpo_psd(freq, power, m: int = 1, null: str = "auto", n_starts: int = 4,
                floor: float = 1e-3,
                qpo_seeds: list[tuple[float, float, float]] | None = None
                ) -> tuple[FitResult, FitResult, str]:
    """Fit the red-noise null, then a Lorentzian QPO with the null frozen.

    Freezing the continuum at its maximum-likelihood values is the standard
    profile-likelihood approach for a line on a continuum: it prevents the QPO
    from trading amplitude against the red-noise slope and turning into a broad
    absorber.  The QPO is parameterised by ``(f0, Q, rms)`` so its width is tied
    to its frequency.

    ``qpo_seeds`` optionally appends explicit ``(f0, Q, rms)`` starting points to
    the residual-bin seeds.  At fine frequency resolution a broad line adds only
    a small fraction to any single PDS bin, so the residual-bin argmax is a noise
    spike and the historical seed list cannot find the line; callers that have a
    multi-scale matched-filter search (``pipeline.broadline.broad_excess``) pass
    its seeds here.  ``None`` (the default) leaves the historical start list and
    therefore the fitted result unchanged.

    Returns ``(null_fit, qpo_fit, null_family)``.
    """
    freq = np.asarray(freq, float)
    power = np.asarray(power, float)
    fref = float(freq[0])
    if null in ("auto", None):
        candidates = [fit_null_psd(freq, power, m, "powerlaw", floor),
                      fit_null_psd(freq, power, m, "bent", floor)]
        null_fit = min(candidates, key=lambda f: f.info()["bic"])
        family = "powerlaw" if null_fit is candidates[0] else "bent"
    else:
        family = null
        null_fit = fit_null_psd(freq, power, m, family, floor)

    red = null_model(freq, null_fit, family, fref, floor) - floor
    resid = power - floor - red
    df = float(np.median(np.diff(freq)))
    # A QPO narrower than the frequency resolution cannot be claimed: require
    # at least ~4 resolution elements across the line.
    f0_min = max(float(freq[0]), 4.0 * df)
    order = np.argsort(resid)[::-1]
    seeds: list[float] = []
    for idx in order:
        f = float(freq[idx])
        if f <= f0_min or f >= freq[-1]:
            continue
        if all(abs(f - s) > 2 * df for s in seeds):
            seeds.append(f)
        if len(seeds) >= n_starts:
            break
    if not seeds:
        seeds = [float(freq[np.argmax(power)])]
    bounds = [(f0_min, float(freq[-1])), (1.0, 100.0), (0.0, 3.0)]

    def make_model(p):
        f0, q, rms = p
        hwhm = f0 / (2.0 * q)
        peak = rms ** 2 / (math.pi * hwhm) if hwhm > 0 else 0.0
        return floor + red + peak * lorentzian(freq, f0, hwhm)

    # Historical start list: (f0 seed, Q seed, rms seed).  rms None means the
    # local-excess estimate below; explicit qpo_seeds keep their supplied Q/rms.
    starts: list[tuple[float, float, float | None]] = [(float(seed), 8.0, None) for seed in seeds]
    if qpo_seeds:
        for seed_f, seed_q, seed_r in qpo_seeds:
            starts.append((float(seed_f),
                           float(np.clip(float(seed_q), *bounds[1])),
                           float(np.clip(float(seed_r), *bounds[2]))))

    best = None
    for seed, seed_q, seed_r in starts:
        local = np.abs(freq - seed) < max(5 * df, seed / 20.0)
        rms0 = float(np.clip(math.sqrt(max(np.sum(np.clip(resid[local], 0, None)) * df, 1e-10)), 0.002, 1.0))
        if seed_r is not None:
            rms0 = seed_r
        p0 = [float(np.clip(seed, *bounds[0])), seed_q, rms0]
        res = _fit(p0, bounds, lambda p: -psd_loglike(power, make_model(p), m))
        if best is None or res.fun < best.fun:
            best = res

    names = ["f0", "q", "rms"]
    params = {n: float(v) for n, v in zip(names, best.x)}
    errors = {n: None for n in names}
    try:
        cov = np.linalg.inv(_num_hessian(lambda p: -psd_loglike(power, make_model(p), m), best.x))
        for i, n in enumerate(names):
            if cov[i, i] > 0:
                errors[n] = float(np.sqrt(cov[i, i]))
    except Exception:
        pass
    qpo_fit = FitResult(params, errors, -float(best.fun),
                        null_fit.n_params + len(names), freq.size, bool(best.success), str(best.message))
    return null_fit, qpo_fit, family


# --------------------------------------------------------------- significance
#: Significance rule shared by tool envelopes and the migration script.
DETECTION_SIGMA = 3.0
#: Recognisable prefix of the historical (two-sided) method string.
LEGACY_SIGNIFICANCE_METHOD = "boundary-corrected likelihood ratio (3 extra parameters)"
#: Finite storage cap for an underflowed p-value (p = 0 -> sigma = 37.07).
SIGMA_CAP = float(stats.norm.isf(1e-300))


def lrt_p_value(delta_loglike: float, k_extra: int = 3) -> float:
    """One-sided boundary-corrected likelihood-ratio p-value.

    ``p = 0.5 * chi2.sf(max(2*dlnL, 0), k_extra)`` for ``k_extra > 0``; a
    non-positive improvement gives ``p = 0.5`` and one extra parameter is the
    minimum.  The half-factor is the boundary correction for a line amplitude
    constrained to be non-negative, not a two-sided conversion.
    """
    k = int(k_extra)
    if k <= 0:
        return 1.0
    try:
        dlnl = float(delta_loglike)
    except (TypeError, ValueError):
        return 1.0
    if not math.isfinite(dlnl):
        return 1.0
    return float(0.5 * stats.chi2.sf(max(2.0 * dlnl, 0.0), k))


def sigma_from_p(p: float) -> float:
    """One-sided Gaussian-equivalent significance: ``norm.isf(p)``.

    ``p = 0`` (chi-square survival underflow for a very large improvement) is
    stored as the finite cap ``norm.isf(1e-300) ~ 37.07`` so that the result
    remains a valid finite number in JSON envelopes; ``p = 1`` gives 0.
    """
    p = float(p)
    if not math.isfinite(p):
        return float("nan")
    if p <= 0.0:
        return SIGMA_CAP
    if p >= 0.5:
        # No positive evidence: a plain (non-LRT) p > 0.5 means the
        # alternative is not preferred.  Significance is reported as zero,
        # never negative (a negative sigma is invalid in result envelopes).
        return 0.0
    return float(stats.norm.isf(p))


def p_from_sigma(sigma: float) -> float:
    """One-sided tail probability of a Gaussian deviation: ``norm.sf(sigma)``."""
    sigma = float(sigma)
    if not math.isfinite(sigma):
        return float("nan")
    return float(stats.norm.sf(sigma))


def significance_from_delta_loglike(delta_loglike: float, k_extra: int = 3) -> float:
    """One-sided Gaussian-equivalent sigma of a likelihood-ratio improvement."""
    return sigma_from_p(lrt_p_value(delta_loglike, k_extra))


def is_detected(significance_sigma, delta_bic) -> bool:
    """Canonical detection flag: one-sided sigma >= 3 and Delta BIC > 0."""
    try:
        sigma = float(significance_sigma)
        dbic = float(delta_bic)
    except (TypeError, ValueError):
        return False
    return bool(math.isfinite(sigma) and math.isfinite(dbic)
                and sigma >= DETECTION_SIGMA and dbic > 0.0)


def significance_method(k_extra: int = 3) -> str:
    """Human-readable description recorded in every LRT-based envelope."""
    return ("one-sided Gaussian-equivalent LRT "
            f"(boundary-corrected p=0.5*chi2.sf(2*dlnL, {int(k_extra)}); "
            "sigma=norm.isf(p))")


def qpo_summary_from_fits(null_fit: FitResult, qpo_fit: FitResult) -> dict:
    """Convert the two PDS fits into the standard QPO summary block."""
    dBIC = null_fit.info()["bic"] - qpo_fit.info()["bic"]
    dAIC = null_fit.info()["aic"] - qpo_fit.info()["aic"]
    dlnL = qpo_fit.loglike - null_fit.loglike
    k_extra = qpo_fit.n_params - null_fit.n_params
    p = lrt_p_value(dlnL, k_extra)
    sigma = sigma_from_p(p)
    f0 = qpo_fit.params.get("f0", float("nan"))
    q = qpo_fit.params.get("q", float("nan"))
    rms = qpo_fit.params.get("rms", float("nan"))
    hwhm = f0 / (2 * q) if q and q > 0 else float("nan")
    return {
        "frequency_hz": float(f0),
        "frequency_err_hz": qpo_fit.errors.get("f0"),
        "period_s": float(1.0 / f0) if f0 and f0 > 0 else None,
        "fwhm_hz": float(2.0 * hwhm) if np.isfinite(hwhm) else None,
        "quality_factor": float(q) if np.isfinite(q) else None,
        "quality_factor_err": qpo_fit.errors.get("q"),
        "rms_fraction": float(rms) if np.isfinite(rms) else None,
        "rms_err": qpo_fit.errors.get("rms"),
        "delta_loglike": float(dlnL),
        "delta_aic": float(dAIC),
        "delta_bic": float(dBIC),
        "significance_sigma": float(sigma),
        "log10_fap": float(np.log10(max(p, 1e-300))),
        "significance_method": significance_method(k_extra),
        "detected": is_detected(sigma, dBIC),
    }


# --------------------------------------------------------------- periodograms
def lsp_fap(power: float, freq, t, method="baluev") -> float:
    """Analytic Baluev FAP for a Lomb-Scargle peak.

    The dummy zero flux is never used by the Baluev formula, which depends only
    on the sampling and the search band.
    """
    from astropy.timeseries import LombScargle
    ls = LombScargle(np.asarray(t, float), np.zeros(np.size(t)))
    return float(ls.false_alarm_probability(
        power, method=method, minimum_frequency=float(freq[0]),
        maximum_frequency=float(freq[-1]), samples_per_peak=5))


def phase_randomize(y, rng=None):
    """Phase-randomised surrogate of a regularly sampled series (PSD-preserving)."""
    rng = np.random.default_rng() if rng is None else rng
    y = np.asarray(y, float)
    n = y.size
    f = np.fft.rfft(y - y.mean())
    ph = rng.uniform(0, 2 * np.pi, f.size)
    ph[0] = 0.0
    if n % 2 == 0:
        ph[-1] = 0.0
    return np.fft.irfft(np.abs(f) * np.exp(1j * ph), n=n) + y.mean()


def phase_randomize_uneven(t, y, rng=None):
    """PSD-preserving surrogate for uneven sampling.

    The series is interpolated onto a regular grid, phase-randomised there, and
    sampled back at the original times.  Interpolation smooths the highest
    frequencies; the caveat is recorded in the tool output.
    """
    rng = np.random.default_rng() if rng is None else rng
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    order = np.argsort(t)
    t, y = t[order], y[order]
    dt = float(np.median(np.diff(t)))
    if dt <= 0 or not np.isfinite(dt):
        return rng.permutation(y)
    grid = np.arange(t[0], t[-1] + 0.5 * dt, dt)
    yg = np.interp(grid, t, y)
    ygr = phase_randomize(yg, rng)
    return np.interp(t, grid, ygr)


def block_bootstrap(y, block: int, rng=None):
    """Moving-block bootstrap for autocorrelated light curves."""
    rng = np.random.default_rng() if rng is None else rng
    y = np.asarray(y, float)
    n = y.size
    block = max(2, min(int(block), n // 2))
    starts = rng.integers(0, max(n - block, 1), size=int(np.ceil(n / block)))
    return np.concatenate([y[s:s + block] for s in starts])[:n]


def max_statistic_surrogates(y, stat_fn, n_boot=200, method="phase", block=None, seed=42, t=None):
    """Distribution of the maximum detection statistic under a noise null."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(int(n_boot)):
        if method == "phase":
            yb = phase_randomize_uneven(t, y, rng) if t is not None else phase_randomize(y, rng)
        elif method == "block":
            yb = block_bootstrap(y, block or max(2, y.size // 20), rng)
        else:
            yb = rng.permutation(y)
        out.append(float(stat_fn(yb)))
    return np.array(out)


def fap_from_surrogates(value: float, surrogates) -> tuple[float, float]:
    s = np.asarray(surrogates, float)
    s = s[np.isfinite(s)]
    if s.size == 0 or not np.isfinite(value):
        return float("nan"), float("nan")
    p = (1.0 + np.sum(s >= value)) / (s.size + 1.0)
    sigma = sigma_from_p(p)
    return float(p), sigma


# --------------------------------------------------------------------- helpers
def cluster_peaks(freq, power, n_max=5, min_sep_bins=2):
    """Local maxima sorted by power, separated by ``min_sep_bins`` bins."""
    freq = np.asarray(freq, float)
    power = np.asarray(power, float)
    idx = np.where((power[1:-1] > power[:-2]) & (power[1:-1] >= power[2:]))[0] + 1
    order = idx[np.argsort(power[idx])[::-1]]
    keep = []
    for i in order:
        if all(abs(i - j) > min_sep_bins for j in keep):
            keep.append(int(i))
        if len(keep) >= n_max:
            break
    return [(float(freq[i]), float(power[i]), int(i)) for i in keep]


def weighted_mean(values, errors):
    v = np.asarray(values, float)
    e = np.asarray(errors, float)
    good = np.isfinite(v) & np.isfinite(e) & (e > 0)
    if good.sum() == 0:
        return float(np.mean(v)), float("nan")
    w = 1.0 / e[good] ** 2
    return float(np.sum(w * v[good]) / np.sum(w)), float(np.sqrt(1.0 / np.sum(w)))


def sigma_to_fap(sigma: float) -> float:
    """One-sided Gaussian tail probability ``norm.sf(sigma)``."""
    return p_from_sigma(abs(float(sigma)))


def fap_to_sigma(p: float) -> float:
    """One-sided Gaussian-equivalent significance ``norm.isf(p)``."""
    return sigma_from_p(p)
