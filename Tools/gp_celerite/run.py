"""Gaussian-process red noise versus a quasi-periodic kernel (celerite2).

The null is a damped random walk (DRW); the alternative adds a damped
oscillation ``a exp(-c t) cos(2 pi f t)``.  This is the standard modern test for
unevenly sampled AGN/optical/radio light curves, where a Fourier PDS is not
available.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy import optimize, stats

from Tools import common
from pipeline import statistics


def _prepare(lc, max_points):
    t, y = np.asarray(lc.time, float), np.asarray(lc.rate, float)
    e = lc.error if lc.error is not None else np.full_like(y, np.nan)
    good = np.isfinite(t) & np.isfinite(y)
    t, y = t[good], y[good]
    e = np.asarray(e, float)[good] if e is not None else np.full_like(y, np.nan)
    e = np.where(np.isfinite(e) & (e > 0), e, np.nan)
    if np.all(np.isnan(e)):
        e = np.full_like(y, np.nanstd(y) * 0.1)
    e = np.where(np.isfinite(e), e, np.nanmedian(e))
    if y.size > max_points:
        # A contiguous segment preserves the sampling; binning would lower the
        # Nyquist frequency and can delete the QPO.
        start = (y.size - max_points) // 2
        sl = slice(start, start + max_points)
        t, y, e = t[sl], y[sl], e[sl]
    return t, y, e


def _gp_loglike(params, t, y, e, dp, with_qpo):
    from celerite2 import GaussianProcess, terms

    log_a, log_c, log_j = params[:3]
    a, c = np.exp(np.clip(log_a, -30, 20)), np.exp(np.clip(log_c, -30, 10))
    kernel = terms.RealTerm(a=a, c=c)
    if with_qpo:
        log_aq, log_cq, f = params[3:6]
        aq = np.exp(np.clip(log_aq, -30, 20))
        cq = np.exp(np.clip(log_cq, -30, 10))
        kernel = kernel + terms.ComplexTerm(a=aq, b=0.0, c=cq, d=2 * np.pi * f)
    jit = np.exp(np.clip(log_j, -30, 10))
    gp = GaussianProcess(kernel, mean=dp["mean"], tensors=False)
    gp.compute(t, yerr=np.sqrt(e ** 2 + jit ** 2))
    return float(gp.log_likelihood(y - dp["mean"]))


def _fit(t, y, e, dp, with_qpo, f_guess, fmin, fmax, seed):
    n = 3 + (3 if with_qpo else 0)
    rng = np.random.default_rng(seed)
    var = float(np.var(y)) or 1.0
    p0 = [np.log(var), np.log(1.0 / (0.2 * (t[-1] - t[0]))), np.log(0.05 * np.sqrt(var))]
    best = None
    starts = 3 if with_qpo else 2
    for i in range(starts):
        p = list(p0)
        if i > 0:
            p = [v + rng.normal(0, 0.5) for v in p]
        if with_qpo:
            p += [np.log(0.1 * var + 1e-8) + 0.5 * i, np.log(2 * np.pi * 0.2 / max(f_guess, 1e-9)),
                  float(np.clip(f_guess * (1 + 0.1 * (i - 1)), fmin, fmax))]
        bounds = [(-30, 20), (-30, 10), (-30, 10)]
        if with_qpo:
            bounds += [(-30, 20), (-30, 10), (fmin, fmax)]
        res = optimize.minimize(lambda p: -_gp_loglike(p, t, y, e, dp, with_qpo),
                                np.array(p, float), method="L-BFGS-B", bounds=bounds,
                                options={"maxiter": 600, "ftol": 1e-10})
        if best is None or res.fun < best.fun:
            best = res
    return best


def _hessian(func, x, rel=1e-3):
    x = np.asarray(x, float); n = x.size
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


def _gp_loglike_fixed(params, t, y, e, dp, f):
    from celerite2 import GaussianProcess, terms
    log_a, log_c, log_j, log_aq, log_cq = params
    kernel = (terms.RealTerm(a=np.exp(np.clip(log_a, -30, 20)), c=np.exp(np.clip(log_c, -30, 10)))
              + terms.ComplexTerm(a=np.exp(np.clip(log_aq, -30, 20)), b=0.0,
                                  c=np.exp(np.clip(log_cq, -30, 10)), d=2 * np.pi * f))
    jit = np.exp(np.clip(log_j, -30, 10))
    gp = GaussianProcess(kernel, mean=dp["mean"], tensors=False)
    gp.compute(t, yerr=np.sqrt(e ** 2 + jit ** 2))
    return float(gp.log_likelihood(y - dp["mean"]))


def _fit_fixed(t, y, e, dp, f, seed):
    rng = np.random.default_rng(seed)
    var = float(np.var(y)) or 1.0
    p0 = [np.log(var), np.log(1.0 / (0.2 * (t[-1] - t[0]))), np.log(0.05 * np.sqrt(var)),
          np.log(0.1 * var + 1e-8), np.log(2 * np.pi * 0.2 / max(f, 1e-9))]
    bounds = [(-30, 20), (-30, 10), (-30, 10), (-30, 20), (-30, 10)]
    best = None
    for i in range(3):
        p = [v + (0 if i == 0 else rng.normal(0, 0.5)) for v in p0]
        res = optimize.minimize(lambda q: -_gp_loglike_fixed(q, t, y, e, dp, f),
                                np.array(p, float), method="L-BFGS-B", bounds=bounds,
                                options={"maxiter": 600, "ftol": 1e-10})
        if best is None or res.fun < best.fun:
            best = res
    return best


def run(lc, meta, cfg, warnings):
    t, y, e = _prepare(lc, int(cfg.get("max_points", 20000)))
    if t.size < 30:
        raise ValueError("too few points for a GP fit")
    dp = {"mean": float(np.average(y, weights=1.0 / e ** 2))}
    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    # Seed the QPO frequency from a PDS (regular data) or a fast periodogram.
    if lc.regular and t.size == len(lc):
        from pipeline import statistics
        ff, pp, _ = statistics.leahy_pds(lc.counts(), lc.dt)
        band = (ff >= fmin) & (ff <= fmax)
        f_guess = float(ff[band][np.argmax(pp[band])]) if band.any() else float(np.sqrt(fmin * fmax))
    else:
        from astropy.timeseries import LombScargle
        ls = LombScargle(t, y, e)
        ff, pp = ls.autopower(method="fast", samples_per_peak=5, minimum_frequency=fmin,
                              maximum_frequency=fmax)
        f_guess = float(ff[np.argmax(pp)])

    fixed_f = cfg.get("frequency_hz")
    null = _fit(t, y, e, dp, False, f_guess, fmin, fmax, int(cfg.get("seed", 42)))
    if fixed_f:
        fixed_f = float(fixed_f)
        alt = _fit_fixed(t, y, e, dp, fixed_f, int(cfg.get("seed", 43)))
        n = t.size
        k0, k1 = 3, 5
    else:
        alt = _fit(t, y, e, dp, True, f_guess, fmin, fmax, int(cfg.get("seed", 43)))
        n = t.size
        k0, k1 = 3, 6
    ln0, ln1 = -float(null.fun), -float(alt.fun)
    bic0 = k0 * np.log(n) - 2 * ln0
    bic1 = k1 * np.log(n) - 2 * ln1
    dBIC = float(bic0 - bic1)
    dlnL = float(ln1 - ln0)
    dof = 3 if not fixed_f else 2
    p = 0.5 * stats.chi2.sf(max(2 * dlnL, 0.0), dof)
    sigma = statistics.sigma_from_p(p) if p < 1 else 0.0
    f0 = float(fixed_f) if fixed_f else (float(alt.x[5]) if alt.success else f_guess)
    aq = float(np.exp(np.clip(alt.x[3], -30, 20)))
    rms = float(np.sqrt(max(aq, 0.0)) / abs(dp["mean"])) if dp["mean"] else None
    rms_err = None
    try:
        H = _hessian(lambda p: -_gp_loglike(p, t, y, e, dp, True), alt.x)
        cov = np.linalg.inv(H)
        if cov[3, 3] > 0 and aq > 0 and dp["mean"]:
            sig_aq = aq * float(np.sqrt(cov[3, 3]))
            rms_err = sig_aq / (2 * np.sqrt(aq) * abs(dp["mean"]))
    except Exception:
        pass
    upper = None
    if rms is not None:
        upper = {"frequency_hz": f0,
                 "rms_fraction_90": float(max(rms + 1.282 * (rms_err or 0.0), 0.0)),
                 "method": "GP covariance (90% one-sided)",
                 "confidence": 0.90}
    detected = bool(sigma >= 3.0 and dBIC > 0)
    if not np.isfinite(f0) or not (fmin <= f0 <= fmax):
        f0 = f_guess
    out = Path(cfg["_out"])
    art = {}
    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(7.2, 3.8), dpi=140)
            ax.errorbar(t, y, yerr=e, fmt=".", ms=2, lw=0.4, color="#334155", alpha=0.6)
            ax.set_xlabel("Time [s]")
            ax.set_ylabel("Rate")
            ax.set_title(f"GP QPO candidate: {f0:.4g} Hz")
            fig.tight_layout()
            fig.savefig(out / "gp_fit.png")
            plt.close(fig)
            art["figure"] = "gp_fit.png"
        except Exception:
            warnings.append("GP figure could not be rendered")
    return {
        "method": {"name": "celerite2 GP: DRW vs DRW+damped oscillator",
                   "null_kernel": "RealTerm(a, c) (DRW)",
                   "qpo_kernel": "ComplexTerm(a, 0, c, 2*pi*f)",
                   "n_points_used": int(t.size), "frequency_fixed_hz": fixed_f or None,
                   "frequency_grid": {"f_min_hz": fmin, "f_max_hz": fmax},
                   "significance": "likelihood ratio (3 dof) + Delta BIC"},
        "qpo": {"detected": detected, "n_candidates": 1,
                "best": {"frequency_hz": f0, "frequency_err_hz": float(1.0 / lc.duration),
                         "period_s": float(1 / f0) if f0 else None,
                         "rms_fraction": rms, "rms_err": rms_err,
                         "quality_factor": None, "upper_limit": upper,
                         "significance_sigma": sigma,
                         "log10_fap": float(np.log10(max(p, 1e-300))),
                         "significance_method": "likelihood ratio + Delta BIC",
                         "delta_bic": dBIC, "detected": detected},
                "candidates": [{"frequency_hz": f0, "delta_bic": dBIC}]},
        "model": {"null": {"params": [float(v) for v in null.x], "loglike": ln0, "bic": float(bic0)},
                  "alternative": {"params": [float(v) for v in alt.x], "loglike": ln1, "bic": float(bic1)},
                  "comparison": {"delta_bic": dBIC, "delta_loglike": dlnL, "bayes_factor": None}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("gp_celerite", run, description=__doc__, version=common.package_version("celerite2"))


if __name__ == "__main__":
    main()
