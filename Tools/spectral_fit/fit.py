"""Forward-folding X-ray spectral fit with an OGIP RMF and ARF.

This is the no-HEASoft, response-aware alternative to the XSPEC fitter
(``qpo/xspec_fit`` on the official HEASoft image; XRONOS ``powspec`` is a
separate PDS task).  The model is folded through the instrument response and
compared with the observed PHA counts using a Poisson (Cash) likelihood; no
HEASoft installation is required.
"""
from __future__ import annotations

import numpy as np
from scipy import optimize, stats

from pipeline import statistics

SQRT2PI = np.sqrt(2.0 * np.pi)


def model_flux(energy, params, ebreak=2.0):
    """Broken power law plus a Gaussian line, in photons cm^-2 s^-1 keV^-1."""
    log_a_s, gamma_s, log_a_h, gamma_h, log_n, mu, log_sigma = params
    e = np.asarray(energy, float)
    soft = 10.0 ** log_a_s * np.power(np.maximum(e, 1e-6), -gamma_s)
    hard = 10.0 ** log_a_h * np.power(np.maximum(e, 1e-6), -gamma_h)
    cont = np.where(e < ebreak, soft, hard)
    sigma = 10.0 ** log_sigma
    line = 10.0 ** log_n * np.exp(-0.5 * ((e - mu) / sigma) ** 2) / (sigma * SQRT2PI)
    return cont + line


def _projection(matrix, arf, energ_lo, energ_hi):
    de = np.maximum(np.asarray(energ_hi, float) - np.asarray(energ_lo, float), 0.0)
    weighted = np.asarray(matrix, float) * (np.asarray(arf, float) * de)[None, :]
    return weighted


def expected_counts(params, *, exposure, projection, energy, ebreak=2.0):
    return exposure * (projection @ model_flux(energy, params, ebreak))


def cash_stat(params, counts, *, exposure, projection, energy, ebreak=2.0):
    model = expected_counts(params, exposure=exposure, projection=projection,
                            energy=energy, ebreak=ebreak)
    model = np.maximum(model, 1e-30)
    return float(2.0 * np.sum(model - counts * np.log(model)))


def _initial(counts, exposure, arf, energ_lo, energ_hi, ebreak=2.0):
    de = np.maximum(energ_hi - energ_lo, 1e-6)
    e_mid = 0.5 * (energ_lo + energ_hi)
    flux = counts / np.maximum(exposure * arf * de, 1e-30)
    soft = (e_mid >= 0.5) & (e_mid < ebreak) & (arf > 0)
    hard = (e_mid >= ebreak) & (e_mid <= 10.0) & (arf > 0)
    a_s = float(np.median(flux[soft])) if soft.any() else 1e-3
    a_h = float(np.median(flux[hard])) if hard.any() else 1e-3
    return np.array([np.log10(max(a_s, 1e-8)), 1.0,
                     np.log10(max(a_h, 1e-8)), 1.0,
                     -6.0, 6.4, -1.0], float)


def _hessian(func, x, rel=2e-3):
    x = np.asarray(x, float)
    n = x.size
    h = np.maximum(np.abs(x) * rel, 1e-5)
    hess = np.zeros((n, n))
    f0 = func(x)
    for i in range(n):
        for j in range(i, n):
            xpp, xpm, xmp, xmm = x.copy(), x.copy(), x.copy(), x.copy()
            xpp[i] += h[i]; xpp[j] += h[j]
            xpm[i] += h[i]; xpm[j] -= h[j]
            xmp[i] -= h[i]; xmp[j] += h[j]
            xmm[i] -= h[i]; xmm[j] -= h[j]
            hess[i, j] = hess[j, i] = (func(xpp) - func(xpm) - func(xmp) + func(xmm)) / (4 * h[i] * h[j])
    return hess, f0


def fit_spectrum(counts, *, exposure, matrix, arf, energ_lo, energ_hi,
                 ebreak=2.0, n_restarts=3, seed=1):
    """Fit one PHA spectrum; return parameters, errors and integrated fluxes."""
    counts = np.asarray(counts, float)
    energy = 0.5 * (energ_lo + energ_hi)
    projection = _projection(matrix, arf, energ_lo, energ_hi)
    p0 = _initial(counts, exposure, arf, energ_lo, energ_hi, ebreak)
    bounds = [(-20, 10), (-2, 5), (-20, 10), (-2, 5), (-20, 5), (1.0, 11.0), (-4, 1)]
    rng = np.random.default_rng(seed)
    best = None
    for i in range(max(1, n_restarts)):
        p = p0.copy()
        if i:
            p[:4] += rng.normal(0, 0.3, 4)
            p[5] = np.clip(p[5] + rng.normal(0, 0.3), 1.0, 11.0)
        def objective(q):
            return cash_stat(q, counts, exposure=exposure, projection=projection,
                             energy=energy, ebreak=ebreak)

        res = optimize.minimize(objective, p, method="L-BFGS-B", bounds=bounds,
                                options={"maxiter": 4000, "ftol": 1e-10})
        if best is None or res.fun < best.fun:
            best = res
    params = best.x
    hess, f0 = _hessian(lambda q: cash_stat(q, counts, exposure=exposure,
                                             projection=projection, energy=energy,
                                             ebreak=ebreak), params)
    try:
        cov = np.linalg.inv(hess)
        err = np.sqrt(np.clip(np.diag(cov), 0, None))
    except np.linalg.LinAlgError:
        cov = np.full((params.size, params.size), np.nan)
        err = np.full(params.size, np.nan)
    log_a_s, gamma_s, log_a_h, gamma_h, log_n, mu, log_sigma = params

    def integrate(log_a, gamma, lo, hi):
        a = 10.0 ** log_a
        if abs(gamma - 1.0) < 1e-6:
            return a * np.log(hi / lo)
        return a * (hi ** (1 - gamma) - lo ** (1 - gamma)) / (1 - gamma)

    soft_flux = integrate(log_a_s, gamma_s, 0.5, min(ebreak, 2.0))
    hard_flux = integrate(log_a_h, gamma_h, ebreak, 10.0)
    line_flux = 10.0 ** log_n
    # Flux errors from the parameter covariance (delta method, diagonal terms).
    def flux_err(log_a, gamma, cov_index, lo, hi):
        jac = np.zeros(params.size)
        a = 10.0 ** log_a
        if abs(gamma - 1.0) < 1e-6:
            val = a * np.log(hi / lo)
            jac[cov_index] = val * np.log(10.0)
            jac[cov_index + 1] = 0.0
        else:
            val = a * (hi ** (1 - gamma) - lo ** (1 - gamma)) / (1 - gamma)
            jac[cov_index] = val * np.log(10.0)
            deriv = a * (hi ** (1 - gamma) * (-np.log(hi)) - lo ** (1 - gamma) * (-np.log(lo))) / (1 - gamma) \
                + a * (hi ** (1 - gamma) - lo ** (1 - gamma)) / (1 - gamma) ** 2
            jac[cov_index + 1] = deriv
        var = float(jac @ cov @ jac)
        return float(np.sqrt(max(var, 0.0))) if np.isfinite(var) else float("nan")

    return {
        "params": {"log_a_soft": float(log_a_s), "gamma_soft": float(gamma_s),
                   "log_a_hard": float(log_a_h), "gamma_hard": float(gamma_h),
                   "log_line_norm": float(log_n), "line_centroid_kev": float(mu),
                   "line_sigma_kev": float(10.0 ** log_sigma)},
        "param_errors": {k: (float(v) if np.isfinite(v) else None) for k, v in zip(
            ["log_a_soft", "gamma_soft", "log_a_hard", "gamma_hard",
             "log_line_norm", "line_centroid_kev", "log_line_sigma"], err)},
        "statistic": float(best.fun),
        "dof": int(np.count_nonzero(counts) - params.size),
        "soft_flux": float(soft_flux),
        "soft_flux_err": flux_err(log_a_s, gamma_s, 0, 0.5, min(ebreak, 2.0)),
        "hard_flux": float(hard_flux),
        "hard_flux_err": flux_err(log_a_h, gamma_h, 2, ebreak, 10.0),
        "line_flux": float(line_flux),
        "line_flux_err": float(10.0 ** log_n * np.log(10.0) * err[4]) if np.isfinite(err[4]) else float("nan"),
        "converged": bool(best.success),
    }


def fit_phase_curve(phase, values, errors):
    """Weighted fundamental fit; returns amplitude, phase and a chi-square test."""
    phase = np.asarray(phase, float)
    values = np.asarray(values, float)
    errors = np.asarray(errors, float)
    good = np.isfinite(values) & np.isfinite(errors) & (errors > 0)
    phase, values, errors = phase[good], values[good], errors[good]
    if values.size < 4:
        raise ValueError("need at least four phase bins")
    design = np.column_stack([np.ones_like(phase), np.cos(2 * np.pi * phase),
                              np.sin(2 * np.pi * phase)])
    w = 1.0 / errors ** 2
    cov = np.linalg.inv(design.T @ (w[:, None] * design))
    coef = cov @ (design.T @ (w * values))
    model = design @ coef
    chi2 = float(np.sum(w * (values - model) ** 2))
    mean = float(np.average(values, weights=w))
    chi2_const = float(np.sum(w * (values - mean) ** 2))
    dof = max(values.size - 3, 1)
    p_const = float(stats.chi2.sf(max(chi2_const - chi2, 0.0), 2))
    sigma = statistics.sigma_from_p(p_const) if p_const < 1 else 0.0
    amp = float(np.hypot(coef[1], coef[2]))
    amp_err = float(np.sqrt(max(cov[1, 1] + cov[2, 2], 0.0)))
    phase_rad = float(np.arctan2(-coef[2], coef[1]))
    return {
        "mean": mean,
        "amplitude": amp,
        "amplitude_err": amp_err,
        "phase_rad": phase_rad,
        "rms_fraction": float(amp / (np.sqrt(2.0) * abs(mean))) if mean else float("nan"),
        "rms_fraction_err": float(amp_err / (np.sqrt(2.0) * abs(mean))) if mean else float("nan"),
        "chi2": chi2,
        "chi2_constant": chi2_const,
        "dof": dof,
        "p_constant": p_const,
        "significance_sigma": sigma,
    }
