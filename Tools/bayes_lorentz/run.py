"""Nested-sampling evidence for a Lorentzian QPO on a red-noise PDS."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from Tools import common
from pipeline import statistics


def _decimate(freq, power, m, target=800):
    """Average neighbouring PDS bins; summed powers stay Gamma-distributed."""
    k = max(1, int(np.ceil(freq.size / target)))
    n = (freq.size // k) * k
    f = freq[:n].reshape(-1, k).mean(axis=1)
    p = power[:n].reshape(-1, k).sum(axis=1)
    return f, p, m * k


def run(lc, meta, cfg, warnings):
    import dynesty
    from scipy import stats

    counts = lc.counts()
    dt = lc.dt
    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    if lc.meta.get("gti") and not lc.regular:
        freq, power, m, mean_rate = statistics.gapped_fractional_pds(
            lc.time, counts, dt, lc.meta["gti"],
            segment_length_s=cfg.get("segment_length_s"),
            expected_qpo_hz=lc.meta.get("expected_qpo_hz"))
        nseg = int(m)
        warnings.append("gapped PDS: segments averaged inside GTIs; no zero filling")
    else:
        nseg = int(cfg.get("n_segments", 16))
        nseg = min(nseg, max(1, counts.size // 20))
        freq, power, m, mean_rate = statistics.averaged_fractional_pds(counts, dt, nseg)
    floor = statistics.poisson_floor(m, mean_rate)
    keep = (freq >= fmin) & (freq <= fmax)
    freq, power = freq[keep], power[keep]
    if freq.size < 30:
        raise ValueError("too few PDS bins for evidence sampling")
    # The maximum-likelihood line parameters are measured on the undecimated
    # PDS: bin averaging blurs a narrow Lorentzian and biases the integrated rms.
    raw_null, raw_qpo, _ = statistics.fit_qpo_psd(
        freq, power, m=m, null="auto", floor=floor)
    freq_d, power_d, m_d = _decimate(freq, power, m, int(cfg.get("max_bins", 600)))
    fref = float(freq_d[0])
    seed = int(cfg.get("seed", 42))

    # Adaptive prior: a fast PDS fit tells us whether a follow-up Bayesian
    # search is warranted.  With a candidate, restrict the frequency/width
    # prior to the line; without one, use a broad prior and a cheap sampler.
    pds_null, pds_qpo = raw_null, raw_qpo
    pds_summary = statistics.qpo_summary_from_fits(pds_null, pds_qpo)
    candidate = bool(pds_summary["detected"] and
                     (pds_summary["delta_bic"] or 0) > float(cfg.get("candidate_delta_bic", 10)))
    qfit = float(pds_qpo.params.get("q", 8.0))
    if candidate and cfg.get("adaptive_prior", True):
        f0c = float(pds_qpo.params["f0"])
        hwhm = f0c / (2 * max(qfit, 1e-3))
        f_lo_prior = max(fmin, f0c - 5 * hwhm)
        f_hi_prior = min(fmax, f0c + 5 * hwhm)
        # A decohered/broad QPO can be wider than the frequentist prefit:
        # allow Q to drop to 0.5 so the Lorentzian can integrate the wings.
        q_lo, q_hi = max(0.5, qfit / 4), min(100.0, qfit * 4)
        nlive = int(cfg.get("nlive_candidate", 250))
        dlogz = float(cfg.get("dlogz_candidate", 0.5))
        maxiter = int(cfg.get("maxiter_candidate", 3000))
    else:
        f_lo_prior, f_hi_prior = fmin, fmax
        q_lo, q_hi = 1.0, 100.0
        nlive = int(cfg.get("nlive", 150))
        dlogz = float(cfg.get("dlogz", 1.5))
        maxiter = int(cfg.get("maxiter", 2500))
    warnings.append(
        f"PDS prefit: detected={pds_summary['detected']}, "
        f"f0={pds_qpo.params.get('f0'):.6g} Hz, dBIC={pds_summary['delta_bic']:.3g}; "
        f"adaptive_prior={bool(candidate and cfg.get('adaptive_prior', True))}")

    def loglike_null(p):
        amp, alpha = 10 ** p[0], p[1]
        model = floor + statistics.red_powerlaw(freq_d, amp, alpha, fref)
        return statistics.psd_loglike(power_d, model, m_d)

    def loglike_qpo(p):
        amp, alpha = 10 ** p[0], p[1]
        f0, logq, rms = p[2], p[3], p[4]
        q = 10 ** logq
        hwhm = f0 / (2 * q)
        peak = rms ** 2 / (np.pi * hwhm) if hwhm > 0 else 0.0
        model = (floor + statistics.red_powerlaw(freq_d, amp, alpha, fref)
                 + peak * statistics.lorentzian(freq_d, f0, hwhm))
        return statistics.psd_loglike(power_d, model, m_d)

    def ptform_null(u):
        return [(-6 + 9 * u[0]), 4.0 * u[1]]

    import math as _math

    def ptform_qpo(u):
        # log-uniform rms prior: a scale parameter should not be uniform over
        # three decades, which biases the posterior high.
        return [(-6 + 9 * u[0]), 4.0 * u[1],
                f_lo_prior + (f_hi_prior - f_lo_prior) * u[2],
                _math.log10(q_lo) + (_math.log10(q_hi) - _math.log10(q_lo)) * u[3],
                10 ** (-3.0 + 3.0 * u[4])]

    results = {}
    for name, logl, ptf, ndim in (("null", loglike_null, ptform_null, 2),
                                  ("qpo", loglike_qpo, ptform_qpo, 5)):
        sampler = dynesty.NestedSampler(logl, ptf, ndim, nlive=nlive,
                                        sample=cfg.get("sample", "auto"),
                                        bound=cfg.get("bound", "multi"),
                                        rstate=np.random.default_rng(seed))
        sampler.run_nested(dlogz=dlogz, maxiter=maxiter, print_progress=False)
        res = sampler.results
        converged = bool(getattr(res, "niter", 0) < maxiter - 1)
        results[name] = {"logz": float(res.logz[-1]), "logzerr": float(res.logzerr[-1]),
                         "samples": res.samples, "logwt": res.logwt,
                         "niter": int(getattr(res, "niter", 0)), "converged": converged}
        warnings.append(
            f"{name} evidence: logZ={res.logz[-1]:.2f} +/- {res.logzerr[-1]:.2f} "
            f"({results[name]['niter']} iterations"
            f"{', maxiter reached' if not converged else ''})")

    logbf = results["qpo"]["logz"] - results["null"]["logz"]
    if logbf > 5:
        verdict = "decisive"
    elif logbf > 2.5:
        verdict = "strong"
    elif logbf > 1:
        verdict = "moderate"
    else:
        verdict = "inconclusive"
    detected = bool(logbf > 5.0)

    # Posterior summary for the QPO parameters (importance weights).
    samp = results["qpo"]["samples"]
    wt = np.exp(results["qpo"]["logwt"] - np.max(results["qpo"]["logwt"]))
    wt /= wt.sum()
    def wquant(x, q=0.5):
        o = np.argsort(x); c = np.cumsum(wt[o])
        return float(np.interp(q, c, x[o]))
    f0 = wquant(samp[:, 2])
    q = 10 ** wquant(samp[:, 3])
    # dynesty returns prior-transformed samples, so samp[:, 4] is already the
    # physical rms (the log-uniform prior lives in ptform_qpo).  Applying the
    # transform again was a factor-of-two bias in earlier runs.
    rms_posterior = wquant(samp[:, 4])
    rms = float(pds_qpo.params.get("rms", rms_posterior))
    rms_err = pds_qpo.errors.get("rms")
    # One-sided 90% limit from the maximum-likelihood value and its error.
    # The posterior quantile is inflated by the line/continuum degeneracy and
    # would report a "limit" larger than the detected rms.
    if rms_err:
        rms_90 = float(rms + 1.2816 * rms_err)
    else:
        rms_90 = wquant(samp[:, 4], 0.90)
    f_q16, f_q84 = wquant(samp[:, 2], 0.16), wquant(samp[:, 2], 0.84)

    out = Path(cfg["_out"])
    np.savez(out / "posterior.npz", samples=samp, weights=wt)
    art = {"posterior": "posterior.npz"}
    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(6.4, 3.4), dpi=140)
            ax.hist(samp[:, 2], bins=60, weights=wt, color="#0ea5e9", alpha=0.8)
            ax.set_xlabel("QPO frequency [Hz]")
            ax.set_ylabel("posterior weight")
            fig.tight_layout()
            fig.savefig(out / "posterior_frequency.png")
            plt.close(fig)
            art["figure"] = "posterior_frequency.png"
        except Exception:
            warnings.append("posterior figure could not be rendered")

    return {
        "method": {"name": "dynesty nested sampling on the fractional PDS",
                   "n_segments": nseg, "n_bins_used": int(freq_d.size),
                   "effective_m": int(m_d), "nlive": nlive, "dlogz": dlogz,
                   "significance": "Bayes factor (evidence difference)",
                   "prior": {"f_min_hz": f_lo_prior, "f_max_hz": f_hi_prior,
                             "q_range": [q_lo, q_hi],
                             "conditional_on_pds": bool(candidate)},
                   "pds_prefit": {"detected": pds_summary["detected"],
                                  "frequency_hz": pds_qpo.params.get("f0"),
                                  "delta_bic": pds_summary["delta_bic"]}},
        "qpo": {"detected": detected, "n_candidates": 1,
                "best": {"frequency_hz": f0, "frequency_err_hz": (f_q84 - f_q16) / 2,
                         "period_s": float(1 / f0) if f0 else None,
                         "quality_factor": q, "rms_fraction": rms,
                         "rms_err": rms_err,
                         "rms_fraction_posterior": rms_posterior,
                         "upper_limit": {"frequency_hz": f0,
                                         "rms_fraction_90": float(rms_90),
                                         "method": "posterior 90% quantile",
                                         "confidence": 0.90},
                         "significance_sigma": float(np.sqrt(max(2 * logbf, 0.0))),
                         "log10_fap": None,
                         "significance_method": "nested-sampling Bayes factor",
                         "log_bayes_factor": float(logbf),
                         "bayes_verdict": verdict,
                         "delta_bic": None, "detected": detected},
                "candidates": [{"frequency_hz": f0, "log_bayes_factor": float(logbf)}]},
        "model": {"null": {"logz": results["null"]["logz"], "logzerr": results["null"]["logzerr"],
                            "niter": results["null"]["niter"], "converged": results["null"]["converged"]},
                  "alternative": {"logz": results["qpo"]["logz"], "logzerr": results["qpo"]["logzerr"],
                                  "niter": results["qpo"]["niter"], "converged": results["qpo"]["converged"]},
                  "comparison": {"log_bayes_factor": float(logbf), "verdict": verdict}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("bayes_lorentz", run, description=__doc__, version=common.package_version("dynesty"))


if __name__ == "__main__":
    main()
