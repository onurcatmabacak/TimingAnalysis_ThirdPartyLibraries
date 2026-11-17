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
    nseg = int(cfg.get("n_segments", 16))
    nseg = min(nseg, max(1, counts.size // 20))
    freq, power, m, mean_rate = statistics.averaged_fractional_pds(counts, dt, nseg)
    floor = statistics.poisson_floor(m, mean_rate)
    keep = (freq >= fmin) & (freq <= fmax)
    freq, power = freq[keep], power[keep]
    if freq.size < 30:
        raise ValueError("too few PDS bins for evidence sampling")
    freq_d, power_d, m_d = _decimate(freq, power, m, int(cfg.get("max_bins", 600)))
    fref = float(freq_d[0])
    nlive = int(cfg.get("nlive", 250))
    dlogz = float(cfg.get("dlogz", 0.5))
    seed = int(cfg.get("seed", 42))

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

    def ptform_qpo(u):
        # log-uniform rms prior: a scale parameter should not be uniform over
        # three decades, which biases the posterior high.
        return [(-6 + 9 * u[0]), 4.0 * u[1],
                fmin + (fmax - fmin) * u[2],
                2.0 * u[3], 10 ** (-3.0 + 3.0 * u[4])]

    results = {}
    for name, logl, ptf, ndim in (("null", loglike_null, ptform_null, 2),
                                  ("qpo", loglike_qpo, ptform_qpo, 5)):
        sampler = dynesty.NestedSampler(logl, ptf, ndim, nlive=nlive, rstate=np.random.default_rng(seed))
        sampler.run_nested(dlogz=dlogz, print_progress=False)
        res = sampler.results
        results[name] = {"logz": float(res.logz[-1]), "logzerr": float(res.logzerr[-1]),
                         "samples": res.samples, "logwt": res.logwt}
        warnings.append(f"{name} evidence: logZ={res.logz[-1]:.2f} +/- {res.logzerr[-1]:.2f}")

    logbf = results["qpo"]["logz"] - results["null"]["logz"]
    if logbf > 5:
        verdict = "decisive"
    elif logbf > 2.5:
        verdict = "strong"
    elif logbf > 1:
        verdict = "moderate"
    else:
        verdict = "inconclusive"
    detected = bool(logbf > 2.5)

    # Posterior summary for the QPO parameters (importance weights).
    samp = results["qpo"]["samples"]
    wt = np.exp(results["qpo"]["logwt"] - np.max(results["qpo"]["logwt"]))
    wt /= wt.sum()
    def wquant(x, q=0.5):
        o = np.argsort(x); c = np.cumsum(wt[o])
        return float(np.interp(q, c, x[o]))
    f0 = wquant(samp[:, 2])
    q = 10 ** wquant(samp[:, 3])
    # samp[:, 4] is the unit-cube coordinate; the prior is log-uniform in rms.
    rms = 10 ** (-3.0 + 3.0 * wquant(samp[:, 4]))
    rms_lo = 10 ** (-3.0 + 3.0 * wquant(samp[:, 4], 0.16))
    rms_hi = 10 ** (-3.0 + 3.0 * wquant(samp[:, 4], 0.84))
    f_lo, f_hi = wquant(samp[:, 2], 0.16), wquant(samp[:, 2], 0.84)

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
                   "significance": "Bayes factor (evidence difference)"},
        "qpo": {"detected": detected, "n_candidates": 1,
                "best": {"frequency_hz": f0, "frequency_err_hz": (f_hi - f_lo) / 2,
                         "period_s": float(1 / f0) if f0 else None,
                         "quality_factor": q, "rms_fraction": rms,
                         "rms_err": (rms_hi - rms_lo) / 2.0,
                         "significance_sigma": float(np.sqrt(max(2 * logbf, 0.0))),
                         "log10_fap": None,
                         "significance_method": "nested-sampling Bayes factor",
                         "log_bayes_factor": float(logbf),
                         "bayes_verdict": verdict,
                         "delta_bic": None, "detected": detected},
                "candidates": [{"frequency_hz": f0, "log_bayes_factor": float(logbf)}]},
        "model": {"null": {"logz": results["null"]["logz"], "logzerr": results["null"]["logzerr"]},
                  "alternative": {"logz": results["qpo"]["logz"], "logzerr": results["qpo"]["logzerr"]},
                  "comparison": {"log_bayes_factor": float(logbf), "verdict": verdict}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("bayes_lorentz", run, description=__doc__, version=common.package_version("dynesty"))


if __name__ == "__main__":
    main()
