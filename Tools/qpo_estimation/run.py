"""QPOEstimation: Whittle-likelihood evidence for a QPO plus red noise.

This adapter uses the upstream QPOEstimation likelihood and priors with bilby's
nested sampling.  It compares:

* null: red noise + white noise;
* QPO: red noise + white noise + a Lorentzian QPO.

The evidence difference is the Bayes factor.  The posterior gives the QPO
frequency, width and integrated amplitude (converted to fractional rms).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from Tools import common
from pipeline import statistics


def run(lc, meta, cfg, warnings):
    import bilby
    from QPOEstimation.likelihood import WhittleLikelihood
    from QPOEstimation.prior.psd import get_full_prior, get_red_noise_prior

    class NullWhittle(WhittleLikelihood):
        @property
        def model(self):
            return np.zeros_like(self.frequencies)

    counts = np.asarray(lc.counts(), float)
    if counts.size % 2:
        counts = counts[:-1]
    dt = float(lc.dt)
    freq, power, nph = statistics.leahy_pds(counts, dt)
    fmin, fmax = lc.freq_range(cfg.get("f_min_hz"), cfg.get("f_max_hz"))
    keep = (freq >= fmin) & (freq <= fmax)
    freq, power = freq[keep], power[keep]
    max_bins = int(cfg.get("max_bins", 1200))
    if power.size > max_bins:
        idx = np.linspace(0, power.size - 1, max_bins).astype(int)
        freq, power = freq[idx], power[idx]
    mask = np.arange(freq.size)
    f0_guess = float(meta.get("expected_qpo_hz") or freq[np.argmax(power)])
    nlive = int(cfg.get("nlive", 150))
    tmp = Path(cfg["_out"]) / "_qpoestimation"
    tmp.mkdir(parents=True, exist_ok=True)

    like_qpo = WhittleLikelihood(freq, power, mask, noise_model="red_noise")
    prior_qpo = get_full_prior(noise_model="red_noise", frequencies=freq)
    # Keep the expensive frequency prior around the data's natural band but
    # narrow enough for a single QPO search.
    prior_qpo["log_frequency"] = bilby.core.prior.Uniform(
        np.log(max(2 * (freq[1] - freq[0]), fmin)), np.log(fmax), name="log_frequency")
    prior_qpo["log_width"] = bilby.core.prior.Uniform(
        np.log(freq[1] - freq[0]), np.log(0.25 * fmax), name="log_width")
    prior_qpo._resolve_conditions()
    res_qpo = bilby.run_sampler(
        likelihood=like_qpo, priors=prior_qpo, sampler=cfg.get("sampler", "dynesty"),
        nlive=nlive, outdir=str(tmp), label="qpo", save=False, print_progress=False,
        verbose=False, clean=True)

    like_null = NullWhittle(freq, power, mask, noise_model="red_noise")
    prior_null = get_red_noise_prior()
    res_null = bilby.run_sampler(
        likelihood=like_null, priors=prior_null, sampler=cfg.get("sampler", "dynesty"),
        nlive=nlive, outdir=str(tmp), label="null", save=False, print_progress=False,
        verbose=False, clean=True)

    logbf = float(res_qpo.log_evidence - res_null.log_evidence)
    post = res_qpo.posterior
    logf = float(np.median(post["log_frequency"]))
    f0 = float(np.exp(logf))
    logwidth = float(np.median(post["log_width"]))
    width = float(np.exp(logwidth))
    logamp = float(np.median(post["log_amplitude"]))
    amp = float(np.exp(logamp))
    # QPOEstimation's amplitude is in its PSD model units; do not pretend it is
    # a calibrated fractional rms.  The PDS fit provides that number.
    rms = None
    rms90 = None
    verdict = ("decisive" if logbf > 5 else "strong" if logbf > 2.5 else
               "moderate" if logbf > 1 else "inconclusive")
    out = Path(cfg["_out"])
    art = {"posterior": "qpoestimation_posterior.csv"}
    try:
        post.to_csv(out / art["posterior"], index=False)
    except Exception:
        art.pop("posterior", None)
    payload = {
        "log_bayes_factor": logbf,
        "log_evidence_qpo": float(res_qpo.log_evidence),
        "log_evidence_null": float(res_null.log_evidence),
        "verdict": verdict,
        "frequency_hz": f0, "frequency_err_hz": (float(np.quantile(np.exp(post["log_frequency"]), 0.84)) -
                                                  float(np.quantile(np.exp(post["log_frequency"]), 0.16))) / 2,
        "width_hz": width, "quality_factor": f0 / (2 * width) if width > 0 else None,
        "amplitude_psd_units": amp, "rms_fraction": None,
    }
    (out / "qpoestimation.json").write_text(json.dumps(payload, indent=2) + "\n")
    art["result"] = "qpoestimation.json"
    detected = bool(logbf > 5.0)
    return {
        "method": {"name": "QPOEstimation Whittle likelihood + bilby",
                   "implementation": "upstream QPOEstimation, pinned commit",
                   "bins_used": int(freq.size), "nlive": nlive,
                   "significance": "Bayes factor from nested sampling",
                   "models": ["red_noise+white", "red_noise+white+Lorentzian"],
                   "note": "amplitude is QPOEstimation PSD units; use pds_lorentz for fractional rms"},
        "qpo": {"detected": detected, "n_candidates": 1,
                "best": {"frequency_hz": f0, "frequency_err_hz": payload["frequency_err_hz"],
                         "period_s": 1.0 / f0 if f0 else None,
                         "fwhm_hz": 2 * width, "quality_factor": payload["quality_factor"],
                         "rms_fraction": None, "significance_sigma": float(np.sqrt(max(2 * logbf, 0.0))),
                         "significance_method": "nested-sampling Bayes factor",
                         "log_bayes_factor": logbf, "bayes_verdict": verdict,
                         "detected": detected},
                "candidates": [{"frequency_hz": f0, "log_bayes_factor": logbf}]},
        "model": {"null": {"log_evidence": float(res_null.log_evidence)},
                  "alternative": {"log_evidence": float(res_qpo.log_evidence)},
                  "comparison": {"log_bayes_factor": logbf, "verdict": verdict}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("qpo_estimation", run, description=__doc__, version="upstream ba3a75f")


if __name__ == "__main__":
    main()
