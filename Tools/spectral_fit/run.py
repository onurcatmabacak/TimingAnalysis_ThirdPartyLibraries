"""RMF/ARF-aware phase-resolved spectroscopy of QPO phase bins.

The timing layer writes one PHA spectrum per QPO phase bin.  This tool folds a
broken-power-law plus Gaussian-line model through the instrument response,
fits every phase bin with a Poisson likelihood, and then fits the fundamental
to the phase dependence of the soft flux, hard flux and line flux.

That recovers the phase-resolved spectral modulation (rms and soft/hard lag)
without HEASoft/XSPEC.  A real analysis should supply the mission RMF and ARF
in the config; synthetic event lists get an ideal diagonal response.
"""
from __future__ import annotations

import glob
import json
from pathlib import Path

import numpy as np

from Tools import common
from Tools.spectral_fit.fit import fit_phase_curve, fit_spectrum
from Tools.spectral_fit.response import (read_arf, read_pha, read_rmf,
                                         write_diagonal_response)


def _files(pattern):
    return sorted(glob.glob(pattern))


def _align(counts, channel, n_chan):
    """Map PHA channel numbers onto the RMF channel axis.

    Channels outside the response are dropped (they carry no response), which is
    normal at the top of a PHA file.
    """
    out = np.zeros(n_chan, float)
    counts = np.asarray(counts, float)
    channel = np.asarray(channel, int)
    keep = (channel >= 0) & (channel < n_chan)
    if not keep.any():
        raise ValueError(f"no PHA channel fits the {n_chan}-channel response")
    out[channel[keep]] = counts[keep]
    return out


def run(lc, meta, cfg, warnings):
    out = Path(cfg["_out"]).resolve()
    pattern = cfg.get("phase_spectra_glob")
    if not pattern:
        base = cfg.get("phase_spectra_dir")
        if not base:
            raise ValueError("spectral_fit needs phase_spectra_dir or phase_spectra_glob in the config")
        pattern = str(common.ROOT / base / "phase_*.pha")
    files = _files(pattern)
    if not files:
        raise FileNotFoundError(f"no phase spectra matched {pattern}")
    rmf = cfg.get("rmf")
    arf = cfg.get("arf")
    response_dir = out / "response"
    if not rmf or not arf:
        rmf_path, arf_path = write_diagonal_response(response_dir / "ideal",
                                                     nchan=int(cfg.get("n_channels", 1000)),
                                                     area_cm2=float(cfg.get("area_cm2", 1000.0)))
        rmf = str(rmf_path.relative_to(common.ROOT))
        arf = str(arf_path.relative_to(common.ROOT))
        warnings.append("no RMF/ARF supplied: using an ideal diagonal response for synthetic PHA")
    matrix, e_lo, e_hi, _e_min, _e_max = read_rmf(common.ROOT / rmf)
    _arf_lo, _arf_hi, arf_vals = read_arf(common.ROOT / arf)
    if arf_vals.size != matrix.shape[1]:
        # Resample the ARF onto the RMF energy grid (step function).
        centers = 0.5 * (e_lo + e_hi)
        arf_centers = 0.5 * (_arf_lo + _arf_hi)
        arf_vals = np.interp(centers, arf_centers, arf_vals, left=0.0, right=0.0)
    ebreak = float(cfg.get("break_kev", 2.0))
    phase, soft, hard, line, soft_err, hard_err, line_err = [], [], [], [], [], [], []
    fits = []
    for i, path in enumerate(files):
        pha = read_pha(path)
        counts = _align(pha["counts"], pha["channel"], matrix.shape[0])
        fit = fit_spectrum(counts, exposure=pha["exposure"], matrix=matrix,
                           arf=arf_vals, energ_lo=e_lo, energ_hi=e_hi,
                           ebreak=ebreak, seed=700 + i)
        n_phase = len(files)
        phase.append((i + 0.5) / n_phase)
        soft.append(fit["soft_flux"]); soft_err.append(fit["soft_flux_err"])
        hard.append(fit["hard_flux"]); hard_err.append(fit["hard_flux_err"])
        line.append(fit["line_flux"]); line_err.append(fit["line_flux_err"])
        fit["file"] = Path(path).name
        fit["phase"] = phase[-1]
        fits.append(fit)

    soft_fit = fit_phase_curve(phase, soft, soft_err)
    hard_fit = fit_phase_curve(phase, hard, hard_err)
    line_err_arr = np.asarray(line_err, float)
    line_arr = np.asarray(line, float)
    line_ok = np.isfinite(line_err_arr) & (line_err_arr > 0) & (line_arr > 0)
    line_fit = (fit_phase_curve(phase, line_arr, line_err_arr)
                if int(line_ok.sum()) >= 4 else None)
    if line_fit is None:
        warnings.append("Gaussian line is unconstrained in this spectrum; line phase curve skipped")
    # phase_rad is the negative of the peak phase; positive = hard lags soft.
    lag_rad = float(-np.angle(np.exp(1j * (hard_fit["phase_rad"] - soft_fit["phase_rad"]))))
    lag_cycles = lag_rad / (2 * np.pi)

    truth = meta.get("truth") or {}
    recovered = {
        "soft_rms": soft_fit["rms_fraction"],
        "hard_rms": hard_fit["rms_fraction"],
        "lag_cycles": lag_cycles,
        "line_rms": None if line_fit is None else line_fit["rms_fraction"],
    }
    delta = {}
    for key, truth_key in (("soft_rms", "soft_rms"), ("hard_rms", "hard_rms"),
                           ("lag_cycles", "lag_cycles")):
        if truth.get(truth_key) is not None and recovered[key] is not None:
            delta[key] = float(recovered[key] - float(truth[truth_key]))

    payload = {
        "rmf": rmf, "arf": arf, "break_kev": ebreak,
        "n_phase_bins": len(files),
        "phase": phase,
        "soft_flux": soft, "soft_flux_err": soft_err,
        "hard_flux": hard, "hard_flux_err": hard_err,
        "line_flux": line, "line_flux_err": line_err,
        "bins": fits,
        "phase_curves": {"soft": soft_fit, "hard": hard_fit, "line": line_fit},
        "lag_cycles": lag_cycles, "lag_deg": float(np.degrees(lag_rad)),
        "recovered": recovered,
        "truth": truth,
        "delta_to_truth": delta,
        "detection": "diagnostic (phase-resolved spectroscopy, not a QPO search)",
    }
    (out / "spectral_fit.json").write_text(json.dumps(common.json_safe(payload), indent=2) + "\n")
    art = {"spectral_fit": "spectral_fit.json"}

    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, axes = plt.subplots(2, 1, figsize=(7.0, 5.6), dpi=140, sharex=True)
            ax = axes[0]
            ax.errorbar(phase, np.array(soft) / np.mean(soft), yerr=np.array(soft_err) / np.mean(soft),
                        fmt="o", color="#0ea5e9", label="0.5-2 keV")
            ax.errorbar(phase, np.array(hard) / np.mean(hard), yerr=np.array(hard_err) / np.mean(hard),
                        fmt="s", color="#f97316", label="2-10 keV")
            ax.set_ylabel("flux / mean")
            ax.legend(frameon=False, fontsize=8)
            axes[1].errorbar(phase, np.asarray(line) / max(np.mean(line), 1e-30),
                             yerr=np.asarray(line_err) / max(np.mean(line), 1e-30),
                             fmt="o", color="#22c55e")
            axes[1].set_xlabel("QPO phase")
            axes[1].set_ylabel("line flux / mean")
            fig.tight_layout()
            fig.savefig(out / "phase_spectra.png")
            plt.close(fig)
            art["figure"] = "phase_spectra.png"
        except Exception:
            warnings.append("phase-spectra figure could not be rendered")

    return {
        "method": {"name": "RMF/ARF forward-folded phase-resolved spectroscopy",
                   "family": "spectral_fit", "break_kev": ebreak,
                   "significance": "phase-curve chi-square (diagnostic)"},
        "qpo": {"detected": False, "n_candidates": 0, "best": None, "candidates": []},
        "model": {"spectral_fit": payload, "comparison": {
            "note": "phase-resolved spectral modulation, not a QPO detection",
            "delta_to_truth": delta}},
        "artifacts": art,
        "warnings": warnings,
    }


def main():
    common.run_main("spectral_fit", run, description=__doc__, version="1.0")


if __name__ == "__main__":
    main()
