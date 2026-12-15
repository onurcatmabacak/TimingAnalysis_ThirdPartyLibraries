"""XRONOS 6.0 ``powspec`` power density spectrum on the canonical light curve.

This is the HEASoft/XRONOS reference PDS path, now container-first: the
``powspec`` executable and its HEASoft runtime come from the official ``heasoft:v6.37.1``
image layer, the adapter only prepares an XRONOS-compatible light curve, runs
the task, averages the per-interval RESULTS tables, and fits the resulting
fractional-rms PDS with the *shared* bent-null + Lorentzian maximum-likelihood
model from :mod:`pipeline.statistics`.

Normalisation (the part that is easy to get wrong)
--------------------------------------------------
XRONOS ``powspec`` has no ``norm`` parameter -- that spelling is from the old
XSPEC command.  The hidden parameter is ``normalization`` and, read from
``$HEADAS/help/powspec.html`` and verified in the image, it means:

``0``  raw, divided by the number of good newbins per interval;
``1``  scaled so the white-noise level predicted by the input ERROR column is 2;
``2``  fractional rms, power in (rms/mean)^2/Hz (the expected white-noise level
       ``2/mean_rate`` must be subtracted before quoting an rms);
``-1``/``-2`` the same two with the expected white noise already subtracted.

Only ``normalization=2`` is portable and matches this repository's canonical
fractional-rms PDS (white-noise floor ``2/mean_rate`` before dead-time
correction); it is the default here.  For the RXTE PCA the fit floor is
dead-time corrected with ``statistics.poisson_floor(..., dead_time_s=10 us,
rate_samples=interval_rates, n_pcu=N)``: the per-window ``2*<1/r>`` convention
times ``1 - 2*(r_mean/N)*tau``.  The dead-time rate is the per-PCU rate (a
summed stream of N PCUs is suppressed by ``1 - 2*(R/N)*tau``, i.e. 0.2-1.2% at
0.5-3.07 kcts/s total for N=5, not the literal total-rate 1.0-6.1%).  N comes
from the ``N_PCU`` light-curve header (written by ``pipeline/xronos_survey.py``:
unique PCUID 0-4, or 5 for PCUID=255 merged files), then the config, then 5.
A floor-vs-measured-PDS guard warns and retries with the uncorrected floor if
the floor is below the measured white level or the null fit fails.  If the
configuration asks for the Leahy-style branch (``norm: "leahy"``), the task is run with
``normalization=1`` and the result is converted to fractional rms by dividing
by the mean count rate -- with an explicit warning, because
``normalization=1`` is only exactly Leahy when the ERROR column is an exact
noise model.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
from pathlib import Path

import numpy as np
from astropy.io import fits

from Tools import common
from pipeline import statistics

POWSPEC = "powspec"
# XRONOS `normalization` -> human label.  Keys are lower-case config spellings.
_NORMALIZATION = {
    "2": ("2", "fractional rms (XRONOS normalization=2)"),
    "frac": ("2", "fractional rms (XRONOS normalization=2)"),
    "fractional": ("2", "fractional rms (XRONOS normalization=2)"),
    "fractional_rms": ("2", "fractional rms (XRONOS normalization=2)"),
    "rms": ("2", "fractional rms (XRONOS normalization=2)"),
    "1": ("1", "Leahy-style (XRONOS normalization=1, converted by the mean rate)"),
    "leahy": ("1", "Leahy-style (XRONOS normalization=1, converted by the mean rate)"),
}
# The XRONOS RESULTS table produced by powspec.
_RESULTS_COLUMNS = ("FREQUENCY", "POWER")


# ------------------------------------------------------------------- helpers
def _pow2_nearest(n: float) -> int:
    """Nearest power of two (XRONOS forces the newbins/interval to a power of 2)."""
    n = max(float(n), 32.0)
    return int(2 ** round(math.log2(n)))


def _pow2_floor(n: float) -> int:
    """Largest power of two that does not exceed ``n`` (min 32).

    A fixed ``nbint`` must never round *up* above the light curve: for a light
    curve shorter than the requested window the nearest power of two can be
    larger than the data and the FFT interval cannot be formed (the five short
    4U 1728-34 256 s observations).  Flooring to the largest fitting window
    lets those observations run at the shorter window and records it in the
    envelope.
    """
    n = max(float(n), 32.0)
    return int(2 ** math.floor(math.log2(n)))


def choose_nbint(n_bins: int, cfg: dict) -> int:
    """Newbins per interval: the configured value, else derived from n_segments."""
    if cfg.get("nbint"):
        nbint = int(cfg["nbint"])
        if nbint < 32 or nbint & (nbint - 1):
            raise ValueError(f"nbint must be a power of two >= 32 for the XRONOS FFT, got {nbint}")
        return min(nbint, _pow2_floor(n_bins))
    n_segments = max(1, int(cfg.get("n_segments") or 16))
    return min(_pow2_nearest(n_bins / n_segments), _pow2_floor(n_bins))


def choose_nintfm(cfg: dict) -> int:
    nintfm = int(cfg.get("nintfm") or 1)
    if nintfm < 1:
        raise ValueError(f"nintfm must be >= 1, got {nintfm}")
    return nintfm


def normalization_flag(cfg: dict) -> tuple[str, str]:
    """Return ``(powspec normalization flag, label)`` for the configured norm."""
    value = str(cfg.get("norm", "frac")).strip().lower()
    try:
        return _NORMALIZATION[value]
    except KeyError:
        raise ValueError(
            f"unsupported norm={value!r}: use 'frac' (XRONOS normalization=2, the "
            "portable fractional-rms PDS) or 'leahy' (normalization=1, converted by "
            "the mean rate)") from None


def normalise_power(power, mean_rate: float, norm_label: str, warnings: list[str]):
    """Convert the XRONOS PDS to fractional-rms units for the shared fit."""
    power = np.asarray(power, dtype=float)
    if norm_label.startswith("fractional"):
        return power
    warnings.append(
        "norm='leahy': XRONOS normalization=1 scales the spectrum by the input "
        "ERROR column, so it is only exactly Leahy when that column is an exact "
        "noise model; converted to fractional rms by dividing by the mean count "
        "rate. The default 'frac' path (normalization=2) is the portable one.")
    if not np.isfinite(mean_rate) or mean_rate <= 0:
        raise ValueError("cannot convert a Leahy-normalised PDS without a positive mean rate")
    return power / float(mean_rate)


def write_xronos_lc(lc, path: Path) -> Path:
    """Write an XRONOS-compatible FITS light curve from the canonical product.

    XRONOS selects the first three columns as Time / Y-axis / Y-error, so the
    column order is part of the contract.  Times are seconds from the start of
    the light curve; the canonical PRODUCT's time unit is irrelevant here.
    """
    t = np.asarray(lc.time, dtype=float)
    dt = float(lc.dt)
    if t.size < 64:
        raise ValueError(f"need at least 64 bins for a PDS, got {t.size}")
    t0 = float(t[0])
    rate = np.asarray(lc.rate, dtype=float)
    counts = np.asarray(lc.counts(), dtype=float)
    error = np.asarray(lc.error, dtype=float) if lc.error is not None else np.sqrt(np.maximum(counts, 1.0)) / dt
    table = fits.BinTableHDU.from_columns([
        fits.Column(name="TIME", format="D", array=(t - t0).astype(float)),
        fits.Column(name="RATE", format="E", array=rate.astype(np.float32)),
        fits.Column(name="ERROR", format="E", array=error.astype(np.float32)),
    ], name="RATE")
    table.header["TSTART"] = 0.0
    table.header["TSTOP"] = float(t[-1] - t0 + dt)
    table.header["TIMEDEL"] = dt
    table.header["TUNIT1"] = "s"
    table.header["TUNIT2"] = "counts/s"
    table.header["TUNIT3"] = "counts/s"
    table.header["TELESCOP"] = str(lc.meta.get("telescope") or "SYNTH").upper()
    table.header["INSTRUME"] = str(lc.meta.get("instrument") or "SYNTH").upper()
    primary = fits.PrimaryHDU()
    primary.header["TSTART"] = 0.0
    primary.header["TSTOP"] = float(t[-1] - t0 + dt)
    primary.header["TIMEDEL"] = dt
    hdul = fits.HDUList([primary, table])
    gti = lc.meta.get("gti")
    if gti:
        try:
            hdul.append(fits.BinTableHDU.from_columns([
                fits.Column(name="START", format="D", array=np.asarray([float(a) - t0 for a, _ in gti])),
                fits.Column(name="STOP", format="D", array=np.asarray([float(b) - t0 for _, b in gti])),
            ], name="GTI"))
        except Exception:
            pass
    path = Path(path)
    hdul.writeto(path, overwrite=True)
    return path


def _invoke(cmd: list[str], timeout: float) -> tuple[subprocess.CompletedProcess, str]:
    """Run a command without a tty; retry through ``script`` if FTOOLS wants one."""
    env = dict(os.environ)
    env.setdefault("PFCLOBBER", "1")
    res = subprocess.run(cmd, capture_output=True, text=True, env=env,
                         stdin=subprocess.DEVNULL, timeout=timeout, check=False)
    text = (res.stdout or "") + (res.stderr or "")
    if res.returncode != 0 and ("redirect prompts" in text.lower() or "/dev/tty" in text):
        # Same workaround as ftgetmodeldata on a non-interactive session: give
        # the FTOOL a pseudo-tty instead of failing on the prompt redirect.
        wrapped = ["script", "-q", "-e", "-c", " ".join(cmd), "/dev/null"]
        res = subprocess.run(wrapped, capture_output=True, text=True, env=env,
                             stdin=subprocess.DEVNULL, timeout=timeout, check=False)
        text = (res.stdout or "") + (res.stderr or "")
    return res, text


def run_powspec(lc_path: Path, out_path: Path, *, dtnb: float, nbint: int, nintfm: int,
                normalization: str, log_path: Path, timeout: float = 3600.0) -> str:
    """Run the XRONOS task and return its captured log."""
    cmd = [
        POWSPEC,
        f"cfile1={lc_path}",
        f"dtnb={dtnb:.12g}",
        f"nbint={int(nbint)}",
        f"nintfm={int(nintfm)}",
        "rebin=0",
        "window=-",
        "plot=no",
        f"outfile={out_path}",
        "clobber=yes",
        f"normalization={normalization}",
        "tchat=10",
    ]
    res, text = _invoke(cmd, timeout=timeout)
    text = f"$ {' '.join(cmd)}\n{text}"
    Path(log_path).write_text(text)
    if res.returncode != 0:
        tail = text.strip().splitlines()[-12:]
        raise RuntimeError(f"powspec failed (exit {res.returncode}): " + " | ".join(tail))
    if not Path(out_path).exists():
        raise RuntimeError(f"powspec reported success but did not write {out_path}")
    return text


def read_results(path: Path) -> tuple[np.ndarray, np.ndarray, dict]:
    """Read and interval-average a XRONOS ``powspec`` RESULTS FITS file.

    Returns ``(frequency_hz, averaged_power, meta)`` where ``meta`` carries the
    number of frames (one frame is one interval when ``nintfm=1``), the per-frame
    mean count rates from the ``AVRGE_1`` header keyword, and the XRONOS version
    string from ``CREATOR``.
    """
    path = Path(path)
    with fits.open(path, memmap=True) as hdul:
        frames = [hdu for hdu in hdul[1:]
                  if hdu.data is not None and all(c in hdu.data.names for c in _RESULTS_COLUMNS)]
        if not frames:
            raise ValueError(f"{path}: no XRONOS RESULTS extension with {'/'.join(_RESULTS_COLUMNS)}")
        freq = np.asarray(frames[0].data["FREQUENCY"], dtype=float)
        powers = [np.asarray(h.data["POWER"], dtype=float) for h in frames]
        n = min(p.size for p in powers)
        if n < 8:
            raise ValueError(f"{path}: RESULTS tables have too few frequency bins ({n})")
        freq = freq[:n]
        power = np.mean([p[:n] for p in powers], axis=0)
        rates = []
        for h in frames:
            a = h.header.get("AVRGE_1")
            try:
                a = float(a)
            except (TypeError, ValueError):
                continue
            if np.isfinite(a) and a > 0:
                rates.append(a)
        creator = str(frames[0].header.get("CREATOR", "")).strip()
    meta = {
        "n_frames": len(frames),
        "mean_rate": float(np.mean(rates)) if rates else float("nan"),
        "interval_rates": [float(v) for v in rates],
        "creator": creator,
        "xronos_version": "6.0" if "xronos6.0" in creator.replace(" ", "") else None,
    }
    return freq, power, meta


# ----------------------------------------------------------------------- fit
def analyse_pds(freq, power, *, m: int, mean_rate: float, f_min: float, f_max: float,
                cfg: dict, warnings: list[str], dead_time_s: float = 0.0,
                rate_samples=None, n_pcu: float = 5.0) -> dict:
    """Fit the shared bent-null + Lorentzian model to an averaged fractional-rms PDS.

    Kept separate from the subprocess so the parsing/normalisation and the fit
    can be unit-tested without Docker.  ``dead_time_s`` and ``rate_samples``
    are passed through to :func:`pipeline.statistics.poisson_floor`; the
    default ``dead_time_s=0`` keeps synthetic/reference calls unchanged, while
    :func:`run` passes the PCA value, the per-interval rates and the PCU count
    (the dead-time rate is the per-PCU rate ``R/n_pcu``).
    """
    freq = np.asarray(freq, dtype=float)
    power = np.asarray(power, dtype=float)
    floor = statistics.poisson_floor(m, mean_rate, dead_time_s=dead_time_s,
                                     rate_samples=rate_samples, n_pcu=n_pcu)
    keep = (freq >= f_min) & (freq <= f_max)
    if keep.sum() < 8:
        raise ValueError(f"only {int(keep.sum())} PDS bins in {f_min}..{f_max} Hz")
    freq, power = freq[keep], power[keep]
    guard = statistics.floor_guard(floor, freq, power)
    floor_warnings: list[str] = []
    if guard["warn"]:
        floor_warnings.append(
            "dead-time floor below measured white level "
            f"(floor/median={guard['floor_over_median']:.3f}, "
            f"floor/tail_mean={guard['floor_over_tail_mean']:.3f})")

    # Fine-resolution PDS (long FFT windows): a broad line is below the per-bin
    # noise, so the residual-bin seeds are blind to it.  Use the multi-scale
    # matched filter from pipeline.broadline to supply (f0, Q, rms) starts.
    qpo_seeds = None
    df = float(np.median(np.diff(freq))) if freq.size > 1 else 0.0
    if df < 0.05:
        try:
            from pipeline.broadline import broad_excess
            excess = broad_excess(freq, power, int(m), float(f_min), float(f_max),
                                  n_candidates=3)
            starts = [s for s in excess.get("seeds", [])
                      if float(s.get("snr", 0.0) or 0.0) >= 5.0]
            if starts:
                qpo_seeds = [(float(s["frequency_hz"]), float(s["quality_factor"]),
                              float(s["rms_fraction"])) for s in starts[:3]]
                warnings.append(
                    f"fine-df PDS (df={df:.5f} Hz): appended {len(qpo_seeds)} broad-line "
                    "seeds from pipeline.broadline.broad_excess (SNR >= 5)")
        except Exception as exc:  # noqa: BLE001 - seeding must never break the tool
            warnings.append(f"broad-line seeding skipped: {type(exc).__name__}: {exc}")

    null_fit, qpo_fit, family = statistics.fit_qpo_psd(
        freq, power, m=int(m), null=cfg.get("null_model", "auto"),
        n_starts=int(cfg.get("n_starts", 4)), floor=floor, qpo_seeds=qpo_seeds)
    floor_used = float(floor)
    if guard["warn"] or not null_fit.success:
        safe_floor = statistics.poisson_floor(m, mean_rate)
        null2, qpo2, fam2 = statistics.fit_qpo_psd(
            freq, power, m=int(m), null=cfg.get("null_model", "auto"),
            n_starts=int(cfg.get("n_starts", 4)), floor=safe_floor,
            qpo_seeds=qpo_seeds)
        floor_warnings.append(
            f"null fit {'failed' if not null_fit.success else 'guard-triggered'}; "
            f"retried with uncorrected floor {safe_floor:.5e} (was {floor:.5e})")
        # A guard-triggered floor is not allowed to drive the fit: prefer the
        # safe-floor solution whenever the retry succeeds.  Without a guard
        # warning, only replace a failed null fit when the retry improves it.
        if guard["warn"]:
            use_retry = bool(null2.success) or (
                null2.loglike > null_fit.loglike)
        else:
            use_retry = bool(null2.success and null2.loglike > null_fit.loglike)
        if use_retry:
            null_fit, qpo_fit, family = null2, qpo2, fam2
            floor_used = float(safe_floor)
    summary = statistics.qpo_summary_from_fits(null_fit, qpo_fit)
    warnings.extend(floor_warnings)
    if not qpo_fit.success or not null_fit.success:
        warnings.append("one of the PSD fits did not converge; treat the numbers as indicative")

    fref = float(freq[0])
    model_curve = statistics.qpo_model(freq, qpo_fit, null_fit, family, fref, floor)
    null_curve = statistics.null_model(freq, null_fit, family, fref, floor)

    resid = power - null_curve
    peaks = statistics.cluster_peaks(freq, resid, n_max=int(cfg.get("n_candidates", 5)))
    candidates = [{"frequency_hz": float(f0), "excess_power": float(r0), "power": float(power[i]),
                   "significance_sigma": None} for f0, r0, i in peaks]
    q = qpo_fit.params
    best = dict(summary)
    best["power"] = float(power[np.argmin(np.abs(freq - q["f0"]))]) if np.isfinite(q["f0"]) else None
    return {
        "freq": freq, "power": power, "floor": float(floor), "m": int(m),
        "mean_rate": float(mean_rate), "dead_time_s": float(dead_time_s),
        "n_pcu": float(n_pcu), "floor_used": float(floor_used),
        "floor_guard": guard, "floor_warnings": floor_warnings,
        "null_fit": null_fit, "qpo_fit": qpo_fit,
        "family": family, "summary": summary, "candidates": candidates, "best": best,
        "null_curve": null_curve, "model_curve": model_curve,
    }


def run(lc, meta, cfg, warnings):
    out = Path(cfg["_out"])
    out.mkdir(parents=True, exist_ok=True)

    norm_flag, norm_label = normalization_flag(cfg)
    dtnb = float(cfg.get("dtnb") or lc.dt)
    if dtnb + 1e-12 < lc.dt:
        raise ValueError(f"dtnb={dtnb} s is shorter than the canonical bin time {lc.dt} s")
    if abs(dtnb / lc.dt - round(dtnb / lc.dt)) > 1e-6:
        warnings.append(f"dtnb={dtnb} is not an integer multiple of the light-curve bin {lc.dt}; "
                        "XRONOS will round it")
    requested_nbint = int(cfg.get("nbint") or 0)
    nbint = choose_nbint(len(lc), cfg)
    if requested_nbint and nbint < requested_nbint:
        warnings.append(
            f"nbint reduced from {requested_nbint} to {nbint} to fit {len(lc)} bins "
            f"(window {nbint * lc.dt:.3g} s)")
    nintfm = choose_nintfm(cfg)
    n_intervals = len(lc) // nbint
    if n_intervals < 1:
        raise ValueError(f"nbint={nbint} does not fit in {len(lc)} bins")
    if n_intervals > int(cfg.get("max_intervals", 5000)):
        raise ValueError(f"{n_intervals} intervals is too many; increase nbint")

    lcfile = write_xronos_lc(lc, out / "_xronos_input.fits")
    raw = out / "_xronos_powspec.fits"
    log_path = out / "xronos_powspec.log"
    run_powspec(lcfile, raw, dtnb=dtnb, nbint=nbint, nintfm=nintfm,
                normalization=norm_flag, log_path=log_path,
                timeout=float(cfg.get("timeout_s", 3600)))

    freq, power, pmeta = read_results(raw)
    raw.unlink(missing_ok=True)
    for tmp in out.glob("_xronos_input*"):
        tmp.unlink(missing_ok=True)

    mean_rate = pmeta["mean_rate"]
    if not np.isfinite(mean_rate) or mean_rate <= 0:
        mean_rate = float(np.asarray(lc.counts()).sum() / (len(lc) * lc.dt))
        warnings.append("XRONOS AVRGE_1 missing; mean count rate taken from the light curve")
    power = normalise_power(power, mean_rate, norm_label, warnings)

    f_min, f_max = lc.freq_range(cfg.get("f_min_hz", cfg.get("fmin")),
                                 cfg.get("f_max_hz", cfg.get("fmax")))
    n_averaged = int(pmeta["n_frames"]) * nintfm
    # RXTE PCA dead time: configurable, default 10 us (Belloni's prescription).
    dead_time_s = float(cfg.get("dead_time_s", 10e-6))
    rate_samples = pmeta.get("interval_rates") or None
    # PCU count: from the light-curve header written by pipeline/xronos_survey.py,
    # else the config, else the all-PCU merged default (5).
    n_pcu = float(cfg.get("n_pcu") or lc.meta.get("n_pcu") or 5.0)
    fit = analyse_pds(freq, power, m=n_averaged, mean_rate=mean_rate,
                      f_min=max(f_min, float(freq[0])), f_max=min(f_max, float(freq[-1])),
                      cfg=cfg, warnings=warnings, dead_time_s=dead_time_s,
                      rate_samples=rate_samples, n_pcu=n_pcu)
    freq, power = fit["freq"], fit["power"]
    summary, family, q = fit["summary"], fit["family"], fit["qpo_fit"].params

    if pmeta.get("xronos_version") != "6.0":
        warnings.append(f"XRONOS version could not be confirmed from the output header ({pmeta.get('creator')!r})")

    art = {
        "periodogram": common.save_series(out, "periodogram", {"frequency_hz": freq, "power": power}),
        "psd_model": common.save_series(out, "psd_model",
                                        {"frequency_hz": freq, "null": fit["null_curve"],
                                         "qpo": fit["model_curve"]}),
        "xronos_log": log_path.name,
        "xronos_powspec": "xronos_powspec.json",
    }
    (out / "xronos_powspec.json").write_text(json.dumps(common.json_safe({
        "creator": pmeta["creator"], "xronos_version": pmeta["xronos_version"],
        "normalization": norm_flag, "normalization_label": norm_label,
        "dtnb_s": dtnb, "nbint": nbint, "nintfm": nintfm, "n_frames": pmeta["n_frames"],
        "n_averaged_spectra": n_averaged, "mean_rate": mean_rate,
        "frequency_range_hz": [float(freq[0]), float(freq[-1])],
        "df_hz": float(np.median(np.diff(freq))),
        "interval_rates": pmeta["interval_rates"],
    }), indent=2, sort_keys=True) + "\n")
    if cfg.get("figure", True):
        fig = common.plot_periodogram(out, freq, power, q["f0"],
                                      ylabel="Fractional rms power", model=fit["model_curve"])
        if fig:
            art["figure"] = fig

    method = {
        "name": "XRONOS 6.0 powspec PDS + shared Lorentzian fit",
        "normalization": norm_label,
        "xronos_version": pmeta["xronos_version"],
        "powspec_creator": pmeta["creator"],
        "dtnb_s": dtnb, "nbint": nbint, "nintfm": nintfm,
        "n_segments": int(n_averaged), "n_frames": int(pmeta["n_frames"]),
        "frequency_grid": {"f_min_hz": float(freq[0]), "f_max_hz": float(freq[-1]),
                           "n": int(freq.size), "df_hz": float(np.median(np.diff(freq)))},
        "likelihood": "Gamma(shape=m, scale=model/m) for averaged fractional powers",
        "poisson_floor": fit["floor"], "mean_rate": fit["mean_rate"],
        "dead_time_s": fit["dead_time_s"],
        "n_pcu": fit["n_pcu"],
        "poisson_floor_used": fit["floor_used"],
        "floor_guard": fit["floor_guard"],
        "rate_samples_used": len(rate_samples) if rate_samples else 0,
        "significance": (
            "one-sided Gaussian-equivalent LRT "
            "(boundary-corrected p=0.5*chi2.sf(2*dlnL, k_extra), "
            "sigma=norm.isf(p)) + Delta BIC"),
        "null_family": family,
    }
    return {
        "method": method,
        "qpo": {"detected": bool(summary["detected"]), "n_candidates": len(fit["candidates"]),
                "best": fit["best"], "candidates": fit["candidates"]},
        "model": {"null": {**fit["null_fit"].info(), "family": family},
                  "alternative": fit["qpo_fit"].info(),
                  "comparison": {"delta_bic": summary["delta_bic"],
                                 "delta_aic": summary["delta_aic"],
                                 "delta_loglike": summary["delta_loglike"],
                                 "bayes_factor": None}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("xronos_pds", run, description=__doc__, version="XRONOS 6.0")


if __name__ == "__main__":
    main()
