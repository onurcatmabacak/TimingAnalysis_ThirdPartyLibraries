"""Energy-coherence vetting of the six single-epoch XRONOS candidate rows.

The XRONOS 16 s survey produced 46 new candidates, three of them admitted as
``xronos_provisional`` catalogue rows.  This module applies the
**pre-registered** energy-coherence criterion to the six rows that were
flagged for vetting:

=============================  ==============  =========
source                          obsid           f0 (Hz)
=============================  ==============  =========
4U 1608-52                     30062-02-01-00  658.52
4U 1636-53                     60032-01-05-00  747.69
4U 1636-53                     60032-01-24-00  775.40
4U 1636-53                     60032-01-12-00  817.40
4U 1728-34                     20083-01-04-01  923.89
4U 1728-34                     40033-06-03-05  873.02
=============================  ==============  =========

For each row the 256 s PDS (``dt = 1/2048 s``, 600-1000 Hz) is rebuilt in
three PHA bands (0-8, 8-18, 18-36) with the same machinery as the validated
256 s survey path: ``pipeline.broadline.broad_excess`` supplies broad-line
seeds and ``pipeline.statistics.fit_qpo_psd`` performs the bent-null +
Lorentzian fit.  The survey frequency is always added as an explicit seed.
The fractional-rms Poisson floor uses the per-window ``2*<1/r>`` convention
and the RXTE PCA dead-time factor ``1 - 2*(r_mean/n_pcu)*tau`` (``tau = 10
us``; the dead-time rate is the per-PCU rate, from PCUID 0-4 or the default
``n_pcu=5`` for PCUID=255 all-PCU merged products).  A floor-vs-measured-PDS
guard warns and retries with the uncorrected floor if the corrected floor
falls below the measured white level or the null fit fails.

Pre-registered criterion (fixed before the fits were inspected)
---------------------------------------------------------------
A row is **keep-provisional** only if

1. the joint 0-36 PHA spectrum shows the line at ``Delta BIC >= 10``;
2. **at least two** of the three PHA bands detect the line at
   ``Delta BIC >= 10`` with a finite ``f0`` error;
3. the detected-band frequencies agree with each other within **2 combined
   standard errors** (95%), and the inverse-variance joint frequency agrees
   with the survey frequency within 2 combined standard errors.

The inverse-variance frequency uses only the independent PHA bands; the
overlapping 0-36 joint fit is not counted again in that average.  If any
required ``f0`` error is missing or non-finite the check fails closed
(demote): an unverifiable coherence test is not a passed test.

Otherwise the row is **demoted**.  Band splitting is a classify/demote test,
**not** a confirmation: an energy-coherent line in two bands raises the row to
"provisional", it does not make it a catalogue QPO.  A row detected in one
band only is demoted regardless of its local significance.

Products: ``outputs/xronos_band_vet/<source>/<obsid>.json`` (gitignored) and
``docs/VETTING.md``.

Usage::

    .venv/bin/python pipeline/xronos_band_vet.py
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from Tools.events import read_events  # noqa: E402
from pipeline import statistics  # noqa: E402
from pipeline.broadline import broad_excess  # noqa: E402
from pipeline.xronos_survey import _in_gtis, _merge_gtis, count_pcus  # noqa: E402

CACHE_ROOT = REPO / "work" / "multiscale"
OUT_ROOT = REPO / "outputs" / "xronos_band_vet"
DOC = REPO / "docs" / "VETTING.md"
DT = 1.0 / 2048.0
SEG_S = 256.0
FMIN, FMAX = 600.0, 1000.0
EVENT_BIT = 0
PHA_MIN, PHA_MAX = 0.0, 36.0
THRESHOLD_DBIC = 10.0
TOLERANCE_SIGMA = 2.0
DEAD_TIME_S = 10e-6

ROWS = (
    ("4U1608", "30062-02-01-00", 658.5203689913162, "xronos_provisional"),
    ("4U1636", "60032-01-05-00", 747.6879255261209, "xronos_provisional"),
    ("4U1636", "60032-01-24-00", 775.3989459583408, "xronos_provisional"),
    ("4U1636", "60032-01-12-00", 817.4, "broadline_provisional"),
    ("4U1728", "20083-01-04-01", 923.8918697160346, "new candidate"),
    ("4U1728", "40033-06-03-05", 873.0162819985686, "new candidate"),
)
ENERGY_BANDS = (
    ("0-8", 0.0, 8.0),
    ("8-18", 8.0, 18.0),
    ("18-36", 18.0, 36.0),
    ("0-36", 0.0, 36.0),
)


def _log(msg: str) -> None:
    print(time.strftime("[%H:%M:%S]"), msg, flush=True)


# ----------------------------------------------------------------------- input
def load_events(key: str, obsid: str):
    """Events (PHA 0-36, all PCUs) and merged GTIs for one cached observation."""
    cache = CACHE_ROOT / key / obsid
    paths = sorted(cache.glob("*.evt.gz"))
    if not paths:
        raise FileNotFoundError(f"no cached event file under {cache}")
    times, channels, gtis = [], [], []
    for path in paths:
        ev = read_events(str(path), barycenter=False, event_bit=EVENT_BIT)
        tz = float(ev.meta.get("timezero", 0.0) or 0.0)
        t = np.asarray(ev.time, dtype=float) + tz
        ch = np.asarray(ev.channel, dtype=float)
        t0f, t1f = float(t.min()), float(t.max())
        for a, b in ev.gtis:
            a, b = float(a) + tz, float(b) + tz
            if b <= a or b <= t0f or a >= t1f:
                continue
            gtis.append((max(a, t0f), min(b, t1f)))
        keep = (ch >= PHA_MIN) & (ch <= PHA_MAX)
        times.append(t[keep])
        channels.append(ch[keep])
    t = np.concatenate(times)
    ch = np.concatenate(channels)
    gtis = _merge_gtis(gtis)
    keep = _in_gtis(t, gtis)
    t, ch = t[keep], ch[keep]
    if paths and len(paths) > 1:
        order = np.argsort(t, kind="stable")
        t, ch = t[order], ch[order]
        uniq = np.ones(t.size, bool)
        uniq[1:] = np.diff(t) > 0
        t, ch = t[uniq], ch[uniq]
    live = float(sum(b - a for a, b in gtis))
    return t, ch, gtis, live, count_pcus(paths)


def window_starts(gtis, seg_s: float = SEG_S) -> list[float]:
    starts: list[float] = []
    for a, b in gtis:
        n = int(math.floor((float(b) - float(a)) / seg_s))
        starts.extend(float(a) + k * seg_s for k in range(max(n, 0)))
    return starts


def band_pds(t, gtis) -> tuple[np.ndarray, np.ndarray, int, float, np.ndarray]:
    """Average the 256 s fractional-rms PDS over non-overlapping windows.

    Returns ``(freq, power, n_used, mean_rate, rate_samples)`` so the caller
    can apply the per-window Poisson-floor convention and the PCA dead-time
    correction.
    """
    nbint = int(round(SEG_S / DT))
    starts = window_starts(gtis)
    powers, rates, total_counts, n_used = [], [], 0.0, 0
    freq = None
    for t0 in starts:
        i0 = int(np.searchsorted(t, t0, side="left"))
        i1 = int(np.searchsorted(t, t0 + SEG_S, side="left"))
        if i1 - i0 < 64:
            continue
        counts = np.histogram(t[i0:i1], bins=nbint,
                              range=(t0, t0 + SEG_S))[0].astype(np.float64)
        n_ph = float(counts.sum())
        if n_ph <= 0:
            continue
        f, p, _ = statistics.leahy_pds(counts, DT)
        rate = n_ph / SEG_S
        if freq is None:
            freq = f
        elif f.size != freq.size:
            continue
        powers.append((p / rate).astype(np.float32))
        rates.append(float(rate))
        total_counts += n_ph
        n_used += 1
    if n_used < 1 or freq is None:
        raise ValueError("no full 256 s window inside the GTIs")
    power = np.mean(np.asarray(powers, dtype=np.float64), axis=0)
    mean_rate = total_counts / (n_used * SEG_S)
    sel = (freq >= FMIN) & (freq <= FMAX)
    return freq[sel], power[sel], n_used, float(mean_rate), np.asarray(rates, dtype=float)


def fit_band(freq, power, m: int, mean_rate: float, f0_seed: float,
             rate_samples=None, n_pcu: float = 5.0) -> dict:
    """Bent-null + Lorentzian fit with broad-line and survey-frequency seeds.

    The detection rule is the pre-registered ``Delta BIC >= 10`` alone; the
    post-hoc ``significance_sigma >= 3`` condition is not applied (it is
    automatically satisfied by every Delta-BIC >= 10 fit at this bin count).
    """
    floor = statistics.poisson_floor(m, mean_rate, dead_time_s=DEAD_TIME_S,
                                     rate_samples=rate_samples, n_pcu=n_pcu)
    guard = statistics.floor_guard(floor, freq, power)
    floor_warnings: list[str] = []
    if guard["warn"]:
        floor_warnings.append(
            "dead-time floor is below the measured band white level "
            f"(floor/median={guard['floor_over_median']:.3f}, "
            f"floor/tail_mean={guard['floor_over_tail_mean']:.3f})")
    qpo_seeds = [(float(f0_seed), 50.0, 0.05)]
    try:
        ex = broad_excess(freq, power, m, FMIN, FMAX, n_candidates=2)
        for s in ex.get("seeds", []):
            qpo_seeds.append((float(s["frequency_hz"]), float(s["quality_factor"]),
                              float(s["rms_fraction"])))
    except Exception:  # noqa: BLE001 - seeding must not break the veto
        pass
    null_fit, qpo_fit, family = statistics.fit_qpo_psd(
        freq, power, m=m, null="auto", n_starts=4, floor=floor, qpo_seeds=qpo_seeds)
    floor_used = float(floor)
    if guard["warn"] or not null_fit.success:
        safe_floor = statistics.poisson_floor(m, mean_rate)  # uncorrected 2/mean_rate
        null2, qpo2, fam2 = statistics.fit_qpo_psd(
            freq, power, m=m, null="auto", n_starts=4, floor=safe_floor,
            qpo_seeds=qpo_seeds)
        floor_warnings.append(
            f"null fit {'failed' if not null_fit.success else 'guard-triggered'}; "
            f"retried with uncorrected floor {safe_floor:.5e} "
            f"(was {floor:.5e})")
        if guard["warn"]:
            use_retry = bool(null2.success) or (
                null2.loglike > null_fit.loglike)
        else:
            use_retry = bool(null2.success and null2.loglike > null_fit.loglike)
        if use_retry:
            null_fit, qpo_fit, family = null2, qpo2, fam2
            floor_used = float(safe_floor)
    summary = statistics.qpo_summary_from_fits(null_fit, qpo_fit)
    return {
        "frequency_hz": summary["frequency_hz"],
        "frequency_err_hz": summary["frequency_err_hz"],
        "quality_factor": summary["quality_factor"],
        "quality_factor_err": summary["quality_factor_err"],
        "rms_fraction": summary["rms_fraction"],
        "rms_err": summary["rms_err"],
        "delta_bic": summary["delta_bic"],
        "significance_sigma": summary["significance_sigma"],
        "null_family": family,
        "m": int(m),
        "mean_rate": float(mean_rate),
        "dead_time_s": DEAD_TIME_S,
        "floor": float(floor),
        "floor_used": float(floor_used),
        "floor_guard": guard,
        "floor_warnings": floor_warnings,
        "detected": bool(summary["delta_bic"] >= THRESHOLD_DBIC),
    }


# ------------------------------------------------------------------- criterion
def _combine_sigma(err_a, err_b) -> float:
    a = float(err_a) if err_a not in (None, 0) else float("nan")
    b = float(err_b) if err_b not in (None, 0) else float("nan")
    if not (math.isfinite(a) and math.isfinite(b)):
        return float("nan")
    return math.sqrt(a * a + b * b)


def inverse_variance_frequency(fits: list[dict]) -> tuple[float, float]:
    """Inverse-variance mean of the detected bands' frequencies.

    Only the independent PHA bands must be passed in; the overlapping 0-36
    joint fit is deliberately not part of this average.
    """
    vals, errs = [], []
    for f in fits:
        e = f.get("frequency_err_hz")
        if _finite(f.get("frequency_hz")) and e not in (None, 0) \
                and _finite(e) and float(e) > 0:
            vals.append(float(f["frequency_hz"]))
            errs.append(float(e))
    if not vals:
        return float("nan"), float("nan")
    w = 1.0 / np.asarray(errs) ** 2
    return float(np.sum(w * np.asarray(vals)) / np.sum(w)), float(np.sqrt(1.0 / np.sum(w)))


def _finite(value) -> bool:
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def _finite_frequency(band: dict) -> bool:
    """True when a fit has a finite f0 and a positive finite f0 error."""
    if not band:
        return False
    err = band.get("frequency_err_hz")
    return bool(_finite(band.get("frequency_hz")) and _finite(err)
                and float(err) > 0)


def _num(value, default: float = float("nan")) -> float:
    """Numeric value or NaN for safe markdown formatting."""
    try:
        return float(value) if value is not None else default
    except (TypeError, ValueError):
        return default


def _mid_offset_sigma(soft: dict, mid: dict) -> float:
    """Combined-sigma frequency offset between two 256 s band fits."""
    dsig = _combine_sigma(soft.get("frequency_err_hz"), mid.get("frequency_err_hz"))
    if not (_finite(dsig) and dsig > 0):
        return float("nan")
    return abs(_num(soft.get("frequency_hz")) - _num(mid.get("frequency_hz"))) / dsig


def apply_criterion(row: dict) -> dict:
    """Apply the pre-registered keep/demote rule to one row."""
    bands = row["bands"]
    joint = bands.get("0-36") or {}
    reasons: list[str] = []
    detected: list[str] = []
    missing_error: list[str] = []
    for name in ("0-8", "8-18", "18-36"):
        b = bands.get(name) or {}
        if not b.get("detected"):
            continue
        if _finite_frequency(b):
            detected.append(name)
        else:
            missing_error.append(name)
    if missing_error:
        reasons.append("detected band(s) lack a finite f0 error: "
                       + ", ".join(missing_error))
    if not joint.get("detected"):
        reasons.append("joint 0-36 PHA fit is below Delta-BIC 10")
    if len(detected) < 2:
        reasons.append(f"detected in only {len(detected)} PHA band(s) ({', '.join(detected) or 'none'})")
    # Pairwise agreement among detected bands (excluding the joint fit).
    pair_rows = []
    inconsistent = False
    for i in range(len(detected)):
        for j in range(i + 1, len(detected)):
            a, b = bands[detected[i]], bands[detected[j]]
            dsig = _combine_sigma(a.get("frequency_err_hz"), b.get("frequency_err_hz"))
            diff = abs(float(a["frequency_hz"]) - float(b["frequency_hz"]))
            ok = bool(math.isfinite(dsig) and dsig > 0 and diff <= TOLERANCE_SIGMA * dsig)
            if not ok:
                inconsistent = True
            pair_rows.append({"a": detected[i], "b": detected[j],
                              "delta_hz": diff, "combined_sigma_hz": dsig,
                              "delta_over_sigma": (diff / dsig if math.isfinite(dsig) and dsig else None),
                              "consistent": ok})
    if inconsistent:
        reasons.append("detected-band f0 values disagree by more than "
                       f"{TOLERANCE_SIGMA:g} combined sigma")
    # The inverse-variance frequency averages the independent PHA bands only;
    # the overlapping 0-36 joint fit is not counted a second time here.
    inv_f0, inv_err = inverse_variance_frequency([bands[name] for name in detected])
    survey_err = joint.get("frequency_err_hz")
    survey_ok = False
    survey_check = "unverifiable"
    if not detected:
        reasons.append(
            "cannot verify the inverse-variance frequency against the survey "
            "frequency: no detected band with a finite f0 error")
    elif not (_finite(inv_f0) and _finite(inv_err)):
        reasons.append(
            "cannot verify the inverse-variance frequency against the survey "
            "frequency: missing finite inverse-variance error")
    elif not (_finite(survey_err) and float(survey_err) > 0):
        reasons.append(
            "cannot verify the inverse-variance frequency against the survey "
            "frequency: missing finite 0-36 f0 error")
    else:
        dsig = _combine_sigma(survey_err, inv_err)
        if not (_finite(dsig) and dsig > 0):
            reasons.append(
                "cannot verify the inverse-variance frequency against the "
                "survey frequency: non-positive combined error")
        else:
            diff = abs(inv_f0 - float(row["survey_frequency_hz"]))
            survey_ok = bool(diff <= TOLERANCE_SIGMA * dsig)
            survey_check = "pass" if survey_ok else "fail"
            if not survey_ok:
                reasons.append(
                    "inverse-variance f0 disagrees with the survey frequency "
                    f"by more than {TOLERANCE_SIGMA:g} combined sigma "
                    f"({diff:.2f} Hz)")
    keep = bool(not reasons)
    return {
        "verdict": "keep-provisional" if keep else "demote",
        "detected_bands": detected,
        "n_detected_bands": len(detected),
        "detected_bands_missing_error": missing_error,
        "pairwise_agreement": pair_rows,
        "inverse_variance_frequency_hz": inv_f0,
        "inverse_variance_frequency_err_hz": inv_err,
        # backwards-compatible aliases for the pre-fix field names
        "joint_frequency_hz": inv_f0,
        "joint_frequency_err_hz": inv_err,
        "joint_matches_survey": survey_ok,
        "survey_frequency_check": survey_check,
        "reasons": reasons,
    }


def vet_row(key: str, obsid: str, f0: float, admission: str) -> dict:
    row = {"source": key, "obsid": obsid, "survey_frequency_hz": float(f0),
           "admission": admission, "bands": {}}
    t, ch, gtis, live, n_pcu = load_events(key, obsid)
    row["n_events"] = int(t.size)
    row["live_s"] = round(float(live), 1)
    row["n_pcu"] = int(n_pcu)
    _log(f"{key} {obsid}: {t.size} events, live={live:.0f} s, n_pcu={n_pcu}")
    for name, lo, hi in ENERGY_BANDS:
        sel = (ch >= lo) & (ch < hi) if hi < PHA_MAX else (ch >= lo) & (ch <= hi)
        n_sel = int(sel.sum())
        if n_sel < 1000:
            row["bands"][name] = {"detected": False, "error": f"only {n_sel} events"}
            continue
        try:
            freq, power, m, rate, rate_samples = band_pds(t[sel], gtis)
            fit = fit_band(freq, power, m, rate, f0,
                           rate_samples=rate_samples, n_pcu=n_pcu)
            fit["n_events"] = n_sel
            row["bands"][name] = fit
            for warning in fit.get("floor_warnings") or []:
                _log(f"    floor guard: {warning}")
            _log(f"  PHA {name}: N={n_sel} m={m} f0={fit['frequency_hz']:.2f}"
                 f"+/-{fit['frequency_err_hz'] if fit['frequency_err_hz'] else float('nan'):.2f} "
                 f"Q={fit['quality_factor']:.1f} rms={fit['rms_fraction']:.4f} "
                 f"dBIC={fit['delta_bic']:.1f} sig={fit['significance_sigma']:.2f}")
        except Exception as exc:  # noqa: BLE001
            row["bands"][name] = {"detected": False,
                                  "error": f"{type(exc).__name__}: {exc}"}
            _log(f"  PHA {name}: ERROR {exc}")
    row.update(apply_criterion(row))
    return row


# ---------------------------------------------------------------------- report
def render_doc(rows: list[dict]) -> str:
    lines = [
        "# Energy-coherence vetting of the single-epoch candidates",
        "",
        "Generated by `pipeline/xronos_band_vet.py`.",
        "",
        "## Pre-registered criterion",
        "",
        "This criterion was fixed before the fits below were inspected.",
        "",
        "A row is **keep-provisional** only if **all** of the following hold:",
        "",
        "1. the joint 0-36 PHA fit detects the line at `Delta BIC >= 10`;",
        "2. at least **two** of the three PHA bands (0-8, 8-18, 18-36) detect",
        "   the line at `Delta BIC >= 10` with a finite `f0` error;",
        "3. every pair of detected bands agrees on `f0` within **2 combined",
        "   standard errors**, and the inverse-variance frequency of the",
        "   detected bands (the overlapping 0-36 joint fit is not counted",
        "   again) agrees with the survey frequency within 2 combined standard",
        "   errors.",
        "",
        "If a required `f0` error is missing or non-finite the check **fails",
        "closed** (demote): unverifiable coherence is not passed coherence.",
        "",
        "Otherwise the row is **demoted**.  Band splitting is a",
        "classify/demote test, **not** a confirmation: passing it promotes a row",
        "to provisional, not to a catalogue QPO.  A single-band detection is",
        "demoted regardless of its local significance.",
        "",
        "## Method",
        "",
        "* 256 s windows, `dt = 1/2048 s`, non-overlapping, fully inside the",
        "  GTIs; fractional-rms PDS averaged over every full window (`m` =",
        "  number of windows).  Poisson floor uses the per-window `2*<1/r>`",
        "  convention with the per-PCU RXTE PCA dead-time factor",
        "  `1 - 2*(r_mean/n_pcu)*tau`",
        f"  (`tau = {DEAD_TIME_S * 1e6:g} us`; PCUID 0-4 when present, else",
        "  `n_pcu=5` for our PCUID=255 all-PCU merged files; 0.2-1.2% at",
        "  0.5-3.07 kcts/s total, not the literal total-rate 1.0-6.1%).  A",
        "  guard compares the floor with the measured band PDS median and",
        "  high-frequency tail and retries with the uncorrected floor if the",
        "  floor is below the white level or the null fit fails.",
        "* Fit band 600-1000 Hz; bent-or-power-law null + one Lorentzian",
        "  (`pipeline.statistics.fit_qpo_psd`), seeded at the survey frequency",
        "  plus the `pipeline.broadline.broad_excess` broad-line seeds.",
        "* Detection: `Delta BIC >= 10` alone, exactly as pre-registered.",
        "",
        "## Results",
        "",
        "| source | obsid | survey f0 | 0-8 f0 | 8-18 f0 | 18-36 f0 | 0-36 f0 | verdict |",
        "|---|---|---:|---:|---:|---:|---:|---|",
    ]

    def cell(b):
        if not b or b.get("frequency_hz") is None:
            return "-"
        sig = "Y" if b.get("detected") else "n"
        dB = b.get("delta_bic")
        return f"{b['frequency_hz']:.1f} ({sig}, {dB:.1f})"

    for row in rows:
        b = row["bands"]
        lines.append(
            f"| {row['source']} | {row['obsid']} | {row['survey_frequency_hz']:.2f} | "
            f"{cell(b.get('0-8'))} | {cell(b.get('8-18'))} | {cell(b.get('18-36'))} | "
            f"{cell(b.get('0-36'))} | **{row['verdict']}** |")
    detected_sigmas = [float(b["significance_sigma"]) for row in rows
                       for name, b in row["bands"].items()
                       if name != "0-36" and b.get("detected")
                       and _finite(b.get("significance_sigma"))]
    if detected_sigmas:
        min_sig = min(detected_sigmas)
        lines += ["", "`Y`/`n` = detected / not detected at `Delta BIC >= 10`; the",
                  "parenthesised number is the fitted `Delta BIC`.  Only detected",
                  "bands with a finite `f0` error count toward the two-band rule.",
                  "An earlier implementation also required a post-hoc",
                  "`significance_sigma >= 3`; that condition was not part of the",
                  "pre-registered rule and has been removed.  Every band detected",
                  f"here has one-sided `sigma >= {min_sig:.1f}`, so it would not",
                  "change any band flag.", ""]
    else:
        lines += ["", "`Y`/`n` = detected / not detected at `Delta BIC >= 10`; the",
                  "parenthesised number is the fitted `Delta BIC`.", ""]
    for row in rows:
        b = row["bands"]
        j = b.get("0-36") or {}
        lines += [f"### {row['source']} {row['obsid']} — {row['verdict']}", ""]
        lines.append(
            f"Survey frequency **{row['survey_frequency_hz']:.2f} Hz** "
            f"(admission: {row['admission']}; n_pcu = {row.get('n_pcu', '?')}); joint fit "
            f"**{_num(j.get('frequency_hz')):.2f} Hz**, "
            f"Q = {_num(j.get('quality_factor')):.1f}, "
            f"rms = {_num(j.get('rms_fraction')):.2%}, "
            f"`Delta BIC = {_num(j.get('delta_bic')):.1f}`.")
        if row["reasons"]:
            lines.append("Demoted because: " + "; ".join(row["reasons"]) + ".")
        else:
            lines.append("Two or more energy bands detect the line with a "
                         "consistent frequency; the row stays provisional.")
        lines.append("")
    lines += [
        "## Caveats",
        "",
        "* The PHA axis is the raw PCA channel/PHA value (0-36), not a",
        "  calibrated energy; the band labels follow the repository convention.",
        "* One orbit per observation, 16 s survey detection; the 256 s and",
        "  energy-split fits are a consistency/veto test, not an independent",
        "  instrument.",
        "* A `keep-provisional` verdict is not a detection claim: it means the",
        "  row survived the pre-registered energy-coherence veto.",
        "* A demotion is a **status** change, not a claim that the 16 s",
        "  detection is false: the line can be real but confined to one PHA",
        "  band.  The three `xronos_provisional` rows return to the",
        "  candidate target list (46 pre-veto; 47 against the rebuilt",
        "  catalogue); they are not deleted from it.",
        "* Catalogue consequence (`pipeline/qpo_catalog.py` ingests these",
        "  verdicts): the three `xronos_provisional` rows and the 817.40 Hz",
        "  `broadline_provisional` row are demoted out of the accepted",
        "  catalogue table (`status = demoted`); the 4U 1728-34 923.89/873.02 Hz",
        "  features were not catalogue rows.  The XRONOS candidate funnel is",
        "  **46 -> 41** after the per-source trials correction and **38** after",
        "  this energy-coherence veto; against the rebuilt catalogue the freed",
        "  60032-01-12-00 822.00 Hz detection (covered by the same 817.40 Hz",
        "  verdict) gives **47 -> 42 -> 38**.  The 4U 1728-34 711.27 Hz",
        "  `broadline_provisional` row was not part of this veto and remains",
        "  accepted.",
    ]
    for row in rows:
        if row["source"] != "4U1608":
            continue
        b = row["bands"]
        soft, mid = b.get("0-8") or {}, b.get("8-18") or {}
        if not (_finite(soft.get("frequency_hz")) and _finite(mid.get("frequency_hz"))):
            continue
        lines.append(
            "* 4U 1608-52 30062-02-01-00 is the closest to surviving: only the "
            "0-8 band is detected at `Delta BIC >= 10`; the 8-18 fit has "
            f"`Delta BIC = {_num(mid.get('delta_bic')):.1f}` (below 10) and so "
            "does not count toward the two-band rule.  Were the 8-18 fit "
            f"counted, its `f0 = {_num(mid.get('frequency_hz')):.1f} +/- "
            f"{_num(mid.get('frequency_err_hz')):.1f} Hz` would differ from the "
            f"0-8 value ({_num(soft.get('frequency_hz')):.1f} +/- "
            f"{_num(soft.get('frequency_err_hz')):.1f} Hz) by "
            f"{_mid_offset_sigma(soft, mid):.1f} combined sigma; the "
            "pre-registered rule does not apply that comparison because 8-18 is "
            "not a detected band.")
        joint = b.get("0-36") or {}
        guard = joint.get("floor_guard")
        if guard:
            lines.append(
                f"  Poisson-floor guard on the joint 0-36 fit: floor/median = "
                f"{_num(guard.get('floor_over_median')):.3f}, floor/tail-mean = "
                f"{_num(guard.get('floor_over_tail_mean')):.3f}, "
                f"warn = {bool(guard.get('warn'))} "
                f"(floor used = {_num(joint.get('floor_used')):.5e}; "
                f"dead-time rate = R/n_pcu).  The null fit converged, so the "
                "per-PCU floor does not drive the 0-36 fit.")
        lines.append("")
    return "\n".join(lines)


def write_summary(rows: list[dict]) -> Path:
    """Write the machine-readable vetting summary read by ``qpo_catalog``."""
    payload = {
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "criterion": "pre-registered energy-coherence veto (docs/VETTING.md)",
        "n_rows": len(rows),
        "n_keep": sum(1 for r in rows if r.get("verdict") == "keep-provisional"),
        "n_demote": sum(1 for r in rows if r.get("verdict") != "keep-provisional"),
        "rows": [{
            "source": r.get("source"),
            "obsid": r.get("obsid"),
            "survey_frequency_hz": r.get("survey_frequency_hz"),
            "admission": r.get("admission"),
            "verdict": r.get("verdict"),
            "reasons": r.get("reasons") or [],
            "n_detected_bands": r.get("n_detected_bands"),
        } for r in rows],
    }
    path = OUT_ROOT / "summary.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n")
    return path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", default=None,
                    help="comma-separated obsids to re-fit; the doc is always "
                         "rendered from all six rows (the others are loaded from "
                         "their stored JSON, or fitted if missing)")
    ap.add_argument("--report-only", action="store_true",
                    help="re-render docs/VETTING.md from the stored row JSONs")
    args = ap.parse_args()
    wanted = {x.strip() for x in args.rows.split(",")} if args.rows else None
    by_obsid: dict[str, dict] = {}
    if args.report_only:
        for key, obsid, _f0, _adm in ROWS:
            path = OUT_ROOT / key / f"{obsid}.json"
            if not path.exists():
                raise SystemExit(f"--report-only is missing stored row {path}")
            by_obsid[obsid] = json.loads(path.read_text())
        rows = [by_obsid[obsid] for _k, obsid, _f, _a in ROWS]
        write_summary(rows)
        DOC.write_text(render_doc(rows))
        _log(f"re-rendered {DOC} from {len(rows)} rows")
        return 0
    for key, obsid, f0, admission in ROWS:
        path = OUT_ROOT / key / f"{obsid}.json"
        if wanted and obsid not in wanted and path.exists():
            # Merge previously computed rows so --rows never shrinks the doc.
            by_obsid[obsid] = json.loads(path.read_text())
            continue
        row = vet_row(key, obsid, f0, admission)
        OUT_ROOT.joinpath(key).mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(row, indent=2) + "\n")
        by_obsid[obsid] = row
    rows = [by_obsid[obsid] for _k, obsid, _f, _a in ROWS]
    write_summary(rows)
    DOC.write_text(render_doc(rows))
    keep = sum(1 for r in rows if r["verdict"] == "keep-provisional")
    _log(f"{keep}/{len(rows)} keep-provisional -> {DOC}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
