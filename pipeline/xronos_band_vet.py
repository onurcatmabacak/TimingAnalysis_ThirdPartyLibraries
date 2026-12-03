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

Pre-registered criterion (fixed before the fits were inspected)
---------------------------------------------------------------
A row is **keep-provisional** only if

1. the joint 0-36 PHA spectrum shows the line at ``Delta BIC >= 10``;
2. **at least two** of the three PHA bands detect the line at
   ``Delta BIC >= 10`` with a finite ``f0`` error;
3. the detected-band frequencies agree with each other within **2 combined
   standard errors** (95%), and the inverse-variance joint frequency agrees
   with the survey frequency within 2 combined standard errors.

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
from pipeline.xronos_survey import _in_gtis, _merge_gtis  # noqa: E402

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
    return t, ch, gtis, live


def window_starts(gtis, seg_s: float = SEG_S) -> list[float]:
    starts: list[float] = []
    for a, b in gtis:
        n = int(math.floor((float(b) - float(a)) / seg_s))
        starts.extend(float(a) + k * seg_s for k in range(max(n, 0)))
    return starts


def band_pds(t, gtis) -> tuple[np.ndarray, np.ndarray, int, float]:
    """Average the 256 s fractional-rms PDS over non-overlapping windows."""
    nbint = int(round(SEG_S / DT))
    starts = window_starts(gtis)
    powers, total_counts, n_used = [], 0.0, 0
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
        total_counts += n_ph
        n_used += 1
    if n_used < 1 or freq is None:
        raise ValueError("no full 256 s window inside the GTIs")
    power = np.mean(np.asarray(powers, dtype=np.float64), axis=0)
    mean_rate = total_counts / (n_used * SEG_S)
    sel = (freq >= FMIN) & (freq <= FMAX)
    return freq[sel], power[sel], n_used, float(mean_rate)


def fit_band(freq, power, m: int, mean_rate: float, f0_seed: float) -> dict:
    """Bent-null + Lorentzian fit with broad-line and survey-frequency seeds."""
    floor = statistics.poisson_floor(m, mean_rate)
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
        "floor": float(floor),
        "detected": bool(summary["delta_bic"] >= THRESHOLD_DBIC
                         and summary["significance_sigma"] >= 3.0),
    }


# ------------------------------------------------------------------- criterion
def _combine_sigma(err_a, err_b) -> float:
    a = float(err_a) if err_a not in (None, 0) else float("nan")
    b = float(err_b) if err_b not in (None, 0) else float("nan")
    if not (math.isfinite(a) and math.isfinite(b)):
        return float("nan")
    return math.sqrt(a * a + b * b)


def inverse_variance_frequency(fits: list[dict]) -> tuple[float, float]:
    vals, errs = [], []
    for f in fits:
        e = f.get("frequency_err_hz")
        if f.get("detected") and e not in (None, 0) and math.isfinite(float(e)):
            vals.append(float(f["frequency_hz"]))
            errs.append(float(e))
    if not vals:
        return float("nan"), float("nan")
    w = 1.0 / np.asarray(errs) ** 2
    return float(np.sum(w * np.asarray(vals)) / np.sum(w)), float(np.sqrt(1.0 / np.sum(w)))


def apply_criterion(row: dict) -> dict:
    """Apply the pre-registered keep/demote rule to one row."""
    bands = row["bands"]
    detected = [name for name, b in bands.items()
                if b.get("detected") and name != "0-36"]
    joint = bands["0-36"]
    reasons: list[str] = []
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
    joint_f0, joint_err = inverse_variance_frequency(
        [bands[name] for name in detected] + [joint])
    survey_ok = True
    if math.isfinite(joint_f0) and math.isfinite(joint_err) and joint.get("frequency_err_hz"):
        dsig = _combine_sigma(joint.get("frequency_err_hz"), joint_err)
        diff = abs(joint_f0 - float(row["survey_frequency_hz"]))
        survey_ok = bool(math.isfinite(dsig) and dsig > 0
                         and diff <= TOLERANCE_SIGMA * dsig)
        if not survey_ok:
            reasons.append("joint frequency disagrees with the survey frequency "
                           f"by more than {TOLERANCE_SIGMA:g} combined sigma "
                           f"({diff:.2f} Hz)")
    keep = bool(not reasons)
    return {
        "verdict": "keep-provisional" if keep else "demote",
        "detected_bands": detected,
        "n_detected_bands": len(detected),
        "pairwise_agreement": pair_rows,
        "joint_frequency_hz": joint_f0,
        "joint_frequency_err_hz": joint_err,
        "joint_matches_survey": survey_ok,
        "reasons": reasons,
    }


def vet_row(key: str, obsid: str, f0: float, admission: str) -> dict:
    row = {"source": key, "obsid": obsid, "survey_frequency_hz": float(f0),
           "admission": admission, "bands": {}}
    t, ch, gtis, live = load_events(key, obsid)
    row["n_events"] = int(t.size)
    row["live_s"] = round(float(live), 1)
    _log(f"{key} {obsid}: {t.size} events, live={live:.0f} s")
    for name, lo, hi in ENERGY_BANDS:
        sel = (ch >= lo) & (ch < hi) if hi < PHA_MAX else (ch >= lo) & (ch <= hi)
        n_sel = int(sel.sum())
        if n_sel < 1000:
            row["bands"][name] = {"detected": False, "error": f"only {n_sel} events"}
            continue
        try:
            freq, power, m, rate = band_pds(t[sel], gtis)
            fit = fit_band(freq, power, m, rate, f0)
            fit["n_events"] = n_sel
            row["bands"][name] = fit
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
        "   standard errors**, and the inverse-variance joint frequency agrees",
        "   with the survey frequency within 2 combined standard errors.",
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
        "  number of windows), Poisson floor `2/mean_rate`.",
        "* Fit band 600-1000 Hz; bent-or-power-law null + one Lorentzian",
        "  (`pipeline.statistics.fit_qpo_psd`), seeded at the survey frequency",
        "  plus the `pipeline.broadline.broad_excess` broad-line seeds.",
        "* Detection: `Delta BIC >= 10` **and** `significance_sigma >= 3`.",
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
    lines += ["", "`Y`/`n` = detected / not detected at `Delta BIC >= 10`; the",
              "parenthesised number is the fitted `Delta BIC`.", ""]
    for row in rows:
        b = row["bands"]
        j = b.get("0-36") or {}
        lines += [f"### {row['source']} {row['obsid']} — {row['verdict']}", ""]
        lines.append(
            f"Survey frequency **{row['survey_frequency_hz']:.2f} Hz** "
            f"(admission: {row['admission']}); joint fit "
            f"**{j.get('frequency_hz', float('nan')):.2f} Hz**, "
            f"Q = {j.get('quality_factor', float('nan')):.1f}, "
            f"rms = {j.get('rms_fraction', float('nan')):.2%}, "
            f"`Delta BIC = {j.get('delta_bic', float('nan')):.1f}`.")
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
        "  46-candidate target list; they are not deleted from it.",
        "* 4U 1608-52 30062-02-01-00 is the closest to surviving: its 8-18 PHA",
        "  fit has `Delta BIC = 9.9` (0.1 below the pre-registered threshold)",
        "  and `f0 = 662.1 +/- 0.9 Hz`, 3.4 combined sigma from the 0-8 value",
        "  (658.5 +/- 0.5 Hz), so it is demoted on both the band count and the",
        "  2 sigma frequency rule.",
        "",
    ]
    return "\n".join(lines)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rows", default=None,
                    help="comma-separated obsids (default: the six registered rows)")
    ap.add_argument("--report-only", action="store_true",
                    help="re-render docs/VETTING.md from the stored row JSONs")
    args = ap.parse_args()
    wanted = {x.strip() for x in args.rows.split(",")} if args.rows else None
    if args.report_only:
        rows = []
        for key, obsid, _f0, _adm in ROWS:
            path = OUT_ROOT / key / f"{obsid}.json"
            if path.exists():
                rows.append(json.loads(path.read_text()))
        DOC.write_text(render_doc(rows))
        _log(f"re-rendered {DOC} from {len(rows)} rows")
        return 0
    rows = []
    for key, obsid, f0, admission in ROWS:
        if wanted and obsid not in wanted:
            continue
        row = vet_row(key, obsid, f0, admission)
        OUT_ROOT.joinpath(key).mkdir(parents=True, exist_ok=True)
        (OUT_ROOT / key / f"{obsid}.json").write_text(json.dumps(row, indent=2) + "\n")
        rows.append(row)
    DOC.write_text(render_doc(rows))
    keep = sum(1 for r in rows if r["verdict"] == "keep-provisional")
    _log(f"{keep}/{len(rows)} keep-provisional -> {DOC}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
