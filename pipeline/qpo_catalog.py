"""Build a dated, de-duplicated catalogue of QPO lines from the RXTE products.

Four component sources are ingested and then collapsed into **line entries**:

* ``work/archival_survey_cache/*.json`` -- one component per 256 s survey
  window with a Lorentzian Delta-BIC > 5 (``method = survey_256``);
* ``outputs/archival_survey/<key>/multiscale_survey.json`` -- one component per
  *coadded* line whose frequency is recovered at >= 3 scales within 2 %
  (``method = coadded_pds``);
* ``outputs/archival_survey/<key>/broadline_scan.json`` -- multi-seed broad-line
  detections, re-clustered per observation and de-duplicated against the other
  components (``method = broadline_multiseed``);
* ``outputs/xronos_survey/<key>/xronos_scan.json`` -- pointed XRONOS survey
  features (``method = xronos_pds_survey``).

Admission, demotion and de-duplication are deterministic and auditable:

* **Edge fits** (centroid within its own HWHM or 3 resolution elements of a band
  edge, rms pinned at the 2.0 bound, or Q at the seed-grid minimum) are
  rejected.  A 256 s window is **weak** when Delta-BIC < 20 (the corresponding
  trials-corrected significance is below ~3 sigma).
* Each 256 s survey window gets a **trials-corrected** one-sided significance
  from its Delta-BIC and the source's survey multiplicity
  (windows surveyed x independent frequencies = 1.07-4.38e8 trials).  A single
  window is confirmed (``survey``) only when that trials-corrected sigma is
  >= 5 (Delta-BIC >~ 40) or it is corroborated **within the same observation**
  (>= 2 windows in the same line, or a >= 3-scale coadded line in the same
  line with Delta-BIC >= 100).  Weak-but-live lines stay
  ``survey_provisional``.  **Cross-epoch frequency coincidences never promote
  a row** (the old 3 % cross-epoch rule promoted 4U 1636-53 844.11 Hz via the
  864.86 Hz line 2.6 yr later).
* Multiple components in the same ``(source, obsid)`` whose frequencies lie in
  one anchor-relative <= 3 % line cluster are collapsed into **one line entry**
  carrying its window support (``n_windows``, ``freq_min_hz``, ``freq_max_hz``,
  ``support``) and, when present, the coadded support (``coadded_dbic``,
  ``n_scales``, ``f_scale_spread``).  The strongest survey window is the line's
  representative fit; without survey windows the strongest coadded/broad-line
  component is.
* **Vetting**: energy-coherence verdicts written by ``pipeline/xronos_band_vet.py``
  (``outputs/xronos_band_vet/<key>/<obsid>.json``, or its ``summary.json``) are
  ingested.  A component in a vetted observation whose frequency is within 2 %
  of the vetted survey frequency is **demoted** when the verdict is not
  ``keep-provisional``.
* **U38**: ``outputs/archival_survey/4U1636/broad_transient_40028-01-09-00.json``
  is ingested; while its verdict is not ``confirmed-transient``, the fixed
  844.11 Hz row of 40028-01-09-00 is **withdrawn** (within 1 % of the fixed
  frequency; the separate coadded 855.24 Hz line 1.3 % away is not merged with
  it and stays provisional).

Demoted and withdrawn rows are kept in ``qpo_frequency_catalog_demoted.csv``
(and ``_all.csv``); rejected edge/weak fits are in
``qpo_frequency_catalog_rejected.csv``.  The accepted table
(``qpo_frequency_catalog.csv``) contains only ``status = accepted`` lines.  The
summary reports ``n_obs`` and ``n_lines`` as well as window support.

    python pipeline/qpo_catalog.py
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout  # noqa: E402
from pipeline import statistics  # noqa: E402

KEYS = ["AQLX1", "4U1608", "4U1636", "4U1728"]
DEFAULT_F_MIN = 100.0
DEFAULT_F_MAX = 1200.0
DEFAULT_SEG = 256.0
#: Per-source 256 s archival-survey search bands (Hz).
SURVEY_BANDS = {
    "AQLX1": (500.0, 1000.0),
    "4U1608": (600.0, 1000.0),
    "4U1636": (600.0, 1000.0),
    "4U1728": (700.0, 1000.0),
}
#: Components in the same (source, obsid) within this anchor-relative
#: frequency distance belong to one line entry.
LINE_TOL = 0.03
#: A 256 s window with Delta-BIC below this is rejected as weak.
WEAK_DBIC = 20.0
#: Trials-corrected one-sided sigma required to confirm a single window.
STRONG_SIGMA_TRIALS = 5.0
#: Minimum trials-corrected sigma for a live single window.
LIVE_SIGMA_TRIALS = 3.0
#: A coadded line with Delta-BIC >= this and in the same line corroborates a
#: single survey window within the same observation.
COADDED_CORROBORATION_DBIC = 100.0
#: Vetting frequency-matching tolerance (relative).
VET_TOL = 0.02
#: U38 withdrawal matching tolerance (relative) around the fixed frequency.
U38_TOL = 0.01

U38_PATH = (io_layout.OUTPUT_ROOT / "archival_survey" / "4U1636"
            / "broad_transient_40028-01-09-00.json")
VET_ROOT = io_layout.OUTPUT_ROOT / "xronos_band_vet"

COLUMNS = ["source", "obsid", "date_mjd", "date_utc", "exposure_s",
           "window_start_s", "frequency_hz", "quality_factor", "rms_fraction",
           "rms_method", "delta_bic", "mean_rate", "n_events", "method",
           "segment_s", "n_segments", "n_scales", "f_scale_spread",
           "admission", "edge_flag", "edge_reason", "status", "status_reason",
           "prior_admission", "n_windows", "freq_min_hz", "freq_max_hz",
           "sigma_trials", "n_trials_source", "coadded_dbic", "support"]


# --------------------------------------------------------------------- helpers
def _source_map():
    mapping = {}
    for key in KEYS:
        path = io_layout.OUTPUT_ROOT / "archival_survey" / key / "event_observations.json"
        if not path.exists():
            continue
        for row in json.loads(path.read_text())["observations"]:
            mapping[row["obsid"]] = key
    return mapping


def _edge_reason(row, f_min, f_max, df):
    """Why a fitted line is a boundary/pedestal artifact, or None."""
    f = float(row["frequency_hz"])
    q = float(row["quality_factor"])
    rms = float(row["rms_fraction"])
    if rms >= 1.99:
        return "rms_at_upper_bound"
    if q <= 2.0:
        return "q_below_seed_grid"
    hwhm = f / (2.0 * max(q, 1e-9))
    if f - f_min < max(3.0 * df, hwhm):
        return "lower_band_edge"
    if f_max - f < max(3.0 * df, hwhm):
        return "upper_band_edge"
    return None


def _component(obsid, key, mjd, date, exposure, freq, q, rms, db, rate, n_events,
               method, segment_s, n_segments, rms_method):
    """One detection component (before line de-duplication)."""
    return {"source": key, "obsid": obsid, "date_mjd": mjd, "date_utc": date,
            "exposure_s": exposure, "window_start_s": None,
            "frequency_hz": float(freq) if freq is not None else None,
            "quality_factor": float(q) if q is not None else None,
            "rms_fraction": float(rms) if rms is not None else None,
            "rms_method": rms_method, "delta_bic": float(db) if db is not None else None,
            "mean_rate": rate, "n_events": n_events, "method": method,
            "segment_s": float(segment_s), "n_segments": n_segments,
            "n_scales": 1, "f_scale_spread": None, "admission": "survey",
            "edge_flag": False, "edge_reason": None, "status": "accepted",
            "status_reason": None, "prior_admission": None,
            "n_windows": None, "freq_min_hz": None, "freq_max_hz": None,
            "sigma_trials": None, "n_trials_source": None,
            "coadded_dbic": None, "support": method}


def survey_trial_counts():
    """Survey multiplicity per source: windows surveyed x independent frequencies."""
    out = {}
    for key in KEYS:
        path = io_layout.OUTPUT_ROOT / "archival_survey" / key / "survey_windows.json"
        if not path.exists():
            continue
        data = json.loads(path.read_text())
        n_windows = sum(int(r.get("n_windows") or 0) for r in data.get("results", []))
        f_min, f_max = SURVEY_BANDS[key]
        df = 1.0 / DEFAULT_SEG
        n_ind = int(round((f_max - f_min) / df))
        n_bins = n_ind + 1
        if n_windows > 0:
            out[key] = {"n_windows": n_windows, "n_ind": n_ind,
                        "n_bins": n_bins, "n_trials": n_windows * n_ind}
    return out


def trials_sigma(delta_bic: float, n_bins: int, n_trials: int) -> float | None:
    """Trials-corrected one-sided sigma of a 256 s window Delta-BIC.

    The archival fit adds three free line parameters (f0, Q, rms) to a constant
    continuum, so ``Delta-BIC = 2 dlnL - 3 ln n_bins`` and
    ``dlnL = (Delta-BIC + 3 ln n_bins) / 2``.  The one-sided LRT p is multiplied
    by the source's survey multiplicity (windows x independent frequencies) with
    ``p_trials = 1 - (1 - p)^N``.
    """
    if delta_bic is None or not math.isfinite(float(delta_bic)):
        return None
    dlnl = (float(delta_bic) + 3.0 * math.log(max(int(n_bins), 2))) / 2.0
    p_local = statistics.lrt_p_value(dlnl, 3)
    if p_local <= 0.0:
        return statistics.sigma_from_p(0.0)
    if p_local >= 1.0 or n_trials <= 0:
        return 0.0
    p_trials = -math.expm1(float(n_trials) * math.log1p(-p_local))
    return statistics.sigma_from_p(p_trials)


# ---------------------------------------------------------------------- inputs
def _survey_components(mapping, to_date, trial_counts):
    """Per-window 256 s survey components (one per candidate window)."""
    rows = []
    for path in glob.glob(str(io_layout.WORK_ROOT / "archival_survey_cache" / "*.json")):
        try:
            d = json.loads(Path(path).read_text())
        except Exception:  # noqa: BLE001
            continue
        obsid = d.get("obsid")
        if not obsid:
            continue
        key = mapping.get(obsid, "?")
        mjd = d.get("time_mjd")
        date = to_date(mjd)
        f_min = float(d.get("f_min_hz", SURVEY_BANDS.get(key, (DEFAULT_F_MIN, DEFAULT_F_MAX))[0]))
        f_max = float(d.get("f_max_hz", SURVEY_BANDS.get(key, (DEFAULT_F_MIN, DEFAULT_F_MAX))[1]))
        seg = float(d.get("segment_s", DEFAULT_SEG))
        df = 1.0 / max(seg, 1e-9)
        tc = trial_counts.get(key)
        for w in d.get("windows", []):
            row = _component(obsid, key, mjd, date, d.get("exposure_s"),
                             w.get("frequency_hz"), w.get("quality_factor"),
                             w.get("rms_fraction"), w.get("delta_bic"),
                             w.get("mean_rate"), w.get("n_events"),
                             "survey_256", seg, 1, "lorentzian_fit")
            row["window_start_s"] = w.get("time_s")
            row["n_windows"] = 1
            row["freq_min_hz"] = row["frequency_hz"]
            row["freq_max_hz"] = row["frequency_hz"]
            row["edge_reason"] = _edge_reason(row, f_min, f_max, df)
            row["edge_flag"] = row["edge_reason"] is not None
            if tc:
                row["sigma_trials"] = trials_sigma(row["delta_bic"],
                                                   tc["n_bins"], tc["n_trials"])
                row["n_trials_source"] = tc["n_trials"]
            row["admission"] = (
                "survey" if (row["sigma_trials"] is not None
                             and row["sigma_trials"] >= STRONG_SIGMA_TRIALS)
                else "survey_provisional")
            rows.append(row)
    return rows


def _cluster_lines(items):
    """Cluster (scale, candidate) pairs by frequency (2 %)."""
    clusters = []
    for scale, c in sorted(items, key=lambda sc: -sc[1]["delta_bic"]):
        f = float(c["frequency_hz"])
        for cl in clusters:
            if abs(f - cl["f"]) <= 0.02 * cl["f"]:
                cl["items"].append((scale, c))
                cl["f"] = float(np.mean([cc["frequency_hz"] for _, cc in cl["items"]]))
                break
        else:
            clusters.append({"f": f, "items": [(scale, c)]})
    return clusters


def _multiscale_components(mapping, to_date, min_scales=3, min_dbic=50.0):
    """Coadded multiscale lines (>= 3 scales within 2 %, Delta-BIC >= 50)."""
    rows = []
    for key in KEYS:
        path = io_layout.OUTPUT_ROOT / "archival_survey" / key / "multiscale_survey.json"
        if not path.exists():
            continue
        d = json.loads(path.read_text())
        for res in d.get("results", []):
            if res.get("error") or not res.get("scales"):
                continue
            obsid = res.get("obsid")
            f_min = float(res.get("f_min_hz", DEFAULT_F_MIN))
            f_max = float(res.get("fmax_used", DEFAULT_F_MAX))
            items = []
            for scale, s in res["scales"].items():
                seg = float(scale)
                df = 1.0 / max(seg, 1e-9)
                for c in s.get("candidates", []):
                    row = _component(obsid, mapping.get(obsid, key),
                                     res.get("time_mjd"), to_date(res.get("time_mjd")),
                                     res.get("exposure_s"), c["frequency_hz"],
                                     c.get("quality_factor"), c.get("rms_fraction"),
                                     c["delta_bic"], res.get("rate"), None,
                                     "coadded_pds", seg, s.get("n_segments"),
                                     c.get("rms_method", "legacy_rms_int"))
                    if _edge_reason(row, f_min, f_max, df) is None:
                        items.append((seg, c))
            for cl in _cluster_lines(items):
                if len(cl["items"]) < min_scales:
                    continue
                best_scale, best = max(cl["items"], key=lambda sc: sc[1]["delta_bic"])
                if best["delta_bic"] < min_dbic:
                    continue
                freqs = [c["frequency_hz"] for _, c in cl["items"]]
                row = _component(obsid, mapping.get(obsid, key),
                                 res.get("time_mjd"), to_date(res.get("time_mjd")),
                                 res.get("exposure_s"), best["frequency_hz"],
                                 best.get("quality_factor"), best.get("rms_fraction"),
                                 best["delta_bic"], res.get("rate"), None,
                                 "coadded_pds", best_scale,
                                 res["scales"][f"{best_scale:g}"].get("n_segments"),
                                 best.get("rms_method", "legacy_rms_int"))
                row["n_scales"] = len(cl["items"])
                row["f_scale_spread"] = float(max(freqs) - min(freqs))
                row["admission"] = "coadded_provisional"
                row["freq_min_hz"] = float(min(freqs))
                row["freq_max_hz"] = float(max(freqs))
                rows.append(row)
    return rows


def _cluster_broad_detections(detections, frac=0.04):
    """Re-cluster a sidecar's detections per observation (drift width)."""
    by_obs = {}
    for d in detections:
        by_obs.setdefault(d.get("obsid"), []).append(d)
    out = []
    for _obsid, ds in by_obs.items():
        clusters = []
        for d in sorted(ds, key=lambda x: -x["delta_bic"]):
            f = float(d["frequency_hz"])
            for c in clusters:
                if abs(f - c["f"]) <= frac * c["f"]:
                    c["items"].append(d)
                    c["f"] = float(np.mean([x["frequency_hz"] for x in c["items"]]))
                    break
            else:
                clusters.append({"f": f, "items": [d]})
        for c in clusters:
            best = max(c["items"], key=lambda x: x["delta_bic"])
            row = dict(best)
            row["n_windows_detected"] = sum(int(x.get("n_windows_detected", 1))
                                            for x in c["items"])
            fs = [float(x["frequency_hz"]) for x in c["items"]]
            row["freq_spread_hz"] = float(max(fs) - min(fs))
            out.append(row)
    return out


def _broadline_components(mapping, to_date, existing):
    """Broad-line multi-seed detections, de-duplicated against ``existing``."""
    rows = []
    for key in KEYS:
        path = io_layout.OUTPUT_ROOT / "archival_survey" / key / "broadline_scan.json"
        if not path.exists():
            continue
        d = json.loads(path.read_text())
        seg = float(d.get("segment_s", DEFAULT_SEG))
        df = 1.0 / max(seg, 1e-9)
        f_min = float(d.get("fmin_hz", DEFAULT_F_MIN))
        f_max = float(d.get("fmax_hz", DEFAULT_F_MAX))
        expo = {}
        ep = io_layout.OUTPUT_ROOT / "archival_survey" / key / "event_observations.json"
        if ep.exists():
            for o in json.loads(ep.read_text())["observations"]:
                expo[o["obsid"]] = o
        for det in _cluster_broad_detections(d.get("detections", []), 0.04):
            obsid = det.get("obsid")
            f = float(det["frequency_hz"])
            # 4%: broad-line rows are often the drift/shoulder of a known
            # line (the 871.9 Hz case drifts 842->872 Hz, r=0.83 with rate).
            # kHz twin peaks are >=10% apart, so this cannot merge a real pair.
            if any(r["obsid"] == obsid
                   and abs(r["frequency_hz"] - f) <= 0.04 * f
                   for r in existing):
                continue
            info = expo.get(obsid, {})
            mjd = info.get("time_mjd")
            row = _component(obsid, mapping.get(obsid, key), mjd, to_date(mjd),
                             info.get("exposure_s"), det["frequency_hz"],
                             det.get("quality_factor"), det.get("rms_fraction"),
                             det["delta_bic"], det.get("rate"), None,
                             "broadline_multiseed", seg, 1, "broadline_fit")
            row["admission"] = "broadline_provisional"
            row["edge_reason"] = _edge_reason(row, f_min, f_max, df)
            row["edge_flag"] = row["edge_reason"] is not None
            row["n_windows"] = None
            row["freq_min_hz"] = row["frequency_hz"]
            row["freq_max_hz"] = row["frequency_hz"]
            rows.append(row)
    return rows


def _xronos_components(mapping, to_date, existing):
    """Pointed XRONOS survey features, de-duplicated against ``existing``."""
    rows = []
    for key in KEYS:
        path = io_layout.OUTPUT_ROOT / "xronos_survey" / key / "xronos_scan.json"
        if not path.exists():
            continue
        d = json.loads(path.read_text())
        seg = float(d.get("segment_s", 16.0))
        df = 1.0 / max(seg, 1e-9)
        f_min = float(d.get("fmin_hz", DEFAULT_F_MIN))
        f_max = float(d.get("fmax_hz", DEFAULT_F_MAX))
        expo = {}
        ep = io_layout.OUTPUT_ROOT / "archival_survey" / key / "event_observations.json"
        if ep.exists():
            for o in json.loads(ep.read_text())["observations"]:
                expo[o["obsid"]] = o
        for det in d.get("detections", []):
            obsid = det.get("obsid")
            f = float(det["frequency_hz"])
            if any(r["obsid"] == obsid
                   and abs(r["frequency_hz"] - f) <= 0.02 * f
                   for r in existing):
                continue
            info = expo.get(obsid, {})
            mjd = info.get("time_mjd")
            row = _component(obsid, mapping.get(obsid, key), mjd, to_date(mjd),
                             info.get("exposure_s"), f,
                             det.get("quality_factor"), det.get("rms_fraction"),
                             det.get("delta_bic"), det.get("rate"), None,
                             "xronos_pds_survey", seg, det.get("n_segments"),
                             "lorentzian_fit")
            row["admission"] = "xronos_provisional"
            row["edge_reason"] = _edge_reason(row, f_min, f_max, df)
            row["edge_flag"] = row["edge_reason"] is not None
            row["n_windows"] = None
            row["freq_min_hz"] = row["frequency_hz"]
            row["freq_max_hz"] = row["frequency_hz"]
            rows.append(row)
    return rows


# ------------------------------------------------------------ vetting and U38
def load_vetting(root: Path | None = None) -> dict[tuple[str, str], dict]:
    """Energy-coherence vetting verdicts keyed by ``(source, obsid)``."""
    root = Path(root) if root is not None else VET_ROOT
    out: dict[tuple[str, str], dict] = {}
    if not root.exists():
        return out
    for path in sorted(root.glob("*/*.json")):
        try:
            d = json.loads(path.read_text())
        except Exception:  # noqa: BLE001
            continue
        if "source" in d and "obsid" in d and "verdict" in d:
            out[(str(d["source"]), str(d["obsid"]))] = d
    summary = root / "summary.json"
    if summary.exists():
        try:
            s = json.loads(summary.read_text())
        except Exception:  # noqa: BLE001
            s = {}
        for row in s.get("rows", []) if isinstance(s, dict) else []:
            if "source" in row and "obsid" in row and "verdict" in row:
                out.setdefault((str(row["source"]), str(row["obsid"])), row)
    return out


def load_u38(path: Path | None = None) -> dict:
    """The regenerated U38 broad-transient verdict (empty when absent)."""
    path = Path(path) if path is not None else U38_PATH
    if not path.exists():
        return {}
    try:
        return json.loads(path.read_text())
    except Exception:  # noqa: BLE001
        return {}


def _apply_demotions(components, vetting, u38, mapping):
    """Annotate components with edge/weak/veto/U38 statuses.

    Returns ``(live, rejected, demoted, provenance)`` where ``live`` components
    are eligible for line de-duplication.
    """
    live, rejected, demoted = [], [], []
    u38_obsid = (u38 or {}).get("obsid")
    u38_source = mapping.get(u38_obsid) if u38_obsid else None
    u38_verdict = (u38 or {}).get("verdict")
    u38_f0 = None
    if u38:
        u38_f0 = (u38.get("design") or {}).get("fixed_frequency_hz")
        if u38_f0 is None:
            u38_f0 = (u38.get("observed") or {}).get("fixed_frequency_hz")
        if u38_f0 is None:
            u38_f0 = 844.111336738977
    u38_active = bool(u38 and u38_verdict and u38_verdict != "confirmed-transient")

    for c in components:
        prior = c["admission"]
        if c["edge_flag"]:
            c["prior_admission"] = prior
            c["admission"] = "rejected_edge"
            c["status"] = "rejected"
            c["status_reason"] = f"edge/pedestal artifact: {c['edge_reason']}"
            rejected.append(c)
            continue
        if c["method"] == "survey_256":
            sigma = c.get("sigma_trials")
            weak = (c["delta_bic"] is not None and c["delta_bic"] < WEAK_DBIC
                    and (sigma is None or sigma < LIVE_SIGMA_TRIALS))
            if weak:
                c["prior_admission"] = prior
                c["admission"] = "rejected_weak"
                c["status"] = "rejected"
                c["status_reason"] = (
                    f"weak window: Delta-BIC {c['delta_bic']:.1f} < {WEAK_DBIC:.0f}"
                    + (f", trials-corrected sigma {sigma:.2f} < {LIVE_SIGMA_TRIALS:.0f}"
                       if sigma is not None else ""))
                rejected.append(c)
                continue
        v = vetting.get((c["source"], c["obsid"]))
        if v and v.get("verdict") != "keep-provisional":
            vf = v.get("survey_frequency_hz")
            if vf is None or abs(c["frequency_hz"] - float(vf)) <= VET_TOL * float(vf):
                c["prior_admission"] = prior
                c["admission"] = "demoted"
                c["status"] = "demoted"
                reasons = v.get("reasons") or []
                c["status_reason"] = (
                    "energy-coherence veto (docs/VETTING.md): "
                    + ("; ".join(str(r) for r in reasons) if reasons
                       else "verdict demote"))
                demoted.append(c)
                continue
        if (u38_active and c["obsid"] == u38_obsid and c["source"] == u38_source
                and abs(c["frequency_hz"] - float(u38_f0)) <= U38_TOL * float(u38_f0)):
            c["prior_admission"] = prior
            c["admission"] = "withdrawn"
            c["status"] = "withdrawn"
            c["status_reason"] = (
                "U38 broad transient " + str(u38_verdict) + ": "
                + str(u38.get("verdict_reason") or ""))
            demoted.append(c)
            continue
        live.append(c)

    matched_vet = {(c["source"], c["obsid"]) for c in components}
    provenance = {
        "u38": {"present": bool(u38), "verdict": u38_verdict,
                "obsid": u38_obsid, "fixed_frequency_hz": u38_f0,
                "active": u38_active},
        "vetting": [],
    }
    for (src, obsid), v in sorted(vetting.items()):
        provenance["vetting"].append({
            "source": src, "obsid": obsid,
            "survey_frequency_hz": v.get("survey_frequency_hz"),
            "verdict": v.get("verdict"),
            "reasons": v.get("reasons") or [],
            "catalogue_component_matched": (src, obsid) in matched_vet,
        })
    return live, rejected, demoted, provenance


# --------------------------------------------------------------- line merging
def _line_support(items):
    counts = defaultdict(int)
    for c in items:
        counts[c["method"]] += 1
    return ";".join(f"{m}:{n}" for m, n in sorted(counts.items()))


def _merge_line(items):
    """Collapse one (source, obsid, <=3% line) component cluster into a line."""
    survey = [c for c in items if c["method"] == "survey_256"]
    coadded = [c for c in items if c["method"] == "coadded_pds"]
    broad = [c for c in items if c["method"] == "broadline_multiseed"]
    xronos = [c for c in items if c["method"] == "xronos_pds_survey"]
    freqs = [float(c["frequency_hz"]) for c in items]
    base = dict(items[0])
    base["status"] = "accepted"
    base["status_reason"] = None
    base["prior_admission"] = None
    base["freq_min_hz"] = float(min(freqs))
    base["freq_max_hz"] = float(max(freqs))
    base["support"] = _line_support(items)

    if survey:
        primary = max(survey, key=lambda c: c["delta_bic"])
        row = dict(primary)
        row["method"] = "survey_256"
        row["n_windows"] = len(survey)
        row["n_segments"] = len(survey)  # window support
        row["window_start_s"] = primary.get("window_start_s")
        row["freq_min_hz"] = float(min(freqs))
        row["freq_max_hz"] = float(max(freqs))
        row["support"] = _line_support(items)
        row["coadded_dbic"] = None
        if coadded:
            best = max(coadded, key=lambda c: c["delta_bic"])
            row["n_scales"] = best["n_scales"]
            row["f_scale_spread"] = best["f_scale_spread"]
            row["coadded_dbic"] = best["delta_bic"]
        else:
            row["n_scales"] = 1
            row["f_scale_spread"] = None
        sigma = max((c.get("sigma_trials") or 0.0) for c in survey)
        row["sigma_trials"] = sigma
        row["n_trials_source"] = primary.get("n_trials_source")
        # Confirmation: trials-corrected threshold OR same-observation
        # corroboration (>= 2 windows in this line, or a strong coadded line
        # in this line).  Cross-epoch coincidences are never used.
        corroborated = (len(survey) >= 2) or (
            row["coadded_dbic"] is not None
            and row["coadded_dbic"] >= COADDED_CORROBORATION_DBIC)
        if sigma >= STRONG_SIGMA_TRIALS or (
                sigma >= LIVE_SIGMA_TRIALS and corroborated):
            row["admission"] = "survey"
        else:
            row["admission"] = "survey_provisional"
        row["status"] = "accepted"
        row["status_reason"] = None
        row["prior_admission"] = None
        row["edge_flag"] = False
        row["edge_reason"] = None
        return row

    if coadded:
        primary = max(coadded, key=lambda c: c["delta_bic"])
        row = dict(primary)
        row["method"] = "coadded_pds"
        row["n_windows"] = None
        row["freq_min_hz"] = float(min(freqs))
        row["freq_max_hz"] = float(max(freqs))
        row["support"] = _line_support(items)
        row["coadded_dbic"] = primary["delta_bic"]
        row["admission"] = "coadded_provisional"
        row["status"] = "accepted"
        row["status_reason"] = None
        row["prior_admission"] = None
        return row

    if broad:
        primary = max(broad, key=lambda c: c["delta_bic"])
        row = dict(primary)
        row["method"] = "broadline_multiseed"
        row["n_windows"] = None
        row["freq_min_hz"] = float(min(freqs))
        row["freq_max_hz"] = float(max(freqs))
        row["support"] = _line_support(items)
        row["admission"] = "broadline_provisional"
        row["status"] = "accepted"
        row["status_reason"] = None
        row["prior_admission"] = None
        return row

    primary = max(xronos, key=lambda c: c["delta_bic"])
    row = dict(primary)
    row["method"] = "xronos_pds_survey"
    row["n_windows"] = None
    row["freq_min_hz"] = float(min(freqs))
    row["freq_max_hz"] = float(max(freqs))
    row["support"] = _line_support(items)
    row["admission"] = "xronos_provisional"
    row["status"] = "accepted"
    row["status_reason"] = None
    row["prior_admission"] = None
    return row


def _cluster_components(live):
    """Group live components by (source, obsid) and anchor-relative <=3% line."""
    by_obs = defaultdict(list)
    for c in live:
        by_obs[(c["source"], c["obsid"])].append(c)
    lines = []
    for (src, obsid), comps in sorted(by_obs.items()):
        comps = sorted(comps, key=lambda c: c["frequency_hz"])
        clusters = []
        for c in comps:
            f = float(c["frequency_hz"])
            for cl in clusters:
                if abs(f - cl["anchor"]) <= LINE_TOL * cl["anchor"]:
                    cl["items"].append(c)
                    break
            else:
                clusters.append({"anchor": f, "items": [c]})
        for cl in clusters:
            lines.append(_merge_line(cl["items"]))
    return lines


# ---------------------------------------------------------------------- output
def _write_csv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _source_summary(accepted, rejected, demoted, key):
    sub = [r for r in accepted if r["source"] == key]
    rej = [r for r in rejected if r["source"] == key]
    dem = [r for r in demoted if r["source"] == key]
    if not sub and not rej and not dem:
        return None
    return {
        "n_lines": len(sub),
        "n_obs": len({r["obsid"] for r in sub}),
        "n_windows_survey": int(sum(r.get("n_windows") or 0 for r in sub)),
        "n_confirmed": sum(1 for r in sub
                           if r["admission"] in ("survey", "coadded_corroborated")),
        "n_provisional": sum(1 for r in sub
                             if r["admission"] in ("survey_provisional",
                                                   "coadded_provisional",
                                                   "broadline_provisional",
                                                   "xronos_provisional")),
        "n_rejected": len(rej),
        "n_demoted": sum(1 for r in dem if r["status"] == "demoted"),
        "n_withdrawn": sum(1 for r in dem if r["status"] == "withdrawn"),
        "n_methods": {m: sum(1 for r in sub if r["method"] == m)
                      for m in sorted({r["method"] for r in sub})},
        "n_admissions": {a: sum(1 for r in sub if r["admission"] == a)
                         for a in sorted({r["admission"] for r in sub})},
        "date_min": min(str(r["date_utc"]) for r in sub) if sub else None,
        "date_max": max(str(r["date_utc"]) for r in sub) if sub else None,
        "freq_min": min(r["frequency_hz"] for r in sub) if sub else None,
        "freq_max": max(r["frequency_hz"] for r in sub) if sub else None,
    }


def build_catalogue(vet_root: Path | None = None,
                    u38_path: Path | None = None) -> dict:
    """Assemble accepted/rejected/demoted rows and the summary."""
    from astropy.time import Time

    def to_date(mjd):
        if not mjd:
            return None
        return Time(float(mjd), format="mjd", scale="utc").isot

    mapping = _source_map()
    trial_counts = survey_trial_counts()
    survey = _survey_components(mapping, to_date, trial_counts)
    coadded = _multiscale_components(mapping, to_date)
    broad = _broadline_components(mapping, to_date, survey + coadded)
    xronos = _xronos_components(mapping, to_date, survey + coadded + broad)
    components = survey + coadded + broad + xronos
    vetting = load_vetting(vet_root)
    u38 = load_u38(u38_path)
    live, rejected, demoted, provenance = _apply_demotions(
        components, vetting, u38, mapping)
    lines = _cluster_components(live)
    rows = lines + rejected + demoted
    rows.sort(key=lambda r: (r["source"], r["date_mjd"] or 0,
                             r["frequency_hz"] or 0, r["segment_s"]))
    accepted = [r for r in rows if r["status"] == "accepted"]
    rejected = [r for r in rows if r["status"] == "rejected"]
    demoted = [r for r in rows if r["status"] in ("demoted", "withdrawn")]
    summary = {}
    for key in KEYS:
        s = _source_summary(accepted, rejected, demoted, key)
        if s is not None:
            summary[key] = s
    totals = {
        "n_lines": len(accepted),
        "n_obs": len({(r["source"], r["obsid"]) for r in accepted}),
        "n_windows_survey": int(sum(r.get("n_windows") or 0 for r in accepted)),
        "n_confirmed": sum(1 for r in accepted
                           if r["admission"] in ("survey", "coadded_corroborated")),
        "n_provisional": sum(1 for r in accepted
                             if r["admission"] in ("survey_provisional",
                                                   "coadded_provisional",
                                                   "broadline_provisional",
                                                   "xronos_provisional")),
        "n_rejected": len(rejected),
        "n_demoted": sum(1 for r in demoted if r["status"] == "demoted"),
        "n_withdrawn": sum(1 for r in demoted if r["status"] == "withdrawn"),
        "n_components": len(components),
    }
    summary["_totals"] = totals
    summary["_provenance"] = {
        **provenance,
        "survey_multiplicity": trial_counts,
        "admission_rule": {
            "line_tolerance": LINE_TOL,
            "weak_dbic": WEAK_DBIC,
            "strong_sigma_trials": STRONG_SIGMA_TRIALS,
            "live_sigma_trials": LIVE_SIGMA_TRIALS,
            "coadded_corroboration_dbic": COADDED_CORROBORATION_DBIC,
            "cross_epoch_promotion": False,
            "vetting_tolerance": VET_TOL,
            "u38_tolerance": U38_TOL,
        },
    }
    return {"rows": rows, "accepted": accepted, "rejected": rejected,
            "demoted": demoted, "summary": summary,
            "provenance": provenance}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vet-root", default=None,
                    help="vetting JSON root (default outputs/xronos_band_vet)")
    ap.add_argument("--u38-json", default=None,
                    help="U38 broad-transient JSON (default outputs/.../broad_transient_40028-01-09-00.json)")
    ap.add_argument("--print-only", action="store_true",
                    help="build and print the summary without writing products")
    args = ap.parse_args(argv)
    built = build_catalogue(
        Path(args.vet_root) if args.vet_root else None,
        Path(args.u38_json) if args.u38_json else None)
    accepted, rejected, demoted = built["accepted"], built["rejected"], built["demoted"]
    summary = built["summary"]
    if not args.print_only:
        out = io_layout.OUTPUT_ROOT / "archival_survey"
        out.mkdir(parents=True, exist_ok=True)
        _write_csv(out / "qpo_frequency_catalog.csv", accepted)
        _write_csv(out / "qpo_frequency_catalog_rejected.csv", rejected)
        _write_csv(out / "qpo_frequency_catalog_demoted.csv", demoted)
        _write_csv(out / "qpo_frequency_catalog_all.csv", built["rows"])
        (out / "qpo_frequency_catalog.json").write_text(
            json.dumps({"n": len(accepted), "n_rejected": len(rejected),
                        "n_demoted": sum(1 for r in demoted if r["status"] == "demoted"),
                        "n_withdrawn": sum(1 for r in demoted if r["status"] == "withdrawn"),
                        "n_lines": len(accepted),
                        "n_obs": len({(r["source"], r["obsid"]) for r in accepted}),
                        "rows": accepted, "rejected": rejected,
                        "demoted": demoted,
                        "summary": summary}, indent=2) + "\n")
        (out / "qpo_frequency_catalog_summary.json").write_text(
            json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    tot = summary["_totals"]
    print(f"accepted={len(accepted)} lines / {tot['n_obs']} obsids "
          f"(confirmed={tot['n_confirmed']}, provisional={tot['n_provisional']}); "
          f"rejected={len(rejected)}; demoted={tot['n_demoted']}; "
          f"withdrawn={tot['n_withdrawn']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
