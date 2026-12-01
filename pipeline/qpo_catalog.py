"""Build a dated catalogue of QPO candidates from the RXTE survey products.

Two row sources:

* ``work/archival_survey_cache/*.json`` — one row per 256 s survey window with
  a Lorentzian Delta-BIC > 5;
* ``outputs/archival_survey/<key>/multiscale_survey.json`` — one row per
  *line* per observation, taking the best scale among >= 3 scales that agree
  within 2 % (the ``method`` column distinguishes the two).

Edge fits are rejected objectively, not by a hardcoded 100 Hz: a Lorentzian
whose centroid is within its own HWHM (or 3 resolution elements) of the search
band edge, whose rms is pinned at the 2.0 fit bound, or whose Q is at the seed
grid minimum, is a boundary/pedestal artifact.  Rejected rows are written to a
separate CSV so the cut is auditable.

    python pipeline/qpo_catalog.py
"""
from __future__ import annotations

import csv
import glob
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout

KEYS = ["AQLX1", "4U1608", "4U1636", "4U1728"]
DEFAULT_F_MIN = 100.0
DEFAULT_F_MAX = 1200.0
DEFAULT_SEG = 256.0

COLUMNS = ["source", "obsid", "date_mjd", "date_utc", "exposure_s",
           "window_start_s", "frequency_hz", "quality_factor", "rms_fraction",
           "rms_method", "delta_bic", "mean_rate", "n_events", "method",
           "segment_s", "n_segments", "n_scales", "f_scale_spread",
           "admission", "edge_flag", "edge_reason"]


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


def _base_row(obsid, key, mjd, date, exposure, freq, q, rms, db, rate, n_events,
              method, segment_s, n_segments, rms_method):
    return {"source": key, "obsid": obsid, "date_mjd": mjd, "date_utc": date,
            "exposure_s": exposure, "window_start_s": None,
            "frequency_hz": float(freq), "quality_factor": float(q),
            "rms_fraction": float(rms), "rms_method": rms_method,
            "delta_bic": float(db), "mean_rate": rate, "n_events": n_events,
            "method": method, "segment_s": float(segment_s),
            "n_segments": n_segments, "n_scales": 1,
            "f_scale_spread": None, "admission": "survey",
            "edge_flag": False, "edge_reason": None}


def _survey_rows(mapping, to_date):
    rows = []
    for path in glob.glob(str(io_layout.WORK_ROOT / "archival_survey_cache" / "*.json")):
        try:
            d = json.loads(Path(path).read_text())
        except Exception:
            continue
        obsid = d.get("obsid")
        if not obsid:
            continue
        key = mapping.get(obsid, "?")
        mjd = d.get("time_mjd")
        date = to_date(mjd)
        f_min = float(d.get("f_min_hz", DEFAULT_F_MIN))
        f_max = float(d.get("f_max_hz", DEFAULT_F_MAX))
        seg = float(d.get("segment_s", DEFAULT_SEG))
        df = 1.0 / max(seg, 1e-9)
        for w in d.get("windows", []):
            row = _base_row(obsid, key, mjd, date, d.get("exposure_s"),
                            w.get("frequency_hz"), w.get("quality_factor"),
                            w.get("rms_fraction"), w.get("delta_bic"),
                            w.get("mean_rate"), w.get("n_events"),
                            "survey_256", seg, 1, "lorentzian_fit")
            row["window_start_s"] = w.get("time_s")
            row["edge_reason"] = _edge_reason(row, f_min, f_max, df)
            row["edge_flag"] = row["edge_reason"] is not None
            rows.append(row)
    # Admission tiers: a weak isolated window is provisional, a very weak one
    # is rejected, a strong or corroborated line is confirmed.
    live = [r for r in rows if not r["edge_flag"]]
    for r in rows:
        if r["edge_flag"]:
            continue
        corroborated = sum(
            1 for o in live
            if o is not r and o["source"] == r["source"]
            and abs(o["frequency_hz"] - r["frequency_hz"]) <= 0.03 * r["frequency_hz"])
        if r["delta_bic"] < 20.0:
            r["admission"] = "rejected_weak"
        elif r["delta_bic"] >= 50.0 or corroborated:
            r["admission"] = "survey"
        else:
            r["admission"] = "survey_provisional"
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


def _broadline_rows(mapping, to_date, existing):
    """Broad-line multi-seed detections (single-window, provisional)."""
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
            row = _base_row(obsid, mapping.get(obsid, key), mjd, to_date(mjd),
                            info.get("exposure_s"), det["frequency_hz"],
                            det.get("quality_factor"), det.get("rms_fraction"),
                            det["delta_bic"], det.get("rate"), None,
                            "broadline_multiseed", seg, 1, "broadline_fit")
            row["admission"] = "broadline_provisional"
            row["edge_reason"] = _edge_reason(row, f_min, f_max, df)
            row["edge_flag"] = row["edge_reason"] is not None
            rows.append(row)
    return rows


def _xronos_rows(mapping, to_date, existing):
    """Vetted provisional XRONOS survey features (single 16 s-window detection).

    Reads ``outputs/xronos_survey/<key>/xronos_scan.json`` (one entry per
    detection vetted on the host and kept as *provisional*).  A row is added
    only when no existing catalogue row for the same observation already sits
    within 2% of the frequency (the 2% rule that de-duplicates 256 s windows).
    """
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
            row = _base_row(obsid, mapping.get(obsid, key), mjd, to_date(mjd),
                            info.get("exposure_s"), f,
                            det.get("quality_factor"), det.get("rms_fraction"),
                            det.get("delta_bic"), det.get("rate"), None,
                            "xronos_pds_survey", seg, det.get("n_segments"),
                            "lorentzian_fit")
            row["admission"] = "xronos_provisional"
            row["edge_reason"] = _edge_reason(row, f_min, f_max, df)
            row["edge_flag"] = row["edge_reason"] is not None
            rows.append(row)
    return rows


def _multiscale_rows(mapping, to_date, survey_rows, min_scales=3, min_dbic=50.0):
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
                    row = _base_row(obsid, mapping.get(obsid, key),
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
                row = _base_row(obsid, mapping.get(obsid, key),
                                res.get("time_mjd"), to_date(res.get("time_mjd")),
                                res.get("exposure_s"), best["frequency_hz"],
                                best.get("quality_factor"), best.get("rms_fraction"),
                                best["delta_bic"], res.get("rate"), None,
                                "coadded_pds", best_scale,
                                res["scales"][f"{best_scale:g}"].get("n_segments"),
                                best.get("rms_method", "legacy_rms_int"))
                row["n_scales"] = len(cl["items"])
                row["f_scale_spread"] = float(max(freqs) - min(freqs))
                corroborated = any(
                    s["source"] == row["source"] and s["admission"] == "survey"
                    and abs(s["frequency_hz"] - row["frequency_hz"])
                    <= 0.03 * row["frequency_hz"]
                    for s in survey_rows)
                # An uncalibrated coadded line is kept but marked provisional;
                # track fits must use confirmed rows only (U43).
                row["admission"] = ("coadded_corroborated" if corroborated
                                    else "coadded_provisional")
                rows.append(row)
    return rows


def _write_csv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    from astropy.time import Time

    def to_date(mjd):
        if not mjd:
            return None
        return Time(float(mjd), format="mjd", scale="utc").isot

    mapping = _source_map()
    survey = _survey_rows(mapping, to_date)
    multi = _multiscale_rows(mapping, to_date, survey)
    multi = multi + _broadline_rows(mapping, to_date, survey + multi)
    multi = multi + _xronos_rows(mapping, to_date, survey + multi)
    # A strong coadded line may confirm a weak single-window survey row, and
    # that confirmed row may then confirm the coadded line.  A weak coadded
    # line (dBIC < 100) cannot confirm anything (the 871/865 leak).
    strong = [(r["source"], r["frequency_hz"]) for r in multi
              if not r["edge_flag"] and r["delta_bic"] >= 100.0]
    for r in survey:
        if r["admission"] == "survey_provisional" and any(
                src == r["source"]
                and abs(f - r["frequency_hz"]) <= 0.03 * r["frequency_hz"]
                for src, f in strong):
            r["admission"] = "survey"
    confirmed = [(r["source"], r["frequency_hz"]) for r in survey
                 if r["admission"] == "survey"]
    for r in multi:
        if r["admission"] == "coadded_provisional" and any(
                src == r["source"]
                and abs(f - r["frequency_hz"]) <= 0.03 * r["frequency_hz"]
                for src, f in confirmed):
            r["admission"] = "coadded_corroborated"
    rows = survey + multi
    rows.sort(key=lambda r: (r["source"], r["date_mjd"] or 0,
                             r["frequency_hz"] or 0, r["segment_s"]))
    accepted = [r for r in rows
                if not r["edge_flag"] and r["admission"] != "rejected_weak"]
    rejected = [r for r in rows
                if r["edge_flag"] or r["admission"] == "rejected_weak"]

    out = io_layout.OUTPUT_ROOT / "archival_survey"
    out.mkdir(parents=True, exist_ok=True)
    _write_csv(out / "qpo_frequency_catalog.csv", accepted)
    _write_csv(out / "qpo_frequency_catalog_rejected.csv", rejected)
    _write_csv(out / "qpo_frequency_catalog_all.csv", rows)
    (out / "qpo_frequency_catalog.json").write_text(
        json.dumps({"n": len(accepted), "n_rejected": len(rejected),
                    "rows": accepted, "rejected": rejected}, indent=2) + "\n")

    summary = {}
    for key in KEYS:
        sub = [r for r in accepted if r["source"] == key]
        rej = [r for r in rejected if r["source"] == key]
        if not sub and not rej:
            continue
        summary[key] = {
            "n": len(sub),
            "n_rejected": len(rej),
            "n_confirmed": sum(1 for r in sub
                               if r["admission"] in ("survey", "coadded_corroborated")),
            "n_provisional": sum(1 for r in sub
                                 if r["admission"] in ("survey_provisional",
                                                       "coadded_provisional",
                                                       "broadline_provisional",
                                                       "xronos_provisional")),
            "n_methods": {m: sum(1 for r in sub if r["method"] == m)
                          for m in sorted({r["method"] for r in sub})},
            "date_min": min(str(r["date_utc"]) for r in sub) if sub else None,
            "date_max": max(str(r["date_utc"]) for r in sub) if sub else None,
            "freq_min": min(r["frequency_hz"] for r in sub) if sub else None,
            "freq_max": max(r["frequency_hz"] for r in sub) if sub else None,
        }
    (out / "qpo_frequency_catalog_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    print(f"accepted={len(accepted)} rejected={len(rejected)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
