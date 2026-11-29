"""U43: frequency-rate / date track analysis of the rebuilt QPO catalogue.

The archival catalogue (``outputs/archival_survey/qpo_frequency_catalog.csv``)
lists every accepted QPO candidate with a date, a 256 s-window count rate and an
admission tier.  This module answers the U43 question: does any
frequency-count-rate (or frequency-date) *track* survive the rebuilt catalogue?

Method (pre-registered before fitting)
--------------------------------------
* Inference uses confirmed rows only: ``admission`` in
  ``{survey, coadded_corroborated}``.  ``coadded_provisional`` rows and rows
  whose source could not be mapped (``"?"``) are counted and described but
  never fitted.
* Peak identity (lower/upper kHz QPO) is assigned from the frequency alone,
  before any fit: lower kHz QPO ``< 900 Hz``, upper ``>= 900 Hz`` (twin kHz
  peaks are separated by 200-300 Hz; the confirmed catalogue range is
  702-872 Hz, so every confirmed row is a lower-peak detection).
* Track model: one common slope plus one free intercept per independent epoch
  (observation), ``f_ij = b_i + s * x_ij``.  Epochs never get separate slopes.
  This is the fixed-effects / parallel-track model.
* ``sigma_f`` is empirical: the within-epoch residual scatter after the common
  slope is removed.  It sets the slope error, so genuine within-epoch QPO
  drift counts as noise (conservative).
* Null: a block permutation that shuffles the predictor *within* each epoch,
  preserving the block structure and every epoch's rate lever.  500 draws are
  the CI default; ``--permutations 10000`` reproduces the paper run.
* Robustness: drop the highest-leverage epoch, leave-one-epoch-out refits, a
  non-overlapping-window subset, a method-homogeneous (survey-only) refit, and
  Theil-Sen plus an epoch bootstrap.
* Power: the 3-sigma slope threshold of the observed design and the number of
  epochs / per-epoch rate lever needed to reach 3 sigma for reference slopes.

Standalone usage::

    python pipeline/track_analysis.py                      # B=500, fast
    python pipeline/track_analysis.py --permutations 10000 # paper run

The command prints one JSON object (the verdict, catalogue description, every
track fit, robustness checks and the power table).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout

DEFAULT_CATALOGUE = io_layout.OUTPUT_ROOT / "archival_survey" / "qpo_frequency_catalog.csv"
CONFIRMED_ADMISSIONS = ("survey", "coadded_corroborated")
PROVISIONAL_ADMISSION = "coadded_provisional"
UNKNOWN_SOURCES = ("", "?")
LOWER_PEAK = "lower"
UPPER_PEAK = "upper"
UNASSIGNED_PEAK = "unassigned"
# Twin kHz peaks are separated by 200-300 Hz; the confirmed catalogue stops at
# 872 Hz, so 900 Hz cleanly separates the lower-peak detections from any upper
# peak (none present).  The assignment is a pure function of frequency and is
# therefore made before fitting.
PEAK_BOUNDARY_HZ = 900.0
DEFAULT_PERMUTATIONS = 500
DEFAULT_BOOTSTRAP = 1000
DEFAULT_SEED = 42
MAX_PERMUTATIONS = 100000
NUMERIC_COLUMNS = (
    "date_mjd", "frequency_hz", "mean_rate", "window_start_s", "segment_s",
    "exposure_s", "quality_factor", "delta_bic",
)


# --------------------------------------------------------------- input loading
def _as_float(value):
    """Finite float or None; tolerates CSV strings, blanks and NaN."""
    if value is None:
        return None
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        out = float(value)
        return out if math.isfinite(out) else None
    text = str(value).strip()
    if not text:
        return None
    try:
        out = float(text)
    except ValueError:
        return None
    return out if math.isfinite(out) else None


def load_catalogue(path=DEFAULT_CATALOGUE):
    """Read a catalogue CSV into dict rows with numeric columns parsed."""
    rows = []
    with open(Path(path), newline="") as handle:
        for record in csv.DictReader(handle):
            row = dict(record)
            for column in NUMERIC_COLUMNS:
                row[column] = _as_float(record.get(column))
            rows.append(row)
    return rows


def select_confirmed(rows):
    """Split rows into the confirmed inference set and the described remainder."""
    confirmed = []
    excluded = {"coadded_provisional": [], "unknown_source": [], "other": []}
    for row in rows:
        source = (row.get("source") or "").strip()
        if source in UNKNOWN_SOURCES:
            excluded["unknown_source"].append(row)
            continue
        admission = (row.get("admission") or "").strip()
        if admission == PROVISIONAL_ADMISSION:
            excluded["coadded_provisional"].append(row)
        elif admission in CONFIRMED_ADMISSIONS:
            confirmed.append(row)
        else:
            excluded["other"].append(row)
    return confirmed, excluded


# ------------------------------------------------------------------- peak tags
def assign_peak(frequency_hz):
    """Lower/upper kHz-peak identity from the frequency alone (pre-fit rule)."""
    frequency = _as_float(frequency_hz)
    if frequency is None:
        return UNASSIGNED_PEAK
    return LOWER_PEAK if frequency < PEAK_BOUNDARY_HZ else UPPER_PEAK


def epoch_of(row):
    """Independent-epoch key: one observation of one source."""
    return ((row.get("source") or "").strip(), str(row.get("obsid") or "").strip())


def _group_by_epoch(rows):
    groups = {}
    for row in rows:
        groups.setdefault(epoch_of(row), []).append(row)
    return groups


def attach_time_offsets(rows):
    """Copy rows that carry ``window_start_s`` and add a within-epoch offset [s]."""
    out = []
    for key in sorted(_group_by_epoch(rows)):
        usable = [row for row in _group_by_epoch(rows)[key]
                  if _as_float(row.get("window_start_s")) is not None]
        if not usable:
            continue
        first = min(_as_float(row["window_start_s"]) for row in usable)
        for row in usable:
            copy = dict(row)
            copy["time_offset_s"] = _as_float(row["window_start_s"]) - first
            out.append(copy)
    return out


def select_non_overlapping(rows):
    """Greedy non-overlapping 256 s-window subset; rows without a start are unusable.

    Overlapping survey windows share photons and are not independent samples.
    Returns ``(selected_rows, n_rows_without_window_start)``.
    """
    selected = []
    unusable = 0
    for key in sorted(_group_by_epoch(rows)):
        pending = []
        for row in _group_by_epoch(rows)[key]:
            start = _as_float(row.get("window_start_s"))
            if start is None:
                unusable += 1
                continue
            segment = _as_float(row.get("segment_s"))
            pending.append((start, segment if segment is not None else 0.0, row))
        pending.sort(key=lambda item: item[0])
        last_end = None
        for start, segment, row in pending:
            if last_end is not None and start < last_end - 1e-9:
                continue
            selected.append(row)
            last_end = start + segment
    return selected, unusable


# ------------------------------------------------------------- the track model
def _center_within_epoch(rows, predictor):
    """Center ``y=frequency`` and ``x=predictor`` inside every epoch.

    Returns ``(points, epoch_info, n_rows)`` where each point is
    ``(epoch_key, dx, dy)``.  A per-epoch intercept is the fixed effect; the
    common slope is the only between-epoch parameter of interest.
    """
    groups = {}
    dates = {}
    for row in rows:
        x = _as_float(row.get(predictor))
        y = _as_float(row.get("frequency_hz"))
        if x is None or y is None:
            continue
        key = epoch_of(row)
        groups.setdefault(key, []).append((x, y))
        dates.setdefault(key, row.get("date_mjd"))
    points = []
    epoch_info = []
    n_rows = 0
    for key in sorted(groups):
        pairs = groups[key]
        count = len(pairs)
        n_rows += count
        xs = [pair[0] for pair in pairs]
        ys = [pair[1] for pair in pairs]
        x_bar = sum(xs) / count
        y_bar = sum(ys) / count
        dx = [value - x_bar for value in xs]
        dy = [value - y_bar for value in ys]
        sxx = sum(value * value for value in dx)
        sxy = sum(a * b for a, b in zip(dx, dy))
        epoch_info.append({
            "source": key[0],
            "obsid": key[1],
            "n": count,
            "date_mjd": _as_float(dates.get(key)),
            "x_mean": x_bar,
            "x_lever": max(xs) - min(xs),
            "sxx": sxx,
            "within_epoch_slope": (sxy / sxx) if sxx > 0 else None,
            "frequency_mean_hz": y_bar,
        })
        for a, b in zip(dx, dy):
            points.append((key, a, b))
    return points, epoch_info, n_rows


def _two_sided_sigma(p_value):
    """Gaussian two-sided sigma equivalent of a p-value."""
    if p_value is None:
        return None
    p_value = float(p_value)
    if not math.isfinite(p_value):
        return None
    if p_value <= 0.0:
        return float("inf")
    if p_value >= 1.0:
        return 0.0
    return _bisect_sigma(p_value)


def _permutation_p(points, sxx, slope, permutations, seed):
    """Block permutation: shuffle the predictor within every epoch."""
    if permutations is None or int(permutations) <= 0 or sxx <= 0:
        return None, None
    draws = int(permutations)
    blocks = {}
    for key, dx, dy in points:
        blocks.setdefault(key, []).append((dx, dy))
    block_list = [blocks[key] for key in sorted(blocks)]
    rng = random.Random(seed)
    at_least = 0
    for _ in range(draws):
        shuffled_sxy = 0.0
        for block in block_list:
            values = [item[0] for item in block]
            rng.shuffle(values)
            shuffled_sxy += sum(value * item[1] for value, item in zip(values, block))
        if abs(shuffled_sxy / sxx) >= abs(slope) - 1e-15:
            at_least += 1
    p_value = (1.0 + at_least) / (draws + 1.0)
    return p_value, _two_sided_sigma(p_value)


def fit_common_slope(rows, predictor="mean_rate", permutations=0, seed=DEFAULT_SEED):
    """Fixed-effect fit: one common slope + one intercept per epoch.

    ``slope`` is in ``Hz`` per predictor unit (Hz per c/s for ``mean_rate``).
    ``sigma_f`` is the within-epoch residual scatter after removing the slope.
    """
    points, epoch_info, n_rows = _center_within_epoch(rows, predictor)
    if not points:
        return {"status": "no_data", "predictor": predictor, "n_rows": 0, "n_epochs": 0}
    n_epochs = len(epoch_info)
    sxx = sum(dx * dx for _, dx, _ in points)
    sxy = sum(dx * dy for _, dx, dy in points)
    if sxx <= 0:
        return {"status": "no_within_epoch_leverage", "predictor": predictor,
                "n_rows": n_rows, "n_epochs": n_epochs}
    dof = n_rows - n_epochs - 1
    if dof <= 0:
        return {"status": "insufficient_dof", "predictor": predictor, "n_rows": n_rows,
                "n_epochs": n_epochs, "dof": dof}
    slope = sxy / sxx
    residuals = [dy - slope * dx for _, dx, dy in points]
    rss = sum(value * value for value in residuals)
    sigma_f = math.sqrt(rss / dof)
    slope_error = sigma_f / math.sqrt(sxx)
    t_stat = slope / slope_error
    p_normal = math.erfc(abs(t_stat) / math.sqrt(2.0))
    p_permutation, sigma_permutation = _permutation_p(
        points, sxx, slope, permutations, seed)
    return {
        "status": "ok",
        "predictor": predictor,
        "n_rows": n_rows,
        "n_epochs": n_epochs,
        "dof": dof,
        "sxx": sxx,
        "slope": slope,
        "slope_error": slope_error,
        "sigma_f": sigma_f,
        "t": t_stat,
        "p_normal": p_normal,
        "sigma_normal": abs(t_stat),
        "p_permutation": p_permutation,
        "sigma_permutation": sigma_permutation,
        "permutations": int(permutations or 0),
        "epochs": epoch_info,
    }


def theil_sen_slope(rows, predictor="mean_rate"):
    """Median pairwise slope of the epoch-centered data (robust slope check)."""
    points, _, _ = _center_within_epoch(rows, predictor)
    slopes = []
    for i in range(len(points)):
        for j in range(i + 1, len(points)):
            dx = points[i][1] - points[j][1]
            if abs(dx) <= 1e-9:
                continue
            slopes.append((points[i][2] - points[j][2]) / dx)
    if not slopes:
        return None
    slopes.sort()
    count = len(slopes)
    if count % 2:
        return slopes[count // 2]
    return 0.5 * (slopes[count // 2 - 1] + slopes[count // 2])


def _percentile(sorted_values, quantile):
    if not sorted_values:
        return None
    position = quantile * (len(sorted_values) - 1)
    low = int(math.floor(position))
    high = int(math.ceil(position))
    return sorted_values[low] + (sorted_values[high] - sorted_values[low]) * (position - low)


def bootstrap_slope_ci(rows, predictor="mean_rate", n_boot=DEFAULT_BOOTSTRAP,
                       seed=DEFAULT_SEED):
    """Epoch-resampling bootstrap of the common slope (68 % interval)."""
    groups = _group_by_epoch(rows)
    keys = sorted(groups)
    if len(keys) < 3 or n_boot is None or int(n_boot) <= 0:
        return None
    rng = random.Random(seed)
    slopes = []
    for _ in range(int(n_boot)):
        sampled = []
        for copy_index, key in enumerate(rng.choices(keys, k=len(keys))):
            for row in groups[key]:
                clone = dict(row)
                clone["obsid"] = f"{row.get('obsid')}#{copy_index}"
                sampled.append(clone)
        fit = fit_common_slope(sampled, predictor=predictor, permutations=0, seed=seed)
        if fit.get("status") == "ok" and math.isfinite(fit["slope"]):
            slopes.append(fit["slope"])
    if len(slopes) < 10:
        return None
    slopes.sort()
    return {
        "n_bootstrap": len(slopes),
        "p16": _percentile(slopes, 0.16),
        "p50": _percentile(slopes, 0.50),
        "p84": _percentile(slopes, 0.84),
    }


# -------------------------------------------------------------------- analysis
def analyse_track(rows, permutations=DEFAULT_PERMUTATIONS, seed=DEFAULT_SEED,
                  bootstrap=DEFAULT_BOOTSTRAP):
    """Fit and stress-test one (source, peak) track group."""
    groups = _group_by_epoch(rows)
    frequencies = [value for value in (_as_float(row.get("frequency_hz")) for row in rows)
                   if value is not None]
    rates = [value for value in (_as_float(row.get("mean_rate")) for row in rows)
             if value is not None]
    epochs = []
    for key in sorted(groups):
        first = groups[key][0]
        epochs.append({"source": key[0], "obsid": key[1],
                       "date_mjd": _as_float(first.get("date_mjd")),
                       "n": len(groups[key])})
    source = (rows[0].get("source") or "") if rows else ""
    peak = assign_peak(rows[0].get("frequency_hz")) if rows else UNASSIGNED_PEAK
    track = {
        "source": source,
        "peak": peak,
        "n_rows": len(rows),
        "n_epochs": len(epochs),
        "frequency_min_hz": min(frequencies) if frequencies else None,
        "frequency_max_hz": max(frequencies) if frequencies else None,
        "rate_min_cps": min(rates) if rates else None,
        "rate_max_cps": max(rates) if rates else None,
        "epochs": epochs,
        "testable": False,
        "status": "untested",
        "reason": None,
        "fit": None,
        "robustness": None,
        "time_track": None,
        "date_track": {
            "identifiable": False,
            "reason": ("a per-epoch intercept absorbs the epoch date exactly "
                       "(date is constant within an epoch): one slope + per-epoch "
                       "intercept is collinear for the between-epoch date model"),
        },
    }
    if len(epochs) < 3:
        track["status"] = "too_few_epochs"
        track["reason"] = (f"{len(epochs)} independent epoch(s); per-epoch intercepts plus one "
                           "slope need at least 3 epochs (and >=2 with a finite rate lever)")
        return track
    fit = fit_common_slope(rows, predictor="mean_rate",
                           permutations=permutations, seed=seed)
    if fit.get("status") != "ok":
        track["status"] = fit.get("status", "fit_failed")
        track["reason"] = "the common-slope fit is degenerate for this group"
        return track
    track["fit"] = fit
    track["testable"] = True
    track["status"] = "fit"

    robustness = {}
    highest = max(fit["epochs"], key=lambda item: item["sxx"])
    drop_key = (highest["source"], highest["obsid"])
    kept = [row for row in rows if epoch_of(row) != drop_key]
    drop_fit = fit_common_slope(kept, predictor="mean_rate",
                                permutations=permutations, seed=seed)
    robustness["drop_highest_leverage_epoch"] = {
        "dropped_epoch": f"{drop_key[0]}/{drop_key[1]}",
        "status": drop_fit.get("status"),
        "fit": drop_fit if drop_fit.get("status") == "ok" else None,
    }
    leave_one_out = []
    for item in fit["epochs"]:
        key = (item["source"], item["obsid"])
        subset = [row for row in rows if epoch_of(row) != key]
        loo_fit = fit_common_slope(subset, predictor="mean_rate",
                                   permutations=0, seed=seed)
        leave_one_out.append({
            "dropped_epoch": f"{key[0]}/{key[1]}",
            "n_rows": len(subset),
            "status": loo_fit.get("status"),
            "slope": loo_fit.get("slope"),
            "slope_error": loo_fit.get("slope_error"),
        })
    robustness["leave_one_epoch_out"] = leave_one_out
    non_overlap_rows, unusable_rows = select_non_overlapping(rows)
    non_overlap_fit = fit_common_slope(non_overlap_rows, predictor="mean_rate",
                                       permutations=permutations, seed=seed)
    robustness["non_overlapping_windows"] = {
        "n_rows_selected": len(non_overlap_rows),
        "n_rows_without_window_start": unusable_rows,
        "status": non_overlap_fit.get("status"),
        "fit": non_overlap_fit if non_overlap_fit.get("status") == "ok" else None,
    }
    survey_rows = [row for row in rows if (row.get("admission") or "").strip() == "survey"]
    survey_fit = fit_common_slope(survey_rows, predictor="mean_rate",
                                  permutations=permutations, seed=seed)
    robustness["survey_only_method_fit"] = (
        survey_fit if survey_fit.get("status") == "ok" else {"status": survey_fit.get("status")}
    )
    robustness["theil_sen"] = {"slope": theil_sen_slope(rows, predictor="mean_rate")}
    robustness["epoch_bootstrap"] = bootstrap_slope_ci(
        rows, predictor="mean_rate", n_boot=bootstrap, seed=seed)
    track["robustness"] = robustness

    timed = attach_time_offsets(rows)
    if timed:
        time_fit = fit_common_slope(timed, predictor="time_offset_s",
                                    permutations=permutations, seed=seed)
        if time_fit.get("status") == "ok":
            time_fit["slope_hz_per_day"] = time_fit["slope"] * 86400.0
            time_fit["slope_error_hz_per_day"] = time_fit["slope_error"] * 86400.0
            track["time_track"] = time_fit
        else:
            track["time_track"] = {"status": time_fit.get("status")}
    else:
        track["time_track"] = {"status": "no_time_metadata"}
    return track


def _power_block(fit):
    """Power table for one design (slope uncertainty scaled to epochs/lever)."""
    sigma_f = fit.get("sigma_f")
    epochs = fit.get("epochs") or []
    informative = [item for item in epochs
                   if item.get("n", 0) >= 2
                   and item.get("x_lever") is not None and item["x_lever"] > 0.0
                   and item.get("within_epoch_slope") is not None]
    if sigma_f is None or not informative:
        return None
    n_bar = sum(item["n"] for item in informative) / len(informative)
    lever_bar = sum(item["x_lever"] for item in informative) / len(informative)
    epochs_with_leverage = len(informative)
    slope = fit.get("slope")
    slope_error = fit.get("slope_error")
    if not slope_error or slope_error <= 0.0:
        return None

    def epochs_needed(target):
        if target <= 0.0:
            return None
        return 108.0 * sigma_f ** 2 / (target ** 2 * n_bar * lever_bar ** 2)

    def lever_needed(target, epoch_count):
        if target <= 0.0 or epoch_count <= 0:
            return None
        return math.sqrt(108.0 * sigma_f ** 2 / (target ** 2 * n_bar * epoch_count))

    targets = []
    for target in (0.02, 0.05, 0.10, 0.20):
        targets.append({
            "target_slope_hz_per_cps": target,
            "epochs_needed_at_observed_lever": epochs_needed(target),
            "rate_lever_cps_at_6_epochs": lever_needed(target, 6),
            "rate_lever_cps_at_10_epochs": lever_needed(target, 10),
            "rate_lever_cps_at_observed_epochs": lever_needed(target, epochs_with_leverage),
        })
    thresholds = [
        {"epochs": epoch_count,
         "three_sigma_slope_hz_per_cps":
             3.0 * math.sqrt(12.0 * sigma_f ** 2 / (epoch_count * n_bar * lever_bar ** 2))}
        for epoch_count in (6, 9, 10, 20, 50)
    ]
    observed = abs(slope) if slope is not None else None
    return {
        "sigma_f_hz": sigma_f,
        "epochs_with_rate_leverage": epochs_with_leverage,
        "windows_per_epoch": n_bar,
        "rate_lever_cps_per_epoch": lever_bar,
        "observed_slope_hz_per_cps": slope,
        "observed_slope_error_hz_per_cps": slope_error,
        "observed_3sigma_slope_threshold_hz_per_cps": 3.0 * slope_error,
        "epochs_needed_for_observed_slope": epochs_needed(observed) if observed is not None else None,
        "targets": targets,
        "sigma_threshold_vs_epochs": thresholds,
        "design": ("n windows uniformly spread over a per-epoch rate lever L; "
                   "sigma_s^2 = 12 sigma_f^2 / (m n L^2)"),
    }


def power_calculation(tracks):
    """Power table (primary design + homogeneous survey-only design)."""
    testable = [track for track in tracks if track.get("testable") and track.get("fit")]
    if not testable:
        return None
    primary = testable[0]
    primary_block = _power_block(primary["fit"])
    homogeneous = None
    robustness = primary.get("robustness") or {}
    homogeneous_fit = robustness.get("survey_only_method_fit")
    if isinstance(homogeneous_fit, dict) and homogeneous_fit.get("status") == "ok":
        homogeneous = _power_block(homogeneous_fit)
    result = {
        "primary_design": primary_block,
        "homogeneous_survey_only_design": homogeneous,
    }
    if primary_block:
        headline_target = [item for item in primary_block["targets"]
                           if item["target_slope_hz_per_cps"] == 0.10][0]
        result["headline"] = (
            "detecting a 0.10 Hz per c/s common slope at 3 sigma needs about "
            f"{headline_target['epochs_needed_at_observed_lever']:.0f} independent epochs "
            f"at the observed per-epoch rate lever of "
            f"{primary_block['rate_lever_cps_per_epoch']:.0f} c/s, or a per-epoch lever of "
            f"{headline_target['rate_lever_cps_at_10_epochs']:.0f} c/s with 10 epochs"
        )
    return result


def _catalogue_summary(catalogue_path, rows, confirmed, excluded):
    """Full-set description: accepted tiers, epochs, provisional/rejected rows."""
    admissions = {}
    sources = {}
    for row in rows:
        admission = str(row.get("admission"))
        admissions[admission] = admissions.get(admission, 0) + 1
        source = (row.get("source") or "?").strip()
        info = sources.setdefault(source, {"rows": 0, "epochs": set(), "admissions": {}})
        info["rows"] += 1
        info["epochs"].add(str(row.get("obsid") or ""))
        info["admissions"][admission] = info["admissions"].get(admission, 0) + 1
    provisional = excluded.get("coadded_provisional", [])
    unknown = excluded.get("unknown_source", [])
    other = excluded.get("other", [])
    confirmed_epochs = {(row.get("source"), str(row.get("obsid") or "")) for row in confirmed}
    provisional_epochs = {(row.get("source"), str(row.get("obsid") or ""))
                          for row in provisional}
    rejected_path = Path(catalogue_path).parent / (Path(catalogue_path).stem + "_rejected.csv")
    rejected = {"n_rows": 0, "reasons": {}}
    if rejected_path.exists():
        rejected_rows = load_catalogue(rejected_path)
        rejected["n_rows"] = len(rejected_rows)
        for row in rejected_rows:
            reason = str(row.get("edge_reason") or "unknown")
            rejected["reasons"][reason] = rejected["reasons"].get(reason, 0) + 1
    source_summary = {}
    for source in sorted(sources):
        info = sources[source]
        source_summary[source] = {
            "rows": info["rows"],
            "epochs": len(info["epochs"]),
            "admissions": info["admissions"],
        }
    return {
        "path": str(catalogue_path),
        "accepted_rows": len(rows),
        "admission_counts": admissions,
        "rejected": rejected,
        "confirmed_rows": len(confirmed),
        "confirmed_epochs": len(confirmed_epochs),
        "provisional_rows": len(provisional),
        "provisional_epochs": len(provisional_epochs),
        "unknown_source_rows": len(unknown),
        "other_rows": len(other),
        "sources": source_summary,
    }


def _verdict(tracks, power):
    """Track verdict: >=3 sigma in the fit and in both stress tests."""
    testable = [track for track in tracks if track.get("testable") and track.get("fit")]
    if not testable:
        return {
            "track_supported": False,
            "sigma": None,
            "primary": None,
            "checks": {},
            "criterion": ("block-permutation >=3 sigma in the common-slope fit AND in the "
                          "drop-highest-leverage and non-overlapping-window refits"),
            "conclusion": ("No frequency-rate track is statistically supportable: no "
                           "source/peak group has enough independent epochs. U43 remains "
                           "data-limited (see power)."),
        }
    primary = testable[0]
    fit = primary["fit"]
    sigma = fit.get("sigma_permutation")
    robustness = primary.get("robustness") or {}
    drop = ((robustness.get("drop_highest_leverage_epoch") or {}).get("fit")) or {}
    non_overlap = ((robustness.get("non_overlapping_windows") or {}).get("fit")) or {}
    drop_sigma = drop.get("sigma_permutation")
    non_overlap_sigma = non_overlap.get("sigma_permutation")
    supported = bool(
        sigma is not None and sigma >= 3.0
        and drop_sigma is not None and drop_sigma >= 3.0
        and non_overlap_sigma is not None and non_overlap_sigma >= 3.0
    )
    if supported:
        conclusion = ("A common frequency-rate track is supported at >=3 sigma and survives "
                      "the drop-highest-leverage and non-overlapping-window checks.")
    else:
        conclusion = ("No statistically supported frequency-rate track: the common-slope fit "
                      "does not reach 3 sigma in the block-permutation null and/or in the "
                      "drop-highest-leverage / non-overlapping-window refits. U43 remains "
                      "data-limited; the power table gives the epochs and rate lever needed.")
    reason_bits = []
    if sigma is None or sigma < 3.0:
        reason_bits.append("common-slope permutation sigma below 3")
    if drop_sigma is None or drop_sigma < 3.0:
        reason_bits.append("drop-highest-leverage sigma below 3")
    if non_overlap_sigma is None or non_overlap_sigma < 3.0:
        reason_bits.append("non-overlapping-window sigma below 3")
    verdict = {
        "track_supported": supported,
        "sigma": sigma,
        "primary": {
            "source": primary.get("source"),
            "peak": primary.get("peak"),
            "n_epochs": primary.get("n_epochs"),
            "n_rows": primary.get("n_rows"),
        },
        "checks": {
            "common_slope_sigma": sigma,
            "drop_highest_leverage_sigma": drop_sigma,
            "non_overlapping_windows_sigma": non_overlap_sigma,
        },
        "criterion": ("block-permutation >=3 sigma in the common-slope fit AND in the "
                      "drop-highest-leverage and non-overlapping-window refits"),
        "conclusion": conclusion,
    }
    if reason_bits:
        verdict["failed_checks"] = reason_bits
    if power and power.get("headline"):
        verdict["power_headline"] = power["headline"]
    return verdict


def _clean(value):
    """Recursively make a structure strict-JSON serialisable."""
    if isinstance(value, dict):
        return {str(key): _clean(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_clean(item) for item in value]
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, Path):
        return str(value)
    return value


def build_result(catalogue_path=DEFAULT_CATALOGUE, permutations=DEFAULT_PERMUTATIONS,
                 seed=DEFAULT_SEED, bootstrap=DEFAULT_BOOTSTRAP):
    """Run the whole U43 track analysis and return a strict-JSON structure."""
    if permutations is not None and int(permutations) < 0:
        raise ValueError("permutations must be >= 0")
    if permutations is not None and int(permutations) > MAX_PERMUTATIONS:
        raise ValueError(f"permutations must be <= {MAX_PERMUTATIONS}")
    catalogue_path = Path(catalogue_path)
    rows = load_catalogue(catalogue_path)
    confirmed, excluded = select_confirmed(rows)
    grouped = {}
    for row in confirmed:
        key = ((row.get("source") or "").strip(), assign_peak(row.get("frequency_hz")))
        grouped.setdefault(key, []).append(row)
    tracks = []
    for key in sorted(grouped):
        track = analyse_track(grouped[key], permutations=permutations,
                              seed=seed, bootstrap=bootstrap)
        track["source"] = key[0]
        track["peak"] = key[1]
        tracks.append(track)
    tracks.sort(key=lambda track: (1 if track.get("testable") else 0,
                                   track.get("n_epochs") or 0,
                                   track.get("n_rows") or 0), reverse=True)
    power = power_calculation(tracks)
    verdict = _verdict(tracks, power)
    notes = [
        ("Inference uses confirmed rows only (survey + coadded_corroborated); "
         "coadded_provisional rows and the unmapped '?' source are described but never fitted."),
        (f"Peak identity is assigned from frequency alone before fitting: lower kHz QPO "
         f"< {PEAK_BOUNDARY_HZ:g} Hz, upper kHz QPO >= {PEAK_BOUNDARY_HZ:g} Hz."),
        ("The between-epoch date slope is not identifiable: the per-epoch intercept absorbs "
         "the epoch date exactly; only the within-epoch time-offset track is fitted."),
        ("The frequency axis is kHz-QPO frequency and the predictor is the 256 s-window count "
         "rate; the epoch date enters only through the per-epoch intercept."),
        ("The block permutation shuffles the predictor within each epoch, so it preserves the "
         "block structure and every epoch's rate lever; 500 draws are the CI default and "
         "--permutations 10000 reproduces the paper run."),
        ("sigma_f is the empirical within-epoch residual scatter after the common slope is "
         "removed, so intrinsic QPO drift counts as noise (conservative)."),
    ]
    result = {
        "verdict": verdict,
        "settings": {
            "permutations": int(permutations or 0),
            "bootstrap": int(bootstrap or 0),
            "seed": int(seed),
            "catalogue": str(catalogue_path),
            "peak_boundary_hz": PEAK_BOUNDARY_HZ,
        },
        "catalogue": _catalogue_summary(catalogue_path, rows, confirmed, excluded),
        "peak_assignment": {
            "rule": (f"lower kHz QPO < {PEAK_BOUNDARY_HZ:g} Hz, upper kHz QPO >= "
                     f"{PEAK_BOUNDARY_HZ:g} Hz (twin kHz separation 200-300 Hz)"),
            "groups": [{"source": track["source"], "peak": track["peak"],
                        "n_rows": track["n_rows"]} for track in tracks],
        },
        "tracks": tracks,
        "power": power,
        "notes": notes,
    }
    return _clean(result)


# ------------------------------------------------------------------------ main
def main(argv=None):
    parser = argparse.ArgumentParser(
        description=("U43 frequency-rate track analysis of the rebuilt archival QPO catalogue. "
                     "Prints one JSON object; exits non-zero only if the catalogue cannot be read."),
    )
    parser.add_argument("--catalogue", type=Path, default=DEFAULT_CATALOGUE,
                        help="accepted catalogue CSV (default: outputs/archival_survey/)")
    parser.add_argument("--permutations", type=int, default=DEFAULT_PERMUTATIONS,
                        help=("within-epoch block-permutation draws (default 500 for CI; "
                              "10000 reproduces the paper run)"))
    parser.add_argument("--bootstrap", type=int, default=DEFAULT_BOOTSTRAP,
                        help="epoch-bootstrap resamples for the slope interval (default 1000)")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED, help="random seed")
    args = parser.parse_args(argv)
    if args.permutations < 0:
        parser.error("--permutations must be >= 0")
    if args.permutations > MAX_PERMUTATIONS:
        parser.error(f"--permutations must be <= {MAX_PERMUTATIONS}")
    result = build_result(args.catalogue, permutations=args.permutations,
                          seed=args.seed, bootstrap=args.bootstrap)
    print(json.dumps(result, indent=2))
    return 0



def _bisect_sigma(p_value):
    target = float(p_value)
    low, high = 0.0, 40.0
    for _ in range(200):
        middle = 0.5 * (low + high)
        if math.erfc(middle / math.sqrt(2.0)) > target:
            low = middle
        else:
            high = middle
    return float(0.5 * (low + high))


if __name__ == "__main__":
    raise SystemExit(main())
