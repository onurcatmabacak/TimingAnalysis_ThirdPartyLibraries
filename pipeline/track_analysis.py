"""U43: frequency-rate / date track analysis of the rebuilt QPO catalogue.

The archival catalogue (``outputs/archival_survey/qpo_frequency_catalog.csv``)
lists every accepted QPO candidate with a date, a 256 s-window count rate and an
admission tier.  This module answers the U43 question: does any
frequency-count-rate (or frequency-date) *track* survive the rebuilt catalogue?

Method (pre-registered before fitting)
--------------------------------------
* Inference uses confirmed rows only: ``admission`` in
  ``{survey, coadded_corroborated}``.  ``coadded_provisional`` and
  ``broadline_provisional`` rows and rows whose source could not be mapped
  (``"?"``) are counted and described but never fitted.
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

Extended XRONOS sample (between-epoch)
--------------------------------------
The 53 XRONOS 16 s survey detections in AQLX1/4U1608/4U1636 (4U 1728-34 is
excluded as a separately audited sample) have one detection per epoch, so the
within-epoch fixed-effect model above is not identifiable.  They are tested
with a between-epoch common slope ``f_j = a + b*rate_j`` per source (and a
source-fixed common slope for the pooled 53), with a permutation null that
shuffles the predictor across epochs (within each source for the pooled fit).
The product reports the slope, permutation p / sigma, drop-highest-leverage
and leave-one-out checks, Theil-Sen, bootstrap, and a between-epoch power
table.  This is an exploratory candidate-track test, not the pre-registered
confirmed-catalogue fixed-effect test.

Standalone usage::

    python pipeline/track_analysis.py                       # B=500, fast
    python pipeline/track_analysis.py --permutations 10000  # paper run
    python pipeline/track_analysis.py --permutations 10000 \
        --bootstrap 1000 --out outputs/track_analysis/track.json
    python pipeline/track_analysis.py --no-xronos           # catalogue only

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
PROVISIONAL_ADMISSIONS = ("coadded_provisional", "broadline_provisional")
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
#: XRONOS 16 s survey detections used for the extended (between-epoch) U43 test.
#: The 53 detections are the AQLX1/4U1608/4U1636 sample; the separately audited
#: 4U 1728-34 sample (10 detections) is excluded.
DEFAULT_XRONOS_COMPARISON = (
    io_layout.OUTPUT_ROOT / "xronos_survey" / "comparison.json")
DEFAULT_XRONOS_SURVEY_ROOT = io_layout.OUTPUT_ROOT / "xronos_survey"
XRONOS_SOURCES = ("AQLX1", "4U1608", "4U1636")
XRONOS_EXCLUDED_SOURCES = ("4U1728",)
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
    excluded = {"coadded_provisional": [], "broadline_provisional": [],
                "unknown_source": [], "other": []}
    for row in rows:
        source = (row.get("source") or "").strip()
        if source in UNKNOWN_SOURCES:
            excluded["unknown_source"].append(row)
            continue
        admission = (row.get("admission") or "").strip()
        if admission in PROVISIONAL_ADMISSIONS:
            excluded[admission].append(row)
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
    if slope_error <= 0.0:
        return {"status": "zero_residual", "predictor": predictor,
                "n_rows": n_rows, "n_epochs": n_epochs, "dof": dof,
                "slope": slope, "slope_error": 0.0, "sigma_f": 0.0,
                "reason": "the common slope fits the data exactly (zero residual)"}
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


# --------------------------------------- between-epoch (one row per epoch)
def _between_pairs(rows, predictor):
    pairs = []
    for row in rows:
        x = _as_float(row.get(predictor))
        y = _as_float(row.get("frequency_hz"))
        if x is None or y is None:
            continue
        pairs.append((x, y, row))
    return pairs


def _between_permutation_p(xs, ys, slope, permutations, seed):
    """Shuffle the predictor across epochs (one row per epoch, so no blocks)."""
    if permutations is None or int(permutations) <= 0:
        return None, None
    draws = int(permutations)
    n = len(xs)
    y_mean = sum(ys) / n
    rng = random.Random(seed)
    at_least = 0
    for _ in range(draws):
        shuffled = list(xs)
        rng.shuffle(shuffled)
        x_mean = sum(shuffled) / n
        sxx = sum((value - x_mean) ** 2 for value in shuffled)
        sxy = sum((value - x_mean) * (y - y_mean)
                  for value, y in zip(shuffled, ys))
        if sxx > 0 and abs(sxy / sxx) >= abs(slope) - 1e-15:
            at_least += 1
    p_value = (1.0 + at_least) / (draws + 1.0)
    return p_value, _two_sided_sigma(p_value)


def fit_between_epoch_slope(rows, predictor="mean_rate", permutations=0,
                            seed=DEFAULT_SEED):
    """Between-epoch common-slope fit for one-row-per-epoch samples.

    :func:`fit_common_slope` centers the predictor inside each epoch and needs
    at least two rows per epoch.  A single-epoch detection sample (the XRONOS
    16 s survey has one detection per observation) has one row per epoch, so
    the identifiable model is ``f_j = a + b*x_j`` across epochs: no per-epoch
    intercept, and the epoch-to-epoch scatter is ``sigma_f``.  A positive
    ``b`` is the population-level frequency-count-rate (parallel-track) trend.
    """
    pairs = _between_pairs(rows, predictor)
    n = len(pairs)
    if n < 3:
        return {"status": "too_few_epochs", "predictor": predictor,
                "n_rows": n, "n_epochs": n}
    xs = [item[0] for item in pairs]
    ys = [item[1] for item in pairs]
    x_mean = sum(xs) / n
    y_mean = sum(ys) / n
    dx = [value - x_mean for value in xs]
    dy = [value - y_mean for value in ys]
    sxx = sum(value * value for value in dx)
    if sxx <= 0:
        return {"status": "no_epoch_leverage", "predictor": predictor,
                "n_rows": n, "n_epochs": n}
    dof = n - 2
    slope = sum(a * b for a, b in zip(dx, dy)) / sxx
    residuals = [b - slope * a for a, b in zip(dx, dy)]
    rss = sum(value * value for value in residuals)
    sigma_f = math.sqrt(rss / dof)
    slope_error = sigma_f / math.sqrt(sxx)
    if slope_error <= 0.0:
        return {"status": "zero_residual", "predictor": predictor,
                "method": "between_epoch", "n_rows": n, "n_epochs": n,
                "dof": dof, "slope": slope, "slope_error": 0.0,
                "sigma_f": 0.0,
                "reason": "the fitted line is exact (zero residual)"}
    t_stat = slope / slope_error
    p_normal = math.erfc(abs(t_stat) / math.sqrt(2.0))
    p_permutation, sigma_permutation = _between_permutation_p(
        xs, ys, slope, permutations, seed)
    epochs = []
    for (x, y, row), d in zip(pairs, dx):
        epochs.append({
            "source": (row.get("source") or "").strip(),
            "obsid": str(row.get("obsid") or ""),
            "x": x,
            "dx": d,
            "frequency_hz": y,
            "date_mjd": _as_float(row.get("date_mjd")),
        })
    return {
        "status": "ok", "predictor": predictor, "method": "between_epoch",
        "n_rows": n, "n_epochs": n, "dof": dof,
        "x_mean": x_mean, "x_min": min(xs), "x_max": max(xs),
        "x_std": math.sqrt(sxx / n), "sxx": sxx,
        "rate_lever_cps": max(xs) - min(xs),
        "slope": slope, "slope_error": slope_error,
        "sigma_f": sigma_f, "t": t_stat,
        "p_normal": p_normal, "sigma_normal": abs(t_stat),
        "p_permutation": p_permutation, "sigma_permutation": sigma_permutation,
        "permutations": int(permutations or 0),
        "epochs": epochs,
    }


def theil_sen_between_epoch(rows, predictor="mean_rate"):
    """Median pairwise slope across epochs (robust between-epoch check)."""
    pairs = _between_pairs(rows, predictor)
    slopes = []
    for i in range(len(pairs)):
        for j in range(i + 1, len(pairs)):
            dx = pairs[i][0] - pairs[j][0]
            if abs(dx) <= 1e-9:
                continue
            slopes.append((pairs[i][1] - pairs[j][1]) / dx)
    if not slopes:
        return None
    slopes.sort()
    count = len(slopes)
    if count % 2:
        return slopes[count // 2]
    return 0.5 * (slopes[count // 2 - 1] + slopes[count // 2])


def bootstrap_between_epoch_ci(rows, predictor="mean_rate",
                               n_boot=DEFAULT_BOOTSTRAP, seed=DEFAULT_SEED):
    """Epoch-resampling bootstrap of the between-epoch slope (68 % interval)."""
    pairs = _between_pairs(rows, predictor)
    if len(pairs) < 3 or n_boot is None or int(n_boot) <= 0:
        return None
    rng = random.Random(seed)
    slopes = []
    for _ in range(int(n_boot)):
        sampled = [dict(rng.choice(pairs)[2]) for _ in pairs]
        fit = fit_between_epoch_slope(sampled, predictor=predictor,
                                      permutations=0, seed=seed)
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


def _between_power_block(fit):
    """Power scaling for one detection per epoch (look-elsewhere simplified)."""
    sigma_f = fit.get("sigma_f")
    n = fit.get("n_rows") or 0
    x_std = fit.get("x_std")
    slope_error = fit.get("slope_error")
    if not sigma_f or not n or not x_std or not slope_error:
        return None

    def epochs_needed(target):
        if target <= 0.0:
            return None
        return 9.0 * sigma_f ** 2 / (target ** 2 * x_std ** 2)

    def rate_std_needed(target, epoch_count):
        if target <= 0.0 or epoch_count <= 0:
            return None
        return 3.0 * sigma_f / (target * math.sqrt(epoch_count))

    targets = []
    for target in (0.02, 0.05, 0.10, 0.20):
        targets.append({
            "target_slope_hz_per_cps": target,
            "epochs_needed_at_observed_dispersion": epochs_needed(target),
            "rate_std_cps_at_observed_epochs": rate_std_needed(target, n),
            "rate_std_cps_at_10_epochs": rate_std_needed(target, 10),
            "rate_std_cps_at_31_epochs": rate_std_needed(target, 31),
        })
    thresholds = [
        {"epochs": epoch_count,
         "three_sigma_slope_hz_per_cps":
             3.0 * math.sqrt(sigma_f ** 2 / (epoch_count * x_std ** 2))}
        for epoch_count in (8, 14, 31, 50)
    ]
    observed = abs(fit["slope"])
    return {
        "sigma_f_hz": sigma_f,
        "epochs": n,
        "rate_std_cps": x_std,
        "rate_lever_cps": fit.get("rate_lever_cps"),
        "observed_slope_hz_per_cps": fit["slope"],
        "observed_slope_error_hz_per_cps": slope_error,
        "observed_3sigma_slope_threshold_hz_per_cps": 3.0 * slope_error,
        "epochs_needed_for_observed_slope": epochs_needed(observed),
        "targets": targets,
        "sigma_threshold_vs_epochs": thresholds,
        "design": ("one detection per epoch; sigma_s^2 = sigma_f^2/(N x_std^2), "
                   "with x_std the epoch-to-epoch count-rate standard deviation; "
                   "epochs_needed are for a 3-sigma slope"),
    }


def fit_source_fixed_slope(rows, predictor="mean_rate", permutations=0,
                           seed=DEFAULT_SEED):
    """Between-epoch common slope with one intercept per source.

    Each source's frequencies and rates are centered on that source's means,
    so the common slope measures the within-source frequency-rate trend while
    source-to-source frequency/rate differences are absorbed by the source
    intercepts.
    """
    sources = sorted({(row.get("source") or "").strip() for row in rows})
    points = []
    for source in sources:
        subset = [row for row in rows
                  if (row.get("source") or "").strip() == source]
        pairs = _between_pairs(subset, predictor)
        if not pairs:
            continue
        x_mean = sum(item[0] for item in pairs) / len(pairs)
        y_mean = sum(item[1] for item in pairs) / len(pairs)
        for x, y, row in pairs:
            points.append((source, x - x_mean, y - y_mean, row, x, y))
    n = len(points)
    n_sources = len({point[0] for point in points})
    dof = n - n_sources - 1
    if n < 3 or dof <= 0:
        return {"status": "too_few_epochs", "predictor": predictor,
                "n_rows": n, "n_epochs": n, "n_sources": n_sources}
    sxx = sum(point[1] ** 2 for point in points)
    if sxx <= 0:
        return {"status": "no_epoch_leverage", "predictor": predictor,
                "n_rows": n, "n_epochs": n, "n_sources": n_sources}
    slope = sum(point[1] * point[2] for point in points) / sxx
    residuals = [point[2] - slope * point[1] for point in points]
    rss = sum(value * value for value in residuals)
    sigma_f = math.sqrt(rss / dof)
    slope_error = sigma_f / math.sqrt(sxx)
    if slope_error <= 0.0:
        return {"status": "zero_residual", "predictor": predictor,
                "method": "between_epoch_source_fixed", "n_rows": n,
                "n_epochs": n, "n_sources": n_sources, "dof": dof,
                "slope": slope, "slope_error": 0.0, "sigma_f": 0.0,
                "reason": "the common slope fits the data exactly (zero residual)"}
    t_stat = slope / slope_error
    p_normal = math.erfc(abs(t_stat) / math.sqrt(2.0))
    p_permutation, sigma_permutation = _source_fixed_permutation_p(
        points, slope, permutations, seed)
    epochs = []
    for source, dx, dy, row, x, y in points:
        epochs.append({
            "source": source,
            "obsid": str(row.get("obsid") or ""),
            "x": x,
            "dx": dx,
            "frequency_hz": y,
            "date_mjd": _as_float(row.get("date_mjd")),
        })
    return {
        "status": "ok", "predictor": predictor,
        "method": "between_epoch_source_fixed",
        "n_rows": n, "n_epochs": n, "n_sources": n_sources, "dof": dof,
        "x_std": math.sqrt(sxx / n), "sxx": sxx,
        "slope": slope, "slope_error": slope_error,
        "sigma_f": sigma_f, "t": t_stat,
        "p_normal": p_normal, "sigma_normal": abs(t_stat),
        "p_permutation": p_permutation, "sigma_permutation": sigma_permutation,
        "permutations": int(permutations or 0),
        "epochs": epochs,
    }


def _source_fixed_permutation_p(points, slope, permutations, seed):
    """Block permutation: shuffle the predictor within each source block."""
    if permutations is None or int(permutations) <= 0:
        return None, None
    draws = int(permutations)
    blocks = {}
    for source, dx, dy, *_ in points:
        blocks.setdefault(source, []).append((dx, dy))
    keys = sorted(blocks)
    rng = random.Random(seed)
    at_least = 0
    for _ in range(draws):
        sxx = 0.0
        sxy = 0.0
        for key in keys:
            block = blocks[key]
            xs = [item[0] for item in block]
            rng.shuffle(xs)
            for x, (_, dy) in zip(xs, block):
                sxx += x * x
                sxy += x * dy
        if sxx > 0 and abs(sxy / sxx) >= abs(slope) - 1e-15:
            at_least += 1
    p_value = (1.0 + at_least) / (draws + 1.0)
    return p_value, _two_sided_sigma(p_value)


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


def load_xronos_detections(comparison_path=DEFAULT_XRONOS_COMPARISON,
                           survey_root=DEFAULT_XRONOS_SURVEY_ROOT,
                           sources=XRONOS_SOURCES):
    """Load the XRONOS 16 s survey detections as one-row-per-epoch samples.

    ``comparison.json`` lists the recovered-known and new-candidate detections;
    the per-source ``survey.json`` supplies the observation start time (MJD)
    and the 16 s count rate.  The separately audited 4U 1728-34 sample is
    excluded, leaving the 53 detections of AQLX1/4U1608/4U1636.
    """
    comparison_path = Path(comparison_path)
    survey_root = Path(survey_root)
    comparison = json.loads(comparison_path.read_text())
    survey_rows = {}
    for source in sources:
        path = survey_root / source / "survey.json"
        if not path.exists():
            continue
        payload = json.loads(path.read_text())
        survey_rows[source] = {
            str(row.get("obsid")): row for row in payload.get("rows", [])}
    rows = []
    meta = {
        "comparison": str(comparison_path),
        "sources": list(sources),
        "n_detections": 0,
        "by_source": {},
        "excluded_sources": {},
        "missing_survey_rows": [],
        "note": ("4U 1728-34 detections are a separately audited sample and "
                 "are excluded from the 53 (10 detections: 8 recovered-known "
                 "+ 2 new).  All 53 detections are single-epoch (one row per "
                 "observation), so only the between-epoch model is identifiable."),
    }
    for cohort in ("recovered_known", "new_candidates"):
        for item in comparison.get(cohort, []):
            source = str(item.get("source"))
            if source not in sources:
                meta["excluded_sources"][source] = (
                    meta["excluded_sources"].get(source, 0) + 1)
                continue
            obsid = str(item.get("obsid"))
            survey = survey_rows.get(source, {}).get(obsid)
            if survey is None:
                meta["missing_survey_rows"].append(f"{source}/{obsid}")
                continue
            rate = _as_float(item.get("rate"))
            if rate is None:
                rate = _as_float(survey.get("rate"))
            frequency = _as_float(item.get("survey_frequency_hz"))
            if frequency is None:
                frequency = _as_float(survey.get("frequency_hz"))
            rows.append({
                "source": source,
                "obsid": obsid,
                "date_mjd": _as_float(survey.get("t0")),
                "frequency_hz": frequency,
                "frequency_err_hz": _as_float(survey.get("frequency_err_hz")),
                "mean_rate": rate,
                "exposure_s": _as_float(survey.get("exposure_s")),
                "significance_sigma": _as_float(item.get("significance_sigma")),
                "delta_bic": _as_float(item.get("delta_bic")),
                "admission": "xronos_survey",
                "method": "xronos_16s",
                "cohort": cohort,
                "segment_s": 16.0,
                "window_start_s": None,
            })
            meta["by_source"][source] = meta["by_source"].get(source, 0) + 1
    meta["n_detections"] = len(rows)
    return rows, meta


def analyse_xronos_track(rows, permutations=DEFAULT_PERMUTATIONS,
                         seed=DEFAULT_SEED, bootstrap=DEFAULT_BOOTSTRAP):
    """Between-epoch frequency-rate test for one source's XRONOS detections."""
    source = (rows[0].get("source") or "") if rows else ""
    frequencies = [value for value in
                   (_as_float(row.get("frequency_hz")) for row in rows)
                   if value is not None]
    rates = [value for value in (_as_float(row.get("mean_rate")) for row in rows)
             if value is not None]
    n_epochs = len({(row.get("source"), str(row.get("obsid"))) for row in rows})
    track = {
        "source": source,
        "peak": LOWER_PEAK,
        "method": "between_epoch",
        "n_rows": len(rows),
        "n_epochs": n_epochs,
        "frequency_min_hz": min(frequencies) if frequencies else None,
        "frequency_max_hz": max(frequencies) if frequencies else None,
        "rate_min_cps": min(rates) if rates else None,
        "rate_max_cps": max(rates) if rates else None,
        "testable": False,
        "status": "untested",
        "reason": None,
        "fit": None,
        "robustness": None,
        "power": None,
    }
    if n_epochs < 3:
        track["status"] = "too_few_epochs"
        track["reason"] = f"{n_epochs} independent epoch(s); need at least 3"
        return track
    if n_epochs != len(rows):
        track["status"] = "multiple_detections_per_epoch"
        track["reason"] = ("the between-epoch model needs one detection per "
                           "epoch; this group has more than one per observation")
        return track
    fit = fit_between_epoch_slope(rows, predictor="mean_rate",
                                  permutations=permutations, seed=seed)
    if fit.get("status") != "ok":
        track["status"] = fit.get("status", "fit_failed")
        track["reason"] = "the between-epoch common-slope fit is degenerate"
        return track
    track["fit"] = fit
    track["testable"] = True
    track["status"] = "fit"
    highest = max(fit["epochs"], key=lambda item: abs(item["dx"]))
    kept = [row for row in rows
            if not (row.get("source") == highest["source"]
                    and str(row.get("obsid")) == highest["obsid"])]
    drop_fit = fit_between_epoch_slope(kept, predictor="mean_rate",
                                      permutations=permutations, seed=seed)
    leave_one_out = []
    for item in fit["epochs"]:
        subset = [row for row in rows
                  if not (row.get("source") == item["source"]
                          and str(row.get("obsid")) == item["obsid"])]
        loo = fit_between_epoch_slope(subset, predictor="mean_rate",
                                      permutations=0, seed=seed)
        leave_one_out.append({
            "dropped_epoch": f"{item['source']}/{item['obsid']}",
            "status": loo.get("status"),
            "slope": loo.get("slope"),
            "slope_error": loo.get("slope_error"),
            "t": loo.get("t"),
        })
    track["robustness"] = {
        "drop_highest_leverage_epoch": {
            "dropped_epoch": f"{highest['source']}/{highest['obsid']}",
            "dropped_rate_cps": highest["x"],
            "status": drop_fit.get("status"),
            "fit": drop_fit if drop_fit.get("status") == "ok" else None,
        },
        "leave_one_epoch_out": leave_one_out,
        "theil_sen": {"slope": theil_sen_between_epoch(rows)},
        "epoch_bootstrap": bootstrap_between_epoch_ci(
            rows, predictor="mean_rate", n_boot=bootstrap, seed=seed),
        "non_overlapping_windows": {
            "status": "not_applicable",
            "reason": "single-epoch detections; one row per epoch",
        },
    }
    track["power"] = _between_power_block(fit)
    return track


def analyse_xronos_detections(detections, meta=None,
                              permutations=DEFAULT_PERMUTATIONS,
                              seed=DEFAULT_SEED,
                              bootstrap=DEFAULT_BOOTSTRAP):
    """Run the extended XRONOS between-epoch track test on the 53 detections."""
    grouped = {}
    for row in detections:
        grouped.setdefault(row["source"], []).append(row)
    tracks = [analyse_xronos_track(grouped[source], permutations=permutations,
                                   seed=seed, bootstrap=bootstrap)
              for source in sorted(grouped)]
    tracks.sort(key=lambda track: (track.get("n_epochs") or 0,
                                   track.get("n_rows") or 0), reverse=True)
    pooled = fit_source_fixed_slope(detections, predictor="mean_rate",
                                    permutations=permutations, seed=seed)
    pooled_robustness = None
    if pooled.get("status") == "ok":
        points = pooled["epochs"]
        highest = max(points, key=lambda item: abs(item["dx"]))
        kept = [row for row in detections
                if not (row.get("source") == highest["source"]
                        and str(row.get("obsid")) == highest["obsid"])]
        drop = fit_source_fixed_slope(kept, predictor="mean_rate",
                                      permutations=permutations, seed=seed)
        leave_one_out = []
        for item in points:
            subset = [row for row in detections
                      if not (row.get("source") == item["source"]
                              and str(row.get("obsid")) == item["obsid"])]
            loo = fit_source_fixed_slope(subset, predictor="mean_rate",
                                         permutations=0, seed=seed)
            leave_one_out.append({
                "dropped_epoch": f"{item['source']}/{item['obsid']}",
                "status": loo.get("status"),
                "slope": loo.get("slope"),
                "slope_error": loo.get("slope_error"),
                "t": loo.get("t"),
            })
        pooled_robustness = {
            "drop_highest_leverage_epoch": {
                "dropped_epoch": f"{highest['source']}/{highest['obsid']}",
                "dropped_rate_cps": highest["x"],
                "status": drop.get("status"),
                "fit": drop if drop.get("status") == "ok" else None,
            },
            "leave_one_epoch_out": leave_one_out,
            "theil_sen": {"slope": theil_sen_between_epoch(detections)},
            "epoch_bootstrap": bootstrap_between_epoch_ci(
                detections, predictor="mean_rate", n_boot=bootstrap, seed=seed),
        }
    passing = []
    for track in tracks:
        fit = track.get("fit") or {}
        drop = ((track.get("robustness") or {}).get(
            "drop_highest_leverage_epoch") or {}).get("fit") or {}
        if (fit.get("sigma_permutation") is not None
                and fit["sigma_permutation"] >= 3.0
                and drop.get("sigma_permutation") is not None
                and drop["sigma_permutation"] >= 3.0):
            passing.append(track["source"])
    primary = tracks[0] if tracks else None
    primary_fit = (primary or {}).get("fit") or {}
    verdict = {
        "candidate_track": bool(passing),
        "sources_passing": passing,
        "primary": ({
            "source": primary["source"],
            "n_epochs": primary["n_epochs"],
            "n_rows": primary["n_rows"],
            "slope_hz_per_cps": primary_fit.get("slope"),
            "slope_error_hz_per_cps": primary_fit.get("slope_error"),
            "sigma_permutation": primary_fit.get("sigma_permutation"),
            "p_permutation": primary_fit.get("p_permutation"),
            "power": primary.get("power"),
        } if primary else None),
        "criterion": ("between-epoch common-slope block-permutation sigma >= 3 "
                      "AND drop-highest-leverage sigma >= 3 (one row per epoch, "
                      "so the within-epoch fixed-effect model is not identifiable)"),
        "conclusion": (
            "The extended XRONOS sample is a between-epoch test: the 53 "
            "detections are single-epoch (mostly new candidate target-list "
            "rows), so there is no within-epoch rate lever and this is not the "
            "pre-registered confirmed-catalogue fixed-effect test.  A source "
            "passing here is a candidate parallel-track trend, not a track "
            "detection."
            + (f"  Passing source(s): {', '.join(passing)}."
               if passing else "  No source passes the >=3 sigma criterion.")),
    }
    return {
        "description": ("XRONOS 16 s survey detections (one row per epoch) in "
                        "AQLX1/4U1608/4U1636; 4U 1728-34 excluded as separately "
                        "audited"),
        "meta": meta or {},
        "method": ("between-epoch common slope f = a + b*rate (one row per "
                   "epoch; per-source intercepts for the pooled fit)"),
        "tracks": tracks,
        "pooled_source_fixed": {
            **(pooled if pooled.get("status") == "ok" else {"status": pooled.get("status")}),
            "robustness": pooled_robustness,
            "power": _between_power_block(pooled) if pooled.get("status") == "ok" else None,
        },
        "verdict": verdict,
    }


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
    provisional = (excluded.get("coadded_provisional", [])
                   + excluded.get("broadline_provisional", []))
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
        "provisional_admissions": {
            "coadded_provisional": len(excluded.get("coadded_provisional", [])),
            "broadline_provisional": len(excluded.get("broadline_provisional", [])),
        },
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
                 seed=DEFAULT_SEED, bootstrap=DEFAULT_BOOTSTRAP,
                 xronos_comparison=None, xronos_survey_root=None,
                 xronos_sources=XRONOS_SOURCES):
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
    extended = None
    if xronos_comparison:
        try:
            detections, det_meta = load_xronos_detections(
                xronos_comparison,
                xronos_survey_root or DEFAULT_XRONOS_SURVEY_ROOT,
                xronos_sources)
            extended = analyse_xronos_detections(
                detections, det_meta, permutations=permutations, seed=seed,
                bootstrap=bootstrap)
        except FileNotFoundError as exc:
            extended = {"status": "unavailable", "reason": str(exc),
                        "comparison": str(xronos_comparison)}
    notes = [
        ("Inference uses confirmed rows only (survey + coadded_corroborated); "
         "coadded_provisional and broadline_provisional rows and the unmapped "
         "'?' source are described but never fitted."),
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
        ("The extended XRONOS sample (53 detections in AQLX1/4U1608/4U1636; "
         "4U 1728-34 excluded) has one detection per epoch, so it is tested "
         "with the between-epoch model only; that is an exploratory "
         "parallel-track trend test, not the pre-registered confirmed-catalogue "
         "fixed-effect test."),
    ]
    result = {
        "verdict": verdict,
        "settings": {
            "permutations": int(permutations or 0),
            "bootstrap": int(bootstrap or 0),
            "seed": int(seed),
            "catalogue": str(catalogue_path),
            "peak_boundary_hz": PEAK_BOUNDARY_HZ,
            "xronos_comparison": (str(xronos_comparison)
                                  if xronos_comparison else None),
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
        "xronos_extended": extended,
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
    parser.add_argument("--out", type=Path, default=None,
                        help="write the JSON result to this path")
    parser.add_argument("--no-xronos", action="store_true",
                        help="skip the extended 53-detection XRONOS sample")
    parser.add_argument("--xronos-comparison", type=Path,
                        default=DEFAULT_XRONOS_COMPARISON,
                        help="XRONOS comparison.json for the extended sample")
    parser.add_argument("--xronos-survey-root", type=Path,
                        default=DEFAULT_XRONOS_SURVEY_ROOT,
                        help="root of the per-source XRONOS survey.json files")
    args = parser.parse_args(argv)
    if args.permutations < 0:
        parser.error("--permutations must be >= 0")
    if args.permutations > MAX_PERMUTATIONS:
        parser.error(f"--permutations must be <= {MAX_PERMUTATIONS}")
    result = build_result(args.catalogue, permutations=args.permutations,
                          seed=args.seed, bootstrap=args.bootstrap,
                          xronos_comparison=(None if args.no_xronos
                                             else args.xronos_comparison),
                          xronos_survey_root=args.xronos_survey_root)
    text = json.dumps(result, indent=2)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text + "\n")
    print(text)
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
