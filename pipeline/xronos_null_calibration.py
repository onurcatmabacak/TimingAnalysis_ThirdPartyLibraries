"""Survey-wide null calibration and trials for the XRONOS 16 s survey.

The 16 s XRONOS survey (``pipeline/xronos_survey.py``) searched one on-line
frequency band per observation and reported a single-epoch, single-trial
significance.  That is not a survey-wide null: the false-positive rate of the
detection statistic has to be measured on data where no QPO can be present, and
the look-elsewhere effect over the searched band must be applied before a
candidate is called significant.

This module does both, with the *same* detection machinery as the survey:

1. select a representative subsample of cached observations of one source
   (default: 60 of the 180 4U 1728-34 observations, every third one),
2. rebuild the light curves from the cached events and run the survey runner on
   two off-line bands where no kHz QPO is known: 200-500 Hz (the survey's
   ``dt = 1/2048 s`` sampling) and 1100-1400 Hz (``dt = 1/4096 s`` so the band
   is below Nyquist; ``nbint`` is doubled to keep the same 16 s window),
3. read the resulting ``qpo_summary.json`` envelopes and measure the empirical
   false-alarm probability per observation per band at ``dBIC >= 10``,
4. apply the trials factor ``p_trials = 1 - (1 - p)^N_ind`` with
   ``N_ind`` derived per source from the search band and ``df = 1/16 Hz``
   (AQLX1 500-1000 Hz -> 8000; 4U 1608-52 / 4U 1636-53 600-1000 Hz -> 6400;
   4U 1728-34 700-1000 Hz -> 4800) to the survey's new candidates, and
5. quantify the RXTE PCA dead-time effect at the survey count rates.

Usage::

    .venv/bin/python pipeline/xronos_null_calibration.py --key 4U1728 \
        --n-obs 60 --jobs 8

    # re-aggregate existing envelopes without running the containers
    .venv/bin/python pipeline/xronos_null_calibration.py --report-only

The products are ``outputs/xronos_null_calibration/summary.json`` and
``summary.md`` plus the per-observation ``qpo_summary.json`` envelopes under
``outputs/xronos_null_calibration/<band>/<source>/<obsid>/``.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

try:
    from scipy.stats import norm
except Exception:  # pragma: no cover - scipy is a host dependency
    norm = None

REPO = Path(__file__).resolve().parents[1]
SURVEY_IN = REPO / "outputs" / "archival_survey"
SURVEY_OUT = REPO / "outputs" / "xronos_survey"
CATALOGUE = SURVEY_IN / "qpo_frequency_catalog.csv"
RUNNER = REPO / "pipeline" / "xronos_survey.py"
DEFAULT_OUT = "outputs/xronos_null_calibration"
DEFAULT_PARTS = "work/xronos_null_calibration_parts"

KEYS = ("AQLX1", "4U1608", "4U1636", "4U1728")
DF_HZ = 1.0 / 16.0           # 16 s windows
SOURCE_CONFIG_FILES = {
    "AQLX1": "aqlx1.json",
    "4U1608": "4u1608.json",
    "4U1636": "4u1636.json",
    "4U1728": "4u1728.json",
}
#: Number of observations per source in the full four-source XRONOS survey.
SURVEY_OBSERVATIONS_BY_SOURCE = {
    "AQLX1": 324, "4U1608": 367, "4U1636": 268, "4U1728": 180,
}
SURVEY_OBSERVATIONS = sum(SURVEY_OBSERVATIONS_BY_SOURCE.values())
THRESHOLD_DBIC = 10.0        # the survey's "candidate" threshold
SURVEY_DETECTIONS = 53       # non-4U1728 detections quoted in the survey note
#: Legacy fallback only for a row whose source key is unknown.
N_IND_DEFAULT = 6400


def n_independent_frequencies(key: str) -> int:
    """Independent frequencies in a source's XRONOS search band at df=1/16 Hz."""
    path = REPO / "configs" / "xronos_survey" / SOURCE_CONFIG_FILES[key]
    cfg = json.loads(path.read_text())
    return int(round((float(cfg["f_max_hz"]) - float(cfg["f_min_hz"])) / DF_HZ))


#: Per-source independent frequencies: AQLX1 8000, 4U1608/4U1636 6400,
#: 4U1728 4800.  The old code used 6400 (a 400 Hz AQLX1-style band) for every
#: row, under-penalising Aql X-1 and over-penalising 4U 1728-34.
N_IND_BY_SOURCE = {key: n_independent_frequencies(key) for key in SOURCE_CONFIG_FILES}
#: Survey-wide multiplicity per source: n_obs(source) * N_ind(source).
SURVEY_TRIALS_BY_SOURCE = {
    key: SURVEY_OBSERVATIONS_BY_SOURCE[key] * N_IND_BY_SOURCE[key]
    for key in SOURCE_CONFIG_FILES
}
SURVEY_TRIALS = sum(SURVEY_TRIALS_BY_SOURCE.values())  # 7,520,000
OFFLINE_BAND_WIDTH_HZ = 300.0
OFFLINE_N_IND = int(round(OFFLINE_BAND_WIDTH_HZ / DF_HZ))  # 4800

#: Off-line bands.  ``low`` uses the survey's own 1/2048 s sampling.  The
#: 1100-1400 Hz band is above the 1024 Hz Nyquist of that sampling, so the light
#: curve is rebuilt at 1/4096 s and ``nbint`` doubled to keep 16 s windows.
BANDS = {
    "low": {
        "f_min_hz": 200.0,
        "f_max_hz": 500.0,
        "dt_s": 1.0 / 2048.0,
        "nbint": 32768,
        "config": "configs/xronos_survey/4u1728_offline_low.json",
        "width_hz": 300.0,
        "n_ind": OFFLINE_N_IND,
    },
    "high": {
        "f_min_hz": 1100.0,
        "f_max_hz": 1400.0,
        "dt_s": 1.0 / 4096.0,
        "nbint": 65536,
        "config": "configs/xronos_survey/4u1728_offline_high.json",
        "width_hz": 300.0,
        "n_ind": OFFLINE_N_IND,
    },
}


def _finite(value) -> bool:
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


# ------------------------------------------------------------------ statistics
def wilson_interval(k: int, n: int, z: float = 1.96):
    """Wilson score interval for a binomial proportion ``k/n``."""
    if n <= 0:
        return None, None
    p = k / n
    den = 1.0 + z * z / n
    centre = (p + z * z / (2.0 * n)) / den
    half = z * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / den
    return max(0.0, centre - half), min(1.0, centre + half)


def gaussian_p(sigma: float) -> float:
    """One-sided Gaussian tail probability for a ``sigma`` deviation."""
    if not _finite(sigma):
        return 0.5
    if norm is not None:
        return float(norm.sf(float(sigma)))
    return 0.5 * math.erfc(float(sigma) / math.sqrt(2.0))


def trials_probability(p_single: float, n_ind: float) -> float:
    """Family-wise probability after ``n_ind`` independent trials.

    ``1 - (1 - p)^N`` evaluated as ``-expm1(N log1p(-p))`` so that tiny
    per-trial p-values (the strong kHz QPOs) do not lose precision.
    """
    if p_single <= 0.0:
        return 0.0
    if p_single >= 1.0:
        return 1.0
    return float(-math.expm1(float(n_ind) * math.log1p(-p_single)))


def sigma_from_p(p: float) -> float:
    """Gaussian-equivalent one-sided significance of a probability.

    Values above 0.5 indicate no positive evidence and are reported as zero.
    """
    if p <= 0.0:
        return math.inf
    if p >= 0.5:
        return 0.0
    if norm is not None:
        return float(norm.isf(p))
    # fall back to a bisection on erfc if scipy is unavailable
    lo, hi = 0.0, 40.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if gaussian_p(mid) > p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def fap_at(values, threshold: float = THRESHOLD_DBIC) -> dict:
    """Empirical false-alarm probability above ``threshold`` with a Wilson CI."""
    vals = [float(v) for v in values if _finite(v)]
    n = len(vals)
    k = sum(1 for v in vals if v >= threshold)
    lo, hi = wilson_interval(k, n)
    return {
        "n": n,
        "n_at_or_above_threshold": k,
        "fap": (k / n) if n else None,
        "wilson95_low": lo,
        "wilson95_high": hi,
        "threshold_dbic": float(threshold),
    }


def scale_fap_to_band(p_band: float, n_from: float, n_to: float) -> float:
    """Scale a measured FAP from a band with ``n_from`` trials to ``n_to``."""
    if p_band is None:
        return None
    return trials_probability(float(p_band), float(n_to) / float(n_from))


# ------------------------------------------------------------------ selection
def load_observation_list(key: str) -> list[dict]:
    path = SURVEY_IN / key / "event_observations.json"
    if not path.exists():
        raise FileNotFoundError(f"no observation list: {path}")
    return list(json.loads(path.read_text())["observations"])


def select_observations(items, n_obs: int, stride: int = 0) -> list[dict]:
    """Take an evenly spaced (or explicit-stride) subsample of observations."""
    if n_obs <= 0 or n_obs >= len(items):
        return list(items)
    if stride <= 0:
        stride = max(1, len(items) // n_obs)
    return list(items[::stride][:n_obs])


# -------------------------------------------------------------------- running
def run_band(key: str, band: str, obsids: list[str], jobs: int,
             out_root: str, parts_root: str, resume: bool) -> int:
    """Run the survey runner on one off-line band and return its exit code."""
    spec = BANDS[band]
    cmd = [sys.executable, str(RUNNER), "--key", key, "--jobs", str(jobs),
           "--obsids", ",".join(obsids), "--config", spec["config"],
           "--out-root", f"{out_root}/{band}",
           "--parts-root", f"{parts_root}/{band}", "--tag", f"null_{band}"]
    if band == "high":
        cmd += ["--dt", repr(spec["dt_s"])]
    if resume:
        cmd.append("--resume")
    print("[null] " + " ".join(cmd), flush=True)
    return subprocess.run(cmd, cwd=REPO).returncode


# ---------------------------------------------------------------- aggregation
def load_band_rows(key: str, band: str, out_root: str) -> list[dict]:
    """Read the survey envelopes of one band into flat per-observation rows."""
    root = REPO / out_root / band / key
    rows: list[dict] = []
    if not root.exists():
        return rows
    for obs_dir in sorted(root.iterdir()):
        path = obs_dir / "qpo_summary.json"
        if not path.exists():
            continue
        try:
            data = json.loads(path.read_text())
        except Exception:
            continue
        if data.get("status") != "ok":
            continue
        best = (data.get("qpo") or {}).get("best") or {}
        comparison = (data.get("model") or {}).get("comparison") or {}
        method = data.get("method") or {}
        rows.append({
            "obsid": obs_dir.name,
            "band": band,
            "detected": bool((data.get("qpo") or {}).get("detected")),
            "frequency_hz": best.get("frequency_hz"),
            "quality_factor": best.get("quality_factor"),
            "rms_fraction": best.get("rms_fraction"),
            "delta_bic": comparison.get("delta_bic"),
            "significance_sigma": best.get("significance_sigma"),
            "mean_rate": method.get("mean_rate"),
            "n_segments": method.get("n_segments"),
        })
    return rows


def band_summary(rows, band: str, n_ind_survey: float | None = None) -> dict:
    """Summarise one off-line band, scaling its FAP to the survey band."""
    spec = BANDS[band]
    stats = fap_at([r.get("delta_bic") for r in rows])
    n_ind_band = float(spec.get("n_ind") or round(spec["width_hz"] / DF_HZ))
    # The off-line bands are 300 Hz = 4800 independent frequencies.  For the
    # 4U 1728-34 calibration the survey band (700-1000 Hz) is the same 300 Hz,
    # so no rescaling is applied; the target is derived from the source config.
    target = float(n_ind_survey) if n_ind_survey is not None else n_ind_band
    scaled = scale_fap_to_band(stats["fap"], n_ind_band, target)
    return {
        "band": band,
        "f_min_hz": spec["f_min_hz"],
        "f_max_hz": spec["f_max_hz"],
        "dt_s": spec["dt_s"],
        "nbint": spec["nbint"],
        "width_hz": spec["width_hz"],
        "n_independent_frequencies": n_ind_band,
        "n_ind_target_survey_band": target,
        **stats,
        "fap_scaled_to_survey_band": scaled,
        "fap_upper95": stats["wilson95_high"],
        "fap_upper95_scaled_to_survey_band": scale_fap_to_band(
            stats["wilson95_high"], n_ind_band, target),
        "expected_false_positives_in_1139_obs": (
            SURVEY_OBSERVATIONS * stats["fap"] if stats["fap"] is not None else None),
        "expected_false_positives_in_1139_obs_scaled": (
            SURVEY_OBSERVATIONS * scaled if scaled is not None else None),
        "expected_false_positives_upper95_in_1139_obs": (
            SURVEY_OBSERVATIONS * stats["wilson95_high"]
            if stats["wilson95_high"] is not None else None),
    }


# -------------------------------------------------------------- catalogue/trials
def load_catalogue(include_provisional: bool = False):
    """Catalogue frequencies by ``(source, obsid)`` and the provisional rows."""
    by_obs: dict[tuple, list[float]] = defaultdict(list)
    provisional: dict[tuple, list[float]] = defaultdict(list)
    if not CATALOGUE.exists():
        return by_obs, provisional
    with CATALOGUE.open(newline="") as handle:
        for row in csv.DictReader(handle):
            try:
                freq = float(row["frequency_hz"])
            except (TypeError, ValueError, KeyError):
                continue
            key = (row.get("source"), row.get("obsid"))
            is_provisional = row.get("admission") == "xronos_provisional"
            if is_provisional:
                provisional[key].append(freq)
            if include_provisional or not is_provisional:
                by_obs[key].append(freq)
    return by_obs, provisional


def survey_detections() -> list[dict]:
    """Every detected row of the four per-source ``survey.json`` products."""
    rows: list[dict] = []
    for key in KEYS:
        path = SURVEY_OUT / key / "survey.json"
        if not path.exists():
            continue
        try:
            data = json.loads(path.read_text())
        except Exception:
            continue
        for row in data.get("rows", []):
            if row.get("detected") and _finite(row.get("frequency_hz")):
                rows.append(row)
    return rows


def classify_detections(tolerance: float = 0.02):
    """Split the detections into recovered-known and new (pre-provisional) rows.

    The three ``xronos_provisional`` rows are *not* used as catalogue matches
    here: they are the survey's own candidates, so counting them as known would
    be circular.  This reproduces the note's 17 recovered + 46 new split.
    """
    catalogue, provisional = load_catalogue(include_provisional=False)
    recovered, new = [], []
    for row in survey_detections():
        freq = float(row["frequency_hz"])
        key = (row.get("source"), row.get("obsid"))
        diffs = [abs(freq - cat) / cat for cat in catalogue.get(key, []) if cat > 0]
        bad = min(diffs) if diffs else None
        if bad is not None and bad <= tolerance:
            recovered.append({**row, "catalogue_rel_diff": bad})
        else:
            is_provisional = any(
                abs(freq - cand) / cand <= tolerance
                for cand in provisional.get(key, []) if cand > 0)
            new.append({**row, "xronos_provisional": is_provisional})
    return recovered, new


def n_ind_for_source(source: str | None) -> int:
    """Trials N for a candidate row: per-source search band (6400 fallback)."""
    return int(N_IND_BY_SOURCE.get(str(source or ""), N_IND_DEFAULT))


def trials_rows(new_rows, n_ind: float | None = None) -> list[dict]:
    """Trials-correct every new candidate for its source's frequencies.

    When ``n_ind`` is omitted each row uses the independent-frequency count of
    its own source's search band (AQLX1 8000, 4U1608/4U1636 6400, 4U1728
    4800); passing an explicit value overrides all rows.  This is the
    per-epoch penalty; the survey-wide total (observation x frequency trials)
    is ``SURVEY_TRIALS = 7,520,000``.
    """
    out = []
    for row in sorted(new_rows, key=lambda r: float(r.get("significance_sigma") or 0)):
        sigma = float(row.get("significance_sigma") or 0)
        p_single = gaussian_p(sigma)
        n_row = (int(n_ind) if n_ind is not None
                 else n_ind_for_source(row.get("source")))
        p_trials = trials_probability(p_single, n_row)
        sigma_trials = sigma_from_p(p_trials)
        out.append({
            "source": row.get("source"),
            "obsid": row.get("obsid"),
            "frequency_hz": row.get("frequency_hz"),
            "delta_bic": row.get("delta_bic"),
            "significance_sigma": sigma,
            "n_ind": n_row,
            "xronos_provisional": bool(row.get("xronos_provisional")),
            "p_single": p_single,
            "p_trials": p_trials,
            "sigma_trials": (sigma_trials if math.isfinite(sigma_trials) else None),
            "demoted_below_3sigma": bool(sigma_trials < 3.0),
        })
    return out


# ------------------------------------------------------------------- dead time
def deadtime_table(rates_cps=(500.0, 700.0, 1000.0, 1500.0, 2300.0, 3070.0),
                   tau_s: float = 10e-6, n_pcu: float = 5.0) -> list[dict]:
    """RXTE PCA dead-time metrics at the survey count rates.

    Non-paralyzable dead time: observed rate ``m = r / (1 + r tau)``, lost
    fraction ``1 - m/r``, low-frequency white-noise level ``1 - 2 r tau`` for a
    single detector (Belloni's prescription: the dead time depresses and
    reshapes the Poisson component), and the signal transfer
    ``sinc^2(pi nu tau)`` at the band edges.  A light curve summed over
    ``N`` PCUs has per-PCU rate ``r/N``, so its white-noise suppression is
    ``1 - 2 (r/N) tau``; both the single-detector (total-rate) and per-PCU
    values are reported.  The 1/tau notch is ~100 kHz, two orders of magnitude
    above the kHz band.
    """
    rows = []
    for rate in rates_cps:
        r = float(rate)
        m = r / (1.0 + r * tau_s)
        lost = 1.0 - m / r

        def transfer(freq_hz: float) -> float:
            x = math.pi * freq_hz * tau_s
            return (math.sin(x) / x) ** 2 if x else 1.0

        rows.append({
            "rate_cts_s": r,
            "dead_time_s": tau_s,
            "n_pcu": n_pcu,
            "observed_rate_cts_s": m,
            "dead_time_fraction": lost,
            "white_noise_level_relative": 1.0 - 2.0 * r * tau_s,
            "white_noise_suppression_fraction": 2.0 * r * tau_s,
            "per_pcu_white_noise_level_relative": 1.0 - 2.0 * (r / n_pcu) * tau_s,
            "per_pcu_suppression_fraction": 2.0 * (r / n_pcu) * tau_s,
            "transfer_600_hz": transfer(600.0),
            "transfer_1000_hz": transfer(1000.0),
            "notch_frequency_hz": 1.0 / tau_s,
        })
    return rows


# --------------------------------------------------------------------- report
def build_report(key: str, n_obs: int, stride: int, obsids: list[str],
                 jobs: int, out_root: str) -> dict:
    low_rows = load_band_rows(key, "low", out_root)
    high_rows = load_band_rows(key, "high", out_root)
    n_ind_survey = N_IND_BY_SOURCE.get(key, N_IND_DEFAULT)
    low = band_summary(low_rows, "low", n_ind_survey)
    high = band_summary(high_rows, "high", n_ind_survey)

    pooled_values = ([r.get("delta_bic") for r in low_rows]
                     + [r.get("delta_bic") for r in high_rows])
    pooled = fap_at(pooled_values)
    pooled["expected_false_positives_in_1139_obs_x2_bands"] = (
        SURVEY_OBSERVATIONS * (low["fap"] + high["fap"])
        if low["fap"] is not None and high["fap"] is not None else None)
    pooled["expected_false_positives_scaled"] = (
        SURVEY_OBSERVATIONS * (low["fap_scaled_to_survey_band"]
                               + high["fap_scaled_to_survey_band"])
        if low["fap_scaled_to_survey_band"] is not None
        and high["fap_scaled_to_survey_band"] is not None else None)
    pooled["expected_false_positives_upper95_in_1139_obs_x2_bands"] = (
        SURVEY_OBSERVATIONS * (low["fap_upper95"] + high["fap_upper95"])
        if low["fap_upper95"] is not None and high["fap_upper95"] is not None
        else None)
    mean_fap = (low["fap"] + high["fap"]) / 2.0 if (
        low["fap"] is not None and high["fap"] is not None) else None
    mean_upper = (low["fap_upper95"] + high["fap_upper95"]) / 2.0 if (
        low["fap_upper95"] is not None and high["fap_upper95"] is not None) else None
    pooled["expected_fp_among_survey_detections_point"] = (
        SURVEY_DETECTIONS * mean_fap if mean_fap is not None else None)
    pooled["expected_fp_among_survey_detections_upper95"] = (
        SURVEY_DETECTIONS * mean_upper if mean_upper is not None else None)

    recovered, new = classify_detections()
    trials = trials_rows(new)
    detection_rates = sorted(
        float(row["rate"]) for row in (recovered + new)
        if _finite(row.get("rate")))
    provisional = [row for row in trials if row["xronos_provisional"]]
    demoted = [row for row in trials if row["demoted_below_3sigma"]]
    surviving_5 = [row for row in trials
                   if row["sigma_trials"] is not None and row["sigma_trials"] >= 5.0]

    report = {
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "source_key": key,
        "subsample": {
            "n_obs": len(obsids),
            "stride": stride,
            "obsids": obsids,
        },
        "bands": {"low": low, "high": high},
        "fap": {
            "pooled": pooled,
            "expected_false_positives_1139obs_x2bands": (
                pooled["expected_false_positives_in_1139_obs_x2_bands"]),
            "survey_detections_compared": SURVEY_DETECTIONS,
            "note": (
                "Empirical FAP is per observation per 300 Hz off-line band. "
                "The scaled column multiplies the per-band trials to the "
                f"{n_ind_survey}-frequency survey band of {key}."),
        },
        "trials": {
            "n_ind": N_IND_BY_SOURCE,
            "n_ind_default": N_IND_DEFAULT,
            "source_key": key,
            "n_detections": len(recovered) + len(new),
            "n_recovered_known": len(recovered),
            "n_new": len(new),
            "n_provisional": len(provisional),
            "n_demoted_below_3sigma": len(demoted),
            "n_surviving_3sigma": len(trials) - len(demoted),
            "n_surviving_5sigma": len(surviving_5),
            "weakest": trials[0] if trials else None,
            "provisional_rows": provisional,
            "rows": trials,
        },
        "deadtime": {
            "tau_s": 10e-6,
            "n_pcu_default": 5.0,
            "detection_rate_range_cts_s": (
                [detection_rates[0], detection_rates[-1]]
                if detection_rates else None),
            "rows": deadtime_table(),
            "verdict": (
                "For the 0.5-3.1 kcts/s detected sample the dead-time fraction "
                "at the total rate is 0.5-3.0%, but the light curve sums PCUs: "
                "the per-PCU rate is R/N_pcu, so the white-noise suppression "
                "is 1 - 2*(R/N_pcu)*tau = 0.2-1.2% for five PCUs (0.25-1.5% "
                "for four, 0.33-2.0% for three, up to 3.1% for two), not the "
                "literal total-rate 1.0-6.1%.  The cached calibration files "
                "carry n_pcu 2-5 (mostly 5), and the XRONOS adapters pass "
                "dead_time_s=10 us and the per-PCU count to poisson_floor.  "
                "The omitting-per-PCU bias is small: a 1.2% floor error at "
                "3.07 kcts/s moves a Q~100 6%-rms line's rms by ~0.1% "
                "(m~220, 12/12 detections); the literal 6.1% total-rate floor "
                "error biases it low by 11-22% and can collapse short-coadd "
                "(m~14) fits to rms=0.  sinc^2(pi nu tau) > 0.999 across "
                "600-1000 Hz and the 1/tau ~100 kHz notch is two orders of "
                "magnitude above the band."),
        },
        "caveats": [
            "The off-line bands are 300 Hz wide (4800 independent frequencies). "
            f"The scaled FAP is mapped to the {key} survey band "
            f"({n_ind_survey} independent frequencies at df=1/16 Hz).",
            "Per-row trials N is the source-specific search-band frequency "
            "count (AQLX1 8000, 4U1608/4U1636 6400, 4U1728 4800); the survey "
            "total 324*8000+367*6400+268*6400+180*4800 = 7,520,000 is applied "
            "once in pipeline/xronos_survey_null.py.",
            "4U 1728-34 has a literature ~363 Hz QPO; the 200-500 Hz band can "
            "therefore contain genuine signal, which makes its FAP conservative.",
            "The high band needs dt=1/4096 s because 1100-1400 Hz is above the "
            "1024 Hz Nyquist of the survey's 1/2048 s sampling; the 16 s window "
            "is preserved by doubling nbint.",
        ],
    }
    return report


def write_report(report: dict, out_root: str) -> tuple[Path, Path]:
    root = REPO / out_root
    root.mkdir(parents=True, exist_ok=True)
    json_path = root / "summary.json"
    json_path.write_text(json.dumps(report, indent=2) + "\n")

    low = report["bands"]["low"]
    high = report["bands"]["high"]
    pooled = report["fap"]["pooled"]
    trials = report["trials"]

    def fmt(value, spec: str) -> str:
        return format(value, spec) if value is not None else "n/a"
    lines = [
        "# XRONOS 16 s survey: null calibration and trials",
        "",
        f"Generated {report['generated']} from {report['subsample']['n_obs']} "
        f"{report['source_key']} observations.",
        "",
        "## Off-line null",
        "",
        "| band | N | dBIC >= 10 | FAP | 95% Wilson | expected FP / 1139 obs "
        "| 95% upper |",
        "|---|---:|---:|---:|---|---:|---:|",
    ]
    for label, band in (("low 200-500 Hz", low), ("high 1100-1400 Hz", high)):
        lines.append(
            f"| {label} | {band['n']} | {band['n_at_or_above_threshold']} | "
            f"{fmt(band['fap'], '.4f')} | "
            f"[{fmt(band['wilson95_low'], '.4f')}, "
            f"{fmt(band['wilson95_high'], '.4f')}] | "
            f"{fmt(band['expected_false_positives_in_1139_obs'], '.1f')} | "
            f"{fmt(band['expected_false_positives_upper95_in_1139_obs'], '.1f')} |")
    lines += [
        "",
        f"Pooled FAP = {fmt(pooled['fap'], '.4f')} "
        f"({pooled['n_at_or_above_threshold']}/{pooled['n']}); expected false "
        "positives in 1139 obs x 2 bands = "
        f"{fmt(report['fap']['expected_false_positives_1139obs_x2bands'], '.1f')}, "
        f"to be compared with {SURVEY_DETECTIONS} detections; the expected "
        "false positives *among those 53* are "
        f"{fmt(pooled['expected_fp_among_survey_detections_point'], '.1f')} "
        f"(95% upper {fmt(pooled['expected_fp_among_survey_detections_upper95'], '.1f')}).",
        "",
        "## Trials",
        "",
        "N_ind (per-epoch, per-source) = "
        + ", ".join(f"{k} {v}" for k, v in trials["n_ind"].items())
        + f"; {trials['n_new']} new candidates "
        f"({trials['n_provisional']} provisional), "
        f"{trials['n_demoted_below_3sigma']} demoted below 3 sigma, "
        f"{trials['n_surviving_5sigma']} survive at >=5 sigma.",
        "",
        "| source | obsid | f0 (Hz) | dBIC | sigma | N_ind | p_trials | sigma_trials |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for row in trials["rows"]:
        z = row["sigma_trials"]
        lines.append(
            f"| {row['source']} | {row['obsid']} | {row['frequency_hz']:.2f} | "
            f"{row['delta_bic']:.0f} | {row['significance_sigma']:.2f} | "
            f"{row['n_ind']} | "
            f"{row['p_trials']:.2e} | {(z if z is not None else float('inf')):.2f} |")
    lines += [
        "",
        "## Dead time",
        "",
        "| rate (cts/s) | dead-time fraction | total-rate WN level | per-PCU WN level (N=5) | transfer 1 kHz |",
        "|---:|---:|---:|---:|---:|",
    ]
    for row in report["deadtime"]["rows"]:
        lines.append(
            f"| {row['rate_cts_s']:.0f} | {row['dead_time_fraction']:.4f} | "
            f"{row['white_noise_level_relative']:.4f} | "
            f"{row.get('per_pcu_white_noise_level_relative', float('nan')):.4f} | "
            f"{row['transfer_1000_hz']:.6f} |")
    lines += ["", report["deadtime"]["verdict"], ""]
    md_path = root / "summary.md"
    md_path.write_text("\n".join(lines) + "\n")
    return json_path, md_path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--key", default="4U1728", choices=sorted(KEYS))
    parser.add_argument("--n-obs", type=int, default=60,
                        help="subsample size (0 = all observations)")
    parser.add_argument("--stride", type=int, default=0,
                        help="explicit stride (0 = evenly spaced)")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--out-root", default=DEFAULT_OUT,
                        help="repository-relative output root")
    parser.add_argument("--parts-root", default=DEFAULT_PARTS,
                        help="repository-relative checkpoint root")
    parser.add_argument("--report-only", action="store_true",
                        help="do not run containers, only aggregate existing envelopes")
    parser.add_argument("--no-resume", action="store_true",
                        help="re-run observations that already have an envelope")
    parser.add_argument("--bands", default="low,high",
                        help="comma-separated off-line bands to run")
    args = parser.parse_args()

    if Path(args.out_root).is_absolute():
        raise SystemExit("--out-root must be repository-relative (the repo is mounted at /work)")
    items = load_observation_list(args.key)
    selected = select_observations(items, args.n_obs, args.stride)
    obsids = [str(item["obsid"]) for item in selected]
    bands = [b.strip() for b in args.bands.split(",") if b.strip()]
    for band in bands:
        if band not in BANDS:
            raise SystemExit(f"unknown band {band!r}; choose from {sorted(BANDS)}")

    if not args.report_only:
        for band in bands:
            code = run_band(args.key, band, obsids, args.jobs, args.out_root,
                            args.parts_root, resume=not args.no_resume)
            if code != 0:
                print(f"[null] band {band} runner exited {code}", flush=True)

    report = build_report(args.key, len(obsids), args.stride, obsids,
                          args.jobs, args.out_root)
    json_path, md_path = write_report(report, args.out_root)
    low, high = report["bands"]["low"], report["bands"]["high"]
    print(f"[null] low: N={low['n']} FP={low['n_at_or_above_threshold']} "
          f"FAP={low['fap']} expected={low['expected_false_positives_in_1139_obs']}",
          flush=True)
    print(f"[null] high: N={high['n']} FP={high['n_at_or_above_threshold']} "
          f"FAP={high['fap']} expected={high['expected_false_positives_in_1139_obs']}",
          flush=True)
    print(f"[null] trials: {report['trials']['n_new']} new, "
          f"{report['trials']['n_demoted_below_3sigma']} demoted, "
          f"{report['trials']['n_surviving_5sigma']} >=5 sigma", flush=True)
    print(f"[null] wrote {json_path} and {md_path}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
