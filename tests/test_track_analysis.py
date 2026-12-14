"""Synthetic positive/negative tests for pipeline/track_analysis.py (U43).

The real catalogue is only exercised by a fast smoke test; all inference logic
is covered with synthetic fixed-effect data whose answer is known.
"""
import csv
import json
import math
import random

import pytest

from pipeline import track_analysis as ta

CATALOGUE_COLUMNS = [
    "source", "obsid", "date_mjd", "date_utc", "frequency_hz", "quality_factor",
    "rms_fraction", "rms_method", "delta_bic", "mean_rate", "n_events", "method",
    "segment_s", "n_segments", "n_scales", "f_scale_spread", "admission",
    "edge_flag", "edge_reason", "window_start_s",
]


def make_rows(slope_hz_per_cps=0.0, sigma_hz=1.5, n_epochs=6, n_windows=5,
              seed=1, source="SYNTH"):
    """Fixed-effect synthetic data: per-epoch offsets + optional common slope."""
    rng = random.Random(seed)
    rows = []
    for epoch in range(n_epochs):
        base_rate = 800.0 + 120.0 * epoch
        offset = 800.0 - 60.0 * epoch
        for window in range(n_windows):
            rate = base_rate + 35.0 * window
            frequency = offset + slope_hz_per_cps * (rate - base_rate)
            frequency += rng.gauss(0.0, sigma_hz)
            rows.append({
                "source": source,
                "obsid": f"syn-{epoch:02d}",
                "date_mjd": 58000.0 + epoch,
                "date_utc": f"2017-09-{epoch + 1:02d}T00:00:00.000",
                "frequency_hz": frequency,
                "quality_factor": 100.0,
                "rms_fraction": 0.08,
                "rms_method": "lorentzian_fit",
                "delta_bic": 200.0,
                "mean_rate": rate,
                "n_events": 10000,
                "method": "survey_256",
                "segment_s": 256.0,
                "n_segments": 1,
                "n_scales": 1,
                "f_scale_spread": None,
                "admission": "survey",
                "edge_flag": False,
                "edge_reason": None,
                "window_start_s": 1000.0 + 256.0 * window,
            })
    return rows


def write_catalogue(path, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=CATALOGUE_COLUMNS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return path


# ---------------------------------------------------------------- fixed effect
def test_common_slope_recovers_positive_signal():
    rows = make_rows(slope_hz_per_cps=0.20, sigma_hz=1.5, seed=1)
    fit = ta.fit_common_slope(rows, permutations=500, seed=7)
    assert fit["status"] == "ok"
    assert abs(fit["slope"] - 0.20) < 0.02
    assert fit["permutations"] == 500
    assert fit["sigma_permutation"] >= 3.0
    assert fit["p_permutation"] < 0.01
    assert fit["p_normal"] < 0.001
    assert fit["n_rows"] == 30
    assert fit["n_epochs"] == 6
    assert fit["dof"] == 30 - 7
    assert fit["slope_error"] > 0.0 and fit["sigma_f"] > 0.0


def test_flat_data_has_no_track():
    rows = make_rows(slope_hz_per_cps=0.0, sigma_hz=2.0, seed=11)
    fit = ta.fit_common_slope(rows, permutations=500, seed=7)
    assert fit["status"] == "ok"
    assert fit["sigma_permutation"] < 3.0
    assert fit["p_permutation"] > 0.02


def test_epoch_offsets_are_absorbed_by_intercepts():
    # Huge epoch-to-epoch offsets must not leak into the common slope.
    rows = make_rows(slope_hz_per_cps=0.0, sigma_hz=1.0, seed=5)
    for index, row in enumerate(rows):
        row["frequency_hz"] += 500.0 * (index // 5)
    fit = ta.fit_common_slope(rows, permutations=500, seed=7)
    assert fit["status"] == "ok"
    assert abs(fit["slope"]) < 0.02
    assert fit["sigma_permutation"] < 3.0


def test_two_epochs_are_untestable():
    rows = make_rows(n_epochs=2)
    track = ta.analyse_track(rows, permutations=50, seed=1, bootstrap=20)
    assert track["testable"] is False
    assert track["status"] == "too_few_epochs"
    assert track["fit"] is None


def test_no_within_epoch_leverage_is_reported():
    rows = [dict(row, mean_rate=1000.0) for row in make_rows(n_windows=3)]
    fit = ta.fit_common_slope(rows, permutations=10, seed=1)
    assert fit["status"] == "no_within_epoch_leverage"


# -------------------------------------------------------------- peak identity
def test_peak_identity_assigned_before_fitting():
    assert ta.assign_peak(715.0) == "lower"
    assert ta.assign_peak(872.4) == "lower"
    assert ta.assign_peak(899.99) == "lower"
    assert ta.assign_peak(900.0) == "upper"
    assert ta.assign_peak(1050.0) == "upper"
    assert ta.assign_peak(None) == "unassigned"
    assert ta.assign_peak(float("nan")) == "unassigned"


# ------------------------------------------------------------------- filtering
def test_confirmed_filter_excludes_provisional_and_unknown_source():
    rows = [
        {"source": "S", "obsid": "a", "admission": "survey"},
        {"source": "S", "obsid": "b", "admission": "coadded_corroborated"},
        {"source": "S", "obsid": "c", "admission": "coadded_provisional"},
        {"source": "?", "obsid": "d", "admission": "survey"},
        {"source": "", "obsid": "e", "admission": "survey"},
        {"source": "S", "obsid": "f", "admission": "edge_rejected"},
    ]
    confirmed, excluded = ta.select_confirmed(rows)
    assert [row["obsid"] for row in confirmed] == ["a", "b"]
    assert len(excluded["coadded_provisional"]) == 1
    assert len(excluded["unknown_source"]) == 2
    assert len(excluded["other"]) == 1


# ----------------------------------------------------------- window selection
def test_non_overlapping_windows_selected():
    def window(obsid, start, segment=256.0):
        return {"source": "S", "obsid": obsid, "window_start_s": start,
                "segment_s": segment, "frequency_hz": 700.0, "mean_rate": 1000.0,
                "admission": "survey"}

    rows = [
        window("o1", 1000.0),
        window("o1", 1100.0),   # overlaps the first window -> rejected
        window("o1", 1256.0),   # adjacent, no shared photons -> kept
        window("o1", 1400.0),   # overlaps the third window -> rejected
        {"source": "S", "obsid": "o1", "window_start_s": None, "segment_s": None,
         "frequency_hz": 700.0, "mean_rate": 1000.0, "admission": "coadded_corroborated"},
    ]
    selected, unusable = ta.select_non_overlapping(rows)
    assert [row["window_start_s"] for row in selected] == [1000.0, 1256.0]
    assert unusable == 1


def test_time_offsets_are_relative_to_first_window():
    rows = make_rows(n_windows=3)
    rows.append({"source": "SYNTH", "obsid": "syn-00", "frequency_hz": 700.0,
                 "mean_rate": 1000.0, "admission": "coadded_corroborated",
                 "window_start_s": None, "segment_s": None})
    timed = ta.attach_time_offsets(rows)
    assert len(timed) == 3 * 6
    offsets = [row["time_offset_s"] for row in timed if row["obsid"] == "syn-00"]
    assert offsets == [0.0, 256.0, 512.0]


def test_time_track_recovers_within_epoch_drift():
    rows = make_rows(slope_hz_per_cps=0.0, sigma_hz=0.5, seed=5)
    for row in rows:
        row["frequency_hz"] += 0.01 * (row["window_start_s"] - 1000.0)
    timed = ta.attach_time_offsets(rows)
    fit = ta.fit_common_slope(timed, predictor="time_offset_s",
                              permutations=500, seed=2)
    assert fit["status"] == "ok"
    assert abs(fit["slope"] - 0.01) < 1e-3
    assert fit["sigma_permutation"] >= 3.0


# ---------------------------------------------------------------- robustness
def test_theil_sen_tracks_positive_slope():
    rows = make_rows(slope_hz_per_cps=0.20, sigma_hz=1.5, seed=1)
    slope = ta.theil_sen_slope(rows)
    assert slope is not None
    assert abs(slope - 0.20) < 0.03


def test_bootstrap_slope_interval_contains_truth():
    rows = make_rows(slope_hz_per_cps=0.20, sigma_hz=1.5, seed=1)
    interval = ta.bootstrap_slope_ci(rows, n_boot=120, seed=3)
    assert interval is not None
    assert abs(interval["p50"] - 0.20) < 0.05
    assert interval["p16"] <= interval["p50"] <= interval["p84"]


# --------------------------------------------------------------------- power
def test_power_table_is_monotonic_and_has_targets():
    rows = make_rows(slope_hz_per_cps=0.20, sigma_hz=1.5, seed=1)
    track = ta.analyse_track(rows, permutations=50, seed=1, bootstrap=10)
    power = ta.power_calculation([track])
    assert power is not None
    block = power["primary_design"]
    assert block is not None
    thresholds = [item["three_sigma_slope_hz_per_cps"]
                  for item in block["sigma_threshold_vs_epochs"]]
    assert all(later < earlier for earlier, later in zip(thresholds, thresholds[1:]))
    targets = {item["target_slope_hz_per_cps"]: item for item in block["targets"]}
    assert set(targets) == {0.02, 0.05, 0.10, 0.20}
    assert (targets[0.05]["epochs_needed_at_observed_lever"]
            > targets[0.10]["epochs_needed_at_observed_lever"]
            > targets[0.20]["epochs_needed_at_observed_lever"])
    assert targets[0.10]["rate_lever_cps_at_10_epochs"] > 0.0
    assert block["observed_3sigma_slope_threshold_hz_per_cps"] > 0.0
    assert isinstance(power["headline"], str)


# ----------------------------------------------------------------- standalone
def test_build_result_is_strict_json_and_detects_synthetic_track(tmp_path):
    path = write_catalogue(tmp_path / "catalogue.csv",
                           make_rows(slope_hz_per_cps=0.20, sigma_hz=1.5, seed=1))
    result = ta.build_result(path, permutations=500, seed=3, bootstrap=40)
    json.dumps(result, allow_nan=False)
    assert result["verdict"]["track_supported"] is True
    assert result["verdict"]["sigma"] >= 3.0
    assert result["catalogue"]["confirmed_rows"] == 30
    assert result["catalogue"]["confirmed_epochs"] == 6
    assert result["power"]["primary_design"] is not None
    assert result["peak_assignment"]["groups"] == [
        {"source": "SYNTH", "peak": "lower", "n_rows": 30}]


def test_build_result_flat_catalogue_is_not_supported(tmp_path):
    path = write_catalogue(tmp_path / "catalogue.csv",
                           make_rows(slope_hz_per_cps=0.0, sigma_hz=2.0, seed=11))
    result = ta.build_result(path, permutations=200, seed=3, bootstrap=40)
    assert result["verdict"]["track_supported"] is False
    assert result["verdict"]["checks"]["common_slope_sigma"] < 3.0


def test_build_result_describes_excluded_rows(tmp_path):
    rows = make_rows(n_epochs=4, n_windows=3, seed=2)
    for row in rows[:3]:
        row["admission"] = "coadded_provisional"
    rows.append({"source": "?", "obsid": "unknown", "date_mjd": 1.0,
                 "frequency_hz": 700.0, "mean_rate": 100.0, "admission": "survey",
                 "window_start_s": 1.0, "segment_s": 256.0})
    path = write_catalogue(tmp_path / "catalogue.csv", rows)
    result = ta.build_result(path, permutations=50, seed=3, bootstrap=10)
    assert result["catalogue"]["provisional_rows"] == 3
    assert result["catalogue"]["unknown_source_rows"] == 1
    assert result["catalogue"]["confirmed_rows"] == 9
    assert result["settings"]["permutations"] == 50


def test_cli_prints_json_with_permutation_flag(tmp_path, capsys):
    path = write_catalogue(tmp_path / "catalogue.csv",
                           make_rows(slope_hz_per_cps=0.10, sigma_hz=2.0, seed=4))
    return_code = ta.main(["--catalogue", str(path), "--permutations", "20",
                           "--bootstrap", "10", "--seed", "5"])
    assert return_code == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["settings"]["permutations"] == 20
    assert payload["settings"]["bootstrap"] == 10
    assert payload["settings"]["seed"] == 5
    assert "verdict" in payload and "power" in payload


@pytest.mark.skipif(not ta.DEFAULT_CATALOGUE.exists(),
                    reason="rebuilt archival catalogue is not present")
def test_rebuilt_catalogue_smoke():
    result = ta.build_result(ta.DEFAULT_CATALOGUE, permutations=20, seed=11,
                             bootstrap=10)
    # The Wave-2 de-duplicated catalogue has 28 accepted lines (27 obsids) and
    # 7 confirmed survey line entries in 6 epochs; the old >=30 threshold
    # counted individual windows, not lines.
    assert result["catalogue"]["confirmed_rows"] >= 5
    assert result["catalogue"]["accepted_rows"] >= 20
    assert isinstance(result["verdict"]["track_supported"], bool)
    assert result["catalogue"]["rejected"]["n_rows"] >= 0


# ------------------------------------------- provisional admission handling
def test_broadline_provisional_is_excluded_as_provisional():
    rows = [
        {"source": "S", "obsid": "a", "admission": "survey"},
        {"source": "S", "obsid": "b", "admission": "broadline_provisional"},
        {"source": "S", "obsid": "c", "admission": "coadded_provisional"},
    ]
    confirmed, excluded = ta.select_confirmed(rows)
    assert [row["obsid"] for row in confirmed] == ["a"]
    assert len(excluded["broadline_provisional"]) == 1
    assert len(excluded["coadded_provisional"]) == 1


# --------------------------------------------------- XRONOS extended sample
def _write_xronos_fixture(tmp_path):
    comparison = {"recovered_known": [], "new_candidates": []}
    survey_root = tmp_path / "xronos_survey"
    specs = {
        "4U1636": [(500.0 + 100.0 * i,
                    750.0 + 0.05 * (100.0 * i) + 0.4 * math.sin(i), i)
                   for i in range(12)],
        "4U1608": [(800.0 + 50.0 * i,
                    800.0 + 0.01 * (50.0 * i) + 0.8 * math.cos(i), i)
                   for i in range(6)],
        "AQLX1": [(600.0 + 50.0 * i,
                   700.0 - 0.005 * (50.0 * i) + 0.8 * math.sin(i), i)
                  for i in range(6)],
    }
    for source, entries in specs.items():
        payload = {"rows": []}
        for rate, frequency, i in entries:
            obsid = f"{source}-{i:02d}"
            payload["rows"].append({
                "obsid": obsid, "t0": 50000.0 + i, "exposure_s": 1000.0,
                "rate": rate, "frequency_hz": frequency,
                "frequency_err_hz": 0.5,
            })
            comparison["new_candidates"].append({
                "source": source, "obsid": obsid,
                "survey_frequency_hz": frequency,
                "significance_sigma": 8.0, "delta_bic": 80.0, "rate": rate,
            })
        (survey_root / source).mkdir(parents=True, exist_ok=True)
        (survey_root / source / "survey.json").write_text(json.dumps(payload))
    # 4U 1728-34 is excluded from the 53-detection extended sample
    comparison["recovered_known"].append({
        "source": "4U1728", "obsid": "4U1728-00",
        "survey_frequency_hz": 841.0, "significance_sigma": 10.0,
        "delta_bic": 100.0, "rate": 900.0,
    })
    comp_path = tmp_path / "comparison.json"
    comp_path.write_text(json.dumps(comparison))
    return comp_path, survey_root


def test_load_xronos_detections_excludes_4u1728_and_reads_rate_and_time(tmp_path):
    comp_path, survey_root = _write_xronos_fixture(tmp_path)
    rows, meta = ta.load_xronos_detections(comp_path, survey_root)
    assert meta["n_detections"] == 24
    assert meta["excluded_sources"] == {"4U1728": 1}
    assert meta["by_source"] == {"4U1636": 12, "4U1608": 6, "AQLX1": 6}
    first = rows[0]
    assert first["source"] == "4U1636"
    assert first["mean_rate"] == pytest.approx(500.0)
    assert first["date_mjd"] == pytest.approx(50000.0)
    assert first["admission"] == "xronos_survey"


def test_between_epoch_slope_recovers_a_positive_trend(tmp_path):
    comp_path, survey_root = _write_xronos_fixture(tmp_path)
    rows, _ = ta.load_xronos_detections(comp_path, survey_root)
    subset = [row for row in rows if row["source"] == "4U1636"]
    fit = ta.fit_between_epoch_slope(subset, permutations=500, seed=7)
    assert fit["status"] == "ok"
    assert fit["method"] == "between_epoch"
    assert fit["slope"] == pytest.approx(0.05, abs=0.01)
    assert fit["sigma_permutation"] >= 3.0
    assert fit["n_rows"] == 12 and fit["n_epochs"] == 12
    assert ta.theil_sen_between_epoch(subset) == pytest.approx(0.05, abs=0.01)
    interval = ta.bootstrap_between_epoch_ci(subset, n_boot=80, seed=3)
    assert interval is not None and interval["p16"] <= interval["p50"] <= interval["p84"]


def test_between_epoch_flat_data_is_not_significant():
    rows = [{"source": "S", "obsid": f"o{i}", "mean_rate": 500.0 + 100.0 * i,
             "frequency_hz": 800.0 + 0.5 * (i % 2), "date_mjd": 50000.0 + i}
            for i in range(8)]
    fit = ta.fit_between_epoch_slope(rows, permutations=500, seed=5)
    assert fit["status"] == "ok"
    assert fit["sigma_permutation"] < 3.0


def test_build_result_extended_xronos_block_finds_the_synthetic_track(tmp_path):
    comp_path, survey_root = _write_xronos_fixture(tmp_path)
    catalogue = write_catalogue(tmp_path / "catalogue.csv",
                                make_rows(n_epochs=3, n_windows=2, seed=2))
    result = ta.build_result(catalogue, permutations=500, seed=3, bootstrap=30,
                             xronos_comparison=comp_path,
                             xronos_survey_root=survey_root)
    json.dumps(result, allow_nan=False)
    extended = result["xronos_extended"]
    assert extended["meta"]["n_detections"] == 24
    assert extended["verdict"]["candidate_track"] is True
    assert extended["verdict"]["sources_passing"] == ["4U1636"]
    primary = extended["verdict"]["primary"]
    assert primary["source"] == "4U1636"
    assert primary["sigma_permutation"] >= 3.0
    assert primary["power"]["observed_3sigma_slope_threshold_hz_per_cps"] > 0.0
    assert extended["tracks"][0]["source"] == "4U1636"
    assert extended["pooled_source_fixed"]["status"] == "ok"


def test_cli_out_flag_writes_track_json(tmp_path):
    comp_path, survey_root = _write_xronos_fixture(tmp_path)
    catalogue = write_catalogue(tmp_path / "catalogue.csv",
                                make_rows(n_epochs=3, n_windows=2, seed=2))
    out = tmp_path / "track_analysis" / "track.json"
    code = ta.main(["--catalogue", str(catalogue), "--permutations", "20",
                    "--bootstrap", "10", "--seed", "5", "--out", str(out),
                    "--xronos-comparison", str(comp_path),
                    "--xronos-survey-root", str(survey_root)])
    assert code == 0
    assert out.exists()
    payload = json.loads(out.read_text())
    assert payload["xronos_extended"] is not None
    assert payload["settings"]["permutations"] == 20
