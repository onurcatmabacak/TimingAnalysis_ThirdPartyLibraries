"""Tests for the rebuilt catalogue: admission, corroboration, de-duplication."""
from __future__ import annotations

import json

import pytest

from pipeline import qpo_catalog as qc


def _comp(obsid="OBS", source="4U1608", freq=850.0, db=100.0, method="survey_256",
          n_scales=1, n_windows=1, admission=None):
    row = qc._component(obsid, source, 52000.0, "2001-01-01T00:00:00",
                        3000.0, freq, 50.0, 0.07, db, 1000.0, 1000,
                        method, 256.0 if method == "survey_256" else 4.0,
                        n_windows, "lorentzian_fit")
    row["window_start_s"] = 1000.0
    row["n_windows"] = n_windows if method == "survey_256" else None
    row["n_scales"] = n_scales
    row["f_scale_spread"] = 2.0 if method == "coadded_pds" else None
    if admission:
        row["admission"] = admission
    if method == "survey_256":
        row["sigma_trials"] = 8.0
        row["n_trials_source"] = 438476800
    return row


def test_trials_sigma_thresholds():
    n_bins, n_trials = 102401, 438476800
    strong = qc.trials_sigma(60.0, n_bins, n_trials)
    weak = qc.trials_sigma(10.0, n_bins, n_trials)
    assert strong >= qc.STRONG_SIGMA_TRIALS
    assert weak < qc.LIVE_SIGMA_TRIALS
    assert qc.trials_sigma(20.0, n_bins, n_trials) < 3.2
    assert qc.trials_sigma(50.0, n_bins, n_trials) > 5.0


def test_same_obsid_windows_collapse_into_one_line_with_support():
    comps = [
        _comp(freq=848.2, db=313.0, n_windows=1),
        _comp(freq=854.3, db=441.0, n_windows=1),
        _comp(freq=860.6, db=340.0, n_windows=1),
    ]
    lines = qc._cluster_components(comps)
    assert len(lines) == 1
    line = lines[0]
    assert line["n_windows"] == 3
    assert line["n_segments"] == 3
    assert line["frequency_hz"] == pytest.approx(854.3)
    assert line["freq_min_hz"] == pytest.approx(848.2)
    assert line["freq_max_hz"] == pytest.approx(860.6)
    assert line["admission"] == "survey"
    assert "survey_256:3" in line["support"]


def test_cross_epoch_coincidence_does_not_promote_or_merge():
    weak = _comp(obsid="A", freq=844.11, db=30.0, n_windows=1)
    weak["sigma_trials"] = 3.5
    other = _comp(obsid="B", freq=844.2, db=30.0, n_windows=1)
    other["sigma_trials"] = 3.5
    lines = qc._cluster_components([weak, other])
    assert len(lines) == 2  # different observations are never merged
    for line in lines:
        assert line["admission"] == "survey_provisional"


def test_same_observation_coadded_corroboration_promotes_weak_window():
    weak = _comp(obsid="A", freq=842.1, db=35.0, n_windows=1)
    weak["sigma_trials"] = 3.5
    coadd = _comp(obsid="A", freq=845.9, db=133.0, method="coadded_pds",
                  n_scales=5, admission="coadded_provisional")
    lines = qc._cluster_components([weak, coadd])
    assert len(lines) == 1
    line = lines[0]
    assert line["admission"] == "survey"
    assert line["n_windows"] == 1
    assert line["coadded_dbic"] == pytest.approx(133.0)
    assert line["n_scales"] == 5
    assert line["frequency_hz"] == pytest.approx(842.1)
    assert "coadded_pds:1" in line["support"]


def test_weak_window_without_corroboration_stays_provisional():
    weak = _comp(obsid="A", freq=700.0, db=30.0, n_windows=1)
    weak["sigma_trials"] = 3.5
    lines = qc._cluster_components([weak])
    assert lines[0]["admission"] == "survey_provisional"


def test_line_clustering_is_anchor_relative_three_percent():
    comps = [
        _comp(freq=700.0, db=300.0),
        _comp(freq=718.0, db=280.0),
        _comp(freq=725.0, db=260.0),
    ]
    lines = qc._cluster_components(comps)
    assert len(lines) == 2
    assert lines[0]["n_windows"] == 2
    assert lines[1]["n_windows"] == 1


def test_coadded_only_line_is_provisional_and_carries_scales():
    coadd = _comp(obsid="A", freq=855.24, db=139.0, method="coadded_pds",
                  n_scales=6, admission="coadded_provisional")
    lines = qc._cluster_components([coadd])
    assert len(lines) == 1
    line = lines[0]
    assert line["admission"] == "coadded_provisional"
    assert line["n_scales"] == 6
    assert line["n_windows"] is None
    assert line["coadded_dbic"] == pytest.approx(139.0)


def test_vetting_and_u38_demotions():
    survey_844 = _comp(obsid="40028-01-09-00", source="4U1636",
                       freq=844.11, db=46.1, admission="survey")
    coadd_855 = _comp(obsid="40028-01-09-00", source="4U1636",
                      freq=855.24, db=139.0, method="coadded_pds",
                      n_scales=6, admission="coadded_provisional")
    broad_817 = _comp(obsid="60032-01-12-00", source="4U1636",
                      freq=817.45, db=26.7, method="broadline_multiseed",
                      admission="broadline_provisional")
    broad_817["edge_flag"] = False
    vetting = {("4U1636", "60032-01-12-00"): {
        "verdict": "demote", "survey_frequency_hz": 817.4,
        "reasons": ["detected in only 1 PHA band(s) (8-18)"]}}
    u38 = {"obsid": "40028-01-09-00", "verdict": "withdrawn",
           "verdict_reason": "scan-max p=0.65",
           "design": {"fixed_frequency_hz": 844.111336738977}}
    mapping = {"40028-01-09-00": "4U1636", "60032-01-12-00": "4U1636"}
    live, rejected, demoted, prov = qc._apply_demotions(
        [survey_844, coadd_855, broad_817], vetting, u38, mapping)
    assert [c["frequency_hz"] for c in live] == [pytest.approx(855.24)]
    assert survey_844["status"] == "withdrawn"
    assert survey_844["admission"] == "withdrawn"
    assert survey_844["prior_admission"] == "survey"
    assert broad_817["status"] == "demoted"
    assert broad_817["admission"] == "demoted"
    assert rejected == []
    assert len(demoted) == 2
    assert prov["u38"]["active"] is True
    assert prov["vetting"][0]["catalogue_component_matched"] is True


def test_load_vetting_reads_rows_and_summary(tmp_path):
    (tmp_path / "4U1636").mkdir()
    (tmp_path / "4U1636" / "A.json").write_text(json.dumps({
        "source": "4U1636", "obsid": "A", "verdict": "demote",
        "survey_frequency_hz": 800.0}))
    (tmp_path / "summary.json").write_text(json.dumps({"rows": [
        {"source": "4U1608", "obsid": "B", "verdict": "keep-provisional",
         "survey_frequency_hz": 700.0}]}))
    vet = qc.load_vetting(tmp_path)
    assert vet[("4U1636", "A")]["verdict"] == "demote"
    assert vet[("4U1608", "B")]["verdict"] == "keep-provisional"


def test_source_summary_reports_obsids_and_lines():
    rows = [
        {"source": "S", "obsid": "a", "admission": "survey", "status": "accepted",
         "method": "survey_256", "n_windows": 3, "frequency_hz": 800.0,
         "date_utc": "2001-01-01"},
        {"source": "S", "obsid": "a", "admission": "survey", "status": "accepted",
         "method": "survey_256", "n_windows": 2, "frequency_hz": 720.0,
         "date_utc": "2001-01-01"},
        {"source": "S", "obsid": "b", "admission": "coadded_provisional",
         "status": "accepted", "method": "coadded_pds", "n_windows": None,
         "frequency_hz": 850.0, "date_utc": "2001-01-02"},
    ]
    summary = qc._source_summary(rows, [], [], "S")
    assert summary["n_lines"] == 3
    assert summary["n_obs"] == 2
    assert summary["n_windows_survey"] == 5
    assert summary["n_confirmed"] == 2
    assert summary["n_provisional"] == 1
