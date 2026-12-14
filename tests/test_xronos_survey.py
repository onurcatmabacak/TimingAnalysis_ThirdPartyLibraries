"""Unit tests for the XRONOS survey runner and aggregator (no Docker, no network).

The light-curve helpers are exercised on synthetic event times; the aggregator
tests cover the <=3%-wide frequency clustering, the tolerance matching used for
the recovered-known / new-candidate / missing classification, and the
outside-family selection.  Nothing here touches the event cache or the container.
"""
import json

import numpy as np
import pytest

from pipeline import xronos_survey_aggregate as agg
from pipeline.xronos_survey import (
    DT_S,
    _bin_lightcurve,
    _in_gtis,
    _merge_gtis,
    _prune_outputs,
    _write_lc,
    count_pcus,
    trim_envelope_artifacts,
)


# ------------------------------------------------------------------- GTIs
def test_merge_gtis_sorts_merges_and_drops_empty():
    merged = _merge_gtis([(5.0, 7.0), (1.0, 3.0), (3.0, 4.0), (9.0, 9.0), (8.0, 10.0)])
    assert merged == [(1.0, 4.0), (5.0, 7.0), (8.0, 10.0)]
    assert _merge_gtis([]) == []
    assert _merge_gtis([(2.0, 1.0)]) == []


def test_in_gtis_masks_times_outside_intervals():
    t = np.array([0.5, 4.5, 5.2, 11.0])
    mask = _in_gtis(t, [(0.0, 4.0), (5.0, 10.0)])
    assert mask.tolist() == [True, False, True, False]


# -------------------------------------------------------------- light curve
def _synthetic_events():
    """20 events on a 0.5 s grid, none inside the 4-5 s gap."""
    t = np.concatenate([np.arange(0.1, 4.0, 0.4), np.arange(5.1, 10.0, 0.4)])
    gtis = [(0.0, 4.0), (5.0, 10.0)]
    return t, gtis


def test_bin_lightcurve_zero_mode_zero_fills_the_gap():
    t, gtis = _synthetic_events()
    lc = _bin_lightcurve(t, gtis, 0.5, "zero")
    assert lc["n_bins"] == 21  # 0..10 s on a 0.5 s grid
    # the two bins inside the 4-5 s gap and the trailing [10, 10.5) bin are not good
    assert lc["n_good"] == 18
    counts = np.round(np.asarray(lc["rate"], float) * 0.5).astype(int)
    assert counts.sum() == t.size
    # bins [4.0, 4.5) and [4.5, 5.0) lie in the gap and are zero-filled
    assert counts[8] == 0 and counts[9] == 0
    assert np.asarray(lc["t_start"], float)[8] == pytest.approx(4.0)
    # mean rate uses the live time (9 s), not the 10 s grid
    assert lc["mean_rate"] == pytest.approx(t.size / 9.0)
    assert np.all(np.asarray(lc["error"], float) > 0)


def test_bin_lightcurve_drop_mode_keeps_only_good_bins():
    t, gtis = _synthetic_events()
    lc = _bin_lightcurve(t, gtis, 0.5, "drop")
    assert lc["n_bins"] == 18
    assert lc["n_good"] == 18
    times = np.asarray(lc["t_start"], float)
    assert not np.any((times > 3.9) & (times < 5.0))
    assert np.asarray(lc["rate"], float).sum() * 0.5 == pytest.approx(t.size)


def test_bin_lightcurve_rejects_oversized_grid(monkeypatch):
    monkeypatch.setattr("pipeline.xronos_survey.MAX_BINS", 10)
    t, gtis = _synthetic_events()
    with pytest.raises(RuntimeError):
        _bin_lightcurve(t, gtis, DT_S, "drop")


# ------------------------------------------------------- frequency families
def test_cluster_frequencies_families_are_at_most_three_percent_wide():
    fams = agg._cluster_frequencies([100.0, 102.0, 104.5, 500.0, 505.0])
    assert [list(f) for f in fams] == [[100.0, 102.0], [104.5], [500.0, 505.0]]
    for fam in fams:
        assert fam[-1] / fam[0] - 1.0 <= agg.FAMILY_TOL + 1e-12


def test_cluster_frequencies_ignores_nan_and_non_positive():
    fams = agg._cluster_frequencies([np.nan, -5.0, 842.0, 843.0])
    assert [list(f) for f in fams] == [[842.0, 843.0]]


def test_match_frequency_prefers_the_closest_candidate():
    assert agg._match_frequency(841.0, [830.0, 842.0, 870.0], 0.02) == (pytest.approx(1 / 842), 842.0)
    assert agg._match_frequency(841.0, [860.0], 0.02) is None
    assert agg._match_frequency(841.0, [], 0.02) is None


def test_detection_families_group_members():
    rows = [
        {"obsid": "a", "detected": True, "frequency_hz": 838.8},
        {"obsid": "b", "detected": True, "frequency_hz": 853.0},
        {"obsid": "c", "detected": False, "frequency_hz": 700.0},
        {"obsid": "d", "detected": True, "frequency_hz": 920.0},
    ]
    fams = agg._detection_families(rows)
    assert [f["n_detections"] for f in fams] == [2, 1]
    assert [r["obsid"] for r in fams[0]["members"]] == ["a", "b"]
    assert fams[1]["members"][0]["obsid"] == "d"


def test_catalogue_families_and_family_matching():
    cats = agg._catalogue_families([817.4, 844.1, 855.2, 864.9])
    assert [(round(a, 1), round(b, 1), n) for a, b, n in cats] == [(817.4, 817.4, 1),
                                                                   (844.1, 864.9, 3)]
    matches = agg._family_matches((846.0, 848.0), cats)
    assert len(matches) == 1
    assert matches[0]["n_lines"] == 3
    assert agg._family_matches((740.0, 750.0), cats) == []


def test_outside_catalogue_keeps_only_unmatched_detections():
    rows = [
        {"obsid": "in", "detected": True, "frequency_hz": 841.0,
         "significance_sigma": 12.0, "delta_bic": 100.0, "rate": 1000.0},
        {"obsid": "out", "detected": True, "frequency_hz": 920.0,
         "significance_sigma": 11.0, "delta_bic": 90.0, "rate": 900.0},
        {"obsid": "quiet", "detected": False, "frequency_hz": 700.0,
         "significance_sigma": 1.0, "delta_bic": 0.0, "rate": 800.0},
    ]
    outside = agg._outside_catalogue(rows, [844.1, 855.2])
    assert [r["obsid"] for r in outside] == ["out"]
    assert outside[0]["nearest_catalogue_hz"] == 855.2
    assert outside[0]["nearest_rel_diff"] > agg.FAMILY_TOL


def test_load_vet_handles_missing_file(tmp_path):
    assert agg._load_vet(tmp_path / "absent.json") == {}
    path = tmp_path / "vet.json"
    path.write_text('[{"source": "4U1608", "obsid": "x", "verdict": "drop"}]')
    vet = agg._load_vet(path)
    assert vet["4U1608|x"]["verdict"] == "drop"


def test_load_band_vet_reads_rows_and_summary(tmp_path):
    (tmp_path / "4U1636").mkdir()
    (tmp_path / "4U1636" / "A.json").write_text(
        '{"source": "4U1636", "obsid": "A", "verdict": "demote"}')
    (tmp_path / "summary.json").write_text(
        '{"rows": [{"source": "4U1608", "obsid": "B", "verdict": "demote"}]}')
    vet = agg._load_band_vet(tmp_path)
    assert vet["4U1636|A"]["verdict"] == "demote"
    assert vet["4U1608|B"]["verdict"] == "demote"


def _write_catalogue(path, rows):
    header = "source,obsid,date_mjd,date_utc,frequency_hz,admission,method,status\n"
    body = "".join(",".join(str(v) for v in r) + "\n" for r in rows)
    path.write_text(header + body)
    return path


def test_catalogue_loader_excludes_survey_origin_and_non_accepted(tmp_path, monkeypatch):
    path = _write_catalogue(tmp_path / "cat.csv", [
        ("4U1608", "OBS1", 52000, "2001-01-01", 800.0, "survey", "survey_256", "accepted"),
        ("4U1608", "OBS2", 52001, "2001-01-02", 820.0, "coadded_provisional", "coadded_pds", "accepted"),
        ("4U1608", "OBS3", 52002, "2001-01-03", 840.0, "xronos_provisional", "xronos_pds_survey", "accepted"),
        ("4U1608", "OBS4", 52003, "2001-01-04", 860.0, "survey", "survey_256", "demoted"),
    ])
    monkeypatch.setattr(agg, "CATALOGUE", path)
    agg._reset_catalogue_cache()
    try:
        lines = agg._catalogue_lines()
        assert [(r["obsid"], r["admission"]) for r in lines] == [
            ("OBS1", "survey"), ("OBS2", "coadded_provisional")]
        info = agg._CATALOGUE_INFO
        assert info["n_rows"] == 4
        assert info["n_excluded_survey_origin"] == 1
        assert info["n_excluded_non_accepted"] == 1
    finally:
        agg._reset_catalogue_cache()


def test_compare_is_line_level_and_uses_only_known_lines(tmp_path, monkeypatch):
    path = _write_catalogue(tmp_path / "cat.csv", [
        ("4U1608", "OBS1", 52000, "2001-01-01", 800.0, "survey", "survey_256", "accepted"),
        ("4U1608", "OBS1", 52000, "2001-01-01", 725.0, "survey", "survey_256", "accepted"),
        ("4U1636", "OBS9", 52010, "2001-01-11", 850.0, "coadded_provisional", "coadded_pds", "accepted"),
        ("4U1636", "OBS8", 52011, "2001-01-12", 855.0, "xronos_provisional", "xronos_pds_survey", "accepted"),
    ])
    monkeypatch.setattr(agg, "CATALOGUE", path)
    agg._reset_catalogue_cache()
    try:
        survey = {
            "4U1608": [
                {"obsid": "OBS1", "detected": True, "frequency_hz": 801.0,
                 "status": "ok", "significance_sigma": 10.0, "delta_bic": 100.0,
                 "rate": 1000.0},
                {"obsid": "OBS2", "detected": True, "frequency_hz": 900.0,
                 "status": "ok", "significance_sigma": 8.0, "delta_bic": 60.0,
                 "rate": 900.0},
            ],
            "4U1636": [
                {"obsid": "OBS9", "detected": False, "frequency_hz": None,
                 "status": "ok", "significance_sigma": 1.0, "delta_bic": 0.0,
                 "rate": 800.0},
            ],
        }
        comp = agg._compare(survey, {}, 0.02)
        s = comp["summary"]
        # OBS1 has two catalogue lines: 800 matched by 801, 725 unmatched.
        assert s["4U1608"]["n_catalogue_lines"] == 2
        assert s["4U1608"]["n_recovered_known"] == 1
        assert s["4U1608"]["n_missing_vs_catalogue"] == 1
        assert s["4U1608"]["n_new_candidate"] == 1
        # the xronos_provisional row (OBS8) is not a known line
        assert s["4U1636"]["n_catalogue_lines"] == 1
        assert s["4U1636"]["n_recovered_known"] == 0
        assert s["4U1636"]["n_missing_vs_catalogue"] == 1
        assert comp["totals"]["n_recovered_known"] == 1
        assert comp["totals"]["n_new_candidate"] == 1
        assert comp["totals"]["n_missing_vs_catalogue"] == 2
        assert comp["catalogue_filter"]["excluded_survey_origin"] == 1
        assert comp["recovered_known"][0]["catalogue_admission"] == "survey"
        assert comp["missing_vs_catalogue"][0]["catalogue_hz"] == 725.0
    finally:
        agg._reset_catalogue_cache()


# --------------------------------------------------------- artefact pruning
def _write_env(out_dir, artifacts):
    out_dir.mkdir(parents=True, exist_ok=True)
    payload = {"artifacts": artifacts, "status": "ok"}
    (out_dir / "qpo_summary.json").write_text(json.dumps(payload))
    return out_dir / "qpo_summary.json"


def test_prune_outputs_records_pruned_artifacts_in_envelope(tmp_path):
    out = tmp_path / "obs"
    env = _write_env(out, {"periodogram": "periodogram.csv",
                           "figure": "periodogram.png"})
    (out / "periodogram.csv").write_text("freq,power\n")
    (out / "periodogram.png").write_bytes(b"png")
    _prune_outputs(out)
    assert sorted(p.name for p in out.iterdir()) == ["qpo_summary.json"]
    data = json.loads(env.read_text())
    assert data["artifacts"] == {}
    assert data["pruned_artifacts"] == ["periodogram.csv", "periodogram.png"]


def test_trim_envelope_artifacts_keeps_existing_files_and_is_idempotent(tmp_path):
    out = tmp_path / "obs"
    env = _write_env(out, {"periodogram": "periodogram.csv",
                           "figure": "gone.png"})
    (out / "periodogram.csv").write_text("freq,power\n")
    assert trim_envelope_artifacts(out) is True
    data = json.loads(env.read_text())
    assert data["artifacts"] == {"periodogram": "periodogram.csv"}
    assert data["pruned_artifacts"] == ["gone.png"]
    assert trim_envelope_artifacts(out) is False
    assert json.loads(env.read_text()) == data


# ------------------------------------------------------------ PCU counting
def _event_file(path, pcuids):
    from astropy.io import fits
    cols = [
        fits.Column(name="TIME", format="D", array=np.arange(len(pcuids), dtype=float)),
        fits.Column(name="PCUID", format="J", array=np.array(pcuids, dtype=np.int32)),
    ]
    fits.HDUList([fits.PrimaryHDU(),
                  fits.BinTableHDU.from_columns(cols, name="XTE_SE")]).writeto(path)
    return path


def test_count_pcus_uses_unique_pcuids_and_merged_default(tmp_path):
    p4 = _event_file(tmp_path / "four.fits", [0, 1, 2, 3, 0, 1])
    p255 = _event_file(tmp_path / "merged.fits", [255, 255, 255])
    assert count_pcus([p4]) == 4
    assert count_pcus([p255]) == 5
    assert count_pcus([p255], default=3) == 3
    assert count_pcus([tmp_path / "missing.fits"], default=5) == 5


def test_write_lc_records_npcu_header(tmp_path):
    from astropy.io import fits
    lc = {"t_start": np.arange(16, dtype=float) * 0.5,
          "rate": np.ones(16, dtype=np.float32),
          "error": np.ones(16, dtype=np.float32)}
    path = tmp_path / "lc.fits"
    _write_lc(path, lc, [(0.0, 8.0)], {"mission": "XTE", "instrument": "PCA",
                                      "n_pcu": 4}, 0.5)
    with fits.open(path) as hdul:
        assert hdul[1].header["N_PCU"] == 4
        assert hdul[0].header["N_PCU"] == 4
    from Tools.common import read_lightcurve
    lc_read = read_lightcurve(path)
    assert lc_read.meta.get("n_pcu") == 4
