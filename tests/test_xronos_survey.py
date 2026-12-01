"""Unit tests for the XRONOS survey runner and aggregator (no Docker, no network).

The light-curve helpers are exercised on synthetic event times; the aggregator
tests cover the <=3%-wide frequency clustering, the tolerance matching used for
the recovered-known / new-candidate / missing classification, and the
outside-family selection.  Nothing here touches the event cache or the container.
"""
import numpy as np
import pytest

from pipeline import xronos_survey_aggregate as agg
from pipeline.xronos_survey import DT_S, _bin_lightcurve, _in_gtis, _merge_gtis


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
