"""Unit tests for the broad-line scanner's per-observation clustering."""
from pipeline.broadline_scan import _cluster


def test_cluster_one_row_per_observation_and_line():
    dets = [
        {"obsid": "a", "frequency_hz": 840.0, "delta_bic": 10.0},
        {"obsid": "a", "frequency_hz": 842.0, "delta_bic": 20.0},
        {"obsid": "a", "frequency_hz": 900.0, "delta_bic": 5.0},
        {"obsid": "b", "frequency_hz": 840.0, "delta_bic": 7.0},
    ]
    out = _cluster(dets, 0.03)
    assert len(out) == 3
    a = [r for r in out if r["obsid"] == "a"]
    assert len(a) == 2
    near = [r for r in a if abs(r["frequency_hz"] - 841.0) < 3.0][0]
    assert near["delta_bic"] == 20.0
    assert near["n_windows_detected"] == 2
    assert near["freq_spread_hz"] == 2.0


def test_cluster_keeps_well_separated_lines():
    dets = [{"obsid": "x", "frequency_hz": f, "delta_bic": 10.0}
            for f in (700.0, 750.0, 800.0)]
    assert len(_cluster(dets, 0.02)) == 3
