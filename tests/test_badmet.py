import csv
import numpy as np

from Tools.badmet import run as badmet


def test_mass_relations_have_the_published_anchors():
    assert abs(badmet.mass_from_nxv(np.log10(0.005)) - 7.41) < 1e-9
    assert abs(badmet.expected_lx(8.0) - 43.84) < 1e-9
    assert abs(badmet.expected_log_tau(8.0, 0.0) - (1.28 * 8.0 - 4.37)) < 1e-9
    # A factor (1+z) in the observed frame.
    assert abs(badmet.expected_log_tau(8.0, 1.0) - (1.28 * 8.0 - 4.37 + np.log10(2.0))) < 1e-9


def test_normalized_excess_variance_recovers_input_variance():
    rng = np.random.default_rng(1)
    mean, frac = 200.0, 0.2
    signal = mean * (1.0 + frac * rng.normal(size=4000))
    counts = rng.poisson(signal * 0.1)
    rate = counts / 0.1
    err = np.sqrt(counts) / 0.1
    out = badmet.normalized_excess_variance(rate, err)
    assert abs(out["nxv"] - frac ** 2) < 0.02
    assert out["log_sigma2_nxv"] == np.log10(out["nxv"])
    assert out["n_points"] == 4000


def test_catalog_contains_the_badmet_demo_source():
    rows = badmet._read_table("real")
    demo = [r for r in rows if r.get("src_name") == "IRAS 11119+3257"
            and badmet._obsid(r.get("obsid")) == "881350101"]
    assert len(demo) == 1
    row = demo[0]
    for key in ("log_tau_mle", "baseline", "ncadence", "redshift", "lumin",
                "log_sigma2_nxv", "logmbh"):
        assert row[key] is not None, key
    assert 7.5 < row["logmbh"] < 8.3


def test_mock_catalogue_has_the_truth_columns():
    with open(badmet.DATA / "badmet_mock1000.csv", newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 1000
    for key in ("LOGMBH_TRUE", "log_sigma2_NXV_EST", "LOGLX_EST", "LOGTAU_EST", "z"):
        assert key in rows[0]
