import json
from pathlib import Path

import pytest

from pipeline import compare_qpo_tools, io_layout, score_fits


def _envelope(tool, family, f, sigma=6.0, detected=True, err=0.001):
    return {
        "schema_version": "1.0",
        "source": {"key": "T", "duration_s": 1000.0, "n_points": 1000,
                   "sampling_s": 1.0, "regular_sampling": True},
        "tool": {"name": tool, "family": family, "status": "local"},
        "method": {"name": "test"},
        "qpo": {"detected": detected, "n_candidates": 1,
                "best": {"frequency_hz": f, "frequency_err_hz": err,
                         "significance_sigma": sigma, "delta_bic": 100.0,
                         "detected": detected},
                "candidates": []},
        "model": {}, "performance": {"wall_time_s": 1.0}, "warnings": [], "artifacts": {},
    }


@pytest.fixture
def fake_repo(tmp_path, monkeypatch):
    out = tmp_path / "outputs"
    prep = tmp_path / "prepared"
    monkeypatch.setattr(io_layout, "OUTPUT_ROOT", out)
    monkeypatch.setattr(io_layout, "PREPARED_ROOT", prep)
    (prep / "T").mkdir(parents=True)
    (prep / "T" / "product.json").write_text(json.dumps({
        "key": "T", "name": "test", "class": "bh_lmxb", "band": "X-ray",
        "duration_s": 1000.0, "n_points": 1000, "regular": True,
        "truth": {"injected": True, "qpo_freq_hz": 2.0, "qpo_rms": 0.1},
        "expected_qpo_hz": 2.0, "warnings": [],
    }))
    for tool, fam, f in (("pds_lorentz", "fourier", 2.0),
                         ("astropy_lsp", "periodogram", 2.001)):
        d = out / tool / "T"
        d.mkdir(parents=True)
        (d / "qpo_summary.json").write_text(json.dumps(_envelope(tool, fam, f)))
    return tmp_path


def test_compare_requires_two_families(fake_repo):
    r = compare_qpo_tools.compare("T", write=False)
    assert r["summary"]["n_detected"] == 2
    assert r["summary"]["consensus"] is True
    assert r["summary"]["consensus_n_families"] == 2
    assert abs(r["best_fit"]["frequency_hz"] - 2.0) < 0.01


def test_single_family_is_not_a_consensus(fake_repo):
    # Replace the periodogram with a second Fourier tool; no independent family.
    d = fake_repo / "outputs" / "astropy_lsp" / "T"
    (d / "qpo_summary.json").write_text(json.dumps(_envelope("astropy_lsp", "fourier", 2.001)))
    r = compare_qpo_tools.compare("T", write=False)
    assert r["summary"]["consensus"] is False


def test_score_matches_injected_frequency(fake_repo):
    r = score_fits.score_source("T", write=False)
    assert r["summary"]["control"] == "injected_qpo"
    assert r["summary"]["n_matched"] == 2
    assert r["tools"][0]["matched"] is True


def test_noise_control_scores_rejections(fake_repo):
    p = fake_repo / "prepared" / "T" / "product.json"
    data = json.loads(p.read_text())
    data["truth"] = {"injected": False}
    p.write_text(json.dumps(data))
    # one false positive (periodogram) and one correct rejection (PDS)
    d = fake_repo / "outputs" / "astropy_lsp" / "T"
    (d / "qpo_summary.json").write_text(json.dumps(_envelope("astropy_lsp", "periodogram", 2.0)))
    d = fake_repo / "outputs" / "pds_lorentz" / "T"
    (d / "qpo_summary.json").write_text(json.dumps(
        _envelope("pds_lorentz", "fourier", 2.0, detected=False, sigma=1.0)))
    r = score_fits.score_source("T", write=False)
    assert r["summary"]["control"] == "noise"
    assert r["summary"]["n_false_positives"] == 1
