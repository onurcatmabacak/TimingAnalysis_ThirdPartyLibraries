"""Regression tests for the ``make phase`` dirty-input bug.

``pipeline/simulate_events.py`` used to rewrite the tracked
``inputs/SYNTH_PHASE_X-ray/source.json`` (dropping its ``analysis`` block and
changing the name), so every CI release bundle was named ``...-dirty``.  A
simulation run must never rewrite an existing tracked manifest.
"""
from __future__ import annotations

import json

from pipeline import io_layout
from pipeline import simulate_events


def _sim():
    return simulate_events.simulate_events(
        duration=10.0, f0=2.0, soft_rate=50.0, hard_rate=20.0, seed=3)


def test_existing_manifest_is_preserved(tmp_path, monkeypatch):
    monkeypatch.setattr(io_layout, "INPUT_ROOT", tmp_path)
    key = "SYNTH_PHASE_X-ray"
    src_dir = tmp_path / key
    src_dir.mkdir(parents=True)
    tracked = {
        "analysis": {"spectral_fit": {"config": "configs/spectral_fit/default.json"}},
        "band": "X-ray", "class": "bh_lmxb", "expected_qpo_hz": 2.0,
        "files": {"events": "raw/events.fits"},
        "ingest": {"bin_time_s": 0.1, "energy_max_kev": 10.0,
                   "energy_min_kev": 0.5, "kind": "events", "mission": "nicer"},
        "instrument": "NICER-like synthetic", "key": key, "mission": "nicer",
        "name": "SYNTH_PHASE", "reference": "pipeline/simulate_events.py",
        "synthetic": True,
    }
    manifest = src_dir / "source.json"
    manifest.write_text(json.dumps(tracked, indent=2, sort_keys=True) + "\n")
    before = manifest.read_bytes()

    sim = _sim()
    events_path = simulate_events.write_events(key, sim, name="SYNTH_PHASE")

    assert events_path.exists()
    assert manifest.read_bytes() == before, "simulate_events rewrote a tracked manifest"
    assert json.loads(manifest.read_text()) == tracked
    # Generated provenance lives in the git-ignored raw/ tree instead.
    meta = json.loads((src_dir / "raw/simulation.json").read_text())
    assert meta["key"] == key
    assert meta["f0_hz"] == sim["f0"]
    assert meta["seed"] == sim["seed"]
    assert meta["events"] == "raw/events.fits"


def test_new_key_gets_a_manifest_and_simulation_provenance(tmp_path, monkeypatch):
    monkeypatch.setattr(io_layout, "INPUT_ROOT", tmp_path)
    key = "SYNTH_NEW_X-ray"
    sim = _sim()
    events_path = simulate_events.write_events(key, sim)
    assert events_path.exists()
    manifest = json.loads((tmp_path / key / "source.json").read_text())
    assert manifest["key"] == key
    assert manifest["files"] == {"events": "raw/events.fits"}
    assert manifest["truth"]["qpo_freq_hz"] == sim["f0"]
    assert manifest["synthetic"] is True
    assert (tmp_path / key / "raw/simulation.json").exists()
