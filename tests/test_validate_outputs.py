"""Regression tests for nested-envelope validation and documented exceptions."""
from __future__ import annotations

import json

from pipeline import validate_outputs as vo


def _envelope(**overrides):
    env = {
        "schema_version": "1.0",
        "source": {"key": "TEST", "duration_s": 100.0, "n_points": 100,
                   "sampling_s": 1.0, "regular_sampling": True},
        "tool": {"name": "test"},
        "method": {"name": "test"},
        "qpo": {"detected": False, "n_candidates": 0, "best": None,
                "candidates": []},
        "model": {},
        "performance": {"wall_time_s": 1.0},
        "warnings": [],
        "artifacts": {},
    }
    env.update(overrides)
    return env


def _write(root, rel, **overrides):
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(_envelope(**overrides)))
    return path


def test_iter_envelopes_finds_nested_and_skips_aggregate_trees(tmp_path):
    _write(tmp_path, "pds_lorentz/SRC/qpo_summary.json")
    _write(tmp_path, "xronos_survey/4U1728/20083-01-04-00/qpo_summary.json")
    _write(tmp_path, "xronos_null_calibration/low/4U1728/x/qpo_summary.json")
    _write(tmp_path, "comparison/SRC/qpo_summary.json")
    _write(tmp_path, "scores/SRC/qpo_summary.json")
    _write(tmp_path, "report/SRC/qpo_summary.json")
    rels = {p.relative_to(tmp_path).as_posix() for p in vo.iter_envelopes(tmp_path)}
    assert rels == {
        "pds_lorentz/SRC/qpo_summary.json",
        "xronos_survey/4U1728/20083-01-04-00/qpo_summary.json",
        "xronos_null_calibration/low/4U1728/x/qpo_summary.json",
    }


def test_validate_tree_counts_nested_valid_envelopes(tmp_path):
    _write(tmp_path, "pds_lorentz/SRC/qpo_summary.json")
    _write(tmp_path, "xronos_survey/4U1728/20083-01-04-00/qpo_summary.json")
    summary = vo.validate_tree(tmp_path, known_skipped={})
    assert summary["n_envelopes"] == 2
    assert summary["n_validated"] == 2
    assert summary["errors"] == []


def test_pruned_artifacts_are_valid_but_unlisted_missing_artifacts_fail(tmp_path):
    pruned = _write(
        tmp_path, "xronos_survey/SRC/obs/qpo_summary.json",
        artifacts={"periodogram": "periodogram.csv"},
        pruned_artifacts=["periodogram.csv"])
    assert vo.validate_one(pruned, json.loads(vo.SCHEMA.read_text())) == []

    empty = _write(tmp_path, "pds_lorentz/SRC/qpo_summary.json", artifacts={})
    assert vo.validate_one(empty, json.loads(vo.SCHEMA.read_text())) == []

    missing = _write(
        tmp_path, "pds_lorentz/SRC2/qpo_summary.json",
        artifacts={"periodogram": "periodogram.csv"})
    errors = vo.validate_one(missing, json.loads(vo.SCHEMA.read_text()))
    assert any("missing artifact periodogram.csv" in e for e in errors)


def test_partial_pruning_is_not_hidden(tmp_path):
    env = _write(
        tmp_path, "tool/SRC/qpo_summary.json",
        artifacts={"periodogram": "present.csv", "figure": "missing.png"},
        pruned_artifacts=["missing.png"])
    (env.parent / "present.csv").write_text("x")
    # The missing file is explicitly listed as pruned, so this is valid.
    assert vo.validate_one(env, json.loads(vo.SCHEMA.read_text())) == []

    env2 = _write(
        tmp_path, "tool/SRC2/qpo_summary.json",
        artifacts={"periodogram": "present.csv", "figure": "missing.png"})
    (env2.parent / "present.csv").write_text("x")
    errors = vo.validate_one(env2, json.loads(vo.SCHEMA.read_text()))
    assert any("missing artifact missing.png" in e for e in errors)


def test_known_skipped_error_is_reported_as_skipped_not_passed(tmp_path):
    rel = "xronos_survey_256s/4U1728/40033-06-03-00/qpo_summary.json"
    _write(tmp_path, rel, status="error", warnings=["nbint does not fit"])
    summary = vo.validate_tree(tmp_path, known_skipped={rel: "short light curve"})
    assert summary["n_skipped"] == 1
    assert summary["errors"] == []
    assert summary["skipped"][0][0] == rel
    assert "short light curve" in summary["skipped"][0][1]


def test_unregistered_error_envelope_is_still_an_error(tmp_path):
    _write(tmp_path, "xronos_survey_256s/4U1728/UNKNOWN/qpo_summary.json",
           status="error")
    summary = vo.validate_tree(tmp_path, known_skipped={})
    assert any("execution error" in e for e in summary["errors"])


def test_registered_skip_that_recovers_is_validated_normally(tmp_path):
    rel = "xronos_survey_256s/4U1728/ok/qpo_summary.json"
    _write(tmp_path, rel, status="ok")
    summary = vo.validate_tree(tmp_path, known_skipped={rel: "short light curve"})
    assert summary["n_skipped"] == 0
    assert summary["n_validated"] == 1
    assert summary["errors"] == []


def test_the_five_short_lc_envelopes_are_documented():
    assert len(vo.KNOWN_SKIPPED) == 5
    obsids = {k.split("/")[-2] for k in vo.KNOWN_SKIPPED}
    assert obsids == {"40033-06-03-00", "40033-06-02-02", "90406-01-01-00",
                      "40027-06-01-04", "10073-01-10-00"}
    assert all("256" in reason for reason in vo.KNOWN_SKIPPED.values())
