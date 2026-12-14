"""Tests for the one-sided significance migration script."""
from __future__ import annotations

import json
import math

import pytest

from pipeline import recompute_significance as rs
from pipeline import statistics


def _envelope(*, dlnl=None, dbic=None, old_sigma=None, qpo_detected=False,
              best_detected=False, method="boundary-corrected likelihood ratio (3 extra parameters)",
              n_alt=5, n_null=2, artifacts=None, params_alt=None, params_null=None,
              n_bins=50):
    best = {
        "frequency_hz": 850.0,
        "delta_bic": dbic,
        "significance_sigma": old_sigma,
        "significance_method": method,
        "detected": best_detected,
    }
    if dlnl is not None:
        best["delta_loglike"] = dlnl
    alt = {"n_params": n_alt, "params": params_alt or [0.1] * n_alt, "loglike": 1.0}
    null = {"n_params": n_null, "params": params_null or [0.1] * n_null, "loglike": 0.0}
    return {
        "schema_version": "1.0",
        "source": {"key": "TEST", "duration_s": 100.0, "n_points": 100,
                   "sampling_s": 1.0, "regular_sampling": True},
        "tool": {"name": "test"},
        "method": {"name": "test"},
        "qpo": {"detected": qpo_detected, "n_candidates": 1, "best": best,
                "candidates": []},
        "model": {"null": null, "alternative": alt,
                  "comparison": {"delta_bic": dbic, "delta_loglike": dlnl}},
        "performance": {"wall_time_s": 1.0},
        "warnings": [],
        "artifacts": artifacts or {},
    }


def _write(root, rel, env):
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(env))
    return path


def test_zero_improvement_is_migrated_to_zero_sigma(tmp_path):
    env = _write(tmp_path, "xronos_survey/SRC/obs/qpo_summary.json",
                 _envelope(dlnl=0.0, dbic=-26.3, old_sigma=0.6744897501960817,
                           qpo_detected=False, best_detected=False))
    report = rs.migrate(tmp_path)
    data = json.loads(env.read_text())
    assert data["qpo"]["best"]["significance_sigma"] == 0.0
    assert data["qpo"]["detected"] is False
    assert data["qpo"]["best"]["detected"] is False
    assert data["qpo"]["best"]["significance_method"].startswith("one-sided Gaussian-equivalent")
    assert "boundary-corrected likelihood ratio (3 extra parameters)" \
        not in data["qpo"]["best"]["significance_method"]
    assert report["n_envelopes"] == 1
    assert report["n_with_delta_loglike"] == 1
    assert report["n_sigma_changed"] == 1
    assert report["n_files_written"] == 1


def test_migration_is_idempotent(tmp_path):
    env = _write(tmp_path, "xronos_survey/SRC/obs/qpo_summary.json",
                 _envelope(dlnl=6.75, dbic=6.75 * 2 - 3 * math.log(50),
                           old_sigma=3.11, qpo_detected=True, best_detected=True,
                           artifacts={"periodogram": "periodogram.csv"}))
    first = rs.migrate(tmp_path)
    assert first["n_files_written"] == 1
    assert first["n_artifacts_pruned"] == 1
    before = env.read_text()
    second = rs.migrate(tmp_path)
    assert second["n_files_written"] == 0
    assert second["n_sigma_changed"] == 0
    assert second["n_detected_changed"] == 0
    assert second["n_artifacts_pruned"] == 0
    assert env.read_text() == before


def test_true_to_false_detection_flip_is_counted(tmp_path):
    # p in (0.00135, 0.0027): the old sigma=norm.isf(p/2) was >=3 while the
    # one-sided sigma=norm.isf(p) is <3; dBIC>0 keeps the old rule satisfied.
    dlnl = 6.75
    dbic = 2 * dlnl - 3 * math.log(50)
    assert dbic > 0
    env = _write(tmp_path, "xronos_survey/SRC/obs/qpo_summary.json",
                 _envelope(dlnl=dlnl, dbic=dbic, old_sigma=3.11,
                           qpo_detected=True, best_detected=True))
    report = rs.migrate(tmp_path)
    data = json.loads(env.read_text())
    assert 0.0 < data["qpo"]["best"]["significance_sigma"] < 3.0
    assert data["qpo"]["detected"] is False
    assert data["qpo"]["best"]["detected"] is False
    assert report["n_true_to_false"] == 1
    assert report["n_false_to_true"] == 0


def test_false_to_true_flip_repairs_an_inconsistent_stored_flag(tmp_path):
    env = _write(tmp_path, "xronos_pds/SRC/obs/qpo_summary.json",
                 _envelope(dlnl=50.0, dbic=90.0, old_sigma=5.0,
                           qpo_detected=False, best_detected=False))
    report = rs.migrate(tmp_path)
    data = json.loads(env.read_text())
    assert data["qpo"]["best"]["significance_sigma"] > 3.0
    assert data["qpo"]["detected"] is True
    assert data["qpo"]["best"]["detected"] is True
    assert report["n_false_to_true"] == 1
    assert report["n_true_to_false"] == 0


def test_comparison_delta_loglike_and_parameter_counts_are_used(tmp_path):
    # GP-like: delta_loglike only in model.comparison and k_extra from the
    # params list lengths (5 - 3 = 2 for a fixed-frequency fit).
    env = _write(tmp_path, "gp_celerite/SRC/qpo_summary.json",
                 _envelope(dlnl=0.03895219007972628, dbic=-19.73,
                           old_sigma=0.7048, method="likelihood ratio + Delta BIC",
                           n_alt=5, n_null=3,
                           params_alt=[0.0] * 5, params_null=[0.0] * 3))
    rs.migrate(tmp_path)
    data = json.loads(env.read_text())
    expected = statistics.significance_from_delta_loglike(0.03895219007972628, 2)
    assert data["qpo"]["best"]["significance_sigma"] == pytest.approx(expected, rel=1e-12)
    # The GP method string made no boundary-correction claim and is retained.
    assert data["qpo"]["best"]["significance_method"] == "likelihood ratio + Delta BIC"


def test_envelopes_without_delta_loglike_are_skipped(tmp_path):
    env = _write(tmp_path, "xspec_fit/SRC/obs/qpo_summary.json",
                 _envelope(dlnl=None, dbic=None, old_sigma=1.0,
                           method="chi-square"))
    before = env.read_text()
    report = rs.migrate(tmp_path)
    assert report["n_with_delta_loglike"] == 0
    assert report["n_skipped_no_delta_loglike"] == 1
    assert report["n_files_written"] == 0
    assert env.read_text() == before


def test_partial_artifact_loss_is_left_for_the_validator(tmp_path):
    env = _write(tmp_path, "tool/SRC/obs/qpo_summary.json",
                 _envelope(dlnl=0.0, dbic=-10.0, old_sigma=0.67448975,
                           artifacts={"periodogram": "present.csv",
                                      "figure": "gone.png"}))
    (env.parent / "present.csv").write_text("x")
    report = rs.migrate(tmp_path)
    data = json.loads(env.read_text())
    assert report["n_artifacts_pruned"] == 0
    assert data["artifacts"] == {"periodogram": "present.csv",
                                 "figure": "gone.png"}


def test_dry_run_writes_nothing(tmp_path):
    env = _write(tmp_path, "xronos_survey/SRC/obs/qpo_summary.json",
                 _envelope(dlnl=0.0, dbic=-26.3, old_sigma=0.6744897501960817))
    before = env.read_text()
    report = rs.migrate(tmp_path, dry_run=True)
    assert report["n_files_written"] == 0
    assert report["n_sigma_changed"] == 1
    assert env.read_text() == before
