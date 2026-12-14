"""Tests for the pre-registered energy-coherence criterion (no event data)."""
from __future__ import annotations

import pytest

from pipeline import xronos_band_vet as bv


def _band(f0=800.0, err=1.0, dbic=50.0, detected=True):
    return {"detected": bool(detected), "frequency_hz": f0,
            "frequency_err_hz": err, "delta_bic": dbic,
            "significance_sigma": 10.0}


def _row(**bands):
    return {"source": "TEST", "obsid": "X", "survey_frequency_hz": 800.0,
            "bands": bands}


def test_joint_is_not_double_counted_in_inverse_variance_frequency():
    # Both independent bands agree at 800 Hz; the overlapping 0-36 fit is
    # deliberately offset.  Including it in the inverse-variance average (the
    # pre-fix bug) would pull the mean to ~813 Hz and fail the survey check.
    row = _row(**{
        "0-8": _band(800.0, 1.0),
        "8-18": _band(800.0, 1.0),
        "18-36": _band(900.0, 1.0, -20.0, False),
        "0-36": _band(840.0, 1.0),
    })
    verdict = bv.apply_criterion(row)
    assert verdict["verdict"] == "keep-provisional"
    assert verdict["inverse_variance_frequency_hz"] == pytest.approx(800.0)
    assert verdict["inverse_variance_frequency_err_hz"] == pytest.approx(1.0 / 2 ** 0.5)
    assert verdict["survey_frequency_check"] == "pass"
    assert verdict["reasons"] == []


def test_missing_joint_error_fails_closed():
    row = _row(**{
        "0-8": _band(800.0, 1.0),
        "8-18": _band(800.0, 1.0),
        "18-36": _band(900.0, 1.0, -20.0, False),
        "0-36": _band(800.0, None),
    })
    verdict = bv.apply_criterion(row)
    assert verdict["verdict"] == "demote"
    assert verdict["survey_frequency_check"] == "unverifiable"
    assert any("missing finite 0-36 f0 error" in r for r in verdict["reasons"])


def test_band_without_finite_error_does_not_count_toward_two_band_rule():
    row = _row(**{
        "0-8": _band(800.0, 1.0),
        "8-18": _band(800.0, None),
        "18-36": _band(900.0, 1.0, -20.0, False),
        "0-36": _band(800.0, 1.0),
    })
    verdict = bv.apply_criterion(row)
    assert verdict["verdict"] == "demote"
    assert verdict["detected_bands"] == ["0-8"]
    assert verdict["detected_bands_missing_error"] == ["8-18"]
    assert any("lack a finite f0 error" in r for r in verdict["reasons"])


def test_no_detected_band_makes_survey_comparison_unverifiable():
    row = _row(**{
        "0-8": _band(800.0, 1.0, -20.0, False),
        "8-18": _band(800.0, 1.0, -20.0, False),
        "18-36": _band(800.0, 1.0, -20.0, False),
        "0-36": _band(800.0, 1.0, 1.0, False),
    })
    verdict = bv.apply_criterion(row)
    assert verdict["verdict"] == "demote"
    assert verdict["survey_frequency_check"] == "unverifiable"
    assert any("cannot verify the inverse-variance frequency" in r
               for r in verdict["reasons"])


def test_inconsistent_band_frequencies_demote():
    row = _row(**{
        "0-8": _band(800.0, 1.0),
        "8-18": _band(850.0, 1.0),
        "18-36": _band(900.0, 1.0, -20.0, False),
        "0-36": _band(830.0, 1.0),
    })
    verdict = bv.apply_criterion(row)
    assert verdict["verdict"] == "demote"
    assert any("disagree by more than 2 combined sigma" in r
               for r in verdict["reasons"])


def test_post_hoc_sigma_condition_is_not_applied(monkeypatch):
    """fit_band detects at Delta BIC >= 10 even when sigma < 3."""
    class Dummy:
        params = {"f0": 800.0, "q": 10.0, "rms": 0.05}
        errors = {"f0": 1.0, "q": 1.0, "rms": 0.01}
        n_params = 5
        success = True
        loglike = -1.0

    summary = {
        "frequency_hz": 800.0, "frequency_err_hz": 1.0,
        "quality_factor": 10.0, "quality_factor_err": 1.0,
        "rms_fraction": 0.05, "rms_err": 0.01,
        "delta_bic": 20.0, "significance_sigma": 1.0,
    }
    monkeypatch.setattr(bv.statistics, "fit_qpo_psd",
                        lambda *a, **k: (Dummy(), Dummy(), "powerlaw"))
    monkeypatch.setattr(bv.statistics, "qpo_summary_from_fits",
                        lambda *a, **k: dict(summary))
    monkeypatch.setattr(bv, "broad_excess", lambda *a, **k: {"seeds": []})
    fit = bv.fit_band([800.0], [1.0], 1, 1000.0, 800.0)
    assert fit["delta_bic"] == 20.0
    assert fit["significance_sigma"] == 1.0
    assert fit["detected"] is True


def test_rows_subset_still_renders_all_six_rows(tmp_path, monkeypatch):
    import json
    import sys

    from pipeline import xronos_band_vet as bv

    monkeypatch.setattr(bv, "ROWS", (("K", "A", 1.0, "adm"), ("K", "B", 2.0, "adm")))
    monkeypatch.setattr(bv, "OUT_ROOT", tmp_path)
    monkeypatch.setattr(bv, "DOC", tmp_path / "VETTING.md")
    (tmp_path / "K").mkdir()
    (tmp_path / "K" / "B.json").write_text(
        json.dumps({"obsid": "B", "stored": True, "verdict": "demote"}))
    captured, called = [], []

    def fake_vet(key, obsid, f0, admission):
        called.append(obsid)
        return {"obsid": obsid, "fresh": True, "verdict": "demote"}

    monkeypatch.setattr(bv, "vet_row", fake_vet)
    monkeypatch.setattr(bv, "render_doc", lambda rows: captured.append(list(rows)) or "DOC")
    monkeypatch.setattr(sys, "argv", ["xronos_band_vet.py", "--rows", "A"])
    assert bv.main() == 0
    assert called == ["A"]
    assert [r["obsid"] for r in captured[0]] == ["A", "B"]
    assert captured[0][1]["stored"] is True
    assert (tmp_path / "VETTING.md").read_text() == "DOC"
