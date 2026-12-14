"""Unit tests for the survey-wide null statistics (no event data).

The null-calibration products are gitignored and expensive to rebuild, so the
FAP / Wilson / multiplicity bookkeeping is tested here on synthetic inputs.
"""
from __future__ import annotations

import math

import pytest

from pipeline import xronos_survey_null as svn
from pipeline.xronos_null_calibration import (
    N_IND_BY_SOURCE,
    trials_probability,
    wilson_interval,
)


def test_wilson_zero_of_2278_gives_the_published_upper_bound():
    lo, hi = wilson_interval(0, 2278)
    assert lo == 0.0
    # 0/2278 -> 3.84 expected events at 95%; the claim is FAP < 0.17%.
    assert hi == pytest.approx(0.001686, rel=2e-3)
    assert 2278 * hi == pytest.approx(3.84, rel=2e-3)


def test_wilson_matches_the_score_interval_formula():
    k, n = 7, 100
    z = 1.96
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    lo, hi = wilson_interval(k, n, z)
    assert lo == pytest.approx(max(0.0, centre - half), rel=1e-12)
    assert hi == pytest.approx(min(1.0, centre + half), rel=1e-12)


def test_wilson_rejects_empty_sample():
    assert wilson_interval(0, 0) == (None, None)


def test_trials_probability_small_p_is_linear():
    p = 1e-8
    n = 7_300_000
    expected = 1.0 - math.exp(-n * p)
    assert trials_probability(p, n) == pytest.approx(expected, rel=1e-6)
    assert trials_probability(0.0, n) == 0.0
    assert trials_probability(1.0, n) == 1.0


def test_trials_probability_saturates_without_precision_loss():
    assert trials_probability(0.5, N_IND_BY_SOURCE["4U1636"]) == pytest.approx(1.0, abs=1e-12)


def test_unit_fap_counts_and_wilson_bounds_on_a_synthetic_null():
    values = [5.0, 6.0, 7.0, 8.0, 9.0]
    res = svn.unit_fap(values)
    assert res["n_units"] == 5
    assert res["n_false_positives"] == 0
    assert res["fap_per_unit"] == 0.0
    assert res["wilson95_high"] == pytest.approx(0.4346, abs=2e-3)


def test_unit_fap_counts_threshold_crossings():
    values = [9.9, 10.0, 11.0, -25.0]
    res = svn.unit_fap(values)
    assert res["n_units"] == 4
    assert res["n_false_positives"] == 2
    assert res["fap_per_unit"] == 0.5


def test_unit_fap_ignores_non_finite_values():
    res = svn.unit_fap([None, float("nan"), 5.0, 12.0])
    assert res["n_units"] == 2
    assert res["n_false_positives"] == 1


def _row(sigma, source="SRC", obsid="X", provisional=False):
    return {"source": source, "obsid": obsid, "frequency_hz": 800.0,
            "delta_bic": 100.0, "significance_sigma": sigma,
            "xronos_provisional": provisional}


def test_trials_table_applies_the_survey_factor_once():
    rows = svn.trials_table([_row(12.0), _row(5.5), _row(7.0)])
    assert len(rows) == 3
    # Sorted by local significance.
    assert [r["significance_sigma"] for r in rows] == [5.5, 7.0, 12.0]
    for r in rows:
        expected = trials_probability(r["p_single"], svn.SURVEY_TRIALS)
        assert r["p_trials"] == pytest.approx(expected, rel=1e-12, abs=0)
        # The per-epoch diagnostic is a different family and must not
        # have been chained into the headline number.
        assert r["p_trials"] >= r["p_trials_per_epoch_diagnostic"]
    # p_single * N is the small-p limit of the headline multiplicity.
    strong = rows[-1]
    assert strong["p_trials"] == pytest.approx(
        strong["p_single"] * svn.SURVEY_TRIALS, rel=1e-6, abs=0)


def test_trials_table_demotes_below_three_sigma_only():
    rows = svn.trials_table([_row(3.0), _row(5.46), _row(5.7), _row(6.2)])
    verdicts = {r["significance_sigma"]: r["verdict"] for r in rows}
    assert verdicts[5.46] == "demote"
    assert verdicts[5.7] == "demote"
    for r in rows:
        assert (r["verdict"] == "keep") == (r["sigma_trials"] >= 3.0)


def test_trials_table_keeps_provisional_rows_flagged():
    rows = svn.trials_table([_row(10.4, provisional=True), _row(10.0)])
    assert any(r["xronos_provisional"] for r in rows)
    assert all("verdict" in r for r in rows)


def test_survey_trials_is_the_per_source_sum_and_not_the_epoch_count_again():
    assert svn.SURVEY_TRIALS == 7_520_000
    assert svn.SURVEY_TRIALS == sum(svn.SURVEY_TRIALS_BY_SOURCE.values())
    assert svn.SURVEY_TRIALS_BY_SOURCE == {
        "AQLX1": 324 * 8000,
        "4U1608": 367 * 6400,
        "4U1636": 268 * 6400,
        "4U1728": 180 * 4800,
    }
    assert svn.N_IND_BY_SOURCE == {"AQLX1": 8000, "4U1608": 6400,
                                    "4U1636": 6400, "4U1728": 4800}
    report = svn.trials_table([_row(12.0)])
    row = report[0]
    # Small-p limit: the headline factor is 7.52e6, not 7.52e6 * 6400.
    assert row["p_trials"] == pytest.approx(
        row["p_single"] * svn.SURVEY_TRIALS, rel=1e-4, abs=0)
    assert row["p_trials"] != pytest.approx(
        row["p_single"] * svn.SURVEY_TRIALS * 6400, rel=1e-3, abs=0)


def test_trials_table_records_per_source_frequencies_and_multiplicity():
    rows = svn.trials_table([_row(12.0, source="AQLX1"),
                             _row(12.0, source="4U1728")])
    by_source = {r["source"]: r for r in rows}
    assert by_source["AQLX1"]["n_ind_per_epoch"] == 8000
    assert by_source["AQLX1"]["n_trials_source"] == 324 * 8000
    assert by_source["4U1728"]["n_ind_per_epoch"] == 4800
    assert by_source["4U1728"]["n_trials_source"] == 180 * 4800
    # Headline is the common survey-wide multiplicity; the per-source one is
    # reported as a diagnostic only.
    for row in rows:
        assert row["n_trials_survey"] == svn.SURVEY_TRIALS
        assert row["p_trials"] == pytest.approx(
            trials_probability(row["p_single"], svn.SURVEY_TRIALS), rel=1e-12)
        assert row["p_trials_source"] == pytest.approx(
            trials_probability(row["p_single"], row["n_trials_source"]), rel=1e-12)


def test_offline_band_independent_frequencies_are_4800():
    assert svn.OFFLINE_N_IND == 4800
    assert svn.BANDS["low"]["n_ind"] == 4800
    assert svn.BANDS["high"]["n_ind"] == 4800


def test_window_starts_respects_gti_edges():
    assert svn.window_starts([(0.0, 40.0)], 16.0) == [0.0, 16.0]
    assert svn.window_starts([(0.0, 15.0), (100.0, 140.0)], 16.0) == [100.0, 116.0]
    assert svn.window_starts([], 16.0) == []


def _trial_row(source, obsid, f0, verdict="keep", sigma=10.0, sigma_trials=8.0):
    return {"source": source, "obsid": obsid, "frequency_hz": f0,
            "significance_sigma": sigma, "sigma_trials": sigma_trials,
            "verdict": verdict, "xronos_provisional": False}


def test_build_funnel_splits_trials_and_veto_demotions():
    trials = [
        _trial_row("4U1608", "A", 658.52),
        _trial_row("4U1636", "B", 747.69),
        _trial_row("4U1728", "C", 873.02, verdict="demote", sigma=5.5,
                   sigma_trials=1.15),
        _trial_row("4U1608", "D", 800.0),
    ]
    vet = {
        "4U1608|A": {"source": "4U1608", "obsid": "A", "verdict": "demote",
                     "survey_frequency_hz": 658.52, "reasons": ["one band"]},
        "4U1636|B": {"source": "4U1636", "obsid": "B", "verdict": "demote",
                     "survey_frequency_hz": 747.69, "reasons": ["one band"]},
        "4U1728|C": {"source": "4U1728", "obsid": "C", "verdict": "demote",
                     "survey_frequency_hz": 873.02, "reasons": ["joint < 10"]},
        "4U1636|E": {"source": "4U1636", "obsid": "E", "verdict": "demote",
                     "survey_frequency_hz": 817.4, "reasons": ["one band"]},
    }
    funnel = svn.build_funnel(trials, vet)
    assert funnel["n_candidates"] == 4
    assert funnel["n_trials_demoted"] == 1
    assert funnel["n_after_trials"] == 3
    assert funnel["n_veto_demoted_from_kept"] == 2
    assert funnel["n_after_veto"] == 1
    assert [r["obsid"] for r in funnel["veto_demoted_from_kept"]] == ["A", "B"]
    assert [r["obsid"] for r in funnel["veto_already_trials_demoted"]] == ["C"]
    assert [r["obsid"] for r in funnel["veto_not_xronos_candidate"]] == ["E"]
    assert trials[0]["veto_verdict"] == "demote"
    assert trials[3]["veto_verdict"] is None


def test_reconcile_null_applies_gaussian_x_n_to_empirical_false_positives():
    fpv = [
        {"key": "AQLX1", "obsid": "60429-01-06-00", "band": "low",
         "host_dbic": 25.1, "host_frequency_hz": 210.6,
         "host_significance_sigma": 6.54},
        {"key": "AQLX1", "obsid": "30188-03-11-00", "band": "low",
         "host_dbic": 12.6, "host_frequency_hz": 276.3,
         "host_significance_sigma": 5.56},
    ]
    rec = svn.reconcile_null(fpv)
    verdicts = {r["obsid"]: r["gaussian_x_n_verdict"]
                for r in rec["null_fp_under_gaussian_x_n"]}
    assert verdicts["60429-01-06-00"] == "keep"
    assert verdicts["30188-03-11-00"] == "demote"
    assert rec["n_null_fp_kept_by_gaussian_x_n"] == 1
    assert rec["n_null_fp"] == 2
    assert rec["empirical_null"]["expected_fp_in_2278_units_point"] == 4.0
    assert rec["empirical_null"]["expected_fp_in_2278_units_upper95"] == 10.3
