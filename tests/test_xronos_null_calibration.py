"""Unit tests for the survey null-calibration and trials mathematics.

These tests are deliberately fast and use synthetic null distributions: the
expensive part of ``pipeline/xronos_null_calibration.py`` is the container run
on real events, which is evidence in the task report, not a unit test.
"""
from __future__ import annotations

import math

import pytest

from pipeline import xronos_null_calibration as nc


# ------------------------------------------------------------------- binomial
def test_wilson_interval_endpoints_and_symmetry():
    lo, hi = nc.wilson_interval(0, 10)
    assert lo == 0.0
    assert 0.25 < hi < 0.31
    lo, hi = nc.wilson_interval(10, 10)
    assert hi == 1.0
    assert 0.69 < lo < 0.75
    lo, hi = nc.wilson_interval(5, 10)
    assert abs((lo + hi) / 2.0 - 0.5) < 0.01
    assert nc.wilson_interval(0, 0) == (None, None)


def test_fap_counts_threshold_and_ignores_non_finite():
    values = [0.0, 5.0, 9.9, 10.0, 15.0, float("nan"), None]
    stats = nc.fap_at(values, threshold=10.0)
    assert stats["n"] == 5
    assert stats["n_at_or_above_threshold"] == 2
    assert stats["fap"] == pytest.approx(0.4)
    assert 0.0 <= stats["wilson95_low"] < 0.4 < stats["wilson95_high"] <= 1.0


def test_fap_of_an_empty_sample_is_none():
    stats = nc.fap_at([], threshold=10.0)
    assert stats["n"] == 0
    assert stats["fap"] is None


# --------------------------------------------------------------------- trials
def test_trials_probability_matches_the_closed_form():
    p = 0.001
    assert nc.trials_probability(p, 10) == pytest.approx(1.0 - (1.0 - p) ** 10)
    assert nc.trials_probability(0.0, 6400) == 0.0
    assert nc.trials_probability(1.0, 6400) == 1.0


def test_trials_probability_is_stable_for_tiny_p():
    p = 1e-300
    value = nc.trials_probability(p, 6400)
    assert value == pytest.approx(6400 * p, rel=1e-9)


def test_gaussian_probability_and_inverse_round_trip():
    for sigma in (0.0, 1.0, 3.0, 5.0, 10.0):
        p = nc.gaussian_p(sigma)
        assert nc.sigma_from_p(p) == pytest.approx(sigma, abs=1e-6)


def test_a_6400_trial_penalty_demotes_a_three_sigma_candidate():
    p_single = nc.gaussian_p(3.0)
    p_trials = nc.trials_probability(p_single, 6400)
    assert p_trials > 0.99
    assert nc.sigma_from_p(p_trials) < 1.0


def test_a_six_sigma_candidate_survives_6400_trials():
    p_trials = nc.trials_probability(nc.gaussian_p(6.0), 6400)
    assert p_trials < 1e-4
    assert nc.sigma_from_p(p_trials) > 3.0


def test_scale_fap_from_a_300_hz_band_to_the_400_hz_survey_band():
    scaled = nc.scale_fap_to_band(0.01, 4800, 6400)
    assert scaled == pytest.approx(1.0 - 0.99 ** (6400 / 4800))


# ------------------------------------------------------------------ selection
def test_select_observations_is_evenly_spaced_and_capped():
    items = [{"obsid": f"{i:04d}"} for i in range(180)]
    picked = nc.select_observations(items, 60)
    assert len(picked) == 60
    assert picked[0]["obsid"] == "0000"
    assert picked[1]["obsid"] == "0003"
    assert nc.select_observations(items, 0) == items
    assert nc.select_observations(items, 500) == items


def test_select_observations_honours_an_explicit_stride():
    items = [{"obsid": f"{i:04d}"} for i in range(10)]
    picked = nc.select_observations(items, 3, stride=4)
    assert [p["obsid"] for p in picked] == ["0000", "0004", "0008"]


# ------------------------------------------------------------------ dead time
def test_deadtime_table_numbers_at_pca_rates():
    rows = {int(row["rate_cts_s"]): row
            for row in nc.deadtime_table(tau_s=10e-6)}
    assert set(rows) == {500, 700, 1000, 1500, 2300, 3070}
    top = rows[2300]
    assert top["dead_time_fraction"] == pytest.approx(0.023 / 1.023, rel=1e-6)
    assert top["white_noise_level_relative"] == pytest.approx(0.954)
    assert 0.999 < top["transfer_1000_hz"] < 1.0
    assert top["notch_frequency_hz"] == pytest.approx(1e5)
    low = rows[700]
    assert low["dead_time_fraction"] < top["dead_time_fraction"]
    assert low["white_noise_level_relative"] > top["white_noise_level_relative"]


def test_deadtime_transfer_is_flat_across_the_khz_band():
    row = nc.deadtime_table(rates_cps=(2300.0,), tau_s=10e-6)[0]
    # sinc^2(pi nu tau) is 1 - (pi nu tau)^2/3 to leading order
    expected = 1.0 - (math.pi * 1000.0 * 10e-6) ** 2 / 3.0
    assert row["transfer_1000_hz"] == pytest.approx(expected, rel=1e-3)
