"""Tests for the U38 scan-max / permutation look-elsewhere redesign."""
from __future__ import annotations

import math

import numpy as np
import pytest

from pipeline import broad_transient as bt


def test_trial_grid_matches_documented_196_trials():
    trials = bt.trial_grid(2.0)
    assert trials.size == 196
    assert trials[0] == pytest.approx(605.0)
    assert trials[-1] == pytest.approx(995.0)


def test_episode_stats_arrays_matches_scalar_version():
    rng = np.random.default_rng(3)
    D = rng.normal(0.0, 20.0, size=(25, 40))
    e, w, sm = bt.episode_stats_arrays(D)
    for i in range(D.shape[0]):
        scalar = bt.episode_stats(D[i])
        assert e[i] == scalar["n_episodes"]
        assert w[i] == scalar["n_windows_in_episodes"]
        assert sm[i] == pytest.approx(scalar["sum_dbic_in_episodes"])


def test_select_episodes_requires_min_windows():
    db = np.array([0, 16, 20, 0, 30, 0, 25, 26, 27, 0], float)
    eps = bt.select_episodes(db)
    assert eps == [[1, 2], [6, 7, 8]]


def test_effective_trials_reports_band_over_fwhm_and_adopted():
    rng = np.random.default_rng(4)
    D = rng.normal(0.0, 1.0, size=(196, 60))
    eff = bt.effective_trials(D)
    expected_fwhm = bt.F0 / bt.TEMPLATE_Q
    assert eff["fwhm_hz"] == pytest.approx(expected_fwhm)
    assert eff["n_eff_band_over_fwhm"] == pytest.approx(
        (bt.FMAX - bt.FMIN) / expected_fwhm)
    assert eff["adopted"] >= eff["n_eff_band_over_fwhm"]
    assert eff["adopted"] >= eff["n_eff_trial_correlation"]


def test_scan_probability_hard_band_floor_is_converted_to_scan_max():
    n = 196
    zeros = np.zeros(n)
    trial_stats = {"episodes": zeros, "windows": zeros, "sum_dbic": zeros}
    obs = {"n_episodes": 6, "n_windows_in_episodes": 19,
           "sum_dbic_in_episodes": 453.8}
    n_eff = 28.4
    prob = bt.scan_probability(obs, trial_stats, n_eff)
    p_trial = 1.0 / 197.0
    ep = prob["episodes"]
    assert ep["n_trials_ge_observed"] == 0
    assert ep["p_trial"] == pytest.approx(p_trial)
    assert ep["p_trial_upper95"] == pytest.approx(0.01517, abs=1e-4)
    assert ep["p_scan"] == pytest.approx(1.0 - (1.0 - p_trial) ** n_eff)
    assert ep["p_scan_upper95"] == pytest.approx(
        1.0 - (1.0 - ep["p_trial_upper95"]) ** n_eff)
    assert ep["p_scan"] > 0.01
    assert prob["p_corrected"] == pytest.approx(ep["p_scan"])
    # one-sided convention: sigma is norm.isf(p)
    assert ep["sigma_scan"] == pytest.approx(
        bt.statistics.sigma_from_p(ep["p_scan"]))


def test_scan_probability_counts_trial_ties_with_continuity():
    n = 196
    episodes = np.zeros(n)
    episodes[:6] = 6.0
    trial_stats = {"episodes": episodes, "windows": np.zeros(n),
                   "sum_dbic": np.zeros(n)}
    obs = {"n_episodes": 6, "n_windows_in_episodes": 17,
           "sum_dbic_in_episodes": 486.4}
    prob = bt.scan_probability(obs, trial_stats, 28.7)
    assert prob["episodes"]["n_trials_ge_observed"] == 6
    assert prob["episodes"]["p_trial"] == pytest.approx(7.0 / 197.0)
    assert prob["episodes"]["p_scan"] == pytest.approx(
        1.0 - (1.0 - 7.0 / 197.0) ** 28.7)
    assert prob["episodes"]["p_scan"] > 0.01


def test_permutation_scan_null_structure_and_histograms():
    rng = np.random.default_rng(5)
    D = rng.normal(0.0, 5.0, size=(6, 24))
    obs = {"n_episodes": 0, "n_windows_in_episodes": 0,
           "sum_dbic_in_episodes": 0.0}
    out = bt.permutation_scan_null(D, obs, n_realisations=12, seed=7)
    assert out["n_realisations"] == 12
    assert set(out["modes"]) == {"circular_shift", "block_resample"}
    for mode in out["modes"].values():
        assert set(mode["p_scan"]) == {"episodes", "windows", "sum_dbic"}
        for stat, hist in mode["null_max_histogram"].items():
            assert sum(hist.values()) == 12
        assert 0.0 < mode["p_scan"]["episodes"] <= 1.0


def test_circular_shift_preserves_episode_structure():
    # A planted 3-window episode at one trial frequency survives a circular
    # shift of the 156-window sequence; the scan max is therefore unchanged.
    D = np.full((4, 20), -20.0)
    D[1, 5:8] = 25.0
    obs = {"n_episodes": 1, "n_windows_in_episodes": 3,
           "sum_dbic_in_episodes": 75.0}
    out = bt.permutation_scan_null(D, obs, modes=("circular_shift",),
                                   n_realisations=20, seed=11)
    mode = out["modes"]["circular_shift"]
    # the shift can split the 3-window run at the wrap, but every realisation
    # still has one episode, so the observed episode count is never exceeded
    assert mode["p_scan"]["episodes"] == 1.0
    assert mode["null_max"]["episodes"]["median"] == 1
    assert mode["null_max"]["windows"]["max"] == 3


def _look_elsewhere(p_scan, n_eps=6, p_trial=0.0355, n_eff=28.7):
    return {
        "available": True,
        "trial_grid": {"f_min_hz": 605.0, "f_max_hz": 995.0,
                       "step_hz": 2.0, "n_trials": 196},
        "p_trial": {"episodes": p_trial, "windows": p_trial, "sum_dbic": p_trial},
        "p_scan": {"episodes": p_scan, "windows": p_scan, "sum_dbic": p_scan},
        "p_scan_upper95": {"episodes": 0.1, "windows": 0.1, "sum_dbic": 0.1},
        "sigma_scan": {"episodes": bt.statistics.sigma_from_p(p_scan),
                       "windows": 0.0, "sum_dbic": 0.0},
        "n_eff": {"adopted": n_eff},
        "trials_ge_observed": {"episodes": 0, "windows": 0, "sum_dbic": 0},
        "n_trials": 196,
    }


def _split(p_scan=0.65, n_eps=6, n_win=17, total_dlnl=None):
    fit = None
    if total_dlnl is not None:
        fit = {"delta_bic": 100.0, "loglike_best": float(total_dlnl),
               "loglike_null": 0.0, "frequency_hz": 844.5,
               "quality_factor": 50.0, "rms_fraction": 0.06}
    return {
        "observed_selection": {"n_episodes": n_eps,
                               "n_windows_in_episodes": n_win,
                               "sum_dbic_in_episodes": 400.0,
                               "episodes": [[0, 1]] * n_eps},
        "episode_fits": [{"delta_bic": 50.0, "windows": [0, 1],
                          "n_windows": 2, "frequency_hz": 844.0,
                          "quality_factor": 50.0, "rms_fraction": 0.06}] * n_eps,
        "look_elsewhere": _look_elsewhere(p_scan, n_eps=n_eps),
        "episode_total_fit": fit,
        "n_windows": 156,
        "m": 1,
        "poisson_floor_mean": 0.002,
        "fixed_844_dbic": [0.0] * 156,
    }


def test_build_report_pre_registered_rule():
    hi = _split(p_scan=0.13, n_eps=6, n_win=19, total_dlnl=10.0)
    # p_scan = 0.65 -> withdrawn even though 6 episodes and a 3+ sigma line
    splits = {"all": _split(p_scan=0.65, n_eps=6, n_win=17),
              "low": _split(p_scan=1.0, n_eps=0, n_win=0),
              "high": hi}
    rep = bt.build_report(splits, {"available": False})
    assert rep["verdict"] == "withdrawn"
    assert rep["energy_split_sigma"] > 3.0
    assert "p_scan=0.6500" in rep["verdict_reason"]
    # confirmed only when all-energy p_scan < 0.01 AND >= 2 episodes AND a
    # >= 3 sigma energy-split line
    splits["all"] = _split(p_scan=0.005, n_eps=6, n_win=17)
    assert bt.build_report(splits, {"available": False})["verdict"] == "confirmed-transient"
    splits["high"] = _split(p_scan=0.13, n_eps=6, n_win=19, total_dlnl=6.0)
    assert bt.build_report(splits, {"available": False})["verdict"] == "withdrawn"
    splits["high"] = hi
    splits["all"] = _split(p_scan=0.005, n_eps=1, n_win=2)
    assert bt.build_report(splits, {"available": False})["verdict"] == "withdrawn"
