"""Tests for the sub-second QPO scan (pipeline/subsecond_scan.py).

The synthetic data are generated as an inhomogeneous Poisson process whose
rate is modulated by a stationary Gaussian process with a Lorentzian PDS
(FWHM = f0/Q, total fractional rms = ``rms``), which is the physical model the
scan assumes.  Nothing here touches the cached event files, so the suite is
fast.
"""
from __future__ import annotations

import numpy as np
import pytest

from pipeline.subsecond_scan import (BinnedObservation, ScanConfig,
                                     classify_scale, gamma_sf, modulate_events,
                                     parse_scale, scale_label, scale_mode,
                                     scan_events, sigma_from_p)

DT = 1.0 / 8192.0


# ------------------------------------------------------------------ helpers
def make_qpo_events(f0=842.0, q=20.0, rms=0.15, rate=2000.0, duration=200.0,
                    dt=DT, seed=0):
    """Inhomogeneous Poisson events modulated by a Lorentzian-PDS process.

    Returns ``(time, gtis)`` with ``time`` increasing.  The fractional-rms
    modulation is a Gaussian process with a one-sided Lorentzian PDS of FWHM
    ``f0/q`` and integrated power ``rms**2``.
    """
    rng = np.random.default_rng(seed)
    n = int(round(duration / dt))
    freqs = np.fft.rfftfreq(n, dt)
    hwhm = f0 / (2.0 * q)
    psd = rms ** 2 * hwhm / (np.pi * (hwhm ** 2 + (freqs - f0) ** 2))
    # E|X_k|^2 for the fractional-rms PDS normalisation used by the pipeline:
    # P_k = 2|X_k|^2 / (n * mean_counts * mean_rate) with mean_counts = rate*dt.
    amp = np.sqrt(psd * n * rate ** 2 * dt / 2.0)
    re = rng.normal(size=freqs.size) * amp / np.sqrt(2.0)
    im = rng.normal(size=freqs.size) * amp / np.sqrt(2.0)
    im[0] = 0.0
    im[-1] = 0.0
    x = np.fft.irfft(re + 1j * im, n=n)          # counts-units fluctuation
    frac = x / (rate * dt)                        # fractional modulation
    frac = np.clip(frac, -0.95, None)
    t_edges = np.arange(n + 1) * dt
    lam = rate * (1.0 + frac)
    lam_max = float(lam.max())
    n_cand = rng.poisson(lam_max * duration)
    t_cand = rng.uniform(0.0, duration, n_cand)
    idx = np.clip(np.searchsorted(t_edges, t_cand, side="right") - 1, 0, n - 1)
    u = rng.random(n_cand)
    keep = u < (lam[idx] / lam_max)
    events = np.sort(t_cand[keep])
    return events, [(0.0, float(duration))]


def scan(events, gtis, scales, **kwargs):
    cfg = ScanConfig(scales=tuple(scales), **kwargs)
    return scan_events(events, gtis, cfg, dt=DT)


def all_candidates(result):
    out = []
    for label, scale in result["scales"].items():
        for cand in scale.get("candidates", []):
            out.append((label, scale, cand))
    return out


# ------------------------------------------------------------------ physics
def test_classify_scale_uses_line_fwhm():
    expected = {
        1 / 2: "resolved", 1 / 4: "resolved", 1 / 8: "resolved",
        1 / 16: "resolved", 1 / 32: "marginal", 1 / 64: "marginal",
        1 / 128: "unresolved", 1 / 256: "unresolved",
        1 / 512: "unresolved", 1 / 1024: "unresolved",
    }
    for scale_s, label in expected.items():
        got, rho = classify_scale(scale_s)
        assert got == label, (scale_s, got, label)
        assert rho == pytest.approx(40.0 * scale_s, rel=1e-6)
    # a wider line is resolved at a shorter segment length
    assert classify_scale(1 / 64, fwhm_hz=200.0)[0] == "resolved"
    # a narrower line is unresolved even at 1/2 s
    assert classify_scale(1 / 2, fwhm_hz=0.5)[0] == "unresolved"


def test_mode_boundary_is_1_over_64():
    assert scale_mode(1 / 2) == "lorentzian_fit"
    assert scale_mode(1 / 32) == "lorentzian_fit"
    assert scale_mode(1 / 64) == "lorentzian_fit"
    assert scale_mode(1 / 128) == "bin_excess"
    assert scale_mode(1 / 1024) == "bin_excess"


def test_scale_parsing_and_labels():
    assert parse_scale("1/8") == pytest.approx(0.125)
    assert parse_scale("0.5") == pytest.approx(0.5)
    assert scale_label(1 / 128) == "1/128"
    assert scale_label(0.5) == "1/2"


def test_gamma_null_statistics():
    # median of Gamma(m, 1/m) is ~1 for large m
    assert gamma_sf(1.0, 10 ** 6) == pytest.approx(0.5, abs=0.03)
    assert gamma_sf(1.5, 10 ** 6) < 1e-6
    # a 5 sigma excess is recovered by the Wilson-Hilferty approximation
    ratio = (1.0 + 5.0 * np.sqrt(2.0 / (9.0 * 10 ** 6))) ** 3
    assert sigma_from_p(gamma_sf(ratio, 10 ** 6)) == pytest.approx(5.0, abs=0.1)


# ------------------------------------------------------------------ binning
def test_no_64_bin_clamp_and_dt_rule():
    events, gtis = make_qpo_events(f0=800.0, rms=0.2, rate=1000.0,
                                   duration=120.0, seed=3)
    # T = 1/1024 s with dt = 1/8192 s must give exactly 8 bins, not 64.
    result = scan(events, gtis, (1 / 1024,))
    scale = result["scales"]["1/1024"]
    assert scale["nseg_bins"] == 8
    assert scale["n_segments"] > 1000
    # A coarser native resolution shrinks the segment without clamping it.
    events2, gtis2 = make_qpo_events(f0=800.0, rms=0.2, rate=1000.0,
                                     duration=120.0, dt=1 / 4096, seed=4)
    cfg = ScanConfig(scales=(1 / 1024,))
    result2 = scan_events(events2, gtis2, cfg, dt=1 / 4096)
    assert result2["scales"]["1/1024"]["nseg_bins"] == 4


def test_binned_observation_honours_gtis():
    rng = np.random.default_rng(11)
    t = np.concatenate([rng.uniform(0.0, 1.0, 500),
                        rng.uniform(1.5, 2.5, 500)])
    t.sort()
    gtis = [(0.0, 1.0), (1.5, 2.5)]
    binned = BinnedObservation(t, gtis, dt=0.01)
    assert binned.total_counts == 1000
    assert len(binned.bins) == 2
    assert binned.live_s == pytest.approx(2.0, rel=1e-6)
    # each per-GTI array contains exactly the events of that GTI
    assert binned.bins[0].sum() == 500
    assert binned.bins[1].sum() == 500


def test_modulate_events_recovers_injected_rms():
    rng = np.random.default_rng(7)
    rate, duration = 1000.0, 400.0
    events = np.sort(rng.uniform(0.0, duration, int(rate * duration)))
    injected = modulate_events(events, 750.0, 0.20, rng)
    phase = 2.0 * np.pi * 750.0 * injected
    counts = np.histogram(np.mod(phase, 2 * np.pi), bins=32, range=(0, 2 * np.pi))[0]
    amp = 2.0 * np.abs(np.mean(counts * np.exp(-1j * np.arange(32) * 2 * np.pi / 32)))
    measured_rms = amp / np.mean(counts) / np.sqrt(2.0)
    assert measured_rms == pytest.approx(0.20, rel=0.15)


# ------------------------------------------------------------------ science cases
def test_resolved_line_recovered_at_half_second():
    events, gtis = make_qpo_events(f0=842.0, q=20.0, rms=0.15,
                                   rate=2000.0, duration=200.0, seed=2)
    result = scan(events, gtis, (1 / 2,))
    scale = result["scales"]["1/2"]
    assert scale["classification"] == "resolved"
    assert scale["n_candidates"] >= 1
    cand = scale["candidates"][0]
    assert cand["mode"] == "lorentzian_fit"
    assert abs(cand["frequency_hz"] - 842.0) < 6.0
    assert cand["delta_bic"] > 20.0
    assert 0.5 * 0.15 < cand["rms_fraction"] < 2.0 * 0.15
    assert cand["width_constrained"] is True


def test_unresolved_excess_detected_in_the_right_bin():
    events, gtis = make_qpo_events(f0=800.0, q=20.0, rms=0.30,
                                   rate=2000.0, duration=200.0, seed=5)
    result = scan(events, gtis, (1 / 128,))
    scale = result["scales"]["1/128"]
    assert scale["classification"] == "unresolved"
    assert scale["mode"] == "bin_excess"
    assert scale["n_candidates"] == 1
    cand = scale["candidates"][0]
    assert cand["mode"] == "bin_excess"
    # frequency uncertainty of an unresolved search is +-1/T
    assert abs(cand["frequency_hz"] - 800.0) <= 1.0 / (1 / 128)
    assert cand["sigma_trials"] >= 4.0
    assert cand["delta_bic"] is None


def test_strong_line_key_above_the_sqrt_t_scaling():
    """S/N must fall with T below 1/64 s: a line detected at 1/64 s may be lost
    at 1/1024 s for the same data (here a 4 % rms line at 2000 c/s)."""
    events, gtis = make_qpo_events(f0=800.0, q=20.0, rms=0.04,
                                   rate=2000.0, duration=400.0, seed=6)
    result = scan(events, gtis, (1 / 128, 1 / 1024))
    lo = result["scales"]["1/128"]["candidates"]
    hi = result["scales"]["1/1024"]["candidates"]
    # The 1/1024 s search cannot be more sensitive than the 1/128 s one.
    assert len(hi) <= len(lo)


def test_noise_only_returns_no_candidates():
    rng = np.random.default_rng(12345)
    rate, duration = 2000.0, 200.0
    events = np.sort(rng.uniform(0.0, duration, rng.poisson(rate * duration)))
    gtis = [(0.0, duration)]
    result = scan(events, gtis, (1 / 2, 1 / 8, 1 / 32, 1 / 128))
    assert all_candidates(result) == [], all_candidates(result)


def test_short_observation_skips_scale_gracefully():
    events, gtis = make_qpo_events(f0=842.0, rms=0.1, rate=500.0,
                                   duration=0.5, seed=8)
    result = scan(events, gtis, (1 / 2,))
    scale = result["scales"]["1/2"]
    assert "skipped" in scale or scale["n_candidates"] == 0
