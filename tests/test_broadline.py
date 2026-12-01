"""Tests for pipeline/broadline.py (fast synthetic PDS checks).

Synthetic periodograms are Gamma(m) draws from a constant + Lorentzian model,
using the same dt/segment as the archival kHz-QPO scan but a coarser frequency
grid (16384 bins over 600-1000 Hz) so each test is sub-second.
"""
import numpy as np

from pipeline.broadline import broad_excess, compare_seeds

FMIN, FMAX = 600.0, 1000.0
N_BINS = 16384
RATE_HZ = 1359.0          # 4U 1636-53 PCA rate of the 844 Hz window
F0 = 850.0


def synthetic(f0=F0, q=40.0, rms=0.10, *, n=N_BINS, m=1, seed=1234):
    """Gamma periodogram of a constant + Lorentzian model (fractional rms PDS)."""
    rng = np.random.default_rng(seed)
    df = (FMAX - FMIN) / n
    freq = FMIN + (np.arange(n) + 0.5) * df
    c0 = 2.0 / RATE_HZ
    h = f0 / (2.0 * q)
    model = c0 + (rms ** 2 / (np.pi * h)) / (1.0 + ((freq - f0) / h) ** 2)
    return freq, rng.gamma(m, model / m), m


def test_broad_line_missed_by_legacy_seed_is_recovered():
    """Q=25 broad line: the 3-bin peak seed misses it, the matched filter does not."""
    freq, power, m = synthetic(q=25.0, rms=0.15, seed=1234)
    res = compare_seeds(freq, power, m, FMIN, FMAX)
    assert res["old"]["delta_bic"] < 10.0          # legacy seed flat-lines
    assert not res["old"]["detected"]
    new = res["new"]
    assert new["detected"] and new["delta_bic"] >= 10.0
    assert abs(new["frequency_hz"] - F0) <= 2.0
    assert new["broad"]
    assert 0.5 * 0.15 <= new["rms_fraction"] <= 2.0 * 0.15
    assert res["old_missed_broad_line"]


def test_broad_line_q40_missed_by_legacy_seed_is_recovered():
    """A Q=40 broad line on another noise realisation is also recovered."""
    freq, power, m = synthetic(q=40.0, rms=0.15, seed=99)
    res = compare_seeds(freq, power, m, FMIN, FMAX)
    assert not res["old"]["detected"]
    new = res["new"]
    assert new["detected"] and new["delta_bic"] >= 10.0
    assert abs(new["frequency_hz"] - F0) <= 4.0
    assert new["broad"]
    assert res["old_missed_broad_line"]


def test_narrow_line_still_recovered():
    """Narrow QPO: the new seeding must not lose the legacy detection."""
    freq, power, m = synthetic(q=400.0, rms=0.10, seed=1234)
    res = compare_seeds(freq, power, m, FMIN, FMAX)
    new = res["new"]
    assert new["detected"]
    assert abs(new["frequency_hz"] - F0) <= 1.5
    assert new["quality_factor"] > 100.0           # genuinely narrow, not flagged broad
    assert new["rms_fraction"] > 0.05


def test_broad_excess_seeds_the_line():
    """broad_excess returns a broad candidate whose centroid/rms point at the line."""
    freq, power, m = synthetic(q=25.0, rms=0.15, seed=1234)
    be = broad_excess(freq, power, m, FMIN, FMAX)
    assert be["peak_snr"] >= 6.0
    best = be["seeds"][0]
    assert abs(best["frequency_hz"] - F0) <= 3.0
    assert 5.0 <= best["quality_factor"] <= 200.0
    assert 0.05 <= best["rms_fraction"] <= 0.30


def test_noise_only_returns_no_line():
    """On pure Poisson noise neither the legacy nor the new scan detects a line."""
    for seed in (1234, 7, 99):
        freq, power, m = synthetic(rms=0.0, seed=seed)
        res = compare_seeds(freq, power, m, FMIN, FMAX)
        assert res["new"]["delta_bic"] < 10.0
        assert not res["new"]["detected"]
        assert res["old"]["delta_bic"] < 10.0
        assert not res["old_missed_line"]


def test_mle_nll_matches_gamma_loglike_for_averaged_segments():
    """Delta-BIC is only valid if the MLE and null use the same Gamma nll."""
    import numpy as np

    from pipeline import statistics
    from pipeline.broadline import _fit_lorentzian, _model

    f = 100.0 + 0.1 * np.arange(1, 5001)
    true = (1.0, 250.0, 10.0, 0.1)
    power = _model(f, true, 1)
    res = _fit_lorentzian(f, power, 4, 200.0, 300.0, true)
    expected = -statistics.psd_loglike(power, _model(f, res.x, 1), 4)
    assert abs(float(res.fun) - expected) < 1e-6 * max(1.0, abs(expected))
