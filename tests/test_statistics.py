import numpy as np
import pytest

from pipeline import simulate, statistics


def test_simulation_recovers_injected_rms():
    sim = simulate.simulate(duration=5000, dt=0.1, mean_rate=200, red_rms=0.0,
                            qpo_freq=2.0, qpo_rms=0.1, qpo_q=10, poisson=False, seed=1)
    rms = np.std(sim["rate"]) / np.mean(sim["rate"])
    assert abs(rms - 0.1) < 0.02


def test_pds_poisson_floor_and_peak():
    sim = simulate.simulate(duration=5000, dt=0.1, mean_rate=200, red_rms=0.0,
                            qpo_freq=2.0, qpo_rms=0.1, qpo_q=10, poisson=True, seed=2)
    counts = sim["counts"]
    freq, power, m, mean_rate = statistics.averaged_fractional_pds(counts, 0.1, 8)
    floor = statistics.poisson_floor(m, mean_rate)
    assert np.isfinite(power).all()
    assert abs(np.median(power) - floor) < 0.10 * floor
    band = np.abs(freq - 2.0) < 0.1
    assert band.any()
    assert power[band].max() > 5 * floor


def test_lorentzian_fit_recovers_frequency():
    rng = np.random.default_rng(3)
    freq = np.linspace(0.01, 5.0, 20000)
    floor = 0.02
    f0, q, rms = 1.5, 10.0, 0.15
    hwhm = f0 / (2 * q)
    model = floor + rms ** 2 / (np.pi * hwhm) * statistics.lorentzian(freq, f0, hwhm)
    power = rng.gamma(shape=8, scale=model / 8)
    null, qpo, family = statistics.fit_qpo_psd(freq, power, m=8, null="powerlaw", floor=floor)
    assert abs(qpo.params["f0"] - f0) < 0.05
    assert qpo.params["rms"] > 0.05
    summary = statistics.qpo_summary_from_fits(null, qpo)
    assert summary["delta_bic"] > 0
    assert summary["significance_sigma"] > 5


def test_weighted_mean():
    mu, err = statistics.weighted_mean([1.0, 2.0], [0.1, 0.1])
    assert abs(mu - 1.5) < 1e-9
    assert abs(err - 0.070710678) < 1e-6


# ------------------------------------------------- one-sided significance
def test_zero_improvement_gives_zero_one_sided_sigma():
    assert statistics.lrt_p_value(0.0, 3) == pytest.approx(0.5)
    assert statistics.significance_from_delta_loglike(0.0, 3) == pytest.approx(0.0, abs=1e-12)
    assert statistics.sigma_from_p(0.5) == pytest.approx(0.0, abs=1e-12)


def test_one_sided_sigma_calibration_points():
    # The old two-sided conversion gave norm.isf(p/2): p=0.5 -> 0.674 and a
    # nominal 3 sigma was 2.78 one-sided.  The convention is now sigma=norm.isf(p).
    assert statistics.sigma_from_p(0.05) == pytest.approx(1.6448536269514722, rel=1e-12)
    assert statistics.sigma_from_p(1.35e-3) == pytest.approx(3.0, abs=1e-3)
    assert statistics.sigma_from_p(1e-300) > 30.0
    assert np.isfinite(statistics.sigma_from_p(0.0))
    assert statistics.sigma_from_p(1.0) == 0.0
    assert statistics.is_detected(statistics.sigma_from_p(0.0), 100.0) is True


def test_one_sided_p_sigma_round_trip():
    for sigma in (0.0, 0.67448975, 1.6448536, 3.0, 5.0, 10.0):
        p = statistics.p_from_sigma(sigma)
        assert statistics.sigma_from_p(p) == pytest.approx(sigma, abs=1e-7)
    for p in (0.5, 0.05, 1.35e-3, 1e-10):
        sigma = statistics.sigma_from_p(p)
        assert statistics.p_from_sigma(sigma) == pytest.approx(p, rel=1e-7)
    assert statistics.fap_to_sigma(statistics.sigma_to_fap(3.0)) == pytest.approx(3.0, abs=1e-7)


def test_qpo_summary_zero_improvement_is_zero_sigma_and_not_detected():
    null = statistics.FitResult(
        params={"amp": 0.01, "alpha": 1.0}, errors={}, loglike=-100.0,
        n_params=2, n_bins=100, success=True)
    qpo = statistics.FitResult(
        params={"f0": 850.0, "q": 10.0, "rms": 0.0}, errors={}, loglike=-100.0,
        n_params=5, n_bins=100, success=True)
    summary = statistics.qpo_summary_from_fits(null, qpo)
    assert summary["delta_loglike"] == 0.0
    assert summary["significance_sigma"] == pytest.approx(0.0, abs=1e-12)
    assert summary["detected"] is False
    assert summary["significance_method"].startswith("one-sided Gaussian-equivalent")
    assert "boundary-corrected likelihood ratio (3 extra parameters)" != summary["significance_method"]
    assert summary["log10_fap"] == pytest.approx(np.log10(0.5))


def test_detection_rule_is_sigma_at_least_3_and_positive_dbic():
    assert statistics.is_detected(3.0, 0.1) is True
    assert statistics.is_detected(2.999, 100.0) is False
    assert statistics.is_detected(10.0, 0.0) is False
    assert statistics.is_detected(10.0, None) is False


def test_saturated_likelihood_ratio_is_finite_and_detected():
    null = statistics.FitResult(
        params={"amp": 0.01}, errors={}, loglike=0.0, n_params=2,
        n_bins=100, success=True)
    qpo = statistics.FitResult(
        params={"f0": 850.0, "q": 10.0, "rms": 0.1}, errors={}, loglike=1e6,
        n_params=5, n_bins=100, success=True)
    summary = statistics.qpo_summary_from_fits(null, qpo)
    assert summary["significance_sigma"] == pytest.approx(statistics.SIGMA_CAP)
    assert np.isfinite(summary["significance_sigma"])
    assert summary["detected"] is True


# ------------------------------------------------------- dead-time floor
def test_poisson_floor_legacy_default_is_unchanged():
    assert statistics.poisson_floor(1, 1000.0) == pytest.approx(2e-3, rel=1e-12)
    assert statistics.poisson_floor(8, 1000.0) == pytest.approx(2e-3, rel=1e-12)


def test_poisson_floor_dead_time_at_pca_rates():
    r = 3070.0
    floor = statistics.poisson_floor(1, r, dead_time_s=10e-6)
    assert floor == pytest.approx((2.0 / r) * (1.0 - 2.0 * r * 10e-6), rel=1e-12)
    # 2*r*tau = 6.14% at 3.07 kcts/s (the audit's 1.0-6.1% range).
    assert floor / statistics.poisson_floor(1, r) == pytest.approx(0.9386, abs=1e-12)


def test_poisson_floor_uses_the_per_pcu_dead_time_rate():
    # A summed stream of N equal PCUs is suppressed by 1 - 2*(R/N)*tau, not
    # 1 - 2*R*tau.  At 3.07 kcts/s total with 5 PCUs the suppression is 1.23%.
    r = 3070.0
    single = statistics.poisson_floor(1, r, dead_time_s=10e-6, n_pcu=1)
    five = statistics.poisson_floor(1, r, dead_time_s=10e-6, n_pcu=5)
    assert five == pytest.approx((2.0 / r) * (1.0 - 2.0 * (r / 5.0) * 10e-6), rel=1e-12)
    assert five / statistics.poisson_floor(1, r) == pytest.approx(0.98772, abs=1e-12)
    assert five > single
    # Per-PCU suppression range 0.2-1.2% at 0.5-3.07 kcts/s total (N=5).
    low = statistics.poisson_floor(1, 500.0, dead_time_s=10e-6, n_pcu=5)
    assert low / statistics.poisson_floor(1, 500.0) == pytest.approx(0.998, abs=1e-12)


def test_floor_guard_flags_a_floor_below_the_measured_white_level():
    # Gamma(m=8) mean is above its median; the high-frequency mean is the
    # white-level proxy used by the guard.
    rng = np.random.default_rng(1)
    floor = 1.25e-3
    power = rng.gamma(shape=8, scale=floor / 8, size=6400)
    ok = statistics.floor_guard(floor, np.linspace(600, 1000, power.size), power)
    assert ok["warn"] is False
    bad = statistics.floor_guard(0.90 * floor, np.linspace(600, 1000, power.size), power)
    assert bad["warn"] is True
    assert bad["warn_tail"] is True
    assert bad["floor_over_tail_mean"] < 0.98


def test_poisson_floor_uses_per_window_inverse_rates():
    rates = [500.0, 1000.0]
    expected = 2.0 * (0.5 * (1.0 / 500.0 + 1.0 / 1000.0))
    assert statistics.poisson_floor(2, 0.0, rate_samples=rates) == pytest.approx(expected)
    # 2/mean_rate would be 2/750, which is smaller than 2*<1/r>.
    assert statistics.poisson_floor(2, 750.0) == pytest.approx(2.0 / 750.0)
    assert expected > statistics.poisson_floor(2, 750.0)
    corrected = statistics.poisson_floor(2, 750.0, dead_time_s=10e-6, rate_samples=rates)
    assert corrected == pytest.approx(expected * (1.0 - 2.0 * 750.0 * 10e-6))


def test_poisson_floor_handles_invalid_rate_samples():
    # Non-positive/non-finite samples are ignored; an all-invalid sample falls
    # back to the scalar mean rate.
    assert statistics.poisson_floor(1, 1000.0, rate_samples=[1000.0, 0.0, np.nan]) \
        == pytest.approx(2e-3)
    assert statistics.poisson_floor(1, 1000.0, rate_samples=[0.0, -5.0]) \
        == pytest.approx(2e-3)
