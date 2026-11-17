import numpy as np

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
