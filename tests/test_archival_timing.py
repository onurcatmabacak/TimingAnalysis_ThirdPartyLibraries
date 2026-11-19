import numpy as np

from Tools.archival_timing.run import _bin, _fit, _find_seeds, _pds, _select
from Tools.events import Events


def _events(f0, rms, duration=2000.0, rate=400.0, seed=3):
    rng = np.random.default_rng(seed)
    n_try = int(duration * rate * 1.6)
    t = np.sort(rng.uniform(0, duration, n_try))
    env = 1.0 + rms * np.sqrt(2.0) * np.cos(2 * np.pi * f0 * t)
    keep = rng.uniform(0, 1.5, n_try) < env
    t = t[keep]
    channel = rng.integers(0, 64, t.size).astype(float)
    return Events(time=t, energy=None, channel=channel,
                  gtis=[(0.0, duration)], meta={})


def _search(f0, rms):
    ev = _events(f0, rms)
    time = _select(ev, bands=[[0, 64]])
    t, counts, _ = _bin(time, ev.gtis, 1.0 / 4096.0)
    freq, power, m, _mr = _pds(counts, 1.0 / 4096.0, 256.0)
    fmin, fmax = 100.0, 1200.0
    seeds = _find_seeds(freq, power, fmin, fmax, 1)
    fit = _fit(freq, power, m, fmin, fmax, 1, seeds)
    return float(fit.x[1]), float(fit.x[3])


def test_khz_qpo_600hz_is_recovered():
    f, rms = _search(600.0, 0.10)
    assert abs(f - 600.0) < 2.0
    assert rms > 0.001


def test_khz_qpo_900hz_is_recovered():
    f, rms = _search(900.0, 0.12)
    assert abs(f - 900.0) < 2.0
    assert rms > 0.001
