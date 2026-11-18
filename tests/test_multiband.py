import numpy as np

from Tools.multiband_timing.run import _contiguous_runs, _segmented_csd


def _gapped_series(n_chunks=6, n=512, gap=200, f0=0.01, shared=True, seed=3):
    rng = np.random.default_rng(seed)
    xs, ys, grid = [], [], []
    t0 = 0.0
    for _ in range(n_chunks):
        t = t0 + np.arange(n)
        common = np.sin(2 * np.pi * f0 * t)
        x = common + rng.normal(0, 0.5, n)
        y = (0.8 * common if shared else 0.0) + rng.normal(0, 0.5, n)
        grid.append(t)
        xs.append(x)
        ys.append(y)
        t0 = t[-1] + gap
    return np.concatenate(grid), np.concatenate(xs), np.concatenate(ys)


def test_contiguous_runs_split_real_gaps():
    grid = np.concatenate([np.arange(0, 100), np.arange(150, 250)])
    runs = _contiguous_runs(grid, 1.0)
    assert len(runs) == 2
    assert runs[0].size == 100 and runs[1].size == 100


def test_segmented_csd_recovers_a_shared_signal():
    grid, x, y = _gapped_series(shared=True)
    runs = _contiguous_runs(grid, 1.0)
    f, coh, phase, nseg = _segmented_csd(x, y, runs, 256)
    assert nseg == 12
    i = int(np.argmax(coh[1:]) + 1)
    assert abs(f[i] - 0.01) < 0.005
    assert coh[i] > 0.5


def test_segmented_csd_null_stays_low():
    grid, x, y = _gapped_series(shared=False)
    runs = _contiguous_runs(grid, 1.0)
    _, coh, _, nseg = _segmented_csd(x, y, runs, 256)
    assert nseg == 12
    assert coh.max() < 0.5
