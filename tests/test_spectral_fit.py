import numpy as np
import pytest

from pipeline import statistics
from Tools.spectral_fit.fit import fit_phase_curve, fit_spectrum
from Tools.spectral_fit.response import (read_arf, read_pha, read_rmf,
                                         write_diagonal_response)
from Tools.phase_resolved.run import phase_bin_exposure


def _fake_pha(path, counts, exposure=100.0):
    from astropy.io import fits
    channels = np.arange(1, len(counts) + 1)
    pha = fits.BinTableHDU.from_columns([
        fits.Column(name="CHANNEL", format="J", array=channels.astype(np.int32)),
        fits.Column(name="COUNTS", format="J", array=counts.astype(np.int32)),
        fits.Column(name="STAT_ERR", format="E", array=np.sqrt(np.maximum(counts, 0))),
        fits.Column(name="EXPOSURE", format="E", array=np.full(len(counts), exposure)),
    ], name="SPECTRUM")
    pha.header["EXPOSURE"] = exposure
    pha.header["DETCHANS"] = len(counts)
    fits.HDUList([fits.PrimaryHDU(), pha]).writeto(path, overwrite=True)


def test_diagonal_response_round_trips(tmp_path):
    rmf, arf = write_diagonal_response(tmp_path / "ideal", nchan=128, area_cm2=500.0)
    matrix, lo, hi, emin, emax = read_rmf(rmf)
    assert matrix.shape == (128, 128)
    assert np.allclose(matrix, np.eye(128))
    assert np.allclose(lo, emin) and np.allclose(hi, emax)
    alo, ahi, area = read_arf(arf)
    assert alo.size == 128 and np.all(area >= 0)
    assert area.max() <= 500.0 + 1e-6


def test_forward_fit_recovers_a_power_law(tmp_path):
    rmf, arf = write_diagonal_response(tmp_path / "ideal", nchan=200, area_cm2=1000.0)
    matrix, lo, hi, _, _ = read_rmf(rmf)
    _, _, area = read_arf(arf)
    gamma_true, norm_true = 1.7, 0.02
    energy = 0.5 * (lo + hi)
    flux = norm_true * energy ** (-gamma_true)
    exposure = 500.0
    model = exposure * matrix @ (area * flux * (hi - lo))
    rng = np.random.default_rng(3)
    counts = rng.poisson(np.maximum(model, 0.0))
    # Channel 1..n correspond to energy index 0..n-1 in this ideal response.
    out = fit_spectrum(counts, exposure=exposure, matrix=matrix, arf=area,
                       energ_lo=lo, energ_hi=hi, ebreak=5.0, seed=5)
    assert out["converged"]
    assert abs(out["params"]["gamma_soft"] - gamma_true) < 0.15
    assert abs(out["params"]["log_a_soft"] - np.log10(norm_true)) < 0.1


def test_phase_curve_recovers_amplitude_and_phase():
    phase = (np.arange(8) + 0.5) / 8
    amplitude, offset = 0.4, 2.0
    values = offset + amplitude * np.cos(2 * np.pi * phase - 0.5)
    errors = np.full(8, 0.01)
    out = fit_phase_curve(phase, values, errors)
    assert abs(out["amplitude"] - amplitude) < 1e-6
    assert abs(out["phase_rad"] + 0.5) < 1e-6  # phase_rad = -peak_phase
    assert out["significance_sigma"] > 3
    # One-sided convention: sigma = norm.isf(p), not norm.isf(p / 2).
    assert out["significance_sigma"] == pytest.approx(
        statistics.sigma_from_p(out["p_constant"]), rel=1e-12)
    assert out["significance_sigma"] < statistics.stats.norm.isf(out["p_constant"] / 2.0)


def test_phase_bin_exposure_handles_a_gap():
    period = 2.0
    gtis = [(0.0, 4.0), (6.0, 10.0)]  # 8 s of exposure, not 10
    exp = phase_bin_exposure(gtis, 1.0 / period, 4, 0.0)
    assert np.isclose(exp.sum(), 8.0)
    # Both GTIs cover the same phase pattern, so the four bins are equal.
    assert np.allclose(exp, 2.0)
