"""Unit tests for the XRONOS ``powspec`` adapter (no Docker required).

The tests exercise the two pieces that carry the scientific risk:

1. reading and interval-averaging a XRONOS ``powspec`` RESULTS FITS file;
2. the normalisation conversion (XRONOS ``normalization=2`` is fractional rms;
   the Leahy-style branch is converted with the mean count rate);
3. the shared fit applied to a synthetic averaged PDS with a known Lorentzian.

The powspec subprocess itself is the part that needs the HEASoft image and is
covered by the end-to-end container run in the task report.
"""
from __future__ import annotations

import numpy as np
import pytest
from astropy.io import fits

from Tools import common
from Tools.xronos_pds import run as xr
from pipeline import statistics


def _write_results(path, freq, frame_powers, rates, creator="powspec 1.0 (xronos6.0)"):
    """Write a synthetic XRONOS powspec output: one RESULTS HDU per frame."""
    hdus = [fits.PrimaryHDU()]
    for powers, rate in zip(frame_powers, rates):
        powers = np.asarray(powers, dtype=np.float32)
        frame_freq = np.asarray(freq, float)[:powers.size]
        cols = [
            fits.Column(name="FREQUENCY", format="D", array=frame_freq),
            fits.Column(name="XAX_E", format="D", array=np.full(frame_freq.size, 0.5 * (freq[1] - freq[0]))),
            fits.Column(name="POWER", format="E", array=powers),
            fits.Column(name="ERROR", format="E", array=np.sqrt(powers)),
            fits.Column(name="NUM_POINT", format="E", array=np.ones(powers.size, dtype=np.float32)),
        ]
        hdu = fits.BinTableHDU.from_columns(cols, name="RESULTS")
        hdu.header["CREATOR"] = creator
        hdu.header["AVRGE_1"] = float(rate)
        hdus.append(hdu)
    fits.HDUList(hdus).writeto(path, overwrite=True)
    return path


def _synthetic_psd(f0=30.0, rms=0.05, q=50.0, m=64, mean_rate=1000.0, n=4096, df=0.25, seed=7):
    """Gamma-sampled averaged fractional-rms PDS with a bent null + Lorentzian."""
    rng = np.random.default_rng(seed)
    freq = (np.arange(n) + 1.0) * df
    floor = 2.0 / mean_rate
    fref = float(freq[0])
    null = floor + 0.002 * (freq / fref) ** -1.0
    hwhm = f0 / (2.0 * q)
    peak = rms ** 2 / (np.pi * hwhm)
    model = null + peak / (1.0 + ((freq - f0) / hwhm) ** 2)
    power = rng.gamma(shape=m, scale=model / m)
    return freq, power, m, mean_rate, floor


def _synthetic_fine_psd(seed=0, m=14, mean_rate=1767.0):
    """Gamma-noised fractional-rms PDS at df = 1/256 Hz with a broad Q~60 line.

    At this resolution a Q~60 line at 840 Hz (FWHM ~14 Hz = ~3600 bins) adds
    only ~8% to the continuum in any single bin, i.e. far below the per-bin
    Gamma noise for m=14; this is the real 256 s XRONOS case that the historical
    residual-bin seeding cannot detect (dBIC -33.7 on 20083-01-04-00).
    """
    rng = np.random.default_rng(seed)
    df = 1.0 / 256.0
    freq = 700.0 + (np.arange(int(round(300.0 / df))) + 0.5) * df
    floor = 2.0 / mean_rate
    fref = float(freq[0])
    null = floor + 2.0e-5 * (freq / fref) ** -1.2
    f0, q, rms = 840.0, 60.0, 0.046
    hwhm = f0 / (2.0 * q)
    model = null + (rms ** 2 / (np.pi * hwhm)) / (1.0 + ((freq - f0) / hwhm) ** 2)
    power = rng.gamma(shape=m, scale=model / m)
    return freq, power, m, mean_rate, floor


# --------------------------------------------------------------- parsing
def test_read_results_averages_frames(tmp_path):
    freq = np.arange(1, 33) * 0.25
    frames = [np.full(freq.size, v) for v in (1.0, 2.0, 3.0, 6.0)]
    path = _write_results(tmp_path / "powspec.fits", freq, frames, rates=[100.0, 110.0, 90.0, 120.0])

    got_freq, power, meta = xr.read_results(path)
    assert np.allclose(got_freq, freq)
    assert np.allclose(power, [3.0] * freq.size)  # interval average
    assert meta["n_frames"] == 4
    assert meta["mean_rate"] == pytest.approx(105.0)
    assert meta["creator"].startswith("powspec")
    assert meta["xronos_version"] == "6.0"


def test_read_results_trims_short_partial_frame(tmp_path):
    freq = np.arange(1, 33) * 0.25
    full = np.full(freq.size, 2.0)
    short = np.full(freq.size - 4, 4.0)  # a final partial interval
    path = _write_results(tmp_path / "powspec.fits", freq, [full, short], rates=[100.0, 100.0])

    got_freq, power, meta = xr.read_results(path)
    assert got_freq.size == freq.size - 4
    assert np.allclose(power, 3.0)
    assert meta["n_frames"] == 2


def test_read_results_rejects_non_powspec_file(tmp_path):
    path = tmp_path / "not_powspec.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(
        [fits.Column(name="TIME", format="D", array=np.arange(10.0))], name="RATE")]).writeto(path)
    with pytest.raises(ValueError, match="RESULTS"):
        xr.read_results(path)


# --------------------------------------------------------- normalisation
def test_fractional_normalisation_is_identity():
    warnings = []
    raw = np.array([1.0, 2.0, 3.0])
    flag, label = xr.normalization_flag({"norm": "frac"})
    assert flag == "2"
    assert label.startswith("fractional")
    assert np.array_equal(xr.normalise_power(raw, 1000.0, label, warnings), raw)
    assert warnings == []


def test_leahy_normalisation_divides_by_mean_rate():
    warnings = []
    flag, label = xr.normalization_flag({"norm": "leahy"})
    assert flag == "1"
    converted = xr.normalise_power(np.array([2.0, 4.0]), 1000.0, label, warnings)
    assert np.allclose(converted, [2.0e-3, 4.0e-3])
    assert warnings and "ERROR column" in warnings[0]


def test_normalization_flag_rejects_unknown_value():
    with pytest.raises(ValueError, match="unsupported norm"):
        xr.normalization_flag({"norm": "whitened"})


# -------------------------------------------------------------- planning
def test_choose_nbint_uses_config_and_requires_power_of_two():
    assert xr.choose_nbint(10_000, {"nbint": 2048}) == 2048
    with pytest.raises(ValueError, match="power of two"):
        xr.choose_nbint(10_000, {"nbint": 3000})
    # n_segments fallback should never exceed the data or fall below 32
    nbint = xr.choose_nbint(10_000, {"n_segments": 16})
    assert nbint >= 32 and nbint & (nbint - 1) == 0
    assert xr.choose_nbint(100, {"n_segments": 16}) == 32


# --------------------------------------------------------- light curve IO
def test_write_xronos_lc_column_contract(tmp_path):
    n, dt = 256, 0.5
    t = np.arange(n) * dt
    rate = np.full(n, 100.0)
    lc = common.LightCurve(t, rate, None, meta={"dt_median_s": dt}, source_key="T")
    path = xr.write_xronos_lc(lc, tmp_path / "lc.fits")

    with fits.open(path) as hdul:
        names = list(hdul[1].data.names)
        assert names[:3] == ["TIME", "RATE", "ERROR"]   # XRONOS selects the first three
        assert hdul[1].header["TIMEDEL"] == pytest.approx(dt)
        assert hdul[1].header["TUNIT1"] == "s"
        assert np.allclose(hdul[1].data["TIME"], t)
        assert np.allclose(hdul[1].data["ERROR"], np.sqrt(100.0 * dt) / dt, rtol=1e-3)


# ------------------------------------------------------------------- fit
def test_analyse_pds_recovers_injected_lorentzian():
    freq, power, m, mean_rate, floor = _synthetic_psd()
    warnings = []
    fit = xr.analyse_pds(freq, power, m=m, mean_rate=mean_rate,
                         f_min=float(freq[0]), f_max=float(freq[-1]),
                         cfg={"null_model": "auto", "n_starts": 4, "n_candidates": 5},
                         warnings=warnings)
    summary = fit["summary"]
    assert fit["floor"] == pytest.approx(floor)
    assert summary["frequency_hz"] == pytest.approx(30.0, abs=0.5)
    assert summary["detected"] is True
    assert summary["delta_bic"] > 0
    assert 0.01 < summary["rms_fraction"] < 0.10
    # The frozen null must be evaluated on the same grid as the data.
    assert fit["null_curve"].shape == fit["freq"].shape
    assert np.all(np.isfinite(fit["model_curve"]))


def test_analyse_pds_fine_df_broad_line_needs_multiscale_seeds():
    """df = 1/256 Hz: the historical seeds fail, the broad_excess seeds recover it."""
    freq, power, m, mean_rate, floor = _synthetic_fine_psd()
    null_fit, qpo_fit, _ = statistics.fit_qpo_psd(
        freq, power, m=m, null="auto", n_starts=4, floor=floor, qpo_seeds=None)
    old = statistics.qpo_summary_from_fits(null_fit, qpo_fit)
    assert old["detected"] is False
    assert old["delta_bic"] < 0

    warnings: list[str] = []
    fit = xr.analyse_pds(freq, power, m=m, mean_rate=mean_rate,
                         f_min=700.0, f_max=1000.0,
                         cfg={"null_model": "auto", "n_starts": 4,
                              "n_candidates": 5}, warnings=warnings)
    summary = fit["summary"]
    assert summary["detected"] is True
    assert summary["delta_bic"] > 50.0
    assert abs(summary["frequency_hz"] - 840.0) < 3.0
    assert 0.02 < summary["rms_fraction"] < 0.08
    assert any("broad-line seeds" in w for w in warnings)


def test_analyse_pds_coarse_path_unchanged():
    """df >= 0.05 Hz must not receive broad-line seeds: bit-identical results."""
    freq, power, m, mean_rate, floor = _synthetic_psd()
    warnings: list[str] = []
    fit = xr.analyse_pds(freq, power, m=m, mean_rate=mean_rate,
                         f_min=float(freq[0]), f_max=float(freq[-1]),
                         cfg={"null_model": "auto", "n_starts": 4,
                              "n_candidates": 5}, warnings=warnings)
    null_fit, qpo_fit, _ = statistics.fit_qpo_psd(
        freq, power, m=m, null="auto", n_starts=4, floor=floor, qpo_seeds=None)
    direct = statistics.qpo_summary_from_fits(null_fit, qpo_fit)
    assert fit["summary"]["frequency_hz"] == direct["frequency_hz"]
    assert fit["summary"]["delta_bic"] == direct["delta_bic"]
    assert not any("broad-line seeds" in w for w in warnings)


def test_analyse_pds_rejects_impossible_band():
    freq, power, m, mean_rate, _ = _synthetic_psd()
    with pytest.raises(ValueError, match="PDS bins"):
        xr.analyse_pds(freq, power, m=m, mean_rate=mean_rate,
                       f_min=4000.0, f_max=5000.0, cfg={}, warnings=[])


def test_analyse_pds_dead_time_floor_uses_interval_rates():
    freq, power, m, mean_rate, _ = _synthetic_psd(mean_rate=3000.0)
    rates = [2800.0, 3000.0, 3200.0] * (m // 3) + [3000.0] * (m % 3)
    fit = xr.analyse_pds(
        freq, power, m=m, mean_rate=mean_rate,
        f_min=float(freq[0]), f_max=float(freq[-1]),
        cfg={"null_model": "powerlaw", "n_starts": 2, "n_candidates": 5},
        warnings=[], dead_time_s=10e-6, rate_samples=rates, n_pcu=5.0)
    expected = statistics.poisson_floor(m, mean_rate, dead_time_s=10e-6,
                                        rate_samples=rates, n_pcu=5.0)
    assert fit["floor"] == pytest.approx(expected, rel=1e-12)
    assert fit["dead_time_s"] == 10e-6
    assert fit["n_pcu"] == 5.0
    assert fit["floor_guard"]["warn"] is False
    # The dead-time floor is below the naive 2/mean_rate floor.
    assert fit["floor"] < statistics.poisson_floor(m, mean_rate)


def test_analyse_pds_guard_retries_with_uncorrected_floor(monkeypatch):
    freq, power, m, mean_rate, floor = _synthetic_psd(mean_rate=3000.0)
    # A deliberately bad floor (10% low) must trigger the guard and the retry.
    calls = []
    real_fit = statistics.fit_qpo_psd

    def recording_fit(freq_, power_, **kwargs):
        calls.append(kwargs.get("floor"))
        return real_fit(freq_, power_, **kwargs)

    monkeypatch.setattr(statistics, "fit_qpo_psd", recording_fit)
    warnings: list[str] = []
    fit = xr.analyse_pds(
        freq, power, m=m, mean_rate=mean_rate,
        f_min=float(freq[0]), f_max=float(freq[-1]),
        cfg={"null_model": "powerlaw", "n_starts": 2, "n_candidates": 5},
        warnings=warnings, dead_time_s=1e-3, rate_samples=[mean_rate] * m,
        n_pcu=5.0)
    assert fit["floor_guard"]["warn"] is True
    assert fit["floor_used"] == pytest.approx(statistics.poisson_floor(m, mean_rate))
    assert len(calls) == 2
    assert any("retried with uncorrected floor" in w for w in warnings)


def test_choose_nbint_floors_to_fit_short_light_curves():
    """A fixed nbint must not round up above the light curve: the five short
    4U 1728-34 256 s observations need the largest fitting power of two."""
    assert xr.choose_nbint(258_816, {"nbint": 524_288}) == 131_072
    assert xr.choose_nbint(229_327, {"nbint": 524_288}) == 131_072
    assert xr.choose_nbint(106_494, {"nbint": 524_288}) == 65_536
    for n in (64, 100, 1000, 258_816):
        assert xr.choose_nbint(n, {"nbint": 524_288}) <= n
