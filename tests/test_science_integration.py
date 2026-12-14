"""Fast synthetic science-path integration test (no Docker, no network).

Exercises the path the XRONOS survey and vetting use end to end on a tiny
synthetic dataset:

1. RXTE-like PCA events + GTIs written as FITS -> ``Tools.events.read_events``;
2. GTI-aware event binning -> light-curve FITS -> ``Tools.common.read_lightcurve``;
3. fractional-rms PDS -> shared bent-null + Lorentzian fit -> ``qpo_summary``
   detection with the one-sided significance convention;
4. the pre-registered two-band energy-coherence vetting rule;
5. empirical per-unit FAP, per-source trials and Gaussian-tail arithmetic.

It is deliberately small (a few hundred kB of arrays, <5 s) so push CI can run
the science path without building any container image.
"""
from __future__ import annotations

import numpy as np
import pytest
from astropy.io import fits

from Tools.common import read_lightcurve
from Tools.events import read_events
from pipeline import statistics
from pipeline import xronos_band_vet as band_vet
from pipeline import xronos_survey as survey
from pipeline.xronos_null_calibration import (
    gaussian_p,
    n_independent_frequencies,
    trials_probability,
)
from pipeline.xronos_survey_null import unit_fap


def _write_pca_events(path, t, pha, gti):
    events = fits.BinTableHDU.from_columns([
        fits.Column(name="TIME", format="D", array=np.asarray(t, float)),
        fits.Column(name="PHA", format="J", array=np.asarray(pha, dtype=np.int32)),
        fits.Column(name="PCUID", format="J", array=np.zeros(len(t), dtype=np.int32)),
    ], name="XTE_SE")
    gt = fits.BinTableHDU.from_columns([
        fits.Column(name="START", format="D", array=[a for a, _ in gti]),
        fits.Column(name="STOP", format="D", array=[b for _, b in gti]),
    ], name="GTI")
    primary = fits.PrimaryHDU()
    primary.header["TELESCOP"] = "XTE"
    primary.header["INSTRUME"] = "PCA"
    fits.HDUList([primary, events, gt]).writeto(path, overwrite=True)


def test_pca_events_to_gti_binned_lightcurve_roundtrip(tmp_path):
    rng = np.random.default_rng(7)
    t = np.sort(rng.uniform(0.0, 64.0, 8000))
    pha = rng.integers(0, 36, t.size)
    gti = [(0.0, 32.0), (33.0, 64.0)]
    path = tmp_path / "evt.fits"
    _write_pca_events(path, t, pha, gti)

    ev = read_events(path, barycenter=False, event_bit=0)
    assert ev.time.size == t.size
    gtis = survey._merge_gtis(ev.gtis)
    assert gtis == [(0.0, 32.0), (33.0, 64.0)]

    times = np.asarray(ev.time, float)
    times = times[survey._in_gtis(times, gtis)]
    dt = 1.0 / 256.0
    lc = survey._bin_lightcurve(times, gtis, dt, "drop")
    out = tmp_path / "lightcurve.fits"
    survey._write_lc(out, lc, gtis, {"mission": "XTE", "instrument": "PCA", "n_pcu": 1}, dt)

    back = read_lightcurve(out)
    assert back.time.size == lc["n_bins"]
    assert back.time.size == int(np.count_nonzero(
        survey._in_gtis(np.arange(0.0, 64.0, dt) + 0.5 * dt, gtis)))
    assert back.rate.sum() * dt == pytest.approx(lc["total_counts"], rel=1e-5)
    assert back.meta["n_pcu"] == 1


def test_synthetic_qpo_pds_fit_is_detected_with_one_sided_sigma():
    rng = np.random.default_rng(11)
    dt = 1.0 / 256.0
    duration = 512.0
    n = int(round(duration / dt))
    t = np.arange(n) * dt
    f0, q, rms, mean_rate = 100.0, 20.0, 0.07, 800.0
    phase = rng.uniform(0.0, 2.0 * np.pi)
    modulation = 1.0 + rms * np.sqrt(2.0) * np.cos(2.0 * np.pi * f0 * t + phase)
    counts = rng.poisson(np.clip(mean_rate * modulation * dt, 0.0, None)).astype(float)

    freq, power, m, mean = statistics.averaged_fractional_pds(counts, dt, 16)
    floor = statistics.poisson_floor(m, mean)
    null_fit, qpo_fit, _family = statistics.fit_qpo_psd(freq, power, m=m, floor=floor)
    summary = statistics.qpo_summary_from_fits(null_fit, qpo_fit)

    assert summary["detected"] is True
    assert abs(summary["frequency_hz"] - f0) < 2.0
    assert summary["significance_sigma"] >= 3.0
    k_extra = qpo_fit.n_params - null_fit.n_params
    expected = statistics.sigma_from_p(
        statistics.lrt_p_value(summary["delta_loglike"], k_extra))
    assert summary["significance_sigma"] == pytest.approx(expected, rel=1e-9)
    assert summary["significance_method"].startswith("one-sided Gaussian-equivalent")


def test_band_vetting_rule_keeps_consistent_bands_and_fails_closed():
    def band(freq, err, detected=True):
        return {"detected": detected, "frequency_hz": freq,
                "frequency_err_hz": err, "delta_bic": 50.0 if detected else -20.0}

    row = {
        "survey_frequency_hz": 800.0,
        "bands": {
            "0-8": band(800.0, 0.4),
            "8-18": band(800.5, 0.5),
            "18-36": band(900.0, 1.0, detected=False),
            "0-36": band(800.2, 0.3),
        },
    }
    kept = band_vet.apply_criterion(row)
    assert kept["verdict"] == "keep-provisional"
    assert kept["n_detected_bands"] == 2
    inv_f0, inv_err = band_vet.inverse_variance_frequency(
        [row["bands"]["0-8"], row["bands"]["8-18"]])
    assert 800.0 < inv_f0 < 800.5
    assert 0.0 < inv_err < 0.4
    # The overlapping 0-36 joint fit must not be counted a second time.
    only_joint = band_vet.inverse_variance_frequency([row["bands"]["0-36"]])
    assert only_joint[0] == pytest.approx(800.2)

    # A detected band without a finite f0 error fails closed (demote).
    bad = dict(row)
    bad["bands"] = {**row["bands"],
                    "8-18": {"detected": True, "frequency_hz": 800.5,
                             "frequency_err_hz": None, "delta_bic": 50.0}}
    demoted = band_vet.apply_criterion(bad)
    assert demoted["verdict"] == "demote"
    assert demoted["detected_bands_missing_error"] == ["8-18"]


def test_empirical_fap_trials_and_gaussian_tail_arithmetic():
    values = [12.0, 11.0] + [0.0] * 2268
    fap = unit_fap(values, threshold=10.0, n_target=2278)
    assert fap["n_units"] == 2270
    assert fap["n_false_positives"] == 2
    assert fap["fap_per_unit"] == pytest.approx(2.0 / 2270)
    assert fap["expected_fp_in_target_units_point"] == pytest.approx(2278 * 2.0 / 2270)
    assert fap["wilson95_low"] < fap["fap_per_unit"] < fap["wilson95_high"]

    assert n_independent_frequencies("AQLX1") == 8000
    assert n_independent_frequencies("4U1608") == 6400
    assert n_independent_frequencies("4U1728") == 4800
    assert gaussian_p(0.0) == pytest.approx(0.5)
    assert gaussian_p(3.0) == pytest.approx(1.349898e-3, rel=1e-5)
    p_trials = trials_probability(1.0e-8, 7_520_000)
    assert 0.0 < p_trials < 1.0
