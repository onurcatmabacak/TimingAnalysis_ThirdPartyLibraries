"""Regression test for the U41 fractional-rms estimator.

The old multiscale fit summed (not averaged) during decimation, used the median
as continuum and integrated only +/-1 % of f0, so the quoted rms scaled with
the decimation factor.  The canonical value is now the fitted Lorentzian rms
(its analytic integral is rms**2).
"""
import numpy as np
import pytest

from pipeline.multiscale_survey import _local_fit
from pipeline.statistics import sigma_from_p


def test_local_fit_recovers_integrated_rms():
    freq = np.arange(750.0, 950.0, 0.5)
    floor, f0, q, rms = 2e-3, 842.0, 23.0, 0.05
    hwhm = f0 / (2.0 * q)
    power = floor + rms**2 / (np.pi * hwhm) / (1.0 + ((freq - f0) / hwhm) ** 2)
    out = _local_fit(freq, power, f0, 750.0, 950.0, 57)
    assert out is not None
    assert out["rms_method"] == "lorentzian_fit"
    assert abs(out["frequency_hz"] - f0) < 1.0
    assert abs(out["rms_fraction"] / rms - 1.0) < 0.15
    assert abs(out["fwhm_hz"] - 2.0 * hwhm) < 8.0  # Q is weakly constrained by the seed grid
    # The peak statistic uses the canonical one-sided conversion p = exp(-ratio).
    assert out["peak_sigma"] == pytest.approx(sigma_from_p(np.exp(-out["peak_over_median"])),
                                              rel=1e-12)
