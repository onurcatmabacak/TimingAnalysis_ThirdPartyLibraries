"""Regression tests for the paper-style shift-and-add (U39).

The old code moved a line at f0 to ``2*f0 - ref`` (627 Hz for the 4U 1728-34
720.7 Hz segment with ref 814.2) and weighted the last segment at 50 %.
"""
import numpy as np

from pipeline.paper_pipeline import (_align, _merge_gtis, _shiftable, _sigma_f,
                                     _stack, _stack_power)


def _row(f0s, rms=0.05, q=20.0, freq=None, sigma=1.0):
    if freq is None:
        freq = np.arange(600.0, 1000.0, 0.5)
    power = np.full(freq.size, 1e-4)
    comps = []
    for f0 in f0s:
        hwhm = f0 / (2.0 * q)
        power = power + rms**2 / (np.pi * hwhm) / (1.0 + ((freq - f0) / hwhm) ** 2)
        comps.append({"frequency_hz": float(f0), "quality_factor": float(q),
                      "rms_fraction": float(rms), "fwhm_hz": float(2 * hwhm),
                      "sigma_f_hz": float(sigma)})
    return {"freq": freq, "power": power, "components": comps,
            "delta_bic": 50.0, "ncomp": len(comps),
            "measurable": bool(sigma <= 0.25 * comps[0]["fwhm_hz"])}


def test_align_moves_line_to_reference_not_mirror():
    freq = np.arange(600.0, 1000.0, 0.5)
    row = _row([720.65625], freq=freq)
    out = _align(row["power"], 720.65625, 814.166, 0.5)
    peak = float(freq[int(np.argmax(out))])
    assert abs(peak - 814.166) <= 0.5
    # The old sign produced 2*720.65625 - 814.166 = 627.14 Hz.
    assert abs(peak - 627.14) > 50.0


def test_stack_power_aligns_equal_weight():
    freq = np.arange(600.0, 1000.0, 0.5)
    f0s = [720.656, 791.5, 800.3, 813.2, 815.1, 829.1, 834.7, 839.7, 864.0]
    rows = [_row([f0], freq=freq) for f0 in f0s]
    f, acc, n = _stack_power(rows, 814.166)
    assert n == len(rows)
    assert acc is not None and np.isfinite(acc).all()
    assert abs(float(f[int(np.argmax(acc))]) - 814.166) <= 1.0


def test_stack_fit_returns_one_component():
    freq = np.arange(700.0, 900.0, 2.0)
    rows = [_row([842.0], freq=freq, q=20.0) for _ in range(5)]
    out = _stack(rows, 842.0, 1, 750.0, 900.0)
    assert out is not None
    assert len(out["components"]) == 1
    assert abs(out["components"][0]["frequency_hz"] - 842.0) <= 8.0


def test_gate_rejects_unmeasured_centroid():
    freq = np.arange(600.0, 1000.0, 0.5)
    good = _row([842.0], freq=freq, sigma=1.0)    # FWHM 42 Hz, 0.25*FWHM = 10.5
    bad = _row([842.0], freq=freq, sigma=20.0)    # centroid unmeasured
    assert len(_shiftable([good])) == 1
    assert _shiftable([bad]) == []


def test_twin_lorentzian_stage_runs():
    freq = np.arange(700.0, 1000.0, 2.0)
    rows = [_row([842.0, 900.0], rms=0.05, q=30.0, freq=freq) for _ in range(5)]
    out = _stack(rows, 842.0, 2, 750.0, 980.0)
    assert out is not None
    assert len(out["components"]) == 2
    got = sorted(c["frequency_hz"] for c in out["components"])
    assert abs(got[0] - 842.0) < 12.0
    assert abs(got[1] - 900.0) < 12.0


def test_merge_gtis_unions_overlaps():
    assert _merge_gtis([(10, 20), (15, 25), (30, 40)]) == [(10, 25), (30, 40)]
    assert _merge_gtis([]) == []


def test_sigma_f_rejects_flat_and_negative_hessian():
    x = np.array([1.0, 2.0])
    assert np.all(~np.isfinite(_sigma_f(lambda p: 0.0, x)))
    assert np.all(~np.isfinite(_sigma_f(lambda p: -np.sum(p ** 2), x)))
    s = _sigma_f(lambda p: np.sum(p ** 2), x)
    assert np.allclose(s, 1.0 / np.sqrt(2.0), rtol=2e-2)
