import numpy as np
import pytest
from astropy.io import fits

from pipeline import ingest, missions


def _pi_event_file(tmp_path, pi_values):
    ev = fits.BinTableHDU.from_columns([
        fits.Column(name="TIME", format="D", array=np.linspace(0, 100, len(pi_values))),
        fits.Column(name="PI", format="J", array=np.asarray(pi_values, dtype=np.int32)),
    ], name="EVENTS")
    gti = fits.BinTableHDU.from_columns([
        fits.Column(name="START", format="D", array=[0.0]),
        fits.Column(name="STOP", format="D", array=[100.0]),
    ], name="GTI")
    p = tmp_path / "pi_evt.fits"
    fits.HDUList([fits.PrimaryHDU(), ev, gti]).writeto(p)
    return p


def test_pi_scale_nicer_selects_energy_band(tmp_path):
    # PI 50..1000 at 0.01 keV/channel -> 0.5..10 keV
    vals = np.array([10, 50, 200, 500, 999, 1000, 2000])
    p = _pi_event_file(tmp_path, np.tile(vals, 8))
    lc = ingest.ingest(p, {"kind": "events", "mission": "nicer",
                           "energy_min_kev": 0.5, "energy_max_kev": 10.0},
                       {"key": "T", "warnings": []})
    assert lc.meta["pi_calibration"].startswith("mission:nicer")
    assert lc.meta["pi_scale_kev"] == 0.01
    assert lc.meta["energy_range_kev"] == [0.5, 10.0]
    # 4 events survive (50, 200, 999, 1000); the light curve has bins with counts.
    assert np.sum(lc.counts) > 0


def test_pi_without_scale_raises(tmp_path):
    p = _pi_event_file(tmp_path, np.tile(np.array([100, 200, 300, 400, 500, 600]), 8))
    with pytest.raises(ValueError, match="PI column without EBOUNDS"):
        ingest.ingest(p, {"kind": "events"}, {"key": "T", "warnings": []})


def test_pi_with_explicit_scale(tmp_path):
    p = _pi_event_file(tmp_path, np.tile(np.array([100, 200, 300, 400, 500, 600]), 8))
    lc = ingest.ingest(p, {"kind": "events", "pi_scale_kev": 0.01,
                           "energy_min_kev": 1.0, "energy_max_kev": 5.0},
                       {"key": "T", "warnings": []})
    assert lc.meta["pi_calibration"].startswith("manifest")


def test_unknown_mission_scale_is_none():
    assert missions.pi_scale_kev("rxte") is None
    assert missions.pi_scale_kev("nicer") == 0.01
