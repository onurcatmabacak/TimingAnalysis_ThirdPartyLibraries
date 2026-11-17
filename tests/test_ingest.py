import numpy as np
from astropy.table import Table

from pipeline import ingest


def _write_lightcurve(path, n=2000, dt=0.1):
    rng = np.random.default_rng(0)
    table = Table()
    table["TIME"] = np.arange(n) * dt
    table["RATE"] = rng.poisson(100, n).astype(float)
    table["ERROR"] = np.sqrt(table["RATE"] * dt) / dt
    table.write(path)


def test_ingest_lightcurve(tmp_path):
    p = tmp_path / "lc.fits"
    _write_lightcurve(p)
    lc = ingest.ingest(p, {"kind": "lightcurve"}, {"key": "T", "warnings": []})
    assert lc.time[0] == 0
    assert lc.time.size == 2000
    assert np.all(np.diff(lc.time) > 0)
    assert lc.rate.mean() > 0
    assert lc.counts is not None


def test_ingest_events_with_gti(tmp_path):
    from astropy.io import fits

    rng = np.random.default_rng(1)
    n = 5000
    time = np.sort(rng.uniform(0, 100, n))
    energy = rng.uniform(0.2, 12.0, n)
    ev = fits.BinTableHDU.from_columns([
        fits.Column(name="TIME", format="D", array=time),
        fits.Column(name="ENERGY", format="E", array=energy),
    ], name="EVENTS")
    gti = fits.BinTableHDU.from_columns([
        fits.Column(name="START", format="D", array=[0.0, 50.0]),
        fits.Column(name="STOP", format="D", array=[40.0, 100.0]),
    ], name="GTI")
    hdul = fits.HDUList([fits.PrimaryHDU(), ev, gti])
    p = tmp_path / "evt.fits"
    hdul.writeto(p)

    lc = ingest.ingest(p, {"kind": "events", "energy_min_kev": 0.5,
                           "energy_max_kev": 10.0, "bin_time_s": 1.0},
                       {"key": "T", "warnings": []})
    assert lc.time.size > 50
    assert lc.rate.max() > 0
    assert lc.meta["n_gti"] == 2
    assert lc.meta["energy_range_kev"] == [0.5, 10.0]


def test_inspect_reports_kind(tmp_path):
    p = tmp_path / "lc.fits"
    _write_lightcurve(p)
    info = ingest.inspect(p)
    assert info["kind"] == "lightcurve"
    assert info["hdus"]
