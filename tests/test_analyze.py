from pathlib import Path

import numpy as np
from astropy.table import Table

from pipeline import analyze, io_layout


def test_infer_lightcurve_and_manifest(tmp_path, monkeypatch):
    t = Table()
    t["TIME"] = np.arange(1000) * 0.1
    t["RATE"] = np.random.default_rng(0).poisson(100, 1000).astype(float)
    p = tmp_path / "lc.fits"
    t.write(p)
    info = analyze.infer(p, band="X-ray", cls="bh_lmxb")
    assert info["kind"] == "lightcurve"
    assert info["band"] == "X-ray"
    assert info["class"] == "bh_lmxb"


def test_create_manifest_writes_source(tmp_path, monkeypatch):
    inputs = tmp_path / "inputs"
    monkeypatch.setattr(io_layout, "INPUT_ROOT", inputs)
    src = tmp_path / "raw.fits"
    t = Table()
    t["TIME"] = np.arange(100) * 1.0
    t["RATE"] = np.ones(100)
    t.write(src)
    info = analyze.infer(src, band="optical", cls="agn")
    m = analyze.create_manifest(info, "TEST_optical", copy=True)
    assert m["files"]["lightcurve"].startswith("raw/")
    assert (inputs / "TEST_optical" / "raw" / "raw.fits").exists()
