import json

import numpy as np

from Tools import common
from Tools.pds_lorentz.run import run as pds_run
from pipeline import simulate


def test_pds_adapter_recovers_qpo(tmp_path):
    sim = simulate.simulate(duration=10000, dt=0.1, mean_rate=200, red_rms=0.0,
                            qpo_freq=2.0, qpo_rms=0.12, qpo_q=10, poisson=True, seed=4)
    lc = common.LightCurve(sim["time"], sim["rate"], sim["error"],
                           meta={"dt_median_s": 0.1}, source_key="T")
    payload = pds_run(lc, {}, {"_out": str(tmp_path), "n_segments": 8}, [])
    best = payload["qpo"]["best"]
    assert abs(best["frequency_hz"] - 2.0) < 0.05
    assert best["detected"]
    assert best["delta_bic"] > 0
    assert (tmp_path / "periodogram.csv").exists()
    # The payload must be serialisable as the standard envelope.
    result = common.make_result(tool="pds_lorentz", lc=lc, meta={"key": "T"},
                                method=payload["method"], qpo=payload["qpo"],
                                model=payload["model"],
                                performance={"wall_time_s": 1.0},
                                warnings=[], artifacts=payload["artifacts"])
    common.write_result(tmp_path, result)
    data = json.loads((tmp_path / "qpo_summary.json").read_text())
    assert data["qpo"]["best"]["frequency_hz"] > 0
    assert data["tool"]["name"] == "pds_lorentz"


def test_common_segment_keeps_sampling():
    t = np.arange(1000) * 0.1
    y = np.arange(1000, dtype=float)
    t2, y2, flag = common.segment((t, y), 100)
    assert t2.size == 100 and y2.size == 100
    assert np.allclose(np.diff(t2), 0.1)
    assert flag == 1
