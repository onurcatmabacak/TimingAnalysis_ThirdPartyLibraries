"""MaLTPyNT NuSTAR/XMM event adapter.

The heavy lifting is done by the upstream command-line tools:

    MPreadevents -> MPcalibrate -> MPlcurve -> MPfspec

The adapter only stages a writable copy, patches the NuSTAR missing MJDREF
keyword, runs the pipeline and maps the PDS into the repository result envelope.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import shutil
import subprocess
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore", category=FutureWarning)
sys.path.insert(0, "/work")
from Tools import common  # noqa: E402
from pipeline import statistics  # noqa: E402


def _run(cmd, cwd, warnings_list):
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if proc.returncode != 0:
        warnings_list.append((proc.stderr or proc.stdout or " ".join(cmd)).strip()[-1000:])
    return proc


def _patch_mjdref(path: Path) -> None:
    from astropy.io import fits

    with fits.open(path, mode="update") as hdus:
        changed = False
        for hdu in hdus:
            if "MJDREF" not in hdu.header and "MJDREFI" in hdu.header:
                hdu.header["MJDREF"] = float(hdu.header["MJDREFI"]) + float(
                    hdu.header.get("MJDREFF", 0.0))
                changed = True
        if changed:
            hdus.flush()


def _find_rmf(caldb: Path, instrument: str, explicit: str | None) -> Path:
    if explicit:
        return Path(explicit)
    letter = "B" if instrument.upper().endswith("B") else "A"
    pattern = str(caldb / "data/nustar/fpm/cpf/rmf" / f"nu{letter}cutdet*.rmf")
    files = sorted(glob.glob(pattern))
    if not files:
        raise FileNotFoundError(f"no NuSTAR RMF under {caldb} for {instrument}")
    return Path(files[-1])


def _load_meta(product: str | None) -> dict:
    if not product:
        return {}
    return json.loads(Path(product).read_text())


def _build_lightcurve(lc_path: Path, meta: dict):
    from maltpynt.io import load_lcurve

    d = load_lcurve(str(lc_path))
    time = np.asarray(d["time"], float)
    counts = np.asarray(d["lc"], float)
    dt = float(d["dt"])
    rate = counts / dt
    error = np.sqrt(np.maximum(counts, 0.0)) / dt
    gti = np.asarray(d.get("GTI", []), float)
    meta = dict(meta)
    meta.setdefault("n_gti", len(gti))
    meta.setdefault("gti", gti.tolist())
    meta["duration_s"] = float(time[-1] - time[0] + dt)
    meta["dt"] = dt
    meta["maltpynt"] = {"instrument": str(d.get("Instr")), "source_ctrate": float(d["source_ctrate"])}
    return common.LightCurve(time=time, rate=rate, error=error, meta=meta), d


def analyze_event(event: Path, caldb: Path, out: Path, product: str | None,
                  cfg: dict, warnings_list: list[str]) -> dict:
    tmp = Path(tempfile.mkdtemp(prefix="maltpynt-"))
    try:
        staged = tmp / "event.fits"
        shutil.copy2(event, staged)
        _patch_mjdref(staged)

        _run(["MPreadevents", str(staged)], tmp, warnings_list)
        ev = staged.with_suffix(".p")
        if not ev.exists():
            # MaLTPyNT writes <stem>_ev.p
            ev = tmp / "event_ev.p"
        if not ev.exists():
            raise RuntimeError("MPreadevents did not produce an event file")

        from astropy.io import fits
        with fits.open(staged) as h:
            inst = h[1].header.get("INSTRUME", "NuSTAR")
        rmf = _find_rmf(caldb, inst, cfg.get("rmf"))
        _run(["MPcalibrate", "-r", str(rmf), "-o", str(ev)], tmp, warnings_list)

        dt = float(cfg.get("dt_s", 0.1))
        emin, emax = cfg.get("energy_kev", [3.0, 79.0])
        _run(["MPlcurve", "-b", str(dt), "-e", str(emin), str(emax),
              "--ignore-gtis", "-o", str(tmp / "lc"), str(ev)], tmp, warnings_list)
        lc_p = tmp / "lc.p"
        if not lc_p.exists():
            lc_p = tmp / "lc_0.p"
        if not lc_p.exists():
            raise RuntimeError("MPlcurve did not produce a light curve")

        fftlen = float(cfg.get("fft_length_s", 1024.0))
        _run(["MPfspec", "-b", str(dt), "-f", str(fftlen), "--norm", "rms",
              "-o", str(tmp / "pds"), str(lc_p)], tmp, warnings_list)
        pds_files = sorted(glob.glob(str(tmp / "*_pds.p"))) + sorted(glob.glob(str(tmp / "pds*.p")))
        if not pds_files:
            raise RuntimeError("MPfspec did not produce a PDS")
        from maltpynt.io import load_pds
        pd = load_pds(pds_files[0])
        freq = np.asarray(pd["freq"], float)
        power = np.asarray(pd["pds"], float)
        nseg = int(pd.get("npds", 1))
        ctrate = float(np.asarray(pd.get("total_ctrate", 1.0)).reshape(-1)[0])
        floor = 2.0 / ctrate if ctrate > 0 else 1e-3
        null_fit, qpo_fit, family = statistics.fit_qpo_psd(
            freq, power, m=nseg, null=cfg.get("null_model", "auto"), floor=floor)
        best = statistics.qpo_summary_from_fits(null_fit, qpo_fit)
        detected = bool(best["significance_sigma"] >= 3.0 and best["delta_bic"] > 10.0)
        lc, lcdata = _build_lightcurve(lc_p, _load_meta(product))
        out.mkdir(parents=True, exist_ok=True)
        np.savetxt(out / "pds.csv", np.column_stack([freq, power]), delimiter=",",
                   header="frequency_hz,power_rms", comments="")
        result = common.make_result(
            tool="maltpynt_pds", lc=lc, meta=lc.meta,
            method={"name": "MaLTPyNT PDS (MPreadevents/MPcalibrate/MPlcurve/MPfspec)",
                    "detector": "NuSTAR", "norm": "rms", "fft_length_s": fftlen,
                    "n_segments": nseg, "rmf": str(rmf), "version": "2.0.1"},
            qpo={"detected": detected, "n_candidates": 1 if best else 0,
                 "best": best, "candidates": [], "upper_limit": None},
            model={"null": family, "null_parameters": null_fit.params,
                   "alternative": {"type": "lorentzian", "parameters": qpo_fit.params}},
            performance={"wall_time_s": 0.0, "n_points": int(lc.counts().size)},
            warnings=warnings_list,
            artifacts={"pds_csv": "pds.csv", "lightcurve_pickle": str(lc_p)},
            config=cfg,
        )
        common.write_result(out, result)
        return result
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--event", required=True)
    ap.add_argument("--caldb", default=os.environ.get("QPO_CALDB") or os.environ.get("CALDB"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--product", default=None)
    ap.add_argument("--config", default=None)
    args = ap.parse_args(argv)
    cfg = json.loads(Path(args.config).read_text()) if args.config else {}
    caldb = Path(args.caldb) if args.caldb else None
    if caldb is None or not caldb.exists():
        raise SystemExit("MaLTPyNT event path needs --caldb or QPO_CALDB")
    warnings_list = []
    result = analyze_event(Path(args.event), caldb, Path(args.out), args.product, cfg, warnings_list)
    print(json.dumps({"status": result["status"], "detected": result["qpo"]["detected"],
                      "frequency_hz": result["qpo"]["best"]["frequency_hz"]}, indent=2))


if __name__ == "__main__":
    main()
