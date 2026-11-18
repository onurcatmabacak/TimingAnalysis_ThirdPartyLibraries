"""Fetch and prepare a simultaneous XMM-Newton EPIC-pn + OM-fast dataset.

The PPS archive ships the PN source time series but not an OM fast time series;
the OM fast event lists live in the ODF.  This script downloads both, extracts
the PN ``SRCTSR`` product and the OM ``*FAE.FIT`` event lists, builds a 1 s OM
light curve and writes the two canonical source manifests.

    python pipeline/fetch_xmm_multiband.py --obsid 0152840101 \
        --name "3C 120" --class agn --subclass Seyfert1 --filter UVW1

Use ``--pps-tar``/``--om-tar`` to reuse already-downloaded archives.
"""
from __future__ import annotations

import argparse
import gzip
import json
import shutil
import sys
import tarfile
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import io_layout, om_fast  # noqa: E402


def _open_tar(path: Path):
    if tarfile.is_tarfile(path):
        return tarfile.open(path)
    raise RuntimeError(f"not a TAR: {path}")


def _find_member(tar: tarfile.TarFile, suffix: str):
    for member in tar.getmembers():
        if member.name.upper().endswith(suffix.upper()):
            return member
    return None


def _extract_pn(pps_tar: Path, out: Path):
    with _open_tar(pps_tar) as tar:
        member = (_find_member(tar, "PNS003SRCTSR8001.FTZ")
                  or _find_member(tar, "PNU002SRCTSR8001.FTZ")
                  or _find_member(tar, "PNS003SRCTSR800D.FTZ"))
        if member is None:
            raise RuntimeError("no PN SRCTSR product in the PPS TAR")
        with tar.extractfile(member) as fh:
            out.write_bytes(fh.read())
    return out


def _extract_om_events(om_archive: Path, tmp: Path, pattern: str):
    path = om_archive
    if path.suffix == ".gz" or path.name.endswith(".tar.gz"):
        unpacked = tmp / "om_odf.tar"
        with gzip.open(path, "rb") as src, open(unpacked, "wb") as dst:
            shutil.copyfileobj(src, dst)
        path = unpacked
    with _open_tar(path) as outer:
        inner = next((m for m in outer.getmembers() if m.name.upper().endswith(".TAR")), None)
        if inner is None:
            # Some archives already contain the FAE files directly.
            fae = [m for m in outer.getmembers() if m.name.upper().endswith("01FAE.FIT")]
            if not fae:
                raise RuntimeError("no inner TAR or FAE files in the OM archive")
            out = []
            for m in fae:
                p = tmp / Path(m.name).name
                with outer.extractfile(m) as fh:
                    p.write_bytes(fh.read())
                out.append(p)
            return out
        inner_path = tmp / "inner.tar"
        with outer.extractfile(inner) as fh:
            inner_path.write_bytes(fh.read())
    with _open_tar(inner_path) as tar:
        fae = [m for m in tar.getmembers() if m.name.upper().endswith("01FAE.FIT")]
        if not fae:
            raise RuntimeError("no *FAE.FIT members in the ODF TAR")
        out = []
        for m in fae:
            p = tmp / Path(m.name).name
            with tar.extractfile(m) as fh:
                p.write_bytes(fh.read())
            out.append(p)
    return out


def _write_manifest(path: Path, *, key, name, cls, subclass, band, instrument,
                    obsid, reference, lc_rel):
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "key": key, "name": name, "class": cls, "subclass": subclass, "band": band,
        "instrument": instrument, "obs_id": obsid, "reference": reference,
        "files": {"lightcurve": lc_rel},
        "ingest": {"kind": "lightcurve", "lightcurve_hdu": "RATE",
                   "rate_column": "RATE", "error_column": "ERROR",
                   "time_unit_seconds": True},
    }
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--obsid", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--class", dest="cls", default="agn")
    ap.add_argument("--subclass", default=None)
    ap.add_argument("--filter", default="UVW1")
    ap.add_argument("--radius", type=float, default=6.0)
    ap.add_argument("--dt", type=float, default=1.0)
    ap.add_argument("--key-prefix", default=None)
    ap.add_argument("--pps-tar", default=None)
    ap.add_argument("--om-tar", default=None)
    args = ap.parse_args()
    key = args.key_prefix or io_layout.slug(args.name).replace("-", "")
    xkey, okey = f"{key}_X-ray", f"{key}_optical"
    tmp = Path(tempfile.mkdtemp(prefix="xmm_mb_"))
    try:
        pps = Path(args.pps_tar) if args.pps_tar else tmp / "pps.tar"
        om = Path(args.om_tar) if args.om_tar else tmp / "om_odf.tar.gz"
        if not pps.exists():
            from astroquery.esa.xmm_newton import XMMNewton
            XMMNewton.download_data(args.obsid, filename=pps.name, verbose=True)
        if not om.exists():
            from astroquery.esa.xmm_newton import XMMNewton
            XMMNewton.download_data(args.obsid, filename=om.name, level="ODF",
                                    instname="OM", name="EVENLI", verbose=True)

        pn_dir = io_layout.source_dir(xkey) / "raw"
        pn_dir.mkdir(parents=True, exist_ok=True)
        pn = _extract_pn(pps, pn_dir / "pn_lc.fits")
        fae = _extract_om_events(om, tmp, args.filter)
        time, rate, err, expids = om_fast.build(fae, radius=args.radius, dt=args.dt)
        om_lc = om_fast.write(io_layout.source_dir(okey) / "raw" / "om_lc.fits",
                              time, rate, err, filter_name=args.filter)
        _write_manifest(io_layout.source_dir(xkey) / "source.json",
                        key=xkey, name=args.name, cls=args.cls, subclass=args.subclass,
                        band="X-ray", instrument="XMM-Newton EPIC-pn (0.2-0.5 keV)",
                        obsid=args.obsid,
                        reference="XMM-Newton PPS source time series, simultaneous with OM fast mode",
                        lc_rel="raw/pn_lc.fits")
        _write_manifest(io_layout.source_dir(okey) / "source.json",
                        key=okey, name=args.name, cls=args.cls, subclass=args.subclass,
                        band="optical",
                        instrument=f"XMM-Newton Optical Monitor (fast mode, {args.filter})",
                        obsid=args.obsid,
                        reference=f"XMM ODF OM fast event lists, {len(expids)} exposures",
                        lc_rel="raw/om_lc.fits")
        print(json.dumps({"xray": str(pn), "optical": str(om_lc),
                          "om_bins": int(time.size), "om_exposures": len(expids),
                          "xray_key": xkey, "optical_key": okey}, indent=2))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
