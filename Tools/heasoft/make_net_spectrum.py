#!/usr/bin/env python
"""Build a background-subtracted OGIP PHA spectrum from RXTE PCA stdprod products.

The RXTE standard-product directory for an observation ships the PCA spectrum
in *two* files (HEASARC RXTE standard-products guide)::

    xp<obsid>_s2.pha   source spectrum      (M = s, "source")
    xp<obsid>_b2.pha   background spectrum  (M = b, "background")
    xp<obsid>.rsp      response matrix      (RMF+ARF, HDUCLAS3 = FULL)

``b2`` therefore means **background**, not "background subtracted".  Fitting a
``b2`` file with an astrophysical model is invalid: its 129 channels are the
instrumental/particle background of the PCA, not photons from the target.

This script subtracts the background from the source and propagates the
Poisson errors, producing a net spectrum suitable for chi-square fitting::

    net_counts = src_counts - scale * bkg_counts
    net_error  = sqrt(src_error**2 + (scale*bkg_error)**2)

where ``scale = (src_exposure/bkg_exposure) * (bkg_backscal/src_backscal)`` is
1.0 for the standard products (same EXPOSURE and BACKSCAL).  The output PHA
keeps the ``POISSERR = False`` convention of the standard products (the counts
are fractional once a background is subtracted), so ``xspec_fit`` auto-selects
chi-square with the STAT_ERR column.

The generated PHA lands in gitignored ``work/``; it is data, not code.

Usage (on the host, with astropy installed)::

    .venv/bin/python Tools/heasoft/make_net_spectrum.py --fetch
    .venv/bin/python Tools/heasoft/make_net_spectrum.py \
        --source work/heasoft/3c120_s2.pha \
        --background work/heasoft/3c120_b2.pha \
        --out work/heasoft/3c120_net.pha
"""
from __future__ import annotations

import argparse
import gzip
import io
import urllib.request
from pathlib import Path

import numpy as np
from astropy.io import fits

REPO = Path(__file__).resolve().parents[2]
WORK = REPO / "work" / "heasoft"

#: HEASARC RXTE archive (case-sensitive FTP-over-HTTPS path).  Observation
#: 3C 120, 1996-12-03, 9808 s of PCA exposure, five PCUs, Standard-2 mode.
OBSID_DIR = "10339-02-01-01"
ARCHIVE = f"https://heasarc.gsfc.nasa.gov/FTP/xte/data/archive/AO1/P10339/{OBSID_DIR}/stdprod"

#: local name -> archived product name
PRODUCTS = {
    "source": (WORK / "3c120_s2.pha", "xp10339020101_s2.pha.gz"),
    "background": (WORK / "3c120_b2.pha", "xp10339020101_b2.pha.gz"),
    "rsp": (WORK / "3c120_stdprod.rsp", "xp10339020101.rsp.gz"),
}


def _read_fits(path: Path) -> fits.HDUList:
    """Open a FITS file, transparently handling a gzip-compressed product."""
    raw = Path(path).read_bytes()
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    return fits.open(io.BytesIO(raw), memmap=False)


def fetch() -> dict[str, Path]:
    """Download the three standard products when they are not local yet."""
    paths: dict[str, Path] = {}
    for key, (target, archived) in PRODUCTS.items():
        if not target.exists():
            url = f"{ARCHIVE}/{archived}"
            print(f"fetching {url}")
            with urllib.request.urlopen(url, timeout=120) as fh:
                payload = fh.read()
            target.write_bytes(payload)
        paths[key] = target
    return paths


def _error_column(hdu, counts: np.ndarray) -> np.ndarray:
    """Return the STAT_ERR column, falling back to sqrt(counts) with a warning."""
    if "STAT_ERR" in hdu.data.columns.names:
        return np.asarray(hdu.data["STAT_ERR"], float)
    print(f"warning: {hdu.name} has no STAT_ERR; using sqrt(counts)")
    return np.sqrt(np.abs(counts))


def build_net(source: Path, background: Path, out: Path) -> dict:
    """Subtract the background PHA from the source PHA and write a net PHA."""
    with _read_fits(source) as src_hdul, _read_fits(background) as bkg_hdul:
        src = src_hdul["SPECTRUM"]
        bkg = bkg_hdul["SPECTRUM"]
        for label, hdu in (("source", src), ("background", bkg)):
            if hdu.data is None or "COUNTS" not in hdu.data.columns.names:
                raise ValueError(f"{label} PHA has no COUNTS column: {hdu.name}")

        s_ch = np.asarray(src.data["CHANNEL"], int)
        b_ch = np.asarray(bkg.data["CHANNEL"], int)
        if s_ch.shape != b_ch.shape or not np.array_equal(s_ch, b_ch):
            raise ValueError(
                "source and background channel grids differ; refusing to subtract")

        s_cnt = np.asarray(src.data["COUNTS"], float)
        b_cnt = np.asarray(bkg.data["COUNTS"], float)
        s_err = _error_column(src, s_cnt)
        b_err = _error_column(bkg, b_cnt)

        s_exp = float(src.header.get("EXPOSURE", 0.0))
        b_exp = float(bkg.header.get("EXPOSURE", 0.0))
        s_back = float(src.header.get("BACKSCAL", 1.0))
        b_back = float(bkg.header.get("BACKSCAL", 1.0))
        if s_exp <= 0 or b_exp <= 0:
            raise ValueError("both spectra need a positive EXPOSURE")
        scale = (s_exp / b_exp) * (b_back / s_back)

        net = s_cnt - scale * b_cnt
        err = np.sqrt(s_err ** 2 + (scale * b_err) ** 2)

        header = fits.Header()
        header["EXTNAME"] = "SPECTRUM"
        header["HDUCLASS"] = "OGIP"
        header["HDUCLAS1"] = "SPECTRUM"
        header["HDUCLAS2"] = "BKG_SUB"
        header["HDUCLAS3"] = "COUNT"
        header["HDUVERS1"] = "1.1.0"
        header["POISSERR"] = False
        header["SYS_ERR"] = 0
        header["GROUPING"] = 0
        header["QUALITY"] = 0
        header["TELESCOP"] = str(src.header.get("TELESCOP", "XTE"))
        header["INSTRUME"] = str(src.header.get("INSTRUME", "PCA"))
        header["FILTER"] = str(src.header.get("FILTER", "NONE"))
        header["OBJECT"] = str(src.header.get("OBJECT", "3C120"))
        header["EXPOSURE"] = s_exp
        header["AREASCAL"] = float(src.header.get("AREASCAL", 1.0))
        header["BACKSCAL"] = s_back
        header["CORRSCAL"] = 0.0
        header["BACKFILE"] = ""
        header["CORRFILE"] = "NONE"
        header["RESPFILE"] = ""
        header["ANCRFILE"] = ""
        header["CHANTYPE"] = str(src.header.get("CHANTYPE", "PHA"))
        header["DETCHANS"] = int(len(s_ch))
        header["TLMIN1"] = int(s_ch.min())
        header["TLMAX1"] = int(s_ch.max())
        header["TSTART"] = float(src.header.get("TSTART", 0.0))
        header["TSTOP"] = float(src.header.get("TSTOP", 0.0))
        header["HISTORY"] = (
            f"make_net_spectrum.py: {Path(source).name} minus {scale:g}*{Path(background).name}")
        header["HISTORY"] = f"inputs: {Path(source).name} (s2), {Path(background).name} (b2)"
        header["HISTORY"] = "errors: sqrt(src_err^2 + (scale*bkg_err)^2)"

        columns = [
            fits.Column(name="CHANNEL", format="1I", unit="", array=s_ch),
            fits.Column(name="COUNTS", format="1D", unit="count", array=net),
            fits.Column(name="STAT_ERR", format="1D", unit="count", array=err),
        ]
        table = fits.BinTableHDU.from_columns(columns, header=header, name="SPECTRUM")
        primary = fits.PrimaryHDU()
        primary.header["TELESCOP"] = header["TELESCOP"]
        primary.header["INSTRUME"] = header["INSTRUME"]
        primary.header["OBJECT"] = header["OBJECT"]
        primary.header["TSTART"] = header["TSTART"]
        primary.header["TSTOP"] = header["TSTOP"]
        primary.header["DATE-OBS"] = str(src.header.get("DATE-OBS", ""))
        primary.header["HISTORY"] = "net spectrum built by Tools/heasoft/make_net_spectrum.py"
        out.parent.mkdir(parents=True, exist_ok=True)
        fits.HDUList([primary, table]).writeto(out, overwrite=True)

    return {
        "out": str(out),
        "source": str(source),
        "background": str(background),
        "n_channels": int(len(s_ch)),
        "exposure_s": s_exp,
        "background_scale": scale,
        "source_rate_cts_s": float(s_cnt.sum() / s_exp),
        "background_rate_cts_s": float(b_cnt.sum() / b_exp),
        "net_rate_cts_s": float(net.sum() / s_exp),
        "net_counts": float(net.sum()),
        "negative_channels": int(np.count_nonzero(net < 0)),
        "poisserr": False,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--source", type=Path, default=WORK / "3c120_s2.pha",
                        help="source (s2) PHA, default work/heasoft/3c120_s2.pha")
    parser.add_argument("--background", type=Path, default=WORK / "3c120_b2.pha",
                        help="background (b2) PHA, default work/heasoft/3c120_b2.pha")
    parser.add_argument("--out", type=Path, default=WORK / "3c120_net.pha",
                        help="output net PHA, default work/heasoft/3c120_net.pha")
    parser.add_argument("--fetch", action="store_true",
                        help="download the HEASARC standard products into work/heasoft/ first")
    args = parser.parse_args(argv)

    if args.fetch:
        paths = fetch()
        args.source = paths["source"]
        args.background = paths["background"]
    if not args.source.exists() or not args.background.exists():
        parser.error(
            f"missing input PHA(s): {args.source} / {args.background}; "
            "run with --fetch to download the HEASARC standard products")

    summary = build_net(args.source, args.background, args.out)
    for key, value in summary.items():
        print(f"{key:26s} {value}")


if __name__ == "__main__":
    main()
