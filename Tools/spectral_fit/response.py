"""Minimal OGIP RMF/ARF reader and a synthetic diagonal response generator.

The repository does not redistribute instrument calibration.  Real analyses
must pass the mission RMF/ARF; the synthetic event lists use an ideal diagonal
response so the forward-folding machinery can be exercised end to end.

OGIP PHA/RMF/ARF references:
  https://heasarc.gsfc.nasa.gov/docs/heasarc/caldb/docs/memos/cal_gen_92_002/cal_gen_92_002.html
  https://heasarc.gsfc.nasa.gov/docs/heasarc/caldb/docs/memos/cal_gen_92_002a/cal_gen_92_002a.html
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
from astropy.io import fits


def write_diagonal_response(prefix: str | Path, *, emin=0.0, emax=10.0, nchan=1000,
                            area_cm2=1000.0, telescope="SYNTH", instrument="IDEAL"):
    """Write an ideal (diagonal) RMF and a flat ARF in OGIP format."""
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    edges = np.linspace(float(emin), float(emax), int(nchan) + 1)
    lo, hi = edges[:-1], edges[1:]
    width = hi - lo

    matrix = fits.BinTableHDU.from_columns([
        fits.Column(name="ENERG_LO", format="E", unit="keV", array=lo),
        fits.Column(name="ENERG_HI", format="E", unit="keV", array=hi),
        fits.Column(name="N_GRP", format="I", array=np.ones(nchan, np.int16)),
        fits.Column(name="F_CHAN", format="J", array=np.arange(nchan, dtype=np.int32)),
        fits.Column(name="N_CHAN", format="I", array=np.ones(nchan, np.int16)),
        fits.Column(name="MATRIX", format="E", array=np.ones(nchan, np.float32)),
    ], name="MATRIX")
    mh = matrix.header
    mh["TELESCOP"] = telescope
    mh["INSTRUME"] = instrument
    mh["DETCHANS"] = int(nchan)
    mh["CHANTYPE"] = "PI"
    mh["HDUCLASS"] = "OGIP"
    mh["HDUCLAS1"] = "RESPONSE"
    mh["HDUCLAS2"] = "RSP_MATRIX"
    mh["HDUCLAS3"] = "FULL"
    mh["HDUVERS"] = "1.3.0"
    mh["TLMIN4"] = 0
    mh["TLMAX4"] = int(nchan) - 1

    ebounds = fits.BinTableHDU.from_columns([
        fits.Column(name="CHANNEL", format="J", array=np.arange(nchan, dtype=np.int32)),
        fits.Column(name="E_MIN", format="E", unit="keV", array=lo),
        fits.Column(name="E_MAX", format="E", unit="keV", array=hi),
    ], name="EBOUNDS")
    eh = ebounds.header
    eh["TELESCOP"] = telescope
    eh["INSTRUME"] = instrument
    eh["DETCHANS"] = int(nchan)
    eh["CHANTYPE"] = "PI"
    eh["HDUCLASS"] = "OGIP"
    eh["HDUCLAS1"] = "RESPONSE"
    eh["HDUCLAS2"] = "EBOUNDS"
    eh["HDUVERS"] = "1.2.0"
    eh["TLMIN1"] = 0
    eh["TLMAX1"] = int(nchan) - 1

    rmf = prefix.with_suffix(".rmf")
    fits.HDUList([fits.PrimaryHDU(), matrix, ebounds]).writeto(rmf, overwrite=True)

    # A broad NICER-like effective-area curve, 0.3-10 keV.
    e_mid = 0.5 * (lo + hi)
    shape = np.clip((e_mid - 0.2) / 0.3, 0, 1) * np.clip((12.0 - e_mid) / 2.0, 0, 1)
    arf = fits.BinTableHDU.from_columns([
        fits.Column(name="ENERG_LO", format="E", unit="keV", array=lo),
        fits.Column(name="ENERG_HI", format="E", unit="keV", array=hi),
        fits.Column(name="SPECRESP", format="E", unit="cm**2", array=(area_cm2 * shape).astype(np.float32)),
    ], name="SPECRESP")
    ah = arf.header
    ah["TELESCOP"] = telescope
    ah["INSTRUME"] = instrument
    ah["HDUCLASS"] = "OGIP"
    ah["HDUCLAS1"] = "RESPONSE"
    ah["HDUCLAS2"] = "SPECRESP"
    ah["HDUVERS"] = "1.1.0"
    arf_path = prefix.with_suffix(".arf")
    fits.HDUList([fits.PrimaryHDU(), arf]).writeto(arf_path, overwrite=True)
    return rmf, arf_path


def read_rmf(path: str | Path):
    """Read an OGIP RMF into ``(matrix, energ_lo, energ_hi, e_min, e_max)``."""
    with fits.open(path, memmap=False) as hdul:
        names = [h.name.upper() for h in hdul]
        if "MATRIX" not in names or "EBOUNDS" not in names:
            raise ValueError(f"{path}: RMF needs MATRIX and EBOUNDS extensions")
        m = hdul["MATRIX"]
        eb = hdul["EBOUNDS"]
        data = m.data
        n_energy = len(data)
        n_chan = int(m.header.get("DETCHANS") or len(eb.data))
        matrix = np.zeros((n_chan, n_energy), dtype=np.float64)
        for i in range(n_energy):
            n_grp = int(np.atleast_1d(data["N_GRP"][i])[0])
            f_chan = np.atleast_1d(data["F_CHAN"][i]).astype(int)
            n_chan_row = np.atleast_1d(data["N_CHAN"][i]).astype(int)
            response = np.atleast_1d(data["MATRIX"][i]).astype(float)
            offset = 0
            for g in range(n_grp):
                start = int(f_chan[g] if f_chan.size > 1 else f_chan[0])
                count = int(n_chan_row[g] if n_chan_row.size > 1 else n_chan_row[0])
                if count <= 0:
                    continue
                seg = response[offset:offset + count]
                end = min(start + count, n_chan)
                matrix[start:end, i] += seg[:end - start]
                offset += count
        energ_lo = np.asarray(data["ENERG_LO"], float)
        energ_hi = np.asarray(data["ENERG_HI"], float)
        e_min = np.asarray(eb.data["E_MIN"], float)
        e_max = np.asarray(eb.data["E_MAX"], float)
    return matrix, energ_lo, energ_hi, e_min, e_max


def read_arf(path: str | Path):
    with fits.open(path, memmap=False) as hdul:
        hdu = next((h for h in hdul if h.name.upper() in ("SPECRESP", "ARF")), None)
        if hdu is None:
            raise ValueError(f"{path}: no SPECRESP extension")
        return (np.asarray(hdu.data["ENERG_LO"], float),
                np.asarray(hdu.data["ENERG_HI"], float),
                np.asarray(hdu.data["SPECRESP"], float))


def read_pha(path: str | Path):
    with fits.open(path, memmap=False) as hdul:
        hdu = next((h for h in hdul if h.name.upper() == "SPECTRUM"), None)
        if hdu is None:
            raise ValueError(f"{path}: no SPECTRUM extension")
        data = hdu.data
        counts = np.asarray(data["COUNTS"], float)
        channel = np.asarray(data["CHANNEL"], int)
        exposure = float(np.atleast_1d(data["EXPOSURE"])[0])
        header = hdu.header
        resp = header.get("RESPFILE")
        arf = header.get("ANCRFILE")
    return {"counts": counts, "channel": channel, "exposure": exposure,
            "respfile": None if str(resp).strip() in ("", "NONE") else str(resp),
            "ancrfile": None if str(arf).strip() in ("", "NONE") else str(arf)}
