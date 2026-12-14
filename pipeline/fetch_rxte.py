"""Fetch an RXTE PCA event-mode file from the HEASARC archive.

    python pipeline/fetch_rxte.py --name "4U 1636-53" --key 4U1636_X-ray

The script queries ``xtemaster``, picks the requested observation (or the
longest one with a PCA ``*.evt.gz`` product), downloads the event file and
writes a source manifest.  The raw event file stays git-ignored.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
import urllib.request
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import io_layout


def _links(name, radius_arcmin=3.0, obsid=None):
    from astroquery.heasarc import Heasarc
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    h = Heasarc()
    pos = SkyCoord.from_name(name)
    table = h.query_region(pos, catalog="xtemaster", radius=radius_arcmin * u.arcmin)
    if obsid:
        table = table[[str(o) == obsid for o in table["obsid"]]]
    else:
        table.sort("exposure")
        table = table[::-1][:40]
    out = []
    for row in table:
        obsid = str(row["obsid"])
        for link in h.locate_data(row, catalog_name="xtemaster"):
            url = str(link["access_url"])
            if obsid in url and url.endswith("/"):
                exposure = float(row["exposure"])
                if not (exposure == exposure):
                    continue
                out.append((obsid, exposure, url, float(pos.ra.deg), float(pos.dec.deg)))
                break
    return out


def _head_size(url):
    """Content-Length of ``url`` (bytes), or None when the server omits it."""
    head = subprocess.run(["curl", "-sfIL", "--max-time", "60", url],
                          capture_output=True, text=True)
    if head.returncode:
        return None
    match = re.findall(r"content-length:\s*(\d+)", head.stdout, re.I)
    return int(match[-1]) if match else None


def _event_urls(base):
    """All PCA ``*.evt.gz`` URLs listed in one observation directory."""
    proc = subprocess.run(["curl", "-sfL", "--max-time", "60", base.rstrip("/") + "/pca/"],
                          capture_output=True, text=True)
    if proc.returncode:
        return []
    files = sorted(set(re.findall(r'href="([^"]+\.evt\.gz)"', proc.stdout)))
    return [base.rstrip("/") + "/pca/" + f for f in files]


def _select_event_file(base):
    """Pick the event file explicitly by Content-Length (largest = longest orbit).

    Returns ``(url, size_bytes)``.  When the directory server gives no sizes the
    choice falls back to the lexicographically first URL and ``size_bytes`` is
    ``None`` (deterministic, and recorded as unknown rather than claimed as the
    largest).
    """
    urls = _event_urls(base)
    if not urls:
        return None, None
    sized = [(url, _head_size(url)) for url in urls]
    known = [(url, size) for url, size in sized if size is not None]
    if known:
        return max(known, key=lambda item: (item[1], item[0]))
    return urls[0], None


def _event_url(base):
    """URL of the largest PCA event file in an observation directory."""
    return _select_event_file(base)[0]


def _sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fetch(name, key, obsid=None, max_mb=500.0):
    candidates = _links(name, obsid=obsid)
    if obsid:
        candidates = [c for c in candidates if c[0] == obsid]
    candidates.sort(key=lambda c: -c[1])
    for oid, exposure, base, ra, dec in candidates:
        url, size = _select_event_file(base)
        if url is None:
            continue
        if size is None:
            size = _head_size(url) or 0
        if size and size / 1e6 > max_mb:
            continue
        raw = io_layout.source_dir(key) / "raw"
        raw.mkdir(parents=True, exist_ok=True)
        dest = raw / "pca_evt.fits.gz"
        dl = subprocess.run(["curl", "-sfL", "--max-time", "900", "-o", str(dest), url])
        if dl.returncode or not dest.exists():
            continue
        sha256 = _sha256_file(dest)
        provenance = {"obsid": oid, "url": url, "sha256": sha256,
                      "size_bytes": int(dest.stat().st_size),
                      "exposure_s": exposure}
        manifest = {
            "key": key, "name": name, "class": "ns_lmxb", "band": "X-ray",
            "instrument": "RXTE PCA event mode", "obs_id": oid,
            "ra_deg": ra, "dec_deg": dec,
            "reference": f"RXTE PCA event file, {url}",
            "files": {"events": "raw/pca_evt.fits.gz"},
            "provenance": "provenance.json",
            "ingest": {"kind": "events", "mission": "rxte",
                       "bin_time_s": 0.01, "allow_unfiltered_energy": True},
            "analysis": {"archival_timing": {"config": "configs/archival_timing/rxte.json"}},
        }
        source_dir = io_layout.source_dir(key)
        (source_dir / "source.json").write_text(
            json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        (source_dir / "provenance.json").write_text(
            json.dumps(provenance, indent=2, sort_keys=True) + "\n")
        return {"key": key, "obsid": oid, "exposure_s": exposure, "url": url,
                "size_mb": size / 1e6, "sha256": sha256, "path": str(dest)}
    raise RuntimeError(f"no PCA event file found for {name!r} (obsid={obsid})")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--name", required=True)
    ap.add_argument("--key", required=True)
    ap.add_argument("--obsid", default=None)
    ap.add_argument("--max-mb", type=float, default=500.0)
    args = ap.parse_args()
    print(json.dumps(fetch(args.name, args.key, args.obsid, args.max_mb), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
