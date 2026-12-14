"""XRONOS 6.0 ``powspec`` survey of the four LMXBs, one container run per observation.

For every observation listed in ``outputs/archival_survey/<KEY>/event_observations.json``
this orchestrator

1. reads the cached PCA event file(s) in ``work/multiscale/<KEY>/<obsid>/`` with
   ``event_bit=0`` and PHA 0-36 (``Tools.events.read_events``),
2. bins the events to ``dt = 1/2048 s`` on a uniform grid.  Bins outside the GTIs
   are zero-filled and the FITS GTI extension marks the good intervals, because
   XRONOS computes each newbin's exposure from the GTI extension and drops
   intervals that straddle a gap.  ``--gap-mode drop`` writes only the good bins
   instead (non-uniform TIME); it exists so the two conventions can be compared,
3. writes ``work/xronos_survey_scratch/<KEY>/<obsid>/lightcurve.fits``
   (TIME/RATE/ERROR + GTI, headers TSTART/TSTOP/TIMEDEL),
4. runs the container exactly once through the repository runner
   (``pipeline/runners/run_tool_docker.sh xronos_pds --lc ... --out ...
   --config configs/xronos_survey/<key>.json --name <obsid>``),
5. keeps only ``outputs/xronos_survey/<KEY>/<obsid>/qpo_summary.json`` and
   deletes the scratch light curve and the large periodogram/plot artefacts, so
   the transient disk footprint stays bounded.

A per-observation JSON checkpoint in ``work/xronos_survey_parts/<KEY>/`` and the
result envelope itself make ``--resume`` cheap.  Every run records a
provenance hash over the config file content, ``dt`` and ``gap_mode`` in both
the checkpoint and the envelope (``survey_provenance``); ``--resume`` skips an
observation only when the recorded hash matches the current run, so changing
``--config``, ``--dt`` or ``--gap-mode`` re-runs the stale observations instead
of silently mixing incompatible products.  Containers are named
``qpo-xronos-<KEY>-<obsid>`` and force-removed on timeout so a stuck run cannot
leak containers or hold the output mount.

Progress is printed to stdout (redirect it to ``work/logs/xronos_survey_<KEY>.log``):

    setsid nohup .venv/bin/python pipeline/xronos_survey.py --key AQLX1 --jobs 2 \
        > work/logs/xronos_survey_AQLX1.log 2>&1 < /dev/null &
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from astropy.io import fits

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from Tools.events import read_events  # noqa: E402

SURVEY_ROOT = REPO / "outputs" / "archival_survey"
OUT_ROOT = REPO / "outputs" / "xronos_survey"
CACHE_ROOT = REPO / "work" / "multiscale"
SCRATCH_ROOT = REPO / "work" / "xronos_survey_scratch"
PARTS_ROOT = REPO / "work" / "xronos_survey_parts"
RUNNER = "pipeline/runners/run_tool_docker.sh"
IMAGE = "qpo/xronos_pds:latest"

DT_S = 1.0 / 2048.0
EVENT_BIT = 0
PHA_MIN, PHA_MAX = 0.0, 36.0
GTI_TOL = 1e-3
MAX_BINS = 120_000_000  # ~2 GB light-curve FITS: refuse rather than OOM the host
PROVENANCE_SCHEMA = "xronos_survey_provenance/1"
#: Active PCUs assumed when the cached event file carries only PCUID=255 (the
#: all-PCU merged product).  Override with ``QPO_DEFAULT_N_PCU`` or a config's
#: ``default_n_pcu``.
DEFAULT_N_PCU = int(os.environ.get("QPO_DEFAULT_N_PCU", "5"))
KEYS = {"AQLX1": "aqlx1", "4U1608": "4u1608", "4U1636": "4u1636", "4U1728": "4u1728"}


class ObsError(RuntimeError):
    """One observation cannot be analysed (reported, the run continues)."""


class ImageMissing(RuntimeError):
    """The container image is not built: abort the whole run."""


def _log(msg: str) -> None:
    print(msg, flush=True)


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _provenance(cfg_rel: str, cfg_path: Path, dt: float, gap_mode: str) -> dict:
    """Provenance of one survey run: config content, dt and gap mode.

    ``resume_key`` is the sha256 of the canonical JSON of the other fields, so
    ``--resume`` compares a single hash and runs with different config/dt/gap
    settings are never mixed.
    """
    record = {
        "schema": PROVENANCE_SCHEMA,
        "config": str(cfg_rel),
        "config_sha256": _sha256_file(cfg_path),
        "dt_s": float(dt),
        "gap_mode": str(gap_mode),
    }
    record["resume_key"] = hashlib.sha256(
        json.dumps(record, sort_keys=True).encode()
    ).hexdigest()
    return record


def _stored_resume_key(env_path: Path, part_path: Path) -> str | None:
    """Read the recorded provenance hash from the envelope or the checkpoint."""
    for path in (env_path, part_path):
        if not path.exists():
            continue
        try:
            data = json.loads(path.read_text())
        except Exception:  # noqa: BLE001 - unreadable files are treated as stale
            continue
        for field in ("survey_provenance", "provenance"):
            prov = data.get(field)
            if isinstance(prov, dict) and prov.get("resume_key"):
                return str(prov["resume_key"])
    return None


def _record_envelope_provenance(out_dir: Path, prov: dict) -> bool:
    """Store the run provenance inside the kept ``qpo_summary.json``."""
    env = out_dir / "qpo_summary.json"
    if not env.exists():
        return False
    try:
        data = json.loads(env.read_text())
    except Exception:  # noqa: BLE001 - leave an unreadable envelope to validation
        return False
    data["survey_provenance"] = prov
    tmp = env.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(data, indent=2) + "\n")
    tmp.replace(env)
    return True


def _resume_filter(items: list[dict], key: str, out_root: Path, parts_root: Path,
                   resume_key: str) -> tuple[list[dict], int, int]:
    """Split observations into (to-run, skipped matching, stale re-runs).

    An observation is skipped only when its result envelope exists *and* its
    recorded provenance hash equals ``resume_key``; an envelope with a stale or
    missing hash is re-run.
    """
    keep: list[dict] = []
    done = stale = 0
    for item in items:
        obsid = str(item["obsid"])
        env_path = out_root / key / obsid / "qpo_summary.json"
        part_path = parts_root / key / f"{obsid}.json"
        recorded = _stored_resume_key(env_path, part_path) if env_path.exists() else None
        if recorded == resume_key:
            done += 1
        else:
            if env_path.exists():
                stale += 1
            keep.append(item)
    return keep, done, stale


def _merge_gtis(gtis, tol: float = GTI_TOL):
    """Sorted, de-duplicated, overlapping/touching GTIs with positive length."""
    clean = sorted((float(a), float(b)) for a, b in gtis
                   if np.isfinite(a) and np.isfinite(b) and float(b) > float(a))
    if not clean:
        return []
    out = [list(clean[0])]
    for a, b in clean[1:]:
        if a <= out[-1][1] + tol:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [(a, b) for a, b in out]


def _in_gtis(time, gtis, tol: float = 1e-6):
    """Boolean mask of times inside any merged GTI (O(n log n_gti))."""
    starts = np.asarray([a for a, _ in gtis], dtype=float)
    stops = np.asarray([b for _, b in gtis], dtype=float)
    idx = np.searchsorted(starts, time, side="right") - 1
    inside = idx >= 0
    clipped = np.clip(idx, 0, stops.size - 1)
    return inside & (time <= stops[clipped] + tol)


def count_pcus(paths, default: int | None = None) -> int:
    """Number of active PCA PCUs represented by the cached event file(s).

    Cached products either carry ``PCUID`` 0-4 per event or are all-PCU merged
    products with ``PCUID=255``.  For the latter the active-PCU count is not
    recoverable, so ``default`` (5, configurable) is used.  The dead-time
    suppression applies per detector: a summed stream of ``N`` equal PCUs is
    suppressed by ``1 - 2*(R/N)*tau``, not ``1 - 2*R*tau``.
    """
    fallback = int(DEFAULT_N_PCU if default is None else default)
    ids: set[int] = set()
    saw_merged = False
    for path in paths:
        try:
            with fits.open(path, memmap=True) as hdul:
                for hdu in hdul:
                    if hdu.data is None or "PCUID" not in list(hdu.columns.names):
                        continue
                    vals = np.unique(np.asarray(hdu.data["PCUID"]))
                    real = {int(v) for v in vals if 0 <= int(v) <= 4}
                    if real:
                        ids |= real
                    elif np.any(vals == 255):
                        saw_merged = True
                    break
        except Exception:  # noqa: BLE001 - fall back to the configured default
            continue
    if ids:
        return len(ids)
    return fallback


def _load_events(key: str, obsid: str):
    """Read every cached event file of one observation.

    Every orbit file has its own ``TIMEZERO`` and its own GTI extension; both are
    shifted to absolute seconds and the GTIs are clipped to the file's event time
    range (RXTE files carry duplicated and occasionally empty GTI extensions).
    """
    cache = CACHE_ROOT / key / obsid
    paths = sorted(cache.glob("*.evt.gz"))
    if not paths:
        raise ObsError(f"no cached event file under {cache}")
    times, gtis = [], []
    meta: dict = {}
    for path in paths:
        ev = read_events(str(path), barycenter=False, event_bit=EVENT_BIT)
        tz = float(ev.meta.get("timezero", 0.0) or 0.0)
        t = np.asarray(ev.time, dtype=float) + tz
        if ev.channel is None or t.size == 0:
            raise ObsError(f"{path.name}: no TIME/channel data")
        ch = np.asarray(ev.channel, dtype=float)
        t0f, t1f = float(t.min()), float(t.max())
        for a, b in ev.gtis:
            a, b = float(a) + tz, float(b) + tz
            if b <= a or b <= t0f or a >= t1f:
                continue
            gtis.append((max(a, t0f), min(b, t1f)))
        keep = (ch >= PHA_MIN) & (ch <= PHA_MAX)
        times.append(t[keep])
        meta = ev.meta
    t = times[0] if len(times) == 1 else np.concatenate(times)
    del times
    gtis = _merge_gtis(gtis)
    if not gtis:
        raise ObsError("no positive-length GTI")
    keep = _in_gtis(t, gtis)
    if not keep.all():
        t = t[keep]
    if t.size < 2:
        raise ObsError(f"only {t.size} good events")
    if len(paths) > 1:
        order = np.argsort(t, kind="stable")
        t = t[order]
        unique = np.ones(t.size, bool)
        unique[1:] = np.diff(t) > 0
        t = t[unique]
    live = float(sum(b - a for a, b in gtis))
    meta = dict(meta)
    meta["n_pcu"] = count_pcus(paths)
    return t, gtis, live, meta


def _live_per_bin(edges, gtis):
    """Overlap of each uniform bin with the merged GTIs, in seconds."""
    t0, dt = float(edges[0]), float(edges[1] - edges[0])
    live = np.zeros(edges.size - 1, dtype=np.float64)
    for a, b in gtis:
        i0 = max(0, int(np.floor((a - t0) / dt)))
        i1 = min(live.size, int(np.ceil((b - t0) / dt)) + 1)
        if i1 <= i0:
            continue
        e = edges[i0:i1 + 1]
        live[i0:i1] += np.clip(np.minimum(e[1:], b) - np.maximum(e[:-1], a), 0.0, None)
    return live


def _bin_lightcurve(t, gtis, dt: float, mode: str):
    """Uniform 1/dt-sampled light curve, optionally with zero-filled gaps."""
    t0 = float(gtis[0][0])
    t1 = float(gtis[-1][1])
    span = t1 - t0
    n = int(np.floor(span / dt)) + 1
    if n < 1:
        raise ObsError(f"empty time span ({span:.3f} s)")
    if n > MAX_BINS:
        raise ObsError(f"light curve needs {n} bins ({n * 16 / 1e9:.2f} GB); "
                       "refusing to build it")
    edges = t0 + np.arange(n + 1, dtype=np.float64) * dt
    counts = np.histogram(t, bins=edges)[0].astype(np.int32)
    live = _live_per_bin(edges, gtis)
    good = live > 0.5 * dt
    if not good.any():
        raise ObsError("no bin is covered by a GTI")
    n_good = int(np.count_nonzero(good))
    if mode == "drop":
        t_start = np.ascontiguousarray(edges[:-1][good])
        counts = counts[good]
    else:
        counts[~good] = 0
        t_start = np.ascontiguousarray(edges[:-1])
    del edges, live, good
    c = counts.astype(np.float64)
    dt_f = float(dt)
    total_time = float(sum(b - a for a, b in gtis))
    return {
        "t_start": t_start,
        "rate": (c / dt_f).astype(np.float32),
        "error": (np.sqrt(np.maximum(c, 1.0)) / dt_f).astype(np.float32),
        "n_bins": int(c.size),
        "n_good": n_good,
        "total_counts": float(c.sum()),
        "mean_rate": float(c.sum() / max(total_time, 1e-9)),
        "span_s": span,
    }


def _write_lc(path: Path, lc: dict, gtis, meta: dict, dt: float) -> None:
    """Write the XRONOS-compatible light curve (TIME/RATE/ERROR + GTI)."""
    t_start = lc["t_start"]
    tstop = float(t_start[-1] + dt)
    cols = [
        fits.Column(name="TIME", format="D", array=t_start),
        fits.Column(name="RATE", format="E", array=lc["rate"]),
        fits.Column(name="ERROR", format="E", array=lc["error"]),
    ]
    table = fits.BinTableHDU.from_columns(cols, name="RATE")
    table.header["TSTART"] = float(t_start[0])
    table.header["TSTOP"] = tstop
    table.header["TIMEDEL"] = float(dt)
    table.header["TUNIT1"] = "s"
    table.header["TUNIT2"] = "counts/s"
    table.header["TUNIT3"] = "counts/s"
    table.header["TELESCOP"] = str(meta.get("mission") or "XTE").upper()
    table.header["INSTRUME"] = str(meta.get("instrument") or "PCA").upper()
    table.header["N_PCU"] = int(meta.get("n_pcu") or DEFAULT_N_PCU)
    primary = fits.PrimaryHDU()
    primary.header["TSTART"] = float(t_start[0])
    primary.header["TSTOP"] = tstop
    primary.header["TIMEDEL"] = float(dt)
    primary.header["TELESCOP"] = table.header["TELESCOP"]
    primary.header["INSTRUME"] = table.header["INSTRUME"]
    primary.header["N_PCU"] = table.header["N_PCU"]
    hdul = fits.HDUList([primary, table])
    if gtis:
        hdul.append(fits.BinTableHDU.from_columns([
            fits.Column(name="START", format="D", array=np.asarray([a for a, _ in gtis])),
            fits.Column(name="STOP", format="D", array=np.asarray([b for _, b in gtis])),
        ], name="GTI"))
    path.parent.mkdir(parents=True, exist_ok=True)
    hdul.writeto(path, overwrite=True)


def _prepare(key: str, obsid: str, mode: str, dt: float,
             default_n_pcu: int | None = None) -> dict:
    """Build the scratch light curve for one observation."""
    t, gtis, live, meta = _load_events(key, obsid)
    if default_n_pcu is not None:
        meta["n_pcu"] = count_pcus(
            sorted((CACHE_ROOT / key / obsid).glob("*.evt.gz")),
            default=int(default_n_pcu))
    lc = _bin_lightcurve(t, gtis, dt, mode)
    path = SCRATCH_ROOT / key / obsid / "lightcurve.fits"
    _write_lc(path, lc, gtis, meta, dt)
    info = {"obsid": obsid, "t0_s": float(lc["t_start"][0]),
            "n_events": int(t.size), "live_s": round(live, 1),
            "span_s": round(lc["span_s"], 1), "n_bins": lc["n_bins"],
            "n_good": lc["n_good"], "mean_rate": round(lc["mean_rate"], 3),
            "n_gtis": len(gtis), "lc_mb": round(path.stat().st_size / 1e6, 1),
            "n_pcu": int(meta.get("n_pcu") or DEFAULT_N_PCU),
            "gap_mode": mode}
    del t, lc
    return info


def _container_name(key: str, obsid: str) -> str:
    """Docker container name for one survey observation."""
    raw = f"qpo-xronos-{key}-{obsid}"
    return re.sub(r"[^A-Za-z0-9_.-]+", "-", raw)


def _docker_rm_force(name: str) -> None:
    """Best-effort ``docker rm -f`` for a timed-out survey container."""
    try:
        subprocess.run(["docker", "rm", "-f", name], capture_output=True,
                       text=True, timeout=60)
    except Exception:  # noqa: BLE001 - cleanup must never mask the timeout
        pass


def _run_container(key: str, obsid: str, cfg_rel: str, timeout_s: float,
                   out_root_rel: str = "outputs/xronos_survey") -> dict:
    lc_rel = f"work/xronos_survey_scratch/{key}/{obsid}/lightcurve.fits"
    out_rel = f"{out_root_rel.rstrip(chr(47))}/{key}/{obsid}"
    cmd = ["bash", RUNNER, "xronos_pds", "--lc", lc_rel, "--out", out_rel,
           "--config", cfg_rel, "--name", obsid]
    container = _container_name(key, obsid)
    env = dict(os.environ)
    # run_tool_docker.sh honours QPO_CONTAINER_NAME for `docker run --name`.
    env["QPO_CONTAINER_NAME"] = container
    t0 = time.time()
    try:
        res = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True,
                             timeout=timeout_s, env=env)
    except subprocess.TimeoutExpired:
        _docker_rm_force(container)
        return {"rc": None, "wall_s": round(time.time() - t0, 1),
                "container": container,
                "tail": f"TIMEOUT after {timeout_s:.0f} s; docker rm -f {container}"}
    if res.returncode == 125:
        raise ImageMissing(f"container image {IMAGE} is not built: "
                           f"{res.stderr.strip()[-300:]}")
    lines = [ln for ln in (res.stdout + res.stderr).splitlines() if ln.strip()]
    return {"rc": res.returncode, "wall_s": round(time.time() - t0, 1),
            "container": container,
            "tail": " | ".join(lines[-4:])[:500]}


def _read_envelope(out_dir: Path) -> dict:
    env = out_dir / "qpo_summary.json"
    if not env.exists():
        return {"present": False}
    try:
        data = json.loads(env.read_text())
    except Exception as exc:  # noqa: BLE001
        return {"present": True, "status": "unreadable", "error": str(exc)}
    best = (data.get("qpo") or {}).get("best") or {}
    method = data.get("method") or {}
    comparison = (data.get("model") or {}).get("comparison") or {}
    return {
        "present": True,
        "status": data.get("status"),
        "detected": bool((data.get("qpo") or {}).get("detected")),
        "frequency_hz": best.get("frequency_hz"),
        "quality_factor": best.get("quality_factor"),
        "rms_fraction": best.get("rms_fraction"),
        "delta_bic": comparison.get("delta_bic"),
        "significance_sigma": best.get("significance_sigma"),
        "mean_rate": method.get("mean_rate"),
        "n_segments": method.get("n_segments"),
        "warnings": data.get("warnings") or [],
    }


def trim_envelope_artifacts(out_dir: Path) -> bool:
    """Move missing artefact names into ``pruned_artifacts`` in the envelope.

    The survey keeps only ``qpo_summary.json``, so every file listed in the
    envelope's ``artifacts`` map is deleted.  Without trimming, validation
    reports the deleted files as missing; recording them in
    ``pruned_artifacts`` (and emptying ``artifacts``) keeps the stored envelope
    valid and self-describing.  Entries whose files still exist are kept, so
    the helper is safe to call on unpruned directories as well.
    """
    env = out_dir / "qpo_summary.json"
    if not env.exists():
        return False
    try:
        data = json.loads(env.read_text())
    except Exception:  # noqa: BLE001 - leave an unreadable envelope to validation
        return False
    arts = data.get("artifacts")
    if not isinstance(arts, dict) or not arts:
        return False
    kept, removed = {}, []
    for key, name in arts.items():
        if isinstance(name, str) and (out_dir / name).exists():
            kept[key] = name
        elif isinstance(name, str):
            removed.append(name)
    if not removed:
        return False
    pruned = list(data.get("pruned_artifacts") or [])
    pruned = sorted(set(pruned + removed))
    data["artifacts"] = kept
    data["pruned_artifacts"] = pruned
    tmp = env.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(data, indent=2) + "\n")
    tmp.replace(env)
    return True


def _prune_outputs(out_dir: Path) -> None:
    """Keep only the result envelope and drop every large artefact.

    Artefact names are moved to ``pruned_artifacts`` in the envelope so the
    stored result remains valid for :mod:`pipeline.validate_outputs`.
    """
    if not out_dir.exists():
        return
    for child in out_dir.iterdir():
        if child.name == "qpo_summary.json":
            continue
        if child.is_dir():
            shutil.rmtree(child, ignore_errors=True)
        else:
            child.unlink(missing_ok=True)
    trim_envelope_artifacts(out_dir)


def _process(item: dict, key: str, cfg_rel: str, mode: str, dt: float,
             timeout_s: float, out_root: Path = OUT_ROOT,
             out_root_rel: str = "outputs/xronos_survey",
             parts_root: Path = PARTS_ROOT, prov: dict | None = None) -> dict:
    obsid = str(item["obsid"])
    out_dir = out_root / key / obsid
    scratch = SCRATCH_ROOT / key / obsid
    record: dict = {"obsid": obsid, "t_mjd": item.get("time_mjd"),
                    "exposure_s": item.get("exposure_s")}
    if prov is None:
        prov = _provenance(cfg_rel, REPO / cfg_rel, dt, mode)
    record["provenance"] = prov
    t0 = time.time()
    try:
        try:
            cfg_local = json.loads((REPO / cfg_rel).read_text())
        except Exception:  # noqa: BLE001 - config is validated by main()
            cfg_local = {}
        info = _prepare(key, obsid, mode, dt,
                        default_n_pcu=cfg_local.get("default_n_pcu"))
        record.update(info)
        run = _run_container(key, obsid, cfg_rel, timeout_s, out_root_rel)
        record.update({"rc": run["rc"], "container_s": run["wall_s"],
                       "container": run.get("container")})
        if (out_dir / "qpo_summary.json").exists():
            _record_envelope_provenance(out_dir, prov)
        envelope = _read_envelope(out_dir)
        record["envelope"] = envelope
        if not envelope.get("present"):
            raise ObsError(f"no qpo_summary.json written (rc={run['rc']}); {run['tail']}")
        if envelope.get("status") != "ok":
            record["status"] = "tool_error"
            record["error"] = "; ".join(str(w) for w in envelope.get("warnings", []))[:400]
        else:
            record["status"] = "ok"
    except ImageMissing:
        record["status"] = "image_missing"
        record["error"] = "container image missing"
        raise
    except Exception as exc:  # noqa: BLE001 - one bad observation must not kill the run
        record["status"] = "error"
        record["error"] = f"{type(exc).__name__}: {exc}"
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
        _prune_outputs(out_dir)
        record["total_s"] = round(time.time() - t0, 1)
    return record


def _write_part(key: str, record: dict, parts_root: Path = PARTS_ROOT) -> None:
    parts = parts_root / key
    parts.mkdir(parents=True, exist_ok=True)
    tmp = parts / f".{record['obsid']}.tmp"
    tmp.write_text(json.dumps(record) + "\n")
    tmp.replace(parts / f"{record['obsid']}.json")


def _image_present() -> bool:
    res = subprocess.run(["docker", "image", "inspect", IMAGE],
                         capture_output=True, text=True)
    return res.returncode == 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--key", required=True, choices=sorted(KEYS))
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--resume", action="store_true",
                    help="skip observations that already have a result envelope")
    ap.add_argument("--obsids", default=None, help="comma-separated obsids (smoke test)")
    ap.add_argument("--limit", type=int, default=0, help="analyse at most N observations")
    ap.add_argument("--gap-mode", choices=("zero", "drop"), default="zero")
    ap.add_argument("--dt", type=float, default=DT_S)
    ap.add_argument("--timeout", type=float, default=4500.0,
                    help="per-observation container timeout (s)")
    ap.add_argument("--dry-run", action="store_true",
                    help="build the light curves but do not run the container")
    ap.add_argument("--out-root", default="outputs/xronos_survey",
                    help="repository-relative output root (mounted at /work)")
    ap.add_argument("--parts-root", default="work/xronos_survey_parts",
                    help="repository-relative per-observation checkpoint root")
    ap.add_argument("--config", default=None,
                    help="repository-relative config override (default: configs/xronos_survey/<key>.json)")
    ap.add_argument("--tag", default="",
                    help="suffix for the summary file (e.g. 256s)")
    args = ap.parse_args()
    key = args.key
    if args.jobs < 1:
        raise SystemExit("--jobs must be >= 1")

    survey = SURVEY_ROOT / key / "event_observations.json"
    if not survey.exists():
        raise SystemExit(f"no observation list: {survey}")
    data = json.loads(survey.read_text())
    items = list(data["observations"])
    if args.obsids:
        wanted = {x.strip() for x in args.obsids.split(",") if x.strip()}
        items = [it for it in items if str(it["obsid"]) in wanted]
        if not items:
            raise SystemExit(f"none of --obsids {sorted(wanted)} is in {survey}")
    if args.limit:
        items = items[:args.limit]

    cfg_name = KEYS[key]
    cfg_rel = args.config or f"configs/xronos_survey/{cfg_name}.json"
    if not (REPO / cfg_rel).exists():
        raise SystemExit(f"missing config: {REPO / cfg_rel}")
    cfg = json.loads((REPO / cfg_rel).read_text())

    out_root_path = Path(args.out_root)
    if out_root_path.is_absolute():
        raise SystemExit("--out-root must be repository-relative (the repo is mounted at /work)")
    out_root_path = REPO / out_root_path
    parts_root_path = Path(args.parts_root)
    if not parts_root_path.is_absolute():
        parts_root_path = REPO / parts_root_path
    out_root_path.joinpath(key).mkdir(parents=True, exist_ok=True)
    if not args.dry_run and not _image_present():
        raise SystemExit(f"image {IMAGE} is not built yet; wait for the image build")

    cfg_path = REPO / cfg_rel
    prov = _provenance(cfg_rel, cfg_path, args.dt, args.gap_mode)
    n_requested = len(items)
    done = 0
    stale = 0
    if args.resume:
        items, done, stale = _resume_filter(items, key, out_root_path,
                                            parts_root_path, prov["resume_key"])
        if done:
            _log(f"[{time.strftime('%H:%M:%S')}] {key}: --resume skips {done} "
                 "observations whose recorded config/dt/gap provenance matches")
        if stale:
            _log(f"[{time.strftime('%H:%M:%S')}] {key}: --resume re-runs {stale} "
                 "observations with a stale or unrecorded provenance hash")
    nbint = float(cfg.get("nbint") or 0)
    _log(f"[{time.strftime('%H:%M:%S')}] {key}: {len(items)} observations, "
         f"jobs={args.jobs}, dt={args.dt:.9f} s, gap_mode={args.gap_mode}, "
         f"nbint={cfg.get('nbint')} (interval {args.dt * nbint:.0f} s), "
         f"band {cfg.get('f_min_hz')}-{cfg.get('f_max_hz')} Hz, "
         f"config={cfg_rel}, resume_key={prov['resume_key'][:12]}, dry_run={args.dry_run}")
    if not items:
        _log(f"[{time.strftime('%H:%M:%S')}] {key}: nothing to do")
        return 0
    if args.dry_run:
        def _dry(item: dict) -> str:
            obsid = str(item["obsid"])
            try:
                info = _prepare(key, obsid, args.gap_mode, args.dt,
                                default_n_pcu=cfg.get("default_n_pcu"))
                line = (f"  {obsid}: status=ok bins={info['n_bins']} "
                        f"good={info['n_good']} live={info['live_s']} "
                        f"lc_mb={info['lc_mb']} gtis={info['n_gtis']} "
                        f"rate={info['mean_rate']}")
            except Exception as exc:  # noqa: BLE001
                line = f"  {obsid}: status=error {type(exc).__name__}: {exc}"
            finally:
                shutil.rmtree(SCRATCH_ROOT / key / obsid, ignore_errors=True)
            return line

        n_err = 0
        with cf.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for i, line in enumerate(pool.map(_dry, items), 1):
                if "status=error" in line:
                    n_err += 1
                if "status=error" in line or i % 25 == 0 or i == len(items):
                    _log(line if "status=error" in line
                         else f"    dry-run {i}/{len(items)} errors={n_err}")
        _log(f"[{time.strftime('%H:%M:%S')}] {key}: dry-run {len(items)} observations, "
             f"{n_err} errors")
        return 0

    result: dict[str, dict] = {}
    failures = 0
    t_start = time.time()
    try:
        with cf.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futs = {pool.submit(_process, it, key, cfg_rel, args.gap_mode,
                                args.dt, args.timeout, out_root_path, args.out_root,
                                parts_root_path, prov): it for it in items}
            for i, fut in enumerate(cf.as_completed(futs), 1):
                rec = fut.result()
                result[rec["obsid"]] = rec
                _write_part(key, rec, parts_root_path)
                env = rec.get("envelope") or {}
                state = rec["status"]
                if state == "ok":
                    failures = 0
                    f0 = env.get("frequency_hz")
                    f0s = f"{f0:.3f}" if isinstance(f0, (int, float)) else "nan"
                    _log(f"[{time.strftime('%H:%M:%S')}] {i}/{len(items)} {rec['obsid']} "
                         f"ok bins={rec.get('n_bins')} m={env.get('n_segments')} "
                         f"f0={f0s} Hz det={env.get('detected')} "
                         f"sig={env.get('significance_sigma')} "
                         f"t={rec.get('total_s'):.0f}s (c={rec.get('container_s')}s)")
                else:
                    failures += 1
                    _log(f"[{time.strftime('%H:%M:%S')}] {i}/{len(items)} {rec['obsid']} "
                         f"{state}: {str(rec.get('error', ''))[:300]}")
                    if failures >= 20:
                        raise SystemExit(
                            f"{failures} consecutive failures; stopping at {rec['obsid']}")
                if i % 10 == 0:
                    elapsed = time.time() - t_start
                    rate = elapsed / max(i - done, 1)
                    eta = rate * (len(items) - i)
                    ok = sum(1 for r in result.values() if r["status"] == "ok")
                    _log(f"    progress {i}/{len(items)} ok={ok} err={i - ok} "
                         f"elapsed={elapsed / 60:.1f}min eta={eta / 60:.1f}min")
    except KeyboardInterrupt:
        _log("interrupted")
        return 130
    except ImageMissing as exc:
        _log(f"FATAL {exc}")
        return 3

    elapsed = time.time() - t_start
    ok = sum(1 for r in result.values() if r["status"] == "ok")
    detected = sum(1 for r in result.values()
                   if (r.get("envelope") or {}).get("detected"))
    errors = [r for r in result.values() if r["status"] != "ok"]
    summary = {
        "key": key, "n_requested": n_requested, "n_run": len(result),
        "n_skipped_resume": done, "n_resume_mismatch": stale,
        "n_ok": ok, "n_error": len(errors),
        "n_detected": detected, "jobs": args.jobs, "dt_s": args.dt,
        "gap_mode": args.gap_mode, "config": cfg_rel,
        "provenance": prov,
        "elapsed_s": round(elapsed, 1),
        "errors": [{"obsid": r["obsid"], "status": r["status"],
                    "error": r.get("error")} for r in errors[:200]],
        "finished": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }
    log_dir = REPO / "work" / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    suffix = f"_{args.tag}" if args.tag else ""
    target = log_dir / f"xronos_survey_{key}{suffix}.summary.json"
    target.write_text(json.dumps(summary, indent=2) + "\n")
    _log(f"[{time.strftime('%H:%M:%S')}] DONE {key} ok={ok} err={len(errors)} "
         f"detected={detected} elapsed={elapsed / 60:.1f}min -> {target}")
    return 0 if not errors else 1


if __name__ == "__main__":
    sys.exit(main())
