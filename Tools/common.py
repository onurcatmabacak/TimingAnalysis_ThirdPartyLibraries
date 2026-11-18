"""Shared machinery for every tool runner in ``Tools/``.

A tool is a thin, auditable adapter: it reads the canonical light curve, runs
one published method, and writes a fixed result envelope.  The envelope is what
makes a comparison possible; a tool that cannot fill a field must say so with
``null`` rather than invent a number.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import resource
import sys
import time
import traceback
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

SCHEMA_VERSION = "1.0"
ROOT = Path(__file__).resolve().parents[1]


# --------------------------------------------------------------------- runtime
def _rss_mb() -> float:
    try:
        return float(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss) / 1024.0
    except Exception:
        return float("nan")


class Timer:
    def __init__(self):
        self.t0 = time.perf_counter()
        self.cpu0 = time.process_time()

    def stop(self) -> dict:
        return {
            "wall_time_s": round(time.perf_counter() - self.t0, 4),
            "cpu_time_s": round(time.process_time() - self.cpu0, 4),
            "max_rss_mb": round(_rss_mb(), 1),
        }


# ---------------------------------------------------------------- light curves
@dataclass
class LightCurve:
    time: np.ndarray
    rate: np.ndarray
    error: np.ndarray | None = None
    meta: dict = field(default_factory=dict)
    source_key: str = "unknown"

    def __len__(self) -> int:
        return int(self.time.size)

    @property
    def dt(self) -> float:
        return float(self.meta.get("dt_median_s") or np.median(np.diff(self.time)))

    @property
    def duration(self) -> float:
        return float(self.time[-1] - self.time[0])

    @property
    def regular(self) -> bool:
        if self.time.size < 3:
            return False
        d = np.diff(self.time)
        return bool(np.allclose(d, np.median(d), rtol=0.02, atol=1e-9))

    def counts(self) -> np.ndarray:
        """Return binned counts if the canonical product kept them."""
        if "counts" in self.meta and self.meta["counts"] is not None:
            return np.asarray(self.meta["counts"], float)
        dt = self.dt
        return np.maximum(self.rate * dt, 0.0)

    def freq_range(self, fmin: float | None = None, fmax: float | None = None) -> tuple[float, float]:
        t = self.time
        baseline = max(self.duration, self.dt)
        f_min = fmin if fmin is not None else 1.0 / baseline
        if fmax is not None:
            f_max = fmax
        else:
            # Nyquist for regular data, inverse median spacing for uneven data.
            f_max = 0.5 / self.dt
        f_min = max(f_min, 1.0 / baseline)
        f_max = min(f_max, 0.5 / self.dt)
        if not (0 < f_min < f_max):
            raise ValueError(f"invalid frequency range {f_min}..{f_max} for dt={self.dt}")
        return float(f_min), float(f_max)


def _column(table, names):
    for n in names:
        if n in table.colnames:
            return np.asarray(table[n], dtype=float)
    return None


def read_lightcurve(path: str | Path) -> LightCurve:
    """Read the canonical prepared FITS light curve (or a compatible one)."""
    from astropy.table import Table

    path = Path(path)
    table = Table.read(path)
    t = _column(table, ["TIME", "time", "MJD", "mjd"])
    r = _column(table, ["RATE", "rate", "COUNTS", "counts", "FLUX", "flux"])
    e = _column(table, ["ERROR", "error", "ERR", "err", "FLUX_ERR", "flux_err"])
    if t is None or r is None:
        raise ValueError(f"{path}: no TIME/RATE columns in {table.colnames}")
    meta = {}
    for k in table.meta:
        try:
            meta[k.lower()] = table.meta[k]
        except Exception:
            pass
    for k, v in meta.items():
        if isinstance(v, np.generic):
            meta[k] = v.item()
    gti = None
    try:
        from astropy.io import fits
        with fits.open(path, memmap=True) as hdul:
            if "GTI" in [h.name for h in hdul]:
                g = hdul["GTI"].data
                gti = [(float(a), float(b)) for a, b in zip(g["START"], g["STOP"])]
    except Exception:
        gti = None
    if gti:
        meta["gti"] = gti
    return LightCurve(time=np.asarray(t, float), rate=np.asarray(r, float),
                      error=None if e is None else np.asarray(e, float), meta=meta,
                      source_key=path.parent.name)


def read_product(path: str | Path) -> dict:
    p = Path(path)
    if p.is_dir():
        p = p / "product.json"
    return json.loads(p.read_text())


def load_inputs(lc_path: str, product_path: str | None) -> tuple[LightCurve, dict]:
    lc = read_lightcurve(lc_path)
    meta = read_product(product_path) if product_path and Path(product_path).exists() else {}
    for k, v in meta.items():
        lc.meta.setdefault(k, v)
    lc.source_key = meta.get("key", Path(lc_path).parent.name)
    return lc, meta


# ------------------------------------------------------------------- envelope
def segment(x, max_points: int, *, center: bool = True):
    """Take a contiguous segment, never a decimation.

    Decimating a light curve lowers its Nyquist frequency and can silently
    delete the QPO being searched for.  A contiguous segment preserves the
    sampling and therefore the search band.
    """
    x = [a for a in x if a is not None]
    n = len(x[0])
    if n <= max_points:
        return (*x, 1)
    start = max(0, (n - max_points) // 2) if center else 0
    sl = slice(start, start + max_points)
    return (*[a[sl] for a in x], 1)


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def source_block(lc: LightCurve | None, meta: dict) -> dict:
    if lc is None:
        lc_duration = float(meta.get("duration_s") or 0.0)
        lc_n = int(meta.get("n_points") or 0)
        lc_dt = float(meta.get("sampling_s") or 0.0)
        lc_regular = bool(meta.get("regular_sampling", False))
    else:
        lc_duration = float(lc.duration)
        lc_n = int(len(lc))
        lc_dt = float(np.median(np.diff(lc.time))) if len(lc) > 1 else 0.0
        lc_regular = bool(lc.regular)
    return {
        "key": meta.get("key", lc.source_key if lc is not None else "unknown"),
        "name": meta.get("name"),
        "class": meta.get("class"),
        "subclass": meta.get("subclass"),
        "band": meta.get("band"),
        "instrument": meta.get("instrument"),
        "obs_id": meta.get("obs_id"),
        "energy_range_kev": meta.get("energy_range_kev"),
        "duration_s": lc_duration,
        "baseline_s": float(meta.get("baseline_s") or lc_duration),
        "n_points": lc_n,
        "sampling_s": lc_dt,
        "regular_sampling": lc_regular,
        "gapped_regular": bool(meta.get("gapped_regular", False)),
        "n_gti": meta.get("n_gti"),
        "gap_fraction": meta.get("gap_fraction"),
        "barycentric": meta.get("barycentric", False),
        "reference": meta.get("reference"),
        "expected_qpo_hz": meta.get("expected_qpo_hz"),
    }


def tool_block(name: str, registry_entry=None, version: str | None = None) -> dict:
    return {
        "name": name,
        "version": version,
        "family": getattr(registry_entry, "family", None),
        "licence": getattr(registry_entry, "licence", None),
        "source_url": getattr(registry_entry, "source_url", None),
        "status": getattr(registry_entry, "status", None),
        "third_party": bool(getattr(registry_entry, "status", "") in {"local", "docker", "external"}),
    }


def make_result(*, tool: str, lc: LightCurve, meta: dict, method: dict,
                qpo: dict, model: dict, performance: dict, warnings: list[str],
                artifacts: dict, registry_entry=None, version: str | None = None,
                config: dict | None = None) -> dict:
    return {
        "schema_version": SCHEMA_VERSION,
        "status": "ok",
        "source": source_block(lc, meta),
        "tool": tool_block(tool, registry_entry, version),
        "method": method,
        "qpo": qpo,
        "model": model,
        "performance": {**performance, "threads": int(os.environ.get("OMP_NUM_THREADS", 1) or 1)},
        "warnings": list(warnings),
        "artifacts": artifacts,
        "config": config or {},
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "platform": platform.platform(),
            "host": platform.node(),
        },
    }


def write_result(out_dir: str | Path, result: dict) -> Path:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    p = out / "qpo_summary.json"
    p.write_text(json.dumps(json_safe(result), indent=2, sort_keys=True) + "\n")
    return p


def json_safe(obj):
    if isinstance(obj, dict):
        return {str(k): json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [json_safe(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj) if np.isfinite(obj) else None
    if isinstance(obj, np.ndarray):
        return json_safe(obj.tolist())
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, Path):
        return str(obj)
    return obj


# ------------------------------------------------------------------ artefacts
def save_series(out_dir: Path, name: str, columns: dict, fmt: str = "csv") -> str:
    """Write a named table and return the relative artefact path."""
    out_dir.mkdir(parents=True, exist_ok=True)
    if fmt == "csv":
        keys = list(columns)
        n = len(columns[keys[0]])
        with open(out_dir / f"{name}.csv", "w") as fh:
            fh.write(",".join(keys) + "\n")
            for i in range(n):
                fh.write(",".join(
                    (f"{float(columns[k][i]):.10g}" if np.isfinite(float(columns[k][i])) else "nan")
                    for k in keys) + "\n")
        return f"{name}.csv"
    np.savez(out_dir / f"{name}.npz", **{k: np.asarray(v) for k, v in columns.items()})
    return f"{name}.npz"


def plot_periodogram(out_dir: Path, freq, power, best_freq=None, *, name="periodogram",
                     ylabel="Power", xlabel="Frequency [Hz]", model=None, xlim=None) -> str | None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7.2, 4.0), dpi=140)
        ax.plot(freq, power, lw=0.7, color="#334155")
        if model is not None:
            ax.plot(freq, model, lw=1.2, color="#dc2626", alpha=0.85)
        if best_freq is not None:
            ax.axvline(best_freq, color="#0ea5e9", lw=1.0, ls="--", alpha=0.9)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        if xlim:
            ax.set_xlim(*xlim)
        ax.grid(alpha=0.2, lw=0.4)
        fig.tight_layout()
        fig.savefig(out_dir / f"{name}.png")
        plt.close(fig)
        return f"{name}.png"
    except Exception:
        return None


# ---------------------------------------------------------------------- CLI
def cli(description: str, require_lc: bool = True) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=description)
    p.add_argument("--lc", required=require_lc, default=None,
                   help="prepared light curve (FITS)")
    p.add_argument("--product", default=None, help="prepared product.json")
    p.add_argument("--out", required=True, help="output directory")
    p.add_argument("--config", default=None, help="JSON config for this tool")
    p.add_argument("--name", default=None, help="tool name override (for wrappers)")
    return p.parse_args()


def load_config(path: str | None) -> dict:
    if not path:
        return {}
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(
            f"config not found inside the container: {p}. "
            "Pass a repository-relative path (only /work is mounted).")
    return json.loads(p.read_text())


def run_main(tool_name: str, main_fn, *, description: str, version: str | None = None,
             require_lc: bool = True):
    """Standard entry point: run, time, envelope, and never lose a failure.

    Analysis tools are container-only.  The orchestrator sets
    ``QPO_IN_CONTAINER=1``; a host invocation is refused rather than silently
    producing a result against the wrong dependency stack.
    """
    if os.environ.get("QPO_IN_CONTAINER") != "1":
        raise SystemExit(
            "Refusing to run an analysis tool on the host. "
            "Use: python pipeline/run_tools.py --source KEY --tools "
            f"{tool_name}  (Docker-only).")
    args = cli(description, require_lc=require_lc)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    cfg = load_config(args.config)
    cfg["_out"] = str(out)
    warnings: list[str] = []
    timer = Timer()
    from pipeline.tool_registry import BY_NAME

    entry = BY_NAME.get(tool_name)
    try:
        if args.lc:
            lc, meta = load_inputs(args.lc, args.product)
        else:
            lc = None
            meta = read_product(args.product) if args.product and Path(args.product).exists() else {}
        payload = main_fn(lc, meta, cfg, warnings)
        result = make_result(
            tool=tool_name, lc=lc, meta=meta, registry_entry=entry, version=version,
            method=payload["method"], qpo=payload["qpo"], model=payload["model"],
            performance={**timer.stop(), "intra_object_parallel": getattr(entry, "intra_object_parallel", False)},
            warnings=warnings + ([] if payload.get("warnings") is warnings
                                 else payload.get("warnings", [])),
            artifacts=payload.get("artifacts", {}), config=cfg,
        )
    except Exception as exc:  # a failed tool must not kill a batch
        lc, meta = None, {}
        traceback.print_exc()
        try:
            from astropy.table import Table
            if not args.lc:
                raise FileNotFoundError("no light curve supplied")
            tbl = Table.read(args.lc)
            t = np.asarray(tbl["TIME"], float)
            r = np.asarray(tbl["RATE"], float)
            lc = LightCurve(t, r, meta={})
        except Exception:
            lc = LightCurve(np.array([0.0, 1.0]), np.array([0.0, 1.0]), meta={})
        result = make_result(
            tool=tool_name, lc=lc, meta=meta, registry_entry=entry, version=version,
            method={"name": "failed", "description": description},
            qpo={"detected": False, "n_candidates": 0, "best": None, "candidates": []},
            model={"comparison": {"error": str(exc)}},
            performance={**timer.stop(), "intra_object_parallel": False},
            warnings=[f"tool failed: {type(exc).__name__}: {exc}"],
            artifacts={}, config=cfg,
        )
        result["status"] = "error"
    write_result(out, result)
    print(json.dumps(json_safe(result), indent=2)[:1200])
    return result


# ------------------------------------------------------------- version helper
def package_version(name: str) -> str | None:
    try:
        from importlib.metadata import version
        return version(name)
    except Exception:
        return None
