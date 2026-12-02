"""XSPEC/PyXspec spectral fitting in the official HEASoft container.

This is the containerised XSPEC tool: the adapter loads a real OGIP PHA
spectrum and its response with PyXspec, applies the configured energy filter,
builds the XSPEC model, fits it and reports the fit statistic, the degrees of
freedom and every parameter value with its 1-sigma error.

XSPEC stays the reference spectral fitter; what changes is where it runs.  The
official NASA/HEASARC image ``heasoft:v6.37.1`` (XSPEC 13.0.1, PyXspec 2.2.0)
is the runtime, built on demand and never by push CI (see
``docs/HEAVY_TOOLS.md``).  The repository is bind-mounted at ``/work``; the
image only supplies XSPEC and Python.

The tool is a *fitter*, not a detector: it never claims a QPO detection and the
envelope keeps ``qpo.detected`` false.  Its scientific use is a continuum fit
of a real spectrum (e.g. the soft X-ray spectrum of an AGN or an LMXB), which
is exactly the job the retired XSPEC periodogram placeholder could not do.
"""
from __future__ import annotations

import json
from pathlib import Path

from Tools import common

DEFAULT_IGNORE = "**-3.0 20.0-**"
DEFAULT_STAT = "cstat"


def _import_xspec():
    """Import PyXspec lazily so the module stays importable on the host."""
    try:
        import xspec  # noqa: F401  (PyXspec 2.2.0, XSPEC 13.0.1)
    except Exception as exc:  # pragma: no cover - only exercised inside the image
        raise RuntimeError(
            "PyXspec is not importable. This tool must run inside the official "
            "HEASoft image (heasoft:v6.37.1), where HEADAS/lib/python is already "
            "on PYTHONPATH and HEADAS/lib on LD_LIBRARY_PATH. "
            f"Underlying error: {exc}") from exc
    return xspec


def parse_ignore(spec) -> list[str]:
    """Normalise the config ``ignore`` entry into XSPEC filter arguments.

    Accepts a single XSPEC string (``"**-3.0 20.0-**"``, comma or space
    separated), a list of ranges, or ``None``.  The order is preserved and
    duplicates are dropped so the filter is deterministic.
    """
    if spec is None:
        return []
    if isinstance(spec, str):
        parts = spec.replace(",", " ").split()
    elif isinstance(spec, (list, tuple)):
        parts = [str(p) for p in spec]
    else:
        raise TypeError(
            f"ignore must be a string or a list of strings, not {type(spec).__name__}")
    out: list[str] = []
    for part in parts:
        part = part.strip()
        if part and part not in out:
            out.append(part)
    return out


def model_expression(cfg: dict) -> str:
    """Return the XSPEC model expression (``powerlaw``, ``tbabs*powerlaw``)."""
    model = cfg.get("model", "powerlaw")
    if not isinstance(model, str) or not model.strip():
        raise ValueError("xspec_fit needs a non-empty `model` string, e.g. \"powerlaw\"")
    return model.strip()


def statistic_name(cfg: dict) -> str:
    """Return the XSPEC fit statistic (``cstat``, ``chi``, ``pgstat``)."""
    stat = cfg.get("stat", DEFAULT_STAT)
    if not isinstance(stat, str) or not stat.strip():
        raise ValueError(f"`stat` must be a non-empty string, e.g. {DEFAULT_STAT!r}")
    return stat.strip().lower()


def resolve_path(value, what: str) -> Path:
    """Resolve a repository-relative data path against the repository root."""
    if not value:
        raise ValueError(
            f"xspec_fit needs `{what}` in the config (PHA/response path, "
            "repository-relative, e.g. work/heasoft/b2.pha)")
    path = Path(str(value))
    return path if path.is_absolute() else common.ROOT / path


def require_file(path: Path, what: str) -> Path:
    """Fail with a clear message when a PHA/response file is missing."""
    if not path.exists():
        raise FileNotFoundError(
            f"xspec_fit: {what} not found: {path}. The config keys `pha` and "
            "`rsp` are repository-relative and only /work is mounted inside the "
            "container.")
    if not path.is_file():
        raise FileNotFoundError(f"xspec_fit: {what} is not a file: {path}")
    return path


def _relative_to_root(path: Path) -> str:
    try:
        return str(path.relative_to(common.ROOT))
    except ValueError:
        return str(path)


def apply_param_defaults(model, defaults) -> list[dict]:
    """Set initial parameter values from a ``{name: value}`` mapping.

    Keys may be parameter names (``"PhoIndex"``), component-qualified names
    (``"powerlaw.PhoIndex"``) or 1-based indices (``"1"``).  Values are only
    starting points: every parameter stays free unless XSPEC freezes it.
    """
    if not defaults:
        return []
    if not isinstance(defaults, dict):
        raise ValueError("`param_defaults` must be an object mapping names to numbers")
    n_par = int(model.nParameters)
    by_name: dict[str, int] = {}
    for i in range(1, n_par + 1):
        by_name.setdefault(model(i).name, i)
    applied: list[dict] = []
    for key, value in defaults.items():
        key = str(key)
        if key.isdigit():
            index = int(key)
            if not 1 <= index <= n_par:
                raise ValueError(f"param_defaults index {key} is outside 1..{n_par}")
        else:
            name = key.split(".")[-1]
            if name not in by_name:
                raise ValueError(
                    f"param_defaults names unknown parameter {key!r}; "
                    f"model parameters: {sorted(by_name)}")
            index = by_name[name]
        model(index).values = [float(value)]
        applied.append({"parameter": key, "value": float(value)})
    return applied


def parameter_payload(model) -> list[dict]:
    """Collect name, value and 1-sigma error for every XSPEC parameter."""
    rows: list[dict] = []
    for i in range(1, int(model.nParameters) + 1):
        par = model(i)
        values = [float(v) for v in par.values]
        sigma = None
        try:
            if par.sigma:
                sigma = float(par.sigma)
            elif par.error:
                sigma = float(par.error)
        except Exception:
            sigma = None
        rows.append({
            "index": i,
            "name": par.name,
            "unit": getattr(par, "unit", None),
            "value": values[0] if values else None,
            "sigma": sigma,
            "frozen": bool(getattr(par, "frozen", False)),
        })
    return rows


def xspec_version(xspec) -> dict | None:
    """Return the PyXspec and XSPEC versions when the module exposes them."""
    try:
        pyxspec, xspec_ver = xspec.Xset.version
    except Exception:
        return None
    return {"pyxspec": str(pyxspec), "xspec": str(xspec_ver)}


def noticed_bins(spec) -> int | None:
    """Number of noticed (fitted) channels, when PyXspec exposes it."""
    try:
        noticed = spec.noticed
        return int(sum(1 for flag in noticed if flag))
    except Exception:
        return None


def run(lc, meta, cfg, warnings):
    xspec = _import_xspec()
    out = Path(cfg["_out"]).resolve()

    pha = require_file(resolve_path(cfg.get("pha"), "pha"), "PHA spectrum")
    rsp = require_file(resolve_path(cfg.get("rsp"), "rsp"), "response (RMF/ARF)")
    ignore = parse_ignore(cfg.get("ignore", DEFAULT_IGNORE))
    expression = model_expression(cfg)
    stat = statistic_name(cfg)

    xspec.AllData.clear()
    try:
        spec = xspec.Spectrum(str(pha))
        spec.response = str(rsp)
    except Exception as exc:
        raise RuntimeError(
            f"XSPEC could not load spectrum {pha} with response {rsp}: {exc}") from exc
    for xspec_ignore in ignore:
        spec.ignore(xspec_ignore)

    try:
        model = xspec.Model(expression)
    except Exception as exc:
        raise RuntimeError(
            f"XSPEC could not build model {expression!r}. The official image ships "
            "no model data; use Tools/heasoft/fetch_model_data.sh for models that "
            f"need a data file (powerlaw and tbabs are analytic). Error: {exc}") from exc

    applied_defaults = apply_param_defaults(model, cfg.get("param_defaults"))

    xspec.Fit.statMethod = stat
    try:
        xspec.Fit.perform()
    except Exception as exc:
        raise RuntimeError(
            f"XSPEC fit of {expression!r} on {pha.name} did not run: {exc}") from exc

    statistic = float(xspec.Fit.statistic)
    dof = int(xspec.Fit.dof)
    test_statistic = None
    null_hyp = None
    try:
        test_statistic = float(xspec.Fit.testStatistic)
        null_hyp = float(xspec.Fit.nullhyp)
    except Exception:
        pass

    payload = {
        "pha": _relative_to_root(pha),
        "rsp": _relative_to_root(rsp),
        "model": expression,
        "stat": stat,
        "ignore": ignore,
        "n_points": noticed_bins(spec),
        "statistic": statistic,
        "dof": dof,
        "statistic_per_dof": (statistic / dof) if dof else None,
        "test_statistic": test_statistic,
        "null_hypothesis_probability": null_hyp,
        "xspec": xspec_version(xspec),
        "param_defaults": applied_defaults,
        "parameters": parameter_payload(model),
    }
    (out / "xspec_fit.json").write_text(
        json.dumps(common.json_safe(payload), indent=2) + "\n")
    art = {"xspec_fit": "xspec_fit.json"}

    if payload["n_points"] is not None and len(payload["parameters"]) >= payload["n_points"]:
        warnings.append("the model has at least as many parameters as noticed bins")

    return {
        "method": {
            "name": "XSPEC (PyXspec) spectral fit",
            "family": "spectral_fit",
            "model": expression,
            "statistic": stat,
            "significance": "fit statistic only; this tool fits a spectrum and does not search for a QPO",
        },
        "qpo": {"detected": False, "n_candidates": 0, "best": None, "candidates": []},
        "model": {
            "spectral_fit": payload,
            "comparison": {
                "note": "single-spectrum XSPEC fit, not a QPO detection",
                "statistic_per_dof": payload["statistic_per_dof"],
            },
        },
        "artifacts": art,
        "warnings": warnings,
    }


def main():
    common.run_main("xspec_fit", run, description=__doc__, version="1.0",
                    require_lc=False)


if __name__ == "__main__":
    main()
