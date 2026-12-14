"""XSPEC/PyXspec spectral fitting in the official HEASoft container.

This is the containerised XSPEC tool: the adapter loads a real OGIP PHA
spectrum and its response with PyXspec, applies the configured energy filter,
builds the XSPEC model, fits it and reports the fit statistic, the degrees of
freedom, every parameter value with its 1-sigma and 90% confidence interval,
the null-hypothesis probability and optional model fluxes.

The fit *statistic* is chosen from the data, not from habit.  ``cstat``
(Poisson/Cash) assumes that the stored counts are Poisson variates; it is
invalid for a background-subtracted or otherwise fractional spectrum, where
the errors are not sqrt(counts).  When the ``stat`` key is absent the adapter
reads the PHA header and picks:

* ``chi`` with the STAT_ERR column when ``POISSERR = False`` or the COUNTS
  column is not integer (background-subtracted, dead-time corrected or
  otherwise rescaled data);
* ``cstat`` otherwise (raw Poisson counts).

The choice, its reason and a warning are recorded in the output.  ``chi``
null-hypothesis probabilities are computed here as the chi-square survival
function with the fit degrees of freedom, not read from a C-statistic.

XSPEC stays the reference spectral fitter; what changes is where it runs.  The
official NASA/HEASARC image ``heasoft:v6.37.1`` (XSPEC 13.0.1, PyXspec 2.2.0)
is the runtime, built on demand and never by push CI (see
``docs/HEAVY_TOOLS.md``).  The repository is bind-mounted at ``/work``; the
image only supplies XSPEC and Python.

The tool is a *fitter*, not a detector: it never claims a QPO detection and the
envelope keeps ``qpo.detected`` false.  Its scientific use is a real continuum
fit of a real spectrum (e.g. the X-ray spectrum of an AGN), which is exactly
the job the retired XSPEC periodogram placeholder could not do.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

from Tools import common

DEFAULT_IGNORE = "**-3.0 20.0-**"
DEFAULT_STAT = "cstat"
#: Delta chi-square for a 90% confidence interval with one interesting
#: parameter (1 degree of freedom); the XSPEC ``error 2.706`` convention.
DELTA_CHI2_90 = 2.706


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
        parts = parts_of(spec)
    else:
        raise TypeError(
            f"ignore must be a string or a list of strings, not {type(spec).__name__}")
    out: list[str] = []
    for part in parts:
        part = part.strip()
        if part and part not in out:
            out.append(part)
    return out


def parts_of(spec) -> list[str]:
    """Flatten a list/tuple of filter strings, dropping empties."""
    out: list[str] = []
    for item in spec:
        text = str(item).strip()
        if text:
            out.extend(text.replace(",", " ").split())
    return out


def model_expression(cfg: dict) -> str:
    """Return the XSPEC model expression (``powerlaw``, ``tbabs*powerlaw``)."""
    model = cfg.get("model", "powerlaw")
    if not isinstance(model, str) or not model.strip():
        raise ValueError("xspec_fit needs a non-empty `model` string, e.g. \"powerlaw\"")
    return model.strip()


def resolve_path(value, what: str) -> Path:
    """Resolve a repository-relative data path against the repository root."""
    if not value:
        raise ValueError(
            f"xspec_fit needs `{what}` in the config (PHA/response path, "
            "repository-relative, e.g. work/heasoft/3c120_net.pha)")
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


# --------------------------------------------------------------- statistic
def _as_bool(value):
    """Normalise an OGIP logical keyword to True/False/None."""
    if isinstance(value, bool):
        return value
    if value is None:
        return None
    text = str(value).strip().lower()
    if text in ("true", "t", "yes", "y", "1"):
        return True
    if text in ("false", "f", "no", "n", "0"):
        return False
    return None


def spectrum_metadata(path) -> dict:
    """Read the OGIP PHA keywords that decide the fit statistic.

    Returns ``poisserr`` (the POISSERR keyword), ``counts_integer`` (whether
    every COUNTS value is an integer), ``has_stat_err``, the number of channels
    and the exposure.  Any value that cannot be determined is ``None`` so the
    caller can fall back to the conservative default and say so.
    """
    info: dict = {
        "poisserr": None,
        "counts_integer": None,
        "has_stat_err": None,
        "n_channels": None,
        "exposure": None,
        "error": None,
    }
    try:
        import numpy as np
        from astropy.io import fits
    except Exception as exc:  # pragma: no cover - astropy ships in the image
        info["error"] = f"astropy unavailable: {exc}"
        return info
    try:
        with fits.open(str(path), memmap=False) as hdul:
            hdu = None
            for candidate in hdul:
                if candidate.data is not None and getattr(candidate, "columns", None):
                    if "COUNTS" in candidate.data.columns.names:
                        hdu = candidate
                        break
            if hdu is None:
                info["error"] = "no COUNTS column found"
                return info
            header = hdu.header
            info["poisserr"] = _as_bool(header.get("POISSERR"))
            info["exposure"] = float(header.get("EXPOSURE")) if header.get("EXPOSURE") else None
            names = list(hdu.data.columns.names)
            info["has_stat_err"] = "STAT_ERR" in names
            counts = np.asarray(hdu.data["COUNTS"], float)
            info["n_channels"] = int(counts.size)
            if counts.size:
                info["counts_integer"] = bool(
                    np.allclose(counts, np.rint(counts), rtol=0.0, atol=1e-6))
    except Exception as exc:
        info["error"] = f"{type(exc).__name__}: {exc}"
    return info


def statistic_decision(cfg: dict, meta: dict | None = None) -> dict:
    """Decide the XSPEC statistic, honouring an explicit ``stat`` override.

    Automatic mode is scientific, not cosmetic: ``cstat`` is invalid when the
    stored COUNTS are not Poisson (``POISSERR = False``, background-subtracted
    or dead-time corrected spectra).  Such data are fitted with ``chi`` using
    the STAT_ERR column.
    """
    meta = meta or {}
    if "stat" in cfg:
        explicit = cfg["stat"]
        if not isinstance(explicit, str) or not explicit.strip():
            raise ValueError(
                f"`stat` must be a non-empty string when present, e.g. {DEFAULT_STAT!r}; "
                "omit the key to let the tool choose the statistic from the PHA")
        chosen = explicit.strip().lower()
        return {
            "stat": chosen,
            "auto": False,
            "reason": "explicit `stat` in the config",
            "warning": None,
        }

    poisserr = meta.get("poisserr")
    integer = meta.get("counts_integer")
    if poisserr is False:
        chosen = "chi"
        reason = "PHA has POISSERR=False (non-Poisson / fractional counts)"
    elif integer is False:
        chosen = "chi"
        reason = "PHA COUNTS are not integer, so cstat is invalid"
    else:
        chosen = DEFAULT_STAT
        reason = "PHA counts are Poisson (POISSERR=True)"
    warning = None
    if chosen == "chi":
        warning = (
            f"statistic auto-selected: {reason}; fitting with chi and the "
            "STAT_ERR column. cstat assumes Poisson counts and is invalid for "
            "this spectrum.")
        if meta.get("has_stat_err") is False:
            warning += " The PHA has no STAT_ERR column, so XSPEC falls back to sqrt(counts) errors."
    if meta.get("error"):
        warning = (warning + " " if warning else "") + (
            f"Could not read the PHA header ({meta['error']}); "
            f"the statistic default {chosen!r} was used unverified.")
    return {
        "stat": chosen,
        "auto": True,
        "reason": reason,
        "warning": warning,
    }


def statistic_name(cfg: dict, meta: dict | None = None) -> str:
    """Return the XSPEC fit statistic (``cstat``, ``chi``, ``pgstat``)."""
    stat = statistic_decision(cfg, meta)["stat"]
    if not isinstance(stat, str) or not stat.strip():
        raise ValueError(f"`stat` must be a non-empty string, e.g. {DEFAULT_STAT!r}")
    return stat.strip().lower()


# --------------------------------------------------- chi-square probability
def _gammaincc(a: float, x: float) -> float:
    """Regularised upper incomplete gamma Q(a, x) (Numerical Recipes style)."""
    if a <= 0.0:
        raise ValueError("a must be positive")
    if x <= 0.0:
        return 1.0
    if x < a + 1.0:
        return 1.0 - _gser(a, x)
    return _gcf(a, x)


def _gser(a: float, x: float) -> float:
    """Series for the regularised lower incomplete gamma P(a, x)."""
    if x <= 0.0:
        return 0.0
    gln = math.lgamma(a)
    ap = a
    total = 1.0 / a
    delta = total
    for _ in range(1000):
        ap += 1.0
        delta *= x / ap
        total += delta
        if abs(delta) < abs(total) * 1e-15:
            break
    return total * math.exp(-x + a * math.log(x) - gln)


def _gcf(a: float, x: float) -> float:
    """Continued fraction for the regularised upper incomplete gamma Q(a, x)."""
    gln = math.lgamma(a)
    b = x + 1.0 - a
    c = 1e300
    d = 1.0 / b
    h = d
    for i in range(1, 1000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < 1e-300:
            d = 1e-300
        c = b + an / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    return math.exp(-x + a * math.log(x) - gln) * h


def chi2_sf(statistic: float, dof: int) -> float:
    """Survival function of the chi-square distribution: P(chi2 > x; dof)."""
    if dof <= 0:
        raise ValueError("dof must be positive")
    return _gammaincc(0.5 * dof, 0.5 * float(statistic))


def null_hypothesis(stat: str, statistic: float, dof: int, xspec) -> tuple[float | None, str]:
    """Return the null-hypothesis probability and where it came from.

    For chi-square this is the chi-square tail probability with ``dof``
    degrees of freedom (computed here); for cstat/pgstat it is XSPEC's own
    ``Fit.nullhyp``, which is the only meaningful value for those statistics.
    """
    if stat == "chi":
        return chi2_sf(statistic, dof), "chi-square survival function with dof"
    try:
        return float(xspec.Fit.nullhyp), "XSPEC Fit.nullhyp"
    except Exception:
        return None, "unavailable"


# --------------------------------------------------------- parameter plumbing
def _parameter_index_map(model) -> tuple[dict, dict]:
    """Map unqualified and component-qualified parameter names to indices.

    PyXspec exposes every model component as an attribute whose
    ``parameterNames`` lists that component's parameters in order, and the
    parameters are numbered contiguously across components.  Building the map
    from those two facts makes ``"pexrav.norm"`` unambiguous where a bare
    ``"norm"`` collides with the powerlaw or Gaussian normalisation (the
    reflection models need exactly this: pexrav has its own PhoIndex and norm).
    """
    n_par = int(model.nParameters)
    by_name: dict[str, int] = {}
    qualified: dict[str, int] = {}
    index = 0
    for component in list(getattr(model, "componentNames", []) or []):
        try:
            names = list(getattr(model, component).parameterNames)
        except Exception:
            names = []
        for name in names:
            index += 1
            by_name.setdefault(str(name), index)
            qualified[f"{str(component).lower()}.{str(name).lower()}"] = index
    if index != n_par:
        # Defensive fallback for a model object that does not expose its
        # components (older PyXspec): names only, no component-qualified keys.
        by_name = {}
        for i in range(1, n_par + 1):
            by_name.setdefault(model(i).name, i)
        qualified = {}
    return by_name, qualified


def resolve_parameter_index(model, key: str, what: str) -> int:
    """Resolve ``name``, ``component.name`` or a 1-based ``index`` to an index.

    ``component.name`` is matched case-insensitively against the component
    names PyXspec reports (``pexrav.rel_refl``, ``gaussian.norm``).  A bare
    name keeps the historical behaviour and resolves to the first parameter
    with that name; component-qualified names are how a caller disambiguates
    repeated names in a multi-component model.
    """
    n_par = int(model.nParameters)
    key = str(key)
    if key.isdigit():
        index = int(key)
        if not 1 <= index <= n_par:
            raise ValueError(f"{what} index {key} is outside 1..{n_par}")
        return index
    by_name, qualified = _parameter_index_map(model)
    if "." in key:
        component, _, name = key.rpartition(".")
        index = qualified.get(f"{component.lower()}.{name.lower()}")
        if index is not None:
            return index
        key = name  # fall back to the bare name
    if key not in by_name:
        raise ValueError(
            f"{what} names unknown parameter {key!r}; "
            f"model parameters: {sorted(by_name)}")
    return by_name[key]


def apply_param_defaults(model, defaults) -> list[dict]:
    """Set initial parameter values from a ``{name: value}`` mapping.

    Keys may be parameter names (``"PhoIndex"``), component-qualified names
    (``"powerlaw.PhoIndex"``, ``"pexrav.rel_refl"``) or 1-based indices
    (``"1"``).  Values are only starting points: every parameter stays free
    unless XSPEC freezes it.
    """
    if not defaults:
        return []
    if not isinstance(defaults, dict):
        raise ValueError("`param_defaults` must be an object mapping names to numbers")
    applied: list[dict] = []
    for key, value in defaults.items():
        index = resolve_parameter_index(model, key, "param_defaults")
        model(index).values = [float(value)]
        applied.append({"parameter": str(key), "value": float(value)})
    return applied


def apply_freezes(model, freeze) -> list[dict]:
    """Freeze parameters from a ``{name: true}`` mapping.

    Names follow ``apply_param_defaults``: parameter name, component-qualified
    name or 1-based index.  Freezing is what turns e.g. a Gaussian into a
    *narrow* 6.4 keV Fe K-alpha line instead of a continuum-shaped component,
    and what fixes the pexrav/reflect geometry and abundances that a 3-20 keV
    PCA spectrum cannot constrain.
    """
    if not freeze:
        return []
    if not isinstance(freeze, dict):
        raise ValueError("`freeze` must be an object mapping names to booleans")
    applied: list[dict] = []
    for key, value in freeze.items():
        index = resolve_parameter_index(model, key, "freeze")
        model(index).frozen = bool(value)
        applied.append({"parameter": str(key), "frozen": bool(value)})
    return applied


def _error_bounds(par) -> tuple[float | None, float | None, str | None]:
    """Return the (low, high, status) of a PyXspec ``Parameter.error`` tuple."""
    try:
        raw = par.error
    except Exception:
        return None, None, None
    if isinstance(raw, (tuple, list)) and len(raw) >= 2:
        try:
            return float(raw[0]), float(raw[1]), (
                str(raw[2]) if len(raw) > 2 else None)
        except (TypeError, ValueError):
            return None, None, None
    return None, None, None


def parameter_payload(model, free_only_unfrozen: bool = False) -> list[dict]:
    """Collect value, 1-sigma error and 90% confidence interval per parameter."""
    rows: list[dict] = []
    for i in range(1, int(model.nParameters) + 1):
        par = model(i)
        values = [float(v) for v in par.values]
        sigma = None
        try:
            if par.sigma:
                sigma = float(par.sigma)
        except Exception:
            sigma = None
        low, high, status = _error_bounds(par)
        ci = None
        if low is not None and high is not None and (low or high):
            ci = {"low": low, "high": high, "status": status}
        rows.append({
            "index": i,
            "name": par.name,
            "unit": getattr(par, "unit", None),
            "value": values[0] if values else None,
            "sigma": sigma,
            "ci90": ci,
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


def free_parameter_indices(model) -> list[int]:
    """1-based indices of the parameters that are not frozen.

    The 90% confidence search is run only on these: scanning frozen
    parameters is wasted work, and for a convolution model such as
    ``reflect`` it is what made the search take minutes.
    """
    return [i for i in range(1, int(model.nParameters) + 1)
            if not model(i).frozen]


def noticed_bins(spec) -> int | None:
    """Number of noticed (fitted) channels, when PyXspec exposes it."""
    try:
        noticed = spec.noticed
        return int(sum(1 for flag in noticed if flag))
    except Exception:
        return None


# --------------------------------------------------------------------- fluxes
def model_fluxes(xspec, spec, ranges) -> dict:
    """Model fluxes over ``ranges`` (``["3.0 10.0", ...]``), absorbed."""
    out: dict[str, dict] = {}
    for energy_range in ranges:
        entry: dict = {"erg_cm2_s": None, "photon_cm2_s": None,
                       "error": None, "note": "absorbed model flux"}
        try:
            xspec.AllModels.calcFlux(energy_range)
            values = [float(v) for v in spec.flux]
            if len(values) >= 4:
                entry["erg_cm2_s"] = values[0]
                entry["photon_cm2_s"] = values[3]
            elif values:
                entry["erg_cm2_s"] = values[0]
            try:
                xspec.AllModels.calcFlux(f"{energy_range} err")
                values = [float(v) for v in spec.flux]
                if len(values) >= 6 and values[1] and values[2] and values[0]:
                    entry["error"] = {
                        "low": values[1] - values[0],
                        "high": values[2] - values[0],
                        "delta_chi2": 1.0,
                    }
            except Exception as exc:
                entry["error"] = f"error search failed: {type(exc).__name__}: {exc}"
        except Exception as exc:
            entry["error"] = f"{type(exc).__name__}: {exc}"
        out[energy_range] = entry
    return out


def unabsorbed_powerlaw_flux(model, energy_range: str) -> dict | None:
    """Analytic intrinsic powerlaw flux between two energies (keV).

    The powerlaw component is ``A E**-Gamma`` photons/cm**2/s/keV; the
    unabsorbed energy flux is 1.602e-9 * A * integral(E**(1-Gamma)) dE.
    Returns ``None`` unless the model has a pure ``powerlaw`` component.

    The normalisation is the ``norm`` parameter *inside the same component*
    as ``PhoIndex``.  Reading the parameter after the first ``PhoIndex`` is
    only correct for ``powerlaw``: in ``cutoffpl`` the next parameter is
    ``HighECut`` and in ``pexrav`` it is ``foldE``, so the old lookup returned
    a flux four orders of magnitude too large for those models.  Models whose
    continuum is an exponentially cut-off powerlaw (``cutoffpl``, ``pexrav``)
    have no pure powerlaw component; their intrinsic flux is not given by
    this analytic formula and the function returns ``None``.
    """
    try:
        components = [str(c).lower()
                      for c in (getattr(model, "componentNames", []) or [])]
    except Exception:
        components = []
    if "powerlaw" not in components:
        return None
    try:
        index = resolve_parameter_index(model, "powerlaw.PhoIndex",
                                        "unabsorbed flux")
        norm_index = resolve_parameter_index(model, "powerlaw.norm",
                                             "unabsorbed flux")
    except ValueError:
        return None
    gamma = float(model(index).values[0])
    norm = float(model(norm_index).values[0])
    try:
        lo, hi = (float(x) for x in energy_range.split()[:2])
    except Exception:
        return None
    if abs(2.0 - gamma) < 1e-6:
        integral = math.log(hi / lo)
    else:
        integral = (hi ** (2.0 - gamma) - lo ** (2.0 - gamma)) / (2.0 - gamma)
    flux = 1.602e-9 * norm * integral
    return {
        "erg_cm2_s": flux,
        "photon_cm2_s": norm * (
            math.log(hi / lo) if abs(1.0 - gamma) < 1e-6
            else (hi ** (1.0 - gamma) - lo ** (1.0 - gamma)) / (1.0 - gamma)),
        "gamma": gamma,
        "note": "intrinsic (unabsorbed) powerlaw component only",
    }


def line_equivalent_width(xspec, spec, model) -> dict | None:
    """Equivalent width of a Gaussian line component, in keV and eV.

    The line flux is the fitted Gaussian normalisation (photons/cm**2/s); the
    continuum density at the line energy is measured with the line
    normalisation temporarily set to zero, so absorption is included.
    """
    line_energy_index = None
    for i in range(1, int(model.nParameters) + 1):
        if model(i).name == "LineE":
            line_energy_index = i
            break
    if line_energy_index is None:
        return None
    sigma_index = None
    for i in range(line_energy_index, int(model.nParameters) + 1):
        if model(i).name in ("Sigma", "SigmaE"):
            sigma_index = i
            break
    if sigma_index is None:
        return None
    norm_index = sigma_index + 1
    energy = float(model(line_energy_index).values[0])
    line_norm = float(model(norm_index).values[0])
    if line_norm <= 0 or energy <= 0:
        return None
    lo, hi = max(energy * 0.85, 0.1), energy * 1.15
    try:
        model(norm_index).values = [0.0]
        xspec.AllModels.calcFlux(f"{lo} {hi}")
        photons = float(spec.flux[3])
    except Exception:
        return None
    finally:
        model(norm_index).values = [line_norm]
    density = photons / (hi - lo)
    if density <= 0:
        return None
    ew_kev = line_norm / density
    return {
        "line_energy_kev": energy,
        "line_flux_photon_cm2_s": line_norm,
        "continuum_density_photon_cm2_s_kev": density,
        "equivalent_width_kev": ew_kev,
        "equivalent_width_ev": 1000.0 * ew_kev,
    }


def run(lc, meta, cfg, warnings):
    xspec = _import_xspec()
    out = Path(cfg["_out"]).resolve()

    pha = require_file(resolve_path(cfg.get("pha"), "pha"), "PHA spectrum")
    rsp = require_file(resolve_path(cfg.get("rsp"), "rsp"), "response (RMF/ARF)")
    ignore = parse_ignore(cfg.get("ignore", DEFAULT_IGNORE))
    expression = model_expression(cfg)
    pha_meta = spectrum_metadata(pha)
    decision = statistic_decision(cfg, pha_meta)
    stat = decision["stat"]
    if decision["warning"]:
        warnings.append(decision["warning"])
    if not decision["auto"] and stat == "cstat" and pha_meta.get("poisserr") is False:
        warnings.append(
            "explicit stat=cstat on a POISSERR=False spectrum: cstat assumes "
            "Poisson counts and the resulting statistic is not a valid "
            "goodness-of-fit measure. Use chi with STAT_ERR instead.")

    systematic = float(cfg.get("systematic", 0.0) or 0.0)
    flux_ranges = cfg.get("flux_ranges", ["3.0 10.0"])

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
    applied_freezes = apply_freezes(model, cfg.get("freeze"))

    xspec.Fit.statMethod = stat
    xspec.Fit.query = "no"          # never block on "Number of trials exceeded?"
    xspec.Fit.nIterations = 200
    if systematic:
        xspec.AllModels.systematic = systematic
    try:
        xspec.Fit.perform()
    except Exception as exc:
        raise RuntimeError(
            f"XSPEC fit of {expression!r} on {pha.name} did not run: {exc}") from exc

    statistic = float(xspec.Fit.statistic)
    dof = int(xspec.Fit.dof)
    null_hyp, null_source = null_hypothesis(stat, statistic, dof, xspec)

    ci_warning = None
    if cfg.get("confidence", True) is False:
        warnings.append(
            "90% confidence intervals skipped by config (confidence=false); "
            "the covariance 1-sigma errors are still reported")
    else:
        free_indices = free_parameter_indices(model)
        try:
            if free_indices:
                xspec.Fit.error(
                    f"{DELTA_CHI2_90} " + " ".join(str(i) for i in free_indices))
        except Exception as exc:
            ci_warning = (
                "90% confidence interval search (XSPEC `error 2.706`) failed: "
                f"{type(exc).__name__}: {exc}; only the covariance 1-sigma errors "
                "are reported")
            warnings.append(ci_warning)

    parameters = parameter_payload(model)
    flux_entries = model_fluxes(xspec, spec, flux_ranges)
    unabsorbed = unabsorbed_powerlaw_flux(model, flux_ranges[0]) if flux_ranges else None
    line_ew = line_equivalent_width(xspec, spec, model)

    payload = {
        "pha": _relative_to_root(pha),
        "rsp": _relative_to_root(rsp),
        "model": expression,
        "stat": stat,
        "stat_selection": {
            "chosen": stat,
            "auto": decision["auto"],
            "reason": decision["reason"],
            "pha_poisserr": pha_meta.get("poisserr"),
            "counts_integer": pha_meta.get("counts_integer"),
            "stat_err_column": pha_meta.get("has_stat_err"),
            "warning": decision["warning"],
        },
        "systematic": systematic,
        "ignore": ignore,
        "n_points": noticed_bins(spec),
        "statistic": statistic,
        "dof": dof,
        "statistic_per_dof": (statistic / dof) if dof else None,
        "null_hypothesis_probability": null_hyp,
        "null_hypothesis_source": null_source,
        "xspec": xspec_version(xspec),
        "param_defaults": applied_defaults,
        "frozen": applied_freezes,
        "parameters": parameters,
        "fluxes": flux_entries,
        "unabsorbed_flux": unabsorbed,
        "line_equivalent_width": line_ew,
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
    common.run_main("xspec_fit", run, description=__doc__, version="1.1",
                    require_lc=False)


if __name__ == "__main__":
    main()
