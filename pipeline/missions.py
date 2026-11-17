"""Mission-specific PI-channel calibration and energy defaults.

Event files normally carry a ``PI`` column but not always an ``EBOUNDS``
extension.  Guessing is not acceptable for production timing: a wrong PI scale
silently selects the wrong photons.  This module provides the small set of
well-established channel widths and refuses to guess otherwise.

References: the values are the standard channel-to-energy conversions documented
by the missions (NICER 0.01 keV/channel, XMM-Newton PI in eV, NuSTAR
0.04 keV/channel, Swift XRT 0.01 keV/channel).  A manifest can always override
``pi_scale_kev``; ``EBOUNDS`` takes precedence over both.
"""
from __future__ import annotations

MISSIONS = {
    "nicer": {
        "pi_scale_kev": 0.01,
        "energy_min_kev": 0.2, "energy_max_kev": 12.0,
        "note": "NICER PI is 10 eV per channel",
    },
    "xmm": {
        "pi_scale_kev": 0.001,
        "energy_min_kev": 0.2, "energy_max_kev": 15.0,
        "note": "XMM-Newton EPIC PI is energy in eV",
    },
    "xmm-newton": {
        "pi_scale_kev": 0.001,
        "energy_min_kev": 0.2, "energy_max_kev": 15.0,
        "note": "XMM-Newton EPIC PI is energy in eV",
    },
    "nustar": {
        "pi_scale_kev": 0.04,
        "energy_min_kev": 3.0, "energy_max_kev": 79.0,
        "note": "NuSTAR PI is 40 eV per channel",
    },
    "swift": {
        "pi_scale_kev": 0.01,
        "energy_min_kev": 0.2, "energy_max_kev": 10.0,
        "note": "Swift XRT PI is ~10 eV per channel",
    },
    "swift-xrt": {
        "pi_scale_kev": 0.01,
        "energy_min_kev": 0.2, "energy_max_kev": 10.0,
        "note": "Swift XRT PI is ~10 eV per channel",
    },
    # Deliberately no defaults: these require EBOUNDS or an explicit override.
    "rxte": {"pi_scale_kev": None, "note": "RXTE PCA PI scale is response-dependent; use EBOUNDS or pi_scale_kev"},
    "hxmt": {"pi_scale_kev": None, "note": "Insight-HXMT PI scale is instrument-dependent; use EBOUNDS or pi_scale_kev"},
    "chandra": {"pi_scale_kev": None, "note": "Chandra PI scale is instrument-dependent; use EBOUNDS or pi_scale_kev"},
}


def normalize(name: str | None) -> str | None:
    if not name:
        return None
    return str(name).strip().lower().replace(" ", "-").replace("_", "-")


def get(name: str | None) -> dict:
    key = normalize(name)
    if not key:
        return {}
    return MISSIONS.get(key, {})


def pi_scale_kev(name: str | None) -> float | None:
    scale = get(name).get("pi_scale_kev")
    return float(scale) if scale else None


def energy_defaults(name: str | None, cfg_min=None, cfg_max=None) -> tuple[float, float]:
    m = get(name)
    lo = float(cfg_min if cfg_min is not None else m.get("energy_min_kev", 0.3))
    hi = float(cfg_max if cfg_max is not None else m.get("energy_max_kev", 12.0))
    return lo, hi
