"""Data-aware planner: which QPO methods are valid for *this* dataset?

The planner answers four questions in order:

1. Is the light curve regularly sampled (Fourier PDS) or uneven (periodogram,
   wavelet, GP)?
2. Is the baseline long enough for at least a few cycles at the expected QPO?
3. Which registered tools support this band and object class?
4. Which of those are actually available here (local venv vs Docker vs not
   installed), and which are too expensive for a first pass?

It never silently drops a tool: every exclusion is reported with a reason.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import io_layout, tool_capabilities
from pipeline.tool_registry import DETECTORS, TOOLS, Tool

BAND_ALIASES = {
    "x-ray": "X-ray", "xray": "X-ray", "x": "X-ray",
    "gamma-ray": "gamma-ray", "gamma": "gamma-ray", "gev": "gamma-ray",
    "optical": "optical", "uv": "UV", "ultraviolet": "UV",
    "ir": "IR", "infrared": "IR", "nir": "IR", "mir": "IR",
    "radio": "radio", "submm": "submm", "sub-mm": "submm", "mm": "submm",
    "multi": "multi", "multiwavelength": "multi",
}

DOCKER_IMAGES: dict[str, str] = {}


def _norm_band(band: str | None) -> str:
    if not band:
        return "multi"
    return BAND_ALIASES.get(str(band).strip().lower(), str(band))


def _docker_image(tool: str) -> str | None:
    if tool not in DOCKER_IMAGES:
        try:
            out = subprocess.run(["docker", "images", "--format", "{{.Repository}}:{{.Tag}}"],
                                 capture_output=True, text=True, timeout=10)
            names = set(out.stdout.split())
        except Exception:
            names = set()
        for cand in (f"qpo/{tool}:latest", f"{tool}:latest", f"qpo-{tool}:latest"):
            if cand in names:
                DOCKER_IMAGES[tool] = cand
                break
        else:
            DOCKER_IMAGES[tool] = ""
    return DOCKER_IMAGES[tool] or None


def availability(tool: Tool) -> tuple[bool, str]:
    if tool.status == "external":
        return False, "external; install recipe in docs/HEAVY_TOOLS.md"
    if not shutil.which("docker"):
        return False, "docker not installed"
    img = _docker_image(tool.name)
    return ((True, f"image {img}") if img else
            (False, f"image qpo/{tool.name}:latest not built (run: make images)"))


def plan(source_key: str, *, goal: str = "auto", include_expensive: bool = False,
         only: list[str] | None = None, exclude: list[str] | None = None) -> dict:
    src = io_layout.load_source(source_key)
    prod_path = io_layout.prepared_dir(source_key) / "product.json"
    product = json.loads(prod_path.read_text()) if prod_path.exists() else {}
    band = _norm_band(src.get("band") or product.get("band"))
    cls = (src.get("class") or product.get("class") or "any").lower()
    regular = bool(product.get("regular", False))
    gapped = bool(product.get("gapped_regular", False))
    regular_like = regular or gapped
    n = int(product.get("n_points") or 0)
    duration = float(product.get("duration_s") or 0)
    dt = float(product.get("dt_median_s") or 0)
    f_min = float(product.get("f_min_hz") or (1 / duration if duration else 0))
    f_max = float(product.get("f_max_hz") or (0.5 / dt if dt else 0))
    expected = src.get("expected_qpo_hz") or product.get("expected_qpo_hz")

    chosen, excluded = [], []
    for tool in TOOLS:
        if only and tool.name not in only:
            continue
        if exclude and tool.name in exclude:
            excluded.append({"tool": tool.name, "reason": "excluded by --exclude"})
            continue
        reasons = []
        if band not in tool.wave and "multi" not in tool.wave and band != "multi":
            reasons.append(f"band {band} not supported")
        if cls not in tool.object_classes and "any" not in tool.object_classes:
            reasons.append(f"object class {cls} not in {tool.object_classes}")
        need = "regular" if regular_like else "uneven"
        if need not in tool.sampling and "both" not in tool.sampling:
            reasons.append(f"requires {tool.sampling}, data are {need}")
        if gapped and tool.name == "bayes_lorentz":
            reasons.append("gapped PDS evidence is not implemented")
        if tool.family in ("fourier", "bayes") and not regular_like:
            reasons.append("Fourier/Bayes PDS tool without regular sampling")
        if tool.family in ("fourier", "bayes") and n < 256:
            reasons.append("fewer than 256 bins")
        if tool.family == "bayes" and n < 2000:
            reasons.append("too few bins for evidence sampling")
        if tool.name == "stingray_dynamical" and not (duration > 0 and dt > 0 and duration / dt > 2000):
            reasons.append("too few bins for a dynamical PDS")
        avail, note = availability(tool)
        if not avail:
            reasons.append(note)
        expensive = tool_capabilities.is_long(tool.name)
        if expensive and not include_expensive and goal in ("auto", "quick"):
            reasons.append("long run; pass --include-expensive")
        if reasons:
            excluded.append({"tool": tool.name, "reason": "; ".join(reasons)})
            continue
        # Baseline / cycle checks depend on the expected QPO.
        warning = ""
        if expected:
            cycles = float(expected) * duration
            if cycles < 3:
                warning = f"only {cycles:.1f} cycles at the expected {expected:.3g} Hz"
        chosen.append({
            "tool": tool.name, "family": tool.family, "status": tool.status,
            "availability": note, "expensive": expensive,
            "intra_object_parallel": tool.intra_object_parallel,
            "parallel": tool.parallel, "significance": tool.significance,
            "description": tool.description, "caveat": tool.caveat,
            "warning": warning, "confidence": _confidence(tool, regular, n, expected, duration),
        })

    chosen.sort(key=lambda x: (-x["confidence"], x["expensive"], x["tool"]))
    all_chosen = list(chosen)
    if goal == "quick":
        chosen = chosen[:3]
    elif goal == "auto":
        chosen = _core_set(chosen, include_decomposition=False)
    selected = {c["tool"] for c in chosen}
    for c in all_chosen:
        if c["tool"] not in selected:
            excluded.append({"tool": c["tool"],
                             "reason": "not in the default core set (pass --goal all or --tools)"})

    return {
        "source": {"key": source_key, "name": src.get("name"), "class": cls, "band": band,
                   "instrument": src.get("instrument"), "reference": src.get("reference"),
                   "expected_qpo_hz": expected},
        "data": {
            "regular_sampling": regular, "gapped_regular": gapped,
            "n_points": n, "duration_s": duration,
            "dt_s": dt, "f_min_hz": f_min, "f_max_hz": f_max,
            "nyquist_hz": (0.5 / dt) if dt else None,
            "prepared": prod_path.exists(),
        },
        "goal": goal,
        "recommended": chosen,
        "excluded": excluded,
        "warnings": ([] if prod_path.exists() else
                     ["no prepared light curve: run pipeline/prepare_inputs.py first"]) +
                    ([] if not expected else
                     [f"expected QPO {expected} Hz: {float(expected) * duration:.1f} cycles in baseline"]),
    }


def _confidence(tool: Tool, regular: bool, n: int, expected, duration) -> float:
    """A transparent, deliberately simple ranking score (not a probability)."""
    score = 0.0
    if tool.status in ("reference", "local"):
        score += 0.35
    elif tool.status == "docker":
        score += 0.2
    if tool.family == "fourier" and regular:
        score += 0.3
    if tool.family in ("periodogram", "wavelet") and not regular:
        score += 0.3
    if tool.family == "gp":
        score += 0.2
    if tool.family == "bayes":
        score += 0.1
    if tool.intra_object_parallel:
        score += 0.05
    if expected and duration:
        cycles = float(expected) * duration
        if cycles >= 10:
            score += 0.15
        elif cycles < 3:
            score -= 0.3
    return round(min(max(score, 0.0), 1.0), 2)


def _core_set(chosen: list[dict], include_decomposition: bool = False) -> list[dict]:
    """One strong representative per method family, plus a fast cross-check.

    Decomposition methods (EMD/VMD) are exploratory and are not part of the
    default set: they are not detection tests for a stationary broad QPO.
    """
    out, families = [], set()
    priority = ["fourier", "periodogram", "wavelet", "gp", "bayes"]
    if include_decomposition:
        priority.append("decomposition")
    for fam in priority:
        for c in chosen:
            if c["family"] == fam and not c["expensive"]:
                out.append(c)
                families.add(fam)
                break
    # Always try to include a second Fourier/periodogram implementation for a
    # same-method cross-check, which is how the reference repo treats tools.
    for c in chosen:
        if c["family"] in ("fourier", "periodogram") and c not in out and not c["expensive"]:
            out.append(c)
            break
    return out[:6]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", required=True)
    ap.add_argument("--goal", choices=("auto", "quick", "qpo", "all", "sensitivity"), default="auto")
    ap.add_argument("--include-expensive", action="store_true")
    ap.add_argument("--only", default=None, help="comma-separated tool names")
    ap.add_argument("--exclude", default=None, help="comma-separated tool names")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()
    only = [x.strip() for x in args.only.split(",")] if args.only else None
    exclude = [x.strip() for x in args.exclude.split(",")] if args.exclude else None
    p = plan(args.source, goal=args.goal, include_expensive=args.include_expensive,
             only=only, exclude=exclude)
    if args.json:
        print(json.dumps(p, indent=2))
        return 0
    print(f"source: {p['source']['key']}  class={p['source']['class']}  band={p['source']['band']}")
    d = p["data"]
    print(f"data: n={d['n_points']} duration={d['duration_s']:.4g} s dt={d['dt_s']:.3g} s "
          f"regular={d['regular_sampling']} f={d['f_min_hz']:.3g}..{d['f_max_hz']:.3g} Hz")
    print("\nrecommended:")
    for c in p["recommended"]:
        print(f"  {c['tool']:24s} {c['family']:14s} conf={c['confidence']:.2f} "
              f"{'[long] ' if c['expensive'] else ''}{c['availability']}")
        if c["warning"]:
            print(f"      ! {c['warning']}")
    if p["excluded"]:
        print("\nexcluded:")
        for e in p["excluded"][:20]:
            print(f"  {e['tool']:24s} {e['reason']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
