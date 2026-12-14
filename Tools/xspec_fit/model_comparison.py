"""Compare nested XSPEC fits written by ``Tools/xspec_fit``.

The containerised tool writes one ``xspec_fit.json`` per fit (statistic, dof,
parameters, 90% intervals).  Model comparison is a separate, auditable step:

* ``delta_chi2`` and the extra degrees of freedom between nested models;
* the **nested F-test** for the null hypothesis that the simpler model is
  adequate.  With ``chi2_new`` and ``dof_new`` for the model with more
  parameters, the statistic is

      F = (delta_chi2 / delta_dof) / (chi2_new / dof_new)

  and ``p = P(F > f; delta_dof, dof_new)``.  The reduced chi-square of the
  *new* fit in the denominator is essential: dividing only by ``delta_dof``
  (the old implementation) is not an F statistic and gives p-values that are
  far too small (M2-vs-M1 in 3-20 keV moves from 1.4e-5 to 1.8e-4, ~3.8 sigma
  rather than ~4.3 sigma);
* the chi-square goodness-of-fit p-value ``P(chi2 > chi2_new; dof_new)`` for
  every fit (equal to the envelope's null-hypothesis probability for a
  ``chi`` fit);
* AIC and BIC, which penalise the extra parameters without requiring nesting.
  AIC = chi2 + 2k and BIC = chi2 + k ln N, with k the number of free
  parameters and N the number of fitted bins.  Lower is better for both.

The F-test only applies to *nested* models.  For a non-nested set (for
example M2 versus the reflection/cutoffpl continua) pass ``--no-f-test`` and
compare AIC/BIC instead; a formal F value against a non-nested base would not
be meaningful.

A fixed-parameter scan can be summarised with ``--profile PARAM``.  The
profile chi-square is ``chi2(value) - chi2_min`` over the fits that freeze
``PARAM`` at a grid of values, and the 90% upper limit is the value where it
reaches ``delta_chi2 = 2.706`` (one interesting parameter, the XSPEC ``error
2.706`` convention), found by linear interpolation between the bracketing
grid points.

Usage::

    python Tools/xspec_fit/model_comparison.py \
        outputs/xspec_fit/SCIENCE_3C120/M0_powerlaw \
        outputs/xspec_fit/SCIENCE_3C120/M1_tbabs_powerlaw --base M0_powerlaw
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path


def _betacf(a: float, b: float, x: float) -> float:
    """Continued fraction for the regularised incomplete beta function."""
    tiny = 1e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < tiny:
        d = tiny
    d = 1.0 / d
    h = d
    for m in range(1, 500):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < tiny:
            d = tiny
        c = 1.0 + aa / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-12:
            break
    return h


def _betai(a: float, b: float, x: float) -> float:
    """Regularised incomplete beta function I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                  + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def f_survival(f: float, d1: int, d2: int) -> float:
    """Survival function of the F distribution: P(F > f; d1, d2)."""
    if f <= 0:
        return 1.0
    return _betai(0.5 * d2, 0.5 * d1, d2 / (d2 + d1 * f))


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
    """Chi-square survival function: P(chi2 > statistic; dof)."""
    if dof <= 0:
        raise ValueError("dof must be positive")
    if statistic <= 0.0:
        return 1.0
    a = 0.5 * dof
    x = 0.5 * float(statistic)
    if x < a + 1.0:
        return 1.0 - _gser(a, x)
    return _gcf(a, x)


def info_criteria(chi2: float, n_free: int, n_points: int) -> dict:
    """AIC and BIC for a chi-square fit."""
    if n_points <= 0:
        raise ValueError("n_points must be positive")
    return {
        "aic": chi2 + 2.0 * n_free,
        "bic": chi2 + n_free * math.log(n_points),
        "n_free": n_free,
        "n_points": n_points,
    }


def load_fit(directory) -> dict:
    """Load ``xspec_fit.json`` from a run directory and add AIC/BIC and p-values."""
    path = Path(directory)
    json_path = path / "xspec_fit.json" if path.is_dir() else path
    payload = json.loads(json_path.read_text())
    n_free = sum(1 for p in payload.get("parameters", []) if not p.get("frozen"))
    dof = int(payload["dof"])
    statistic = float(payload["statistic"])
    stat = str(payload.get("stat", "chi")).strip().lower()
    crit = info_criteria(statistic, n_free, int(payload["n_points"]))
    payload.update({
        "directory": str(path),
        "label": path.name if path.is_dir() else path.stem,
        "chi2_test_p": (chi2_sf(statistic, dof)
                        if stat == "chi" and dof > 0 else None),
        **crit,
    })
    return payload


def compare(fits: list[dict], base: str | None = None,
            f_test: bool = True) -> list[dict]:
    """Add delta-chi2, the F-test and the chi-square goodness-of-fit p-value.

    The F statistic uses the reduced chi-square of the *new* (more complex)
    fit in the denominator; see the module docstring.  With ``f_test=False``
    the comparison is treated as non-nested and no F value is computed.
    """
    if not fits:
        return []
    if base is None:
        base_fit = max(fits, key=lambda f: f["dof"])
    else:
        matches = [f for f in fits
                   if f.get("label") == base or f.get("directory") == base]
        if not matches:
            raise ValueError(f"base fit {base!r} is not among the loaded fits")
        base_fit = matches[0]
    for fit in fits:
        dof = int(fit["dof"])
        statistic = float(fit["statistic"])
        delta_dof = int(base_fit["dof"]) - dof
        delta_chi2 = float(base_fit["statistic"]) - statistic
        fit["delta_chi2_vs_base"] = delta_chi2
        fit["delta_dof_vs_base"] = delta_dof
        fit["base"] = base_fit["label"]
        fit["f_statistic"] = None
        fit["f_test_p"] = None
        if "chi2_test_p" not in fit:
            fit["chi2_test_p"] = (chi2_sf(statistic, dof)
                                  if str(fit.get("stat", "chi")).lower() == "chi"
                                  and dof > 0 else None)
        if not f_test:
            fit["f_test_note"] = "F-test disabled: non-nested comparison"
        elif delta_dof > 0:
            if dof > 0 and statistic > 0:
                f_stat = (max(delta_chi2, 0.0) / delta_dof) / (statistic / dof)
                fit["f_statistic"] = f_stat
                fit["f_test_p"] = f_survival(f_stat, delta_dof, dof)
                fit["f_test_note"] = (
                    f"F = (dchi2/{delta_dof})/(chi2_new/{dof}); "
                    f"p = P(F > {f_stat:.3f}; {delta_dof}, {dof})")
            else:
                fit["f_test_note"] = "F-test undefined: non-positive dof/chi2"
        else:
            fit["f_test_note"] = (
                "no extra degrees of freedom relative to base: "
                "F-test not defined")
    return fits


def profile_limit(fits: list[dict], parameter: str,
                  delta_chi2: float = 2.706) -> dict | None:
    """Summarise a fixed-parameter scan and return the 90% upper limit.

    ``fits`` must contain runs in which ``parameter`` is frozen at a grid of
    values.  The profile statistic is ``chi2(value) - chi2_min``; the 90%
    upper limit is the value where it reaches ``delta_chi2`` (2.706 for one
    interesting parameter), linearly interpolated between the bracketing grid
    points on the upper side of the minimum.
    """
    points: list[dict] = []
    for fit in fits:
        matches = [p for p in fit.get("parameters", [])
                   if p.get("name") == parameter]
        if not matches:
            continue
        entry = matches[0]
        if not entry.get("frozen"):
            # only fixed-parameter scans define the profile
            continue
        points.append({
            "label": fit["label"],
            "value": float(entry["value"]),
            "frozen": bool(entry.get("frozen")),
            "statistic": float(fit["statistic"]),
            "dof": int(fit["dof"]),
            "statistic_per_dof": fit.get("statistic_per_dof"),
            "n_free": fit.get("n_free"),
            "aic": fit.get("aic"),
            "bic": fit.get("bic"),
        })
    if len(points) < 2:
        return None
    points.sort(key=lambda p: p["value"])
    best = min(points, key=lambda p: p["statistic"])
    chi2_min = best["statistic"]
    for point in points:
        point["delta_chi2"] = point["statistic"] - chi2_min
    best_idx = points.index(best)
    upper = None
    bracket = None
    for a, b in zip(points[best_idx:], points[best_idx + 1:]):
        if a["delta_chi2"] <= delta_chi2 <= b["delta_chi2"] \
                and b["delta_chi2"] > a["delta_chi2"]:
            frac = (delta_chi2 - a["delta_chi2"]) / (b["delta_chi2"] - a["delta_chi2"])
            upper = a["value"] + frac * (b["value"] - a["value"])
            bracket = [a["value"], b["value"]]
            break
    return {
        "parameter": parameter,
        "delta_chi2_90": delta_chi2,
        "confidence_level": 0.90,
        "n_points": len(points),
        "best": {
            "label": best["label"],
            "value": best["value"],
            "statistic": best["statistic"],
            "dof": best["dof"],
            "statistic_per_dof": best["statistic_per_dof"],
            "n_free": best["n_free"],
            "aic": best["aic"],
            "bic": best["bic"],
        },
        "upper_limit_90": upper,
        "bracket": bracket,
        "note": ("90% upper limit from the profile (one interesting parameter, "
                 "delta chi2 = 2.706), linear interpolation between grid points"),
        "points": points,
    }


def _fmt(value, spec: str) -> str:
    return format(value, spec) if value is not None else "n/a"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("runs", nargs="+", help="xspec_fit run directories")
    parser.add_argument("--base", default=None,
                        help="label of the base (simplest) model; default: largest dof")
    parser.add_argument("--json", default=None, help="write the comparison to a JSON file")
    parser.add_argument("--no-f-test", action="store_true",
                        help="non-nested comparison: report AIC/BIC and chi2 p only")
    parser.add_argument("--profile", default=None, metavar="PARAM",
                        help="summarise a fixed-parameter scan of PARAM and "
                             "compute its 90%% upper limit")
    parser.add_argument("--profile-delta-chi2", type=float, default=2.706,
                        help="profile delta-chi2 for the upper limit (default 2.706)")
    parser.add_argument("--profile-json", default=None,
                        help="write the profile summary to a JSON file")
    args = parser.parse_args(argv)

    fits = compare([load_fit(run) for run in args.runs], base=args.base,
                   f_test=not args.no_f_test)
    header = (f"{'model':34s} {'chi2':>9s} {'dof':>4s} {'red':>6s} {'chi2 p':>10s} "
              f"{'dchi2':>7s} {'ddof':>5s} {'F':>8s} {'F p':>10s} "
              f"{'AIC':>8s} {'BIC':>8s}")
    print(header)
    print("-" * len(header))
    for fit in fits:
        chi2_p = fit.get("chi2_test_p", fit.get("null_hypothesis_probability"))
        print(f"{fit['label']:34s} {fit['statistic']:9.2f} {fit['dof']:4d} "
              f"{fit['statistic_per_dof']:6.2f} "
              f"{_fmt(chi2_p, '.2e'):>10s} "
              f"{fit['delta_chi2_vs_base']:7.2f} {fit['delta_dof_vs_base']:5d} "
              f"{_fmt(fit.get('f_statistic'), '.3f'):>8s} "
              f"{_fmt(fit.get('f_test_p'), '.2e'):>10s} "
              f"{fit['aic']:8.2f} {fit['bic']:8.2f}")
    if args.no_f_test:
        print("\nF-test disabled (non-nested comparison): use AIC/BIC and chi2 p.")
    else:
        print("\nF = (dchi2/ddof)/(chi2_new/dof_new); F p = P(F > F; ddof, dof_new).")
    best_bic = min(fits, key=lambda f: f["bic"])
    best_aic = min(fits, key=lambda f: f["aic"])
    print(f"lowest BIC: {best_bic['label']} ({best_bic['bic']:.2f}); "
          f"lowest AIC: {best_aic['label']} ({best_aic['aic']:.2f})")

    profile = None
    if args.profile:
        profile = profile_limit(fits, args.profile, args.profile_delta_chi2)
        if profile is None:
            print(f"\nno run has a parameter named {args.profile!r}")
        else:
            print(f"\nprofile of {args.profile} "
                  f"(delta chi2 = {profile['delta_chi2_90']:.3f}):")
            print(f"{'run':34s} {'value':>8s} {'chi2':>9s} {'dof':>4s} "
                  f"{'dchi2':>7s} {'AIC':>8s} {'BIC':>8s}")
            for p in profile["points"]:
                print(f"{p['label']:34s} {p['value']:8.4g} {p['statistic']:9.2f} "
                      f"{p['dof']:4d} {p['delta_chi2']:7.3f} "
                      f"{p['aic']:8.2f} {p['bic']:8.2f}")
            best = profile["best"]
            print(f"global fit: {best['label']} (value {best['value']:.4g}, "
                  f"chi2 {best['statistic']:.2f}/{best['dof']}, "
                  f"AIC {best['aic']:.2f}, BIC {best['bic']:.2f}); "
                  f"90% upper limit = "
                  f"{_fmt(profile['upper_limit_90'], '.4f')} "
                  f"(bracket {profile['bracket']})")

    if args.json:
        Path(args.json).parent.mkdir(parents=True, exist_ok=True)
        Path(args.json).write_text(json.dumps(fits, indent=2) + "\n")
        print(f"wrote {args.json}")
    if args.profile_json and profile is not None:
        Path(args.profile_json).parent.mkdir(parents=True, exist_ok=True)
        Path(args.profile_json).write_text(json.dumps(profile, indent=2) + "\n")
        print(f"wrote {args.profile_json}")


if __name__ == "__main__":
    main()
