"""Compare nested XSPEC fits written by ``Tools/xspec_fit``.

The containerised tool writes one ``xspec_fit.json`` per fit (statistic, dof,
parameters, 90% intervals).  Model comparison is a separate, auditable step:

* ``delta_chi2`` and the extra degrees of freedom between nested models;
* the F-test p-value for the null hypothesis that the simpler model is
  adequate (the standard nested-model test for chi-square fits);
* AIC and BIC, which penalise the extra parameters without requiring nesting.

AIC = chi2 + 2k and BIC = chi2 + k ln N, with k the number of free parameters
and N the number of fitted bins.  Lower is better for both.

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
    """Load ``xspec_fit.json`` from a run directory and add AIC/BIC."""
    path = Path(directory)
    json_path = path / "xspec_fit.json" if path.is_dir() else path
    payload = json.loads(json_path.read_text())
    n_free = sum(1 for p in payload.get("parameters", []) if not p.get("frozen"))
    crit = info_criteria(float(payload["statistic"]), n_free,
                         int(payload["n_points"]))
    payload.update({
        "directory": str(path),
        "label": path.name if path.is_dir() else path.stem,
        **crit,
    })
    return payload


def compare(fits: list[dict], base: str | None = None) -> list[dict]:
    """Add delta-chi2 and the F-test p-value against the base fit."""
    if not fits:
        return []
    if base is None:
        base_fit = max(fits, key=lambda f: f["dof"])
    else:
        matches = [f for f in fits if f["label"] == base or f["directory"] == base]
        if not matches:
            raise ValueError(f"base fit {base!r} is not among the loaded fits")
        base_fit = matches[0]
    for fit in fits:
        delta_dof = base_fit["dof"] - fit["dof"]
        delta_chi2 = base_fit["statistic"] - fit["statistic"]
        fit["delta_chi2_vs_base"] = delta_chi2
        fit["delta_dof_vs_base"] = delta_dof
        fit["base"] = base_fit["label"]
        if delta_dof > 0:
            fit["f_test_p"] = f_survival(
                max(delta_chi2, 0.0) / delta_dof, delta_dof, fit["dof"])
        else:
            fit["f_test_p"] = None
    return fits


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("runs", nargs="+", help="xspec_fit run directories")
    parser.add_argument("--base", default=None,
                        help="label of the base (simplest) model; default: largest dof")
    parser.add_argument("--json", default=None, help="write the comparison to a JSON file")
    args = parser.parse_args(argv)

    fits = compare([load_fit(run) for run in args.runs], base=args.base)
    header = f"{'model':32s} {'chi2':>9s} {'dof':>4s} {'red':>6s} {'null':>10s} " \
             f"{'dchi2':>7s} {'ddof':>5s} {'F p':>10s} {'AIC':>8s} {'BIC':>8s}"
    print(header)
    print("-" * len(header))
    for fit in fits:
        null = fit.get("null_hypothesis_probability")
        f_p = fit.get("f_test_p")
        print(f"{fit['label']:32s} {fit['statistic']:9.2f} {fit['dof']:4d} "
              f"{fit['statistic_per_dof']:6.2f} "
              f"{('%.2e' % null) if null is not None else 'n/a':>10s} "
              f"{fit['delta_chi2_vs_base']:7.2f} {fit['delta_dof_vs_base']:5d} "
              f"{('%.2e' % f_p) if f_p is not None else 'n/a':>10s} "
              f"{fit['aic']:8.2f} {fit['bic']:8.2f}")
    best_bic = min(fits, key=lambda f: f["bic"])
    best_aic = min(fits, key=lambda f: f["aic"])
    print(f"\nlowest BIC: {best_bic['label']} ({best_bic['bic']:.2f}); "
          f"lowest AIC: {best_aic['label']} ({best_aic['aic']:.2f})")
    if args.json:
        Path(args.json).parent.mkdir(parents=True, exist_ok=True)
        Path(args.json).write_text(json.dumps(fits, indent=2) + "\n")
        print(f"wrote {args.json}")


if __name__ == "__main__":
    main()
