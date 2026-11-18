"""Black-hole mass from AGN variability indicators (BADMET v1.0.0).

BADMET combines three empirical mass indicators in one Gaussian likelihood and
samples the posterior with ``emcee``:

* the DRW variability timescale,
* the X-ray luminosity,
* the normalized excess variance (NXV).

Two input modes are supported:

``catalog``
    Read one of the BADMET paper tables (real XMM/EPIC sources or the 1000-row
    mock catalogue) that ships with this adapter.

``lightcurve``
    Measure NXV from the prepared light curve and, when ``redshift`` and
    ``fit_drw_tau`` are set, fit a DRW structure function for the timescale.
    An X-ray luminosity may be supplied in the config.

This is a mass estimator, not a QPO detector: ``qpo.detected`` is always
``false`` and the posterior lives in ``model.mass_estimates``.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy import optimize

from Tools import common

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

# BADMET paper relations (see bin/badmet/estimator.py and the demo notebook).
TAU_REL_ERR = 0.40
LX_REL_ERR = 0.70
NXV_REL_ERR = 0.70
NXV_REF = 0.005


# --------------------------------------------------------------- pure functions
def mass_from_nxv(log_sigma2_nxv):
    """Inverse of the NXV--mass relation; autograd-friendly."""
    import autograd.numpy as anp
    return -0.94 * (log_sigma2_nxv - anp.log10(NXV_REF)) + 7.41


def expected_lx(log_mass):
    import autograd.numpy as anp
    return 0.89 * (log_mass - 8.0) - 0.16 + 44.0


def expected_log_tau(log_mass, redshift):
    import autograd.numpy as anp
    return 1.28 * log_mass - 4.37 + anp.log10(1.0 + redshift)


def normalized_excess_variance(rate, error):
    """Vaughan et al. (2003) NXV and its 1-sigma uncertainty."""
    rate = np.asarray(rate, float)
    error = np.asarray(error, float)
    good = np.isfinite(rate) & np.isfinite(error)
    rate, error = rate[good], error[good]
    n = rate.size
    if n < 10:
        raise ValueError("NXV needs at least 10 finite samples")
    mean = float(rate.mean())
    if mean <= 0:
        raise ValueError("NXV needs a positive mean count rate")
    mean_err2 = float(np.mean(error ** 2))
    s2 = float(np.var(rate, ddof=1))
    nxv = (s2 - mean_err2) / mean ** 2
    err_stat = np.sqrt(2.0 / n) * mean_err2 / mean ** 2
    err_meas = np.sqrt(mean_err2 / n) * 2.0 * abs(nxv) / mean
    err = float(np.hypot(err_stat, err_meas))
    return {
        "nxv": float(nxv),
        "nxv_err": err,
        "log_sigma2_nxv": float(np.log10(nxv)) if nxv > 0 else None,
        "log_sigma2_nxv_err": float(err / (nxv * np.log(10.0))) if nxv > 0 else None,
        "mean_rate": mean,
        "n_points": int(n),
        "excess_variance": float(s2 - mean_err2),
        "mean_error_sq": mean_err2,
    }


def fit_drw_timescale(time, rate, error=None, max_points=4000):
    """Fit a DRW structure function ``SF^2 = 2 s^2 (1 - exp(-dt/tau))``.

    Returns ``log10(tau)`` in the same units as ``time`` and its uncertainty
    from the least-squares covariance.
    """
    time = np.asarray(time, float)
    rate = np.asarray(rate, float)
    good = np.isfinite(time) & np.isfinite(rate)
    time, rate = time[good], rate[good]
    if error is not None:
        err = np.asarray(error, float)[good]
        err = np.where(np.isfinite(err) & (err > 0), err, np.nanmedian(err))
    else:
        err = None
    if time.size > max_points:
        step = time.size // max_points + 1
        time, rate = time[::step], rate[::step]
        err = err[::step] if err is not None else None
    t = time - time.min()
    lags, sf2, sf2_err = [], [], []
    n = t.size
    for k in range(1, min(60, n // 4)):
        i = np.arange(0, n - k)
        d = t[i + k] - t[i]
        if not d.size:
            continue
        y = rate[i + k] - rate[i]
        weight = None
        if err is not None:
            e = np.hypot(err[i + k], err[i])
            weight = 1.0 / np.maximum(e, 1e-12) ** 2
        w = np.ones_like(y) if weight is None else weight
        lag = float(np.average(d, weights=w))
        val = float(np.average(y ** 2, weights=w))
        spread = float(np.std(y ** 2, ddof=1) / max(np.sqrt(np.sum(w)), 1e-12)) if y.size > 2 else 0.0
        lags.append(lag)
        sf2.append(val)
        sf2_err.append(max(spread, 1e-12))
    lags = np.asarray(lags)
    sf2 = np.asarray(sf2)
    sf2_err = np.asarray(sf2_err)
    if lags.size < 6:
        raise ValueError("not enough lag bins for a DRW structure function")

    def model(p):
        log_s2, log_tau = p
        s2 = np.exp(np.clip(log_s2, -50, 50))
        tau = np.exp(np.clip(log_tau, -50, 50))
        return 2.0 * s2 * (1.0 - np.exp(-lags / tau))

    def residual(p):
        return (model(p) - sf2) / sf2_err

    best = None
    for tau0 in (lags.max() / 10.0, lags.max() / 3.0, lags.max()):
        p0 = np.array([np.log(max(np.median(sf2) / 2.0, 1e-12)), np.log(max(tau0, 1e-6))])
        res = optimize.least_squares(residual, p0, bounds=([-50, -50], [50, 50]),
                                     max_nfev=4000)
        if best is None or res.cost < best.cost:
            best = res
    jac = best.jac
    try:
        cov = np.linalg.inv(jac.T @ jac) * float(np.sum(best.fun ** 2) / max(best.fun.size - 2, 1))
        log_tau_err = float(np.sqrt(max(np.diag(cov)[1], 0.0)))
    except Exception:
        log_tau_err = float("nan")
    log_tau = float(best.x[1] / np.log(10.0))
    return {
        "log10_tau_s": log_tau,
        "log10_tau_err": log_tau_err,
        "log10_tau_rest_s": log_tau,
        "structure_function": {
            "lag_s": lags.tolist(), "sf2": sf2.tolist(), "sf2_err": sf2_err.tolist(),
        },
    }


# ------------------------------------------------------------------- estimator
def _add_indicators(estimator, row, methods, warnings):
    def add(method):
        if method == "Timescale":
            if row.get("log_tau_mle") is None or row.get("baseline") is None:
                warnings.append("Timescale requested but log_tau_mle/baseline missing")
                return False
            estimator.add_tau(float(row["log_tau_mle"]), float(row["baseline"]),
                              float(row["ncadence"]), expected_log_tau, TAU_REL_ERR,
                              args=[float(row.get("redshift") or 0.0)], args_err=[0.0])
            return True
        if method == "X-ray luminosity":
            if row.get("lumin") is None:
                warnings.append("X-ray luminosity requested but lumin missing")
                return False
            estimator.add_param(float(row["lumin"]), float(row.get("lumin_err") or 0.0),
                                expected_lx, LX_REL_ERR)
            return True
        if method == "Excess variance":
            if row.get("log_sigma2_nxv") is None:
                warnings.append("Excess variance requested but log_sigma2_nxv missing")
                return False
            estimator.add_Mparam(mass_from_nxv, NXV_REL_ERR,
                                 args=[float(row["log_sigma2_nxv"])],
                                 args_err=[float(row.get("log_sigma2_nxv_err") or 0.0)])
            return True
        if method == "Combination":
            ok = True
            ok &= add("Timescale")
            ok &= add("X-ray luminosity")
            ok &= add("Excess variance")
            return bool(ok)
        raise ValueError(f"unknown BADMET method {method!r}")

    used = [m for m in methods if add(m)]
    return used


def _summarize(samples):
    samples = np.asarray(samples, float).ravel()
    lo, med, hi = np.percentile(samples, [16, 50, 84])
    return {"median": float(med), "minus_1sigma": float(med - lo),
            "plus_1sigma": float(hi - med),
            "q16": float(lo), "q84": float(hi),
            "mean": float(np.mean(samples)), "std": float(np.std(samples, ddof=1)),
            "n_samples": int(samples.size)}


def _estimate(estimator, initial, cfg):
    # BADMET uses the global numpy RNG; seed it for a reproducible chain.
    np.random.seed(int(cfg.get("seed", 42)))
    nwalkers = int(cfg.get("nwalkers", 24))
    nsteps = int(cfg.get("nsteps", 1200))
    return estimator.estimate(initial=np.array([float(initial)]), nwalkers=nwalkers,
                              nsteps=nsteps, pool_size=1, progress=False)[:, 0]


# ----------------------------------------------------------------------- tables
def _read_table(kind):
    name = "badmet_mock1000.csv" if kind == "mock" else "badmet_real.csv"
    path = DATA / name
    with open(path, newline="") as fh:
        raw = list(csv.DictReader(fh))
    rows = []
    for row in raw:
        clean = {}
        for key, value in row.items():
            k = key.strip().lower()
            if value == "":
                clean[k] = None
                continue
            try:
                clean[k] = float(value)
            except ValueError:
                clean[k] = value
        rows.append(clean)
    return rows


def _obsid(value):
    try:
        return str(int(float(value)))
    except (TypeError, ValueError):
        return str(value).strip()


def _catalog_row(cfg):
    kind = str(cfg.get("catalog", "real"))
    rows = _read_table(kind)
    src = cfg.get("catalog_source")
    obsid = cfg.get("catalog_obsid")
    if src:
        keys = [r for r in rows if str(r.get("src_name")) == str(src)]
        if obsid is not None:
            keys = [r for r in keys if _obsid(r.get("obsid")) == _obsid(obsid)]
        if not keys:
            raise ValueError(f"catalog source {src!r} obsid {obsid!r} not found in BADMET {kind} table")
        return keys[0]
    if kind == "mock":
        index = int(cfg.get("catalog_index", 0))
        return rows[index]
    # Default: the source used by the BADMET demo notebook.
    default = [r for r in rows if r.get("src_name") == "IRAS 11119+3257"
               and _obsid(r.get("obsid")) == "881350101"]
    if not default:
        raise ValueError("default BADMET demo source not found; set catalog_source")
    return default[0]


def _row_from_lightcurve(lc, cfg, warnings):
    error = lc.error if lc.error is not None else np.sqrt(np.maximum(lc.rate, 0.0) / lc.dt)
    nxv = normalized_excess_variance(lc.rate, error)
    row = {
        "log_sigma2_nxv": nxv["log_sigma2_nxv"],
        "log_sigma2_nxv_err": nxv["log_sigma2_nxv_err"],
        "baseline": float(lc.duration),
        "ncadence": int(len(lc)),
        "redshift": float(cfg.get("redshift") or lc.meta.get("redshift") or 0.0),
        "lumin": cfg.get("log_luminosity_erg_s"),
        "lumin_err": cfg.get("log_luminosity_err") or 0.0,
        "log_tau_mle": cfg.get("log10_tau_s"),
        "nxv": nxv,
    }
    if row["log_tau_mle"] is None and (cfg.get("fit_drw_tau") or cfg.get("method") == "Timescale"):
        try:
            drw = fit_drw_timescale(lc.time, lc.rate, lc.error)
            row["log_tau_mle"] = drw["log10_tau_rest_s"]
            row["drw"] = drw
            warnings.append("DRW timescale fitted from the structure function")
        except Exception as exc:
            warnings.append(f"DRW timescale fit failed: {exc}")
    return row


# -------------------------------------------------------------------------- run
def run(lc, meta, cfg, warnings):
    from badmet import MassEstimator

    mode = str(cfg.get("mode", "catalog"))
    if mode == "catalog":
        row = _catalog_row(cfg)
        row["observable"] = "catalog"
    elif mode == "lightcurve":
        if lc is None:
            raise ValueError("lightcurve mode needs --lc")
        row = _row_from_lightcurve(lc, cfg, warnings)
        row["observable"] = "lightcurve"
    else:
        raise ValueError(f"unknown BADMET mode {mode!r}")

    methods = cfg.get("methods") or ["Combination"]
    if isinstance(methods, str):
        methods = [methods]
    if mode == "lightcurve" and methods == ["Combination"]:
        methods = ["Excess variance"]
        if row.get("lumin") is not None:
            methods.append("X-ray luminosity")
        if row.get("log_tau_mle") is not None:
            methods.append("Timescale")

    initial = float(cfg.get("initial_log_mass") or row.get("logmbh") or 7.5)
    estimates, samples_out = [], {}
    for method in methods:
        estimator = MassEstimator()
        used = _add_indicators(estimator, row, [method], warnings)
        if not used:
            continue
        chain = _estimate(estimator, initial, cfg)
        summary = _summarize(chain)
        summary["method"] = method
        estimates.append(summary)
        samples_out[method] = chain

    if not estimates:
        raise ValueError("no BADMET indicator was available for this source")

    out = Path(cfg["_out"])
    art = {}
    if samples_out:
        keys = list(samples_out)
        n = min(len(v) for v in samples_out.values())
        with open(out / "posterior_samples.csv", "w") as fh:
            fh.write("sample," + ",".join(k.replace(" ", "_") for k in keys) + "\n")
            for i in range(n):
                fh.write(str(i) + "," + ",".join(f"{samples_out[k][i]:.8f}" for k in keys) + "\n")
        art["posterior_samples"] = "posterior_samples.csv"

    if cfg.get("figure", True) and samples_out:
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(7.0, 3.8), dpi=140)
            for method, chain in samples_out.items():
                ax.hist(chain, bins=40, histtype="step", density=True, label=method, lw=1.6)
            if row.get("logmbh") is not None:
                ax.axvline(float(row["logmbh"]), color="#111827", ls="--", lw=1.0,
                           label=f"reference {float(row['logmbh']):.2f}")
            ax.set_xlabel(r"$\log_{10} M_{\rm BH}$")
            ax.set_ylabel("posterior density")
            ax.legend(frameon=False, fontsize=8)
            fig.tight_layout()
            fig.savefig(out / "mass_posterior.png")
            plt.close(fig)
            art["figure"] = "mass_posterior.png"
        except Exception:
            warnings.append("mass-posterior figure could not be rendered")

    combination = next((e for e in estimates if e["method"] == "Combination"), estimates[0])
    payload = {
        "badmet_version": "1.0.0",
        "mode": mode,
        "methods": [e["method"] for e in estimates],
        "indicators": {k: row.get(k) for k in
                       ("log_tau_mle", "baseline", "ncadence", "redshift",
                        "lumin", "lumin_err", "log_sigma2_nxv", "log_sigma2_nxv_err")},
        "mass_estimates": estimates,
        "best": combination,
        "reference_log_mass": row.get("logmbh"),
        "reference_log_mass_err": row.get("logmbh_err"),
        "catalog": {"source": row.get("src_name"), "obsid": row.get("obsid")},
        "nxv": row.get("nxv"),
        "drw": row.get("drw"),
        "relations": {"tau": "1.28 logM - 4.37 + log10(1+z)",
                      "lx": "0.89 (logM - 8) - 0.16 + 44",
                      "nxv": "-0.94 (log sigma2 - log10(0.005)) + 7.41"},
    }
    delta = None
    if row.get("logmbh") is not None:
        delta = float(combination["median"] - float(row["logmbh"]))
        payload["delta_to_reference_dex"] = delta

    return {
        "method": {"name": "BADMET adaptive multi-relation mass estimation",
                   "family": "mass", "mode": mode,
                   "significance": "posterior credible interval (mass estimate, not a QPO detection)"},
        "qpo": {"detected": False, "n_candidates": 0, "best": None, "candidates": []},
        "model": {"mass_estimates": payload, "comparison": {
            "note": "not a QPO detector; compare the mass posterior with the reference mass",
            "delta_to_reference_dex": delta}},
        "artifacts": art,
        "warnings": warnings,
    }


def main():
    common.run_main("badmet", run, description=__doc__, version="1.0.0", require_lc=False)


if __name__ == "__main__":
    main()
