"""QPOML: a reproducible feature-based QPO classifier with QPOML metrics.

The upstream QPOML repository is a training/evaluation framework; it does not
ship a published QPO model or weights.  This adapter therefore trains a small
RandomForest on QPOML-format features extracted from *synthetic injections*,
evaluates it with QPOML's cross-validation and ROC/AUC machinery, and reports
the target source's classifier probability.  The probability is reported as a
supporting score, never as a standalone detection.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier

from Tools import common
from pipeline import simulate, statistics


def _features(t, rate, error):
    dt = float(np.median(np.diff(t)))
    counts = np.maximum(rate * dt, 0.0)
    nseg = min(8, max(1, counts.size // 20))
    freq, power, m, mean_rate = statistics.averaged_fractional_pds(counts, dt, nseg)
    floor = statistics.poisson_floor(m, mean_rate)
    null, qpo, family = statistics.fit_qpo_psd(freq, power, m=m, null="auto", floor=floor)
    summary = statistics.qpo_summary_from_fits(null, qpo)
    f0 = qpo.params.get("f0", float(freq[np.argmax(power)]))
    rms = qpo.params.get("rms", np.nan)
    q = qpo.params.get("q", np.nan)
    fmax = float(freq[-1])
    return {
        "frequency_norm": float(f0 / fmax) if fmax > 0 else 0.0,
        "rms": float(rms) if np.isfinite(rms) else 0.0,
        "quality": float(np.clip(q, 0, 100)) if np.isfinite(q) else 1.0,
        "log_rate": float(np.log10(max(mean_rate, 1e-6))),
        "detected_pds": bool(summary["detected"]),
        "frequency_hz": float(f0),
    }


def _training_set(n=30, seed=42):
    rng = np.random.default_rng(seed)
    rows, labels = [], []
    for i in range(n):
        has_qpo = bool(i % 2)
        f0 = float(rng.uniform(0.5, 4.0))
        rms = float(rng.uniform(0.05, 0.25)) if has_qpo else 0.0
        sim = simulate.simulate(duration=2000, dt=0.02, mean_rate=200.0,
                                red_rms=0.02, beta=1.0, qpo_freq=f0,
                                qpo_rms=rms, qpo_q=float(rng.uniform(4, 20)),
                                seed=int(rng.integers(1, 100000)), poisson=True)
        rows.append(_features(sim["time"], sim["rate"], sim["error"]))
        labels.append(1 if has_qpo else 0)
    return rows, labels


def run(lc, meta, cfg, warnings):
    import qpoml
    from qpoml.main import collection

    rows, labels = _training_set(int(cfg.get("n_train", 30)), int(cfg.get("seed", 42)))
    target = _features(lc.time, lc.rate, lc.error)
    features = ["frequency_norm", "rms", "quality", "log_rate"]
    qpo_df = pd.DataFrame({"observation_ID": [f"syn{i}" for i in range(len(rows))],
                           "class": labels})
    ctx_df = pd.DataFrame([{**{"observation_ID": f"syn{i}"},
                            **{k: r[k] for k in features}} for i, r in enumerate(rows)])
    out = Path(cfg["_out"])
    qpo_csv, ctx_csv = out / "qpoml_qpo.csv", out / "qpoml_context.csv"
    qpo_df.to_csv(qpo_csv, index=False)
    ctx_df.to_csv(ctx_csv, index=False)
    coll = collection(random_state=int(cfg.get("seed", 42)))
    coll.load(str(qpo_csv), str(ctx_csv),
              context_preprocess={k: "as-is" for k in features},
              approach="classification")
    # QPOML's classification loader does not populate this attribute; evaluate
    # only needs its length for the gridsearch interface.
    coll.qpo_features = ["class"]
    model = RandomForestClassifier(random_state=int(cfg.get("seed", 42)))
    coll.evaluate(model, "k-fold", folds=int(cfg.get("folds", 5)),
                  repetitions=int(cfg.get("repetitions", 1)),
                  gridsearch_dictionary=cfg.get("gridsearch", {"n_estimators": [50, 100],
                                                               "max_depth": [3, 5]}),
                  stratify=True)
    from sklearn.metrics import accuracy_score, precision_score, recall_score, f1_score, roc_auc_score
    y_true = np.asarray(coll.y_test).ravel()
    y_pred = np.asarray(coll.prediction).ravel()
    stats = {"accuracy": float(accuracy_score(y_true, y_pred)),
             "precision": float(precision_score(y_true, y_pred, zero_division=0)),
             "recall": float(recall_score(y_true, y_pred, zero_division=0)),
             "f1": float(f1_score(y_true, y_pred, zero_division=0))}
    try:
        auc = float(roc_auc_score(y_true, y_pred))
    except Exception:
        auc = float(np.nanmean(coll.auc_scores)) if len(coll.auc_scores) else None
    proba = coll.evaluated_model.predict_proba(np.array([[target[k] for k in features]]))[0]
    p_qpo = float(proba[1]) if len(proba) > 1 else float(proba[0])
    payload = {"classifier_probability": p_qpo, "auc": auc,
               "performance": stats, "target_features": target,
               "n_training": len(rows), "features": features,
               "note": "QPOML probability is supporting evidence, not a standalone detection"}
    (out / "qpoml.json").write_text(json.dumps(payload, indent=2, default=float) + "\n")
    art = {"result": "qpoml.json", "qpo_csv": qpo_csv.name, "context_csv": ctx_csv.name}
    if cfg.get("figure", True):
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(5.0, 3.6), dpi=140)
            ax.hist([r["rms"] for r, y in zip(rows, labels) if y == 1], bins=10,
                    alpha=0.6, label="QPO injections")
            ax.hist([r["rms"] for r, y in zip(rows, labels) if y == 0], bins=10,
                    alpha=0.6, label="noise injections")
            ax.axvline(target["rms"], color="#dc2626", ls="--", label="target")
            ax.set_xlabel("fitted rms feature")
            ax.legend(fontsize=7)
            fig.tight_layout()
            fig.savefig(out / "qpoml_features.png")
            plt.close(fig)
            art["figure"] = "qpoml_features.png"
        except Exception:
            warnings.append("QPOML figure could not be rendered")
    warnings.append("QPOML is trained on synthetic injections at runtime; its probability is supporting evidence")
    detected = False
    return {
        "method": {"name": "QPOML RandomForest classifier (upstream framework)",
                   "implementation": "QPOML pinned commit 9331c5c",
                   "features": features, "n_training": len(rows),
                   "validation": "k-fold + ROC/AUC",
                   "significance": "classifier probability (not a detection test)"},
        "qpo": {"detected": detected, "n_candidates": 1,
                "best": {"frequency_hz": target["frequency_hz"],
                         "frequency_err_hz": None,
                         "period_s": 1 / target["frequency_hz"] if target["frequency_hz"] else None,
                         "rms_fraction": target["rms"],
                         "quality_factor": target["quality"],
                         "significance_sigma": None,
                         "significance_method": "QPOML classifier probability",
                         "classifier_probability": p_qpo,
                         "delta_bic": None, "detected": detected},
                "candidates": [{"frequency_hz": target["frequency_hz"],
                                "classifier_probability": p_qpo}]},
        "model": {"metrics": payload, "comparison": {"classifier_probability": p_qpo,
                                                     "auc": auc}},
        "artifacts": art, "warnings": warnings,
    }


def main():
    from Tools.common import run_main
    run_main("qpoml", run, description=__doc__, version="upstream 9331c5c")


if __name__ == "__main__":
    main()
