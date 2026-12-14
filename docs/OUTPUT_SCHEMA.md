# Output schema

Every tool writes `outputs/<tool>/<source_key>/qpo_summary.json` against
[`schemas/qpo_summary.schema.json`](../schemas/qpo_summary.schema.json).  The
envelope is the comparison contract: if a field cannot be filled honestly, it is
`null`, not zero.

## 1. A minimal example

```json
{
  "schema_version": "1.0",
  "source": {
    "key": "SYNTH_QPO_X-ray",
    "class": "bh_lmxb",
    "band": "X-ray",
    "duration_s": 19999.9,
    "n_points": 200000,
    "sampling_s": 0.1,
    "regular_sampling": true,
    "expected_qpo_hz": 1.5
  },
  "tool": {
    "name": "stingray_pds",
    "version": "2.3.2",
    "family": "fourier",
    "licence": "MIT",
    "source_url": "https://github.com/StingraySoftware/stingray",
    "status": "local",
    "third_party": true
  },
  "method": {
    "name": "Stingray AveragedPowerspectrum + MLE Lorentzian",
    "normalization": "fractional rms",
    "n_segments": 16,
    "frequency_grid": {"f_min_hz": 5e-05, "f_max_hz": 5.0, "n": 12498}
  },
  "qpo": {
    "detected": true,
    "n_candidates": 5,
    "best": {
      "frequency_hz": 1.498366,
      "frequency_err_hz": 0.0019,
      "period_s": 0.6674,
      "fwhm_hz": 0.191,
      "quality_factor": 15.7,
      "rms_fraction": 0.132,
      "significance_sigma": 37.1,
      "significance_method": "one-sided Gaussian-equivalent LRT (boundary-corrected p=0.5*chi2.sf(2*dlnL, 3); sigma=norm.isf(p))",
      "delta_bic": 10174.7,
      "detected": true
    },
    "candidates": [{"frequency_hz": 1.498, "power": 0.21}]
  },
  "model": {
    "null": {"family": "powerlaw", "params": {"amp": 0.02, "alpha": 0.1}, "bic": -52000},
    "alternative": {"params": {"f0": 1.498, "q": 15.7, "rms": 0.132}, "bic": -62000},
    "comparison": {"delta_bic": 10174.7, "delta_aic": 10180, "bayes_factor": null}
  },
  "performance": {
    "wall_time_s": 3.46,
    "cpu_time_s": 12.1,
    "max_rss_mb": 180,
    "threads": 4,
    "intra_object_parallel": true
  },
  "warnings": [],
  "artifacts": {"periodogram": "periodogram.csv", "figure": "figure.png"}
}
```

## 2. Fields

### `source`

| field | meaning |
|---|---|
| `key` | canonical `<name>_<band>` source key |
| `class` | `agn`, `bh_lmxb`, `ns_lmxb`, `hmxb`, `ulx`, `hlx`, `grb`, `any` |
| `band` | radio, submm, IR, optical, UV, X-ray, gamma-ray, multi |
| `duration_s` | baseline `T` (last minus first time) |
| `n_points` | number of bins used |
| `sampling_s` | median bin width |
| `regular_sampling` | true if all gaps are within 2% of the median |
| `expected_qpo_hz` | literature/expected frequency, if any |

### `tool`

| field | meaning |
|---|---|
| `name` | registry name |
| `version` | upstream package version, if available |
| `family` | fourier, periodogram, wavelet, gp, bayes, decomposition, simulation |
| `status` | local, reference, docker, external |
| `third_party` | false for this repository's reference implementations |

### `method`

Free-form but must include `name`, the frequency grid, the normalisation and
the significance method.  This is what makes a frequency comparable.

### `qpo.best`

| field | meaning |
|---|---|
| `frequency_hz` | centroid; always quote `1/T` beside it |
| `frequency_err_hz` | statistical error, if the method provides one |
| `period_s` | `1/f` |
| `fwhm_hz` / `quality_factor` | line width; required to distinguish a QPO from a broad bump |
| `rms_fraction` | fractional rms amplitude (0–1) |
| `power` | periodogram value at the peak (units depend on the method) |
| `significance_sigma` | one-sided Gaussian-equivalent sigma (`sigma = norm.isf(p)`); may be capped |
| `significance_method` | the null and the test, in words |
| `log10_fap` | log10 false-alarm probability, when defined |
| `delta_bic` / `delta_aic` | null minus alternative (positive favours the QPO) |
| `log_bayes_factor` | `ln Z_qpo - ln Z_null` for nested sampling |
| `detected` | the tool's own verdict |

A tool may add fields (e.g. `time_of_max_s`, `quality_factor_err`,
`coherent_fraction`, `imf_index`); the comparator ignores unknown fields.

### `model`

The null and alternative parameter dictionaries, plus the comparison.  A tool
that cannot fit a model writes `{"comparison": {"note": "..."}}` and leaves the
evidence fields `null`.

### `performance`

Wall time, CPU time, peak RSS, thread budget and whether the time reflects
intra-object parallelisation.  The orchestrator sets `OMP_NUM_THREADS` from
`pipeline/tool_capabilities.py`.

### `artifacts`

Paths relative to the tool/source directory.  The validator checks that every
listed file exists.

## 3. Detection semantics

The comparator (`pipeline/compare_qpo_tools.py`) defines:

```python
best = summary["qpo"]["best"]
detected = summary["qpo"]["detected"] and not best.get("window_contaminated") and (
    (best.get("log_bayes_factor") is not None and best["log_bayes_factor"] >= 5.0) or
    (best.get("significance_sigma") is not None and best["significance_sigma"] >= 3.0)
)
```

`significance_sigma` is the **one-sided** Gaussian-equivalent sigma
(`sigma = norm.isf(p)`), the same convention as `pipeline/statistics.py`; a
nominal 3σ is `p = 1.35e-3`, not a doubled two-sided tail.

A **consensus** requires at least two independent `family` values in the same
frequency cluster.  The cluster tolerance is
`max(2/T, 0.05 f)`, i.e. two resolution elements or 5%, whichever is larger.

The **best fit** is the highest-evidence member of the consensus cluster.  The
weighted mean of the cluster is reported separately, together with the spread;
a broad QPO makes the weighted mean over-precise, so the spread is the honest
systematic.

## 4. Output catalogue

`outputs/qpo_catalog.json` aggregates every envelope:

```json
{
  "schema_version": "1.0",
  "n_rows": 16,
  "rows": [{"source": "...", "tool": "...", "detected": true, "frequency_hz": 1.498, ...}],
  "envelopes": [{"tool": "...", "source": "...", "summary": {...}}]
}
```

`outputs/output_catalog.json` is a SHA-256 catalogue of every output file
(`pipeline/build_output_manifest.py`).

## 5. Comparison and score files

`outputs/comparison/<source>/comparison.json`:

```json
{
  "summary": {"n_tools": 12, "n_detected": 8, "consensus": true,
              "consensus_frequency_hz": 1.5378, "consensus_spread_hz": 0.102,
              "reference_frequency_hz": 1.50625, "reference_tool": "bayes_lorentz"},
  "best_fit": {"frequency_hz": 1.50625, "reference_tool": "bayes_lorentz",
               "independent_method_families": 5, "status": "consensus"},
  "clusters": [...],
  "disagreements": [...],
  "tools": [...]
}
```

`outputs/scores/<source>/scores.json` compares each tool with the injected
truth and marks `matched` if the recovered frequency is within
`max(3/T, 0.1 f_true)`.  For a pure-noise control, `matched` means a **correct
rejection**, and `n_false_positives` counts detections.

## 6. Versioning

`SCHEMA_VERSION = "1.0"`.  Additive fields do not bump the version; removing or
changing the meaning of a field does.  The schema and
`Tools/common.py:make_result` must be updated together.
