# Repository layout

```text
TimingAnalysis_ThirdPartyLibraries/
├── README.md
├── Makefile
├── requirements.txt / requirements-host.txt / requirements-dev.txt
├── CITATION.cff
├── LICENSE
├── schemas/
│   └── qpo_summary.schema.json
├── inputs/
│   ├── catalog.json                 # curated public QPO sources
│   └── <source_key>/
│       ├── source.json              # metadata + file roles + ingest options
│       ├── provenance.json          # downloaded URLs + SHA-256 (generated)
│       └── raw/                     # unmodified products (git-ignored)
├── work/
│   ├── prepared/<source_key>/       # lightcurve.fits + product.json
│   └── logs/<source_key>/           # per-tool stdout/stderr
├── outputs/
│   ├── <tool>/<source_key>/         # qpo_summary.json, tables, figures, run.json
│   ├── comparison/<source_key>/     # consensus, disagreements, figure
│   ├── scores/<source_key>/         # injection/recovery scores
│   ├── report/<source_key>/         # report.html + report.md
│   ├── qpo_catalog.json/.csv        # generated aggregate
│   └── output_catalog.json          # generated SHA-256 manifest
├── pipeline/
│   ├── io_layout.py                 # canonical paths
│   ├── ingest.py                    # FITS event lists and light curves
│   ├── missions.py                  # PI→keV and mission energy defaults
│   ├── prepare_inputs.py            # raw -> canonical light curve
│   ├── simulate.py                  # synthetic QPO light curves
│   ├── simulate_events.py           # energy-dependent synthetic event lists
│   ├── tool_registry.py             # the tool matrix (single vocabulary)
│   ├── tool_capabilities.py         # threads, long runs, GPU
│   ├── plan_analysis.py             # data-aware method recommendation
│   ├── run_tools.py                 # local/docker orchestration
│   ├── collect_results.py           # aggregate envelopes
│   ├── compare_qpo_tools.py         # uniform thresholds, clustering, best fit
│   ├── score_fits.py                # injection/recovery
│   ├── upper_limits.py              # 90% rms limits for non-detections
│   ├── run_multiband.py             # cross-band coherence container
│   ├── analyze.py                   # one-command user entry point
│   ├── autonomous.py                # fetch→prepare→plan→run→report
│   ├── smoke_test.py                # Docker CI smoke test
│   ├── make_report.py               # HTML/Markdown report
│   ├── validate_outputs.py          # JSON schema + physics sanity
│   ├── research_query.py            # bounded physics-intern run (optional)
│   ├── audit_repo.py                # layout and data hygiene
│   ├── build_output_manifest.py     # SHA-256 catalogue
│   ├── fetch_data.py                # TESS/XMM/HEASARC + direct-URL downloads with SHA-256 provenance
│   ├── statistics.py                # shared PDS/likelihood/significance code
│   └── runners/                     # docker/legacy wrappers
├── Tools/
│   ├── common.py                    # LightCurve, envelope, timing, plotting
│   ├── base/Dockerfile              # shared pinned Python stack
│   ├── <tool>/run.py                # one adapter per method
│   ├── <tool>/Dockerfile            # one image per tool
│   ├── phase_resolved/              # phase-resolved spectral timing
│   ├── multiband_timing/            # cross-band coherence/lag
│   ├── spectral_timing/             # rms/covariance/lag + phase PHA
│   ├── vmd4qpo/                     # upstream VMD, pinned clone
│   └── <tool>/README.md             # build/run/caveat notes
├── pipeline/runners/
│   ├── build_images.sh              # base + every tool image
│   ├── run_tool_docker.sh           # generic --network none runner
│   ├── run_<tool>_docker.sh         # per-tool wrappers
│   └── record_image_digests.sh
├── configs/<tool>/default.json
├── research/                         # optional physics-intern sidecar
│   ├── README.md
│   ├── qpo_method_audit.yaml
│   └── config.deepseek.yaml
├── docs/
├── workflow/Snakefile
└── tests/
```

## Canonical paths

- **Source key**: `<name>_<band>`, e.g. `SYNTH_QPO_X-ray`, `REJ1034p396_X-ray`.
  The band is part of the key because the same object in two bands is two
  datasets with different systematics.
- **Input**: `inputs/<key>/source.json` + `raw/`.
- **Prepared**: `work/prepared/<key>/lightcurve.fits` + `product.json`.
- **Output**: `outputs/<tool>/<key>/` — tool first, so a tool's products across
  sources sit together, matching the reference AGN repository.

## Generated vs committed

| generated (ignored) | committed |
|---|---|
| `work/` (incl. `work/prepared/`, `work/logs/`, survey checkpoints) | `source.json` manifests |
| `inputs/*/raw/*` | `inputs/catalog.json` |
| all of `outputs/` except `outputs/README.md` (envelopes, catalogues, reports, figures) | `outputs/README.md` only |
| `docs/image_digests.json`, generated `configs/*/_fixed_auto.json` | tracked configs and docs |
| `dist/` release bundles | bundle recipe (`make release-bundle`) |

The policy is: keep the analysis reproducible, not the bytes.  A cloned
repository restores any dataset from its `source.json` URL and re-runs the
pipeline.  `outputs/README.md` is the only tracked file under `outputs/`;
`qpo_summary.json` envelopes, catalogues and reports are generated products
attached to CI/release artifacts, not committed files.

## Naming conventions

- Tools: lowercase, `snake_case`, matching the registry.
- Families: `fourier`, `periodogram`, `wavelet`, `gp`, `bayes`,
  `decomposition`, `phase`, `multiband`, `spectral_timing`, `spectral_fit`,
  `mass`, `archival_timing`, `simulation`.
- Config keys use units in the name: `f_min_hz`, `bin_time_s`, `duration_s`.
- Envelope fields: `frequency_hz`, `period_s`, `rms_fraction`,
  `significance_sigma`, `delta_bic`, `log_bayes_factor`.

## Adding a source

```text
inputs/MY_SOURCE/source.json
inputs/MY_SOURCE/raw/<product>
```

Then:

```bash
python pipeline/prepare_inputs.py --source MY_SOURCE --force
python pipeline/plan_analysis.py --source MY_SOURCE
```

No code changes are needed for a new object; only a new adapter is needed for a
new method.
