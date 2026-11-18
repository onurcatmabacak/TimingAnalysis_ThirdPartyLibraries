# Outputs (generated, not committed)

This directory is created by the pipeline and is **not** part of the
repository.  Run a tool or the demo to populate it:

```bash
make images
make demo
```

Layout:

```text
outputs/<tool>/<source_key>/qpo_summary.json
outputs/comparison/<source_key>/
outputs/upper_limits/<source_key>/
outputs/multiband/<source_a>__<source_b>/
outputs/scores/<source_key>/
outputs/report/<source_key>/report.html
```

The `.gitignore` ignores everything here except this README.  The repository
carries the code, manifests, configs and tests needed to reproduce results.
