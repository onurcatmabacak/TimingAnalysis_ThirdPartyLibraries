# Tools

Each subdirectory is one adapter.  The contract is intentionally small:

```python
from Tools import common
from pipeline.tool_registry import get

def run(lc, meta, cfg, warnings):
    ...
    return {"method": {...}, "qpo": {...}, "model": {...},
            "artifacts": {...}, "warnings": warnings}

def main():
    run_main("tool_name", run, description=__doc__, version="x.y")

if __name__ == "__main__":
    main()
```

`common.run_main` parses `--lc`, `--product`, `--out`, `--config`, times the
call, writes `qpo_summary.json`, and records a failure without killing a batch.

The adapter must not read `inputs/` or `outputs/` directly: the canonical light
curve is the only input, and the output directory is the only output.

Reference implementations (`pds_lorentz`, `pdm_phase`, `vmd_qpo`) are clearly
marked in the registry; they are not third-party code.

`badmet` and `spectral_fit` are the two adapters that read more than the
canonical light curve: BADMET can use its pinned paper tables, and
`spectral_fit` reads the phase-resolved PHA products written by
`spectral_timing` (configured with `phase_spectra_dir`, plus an RMF/ARF for real
data).  Both still write the same `qpo_summary.json` envelope and declare
`qpo.detected = false` because they are not QPO searches.
