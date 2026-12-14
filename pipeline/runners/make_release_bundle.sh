#!/usr/bin/env bash
# Build a deterministic, text-only release bundle under dist/.
#
# Contents: the text products in outputs/ (*.json, *.md, *.csv) plus the
# git-tracked files under docs/, configs/ and schemas/.  Binary products
# (FITS/PNG/PDF/NPZ/.p) are excluded on purpose: this is the analysable release,
# not the multi-hundred-MB image data.  Git-ignored generated files
# (docs/image_digests.json, configs/*/_fixed_auto.json) are NOT bundled:
# image digest provenance is declared in MANIFEST.image_digests instead, and
# config_sha256 covers only tracked configs, so a local build and a clean-CI
# build hash the same config set.
#
# MANIFEST.json records the git describe/commit/dirty state, the image digests
# (docs/image_digests.json when present, declared explicitly), the sha256 of
# every tracked config file, the exact generation commands and the
# Python/package versions.  SHA256SUMS then covers every bundled file except
# itself.
#
# The archive is deterministic: tar --sort=name --mtime=@<commit-date>
# --owner=0 --group=0 --numeric-owner, compressed with zstd -19 (gzip -n -9
# fallback when zstd is not installed).  zstd runs single-threaded (-T1)
# because multithreaded frames are not bit-reproducible across hosts.  Old
# qpo-analysis-* archives under dist/ are pruned before the new one is written.
# The script verifies SHA256SUMS and the archive listing before it reports
# success.
#
# Usage:
#   bash pipeline/runners/make_release_bundle.sh
#   make release-bundle
#   PYTHON=python bash pipeline/runners/make_release_bundle.sh   # CI, no .venv
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"

DIST="${DIST:-$ROOT/dist}"
PYTHON="${PYTHON:-$ROOT/.venv/bin/python}"
if [[ ! -x "$PYTHON" ]]; then
  PYTHON="$(command -v python3 || true)"
fi
[[ -n "$PYTHON" ]] || { echo "ERROR: python3 not found" >&2; exit 1; }

for cmd in git sha256sum tar find sort; do
  command -v "$cmd" >/dev/null 2>&1 || { echo "ERROR: $cmd not found" >&2; exit 1; }
done

log() { printf '[release-bundle] %s\n' "$*" >&2; }
die() { log "ERROR: $*"; exit 1; }

DESCRIBE="$(git describe --tags --always --dirty 2>/dev/null || true)"
[[ -n "$DESCRIBE" ]] || DESCRIBE="unknown"
COMMIT="$(git rev-parse HEAD 2>/dev/null || echo unknown)"
COMMIT_TS="$(git log -1 --format=%ct 2>/dev/null || date +%s)"
COMMIT_ISO="$(git log -1 --format=%cI 2>/dev/null || true)"
BRANCH="$(git rev-parse --abbrev-ref HEAD 2>/dev/null || true)"
DIRTY=false
if [[ -n "$(git status --porcelain 2>/dev/null)" ]]; then DIRTY=true; fi

NAME="qpo-analysis-$DESCRIBE"
STAGE="$DIST/$NAME"
mkdir -p "$DIST"
rm -rf "$STAGE"
mkdir -p "$STAGE"

copy_file() {
  local src="$1"
  local rel="${src#./}"
  mkdir -p "$STAGE/$(dirname "$rel")"
  cp -p "$src" "$STAGE/$rel"
}

# 1. Text products only.  The extension allow-list is the contract: FITS, PNG,
#    PDF, NPZ and pickles never enter the bundle.
n_outputs=0
while IFS= read -r -d '' f; do
  copy_file "$f"
  n_outputs=$((n_outputs + 1))
done < <(find outputs -type f \( -name '*.json' -o -name '*.md' -o -name '*.csv' \) -print0 | sort -z)

# 2. Docs, configs and schemas (skip interpreter caches and OS droppings).
#    Only git-tracked paths are bundled: generated/ignored files
#    (docs/image_digests.json, configs/*/_fixed_auto.json) must not make the
#    bundle differ between a developer checkout and a clean CI checkout.
n_meta=0
while IFS= read -r -d '' f; do
  [[ -f "$f" ]] || continue
  copy_file "$f"
  n_meta=$((n_meta + 1))
done < <(git ls-files -z -- docs configs schemas | sort -z)

[[ "$n_outputs" -gt 0 ]] || die "no text products found under outputs/"
log "staged $n_outputs output files and $n_meta docs/configs/schemas files"

# 3. MANIFEST.json.  No wall-clock values: generated_at is the commit date, so
#    a given commit produces the same manifest (package versions are recorded
#    because they can differ between hosts).
"$PYTHON" - "$STAGE" "$NAME" "$DESCRIBE" "$COMMIT" "$COMMIT_ISO" "$DIRTY" \
  "$BRANCH" "$COMMIT_TS" <<'PY'
from __future__ import annotations

import hashlib
import json
import platform
import sys
from importlib import metadata
from pathlib import Path

stage = Path(sys.argv[1])
name, describe, commit, commit_iso, dirty, branch, commit_ts = sys.argv[2:9]

# Key runtime packages: the ones that change a numerical product.  Missing
# packages are recorded explicitly (null) rather than silently omitted.
KEY_PACKAGES = (
    "numpy", "scipy", "astropy", "matplotlib", "pandas", "h5py", "numba",
    "stingray", "hendrics", "celerite2", "dynesty", "emcee", "corner",
    "jsonschema", "pytest", "pyyaml",
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


packages: dict[str, str | None] = {
    "python": platform.python_version(),
    "implementation": platform.python_implementation(),
}
for package in KEY_PACKAGES:
    try:
        packages[package] = metadata.version(package)
    except metadata.PackageNotFoundError:
        packages[package] = None

config_sha256 = {
    str(path.relative_to(stage)): sha256(path)
    for path in sorted((stage / "configs").rglob("*"))
    if path.is_file()
}

# docs/image_digests.json is git-ignored: it is not staged, but its content is
# still declared in the manifest (and its sha256 recorded) so provenance is not
# lost.  In a clean checkout without a docker run it is absent -> null.
digest_file = Path("docs") / "image_digests.json"
if digest_file.exists():
    image_digests = json.loads(digest_file.read_text())
    image_digests_sha256 = sha256(digest_file)
else:
    image_digests = None
    image_digests_sha256 = None

contents = {}
for section in ("outputs", "docs", "configs", "schemas"):
    files = [path for path in (stage / section).rglob("*") if path.is_file()]
    contents[section] = {
        "files": len(files),
        "bytes": sum(path.stat().st_size for path in files),
    }

manifest = {
    "schema": "qpo-analysis-release/1",
    "name": name,
    "generated_at": commit_iso,
    "git": {
        "describe": describe,
        "commit": commit,
        "commit_date": commit_iso,
        "dirty": dirty == "true",
        "branch": branch,
    },
    "contents": contents,
    "image_digests": image_digests,
    "image_digests_source": (
        "docs/image_digests.json (git-ignored, not bundled): "
        "declared here with its sha256" if image_digests is not None
        else "absent (docs/image_digests.json not generated at build time)"
    ),
    "image_digests_sha256": image_digests_sha256,
    "config_sha256": config_sha256,
    "config_sha256_scope": (
        "tracked files under configs/ only; generated configs/*/_fixed_auto.json "
        "are excluded from the bundle and from this hash"
    ),
    "generation_commands": [
        "SKIP_HEASOFT=1 make PYTHON=python RUFF=ruff images",
        "python pipeline/smoke_test.py",
        "make PYTHON=python RUFF=ruff demo",
        "make PYTHON=python RUFF=ruff control",
        "make PYTHON=python RUFF=ruff phase",
        "make PYTHON=python RUFF=ruff spectral-fit",
        "make PYTHON=python RUFF=ruff verify-badmet",
        "make PYTHON=python RUFF=ruff verify-archival",
        "make PYTHON=python RUFF=ruff multiband",
        "make PYTHON=python RUFF=ruff verify-multiband",
        "python pipeline/validate_outputs.py",
        "bash pipeline/runners/record_image_digests.sh",
        "bash pipeline/runners/make_release_bundle.sh",
    ],
    "packages": packages,
    "reproducibility": {
        "archive": (
            "tar --sort=name --mtime=@<commit-date> --owner=0 --group=0 "
            "--numeric-owner --format=gnu | zstd -19 -T1 (gzip -n -9 fallback)"
        ),
        "commit": commit,
        "commit_date": commit_iso,
        "config_sha256": "sha256 of every tracked file under configs/",
        "image_digests": (
            "declared from git-ignored docs/image_digests.json (not bundled)"
            if image_digests is not None else "not present at build time"
        ),
    },
}
(stage / "MANIFEST.json").write_text(
    json.dumps(manifest, indent=2, sort_keys=True) + "\n"
)
print(f"manifest: {len(config_sha256)} config hashes, "
      f"{len(packages)} package entries", file=sys.stderr)
PY

# 4. SHA256SUMS over every staged file except itself.
(
  cd "$STAGE"
  find . -type f ! -name SHA256SUMS -print0 \
    | sort -z \
    | xargs -0 sha256sum \
    | sed 's|  \./|  |'
) > "$STAGE/SHA256SUMS"
n_files="$(wc -l < "$STAGE/SHA256SUMS")"
[[ "$n_files" -gt 0 ]] || die "SHA256SUMS is empty"

# 5. Self-verify the staged tree before compressing it.
( cd "$STAGE" && sha256sum -c SHA256SUMS >/dev/null ) \
  || die "SHA256SUMS verification failed for $STAGE"
log "SHA256SUMS verified ($n_files files)"

# 6. Deterministic archive.  --mtime pins every member to the commit time, the
#    owner/group are numeric zeros, and the members are name-sorted.
TAR_FLAGS=(--sort=name --mtime="@$COMMIT_TS" --owner=0 --group=0 \
           --numeric-owner --format=gnu)
# Prune old release archives before writing the new one: dist/ should contain
# exactly the current bundle and its .sha256, not every historical build.
for old in "$DIST"/qpo-analysis-*.tar.zst "$DIST"/qpo-analysis-*.tar.gz \
           "$DIST"/qpo-analysis-*.tar.zst.sha256 "$DIST"/qpo-analysis-*.tar.gz.sha256; do
  [[ -e "$old" ]] || continue
  rm -f "$old"
done
rm -f "$DIST/$NAME".tar.zst "$DIST/$NAME".tar.gz "$DIST/$NAME".tar.*.sha256
if command -v zstd >/dev/null 2>&1; then
  ARCHIVE="$DIST/$NAME.tar.zst"
  tar "${TAR_FLAGS[@]}" -cf - -C "$DIST" "$NAME" | zstd -19 -T1 -q -o "$ARCHIVE"
  FORMAT="zstd"
else
  ARCHIVE="$DIST/$NAME.tar.gz"
  tar "${TAR_FLAGS[@]}" -cf - -C "$DIST" "$NAME" | gzip -n -9 > "$ARCHIVE"
  FORMAT="gzip"
  log "zstd not found; falling back to gzip -n -9"
fi

# 7. Verify the archive is readable and has the expected member count.
if [[ "$FORMAT" == "zstd" ]]; then
  listing="$(zstd -dc "$ARCHIVE" | tar -tf -)"
else
  listing="$(tar -tzf "$ARCHIVE")"
fi
grep -qx "$NAME/MANIFEST.json" <<<"$listing" || die "archive has no MANIFEST.json"
grep -qx "$NAME/SHA256SUMS" <<<"$listing" || die "archive has no SHA256SUMS"
n_archive_files="$(awk '!/\/$/' <<<"$listing" | wc -l)"
expected_archive_files=$((n_files + 1))  # SHA256SUMS is in the archive, not in itself
[[ "$n_archive_files" -eq "$expected_archive_files" ]] \
  || die "archive has $n_archive_files files, expected $expected_archive_files"

ARCHIVE_SHA256="$(sha256sum "$ARCHIVE" | cut -d' ' -f1)"
ARCHIVE_BYTES="$(stat -c%s "$ARCHIVE")"
printf '%s  %s\n' "$ARCHIVE_SHA256" "$(basename "$ARCHIVE")" > "$ARCHIVE.sha256"

# The staging tree is no longer needed: the archive is the deliverable.
rm -rf "$STAGE"

log "bundle:    $ARCHIVE"
log "format:    $FORMAT"
log "files:     $n_files + SHA256SUMS ($(du -sh "$DIST" 2>/dev/null | cut -f1) under $DIST)"
log "size:      $ARCHIVE_BYTES B"
log "sha256:    $ARCHIVE_SHA256"
log "verified:  SHA256SUMS OK; archive listing OK ($n_archive_files files)"
