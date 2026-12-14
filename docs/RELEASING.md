# Releasing the QPO analysis products

The repository produces a **text-only** release bundle.  It contains the
analysis products (`*.json`, `*.md`, `*.csv`), the documentation, the configs
and the schemas — not the FITS/PNG/PDF/NPZ/pickle data, which stay in
`outputs/` and `work/` and are regenerated from the pinned inputs.

```text
dist/qpo-analysis-<describe>.tar.zst
dist/qpo-analysis-<describe>.tar.zst.sha256
```

`<describe>` is `git describe --tags --always --dirty` (for example
`v1.0.0`, `v1.0.0-3-gabc1234`, or `abc1234-dirty`).  A `-dirty` suffix means
the working tree had uncommitted changes when the bundle was built; a release
should be cut from a clean commit.

## 1. Build the bundle

```bash
# from the repository root, with the outputs already generated
make release-bundle
```

The target is `pipeline/runners/make_release_bundle.sh`; it runs the same way in
CI, where `.venv` does not exist:

```bash
PYTHON=python bash pipeline/runners/make_release_bundle.sh
```

What it collects:

| section | contents |
|---|---|
| `outputs/` | only `*.json`, `*.md`, `*.csv` (FITS, PNG, PDF, NPZ and `.p` are excluded) |
| `docs/` | the git-tracked documentation tree |
| `configs/` | every git-tracked default/tool config (generated `configs/*/_fixed_auto.json` excluded) |
| `schemas/` | the JSON schemas |

At the bundle root it writes:

- `MANIFEST.json` — `git describe`/commit/date/dirty/branch, the image digests
  from `docs/image_digests.json` (declared in `image_digests` with its
  `image_digests_sha256`; the file itself is git-ignored and not bundled), the
  sha256 of every **tracked** file under `configs/` (`config_sha256_scope`
  records that generated configs are excluded), the exact generation commands,
  the Python and key package versions, and per-section file/byte counts.
  `generated_at` is the commit date, not the wall clock, so a given commit
  produces the same manifest (package versions are recorded because they can
  differ between hosts);
- `SHA256SUMS` — sha256 of every bundled file except `SHA256SUMS` itself.

The archive is deterministic:

```text
tar --sort=name --mtime=@<commit-date> --owner=0 --group=0 \
    --numeric-owner --format=gnu | zstd -19 -T1
```

If `zstd` is not installed the script falls back to `gzip -n -9` and writes
`dist/qpo-analysis-<describe>.tar.gz` (the `-n` suppresses the gzip timestamp).

Before reporting success the script verifies the staged tree with
`sha256sum -c SHA256SUMS`, lists the archive with `tar -t`, checks that
`MANIFEST.json` and `SHA256SUMS` are present, and compares the member count.
A failure exits non-zero, so the CI step fails too.

> Size/time: the bundle is dominated by the per-bin CSV diagnostics written by
> the tools (for example `astropy_lsp/*/periodogram.csv`).  Compression is the
> point: a few hundred MB of text compresses to a small artifact.  zstd runs
> single-threaded (`-T1`): a multithreaded frame (`-T0`) is thread-count
> dependent and not bit-reproducible across hosts.  The script prunes old
> `qpo-analysis-*` archives under `dist/` before writing the new one, so `dist/`
> holds only the current bundle and its `.sha256` sidecar.

Determinism check (two consecutive builds at the same commit must produce the
same archive sha256):

```bash
make release-bundle && sha256sum dist/*.tar.zst > /tmp/first.sha
make release-bundle && sha256sum dist/*.tar.zst > /tmp/second.sha
diff /tmp/first.sha /tmp/second.sha
```

The clean-HEAD (no `-dirty` suffix) bundle must be built after the release
commit exists; a polluted working tree is correctly reported as `-dirty` in the
bundle name and in `MANIFEST.json.git.dirty`.

## 2. Verify a bundle

The script self-verifies, but a recipient should verify independently:

```bash
# 1. check the archive digest (the sidecar is written next to the archive)
(cd dist && sha256sum -c qpo-analysis-<describe>.tar.zst.sha256)

# 2. list it without extracting
zstd -dc dist/qpo-analysis-<describe>.tar.zst | tar -tf -

# 3. extract into a scratch directory and verify every member
mkdir -p /tmp/qpo-release && tar --zstd -xf dist/qpo-analysis-<describe>.tar.zst -C /tmp/qpo-release
cd /tmp/qpo-release/qpo-analysis-<describe>
sha256sum -c SHA256SUMS
```

For the gzip fallback use `gunzip -c … | tar -tf -` and
`tar -xzf dist/qpo-analysis-<describe>.tar.gz`.

Spot-check `MANIFEST.json`:

```bash
python -c 'import json; m=json.load(open("MANIFEST.json")); print(m["git"]); print(m["reproducibility"])'
```

## 3. CI artifact

The `docker` job in `.github/workflows/ci.yml` builds the bundle **after**
`record_image_digests.sh`, only when at least one `outputs/*/*/qpo_summary.json`
exists (the `find … -print -quit` guard).  It is uploaded as the
`qpo-analysis-release` artifact with `if: always()`, and the step fails if the
bundle's `sha256sum -c` fails.

Download it with the GitHub CLI from this host:

```bash
gh run download <run-id> --name qpo-analysis-release --dir dist/
ls -l dist/
```

A failed acceptance step earlier in the job does not necessarily mean there is
no bundle: `if: always()` still builds and uploads whatever text products were
produced, with the same manifest and checksums.

## 4. Reproducibility contract

A bundle is only meaningful with its provenance.  The contract is:

1. **Commit** — `MANIFEST.json.git` records the full commit, the describe
   string, the commit date and whether the tree was dirty.  Rebuild from that
   commit; a `-dirty` bundle is a preview, not a release.
2. **Images** — `MANIFEST.json.image_digests` copies
   `docs/image_digests.json`, which `record_image_digests.sh` writes from
   `docker image inspect`.  This pins every `qpo/<tool>:latest` image by ID and
   repo digest.  If the file is absent the manifest says `not present`; cut the
   release after a run that recorded the digests.
3. **Configs** — `MANIFEST.json.config_sha256` is the sha256 of every config
   file, and `SHA256SUMS` covers the copies in the bundle.  Any changed default
   changes the hash.
4. **Archive** — sorted members, commit-time mtimes, numeric root ownership and
   a timestamp-free gzip fallback make the archive layout deterministic; the
   compressed bytes also depend on the zstd version, so record the toolchain
   (the manifest records the Python packages and `git` metadata).

The per-file checksums are the source of truth: `sha256sum -c SHA256SUMS` after
extraction is the one command a consumer must run.

## 5. Create a GitHub release from this host

`gh` is installed at `~/.local/bin/gh` on this host.  Check authentication and
the remote first:

```bash
~/.local/bin/gh auth status
git remote -v
```

The commit must already be on the remote, and the bundle must be built from
that exact commit with a **clean** working tree.  `gh release create` creates
the tag at that commit (or uses an existing tag):

```bash
git status --short                 # must be empty
git describe --tags --always       # the release name
make release-bundle

DESCRIBE="$(git describe --tags --always --dirty)"
case "$DESCRIBE" in
  v*) TAG="$DESCRIBE" ;;
  *)  TAG="v$DESCRIBE" ;;
esac
ARCHIVE="dist/qpo-analysis-${DESCRIBE}.tar.zst"
~/.local/bin/gh release create "$TAG" \
  "$ARCHIVE" "${ARCHIVE}.sha256" \
  --title "QPO analysis products ${DESCRIBE}" \
  --notes-file docs/RELEASING.md
```

Use a curated notes file for a public release rather than this document; the
command above shows the mechanics (tag, archive, checksum sidecar, title).  If
the tag does not exist yet, create it on the server with
`gh release create` only after the commit has been pushed — this repository's
agent workflow never runs `git commit`, `git push` or a release command itself.

## 6. What is deliberately not in the bundle

- FITS, PNG, PDF, NPZ and pickle products: binary, large, and regenerable.
- `outputs/` directories that were never generated in the CI run.
- Docker images: only their digests are recorded.
- The HEASoft image (~12.5 GB): see [`CI.md`](CI.md) and
  [`HEASOFT_INSTALL.md`](HEASOFT_INSTALL.md); the bundle records the image
  digests, not the image.
