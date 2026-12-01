#!/usr/bin/env bash
# Build the OFFICIAL HEASoft 6.37.1 Docker image (heasoft:v6.37.1).
#
# Provenance: NASA/GSFC/HEASARC publish a Docker build kit as a pinned tarball
#
#   https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/docker.html
#   https://heasarc.gsfc.nasa.gov/FTP/software/lheasoft/release/heasoft-6.37.1docker1.05.tar
#
# The tarball is small (~30 kB): it contains HEASARC's own Makefile/Dockerfile.
# The Docker build itself pulls the complete HEASoft source tree
#
#   https://heasarc.gsfc.nasa.gov/FTP/software/lheasoft/lheasoft6.37.1/heasoft-6.37.1src.tar.gz
#   (960,412,389 B; upstream md5 b012d7b5ee7604ed712eca8d5d146f47)
#
# compiles it inside Ubuntu 26.04 and installs it under /opt/heasoft.  The
# resulting image is ~12.5 GB and therefore NOT built by default CI: build it on
# demand on a machine with >= 15 GB free disk, then build qpo/xronos_pds:
#
#   bash Tools/heasoft/build_official.sh          # download + docker build
#   bash pipeline/runners/build_images.sh xronos_pds
#
# The download goes to work/heasoft_official/ (gitignored, never committed).
# Re-running is cached: the image exists -> nothing happens unless FORCE=1.
#
#   FORCE=1 bash Tools/heasoft/build_official.sh  # rebuild from scratch
#   HEASOFT_DOCKER_TARBALL_URL=... SHA256=... bash Tools/heasoft/build_official.sh
#
# Requires: docker usable as the current user (the official Makefile's
# "sudo make" variant is only needed when the docker socket requires root) and
# network access to heasarc.gsfc.nasa.gov.  The official build's `make` runs
# serially, so expect 45-120 min depending on CPU.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
WORK_DIR="${WORK_DIR:-$ROOT/work/heasoft_official}"
IMAGE="${IMAGE:-heasoft:v6.37.1}"
VERSION="${VERSION:-6.37.1}"

HEASOFT_DOCKER_TARBALL_URL="${HEASOFT_DOCKER_TARBALL_URL:-https://heasarc.gsfc.nasa.gov/FTP/software/lheasoft/release/heasoft-6.37.1docker1.05.tar}"
HEASOFT_DOCKER_TARBALL_SHA256="${HEASOFT_DOCKER_TARBALL_SHA256:-1f7c2ca3c791e60c890037ce6443870c63b640fa6fd65c89cb82ce77abe5ccd0}"
TARBALL="$WORK_DIR/heasoft-6.37.1docker1.05.tar"
SRC_DIR="$WORK_DIR/heasoft-6.37.1docker1.05"
LOG="$WORK_DIR/build.log"

log() { printf '[build_official] %s\n' "$*" >&2; }
die() { log "ERROR: $*"; exit 1; }

command -v docker >/dev/null 2>&1 || die "docker not found in PATH"
command -v sha256sum >/dev/null 2>&1 || die "sha256sum not found"

if docker image inspect "$IMAGE" >/dev/null 2>&1 && [[ "${FORCE:-0}" != "1" ]]; then
  log "image $IMAGE already exists; nothing to do (FORCE=1 to rebuild)"
  docker image inspect "$IMAGE" \
    --format 'repo={{index .RepoTags 0}} id={{.Id}} size={{.Size}} created={{.Created}}' >&2
  exit 0
fi

mkdir -p "$WORK_DIR"
cd "$WORK_DIR"

# 1. Pinned build kit ---------------------------------------------------------
if [[ -f "$TARBALL" ]] && ! echo "$HEASOFT_DOCKER_TARBALL_SHA256  $TARBALL" | sha256sum -c - >/dev/null 2>&1; then
  log "existing tarball has the wrong sha256; re-downloading"
  rm -f "$TARBALL"
fi
if [[ ! -f "$TARBALL" ]]; then
  log "downloading $HEASOFT_DOCKER_TARBALL_URL"
  curl -fL --retry 3 --retry-delay 5 --max-time 600 -o "$TARBALL.part" "$HEASOFT_DOCKER_TARBALL_URL"
  mv "$TARBALL.part" "$TARBALL"
fi
echo "$HEASOFT_DOCKER_TARBALL_SHA256  $TARBALL" | sha256sum -c - \
  || die "sha256 mismatch for $TARBALL (expected $HEASOFT_DOCKER_TARBALL_SHA256)"
TARBALL_SHA256="$(sha256sum "$TARBALL" | cut -d' ' -f1)"
log "build kit sha256=$TARBALL_SHA256 ($(stat -c%s "$TARBALL") B)"

# 2. Unpack (the tarball is flat: Makefile/Dockerfile/README/ChangeLog) -------
rm -rf "$SRC_DIR"
mkdir -p "$SRC_DIR"
tar -xf "$TARBALL" -C "$SRC_DIR"
[[ -f "$SRC_DIR/Dockerfile" ]] || die "no Dockerfile in $SRC_DIR"
[[ -f "$SRC_DIR/Makefile" ]] || die "no Makefile in $SRC_DIR"
grep -q "FROM ubuntu:26.04" "$SRC_DIR/Dockerfile" || log "WARNING: unexpected base image in official Dockerfile"

# 3. Build exactly as the official instructions do ----------------------------
# The official Makefile target is `make image`, whose only action is
#   docker build --network=host --build-arg version=6.37.1 -t heasoft:v6.37.1 .
# (the Makefile sets SHELL=tcsh, which is not installed here, so the recipe is
# run directly; the arguments are identical).
log "building $IMAGE from the official Dockerfile; log: $LOG"
log "this compiles all of HEASoft serially inside Ubuntu 26.04 (~45-120 min)"
( cd "$SRC_DIR" && docker build --progress=plain --network=host \
    --build-arg version="$VERSION" -t "$IMAGE" . ) 2>&1 | tee "$LOG"

# 4. Sanity check -------------------------------------------------------------
docker run --rm --entrypoint bash "$IMAGE" -lc '
  set -e
  echo "HEADAS=$HEADAS"
  command -v powspec xspec fversion
  python3 --version
  printf "exit\n" | xspec 2>&1 | grep -m1 "XSPEC version"
  printf "\n" | powspec 2>&1 | grep -m1 powspec || true
'
digest="$(docker image inspect "$IMAGE" --format '{{index .RepoDigests 0}}' 2>/dev/null || true)"
[[ -n "$digest" ]] || digest="local-only ($(docker image inspect "$IMAGE" --format '{{.Id}}'))"
{
  echo "image=$IMAGE"
  echo "tarball_url=$HEASOFT_DOCKER_TARBALL_URL"
  echo "tarball_sha256=$TARBALL_SHA256"
  echo "image_digest=$digest"
  echo "built_at=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  docker image inspect "$IMAGE" --format 'size_bytes={{.Size}}'
  docker image ls "$IMAGE" --format 'docker_size={{.Size}}'
} | tee "$WORK_DIR/official_image_info.txt"
log "done: $IMAGE"
