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
# resulting image is ~12.5 GB (7.81 GB measured); the build cache peaks at
# ~25 GB, so build it on demand on a machine with >= 25 GB free disk, then
# build qpo/xronos_pds:
#
#   bash Tools/heasoft/build_official.sh --preflight   # fast PASS/FAIL checks
#   bash Tools/heasoft/build_official.sh               # download + docker build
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
#
# tcsh: the official Makefile declares SHELL = tcsh but its only commands are
# portable POSIX shell.  This script never requires tcsh: the recipe is read
# with `make -e SHELL=/bin/sh -n image` and asserted equal to the explicit
# `docker build` argv used below, then that argv is run directly.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
WORK_DIR="${WORK_DIR:-$ROOT/work/heasoft_official}"
IMAGE="${IMAGE:-heasoft:v6.37.1}"
VERSION="${VERSION:-6.37.1}"

HEASOFT_DOCKER_TARBALL_URL="${HEASOFT_DOCKER_TARBALL_URL:-https://heasarc.gsfc.nasa.gov/FTP/software/lheasoft/release/heasoft-6.37.1docker1.05.tar}"
HEASOFT_DOCKER_TARBALL_SHA256="${HEASOFT_DOCKER_TARBALL_SHA256:-1f7c2ca3c791e60c890037ce6443870c63b640fa6fd65c89cb82ce77abe5ccd0}"
TARBALL="$WORK_DIR/heasoft-6.37.1docker1.05.tar"
SRC_DIR="$WORK_DIR/heasoft-6.37.1docker1.05"
PREFLIGHT_DIR="$WORK_DIR/preflight_kit"
LOG="$WORK_DIR/build.log"

log() { printf '[build_official] %s\n' "$*" >&2; }
die() { log "ERROR: $*"; exit 1; }

usage() {
  cat >&2 <<'EOF'
usage: bash Tools/heasoft/build_official.sh [--preflight]

  (no option)   verify the pinned kit, assert the official recipe matches the
                explicit docker build, then build heasoft:v6.37.1
  --preflight   run the fast checks only (docker, >=25 GB free, kit HEAD and
                sha256, tcsh detection, recipe equivalence); no image build
EOF
}

PREFLIGHT=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --preflight) PREFLIGHT=1 ;;
    -h|--help) usage; exit 0 ;;
    *) usage; die "unknown argument: $1" ;;
  esac
  shift
done

# ---------------------------------------------------------------- kit helpers
verify_kit_sha256() {
  echo "$HEASOFT_DOCKER_TARBALL_SHA256  $TARBALL" | sha256sum -c - >/dev/null 2>&1
}

ensure_kit() {
  mkdir -p "$WORK_DIR"
  if [[ -f "$TARBALL" ]] && ! verify_kit_sha256; then
    log "existing tarball has the wrong sha256; re-downloading"
    rm -f "$TARBALL"
  fi
  if [[ ! -f "$TARBALL" ]]; then
    log "downloading $HEASOFT_DOCKER_TARBALL_URL"
    if ! curl -fL --retry 3 --retry-delay 5 --max-time 600 \
        -o "$TARBALL.part" "$HEASOFT_DOCKER_TARBALL_URL"; then
      rm -f "$TARBALL.part"
      log "ERROR: download failed: $HEASOFT_DOCKER_TARBALL_URL"
      return 1
    fi
    mv "$TARBALL.part" "$TARBALL"
  fi
  if ! verify_kit_sha256; then
    log "ERROR: sha256 mismatch for $TARBALL (expected $HEASOFT_DOCKER_TARBALL_SHA256)"
    return 1
  fi
  TARBALL_SHA256="$(sha256sum "$TARBALL" | cut -d' ' -f1)"
  return 0
}

unpack_kit() {
  local dest="$1"
  rm -rf "$dest"
  mkdir -p "$dest"
  if ! tar -xf "$TARBALL" -C "$dest"; then
    log "ERROR: cannot unpack $TARBALL"
    return 1
  fi
  [[ -f "$dest/Dockerfile" ]] || { log "ERROR: no Dockerfile in $dest"; return 1; }
  [[ -f "$dest/Makefile" ]] || { log "ERROR: no Makefile in $dest"; return 1; }
  grep -q "FROM ubuntu:26.04" "$dest/Dockerfile" \
    || log "WARNING: unexpected base image in official Dockerfile"
  return 0
}

# The official recipe, read with a POSIX shell so an absent tcsh is irrelevant.
official_docker_build() {
  local src="$1"
  ( cd "$src" && make -e SHELL=/bin/sh -n image 2>/dev/null ) \
    | sed -n 's/^[[:space:]]*-\{0,1\}docker build /docker build /p' \
    | awk 'NR == 1 { print }'
}

# Assert that the official `image` recipe equals the explicit argv we execute.
# Returns 0/1 and leaves the compared strings in RECIPE_EXPECTED/RECIPE_ACTUAL.
check_recipe_equivalence() {
  local src="$1"
  RECIPE_EXPECTED="docker build --network=host --build-arg version=$VERSION -t $IMAGE ."
  RECIPE_ACTUAL="$(official_docker_build "$src" || true)"
  [[ "$RECIPE_ACTUAL" == "$RECIPE_EXPECTED" ]]
}

# ------------------------------------------------------------------ preflight
preflight() {
  local failures=0 passes=0 warnings=0 free_kb need_kb headers code length
  local docker_version docker_root kit_ok=0

  pf_pass() { printf '[PASS] %s\n' "$*"; passes=$((passes + 1)); }
  pf_fail() { printf '[FAIL] %s\n' "$*"; failures=$((failures + 1)); }
  pf_warn() { printf '[WARN] %s\n' "$*"; warnings=$((warnings + 1)); }

  printf '[build_official] preflight for %s (%s)\n' "$IMAGE" "$VERSION"

  # 1. Docker client + daemon.
  if command -v docker >/dev/null 2>&1; then
    if docker_version="$(timeout 30 docker info --format '{{.ServerVersion}}' 2>/dev/null)"; then
      pf_pass "docker: server $docker_version"
    else
      pf_fail "docker: client found but the daemon is not reachable"
    fi
  else
    pf_fail "docker: not found in PATH"
    docker_version=""
  fi

  # 2. Disk headroom.  Use the repository filesystem and, when Docker reports
  #    it, the Docker root; the smaller free figure is the one that matters.
  # The official HEASoft image is ~12.5 GB by the HEASARC figure (7.81 GB
  # measured here) and the serial build cache peaks at ~25 GB, so require
  # 25 GB free rather than the earlier 15 GB floor.
  need_kb=$((25 * 1024 * 1024))
  free_kb="$(df -Pk "$ROOT" | awk 'NR == 2 { print $4 }')"
  if [[ -n "$docker_version" ]]; then
    docker_root="$(docker info --format '{{.DockerRootDir}}' 2>/dev/null || true)"
    if [[ -n "$docker_root" && -d "$docker_root" ]]; then
      local docker_free
      docker_free="$(df -Pk "$docker_root" | awk 'NR == 2 { print $4 }')"
      if [[ -n "$docker_free" && "$docker_free" -lt "$free_kb" ]]; then
        free_kb="$docker_free"
      fi
    fi
  fi
  if [[ -n "$free_kb" && "$free_kb" -ge "$need_kb" ]]; then
    pf_pass "disk: $(awk -v k="$free_kb" 'BEGIN { printf "%.1f", k / 1048576 }') GB free >= 25 GB"
  else
    pf_fail "disk: ${free_kb:-unknown} KB free < 25 GB (need $need_kb KB; image ~12.5 GB + ~25 GB build cache)"
  fi

  # 3. HEAD on the pinned kit URL.
  if command -v curl >/dev/null 2>&1; then
    headers="$(curl -sSIL --max-time 30 "$HEASOFT_DOCKER_TARBALL_URL" 2>/dev/null || true)"
    code="$(awk 'toupper($1) ~ /^HTTP\// { c = $2 } END { print c }' <<<"$headers")"
    length="$(awk 'BEGIN { IGNORECASE = 1 } /^content-length:/ { gsub(/\r/, ""); c = $2 } END { print c }' <<<"$headers")"
    if [[ "$code" == "200" ]]; then
      pf_pass "kit HEAD: HTTP 200, ${length:-unknown} B"
    else
      pf_fail "kit HEAD: HTTP ${code:-none} for $HEASOFT_DOCKER_TARBALL_URL"
    fi
  else
    pf_fail "kit HEAD: curl not found in PATH"
  fi

  # 4. Pinned kit sha256 (downloads the ~30 kB kit if it is not cached).
  if ensure_kit; then
    kit_ok=1
    pf_pass "kit sha256: $TARBALL_SHA256 ($(stat -c%s "$TARBALL") B)"
  else
    pf_fail "kit sha256: expected $HEASOFT_DOCKER_TARBALL_SHA256"
  fi

  # 5. tcsh detection: informational, because the recipe is read with a POSIX
  #    shell override and the explicit docker argv is tcsh-free.
  if command -v tcsh >/dev/null 2>&1; then
    pf_pass "tcsh: $(command -v tcsh) (not needed by this script)"
  else
    pf_warn "tcsh: not installed (not required; make -e SHELL=/bin/sh -n image supplies the recipe)"
  fi

  # 6. Official recipe == the explicit command this script executes.
  if command -v make >/dev/null 2>&1; then
    if [[ "$kit_ok" != "1" ]]; then
      pf_fail "recipe equivalence: skipped (kit sha256 failed)"
    elif unpack_kit "$PREFLIGHT_DIR"; then
      if check_recipe_equivalence "$PREFLIGHT_DIR"; then
        pf_pass "recipe equivalence: $RECIPE_ACTUAL"
      else
        pf_fail "recipe equivalence: expected '$RECIPE_EXPECTED', official '${RECIPE_ACTUAL:-<none>}'"
      fi
    else
      pf_fail "recipe equivalence: could not unpack the official kit"
    fi
    rm -rf "$PREFLIGHT_DIR"
  else
    pf_fail "recipe equivalence: make not found in PATH"
  fi

  if [[ "$failures" -eq 0 ]]; then
    printf 'RESULT: PASS (%d passed, %d failed, %d warning(s))\n' \
      "$passes" "$failures" "$warnings"
    return 0
  fi
  printf 'RESULT: FAIL (%d passed, %d failed, %d warning(s))\n' \
    "$passes" "$failures" "$warnings"
  return 1
}

if [[ "$PREFLIGHT" == "1" ]]; then
  preflight
  exit $?
fi

# ---------------------------------------------------------------- build path
command -v docker >/dev/null 2>&1 || die "docker not found in PATH"
command -v sha256sum >/dev/null 2>&1 || die "sha256sum not found"
command -v curl >/dev/null 2>&1 || die "curl not found"
command -v make >/dev/null 2>&1 || die "make not found (needed for recipe equivalence)"

if docker image inspect "$IMAGE" >/dev/null 2>&1 && [[ "${FORCE:-0}" != "1" ]]; then
  log "image $IMAGE already exists; nothing to do (FORCE=1 to rebuild)"
  docker image inspect "$IMAGE" \
    --format 'repo={{index .RepoTags 0}} id={{.Id}} size={{.Size}} created={{.Created}}' >&2
  exit 0
fi

mkdir -p "$WORK_DIR"
cd "$WORK_DIR"

# 1. Pinned build kit ---------------------------------------------------------
ensure_kit || die "the pinned build kit is unavailable or corrupt"
log "build kit sha256=$TARBALL_SHA256 ($(stat -c%s "$TARBALL") B)"

# 2. Unpack (the tarball is flat: Makefile/Dockerfile/README/ChangeLog) -------
unpack_kit "$SRC_DIR" || die "cannot unpack the official kit"

# 3. Assert the official `image` recipe equals the explicit docker argv ------
# `make -e SHELL=/bin/sh -n image` prints the recipe without running it.  This
# is a pure text check: it neither needs tcsh nor rebuilds anything.
if check_recipe_equivalence "$SRC_DIR"; then
  log "recipe equivalence PASS: make -e SHELL=/bin/sh -n image == $RECIPE_ACTUAL"
else
  log "recipe equivalence FAIL"
  log "  expected: $RECIPE_EXPECTED"
  log "  official: ${RECIPE_ACTUAL:-<none>}"
  die "the official Makefile recipe changed; update the explicit docker build"
fi

# 4. Build exactly as the official instructions do ---------------------------
# The official Makefile target is `make image`, whose only action is the docker
# build asserted above (the Makefile sets SHELL=tcsh, which is not installed
# here, so the recipe is run directly; the arguments are identical).
export BUILDKIT_PROGRESS="${BUILDKIT_PROGRESS:-plain}"
log "building $IMAGE from the official Dockerfile; log: $LOG"
log "this compiles all of HEASoft serially inside Ubuntu 26.04 (~45-120 min)"
( cd "$SRC_DIR" && docker build --network=host \
    --build-arg version="$VERSION" -t "$IMAGE" . ) 2>&1 | tee "$LOG"

# 5. Sanity check -------------------------------------------------------------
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
