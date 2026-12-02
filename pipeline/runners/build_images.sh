#!/usr/bin/env bash
# Build the light image stack: qpo/base -> one image per detector.
#
# The HEASoft-backed tools are NOT part of the default build.  qpo/xronos_pds
# and qpo/xspec_fit need the official HEASoft image (heasoft:v6.37.1, 7.81 GB
# measured / ~12.5 GB official figure), which is built ON DEMAND by
# Tools/heasoft/build_official.sh and is never built by CI: a GitHub-hosted
# runner does not have the disk or the time budget for it (see docs/CI.md).
# The default loop skips both with a message when the official image is
# absent.
#
#   bash pipeline/runners/build_images.sh              # qpo/base + every light tool
#   bash pipeline/runners/build_images.sh stingray_pds # one tool (builds qpo/base first)
#   bash pipeline/runners/build_images.sh xronos_pds   # needs heasoft:v6.37.1 first
#   bash pipeline/runners/build_images.sh heasoft      # ON-DEMAND official HEASoft image
#   FORCE=1 bash pipeline/runners/build_images.sh      # no layer cache
#   SKIP_BASE=1 bash pipeline/runners/build_images.sh tool           # reuse qpo/base
#   SKIP_TOOLS=maltpynt_pds,pylcsim bash pipeline/runners/build_images.sh
#   SKIP_HEASOFT=1 bash pipeline/runners/build_images.sh             # accepted for
#                                                                    # compatibility;
#                                                                    # default skips it
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"

HEASOFT_IMAGE="${HEASOFT_IMAGE:-heasoft:v6.37.1}"

# Every runnable tool must appear in this list: pipeline/check_docs.py and
# tests/test_contract.py check that the registry and this script stay in sync.
TOOLS=(
  pds_lorentz stingray_pds stingray_dynamical astropy_lsp pyastronomy_glsp
  wwz_libwwz wavelet_morlet pdm_phase gp_celerite bayes_lorentz emd_hht
  vmd_qpo pylcsim hendrics_pds phase_resolved multiband_timing spectral_timing vmd4qpo qpo_estimation qpoml maltpynt_pds badmet spectral_fit archival_timing xronos_pds xspec_fit
)
# Tools whose image is built on top of the ON-DEMAND official HEASoft image.
HEASOFT_TOOLS=(xronos_pds xspec_fit)

EXTRA_ARGS=()
if [[ "${FORCE:-0}" == "1" ]]; then EXTRA_ARGS+=(--no-cache); fi

build_base() {
  echo "==> qpo/base"
  docker build "${EXTRA_ARGS[@]}" -f Tools/base/Dockerfile -t qpo/base:latest .
}

build_official_heasoft() {
  echo "==> ${HEASOFT_IMAGE} (official HEASoft image, ON-DEMAND: ~12.5 GB, 45-120 min)"
  bash Tools/heasoft/build_official.sh
}

build_tool() {
  local tool="$1"
  echo "==> qpo/${tool}"
  docker build "${EXTRA_ARGS[@]}" -f "Tools/${tool}/Dockerfile" -t "qpo/${tool}:latest" .
}

heasoft_available() {
  docker image inspect "$HEASOFT_IMAGE" >/dev/null 2>&1
}

needs_heasoft() {
  local t
  for t in "${HEASOFT_TOOLS[@]}"; do
    if [[ "$t" == "$1" ]]; then return 0; fi
  done
  return 1
}

# Returns 0 when the tool must be skipped in the default loop, printing why.
skip_in_default_loop() {
  local t="$1"
  if [[ ",${SKIP_TOOLS:-}," == *",${t},"* ]]; then
    echo "==> qpo/${t} (skipped: SKIP_TOOLS)"
    return 0
  fi
  if needs_heasoft "$t"; then
    if [[ "${SKIP_HEASOFT:-0}" == "1" ]]; then
      echo "==> qpo/${t} (skipped: SKIP_HEASOFT=1)"
      return 0
    fi
    if ! heasoft_available; then
      echo "==> qpo/${t} (skipped: needs ${HEASOFT_IMAGE} ~12.5 GB ON-DEMAND image; build with: bash Tools/heasoft/build_official.sh)"
      return 0
    fi
  fi
  return 1
}

ensure_base() {
  # The base image carries the shared Tools/pipeline/configs code, so it is
  # rebuilt once per invocation, not once per tool (which made a full build
  # re-run the shared layer 20+ times).
  if [[ "${SKIP_BASE:-0}" == "1" ]]; then return; fi
  build_base
}

if [[ $# -gt 0 ]]; then
  for t in "$@"; do
    case "$t" in
      base)
        build_base
        ;;
      heasoft)
        build_official_heasoft
        ;;
      *)
        if needs_heasoft "$t"; then
          if [[ "${SKIP_HEASOFT:-0}" == "1" ]]; then
            echo "==> qpo/${t} (skipped: SKIP_HEASOFT=1)"
            continue
          fi
          if ! heasoft_available; then
            echo "ERROR: qpo/${t} needs the ON-DEMAND official HEASoft image ${HEASOFT_IMAGE} (~12.5 GB)." >&2
            echo "       Build it first with: bash Tools/heasoft/build_official.sh" >&2
            exit 1
          fi
          build_tool "$t"
        else
          ensure_base
          build_tool "$t"
        fi
        ;;
    esac
  done
else
  build_base
  for t in "${TOOLS[@]}"; do
    if skip_in_default_loop "$t"; then continue; fi
    build_tool "$t"
  done
fi

echo "==> images"
docker images --format '{{.Repository}}:{{.Tag}} {{.Size}}' | grep '^qpo/' | sort
