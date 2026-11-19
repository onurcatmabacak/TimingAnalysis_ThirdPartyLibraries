#!/usr/bin/env bash
# Build qpo/base and one image per registered detector.
#
#   bash pipeline/runners/build_images.sh              # all
#   bash pipeline/runners/build_images.sh stingray_pds # one (builds base first)
#   FORCE=1 bash pipeline/runners/build_images.sh      # no layer cache
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"

TOOLS=(
  pds_lorentz stingray_pds stingray_dynamical astropy_lsp pyastronomy_glsp
  wwz_libwwz wavelet_morlet pdm_phase gp_celerite bayes_lorentz emd_hht
  vmd_qpo pylcsim hendrics_pds phase_resolved multiband_timing spectral_timing vmd4qpo qpo_estimation qpoml maltpynt_pds badmet spectral_fit archival_timing
)
EXTRA_ARGS=()
if [[ "${FORCE:-0}" == "1" ]]; then EXTRA_ARGS+=(--no-cache); fi

build_base() {
  echo "==> qpo/base"
  docker build "${EXTRA_ARGS[@]}" -f Tools/base/Dockerfile -t qpo/base:latest .
}
build_tool() {
  local tool="$1"
  echo "==> qpo/${tool}"
  docker build "${EXTRA_ARGS[@]}" -f "Tools/${tool}/Dockerfile" -t "qpo/${tool}:latest" .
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
    if [[ "$t" == "base" ]]; then build_base; else ensure_base; build_tool "$t"; fi
  done
else
  build_base
  for t in "${TOOLS[@]}"; do build_tool "$t"; done
fi
echo "==> images"
docker images --format '{{.Repository}}:{{.Tag}} {{.Size}}' | grep '^qpo/' | sort
