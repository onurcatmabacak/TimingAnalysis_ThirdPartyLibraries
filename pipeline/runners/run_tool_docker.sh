#!/usr/bin/env bash
# Generic container entry point.  Arguments are container-relative paths
# (--lc work/prepared/KEY/lightcurve.fits, --out outputs/TOOL/KEY, ...).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
TOOL="${1:?usage: run_tool_docker.sh TOOL --lc ... --out ...}"
shift
prev=""
for arg in "$@"; do
  if [[ "$prev" == "--config" && "$arg" == /* ]]; then
    echo "--config must be repository-relative (only the repo is mounted at /work): $arg" >&2
    exit 2
  fi
  prev="$arg"
done
IMAGE="qpo/${TOOL}:latest"
if ! docker image inspect "$IMAGE" >/dev/null 2>&1; then
  echo "image $IMAGE is not built; run: bash pipeline/runners/build_images.sh ${TOOL}" >&2
  exit 125
fi
NAME_ARGS=()
# Optional explicit container name (used by the XRONOS survey so a timed-out
# run can be force-removed by name instead of leaking).
if [[ -n "${QPO_CONTAINER_NAME:-}" ]]; then
  NAME_ARGS=(--name "$QPO_CONTAINER_NAME")
  # A crashed earlier run may have left the named container behind; reuse of
  # the name must not fail the new observation.
  docker rm -f "$QPO_CONTAINER_NAME" >/dev/null 2>&1 || true
fi
exec docker run --rm "${NAME_ARGS[@]}" --network none \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp -e MPLCONFIGDIR=/tmp/mpl -e XDG_CACHE_HOME=/tmp/.cache \
  -e QPO_IN_CONTAINER=1 \
  -e "OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}" \
  -v "${ROOT}:/work" -w /work \
  ${QPO_CALDB:+-v "${QPO_CALDB}:/caldb:ro" -e CALDB=/caldb} \
  "$IMAGE" "$@"
