#!/usr/bin/env bash
# Event-list path for MaLTPyNT (NuSTAR/XMM); the standard --lc path is not
# supported by the pinned upstream release, so this is a separate entry point.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
IMAGE="qpo/maltpynt_pds:latest"
HOST_EVENT="${1:?usage: run_maltpynt_event_docker.sh EVENT --caldb DIR --out DIR [--config FILE]}"
shift
if ! docker image inspect "$IMAGE" >/dev/null 2>&1; then
  echo "image $IMAGE is not built; run: bash pipeline/runners/build_images.sh maltpynt_pds" >&2
  exit 125
fi
EVENT_ARGS=()
if [[ "$HOST_EVENT" == /* ]]; then
  EVENT_ARGS=(-v "$(dirname "$HOST_EVENT"):/data:ro")
  HOST_EVENT="/data/$(basename "$HOST_EVENT")"
fi
exec docker run --rm --network none --user "$(id -u):$(id -g)" \
  -e HOME=/tmp -e QPO_IN_CONTAINER=1 \
  -v "${ROOT}:/work" -w /work \
  "${EVENT_ARGS[@]}" \
  ${QPO_CALDB:+-v "${QPO_CALDB}:/caldb:ro" -e CALDB=/caldb} \
  "$IMAGE" --event "$HOST_EVENT" "$@"
