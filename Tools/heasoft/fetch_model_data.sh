#!/usr/bin/env bash
# Fetch XSPEC spectral model data through the official HEASoft image.
#
# Usage:
#   bash Tools/heasoft/fetch_model_data.sh <model> [<model> ...]
#
# Example:
#   bash Tools/heasoft/fetch_model_data.sh acisabs ezdiskbb
#   bash Tools/heasoft/fetch_model_data.sh all      # ~22 GB, multi-hour
#
# Contract:
#   * the on-demand official image heasoft:v6.37.1 must already exist
#     (build it with: bash Tools/heasoft/build_official.sh)
#   * the host directory work/heasoft_modeldata/ (gitignored) is bind-mounted
#     read-write over the image's /opt/heasoft/spectral/modelData:
#         -v "$REPO/work/heasoft_modeldata:/opt/heasoft/spectral/modelData:rw"
#         -v "$REPO:/work:rw"
#   * nothing is written inside the image; files land in work/heasoft_modeldata/
#
# HEASoft 6.37.1 ships no XSPEC model data.  ftgetmodeldata insists on a
# controlling tty even when every parameter is on the command line, so each
# call is wrapped in `script -q -c ... /dev/null` (as documented in
# docs/HEASOFT_INSTALL.md section 7).
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
IMAGE="${HEASOFT_IMAGE:-heasoft:v6.37.1}"
MODELDATA="${REPO_ROOT}/work/heasoft_modeldata"

if [ "$#" -lt 1 ]; then
  echo "usage: $0 <model> [<model> ...]" >&2
  echo "  e.g. $0 acisabs ezdiskbb    (tbabs has no associated data files)" >&2
  echo "  WARNING: 'all' is ~22 GB and multi-hour on the HEASARC link" >&2
  exit 2
fi

if ! docker image inspect "$IMAGE" >/dev/null 2>&1; then
  echo "ERROR: Docker image '$IMAGE' not found." >&2
  echo "Build the on-demand official image first:" >&2
  echo "  bash Tools/heasoft/build_official.sh" >&2
  exit 1
fi

mkdir -p "$MODELDATA"

# Run as root inside the container so ftgetmodeldata can create the mount
# point contents, then hand the files back to the invoking host user.
docker run --rm \
  --user 0:0 \
  -e HOST_UID="$(id -u)" \
  -e HOST_GID="$(id -g)" \
  -v "${REPO_ROOT}:/work:rw" \
  -v "${MODELDATA}:/opt/heasoft/spectral/modelData:rw" \
  -w /work \
  --entrypoint bash \
  "$IMAGE" -lc '
    set -euo pipefail
    source /opt/heasoft/headas-init.sh
    for model in "$@"; do
      echo "[fetch_model_data] modelname=${model} modelversion=latest"
      script -q -c "ftgetmodeldata modelname=${model} modelversion=latest" /dev/null
    done
    chown -R "${HOST_UID}:${HOST_GID}" /opt/heasoft/spectral/modelData
  ' _ "$@"

n_files="$(find "$MODELDATA" -type f | wc -l)"
n_bytes="$(du -sb "$MODELDATA" | cut -f1)"
echo "[fetch_model_data] ${MODELDATA}: ${n_files} file(s), ${n_bytes} byte(s)"
