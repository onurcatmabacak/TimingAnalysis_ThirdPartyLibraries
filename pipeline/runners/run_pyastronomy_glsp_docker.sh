#!/usr/bin/env bash
set -euo pipefail
exec "$(dirname "${BASH_SOURCE[0]}")/run_tool_docker.sh" pyastronomy_glsp "$@"
