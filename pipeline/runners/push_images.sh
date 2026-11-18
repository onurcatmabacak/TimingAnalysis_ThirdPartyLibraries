#!/usr/bin/env bash
# Push qpo/* images to a registry and record their repo digests.
#
#   QPO_REGISTRY=ghcr.io/OWNER bash pipeline/runners/push_images.sh
#   QPO_REGISTRY=localhost:5000 bash pipeline/runners/push_images.sh qpo/base
#
# Requires an authenticated `docker login` for the target registry.  The script
# never pushes by default; it is opt-in because image publication is a release
# action, not a test step.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
REGISTRY="${QPO_REGISTRY:?set QPO_REGISTRY, e.g. ghcr.io/onurcatmabacak}"
IMAGES=("$@")
if [[ ${#IMAGES[@]} -eq 0 ]]; then
  mapfile -t IMAGES < <(docker images --format '{{.Repository}}:{{.Tag}}' | grep '^qpo/' | sort)
fi
mkdir -p docs
DIGESTS=docs/image_digests.json
[[ -f "$DIGESTS" ]] || echo '{}' > "$DIGESTS"
python3 - "$DIGESTS" "$REGISTRY" "${IMAGES[@]}" <<'PY'
import json, subprocess, sys
path, registry, *images = sys.argv[1:]
data = json.load(open(path))
for image in images:
    local, _, tag = image.partition(":")
    name = local.split("/", 1)[-1]
    target = f"{registry}/{name}:{tag or 'latest'}"
    subprocess.run(["docker", "tag", image, target], check=True)
    subprocess.run(["docker", "push", target], check=True)
    out = subprocess.run(["docker", "inspect", "--format", "{{json .RepoDigests}}", target],
                         capture_output=True, text=True, check=True).stdout
    digests = json.loads(out)
    repo = target.rsplit(":", 1)[0]
    matching = [d for d in digests if d.startswith(repo + "@")]
    data[target] = matching[0] if matching else (digests[0] if digests else None)
    print(f"{target} -> {data[target]}")
json.dump(data, open(path, "w"), indent=2, sort_keys=True)
open(path, "a").write("\n")
PY
