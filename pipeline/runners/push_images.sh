#!/usr/bin/env bash
# Push qpo/* images to a registry and record their repo digests.
#
#   QPO_REGISTRY=ghcr.io/OWNER bash pipeline/runners/push_images.sh
#   QPO_REGISTRY=localhost:5000 bash pipeline/runners/push_images.sh qpo/base
#
# Requires an authenticated `docker login` for the target registry.  The script
# never pushes by default; it is opt-in because image publication is a release
# action, not a test step.
#
# docs/image_digests.json uses the same per-image schema as
# record_image_digests.sh everywhere: one entry keyed by the local image name
# ``qpo/<name>:<tag>`` with keys ``id``, ``repo_digests``, ``created`` and
# ``size``.  A push appends the registry repo digest to that entry's
# ``repo_digests`` list; it never replaces the entry with a bare digest string.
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
    info = subprocess.run(["docker", "inspect", target],
                          capture_output=True, text=True, check=True).stdout
    d = json.loads(info)[0]
    digests = list(d.get("RepoDigests") or [])
    repo = target.rsplit(":", 1)[0]
    old = data.get(image)
    old_digests = list(old.get("repo_digests") or []) if isinstance(old, dict) else []
    matching = [x for x in digests if x.startswith(repo + "@")]
    merged = sorted(set(old_digests + matching + digests))
    data[image] = {
        "id": d.get("Id"),
        "repo_digests": merged,
        "created": d.get("Created"),
        "size": d.get("Size"),
    }
    print(f"{image} -> {target}: {matching[0] if matching else 'no registry digest'}")
json.dump(data, open(path, "w"), indent=2, sort_keys=True)
open(path, "a").write("\n")
PY
