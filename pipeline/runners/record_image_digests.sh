#!/usr/bin/env bash
# Record the image ID and repo digests for every qpo/* image.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
python3 - <<'PY'
import json, subprocess
from pathlib import Path
out = {}
for line in subprocess.run(["docker", "images", "--format", "{{.Repository}}:{{.Tag}}"],
                           capture_output=True, text=True).stdout.splitlines():
    if not line.startswith("qpo/"):
        continue
    info = subprocess.run(["docker", "inspect", line], capture_output=True, text=True)
    if info.returncode:
        continue
    d = json.loads(info.stdout)[0]
    out[line] = {"id": d.get("Id"), "repo_digests": d.get("RepoDigests", []),
                 "created": d.get("Created"), "size": d.get("Size")}
p = Path("docs/image_digests.json")
p.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
print(f"wrote {p} ({len(out)} images)")
PY
