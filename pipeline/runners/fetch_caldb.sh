#!/usr/bin/env bash
# Download the public NuSTAR CALDB tree for local mounting.
# Usage: bash pipeline/runners/fetch_caldb.sh /data/caldb
set -euo pipefail
DEST="${1:-$HOME/caldb}"
mkdir -p "$DEST"
BASE="https://heasarc.gsfc.nasa.gov/FTP/caldb/data/nustar"
echo "Downloading NuSTAR CALDB to $DEST (multi-GB, public; no login)"
wget -r -np -nH --cut-dirs=4 -R "index.html*" -P "$DEST" "$BASE/"
echo "export QPO_CALDB=$DEST"
