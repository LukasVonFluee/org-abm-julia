#!/usr/bin/env bash
set -euo pipefail

# Build the GitHub Release v1.0.0 archive containing results/full/
# Run from the repository root: bash scripts/build_release_archive.sh

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO_ROOT"

if [[ ! -d "results/full" ]]; then
  echo "Error: results/full directory not found in $REPO_ROOT" >&2
  exit 1
fi

mkdir -p release_assets
ARCHIVE="release_assets/results_full_v1.0.0.zip"
rm -f "$ARCHIVE" "${ARCHIVE}.sha256"

# Store mode (-0) avoids wasting time re-compressing already Zstd-compressed Arrow files.
zip -0 -r "$ARCHIVE" results/full -x "*.DS_Store" -x "results/full/.DS_Store" -x "results/full/*/.DS_Store"
shasum -a 256 "$ARCHIVE" > "${ARCHIVE}.sha256"

ls -lh "$ARCHIVE" "${ARCHIVE}.sha256"
cat "${ARCHIVE}.sha256"
