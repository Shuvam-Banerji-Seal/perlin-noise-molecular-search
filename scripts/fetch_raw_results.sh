#!/usr/bin/env bash
# Download the large raw result files (>= 10 MB; kept as GitHub release assets, not in git) into results/
# and verify them against results/RAW_RESULTS.sha256 (13 files, release v1.0.0) and
# results/RAW_RESULTS_v1.1.0.sha256 (raw runs of the ring-move experiments, release v1.1.0). Files that are already present and correct are skipped.
#   bash scripts/fetch_raw_results.sh
# Needs curl, xz and sha256sum. The JSON/Markdown summaries in results/ do not need these files; they are only
# required to re-run analyses that pool the raw per-run data (e.g. perlin-mole rescore, perlin_mole.export).
set -euo pipefail
cd "$(dirname "$0")/.."
REPO="Shuvam-Banerji-Seal/perlin-noise-molecular-search"
fetch() {  # fetch <release tag> <checksum file>
local base="https://github.com/$REPO/releases/download/$1"
while read -r sum path; do
  if [ -f "$path" ] && echo "$sum  $path" | sha256sum --check --status -; then
    echo "ok        $path"
    continue
  fi
  asset="$(echo "$path" | sed 's#/#__#g').xz"
  mkdir -p "$(dirname "$path")"
  echo "download  $path"
  curl -fL --retry 3 --progress-bar -o "$path.xz" "$base/$asset"
  xz -d -f "$path.xz"
  echo "$sum  $path" | sha256sum --check -
done < "$2"
}
fetch v1.0.0 results/RAW_RESULTS.sha256
fetch v1.1.0 results/RAW_RESULTS_v1.1.0.sha256
