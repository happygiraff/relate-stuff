#!/bin/bash
set -euo pipefail
BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

PATTERN="${1:-*}"       # part of the filename to match, default: everything
N="${2:-20000}"

shopt -s nullglob
files=( "$BASE"/data/masked_${PATTERN}.haps )

if [ ${#files[@]} -eq 0 ]; then
    echo "No files match data/masked_${PATTERN}.haps"
    exit 1
fi

echo "Matched ${#files[@]} file(s):"
for haps in "${files[@]}"; do echo "  $(basename "$haps")"; done
echo

for haps in "${files[@]}"; do
    name="$(basename "$haps" .haps)"
    echo "=== $name ==="
    "$BASE/run_relate_masked.sh" "$name" "$N"
done