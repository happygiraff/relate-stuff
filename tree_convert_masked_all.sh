#!/bin/bash
# Convert Relate outputs in outputs/ to tskit .trees files.
# Handles both original outputs (.anc/.mut) and EstimatePopulationSize outputs (_popsize.anc.gz/.mut.gz).
#
# Usage: ./convert_all.sh [PATTERN] [force]
#   PATTERN  glob after "masked_", same as run_all.sh (default: * = everything)
#   force    redo files that already have a .trees
#
# Writes outputs/<name>.trees next to each .anc / .anc.gz

set -euo pipefail
BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    sed -n '2,10p' "$0"; exit 0
fi

PATTERN="${1:-*}"
FORCE="${2:-}"
OUTDIR="$BASE/outputs"
RFF=~/relate/bin/RelateFileFormats

shopt -s nullglob
cd "$OUTDIR"
found=( masked_${PATTERN}*.anc masked_${PATTERN}*.anc.gz )
[ ${#found[@]} -gt 0 ] || { echo "No outputs/masked_${PATTERN}*.anc[.gz]"; exit 1; }
stems=()
while IFS= read -r s; do stems+=("$s"); done < <(for f in "${found[@]}"; do f="${f%.gz}"; echo "${f%.anc}"; done | sort -u)

echo "Matched ${#stems[@]} file(s):"
for s in "${stems[@]}"; do echo "  $s"; done
echo

for s in "${stems[@]}"; do
    if [ -f "$s.trees" ] && [ "$FORCE" != "force" ]; then
        echo "=== $s: .trees exists, skipping ==="; continue
    fi
    if [ ! -f "$s.mut" ] && [ ! -f "$s.mut.gz" ]; then
        echo "=== $s: no .mut, skipping ==="; continue
    fi

    echo "=== $s ==="
    if ! "$RFF" --mode ConvertToTreeSequence -i "$s" -o "$s"; then
        # fallback in case this Relate build won't read gzipped input:
        # decompress to temporary copies, convert, then delete the copies (the .gz files are kept)
        [ -f "$s.anc.gz" ] || exit 1
        echo "Retrying $s via temporary uncompressed copies"
        tmp="tmp_${s}"
        gunzip -c "$s.anc.gz" > "$tmp.anc"
        gunzip -c "$s.mut.gz" > "$tmp.mut"
        "$RFF" --mode ConvertToTreeSequence -i "$tmp" -o "$tmp"
        mv "$tmp.trees" "$s.trees"
        rm -f "$tmp.anc" "$tmp.mut"
    fi
done
