#!/bin/bash
# Run Relate's EstimatePopulationSize on finished Relate outputs in outputs/.
#
# Usage: ./popsize_all.sh [PATTERN] [MU] [force]
#   PATTERN  glob after "masked_", same as run_all.sh (default: * = everything)
#   MU       mutation rate per base per generation (default: 1.29e-8)
#   force    redo runs that already have _popsize outputs
#
# Environment options:
#   THREADS=8   threads for EstimatePopulationSize (default: 4)
#   NOPLOT=1    skip the R plot (use if R isn't installed)
#
# Writes outputs/<name>_popsize.{coal,anc.gz,mut.gz,dist,pairwise.coal,pairwise.bin,_avg.rate,pdf,log}
# Makes data/<sample>.poplabels from the .sample file if it doesn't exist.

set -euo pipefail
BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
    sed -n '2,15p' "$0"; exit 0
fi

PATTERN="${1:-*}"
MU="${2:-1.29e-8}"
FORCE="${3:-}"
THREADS="${THREADS:-4}"

DATA="$BASE/data"
OUTDIR="$BASE/outputs"
EPS=~/relate/scripts/EstimatePopulationSize/EstimatePopulationSize.sh   # don't copy/move this script
PLOT_ARGS=(); [ -n "${NOPLOT:-}" ] && PLOT_ARGS=(--noplot)

shopt -s nullglob
cd "$OUTDIR"
files=()
for anc in masked_${PATTERN}*.anc; do
    [[ "$anc" == *_popsize.anc ]] || files+=("$anc")
done
[ ${#files[@]} -gt 0 ] || { echo "No outputs/masked_${PATTERN}*.anc"; exit 1; }

echo "Matched ${#files[@]} run(s), mu=$MU, threads=$THREADS"
for anc in "${files[@]}"; do echo "  $anc"; done
echo

for anc in "${files[@]}"; do
    name="${anc%.anc}"
    out="${name}_popsize"

    if [ -f "${out}.coal" ] && [ -f "${out}.anc.gz" ] && [ "$FORCE" != "force" ]; then
        echo "=== $name: already done, skipping ==="; continue
    fi
    [ -f "${name}.mut" ] || { echo "=== $name: no .mut, skipping ==="; continue; }

    # same rule as run_relate.sh: masked_<sample>_<pct>percent_<bins>bins_seed<k>[...] -> <sample>
    if [[ "$name" =~ ^masked_(.+)_[0-9.]+percent_[0-9]+bins_seed[0-9]+ ]]; then
        SAMPLE="${BASH_REMATCH[1]}"
    else
        SAMPLE="$name"
    fi
    [ -f "$DATA/${SAMPLE}.sample" ] || { echo "=== $name: missing $DATA/${SAMPLE}.sample, skipping ==="; continue; }

    POPLABELS="$DATA/${SAMPLE}.poplabels"
    if [ ! -f "$POPLABELS" ]; then
        # one row per diploid in .sample order; SEX only matters for chrX
        { echo "ID POP GROUP SEX"
          awk 'NR>2 {print $1, "CEU", "EUR", "NA"}' "$DATA/${SAMPLE}.sample"; } > "$POPLABELS"
        echo "Made $POPLABELS"
    fi

    echo "=== $name ==="
    rm -rf "$out"            # leftover temp dir from a crashed run
    {
        echo "started: $(date)"
        echo "input:   $name.anc / .mut"
        echo "mu:      $MU"
        echo "labels:  $POPLABELS"
        echo
    } | tee "${out}.log"

    "$EPS" -i "$name" -o "$out" -m "$MU" --poplabels "$POPLABELS" \
           --seed 1 --threads "$THREADS" ${PLOT_ARGS[@]+"${PLOT_ARGS[@]}"} 2>&1 | tee -a "${out}.log"

    echo "finished: $(date)" | tee -a "${out}.log"
done
