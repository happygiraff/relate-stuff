#!/bin/bash
set -euo pipefail

INPUT="${1:-}"
N="${2:-20000}"
SEED="${3:-}"

if [ -z "$INPUT" ]; then
    echo "Usage: $0 <input_basename> [N=20000] [seed]"
    exit 1
fi

# Folder this script lives in, so it works from anywhere
BASE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

DATA="$BASE/data"
MAP="$BASE/genetic_maps/genetic_map_GRCh37_chr12_as_relate_input.txt"
OUTDIR="$BASE/outputs"

# masked_<sample>_<pct>percent_<bins>bins_seed<k>  ->  <sample>
if [[ "$INPUT" =~ ^masked_(.+)_[0-9.]+percent_[0-9]+bins_seed[0-9]+$ ]]; then
    SAMPLE="${BASH_REMATCH[1]}"
else
    SAMPLE="$INPUT"
fi

for f in "$DATA/${INPUT}.haps" "$DATA/${SAMPLE}.sample" "$MAP"; do
    [ -f "$f" ] || { echo "Missing file: $f"; exit 1; }
done

OUTPUT="${INPUT}"
SEED_ARGS=()
if [ -n "$SEED" ]; then
    OUTPUT="${OUTPUT}_rseed${SEED}"     # rseed = Relate's seed, not the masking seed
    SEED_ARGS=(--seed "$SEED")
fi

mkdir -p "$OUTDIR"
cd "$OUTDIR"          # Relate wants -o to be a bare name

# Relate refuses to run if its temp dir from a crashed run is still there
if [ -d "$OUTPUT" ]; then
    echo "Removing leftover temp dir $OUTDIR/$OUTPUT"
    rm -rf "$OUTPUT"
fi

LOG="$OUTDIR/${OUTPUT}.log"
FULL="$OUTDIR/${OUTPUT}.full_output.tmp"   # Relate's full output, kept only if it fails

{
    echo "started: $(date)"
    echo "haps:    $DATA/${INPUT}.haps"
    echo "sample:  $DATA/${SAMPLE}.sample"
    echo "map:     $MAP"
    echo "N:       $N"
    echo "seed:    ${SEED:-none}"
    echo "output:  $OUTDIR/${OUTPUT}.anc / .mut"
    echo
} > "$LOG"

~/relate/bin/Relate \
    --mode All \
    -m 1.29e-8 \
    -N "$N" \
    --haps   "$DATA/${INPUT}.haps" \
    --sample "$DATA/${SAMPLE}.sample" \
    --map    "$MAP" \
    ${SEED_ARGS[@]+"${SEED_ARGS[@]}"} \
    -o "$OUTPUT" 2>&1 | tee "$FULL"

# keep only the part from "Finalizing..." to the end
sed -n '/Finalizing/,$p' "$FULL" >> "$LOG"
echo "finished: $(date)" >> "$LOG"
rm -f "$FULL"

echo
echo "Summary saved to $LOG"