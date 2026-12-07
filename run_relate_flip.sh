#!/usr/bin/env bash
# Run Relate on the seed-42 masked + 10% flipped input, with the same settings
# as the seed-42 masked run, then re-date and convert to a tree sequence.
# Run from the project folder (the one containing data/, genetic_maps/, outputs/).
set -euo pipefail

RELATE=~/relate
ROOT=$(pwd)                           # project folder, saved before the cd

SIM=chr12_HapMapII_GRCh37_CEU500_seed1
MASK=${SIM}_10.00percent_25bins_seed42
TAG=${MASK}_flip10.00pct_seed7

HAPS=$ROOT/data/masked_flipped_${TAG}.haps
SAMPLE=$ROOT/data/${SIM}.sample
POPLABELS=$ROOT/data/${SIM}.poplabels
MAP=$ROOT/genetic_maps/genetic_map_GRCh37_chr12_as_relate_input.txt
OUT=flipped_masked_relate_${TAG}

MU=1.29e-8
NE=20000
SEED=1

# Relate writes to the current folder, so run it from outputs/.
cd "$ROOT/outputs"

"$RELATE"/bin/Relate --mode All \
    -m "$MU" -N "$NE" \
    --haps "$HAPS" --sample "$SAMPLE" --map "$MAP" \
    --seed "$SEED" -o "$OUT"

"$RELATE"/scripts/EstimatePopulationSize/EstimatePopulationSize.sh \
    -i "$OUT" -m "$MU" --poplabels "$POPLABELS" \
    --seed "$SEED" -o "${OUT}_popsize"

for prefix in "$OUT" "${OUT}_popsize"; do
    "$RELATE"/bin/RelateFileFormats --mode ConvertToTreeSequence \
        -i "$prefix" -o "$prefix"
done
