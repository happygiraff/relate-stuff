#!/usr/bin/env bash
# Run Relate on the phasing-error inputs from make_phase_swaps.ipynb, re-date
# with EstimatePopulationSize, convert to tree sequences and compress.
# Settings match relate_run.sh (masked control and flip runs), so the swapped
# .haps is the only difference. Swaps leave genotypes unchanged, so the
# simulation's own .sample and .poplabels are used.
# Run from Relate_sims (the folder containing data/, genetic_maps/, outputs/).
# Usage:
#   ./relate_run_swaps.sh <sim>                   every swap run of <sim> in data/
#   ./relate_run_swaps.sh <sim> <swap tag> ...    only these, e.g. _swap5seg_spread_seed7
# Output names are the input .haps stem, matching the swap_segments_<name>.csv key.
# Runs whose _popsize.trees.tsz already exists are skipped, so a rerun resumes.
set -euo pipefail

if [ $# -lt 1 ]; then
    echo "Usage: $0 <sim> [<swap tag> ...]"; exit 1
fi

RELATE=~/relate
ROOT=$(pwd)                           # project folder, saved before the cd

SIM=$1; shift
MASK=masked_${SIM}_10.00percent_25bins_seed42
CONTROL=$ROOT/data/${MASK}.haps
SAMPLE=$ROOT/data/${SIM}.sample
POPLABELS=$ROOT/data/${SIM}.poplabels
MAP=$ROOT/genetic_maps/genetic_map_GRCh37_chr12_as_relate_input.txt

MU=1.29e-8
NE=20000
SEED=1

# Swap tags (phase_errors.swap_tag) to run: those given, else every swap file found.
TAGS=()
if [ $# -gt 0 ]; then
    for tag in "$@"; do TAGS+=("_${tag#_}"); done     # leading underscore optional
else
    shopt -s nullglob
    for f in "$ROOT/data/${MASK}"_swap*.haps; do
        name=$(basename "$f" .haps)
        TAGS+=("${name#"$MASK"}")
    done
    [ ${#TAGS[@]} -gt 0 ] || { echo "No $ROOT/data/${MASK}_swap*.haps"; exit 1; }
fi

# Check inputs before the long runs: files exist, poplabels has one row per
# diploid individual, and each swap file has the control's SNPs (columns 1-5
# identical), i.e. it was made from this masked input.
for f in "$CONTROL" "$SAMPLE" "$POPLABELS" "$MAP"; do
    [ -f "$f" ] || { echo "Missing $f"; exit 1; }
done
n_hap=$(awk '{print NF-5; exit}' "$CONTROL")
n_ind=$(( $(tail -n +2 "$POPLABELS" | wc -l) ))
[ "$n_hap" -eq $(( 2 * n_ind )) ] || { echo "haps: $n_hap haplotypes, poplabels: $n_ind individuals"; exit 1; }
for tag in "${TAGS[@]}"; do
    haps=$ROOT/data/${MASK}${tag}.haps
    [ -f "$haps" ] || { echo "Missing $haps"; exit 1; }
    cmp -s <(cut -d' ' -f1-5 "$CONTROL") <(cut -d' ' -f1-5 "$haps") \
        || { echo "$haps: SNPs differ from $CONTROL"; exit 1; }
done

echo "${#TAGS[@]} run(s), $n_hap haplotypes:"; printf '  %s\n' "${TAGS[@]}"

cd "$ROOT/outputs"
for tag in "${TAGS[@]}"; do
    OUT=${MASK}${tag}
    echo "=== $OUT ==="
    if [ -f "${OUT}_popsize.trees.tsz" ]; then echo "already done, skipping"; continue; fi

    # Start an unfinished run from scratch: Relate refuses to start if its temp
    # folder $OUT is left from a crash, and EstimatePopulationSize segfaulted
    # when rerun over a failed run's leftover output files.
    rm -rf "$OUT"
    rm -f "$OUT".* "${OUT}_popsize".*

    # 1. Build trees
    "$RELATE"/bin/Relate --mode All \
        -m "$MU" -N "$NE" \
        --haps "$ROOT/data/${OUT}.haps" --sample "$SAMPLE" --map "$MAP" \
        --seed "$SEED" -o "$OUT"

    # 2. Re-estimate population size and re-date (writes ${OUT}_popsize.anc.gz/.mut.gz/.coal)
    "$RELATE"/scripts/EstimatePopulationSize/EstimatePopulationSize.sh \
        -i "$OUT" -m "$MU" --poplabels "$POPLABELS" \
        --seed "$SEED" -o "${OUT}_popsize"

    # 3. Convert both to tskit and compress (keeps the .trees too)
    for prefix in "$OUT" "${OUT}_popsize"; do
        "$RELATE"/bin/RelateFileFormats --mode ConvertToTreeSequence \
            -i "$prefix" -o "$prefix"
        python -m tszip --keep "${prefix}.trees"
    done

    # 4. Gzip the original .anc/.mut (set -e means steps 1-3 all succeeded)
    gzip -f "$OUT.anc" "$OUT.mut"
    echo "done: $OUT"
done
