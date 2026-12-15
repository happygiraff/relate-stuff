#!/usr/bin/env bash
# Run Relate on one .haps file for the Snakemake `relate` rule: build trees,
# re-date with EstimatePopulationSize, convert both to tskit, compress.
#
# Writes, next to --out (e.g. outputs/<run>):
#   <run>.anc.gz, <run>.mut.gz, <run>.trees.tsz
#   <run>_popsize.anc.gz, <run>_popsize.mut.gz, <run>_popsize.coal, <run>_popsize.trees.tsz
# Each .trees.tsz is checked to decompress to the same tree sequence as the
# .trees it came from; the .trees files are then deleted.
#
# Usage:
#   snk_run_relate.sh --relate ~/relate --haps data/x.haps --sample data/x.sample \
#       --poplabels data/x.poplabels --map genetic_maps/map.txt \
#       --mu 1.29e-8 --ne 20000 --seed 1 --out outputs/x
set -euo pipefail

while [ $# -gt 0 ]; do
    case $1 in
        --relate)    RELATE=$2 ;;
        --haps)      HAPS=$2 ;;
        --sample)    SAMPLE=$2 ;;
        --poplabels) POPLABELS=$2 ;;
        --map)       MAP=$2 ;;
        --mu)        MU=$2 ;;
        --ne)        NE=$2 ;;
        --seed)      SEED=$2 ;;
        --out)       OUT=$2 ;;
        *) echo "unknown argument: $1"; exit 1 ;;
    esac
    shift 2
done
for var in RELATE HAPS SAMPLE POPLABELS MAP MU NE SEED OUT; do
    [ -n "${!var:-}" ] || { echo "missing --$(echo "$var" | tr '[:upper:]' '[:lower:]')"; exit 1; }
done

abs_path() {
    # Full path of an existing file, so it still resolves after the cd below.
    echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
}
HAPS=$(abs_path "$HAPS")
SAMPLE=$(abs_path "$SAMPLE")
POPLABELS=$(abs_path "$POPLABELS")
MAP=$(abs_path "$MAP")

# Relate writes its outputs and a temp folder named after the run into the
# working folder, so run inside the output folder.
RUN=$(basename "$OUT")
mkdir -p "$(dirname "$OUT")"
cd "$(dirname "$OUT")"

# Start from scratch: Relate refuses to start if its temp folder is left from
# a crash, and EstimatePopulationSize segfaulted over a failed run's leftovers.
rm -rf "$RUN"
rm -f "$RUN".* "${RUN}_popsize".*

# 1. Build trees
"$RELATE"/bin/Relate \
    --mode All \
    -m "$MU" \
    -N "$NE" \
    --haps "$HAPS" \
    --sample "$SAMPLE" \
    --map "$MAP" \
    --seed "$SEED" \
    -o "$RUN"

# 2. Re-estimate population size and re-date (writes ${RUN}_popsize.anc/.mut/.coal)
"$RELATE"/scripts/EstimatePopulationSize/EstimatePopulationSize.sh \
    -i "$RUN" \
    -m "$MU" \
    --poplabels "$POPLABELS" \
    --seed "$SEED" \
    -o "${RUN}_popsize"

# 3. Convert both to tskit
for prefix in "$RUN" "${RUN}_popsize"; do
    "$RELATE"/bin/RelateFileFormats \
        --mode ConvertToTreeSequence \
        -i "$prefix" \
        -o "$prefix"
done

# Compress both, check each compressed copy, then drop the .trees. One Python
# process for both, and each tree sequence is loaded once.
python - "$RUN.trees" "${RUN}_popsize.trees" <<'EOF'
import sys

import tskit
import tszip

for trees in sys.argv[1:]:
    ts = tskit.load(trees)
    tszip.compress(ts, f"{trees}.tsz")
    if not tszip.decompress(f"{trees}.tsz").equals(ts):
        sys.exit(f"{trees}.tsz does not decompress to {trees}")
    print(f"{trees}.tsz checked")
EOF
rm "$RUN.trees" "${RUN}_popsize.trees"

# 4. Gzip the .anc/.mut of both runs
gzip -f "$RUN.anc" "$RUN.mut" "${RUN}_popsize.anc" "${RUN}_popsize.mut"
echo "done: $RUN"