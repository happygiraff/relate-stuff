"""Add polarization error to a masked .haps file; write the flipped .haps and flip key.

Hidden SNPs are not in the masked file, so they keep their true polarization.
Modes (see :mod:`snp_keys`):
  random  flip an exact share of SNPs chosen uniformly (:func:`polarize_random`)
  blocks  flip the same exact share, clustered in random blocks (:func:`polarize_blocks`);
          also writes the blocks table
  major   code the major allele as ancestral (:func:`polarize_major`)
Usage: ``python flip_haps.py --haps data/masked_....haps --out-haps ... --key ...
random --percent 10 --seed 7``, ``... blocks --percent 10 --block-bp 100000
--seed 7 --blocks ...`` or ``... major --tie keep``.
"""
import argparse

import numpy as np
import pandas as pd

from snp_keys import polarize_blocks, polarize_major, polarize_random, read_haps, write_haps


def print_summary(haps, flip_key):
    """Print how many SNPs were flipped, overall and by true derived-allele count."""
    n = haps.shape[1] - 5
    print(f"{len(flip_key):,} of {len(haps):,} SNPs flipped ({len(flip_key) / len(haps):.2%}); "
          f"{n:,} haplotypes")
    # Ten equal-width bins of the true derived count, as a quick look at where flips fall.
    edges = np.linspace(0, n, 11)
    count = pd.Series(haps.iloc[:, 5:].to_numpy().sum(axis=1, dtype=np.int64))
    per_bin = pd.DataFrame({
        "SNPs": pd.cut(count, edges, include_lowest=True).value_counts(sort=False),
        "flipped": pd.cut(flip_key["true_derived_count"], edges, include_lowest=True).value_counts(sort=False),
    })
    per_bin["share flipped"] = (per_bin["flipped"] / per_bin["SNPs"]).round(3)
    print(per_bin.to_string())


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--haps", required=True, help="masked .haps file")
    parser.add_argument("--out-haps", required=True)
    parser.add_argument("--key", required=True, help="flip key CSV")
    modes = parser.add_subparsers(dest="mode", required=True)
    random = modes.add_parser("random")
    random.add_argument("--percent", type=float, required=True, help="share of SNPs to flip, in percent")
    random.add_argument("--seed", type=int, required=True)
    blocks = modes.add_parser("blocks")
    blocks.add_argument("--percent", type=float, required=True, help="share of SNPs to flip, in percent")
    blocks.add_argument("--block-bp", type=int, required=True)
    blocks.add_argument("--within", type=float, default=1.0, help="share of SNPs flipped inside a chosen block")
    blocks.add_argument("--seed", type=int, required=True)
    blocks.add_argument("--blocks", required=True, help="blocks table CSV")
    major = modes.add_parser("major")
    major.add_argument("--tie", choices=["keep", "random"], required=True, help="SNPs at exactly n/2")
    major.add_argument("--seed", type=int, help="needed with --tie random")
    args = parser.parse_args()

    haps = read_haps(args.haps)
    if args.mode == "random":
        flipped, flip_key = polarize_random(haps, args.percent / 100, args.seed)
    elif args.mode == "blocks":
        flipped, flip_key, block_table = polarize_blocks(haps, args.percent / 100, args.block_bp,
                                                         args.seed, args.within)
        block_table.to_csv(args.blocks, index=False)
        print(f"{len(block_table):,} blocks of {args.block_bp:,} bp (within={args.within})")
    else:
        flipped, flip_key = polarize_major(haps, args.tie, args.seed)
        n = haps.shape[1] - 5
        n_ties = (2 * haps.iloc[:, 5:].to_numpy().sum(axis=1, dtype=np.int64) == n).sum()
        print(f"{n_ties:,} SNPs at exactly n/2 (tie={args.tie})")
    write_haps(flipped, args.out_haps)
    flip_key.to_csv(args.key, index=False)
    print_summary(haps, flip_key)


if __name__ == "__main__":
    main()
