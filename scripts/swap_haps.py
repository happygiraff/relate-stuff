"""Add phasing error to a masked .haps file; write the swapped .haps and segment key.

Every individual gets one swapped segment of each length in `--lengths`
(see :func:`phase_errors.choose_segments`). Without `--offset` segments are
placed independently per individual (spread); with it, individuals share one
region per length (clustered), a `--share` of them per length.
Hidden SNPs are not in the masked file, so they keep their true phase.
Usage: ``python swap_haps.py --haps data/masked_....haps --out-haps ... --key ...
--lengths 10000 50000 --seed 7 [--offset 100000 --share 0.5]``.
"""
import argparse

from phase_errors import phase_segments, swapped_at
from snp_keys import read_haps, write_haps


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--haps", required=True, help="masked .haps file")
    parser.add_argument("--out-haps", required=True)
    parser.add_argument("--key", required=True, help="segment key CSV")
    parser.add_argument("--lengths", type=int, nargs="+", required=True, help="segment lengths (bp)")
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--offset", type=int,
                        help="clustered placement: most bp by which individuals' segment starts differ; omit for spread")
    parser.add_argument("--share", type=float, default=1.0, help="clustered only: share of individuals per region")
    args = parser.parse_args()

    haps = read_haps(args.haps)
    swapped, segments = phase_segments(haps, args.lengths, args.seed, offset_bp=args.offset, share=args.share)
    write_haps(swapped, args.out_haps)
    segments.to_csv(args.key, index=False)

    n_ind = (haps.shape[1] - 5) // 2
    n_swapped = swapped_at(haps[2].to_numpy(), segments, n_ind).sum(axis=1)  # people swapped per SNP
    print(f"{len(haps):,} SNPs, {n_ind} individuals, {len(segments):,} segments, "
          f"{segments['hets_swapped'].sum():,} het genotypes swapped")
    print(f"most people swapped at one SNP: {n_swapped.max()}; SNPs with 10+ swapped: {(n_swapped >= 10).sum():,}")
    print(segments.groupby("length_bp")[["snps_inside", "hets_swapped"]].mean().round(1).to_string())


if __name__ == "__main__":
    main()