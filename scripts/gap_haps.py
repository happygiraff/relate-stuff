"""Remove SNPs in random genomic blocks (gaps) from a masked .haps file.

Gaps stand for sequence that was never callable. They are cut from the
retained SNPs of a masked run, and Relate is not told where they are. The
masked run's hidden SNPs stay the probes, so a gap run is scored on exactly
the same SNPs as its control and the two pair SNP by SNP; probes inside,
near and far from the gaps can be told apart with
:func:`snp_keys.locate_in_blocks` and the blocks table.
Blocks are picked by :func:`snp_keys.choose_blocks`, as for block flips.
The removed SNPs are written to a key in the hidden-key format, so they can
later be scored as a second probe set.
Usage: ``python gap_haps.py --haps data/masked_....haps --hidden-key ...
--percent 10 --bins 25 --block-bp 100000 --seed 42 --out-haps ... --key ... --blocks ...``
"""
import argparse

import numpy as np
import pandas as pd

from mask_haps import KEY_COLUMNS
from snp_keys import choose_blocks, read_haps, write_haps


def cut_gaps(haps, hidden_key, frac, bins, block_bp, seed, within=1.0):
    """Remove ``round(frac * n_all)`` SNPs of `haps`, clustered in random blocks.

    haps: masked .haps DataFrame (retained SNPs), from :func:`snp_keys.read_haps`.
    hidden_key: the masked run's hidden-SNP key (from ``mask_haps.py``).
    frac: share of ALL SNPs (retained + hidden) to remove, so a 10% mask plus
        10% gaps leaves as many SNPs as a uniform 20% mask.
    See :func:`snp_keys.choose_blocks` for `block_bp`, `seed` and `within`.
    Returns ``(kept, gap_key, blocks)``: the retained SNPs outside the gaps in
    file order; the removed SNPs in hidden-key format, with `ALT_count_bin`
    binned over all SNPs so it matches the hidden key; and the blocks table.
    """
    target = round(frac * (len(haps) + len(hidden_key)))
    rows, blocks = choose_blocks(haps[2].to_numpy(), target / len(haps), block_bp, seed, within)
    if len(rows) != target:
        raise ValueError(f"{len(rows)} SNPs removed, expected {target}")

    # pd.cut's equal-width edges depend only on the min and max count, so
    # cutting retained + hidden together reproduces the full-data bins.
    counts = haps.iloc[:, 5:].to_numpy().sum(axis=1, dtype=np.int64)
    all_counts = np.concatenate([counts, hidden_key["ALT_count"].to_numpy()])
    bin_of = pd.cut(all_counts, bins=bins, labels=False, include_lowest=True)[: len(haps)]

    gap_key = haps.iloc[rows].rename(columns=KEY_COLUMNS)
    gap_key["ALT_count"] = counts[rows]
    gap_key["ALT_count_bin"] = bin_of[rows]
    return haps.drop(index=gap_key.index), gap_key, blocks


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--haps", required=True, help="masked .haps file")
    p.add_argument("--hidden-key", required=True, help="the masked run's hidden-SNP key")
    p.add_argument("--percent", type=float, required=True, help="share of ALL SNPs to remove, in percent")
    p.add_argument("--bins", type=int, required=True, help="allele-count bins, as in the hidden key")
    p.add_argument("--block-bp", type=int, required=True)
    p.add_argument("--within", type=float, default=1.0, help="share of SNPs removed inside a chosen block")
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--out-haps", required=True)
    p.add_argument("--key", required=True, help="removed-SNP key CSV")
    p.add_argument("--blocks", required=True, help="blocks table CSV")
    a = p.parse_args()

    haps = read_haps(a.haps)
    hidden_key = pd.read_csv(a.hidden_key)
    if hidden_key["SNP position"].isin(haps[2]).any():
        raise ValueError("hidden SNPs are in the masked .haps; wrong key?")
    kept, gap_key, blocks = cut_gaps(haps, hidden_key, a.percent / 100, a.bins, a.block_bp, a.seed, a.within)
    write_haps(kept, a.out_haps)
    gap_key.to_csv(a.key, index=True)
    blocks.to_csv(a.blocks, index=False)

    n_all = len(haps) + len(hidden_key)
    print(f"{n_all:,} SNPs: {len(hidden_key):,} hidden (probes), {len(gap_key):,} in gaps, "
          f"{len(kept):,} kept ({len(kept) / n_all:.2%})")
    print(f"{len(blocks):,} blocks of {a.block_bp:,} bp (within={a.within})")


if __name__ == "__main__":
    main()
