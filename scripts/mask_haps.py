"""Hide a random share of SNPs from a .haps file (masking).

Reproduces the original masking notebook (``make_masked_replicate``): the
hidden SNPs are drawn uniformly at random with pandas
``DataFrame.sample(frac, random_state=seed)``. Draws with the same seed are
nested: the SNPs hidden at a smaller share are also hidden at a larger one.
The allele-count bins (``pd.cut`` into `bins` equal-width bins) are stored in
the key for reporting only; they do not affect which SNPs are hidden.
Usage: ``python mask_haps.py --haps data/{sim}.haps --percent 10 --bins 25
--seed 42 --masked-haps ... --key ...``
"""
import argparse

import numpy as np
import pandas as pd

from snp_keys import read_haps, write_haps

KEY_COLUMNS = {0: "Chromosome number", 1: "SNP ID", 2: "SNP position",
               3: "Ancestral allele", 4: "Alternative allele"}


def allele_count_bins(haps, bins):
    """Derived-allele count of every SNP and its equal-width bin (0 to ``bins - 1``)."""
    alt_count = pd.Series(haps.iloc[:, 5:].to_numpy().sum(axis=1, dtype=np.int64), index=haps.index)
    return alt_count, pd.cut(alt_count, bins=bins, labels=False, include_lowest=True)


def mask_haps(haps, frac, bins, seed):
    """Split `haps` (from :func:`snp_keys.read_haps`) into retained and hidden SNPs.

    Returns ``(masked, key)``. `masked` is the retained rows in file order,
    ready for :func:`snp_keys.write_haps`. `key` is the hidden rows in the
    order drawn, keeping their row index in the input, with the first five
    columns named as in :data:`KEY_COLUMNS` and `ALT_count` and
    `ALT_count_bin` added (see :func:`allele_count_bins`).
    """
    alt_count, alt_bin = allele_count_bins(haps, bins)
    key = haps.sample(frac=frac, random_state=seed)
    masked = haps.drop(index=key.index)

    key = key.rename(columns=KEY_COLUMNS)
    key["ALT_count"] = alt_count[key.index]
    key["ALT_count_bin"] = alt_bin[key.index]
    return masked, key


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--haps", required=True)
    p.add_argument("--percent", type=float, required=True, help="share of SNPs to hide, in percent")
    p.add_argument("--bins", type=int, required=True, help="allele-count bins, for the key only")
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--masked-haps", required=True)
    p.add_argument("--key", required=True)
    a = p.parse_args()

    haps = read_haps(a.haps)
    masked, key = mask_haps(haps, a.percent / 100, a.bins, a.seed)
    write_haps(masked, a.masked_haps)
    key.to_csv(a.key, index=True)

    print(f"{len(haps):,} SNPs: {len(key):,} hidden, {len(masked):,} kept")
    per_bin = pd.DataFrame({"SNPs": allele_count_bins(haps, a.bins)[1].value_counts(),
                            "hidden": key["ALT_count_bin"].value_counts()}).fillna(0).astype(int)
    per_bin["share hidden"] = (per_bin["hidden"] / per_bin["SNPs"]).round(3)
    print(per_bin.sort_index().to_string())


if __name__ == "__main__":
    main()
