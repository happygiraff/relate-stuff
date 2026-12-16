"""SNP key files and polarization error.

Flips are applied to the masked .haps file given to Relate, so they can only
land on retained SNPs: masked (hidden) SNPs are withheld from Relate and later
mapped back onto its trees as truth, with their true polarization. All files
are matched on base-pair position, which masking and flipping leave unchanged.
"""
import numpy as np
import pandas as pd

POSITION = "SNP position"


def bp_label(bp):
    """Short size label for file names: ``1Mb``, ``100kb``, ``2500bp`` or ``0bp``."""
    if bp == 0:
        return "0bp"
    if bp % 1_000_000 == 0:
        return f"{bp // 1_000_000}Mb"
    if bp % 1_000 == 0:
        return f"{bp // 1_000}kb"
    return f"{bp}bp"


def flip_tag(rate, seed, block_bp=None, within=1.0):
    """Suffix naming a polarization run, appended to the masked run's stem.

    Random flips: ``_flip10.00percent_seed7``; blocks add the block size and,
    when below 1, `within`: ``_flip10.00percent_block100kb_within0.30_seed7``.
    Major-allele polarization is named by :func:`major_tag`.
    """
    tag = f"_flip{100 * rate:.2f}percent"
    if block_bp is not None:
        tag += f"_block{bp_label(block_bp)}"
        if within < 1.0:
            tag += f"_within{within:.2f}"
    return f"{tag}_seed{seed}"


def gap_tag(rate, block_bp, seed, within=1.0):
    """Suffix naming a gap run (SNPs removed in blocks; see ``gap_haps.py``).

    rate: share of all SNPs removed, e.g. ``_gap10.00percent_block100kb_seed42``;
    `within` is added when below 1, as in :func:`flip_tag`.
    """
    tag = f"_gap{100 * rate:.2f}percent_block{bp_label(block_bp)}"
    if within < 1.0:
        tag += f"_within{within:.2f}"
    return f"{tag}_seed{seed}"


def major_tag(tie="keep", seed=None):
    """Suffix naming a major-allele polarization run (see :func:`polarize_major`).

    ``_flipmajor_tiekeep`` when ties are kept; ``_flipmajor_tierandom_seed3``
    when ties are broken at random.
    """
    if tie == "keep":
        return "_flipmajor_tiekeep"
    if tie == "random":
        return f"_flipmajor_tierandom_seed{seed}"
    raise ValueError(f"tie must be 'keep' or 'random', not {tie!r}")


def read_haps(path):
    """Read a .haps file (cols 0 chr, 1 id, 2 position, 3 allele coded 0,
    4 allele coded 1, 5+ haplotypes), with haplotypes as int8 to save memory."""
    haps = pd.read_csv(path, sep=" ", header=None)
    haps[haps.columns[5:]] = haps[haps.columns[5:]].astype(np.int8)
    return haps


def write_haps(haps, path):
    """Write a .haps file in the format Relate reads."""
    haps.to_csv(path, sep=" ", header=False, index=False)


def flip_rows(haps, rows):
    """Flip the polarization of the SNPs at integer `rows` of `haps`.

    Shared by :func:`polarize_random`, :func:`polarize_blocks` and
    :func:`polarize_major`. Returns ``(flipped_haps, flip_key)``.
    """
    flipped = haps.copy()
    genotypes = flipped.iloc[rows, 5:].to_numpy(dtype=np.int8)
    n_haplotypes = genotypes.shape[1]
    true_count = genotypes.sum(axis=1)
    flipped.iloc[rows, 5:] = 1 - genotypes

    # Swap the allele letters too: each haplotype keeps its base, only which
    # base is coded ancestral changes (Relate uses the letters as .mut labels).
    flipped.iloc[rows, [3, 4]] = haps.iloc[rows, [4, 3]].to_numpy()

    flip_key = pd.DataFrame({
        POSITION: haps[2].to_numpy()[rows],
        "true_derived_count": true_count,
        "input_derived_count": n_haplotypes - true_count,
        "n": n_haplotypes,
    })
    return flipped, flip_key


def polarize_random(haps, rate, seed):
    """Flip the polarization of a random share `rate` of the SNPs in `haps`.

    haps: masked .haps DataFrame from :func:`read_haps`.
    rate: share of SNPs to flip; the count is exact, ``round(rate * len(haps))``.
    Returns ``(flipped_haps, flip_key)``; check the key against the hidden-SNP
    key with :func:`flipped_and_masked`.
    """
    n_flip = round(rate * len(haps))
    rows = np.sort(np.random.default_rng(seed).choice(len(haps), n_flip, replace=False))
    return flip_rows(haps, rows)


def polarize_major(haps, tie="keep", seed=None):
    """Code the major allele as ancestral (0) at every SNP in `haps`.

    The input is correctly polarized, so this flips exactly the SNPs whose
    derived count is above n/2: the error an analyst makes by treating the
    major allele as ancestral. Unlike :func:`polarize_random`, the number of
    flips is not chosen; it depends on the frequency spectrum.

    tie: what to do with SNPs at exactly n/2. ``"keep"`` leaves them
    correctly polarized; ``"random"`` flips each with probability 0.5,
    drawn with `seed`.
    Returns ``(flipped_haps, flip_key)``.
    """
    count = haps.iloc[:, 5:].to_numpy().sum(axis=1, dtype=np.int64)
    n_haplotypes = haps.shape[1] - 5
    flip = 2 * count > n_haplotypes
    if tie == "random":
        if seed is None:
            raise ValueError("tie='random' needs a seed")
        is_tie = 2 * count == n_haplotypes
        flip |= is_tie & (np.random.default_rng(seed).random(len(count)) < 0.5)
    elif tie != "keep":
        raise ValueError(f"tie must be 'keep' or 'random', not {tie!r}")
    return flip_rows(haps, np.flatnonzero(flip))


def choose_blocks(positions, rate, block_bp, seed, within=1.0):
    """Pick SNPs in random genomic blocks until exactly ``round(rate * n)`` are picked.

    The chromosome is tiled into windows of `block_bp` bp with a random offset
    (so block edges differ between seeds). Windows containing SNPs are visited
    in random order, each equally likely whatever its SNP count; inside a window
    each SNP is picked with probability `within` (1.0 = all of them). The last
    window is cut short to hit the exact count, matching :func:`polarize_random`.

    positions: sorted SNP positions (bp).
    Returns ``(rows, blocks)``: sorted integer rows of the picked SNPs, and one
    row per block used, numbered by `block_id` in position order.
    `block_start`/`block_end` are the window edges;
    `first_picked`/`last_picked` are the positions of the first and last picked
    SNP, i.e. the stretch actually flipped (narrower than the window for the
    cut-short last block). Use the picked span, not the window, to place hidden
    SNPs with :func:`locate_in_blocks`.
    """
    positions = np.asarray(positions)
    if np.any(np.diff(positions) < 0):
        raise ValueError("positions must be sorted")
    rng = np.random.default_rng(seed)
    target = round(rate * len(positions))

    offset = rng.integers(0, block_bp)
    window = (positions + offset) // block_bp
    window_ids, first, counts = np.unique(window, return_index=True, return_counts=True)

    picked, blocks = [], []
    n_picked = 0
    for w in rng.permutation(len(window_ids)):
        if n_picked == target:
            break
        rows = np.arange(first[w], first[w] + counts[w])
        if within < 1.0:
            rows = rows[rng.random(len(rows)) < within]
        rows = rows[: target - n_picked]
        if len(rows) == 0:
            continue
        picked.append(rows)
        n_picked += len(rows)
        start = window_ids[w] * block_bp - offset
        blocks.append((start, start + block_bp, positions[rows[0]], positions[rows[-1]],
                       counts[w], len(rows)))
    if n_picked < target:
        raise ValueError(f"only {n_picked} of {target} SNPs picked; raise `within` or lower `rate`")

    rows = np.sort(np.concatenate(picked)) if picked else np.array([], dtype=int)
    columns = ["block_start", "block_end", "first_picked", "last_picked", "snps_in_block", "snps_picked"]
    blocks = pd.DataFrame(blocks, columns=columns).sort_values("block_start", ignore_index=True)
    blocks.insert(0, "block_id", blocks.index)
    return rows, blocks


def polarize_blocks(haps, rate, block_bp, seed, within=1.0):
    """Flip the polarization of a share `rate` of SNPs, clustered in random blocks.

    Same exact flip count as :func:`polarize_random` at the same `rate`, so the
    two differ only in where the errors fall. See :func:`choose_blocks` for
    `block_bp`, `seed` and `within`.
    Returns ``(flipped_haps, flip_key, blocks)``. The flip key has a `block_id`
    column linking each flipped SNP to its row in `blocks`; save `blocks` to
    place hidden SNPs with :func:`locate_in_blocks`.
    """
    rows, blocks = choose_blocks(haps[2].to_numpy(), rate, block_bp, seed, within)
    flipped, flip_key = flip_rows(haps, rows)
    flip_key["block_id"] = locate_in_blocks(flip_key[POSITION], blocks, edge_bp=0)["block_id"]
    return flipped, flip_key, blocks


def locate_in_blocks(positions, blocks, edge_bp):
    """Place SNPs (e.g. hidden SNPs) relative to the flipped blocks.

    positions: SNP positions (bp), any order.
    blocks: blocks table from :func:`polarize_blocks`; the flipped stretch of
    each block is ``[first_picked, last_picked]``.
    edge_bp: SNPs outside every block but within this distance of one are
    labelled "edge".
    Returns a DataFrame with `POSITION`, `block_id` (the block the SNP is in,
    else the nearest one; -1 if there are no blocks), `distance_to_block` (bp,
    0 inside a block, inf if there are no blocks) and `location` ("inside",
    "edge" or "outside").
    """
    positions = np.asarray(positions)
    # Windows don't overlap, so the flipped stretches are disjoint and sorted.
    first = blocks["first_picked"].to_numpy()
    last = blocks["last_picked"].to_numpy()

    if len(first) == 0:
        distance = np.full(len(positions), np.inf)
        nearest = np.full(len(positions), -1)
    else:
        # Last block starting at or left of each SNP, and the next one to its right.
        left = np.searchsorted(first, positions, side="right") - 1
        right = np.minimum(left + 1, len(first) - 1)
        to_left = np.where(left >= 0, positions - last[np.maximum(left, 0)], np.inf)
        to_right = np.where(left + 1 < len(first), first[right] - positions, np.inf)
        distance = np.maximum(np.minimum(to_left, to_right), 0)  # to_left <= 0 means inside
        nearest = blocks["block_id"].to_numpy()[np.where(to_left <= to_right, left, right)]

    location = np.select([distance == 0, distance <= edge_bp], ["inside", "edge"], "outside")
    return pd.DataFrame({POSITION: positions, "block_id": nearest,
                         "distance_to_block": distance, "location": location})


def flipped_and_masked(flip_key, hidden_key):
    """Return the rows of `flip_key` whose position is also in `hidden_key`.

    Both arguments are DataFrames with a `POSITION` column. An empty result
    means no SNP is both flipped and masked.
    """
    is_masked = flip_key[POSITION].isin(hidden_key[POSITION])
    return flip_key[is_masked].reset_index(drop=True)


def overlap_by_seed(flip_key, hidden_by_seed, n_total):
    """Count flipped-and-masked SNPs for each masking run.

    hidden_by_seed: {mask seed: hidden-SNP key DataFrame}.
    n_total: SNPs before masking; used for the overlap expected if flips and
    masks were drawn independently (flips * hidden / total).
    Returns one row per mask seed.
    """
    rows = []
    for mask_seed, hidden_key in hidden_by_seed.items():
        rows.append({
            "mask_seed": mask_seed,
            "n_flips": len(flip_key),
            "n_hidden": len(hidden_key),
            "n_overlap": len(flipped_and_masked(flip_key, hidden_key)),
            "expected_if_independent": len(flip_key) * len(hidden_key) / n_total,
        })
    return pd.DataFrame(rows)
