"""Phasing error: swapped haplotype segments.

A phasing error moves alleles between an individual's two haplotypes. In a
.haps file individual k is haplotype columns 2k and 2k+1 (file columns 5+2k
and 6+2k). Each error here is a switch and a switch back: the individual's
pair is swapped over one bp segment. Genotypes, allele counts, allele letters
and positions are unchanged, so the .sample and .poplabels files need no edits.

Two placements, with the same segment lengths per individual so they differ
only in where the errors fall (see :func:`choose_segments`):
spread (independent per individual) and clustered (individuals share regions,
with offset switch points, like real hard-to-phase regions).

As with polarization error (:mod:`snp_keys`), swaps are applied to the masked
.haps file only: hidden SNPs keep their true phase when scored, and
:func:`swap_segments` can carry the same swaps over to them.
"""
import numpy as np
import pandas as pd

from snp_keys import bp_label

SEGMENT_COLUMNS = ["individual", "length_bp", "start", "end", "cluster", "snps_inside", "hets_swapped"]


def swap_tag(n_segments, seed, offset_bp=None, share=1.0):
    """Suffix naming a phasing-error run, appended to the masked run's stem.

    Spread: ``_swap5seg_spread_seed7``. Clustered always gives the offset and
    the share: ``_swap5seg_cluster_offset100kb_share0.50_seed7``, and
    ``_swap5seg_cluster_offset0bp_share1.00_seed7`` with no offset.
    See :func:`choose_segments` for the arguments.
    """
    tag = f"_swap{n_segments}seg"
    if offset_bp is None:
        tag += "_spread"
    else:
        tag += f"_cluster_offset{bp_label(offset_bp)}_share{share:.2f}"
    return f"{tag}_seed{seed}"


def _draw_interval(rng, lo, hi, length, avoid, max_tries, accept=None):
    """Uniform random ``[start, start + length)`` inside ``[lo, hi)`` that
    overlaps no interval in `avoid` and, if given, passes ``accept(start, end)``."""
    for _ in range(max_tries):
        start = int(rng.integers(lo, hi - length + 1))
        end = start + length
        if any(start < b and a < end for a, b in avoid):
            continue
        if accept is None or accept(start, end):
            return start, end
    raise ValueError(f"could not place {length:,} bp in [{lo:,}, {hi:,}) after {max_tries} tries")


def _start_covering(rng, het_positions, lo, hi, length):
    """Start of a ``length`` bp segment inside ``[lo, hi)`` that covers one het
    drawn at random from `het_positions` (all inside ``[lo, hi)``), uniform over
    the starts that do. Never fails, unlike rejection when hets are few."""
    p = int(rng.choice(het_positions))
    return int(rng.integers(max(lo, p - length + 1), min(hi - length, p) + 1))


def choose_segments(positions, genotypes, lengths, seed, exclude=None,
                    offset_bp=None, share=1.0, max_tries=1000):
    """Place one swapped segment of each length in `lengths` for every individual.

    positions: sorted SNP positions (bp).
    genotypes: (SNPs, haplotypes) 0/1 array, haplotypes paired by individual.
    lengths: segment lengths (bp); each individual gets one segment of each.
    exclude: optional ``(start, end)`` bp interval no segment may overlap,
    e.g. the centromere.
    offset_bp: None for spread placement; else clustered placement, with
    individuals' segment starts differing by at most this many bp.
    share: clustered only; share of individuals placed in each region.

    Spread: each segment starts uniformly at random between the first and
    last SNP, independently for every individual.
    Clustered: each length gets one shared region of ``length + offset_bp``
    bp, so switch points in it differ by up to `offset_bp` (segments are
    sure to overlap only when `offset_bp` < length). Regions are drawn so that
    every individual has a het inside, and don't overlap each other or
    `exclude`. A random
    ``round(share * n_individuals)`` individuals (drawn anew for each length)
    get their segment of that length inside it, placed to cover one of their
    hets in the region chosen at random (so starts lean towards het-dense
    stretches); the rest are placed as in spread mode but outside every region.
    With ``offset_bp=0`` every clustered segment is the region itself, so
    all of them switch at exactly the same SNPs (a pure relabelling of the
    haplotype pair there). A region of only `length` bp where everyone has a
    het rarely exists, so in this case regions need only contain SNPs, and an
    individual with no het in the region gets a no-op swap (``hets_swapped``
    0).

    Segments are half-open ``[start, end)``. Within an individual they don't
    overlap each other or `exclude`, and each contains at least one of the
    individual's hets (otherwise the swap would change nothing), except
    clustered segments with ``offset_bp=0`` (see above). Longest
    lengths are placed first so shorter ones fit around them.
    Returns a DataFrame with one row per segment (:data:`SEGMENT_COLUMNS`),
    sorted by individual and start; `cluster` is the region index (0 =
    longest length) or -1 for a spread segment.
    """
    positions = np.asarray(positions)
    if np.any(np.diff(positions) < 0):
        raise ValueError("positions must be sorted")
    het = genotypes[:, 0::2] != genotypes[:, 1::2]
    n_ind = het.shape[1]
    rng = np.random.default_rng(seed)
    lo, hi = int(positions[0]), int(positions[-1]) + 1
    lengths = sorted(lengths, reverse=True)
    if lengths[0] + (offset_bp or 0) > hi - lo:
        raise ValueError(f"segment of {lengths[0]:,} bp (plus offset) is longer than the SNP span")

    def snp_rows(start, end):
        return np.searchsorted(positions, [start, end])

    excluded = [] if exclude is None else [tuple(exclude)]
    # Regions first, so spread segments can avoid them.
    regions = []
    if offset_bp is not None:
        if offset_bp == 0:
            region_ok = lambda s, e: np.diff(snp_rows(s, e))[0] > 0           # has SNPs
        else:
            region_ok = lambda s, e: het[slice(*snp_rows(s, e))].any(axis=0).all()  # everyone has a het
        for length in lengths:
            regions.append(_draw_interval(
                rng, lo, hi, length + offset_bp, excluded + regions, max_tries, accept=region_ok))

    taken = [list(excluded) for _ in range(n_ind)]
    rows = []
    for k, length in enumerate(lengths):
        clustered = set(rng.choice(n_ind, round(share * n_ind), replace=False)) if regions else set()
        for ind in range(n_ind):
            in_cluster = ind in clustered
            if in_cluster:
                # Regions are disjoint and spread segments avoid them, so a
                # segment inside its region can't overlap this individual's others.
                region_lo, region_hi = regions[k]
                if offset_bp == 0:
                    start, end = region_lo, region_hi
                else:
                    first, last = snp_rows(region_lo, region_hi)
                    het_positions = positions[first:last][het[first:last, ind]]
                    start = _start_covering(rng, het_positions, region_lo, region_hi, length)
                    end = start + length
            else:
                has_het = lambda s, e: het[slice(*snp_rows(s, e)), ind].any()
                start, end = _draw_interval(rng, lo, hi, length, taken[ind] + regions, max_tries, has_het)
            first, last = snp_rows(start, end)
            taken[ind].append((start, end))
            rows.append((ind, length, start, end, k if in_cluster else -1,
                         int(last - first), int(het[first:last, ind].sum())))
    return pd.DataFrame(rows, columns=SEGMENT_COLUMNS).sort_values(
        ["individual", "start"], ignore_index=True)


def swapped_at(positions, segments, n_individuals):
    """Boolean (SNPs, individuals) array, True where an individual's pair is swapped.

    positions: sorted SNP positions (bp), retained or hidden.
    segments: table from :func:`choose_segments`. Summing over individuals
    gives how many people are swapped at each SNP.
    """
    positions = np.asarray(positions)
    swapped = np.zeros((len(positions), n_individuals), dtype=bool)
    first = np.searchsorted(positions, segments["start"].to_numpy())
    last = np.searchsorted(positions, segments["end"].to_numpy())
    for ind, a, b in zip(segments["individual"], first, last):
        swapped[a:b, ind] = True
    return swapped


def swap_segments(positions, genotypes, segments):
    """Return a copy of `genotypes` with each individual's pair swapped inside its segments.

    Works on any SNPs at sorted `positions`: the retained SNPs (to make the
    error) or the hidden SNPs (to score them with the error carried over).
    Swapping twice with the same segments restores the input.
    """
    a, b = genotypes[:, 0::2], genotypes[:, 1::2]
    swapped = swapped_at(positions, segments, a.shape[1])
    out = np.empty_like(genotypes)
    out[:, 0::2] = np.where(swapped, b, a)
    out[:, 1::2] = np.where(swapped, a, b)
    return out


def phase_segments(haps, lengths, seed, exclude=None, offset_bp=None, share=1.0):
    """Add swapped-segment phasing error to a masked .haps DataFrame.

    See :func:`choose_segments` for the arguments.
    Returns ``(swapped_haps, segments)``; save `segments` as the phase key.
    """
    positions = haps[2].to_numpy()
    genotypes = haps.iloc[:, 5:].to_numpy(dtype=np.int8)
    if genotypes.shape[1] % 2:
        raise ValueError("odd number of haplotype columns: .haps is not diploid")
    segments = choose_segments(positions, genotypes, lengths, seed, exclude, offset_bp, share)
    out = haps.copy()
    out.iloc[:, 5:] = swap_segments(positions, genotypes, segments)
    return out, segments