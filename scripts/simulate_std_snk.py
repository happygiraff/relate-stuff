"""Simulate one chromosome with stdpopsim and make Relate's input files.

Writes the truth .trees, then Relate's .haps/.sample with Relate's own
converter (RelateFileFormats ConvertFromVcf) via a temporary VCF, then the
.poplabels, then Relate's genetic map from the same stdpopsim map the
simulation used. Only biallelic sites (exactly one mutation) are kept, before
anything is written, so the truth .trees and the .haps have the same SNPs.
Usage: ``python simulate_std_snk.py --model OutOfAfrica_3G09 --chrom chr12
--map HapMapII_GRCh37 --pop CEU --n 50 --seed 1 --relate ~/relate
--trees ... --haps ... --sample ... --poplabels ... --relate-map ...``
"""
import argparse
import gzip
import json
import os
import subprocess
import tempfile

import numpy as np
import stdpopsim


def biallelic_only(ts):
    """Keep sites with exactly one mutation and a position of at least 1.

    One mutation per site means two alleles (ancestral 0, derived 1) and no
    recurrent hits. Position 0 is dropped because VCF and .haps positions are
    1-based (tskit's write_vcf refuses it by default).

    tskit's own provenance for delete_sites records no counts, so the returned
    tree sequence gets a record with the site and mutation counts before and
    after. ``mutations_kept / mutations_before`` is the factor that turns the
    simulation's mutation rate into the effective rate of the kept SNPs.
    """
    n_muts = np.bincount(ts.mutations_site, minlength=ts.num_sites)
    drop = (n_muts != 1) | (ts.sites_position < 1)

    tables = ts.dump_tables()
    tables.delete_sites(np.flatnonzero(drop), record_provenance=False)
    tables.provenances.add_row(json.dumps({
        "schema_version": "1.0.0",
        "software": {"name": "simulate_std_snk.py", "version": "1"},
        "parameters": {
            "command": "biallelic_only",
            "rule": "keep sites with exactly one mutation and position >= 1",
            "sites_before": ts.num_sites,
            "mutations_before": ts.num_mutations,
            "sites_kept": tables.sites.num_rows,
            "mutations_kept": tables.mutations.num_rows,
        },
    }))
    return tables.tree_sequence()


def simulate(model, contig, pop, n, seed):
    """Simulate `n` diploid individuals from `pop` on `contig` with msprime."""
    species = stdpopsim.get_species("HomSap")
    engine = stdpopsim.get_engine("msprime")
    return engine.simulate(species.get_demographic_model(model), contig, {pop: n}, seed=seed)


def check_diploid_samples(ts):
    """Raise unless sample nodes 2k and 2k+1 are individual k's two haplotypes.

    The VCF writes one column per individual, so this makes haplotype column j
    of the .haps file sample node j of the truth .trees.
    """
    samples = ts.samples()
    individuals = ts.nodes_individual[samples]
    expected = np.repeat(np.arange(len(samples) // 2), 2)
    if len(samples) % 2 or not np.array_equal(individuals, expected):
        raise ValueError("sample nodes are not consecutive diploid pairs")


def write_vcf(ts, path, chrom_label):
    """Write a phased, gzipped VCF; REF is the ancestral allele.

    ConvertFromVcf codes REF as 0, i.e. ancestral, as Relate expects.
    Compression level 1: most of the saving at a fraction of the time.
    """
    with gzip.open(path, "wt", compresslevel=1) as f:
        ts.write_vcf(f, contig_id=chrom_label)


def make_haps_sample(ts, relate_dir, haps, sample, chrom_label):
    """Write .haps/.sample with RelateFileFormats ConvertFromVcf, via a temporary VCF.

    The VCF lives in a fresh temporary folder, deleted on return or error, so
    no other VCF can be read by mistake (ConvertFromVcf takes the name without
    extension and reads ``.vcf`` before ``.vcf.gz``). ConvertFromVcf drops
    non-SNP and monomorphic sites without saying so, so the .haps must have
    one row per site of `ts`.
    """
    relate_dir = os.path.expanduser(relate_dir)
    with tempfile.TemporaryDirectory() as vcf_dir:
        write_vcf(ts, f"{vcf_dir}/sim.vcf.gz", chrom_label)
        subprocess.run([
            f"{relate_dir}/bin/RelateFileFormats",
            "--mode", "ConvertFromVcf",
            "-i", f"{vcf_dir}/sim",
            "--haps", haps,
            "--sample", sample,
        ], check=True)
    with open(haps) as f:
        n_rows = sum(1 for _ in f)
    if n_rows != ts.num_sites:
        raise ValueError(f"{ts.num_sites} sites but {haps} has {n_rows} rows")


def write_poplabels(sample, pop, path):
    """Write .poplabels with one row per individual of the .sample, in its order.

    Built from Relate's .sample (skipping its two header rows), so the IDs
    match it by construction.
    """
    with open(sample) as f:
        ids = [line.split()[0] for line in f.readlines()[2:]]
    with open(path, "w") as f:
        f.write("sample population group sex\n")
        for i in ids:
            f.write(f"{i} {pop} {pop} NA\n")


def write_relate_map(rate_map, path):
    """Write Relate's genetic map from the simulation's msprime ``RateMap``.

    Relate's format: a header, then position (bp), rate (cM/Mb) to the next
    marker and cumulative map (cM); the last row has rate 0. msprime has no
    rate before the first or after the last marker (NaN); those ends are left
    out, so the map starts at 0 cM at the first marker. A missing stretch
    between markers would be joined silently, so it raises.
    """
    known = ~np.isnan(rate_map.rate)
    first, last = np.flatnonzero(known)[[0, -1]]
    if not known[first:last + 1].all():
        raise ValueError("missing-data intervals between markers")
    pos = np.append(rate_map.left[first:last + 1], rate_map.right[last])
    rate = np.append(rate_map.rate[first:last + 1] * 1e8, 0.0)  # per bp -> cM/Mb
    cum = rate_map.get_cumulative_mass(pos) * 100                # Morgans -> cM
    np.savetxt(path, np.column_stack([pos, rate, cum]), fmt=["%d", "%.10g", "%.10g"],
               header="pos COMBINED_rate(cM/Mb) Genetic_Map(cM)", comments="")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ["model", "chrom", "map", "pop", "relate", "trees", "haps", "sample", "poplabels"]:
        parser.add_argument(f"--{arg}", required=True)
    parser.add_argument("--n", type=int, required=True, help="diploid individuals")
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--relate-map", required=True, help="Relate's genetic map, written from the simulation's map")
    args = parser.parse_args()

    contig = stdpopsim.get_species("HomSap").get_contig(args.chrom, genetic_map=args.map)
    print(f"mutation rate: {contig.mutation_rate}", flush=True)
    ts_raw = simulate(args.model, contig, args.pop, args.n, args.seed)
    ts = biallelic_only(ts_raw)
    check_diploid_samples(ts)
    kept = ts.num_mutations / ts_raw.num_mutations
    print(f"sites: {ts_raw.num_sites:,} -> {ts.num_sites:,}; mutations: {ts_raw.num_mutations:,} -> "
          f"{ts.num_mutations:,} ({kept:.4%} kept, effective rate {kept * contig.mutation_rate:.4g}); "
          f"{ts.num_trees:,} trees", flush=True)

    ts.dump(args.trees)
    make_haps_sample(ts, args.relate, args.haps, args.sample, args.chrom.removeprefix("chr"))
    write_poplabels(args.sample, args.pop, args.poplabels)
    write_relate_map(contig.recombination_map, args.relate_map)


if __name__ == "__main__":
    main()