"""Score hidden SNPs on a Relate tree: Felsenstein, Sankoff, clade correlation and LD.

Three steps, one per Snakemake rule:

``ld``     r^2 between each hidden SNP and the retained SNPs nearby, on the true
           genotypes. It depends only on the simulation and the mask, so every
           run scored on that mask shares one file.
``flips``  polarization runs only: one row per retained SNP in Relate's .mut,
           with whether we flipped it, whether Relate flipped it, and the outcome.
``score``  every measure for every usable hidden SNP (two alleles, a tree in
           both tree sequences), on the true (stdpopsim) tree and the Relate
           tree. Columns: ``std_...`` / ``relate_...`` per tree, then ``fels_``
           (Felsenstein), ``sank_`` (Sankoff), or none (clade correlation).
           With ``--flip-key``, adds how close each hidden SNP is to the flips.

Hidden SNPs are scored with their true polarity and phase in every run:
perturbations were applied to the retained SNPs only.
Needs the folder that holds ``python_code/`` on PYTHONPATH.
"""
import argparse
import time

import numpy as np
import pandas as pd
import tskit
import tszip

from python_code.data_utils import (
    clade_correlations,
    eligible_ld_sites,
    haplotype_columns,
    ld_window_stats,
    mutation_rate_from_provenance,
)
from python_code.felsenstein_codes import felsenstein_backwards_two_state, snps_by_tree_index
from python_code.sankoff_codes import sankoff_two_state, unit_cost

ROOT_STATE = 0          # root fixed to the true ancestral allele (both methods)
TOL = 1e-9              # clade correlation counts as 1 above 1 - TOL
FLIP_WINDOWS = (10_000, 100_000)


# ---------------------------------------------------------------
# input
# ---------------------------------------------------------------
def load_ts(path):
    """Tree sequence from a .trees file or a tszip-compressed .tsz file."""
    return tszip.load(path) if path.endswith(".tsz") else tskit.load(path)


def read_hidden(path, n):
    """Hidden-SNP key: positions, 0/1 haplotypes (SNPs x `n`, true polarity) and ALT_count_bin."""
    df = pd.read_csv(path)
    cols = haplotype_columns(df)
    if len(cols) != n:
        raise ValueError(f"{len(cols)} haplotype columns in {path}, expected {n} samples")
    return df["SNP position"].to_numpy(), df[cols].to_numpy().astype(int), df["ALT_count_bin"].to_numpy()


def check_samples(*tree_sequences):
    """Every tree sequence has the same samples, with IDs 0..n-1 (the hidden key's column order)."""
    n = tree_sequences[0].num_samples
    for ts in tree_sequences:
        if not (ts.samples() == np.arange(n)).all():
            raise ValueError(f"sample IDs are not 0..{n - 1}")


def check_against_truth(ts_std, positions, H, size=500, seed=0):
    """Hidden haplotypes equal the true genotypes, at `size` random hidden SNPs.

    Catches a hidden key from another simulation, or one stored flipped.
    """
    rng = np.random.default_rng(seed)
    mismatch, missing = [], []
    for i in rng.choice(len(positions), size=min(size, len(positions)), replace=False):
        p = positions[i]
        var = next(ts_std.variants(left=p, right=p + 1))      # just this one site
        if var.site.position != p:
            missing.append(p)
        elif not ((var.genotypes > 0).astype(int) == H[i]).all():
            mismatch.append(p)
    if mismatch or missing:
        raise ValueError(f"hidden key doesn't match the truth: {len(mismatch)} mismatched "
                         f"(e.g. {mismatch[:5]}), {len(missing)} missing (e.g. {missing[:5]})")


# ---------------------------------------------------------------
# scoring one SNP on one tree
# ---------------------------------------------------------------
def history_summary(ts, tree, states, tips, phi, samples_below):
    """
    Changes in one best history (Felsenstein joint or Sankoff), labelled relative
    to the root state, plus the main new mutation: the one with the most samples
    below (ties go to the lower node ID so the choice is fixed).
    """
    ancestral = states[tree.root]
    changes = [u for u in states if tree.parent(u) != -1 and states[u] != states[tree.parent(u)]]
    new = [u for u in changes if states[tree.parent(u)] == ancestral]
    back = [u for u in changes if states[u] == ancestral]
    out = {"new_mutations": len(new), "back_mutations": len(back)}
    if new:
        u = max(new, key=lambda v: (samples_below[v], -v))
        out.update({
            "new_node": u,
            "new_branch_low": ts.nodes_time[u],
            "new_branch_high": ts.nodes_time[tree.parent(u)],
            "new_samples_below": samples_below[u],
            "new_noncarriers_below": samples_below[u] - sum(tips[s] for s in tree.samples(u)),
            "new_clade_corr": phi[u],
        })
    return out


def run_all_methods(ts, tree, haps, samples_below, *, mutation_rate, cost_matrix, root_state=0):
    """
    Felsenstein, Sankoff and clade correlation for one SNP on one tree.

    Parameters
    ----------
    ts : tskit.TreeSequence          (for node times)
    tree : tskit.Tree                already moved to the SNP's position
    haps : np.ndarray                0/1 per sample, in ts.samples() order
    samples_below : dict             node -> number of samples below it
    mutation_rate : float            Felsenstein rate per site per generation
    cost_matrix : 2x2 array          Sankoff cost of each change
    root_state : int                 root fixed to this state in both methods

    Returns
    -------
    record : dict of results (see :func:`history_summary` for the per-method part)
    """
    tips = dict(enumerate(haps.tolist()))
    record = {}

    # clade correlation of every branch
    node_ids, corr = clade_correlations(tree, haps, include_root=False)
    phi = dict(zip(node_ids.tolist(), corr))
    best_node = int(node_ids[np.nanargmax(corr)])
    record["best_clade_corr"] = phi[best_node]
    record["best_clade_size"] = samples_below[best_node]
    record["best_clade_node"] = best_node

    # Felsenstein: marginal and joint, both as logs
    log_marginal, f_states, log_joint, f_mut = felsenstein_backwards_two_state(
        tree, tips, bases=(0, 1), mutation_rate=mutation_rate, root_state=root_state)
    record.update({
        "fels_log_marginal": log_marginal,
        "fels_log_joint": log_joint,
        "fels_best_share": np.exp(log_joint - log_marginal),
        "fels_mutations": f_mut,
    })
    record.update({f"fels_{k}": v for k, v in history_summary(ts, tree, f_states, tips, phi, samples_below).items()})

    # Sankoff: minimum cost, one best history, number of tied best histories
    cost, s_states, s_mut, num_optimal = sankoff_two_state(
        tree, tips, bases=(0, 1), cost_matrix=cost_matrix, root_state=root_state)
    record.update({
        "sank_cost": cost,
        "sank_num_optimal": float(num_optimal),   # can be huge, so stored as a float
        "sank_mutations": s_mut,
    })
    record.update({f"sank_{k}": v for k, v in history_summary(ts, tree, s_states, tips, phi, samples_below).items()})
    return record


def score_tree_sequence(name, ts, snp_to_tree, usable, H, row_of, *, mutation_rate, cost_matrix):
    """:func:`run_all_methods` for every usable SNP on `ts`, as {position: {f"{name}_...": value}}.

    Each tree is visited once; SNPs on the same tree with the same tip pattern
    reuse the result.
    """
    results = {}
    start, done = time.time(), 0
    tree = ts.first()
    for tree_index in sorted(snp_to_tree):
        positions_here = [p for p in snp_to_tree[tree_index] if p in usable]
        if not positions_here:
            continue
        tree.seek_index(tree_index)                        # move to this tree (once for all its SNPs)
        samples_below = {u: tree.num_samples(u) for u in tree.nodes()}
        cache = {}                                         # same tip pattern on this tree -> same result
        for pos in positions_here:
            haps = H[row_of[pos]]
            key = haps.tobytes()
            if key not in cache:
                cache[key] = run_all_methods(ts, tree, haps, samples_below, mutation_rate=mutation_rate,
                                             cost_matrix=cost_matrix, root_state=ROOT_STATE)
            results[pos] = {f"{name}_{k}": v for k, v in cache[key].items()}
            done += 1
            if done % 2000 == 0:
                print(f"{name}: {done:,} / {len(usable):,} SNPs, {time.time() - start:.0f}s", flush=True)
    print(f"{name}: finished {done:,} SNPs in {time.time() - start:.0f}s", flush=True)
    return results


# ---------------------------------------------------------------
# polarization: what Relate did with the flips, and distances to them
# ---------------------------------------------------------------
def true_single_mutation_sites(ts):
    """One row per true site with one mutation: position, derived count, root split.

    root_split: the mutation sits directly below the root, so both orientations
    need one branch and Relate can't tell which is right.
    """
    rows = []
    for tree in ts.trees():
        for site in tree.sites():
            if len(site.mutations) != 1:
                continue
            node = site.mutations[0].node
            rows.append({
                "position": int(site.position),
                "derived_count": tree.num_samples(node),
                "root_split": tree.num_roots == 1 and tree.parent(node) == tree.root,
            })
    return pd.DataFrame(rows)


def flip_tracking(truth, flip_key, mut, hidden_positions, n, num_bins):
    """One row per retained SNP in Relate's .mut that has one true mutation.

    given_flipped   we flipped it in Relate's input (flip key)
    relate_flipped  Relate swapped its 0/1 when mapping it (.mut is_flipped)
    root_split      see :func:`true_single_mutation_sites`
    outcome         not_mapped, or for mapped SNPs:
                      turned_back  ours, Relate flipped it back (now correct)
                      missed       ours, Relate left it (still wrong)
                      wrong_flip   given correctly, Relate flipped it (now wrong)
                      ok           given correctly, left alone
    """
    # the flip key's true counts should match the truth (catches a key from another run)
    key_check = flip_key.merge(truth, left_on="SNP position", right_on="position")
    if not (key_check.true_derived_count == key_check.derived_count).all():
        raise ValueError("flip key doesn't match the truth")
    if flip_key["SNP position"].isin(hidden_positions).any():
        raise ValueError("some SNPs are both flipped and hidden")

    relate = pd.DataFrame({
        "position":       mut["pos_of_snp"].astype(int),
        "mapped":         mut["is_not_mapping"] == 0,   # Relate placed it on one branch
        "relate_flipped": mut["is_flipped"] == 1,       # Relate swapped its 0/1
    })
    if relate.position.isin(hidden_positions).any():
        raise ValueError("hidden SNPs in Relate's .mut")

    rec = relate.merge(truth, on="position", how="inner")
    rec["given_flipped"] = rec.position.isin(flip_key["SNP position"])
    rec["ALT_count_bin"] = np.minimum((rec.derived_count - 1) * num_bins // (n - 1), num_bins - 1)
    rec["outcome"] = np.select(
        [~rec.mapped, rec.given_flipped & rec.relate_flipped, rec.given_flipped, rec.relate_flipped],
        ["not_mapped", "turned_back", "missed", "wrong_flip"], default="ok")
    return rec


def print_flip_summary(rec):
    """Headline counts of what Relate did with the flips, then the same by allele-count bin."""
    m = rec[rec.mapped]
    given = rec[rec.given_flipped]       # all SNPs we flipped
    ours = m[m.given_flipped]            # ... that Relate mapped
    correct = m[~m.given_flipped]        # mapped SNPs we left correct
    root = ours[ours.root_split]         # our mapped flips that sit right below the true root
    other = ours[~ours.root_split]       # ... and the rest

    def line(label, k, of):
        print(f"  {label:<38} {k:>7,}  ({k / of if of else np.nan:6.1%})")

    print(f"We flipped {len(given):,} SNPs:")
    line("not mapped by Relate", int((~given.mapped).sum()), len(given))
    line("mapped", len(ours), len(given))
    print(f"\nRelate flipped {int(m.relate_flipped.sum()):,} of the {len(m):,} SNPs it mapped:")
    line("ours (turned back, now correct)", int(ours.relate_flipped.sum()), m.relate_flipped.sum())
    line("given correctly (now wrong)", int(correct.relate_flipped.sum()), m.relate_flipped.sum())
    print(f"\nOf the {len(ours):,} mapped flips:")
    line("turned back by Relate", int(ours.relate_flipped.sum()), len(ours))
    line("missed (still wrong)", int((~ours.relate_flipped).sum()), len(ours))
    print("\nSplit by root split (true mutation right below the root: Relate can't tell the orientation):")
    line("root split", len(root), len(ours))
    line("  turned back", int(root.relate_flipped.sum()), len(root))
    line("  missed", int((~root.relate_flipped).sum()), len(root))
    line("not a root split", len(other), len(ours))
    line("  turned back", int(other.relate_flipped.sum()), len(other))
    line("  missed", int((~other.relate_flipped).sum()), len(other))

    def pct(x):
        return round(100 * x.mean(), 1)

    b = "ALT_count_bin"
    table = pd.DataFrame({
        "n_flipped":               given.groupby(b).size(),
        "pct_not_mapped":          given.groupby(b).mapped.apply(lambda x: pct(~x)),
        "pct_turned_back":         ours.groupby(b).relate_flipped.apply(pct),
        "pct_turned_back_no_root": other.groupby(b).relate_flipped.apply(pct),
        "n_correct":               correct.groupby(b).size(),
        "pct_wrong_flip":          correct.groupby(b).relate_flipped.apply(pct),
    })
    print("\n" + table.to_string())


def nearest_distance(query, targets):
    """
    Distance (bp) from each position in `query` to the nearest position in the
    sorted array `targets`; inf everywhere if `targets` is empty.
    """
    if len(targets) == 0:
        return np.full(len(query), np.inf)
    i = np.searchsorted(targets, query)
    left = targets[np.maximum(i - 1, 0)]
    right = targets[np.minimum(i, len(targets) - 1)]
    return np.minimum(np.abs(query - left), np.abs(right - query))


def count_within(query, targets, window):
    """Number of positions in the sorted array `targets` within +/- `window` bp of each `query` position."""
    return (np.searchsorted(targets, query + window, side="right")
            - np.searchsorted(targets, query - window, side="left"))


def per_tree_counts(ts, query, targets):
    """
    For each `query` position, the number of `targets` positions on the same
    local tree of `ts` (trees are the intervals between ts.breakpoints()).
    """
    breaks = ts.breakpoints(as_array=True)
    counts = np.bincount(np.searchsorted(breaks, targets, side="right") - 1, minlength=ts.num_trees)
    return counts[np.searchsorted(breaks, query, side="right") - 1]


def add_flip_distances(results_df, ts, flipped_positions, missed_positions):
    """How close each hidden SNP is to the flipped SNPs.

    dist_flip          bp to the nearest SNP we flipped
    dist_flip_missed   bp to the nearest flipped SNP Relate mapped but didn't turn back
    flips_{w}kb        flipped SNPs within +/- w kb
    relate_tree_flips  flipped SNPs on the hidden SNP's Relate tree
    relate_tree_sites  Relate's sites on that tree (local flip share = flips / sites)
    """
    q = results_df.position.to_numpy(dtype=np.int64)
    results_df["dist_flip"] = nearest_distance(q, flipped_positions)
    results_df["dist_flip_missed"] = nearest_distance(q, missed_positions)
    for w in FLIP_WINDOWS:
        results_df[f"flips_{w // 1000}kb"] = count_within(q, flipped_positions, w)
    results_df["relate_tree_flips"] = per_tree_counts(ts, q, flipped_positions)
    results_df["relate_tree_sites"] = per_tree_counts(ts, q, ts.tables.sites.position)


# ---------------------------------------------------------------
# checks and summaries
# ---------------------------------------------------------------
def tree_checks(one, name):
    """Failure flags for SNPs with one true mutation, on tree `name` ("std" or "relate")."""
    return {
        # no branch has exactly the carriers below it
        "clade correlation < 1":               one[f"{name}_best_clade_corr"] < 1 - TOL,
        # more than one change needed, or several equally good histories
        "Sankoff cost != 1":                   one[f"{name}_sank_cost"] != 1,
        "Sankoff history not unique":          ~one[f"{name}_sank_unique"],
        "Sankoff branch misses true time":     ~one[f"{name}_sank_time_inside"],
        # best history uses more than one change, or the branch misses the true time
        "Felsenstein mutations != 1":          one[f"{name}_fels_mutations"] != 1,
        "Felsenstein branch misses true time": ~one[f"{name}_fels_time_inside"],
        # the two methods put the main new mutation on different branches
        "Felsenstein and Sankoff disagree":    ~one[f"{name}_same_branch"],
    }


def check_true_tree(results_df):
    """Positive control: on the true tree, a SNP with one true mutation is found exactly.

    The true branch is in the tree, so clade correlation and Sankoff (root fixed
    to 0) must find it; a failure there is a bug, so it stops the run.
    Felsenstein's best history can in principle differ, so it is only reported.
    """
    one = results_df[results_df.true_mutations == 1]
    print(f"\nTrue tree: {len(one):,} of {len(results_df):,} SNPs have one true mutation")
    checks = tree_checks(one, "std")
    for label, bad in checks.items():
        print(f"{int(bad.sum()):>7,}  {label}")
    exact = ["clade correlation < 1", "Sankoff cost != 1", "Sankoff history not unique",
             "Sankoff branch misses true time"]
    failed = pd.concat([checks[c] for c in exact], axis=1).any(axis=1)
    if failed.any():
        raise ValueError(f"{int(failed.sum())} SNPs fail the true-tree check, e.g. positions "
                         f"{one.position[failed].head().tolist()}")


def print_relate_summary(results_df):
    """The same checks on Relate's tree, then a summary by allele-count bin."""
    one = results_df[results_df.true_mutations == 1]
    print("\nRelate tree, SNPs with one true mutation:")
    for label, bad in tree_checks(one, "relate").items():
        print(f"{int(bad.sum()):>7,}  ({bad.mean():6.1%})  {label}")

    summary = results_df.groupby("ALT_count_bin").agg(
        n=("position", "size"),
        relate_clade_corr=("relate_best_clade_corr", "mean"),
        relate_frac_perfect_clade=("relate_best_clade_corr", lambda x: (x > 1 - TOL).mean()),
        dlog_marginal=("dlog_marginal", "mean"),
        dsank_cost=("dsank_cost", "mean"),
        relate_fels_time_inside=("relate_fels_time_inside", "mean"),
        relate_sank_time_inside=("relate_sank_time_inside", "mean"),
        mean_ld_score=("ld_score", "mean"),
        mean_top10_r2=("top10_r2_sum", "mean"),
    )
    print("\n" + summary.round(3).to_string())


# ---------------------------------------------------------------
# subcommands
# ---------------------------------------------------------------
def cmd_ld(args):
    """r^2 of each hidden SNP in the true tree sequence with the retained SNPs (the control run's sites)."""
    ts_std = tskit.load(args.truth)
    retained = load_ts(args.retained).tables.sites.position
    positions, _, _ = read_hidden(args.hidden_key, ts_std.num_samples)
    in_std = sorted({p for ps in snps_by_tree_index(ts_std, positions).values() for p in ps})

    start = time.time()
    eligible_positions, eligible_ids = eligible_ld_sites(ts_std, retained)
    print(f"{len(eligible_positions):,} eligible SNPs for LD, {time.time() - start:.0f}s", flush=True)
    rows = [{"position": p, **ld_window_stats(ts_std, p, eligible_positions, eligible_ids, window_bp=args.window)}
            for p in in_std]
    pd.DataFrame(rows).to_csv(args.out, index=False)
    print(f"LD done for {len(rows):,} of {len(positions):,} hidden SNPs, {time.time() - start:.0f}s")


def cmd_flips(args):
    """Flip tracking for a polarization run (see :func:`flip_tracking`)."""
    ts_std = tskit.load(args.truth)
    n = ts_std.num_samples
    hidden_positions, _, _ = read_hidden(args.hidden_key, n)
    flip_key = pd.read_csv(args.flip_key)
    mut = pd.read_csv(args.mut, sep=";")
    rec = flip_tracking(true_single_mutation_sites(ts_std), flip_key, mut,
                        hidden_positions.astype(np.int64), n, args.bins)
    print(f"{len(rec):,} retained SNPs with one true mutation "
          f"({len(mut) - len(rec):,} rows of .mut left out)\n")
    rec.to_csv(args.out, index=False)
    print_flip_summary(rec)


def cmd_score(args):
    """All measures for every usable hidden SNP, on the true and the Relate tree."""
    ts_std = tskit.load(args.truth)
    ts = load_ts(args.tree)
    if ts.num_samples != ts_std.num_samples:
        raise ValueError("different numbers of haplotypes")
    check_samples(ts_std, ts)
    n = ts_std.num_samples
    snp_positions, H, alt_bin = read_hidden(args.hidden_key, n)
    check_against_truth(ts_std, snp_positions, H)
    if args.withheld and np.isin(snp_positions.astype(np.int64),
                                 ts.tables.sites.position.astype(np.int64)).any():
        raise ValueError("hidden SNPs among the Relate run's sites, but this run should not have seen them")
    print(f"{n} samples; Relate run {ts.num_sites:,} sites; {len(snp_positions):,} hidden SNPs")

    mutation_rate = mutation_rate_from_provenance(ts_std)[0]   # Felsenstein, true rate on both trees
    cost_matrix = unit_cost((0, 1))                             # Sankoff: every change costs 1 (Fitch)
    row_of = {p: i for i, p in enumerate(snp_positions.tolist())}

    # usable: two alleles only, and a tree in both tree sequences
    snp_to_tree_std = snps_by_tree_index(ts_std, snp_positions)
    snp_to_tree_relate = snps_by_tree_index(ts, snp_positions)
    usable = ({p for ps in snp_to_tree_std.values() for p in ps}
              & {p for ps in snp_to_tree_relate.values() for p in ps})
    print(f"{len(usable):,} usable", flush=True)

    ld_results = pd.read_csv(args.ld).set_index("position").to_dict("index")
    results = {pos: {} for pos in usable}
    for name, t, snp_to_tree in (("std", ts_std, snp_to_tree_std), ("relate", ts, snp_to_tree_relate)):
        for pos, rec in score_tree_sequence(name, t, snp_to_tree, usable, H, row_of,
                                            mutation_rate=mutation_rate, cost_matrix=cost_matrix).items():
            results[pos].update(rec)

    # add the truth and LD, one table
    rows = []
    for pos in sorted(usable):
        site = ts_std.site(position=pos)
        rows.append({
            "position": pos,
            "ALT_count": int(H[row_of[pos]].sum()),
            "ALT_count_bin": alt_bin[row_of[pos]],
            "true_mutations": len(site.mutations),
            "true_mutation_time": site.mutations[0].time if len(site.mutations) == 1 else np.nan,
            **ld_results.get(pos, {}),
            **results[pos],
        })
    results_df = pd.DataFrame(rows)

    for name in ("std", "relate"):
        for m in ("fels", "sank"):
            # is the true mutation time inside the branch the method chose?
            results_df[f"{name}_{m}_time_inside"] = (
                (results_df.true_mutation_time >= results_df[f"{name}_{m}_new_branch_low"])
                & (results_df.true_mutation_time <= results_df[f"{name}_{m}_new_branch_high"])
            )
            # extra changes beyond the true number of mutations
            results_df[f"{name}_{m}_excess_mutations"] = results_df[f"{name}_{m}_mutations"] - results_df.true_mutations
        # do Felsenstein and Sankoff put the main new mutation on the same branch?
        results_df[f"{name}_same_branch"] = results_df[f"{name}_fels_new_node"] == results_df[f"{name}_sank_new_node"]
        results_df[f"{name}_sank_unique"] = results_df[f"{name}_sank_num_optimal"] == 1

    # Relate tree minus true tree
    results_df["dclade_corr"] = results_df.relate_best_clade_corr - results_df.std_best_clade_corr
    results_df["dlog_marginal"] = results_df.relate_fels_log_marginal - results_df.std_fels_log_marginal
    results_df["dlog_joint"] = results_df.relate_fels_log_joint - results_df.std_fels_log_joint
    results_df["dsank_cost"] = results_df.relate_sank_cost - results_df.std_sank_cost

    if args.flip_key:
        flipped = np.sort(pd.read_csv(args.flip_key)["SNP position"].to_numpy(dtype=np.int64))
        rec = pd.read_csv(args.flip_tracking)
        missed = np.sort(rec.position[rec.outcome == "missed"].to_numpy(dtype=np.int64))
        add_flip_distances(results_df, ts, flipped, missed)

    check_true_tree(results_df)
    print_relate_summary(results_df)
    results_df.to_csv(args.out, index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("ld", help="LD of each hidden SNP with the retained SNPs")
    p.add_argument("--truth", required=True, help="true .trees (stdpopsim)")
    p.add_argument("--hidden-key", required=True)
    p.add_argument("--retained", required=True, help="control Relate run (.trees/.tsz); its sites are the retained SNPs")
    p.add_argument("--window", type=int, required=True, help="+/- bp around each hidden SNP")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_ld)

    p = sub.add_parser("flips", help="what Relate did with the flipped SNPs")
    p.add_argument("--truth", required=True)
    p.add_argument("--hidden-key", required=True)
    p.add_argument("--flip-key", required=True)
    p.add_argument("--mut", required=True, help="Relate .mut (or .mut.gz) of the polarization run")
    p.add_argument("--bins", type=int, required=True, help="allele-count bins, as in the hidden key")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_flips)

    p = sub.add_parser("score", help="score hidden SNPs on the true and the Relate tree")
    p.add_argument("--truth", required=True)
    p.add_argument("--tree", required=True, help="Relate run to score (.trees or .tsz)")
    p.add_argument("--hidden-key", required=True)
    p.add_argument("--ld", required=True, help="output of the ld step for this mask")
    p.add_argument("--withheld", action="store_true", help="check that the Relate run didn't see the hidden SNPs")
    p.add_argument("--flip-key", help="polarization runs: the flip key ...")
    p.add_argument("--flip-tracking", help="... and the output of the flips step")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_score)

    args = parser.parse_args()
    if args.command == "score" and bool(args.flip_key) != bool(args.flip_tracking):
        parser.error("--flip-key and --flip-tracking go together")
    args.func(args)


if __name__ == "__main__":
    main()