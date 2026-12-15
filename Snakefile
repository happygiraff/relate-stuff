"""Data generation and analysis for the Relate and SNP-mapping projects.

Stages: simulate -> mask -> perturb -> Relate -> score -> compare.
Every run name is built from config.yaml, never parsed back from a file name.
"""
import re
import sys

# Perturbation names come from the same helpers the scripts and notebooks use.
sys.path.insert(0, "scripts")
from phase_errors import swap_tag
from snp_keys import flip_tag, major_tag

configfile: "config.yaml"


def sim_name(s):
    """Simulation name, e.g. chr12_HapMapII_GRCh37_CEU50_seed1."""
    return f"{s['chrom']}_{s['map']}_{s['pop']}{s['n']}_seed{s['seed']}"


def mask_tag(m):
    """Masking name, e.g. 10.00percent_25bins_seed42."""
    return f"{m['percent']:.2f}percent_{m['bins']}bins_seed{m['seed']}"


def relate_map(sim):
    """Relate's genetic map for a simulation's chromosome."""
    return config["relate_map"].format(chrom=SIMS[sim]["chrom"])


def flip_runs(masked):
    """Polarization runs of one masked run: {name: flip_haps.py mode arguments}.

    Names are the masked run's name plus :func:`snp_keys.flip_tag` or
    :func:`snp_keys.major_tag`.
    """
    runs = {}
    for percent in config["random_flips"]["percents"]:
        for seed in config["random_flips"]["seeds"]:
            runs[masked + flip_tag(percent / 100, seed)] = f"random --percent {percent} --seed {seed}"
    for f in config["major_flips"]:
        seed = f.get("seed")
        args = f"major --tie {f['tie']}" + (f" --seed {seed}" if seed is not None else "")
        runs[masked + major_tag(f["tie"], seed)] = args
    return runs


def swap_runs(masked):
    """Phasing-error runs of one masked run: {name: swap_haps.py arguments}.

    One run per arm x seed of ``config["phase_swaps"]``. Names are the masked
    run's name plus :func:`phase_errors.swap_tag`; an arm with ``offset: null``
    is spread, otherwise clustered with ``--offset`` and ``--share``.
    """
    cfg = config["phase_swaps"]
    lengths = " ".join(map(str, cfg["lengths"]))
    runs = {}
    for arm in cfg["arms"]:
        for seed in cfg["seeds"]:
            name = masked + swap_tag(len(cfg["lengths"]), seed, arm["offset"], arm["share"])
            args = f"--lengths {lengths} --seed {seed}"
            if arm["offset"] is not None:
                args += f" --offset {arm['offset']} --share {arm['share']}"
            runs[name] = args
    return runs


SIMS = {sim_name(s): s for s in config["sims"]}
CHROMS = {s["chrom"] for s in config["sims"]}
MASKS = {mask_tag(m): m for m in config["masks"]}

# Relate runs: name -> input .haps and the simulation it came from.
# The reference keeps its existing name, ref_relate_{sim}.
RUNS = {f"ref_relate_{sim}": {"haps": f"data/{sim}.haps", "sim": sim} for sim in SIMS}
RUNS |= {
    f"masked_{sim}_{mask}": {"haps": f"data/masked_{sim}_{mask}.haps", "sim": sim}
    for sim in SIMS
    for mask in MASKS
}

# Perturbed runs: name -> the masked run they start from and the script arguments.
# Polarization error (rule flip) and phasing error (rule swap).
MASKED = [f"masked_{sim}_{mask}" for sim in SIMS for mask in MASKS]
FLIPS = {
    name: {"masked": masked, "args": args}
    for masked in MASKED
    for name, args in flip_runs(masked).items()
}
SWAPS = {
    name: {"masked": masked, "args": args}
    for masked in MASKED
    for name, args in swap_runs(masked).items()
}
RUNS |= {
    name: {"haps": f"data/{name}.haps", "sim": RUNS[p["masked"]]["sim"]}
    for name, p in (FLIPS | SWAPS).items()
}

# Truth tree sequences live with the other stdpopsim simulations.
SIM_DIR = f"{config['stdpopsim_dir']}/simulations"

# Scored runs: name -> input files and extra arguments for rule score.
# Runs built from a masked .haps (control, flips, swaps) are scored on that
# mask's hidden SNPs, which they never saw. The reference saw every SNP, so it
# is scored once per mask, and its score name adds the mask.
SCORES = {}
for dates in config["score"]["dates"]:
    for sim in SIMS:
        for mask in MASKS:
            control = f"masked_{sim}_{mask}"
            runs = [f"ref_relate_{sim}", control] + [r for r, p in (FLIPS | SWAPS).items() if p["masked"] == control]
            for run in runs:
                ref = run.startswith("ref_relate_")
                name = f"{run}_{mask}{dates}" if ref else f"{run}{dates}"
                files = {
                    "truth": f"{SIM_DIR}/{sim}.trees",
                    "tree": f"outputs/{run}{dates}.trees.tsz",
                    "hidden": f"data/hidden_snps_key_{sim}_{mask}.csv",
                    "ld": f"results/ld_{sim}_{mask}.csv",
                }
                args = "" if ref else "--withheld"
                if run in FLIPS:
                    files["flip_key"] = f"data/flip_key_{run}.csv"
                    files["flip_tracking"] = f"results/flip_tracking_{name}.csv"
                    files["mut"] = f"outputs/{run}{dates}.mut.gz"
                    args += f" --flip-key {files['flip_key']} --flip-tracking {files['flip_tracking']}"
                SCORES[name] = {"files": files, "args": args, "bins": MASKS[mask]["bins"]}

# Polarization scores, which also need rule flip_tracking.
FLIP_SCORES = [n for n, s in SCORES.items() if "flip_key" in s["files"]]


# Only configured names match, so a wildcard can't swallow a neighbour's text
# (e.g. a suffix like _popsize). Run names contain '.', so they are escaped.
wildcard_constraints:
    sim="|".join(SIMS),
    mask="|".join(MASKS),
    run="|".join(map(re.escape, RUNS)),
    flip="|".join(map(re.escape, FLIPS)),
    swap="|".join(map(re.escape, SWAPS)),
    chrom="|".join(CHROMS),
    score="|".join(map(re.escape, SCORES)),
    fscore="|".join(map(re.escape, FLIP_SCORES)),


rule all:
    input:
        expand("data/{sim}.{ext}", sim=SIMS, ext=["haps", "sample", "poplabels"]),
        expand("data/masked_{sim}_{mask}.haps", sim=SIMS, mask=MASKS),
        expand("outputs/{run}_popsize.trees.tsz", run=RUNS),
        expand("results/all_methods_{score}.csv", score=SCORES),


rule simulate:
    """Simulate with stdpopsim; write the truth .trees and Relate's inputs.

    The .haps/.sample come from Relate's own ConvertFromVcf, run by the script
    on a temporary VCF; see scripts/simulate_std_snk.py.
    """
    output:
        trees=f"{SIM_DIR}/{{sim}}.trees",
        haps="data/{sim}.haps",
        sample="data/{sim}.sample",
        poplabels="data/{sim}.poplabels",
    params:
        s=lambda w: SIMS[w.sim],
    log:
        "logs/simulate/{sim}.log",
    shell:
        """
        python scripts/simulate_std_snk.py \
            --model {config[model]} \
            --chrom {params.s[chrom]} \
            --map {params.s[map]} \
            --pop {params.s[pop]} \
            --n {params.s[n]} \
            --seed {params.s[seed]} \
            --relate {config[relate_dir]} \
            --trees {output.trees} \
            --haps {output.haps} \
            --sample {output.sample} \
            --poplabels {output.poplabels} \
            > {log} 2>&1
        """


rule mask:
    """Hide a random share of SNPs; write the masked .haps and the hidden-SNP key.

    The masked run uses the simulation's own .sample and .poplabels: masking
    removes SNPs, not individuals.
    """
    input:
        haps="data/{sim}.haps",
    output:
        haps="data/masked_{sim}_{mask}.haps",
        key="data/hidden_snps_key_{sim}_{mask}.csv",
    params:
        m=lambda w: MASKS[w.mask],
    log:
        "logs/mask/{sim}_{mask}.log",
    shell:
        """
        python scripts/mask_haps.py \
            --haps {input.haps} \
            --percent {params.m[percent]} \
            --bins {params.m[bins]} \
            --seed {params.m[seed]} \
            --masked-haps {output.haps} \
            --key {output.key} \
            > {log} 2>&1
        """


rule flip:
    """Add polarization error to a masked .haps; write the flipped .haps and the flip key.

    Only retained SNPs are in the masked file, so hidden SNPs keep their true
    polarization. The mode (random or major) and its settings come from
    FLIPS; see scripts/flip_haps.py.
    """
    input:
        haps=lambda w: RUNS[FLIPS[w.flip]["masked"]]["haps"],
    output:
        haps="data/{flip}.haps",
        key="data/flip_key_{flip}.csv",
    params:
        args=lambda w: FLIPS[w.flip]["args"],
    log:
        "logs/flip/{flip}.log",
    shell:
        """
        python scripts/flip_haps.py \
            --haps {input.haps} \
            --out-haps {output.haps} \
            --key {output.key} \
            {params.args} \
            > {log} 2>&1
        """


rule swap:
    """Add phasing error to a masked .haps; write the swapped .haps and the segment key.

    Swaps move alleles between an individual's two haplotypes, so genotypes and
    the .sample/.poplabels are unchanged. Only retained SNPs are in the masked
    file, so hidden SNPs keep their true phase. Settings come from SWAPS (see
    swap_runs); see scripts/swap_haps.py.
    """
    input:
        haps=lambda w: RUNS[SWAPS[w.swap]["masked"]]["haps"],
    output:
        haps="data/{swap}.haps",
        key="data/swap_segments_{swap}.csv",
    params:
        args=lambda w: SWAPS[w.swap]["args"],
    log:
        "logs/swap/{swap}.log",
    shell:
        """
        python scripts/swap_haps.py \
            --haps {input.haps} \
            --out-haps {output.haps} \
            --key {output.key} \
            {params.args} \
            > {log} 2>&1
        """


rule relate_map:
    """Relate's genetic map: the HapMapII map without its Chromosome column.

    Relate reads three columns (position, rate, cumulative map) and skips the
    header line. The dropped column must hold only this chromosome.
    """
    input:
        config["hapmap_map"],
    output:
        config["relate_map"],
    shell:
        """
        awk -F '\\t' 'NR > 1 && $1 != "{wildcards.chrom}" {{print "row " NR ": chromosome " $1; exit 1}}' {input}
        cut -f 2- {input} > {output}
        """


rule relate:
    """Build trees with Relate, re-date with EstimatePopulationSize, convert both to tskit.

    One rule for every run: only the input .haps differs. Masking and
    perturbation keep the individuals, so each run uses its simulation's own
    .sample and .poplabels. The steps are in scripts/snk_run_relate.sh.
    """
    input:
        haps=lambda w: RUNS[w.run]["haps"],
        sample=lambda w: f"data/{RUNS[w.run]['sim']}.sample",
        poplabels=lambda w: f"data/{RUNS[w.run]['sim']}.poplabels",
        genetic_map=lambda w: relate_map(RUNS[w.run]["sim"]),
    output:
        anc="outputs/{run}.anc.gz",
        mut="outputs/{run}.mut.gz",
        tsz="outputs/{run}.trees.tsz",
        popsize_anc="outputs/{run}_popsize.anc.gz",
        popsize_mut="outputs/{run}_popsize.mut.gz",
        coal="outputs/{run}_popsize.coal",
        popsize_tsz="outputs/{run}_popsize.trees.tsz",
    params:
        r=config["relate"],
    log:
        "logs/relate/{run}.log",
    threads: 1
    shell:
        """
        scripts/snk_run_relate.sh \
            --relate {config[relate_dir]} \
            --haps {input.haps} \
            --sample {input.sample} \
            --poplabels {input.poplabels} \
            --map {input.genetic_map} \
            --mu {params.r[mu]} \
            --ne {params.r[ne]} \
            --seed {params.r[seed]} \
            --out outputs/{wildcards.run} \
            > {log} 2>&1
        """


rule ld:
    """LD of each hidden SNP with the retained SNPs nearby, on the true genotypes.

    Depends only on the simulation and the mask, so every run scored on this
    mask shares it. The retained SNPs are the control run's sites (dates don't
    matter). See scripts/score_hidden_snps.py.
    """
    input:
        truth=f"{SIM_DIR}/{{sim}}.trees",
        hidden="data/hidden_snps_key_{sim}_{mask}.csv",
        retained="outputs/masked_{sim}_{mask}.trees.tsz",
    output:
        "results/ld_{sim}_{mask}.csv",
    log:
        "logs/ld/{sim}_{mask}.log",
    shell:
        """
        PYTHONPATH={config[score][python_code_parent]} python scripts/score_hidden_snps.py ld \
            --truth {input.truth} \
            --hidden-key {input.hidden} \
            --retained {input.retained} \
            --window {config[score][ld_window]} \
            --out {output} \
            > {log} 2>&1
        """


rule flip_tracking:
    """Polarization runs: which retained SNPs Relate flipped, and whether they were ours.

    Reads Relate's .mut (is_flipped, is_not_mapping) for the scored dates.
    See scripts/score_hidden_snps.py.
    """
    input:
        unpack(lambda w: {k: SCORES[w.fscore]["files"][k] for k in ("truth", "hidden", "flip_key", "mut")}),
    output:
        "results/flip_tracking_{fscore}.csv",
    params:
        bins=lambda w: SCORES[w.fscore]["bins"],
    log:
        "logs/flip_tracking/{fscore}.log",
    shell:
        """
        PYTHONPATH={config[score][python_code_parent]} python scripts/score_hidden_snps.py flips \
            --truth {input.truth} \
            --hidden-key {input.hidden} \
            --flip-key {input.flip_key} \
            --mut {input.mut} \
            --bins {params.bins} \
            --out {output} \
            > {log} 2>&1
        """


rule score:
    """Score hidden SNPs on one Relate run: Felsenstein, Sankoff, clade correlation, LD.

    One row per usable hidden SNP, measured on the true and the Relate tree.
    Hidden SNPs keep their true polarity and phase in every run. Polarization
    runs also get distances to the flipped SNPs. Stops if the true-tree positive
    control fails. See scripts/score_hidden_snps.py.
    """
    input:
        unpack(lambda w: {k: v for k, v in SCORES[w.score]["files"].items() if k != "mut"}),
    output:
        "results/all_methods_{score}.csv",
    params:
        extra=lambda w: SCORES[w.score]["args"],
    log:
        "logs/score/{score}.log",
    shell:
        """
        PYTHONPATH={config[score][python_code_parent]} python scripts/score_hidden_snps.py score \
            --truth {input.truth} \
            --tree {input.tree} \
            --hidden-key {input.hidden} \
            --ld {input.ld} \
            {params.extra} \
            --out {output} \
            > {log} 2>&1
        """