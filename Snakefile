"""Data generation and analysis for the Relate and SNP-mapping projects.

Stages: simulate -> mask -> perturb -> Relate -> score -> compare.
Every run name is built from config.yaml, never parsed back from a file name.
"""
import re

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


SIMS = {sim_name(s): s for s in config["sims"]}
MASKS = {mask_tag(m): m for m in config["masks"]}

# Relate runs: name -> input .haps and the simulation it came from.
# The reference keeps its existing name, ref_relate_{sim}.
RUNS = {f"ref_relate_{sim}": {"haps": f"data/{sim}.haps", "sim": sim} for sim in SIMS}
RUNS |= {
    f"masked_{sim}_{mask}": {"haps": f"data/masked_{sim}_{mask}.haps", "sim": sim}
    for sim in SIMS
    for mask in MASKS
}

# Truth tree sequences live with the other stdpopsim simulations.
SIM_DIR = f"{config['stdpopsim_dir']}/simulations"

# Only configured names match, so a wildcard can't swallow a neighbour's text
# (e.g. a suffix like _popsize). Run names contain '.', so they are escaped.
wildcard_constraints:
    sim="|".join(SIMS),
    mask="|".join(MASKS),
    run="|".join(map(re.escape, RUNS)),


rule all:
    input:
        expand("data/{sim}.{ext}", sim=SIMS, ext=["haps", "sample", "poplabels"]),
        expand("data/masked_{sim}_{mask}.haps", sim=SIMS, mask=MASKS),
        expand("outputs/{run}_popsize.trees.tsz", run=RUNS),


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


rule relate:
    """Build trees with Relate, re-date with EstimatePopulationSize, convert both to tskit.

    One rule for every run: only the input .haps differs. Masking and
    perturbation keep the individuals, so each run uses its simulation's own
    .sample and .poplabels. Relate writes to the working folder and makes a
    temp folder named after the run, so the job runs inside outputs/.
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
        scripts/run_relate.sh \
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