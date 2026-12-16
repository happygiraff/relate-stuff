"""Data generation and analysis for the Relate and SNP-mapping projects.

Stages: simulate -> mask -> perturb -> Relate -> score -> compare.
Every run name is built from config.yaml, never parsed back from a file name.
"""
import re
import sys

# Perturbation names come from the same helpers the scripts and notebooks use.
sys.path.insert(0, "scripts")
from phase_errors import swap_tag
from snp_keys import flip_tag, gap_tag, major_tag

configfile: "config.yaml"


def sim_name(s):
    """Simulation name, e.g. chr12_HapMapII_GRCh37_CEU50_seed1."""
    return f"{s['chrom']}_{s['map']}_{s['pop']}{s['n']}_seed{s['seed']}"


def mask_tag(m):
    """Masking name, e.g. 10.00percent_25bins_seed42."""
    return f"{m['percent']:.2f}percent_{m['bins']}bins_seed{m['seed']}"


def flip_runs(masked):
    """Polarization runs of one masked run: {name: flip_haps.py mode arguments}.

    Names are the masked run's name plus :func:`snp_keys.flip_tag` or
    :func:`snp_keys.major_tag`. Block runs are the ones whose arguments start
    with ``blocks``; rule flip_blocks also writes their blocks table.
    """
    runs = {}
    for percent in config["random_flips"]["percents"]:
        for seed in config["random_flips"]["seeds"]:
            runs[masked + flip_tag(percent / 100, seed)] = f"random --percent {percent} --seed {seed}"
    b = config["block_flips"]
    for percent in b["percents"]:
        for block_bp in b["block_bp"]:
            for within in b["within"]:
                for seed in b["seeds"]:
                    name = masked + flip_tag(percent / 100, seed, block_bp, within)
                    runs[name] = (f"blocks --percent {percent} --block-bp {block_bp} "
                                  f"--within {within} --seed {seed}")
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


def gap_runs(masked):
    """Gap runs of one masked run: {name: gap_haps.py arguments}.

    One run per percent x block size x within x seed of ``config["gaps"]``.
    Names are the masked run's name plus :func:`snp_keys.gap_tag`.
    """
    g = config["gaps"]
    runs = {}
    for percent in g["percents"]:
        for block_bp in g["block_bp"]:
            for within in g["within"]:
                for seed in g["seeds"]:
                    name = masked + gap_tag(percent / 100, block_bp, seed, within)
                    runs[name] = f"--percent {percent} --block-bp {block_bp} --within {within} --seed {seed}"
    return runs


def alternatives(names):
    """Wildcard constraint matching exactly one of `names` (names contain '.')."""
    return "|".join(map(re.escape, names))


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
# Polarization error (rules flip and flip_blocks), phasing error (rule swap) and
# gaps (rule gap), only on masks marked `perturb: true`; the other masks get
# just their control.
PERTURBED = [f"masked_{sim}_{mask}" for sim in SIMS for mask, m in MASKS.items() if m.get("perturb", False)]
FLIPS = {
    name: {"masked": masked, "args": args}
    for masked in PERTURBED
    for name, args in flip_runs(masked).items()
}
BLOCK_FLIPS = [name for name, f in FLIPS.items() if f["args"].startswith("blocks")]
SWAPS = {
    name: {"masked": masked, "args": args}
    for masked in PERTURBED
    for name, args in swap_runs(masked).items()
}
# Gap runs also need their mask's hidden key and bins, so they keep sim and mask.
GAPS = {
    name: {"masked": f"masked_{sim}_{mask}", "sim": sim, "mask": mask, "args": args}
    for sim in SIMS
    for mask, m in MASKS.items()
    if m.get("perturb", False)
    for name, args in gap_runs(f"masked_{sim}_{mask}").items()
}
PERTURBATIONS = FLIPS | SWAPS | GAPS
RUNS |= {
    name: {"haps": f"data/{name}.haps", "sim": RUNS[p["masked"]]["sim"]}
    for name, p in PERTURBATIONS.items()
}

# Truth tree sequences live with the other stdpopsim simulations.
SIM_DIR = f"{config['stdpopsim_dir']}/simulations"

# Scored runs: name -> the Relate run, its simulation and mask, and which dates (popsize or not).
# Runs built from a masked .haps (control, flips, swaps, gaps) are scored on that
# mask's hidden SNPs. The reference saw every SNP, and is score on the hidden SNPS of a mask.
# Masks are nested for the same seed and bins, so a larger mask's control never
# saw a smaller mask's hidden SNPs: each control is also scored on the hidden
# SNPs of every smaller perturbed mask (name: ..._{big mask}_SCORED_ON_{small mask}),
# pairing all masking rates and the gap runs on the same probes.
SCORES = {}
for dates in config["score"]["dates"]:
    for sim in SIMS:
        for mask in MASKS:
            control = f"masked_{sim}_{mask}"
            base = {"sim": sim, "mask": mask, "dates": dates}
            SCORES[f"ref_relate_{sim}_{mask}{dates}"] = base | {"run": f"ref_relate_{sim}", "withheld": False}
            for run in [control] + [r for r, p in PERTURBATIONS.items() if p["masked"] == control]:
                SCORES[f"{run}{dates}"] = base | {"run": run, "withheld": True}
            if MASKS[mask].get("perturb", False):
                for big, m in MASKS.items():
                    if (m["seed"], m["bins"]) == (MASKS[mask]["seed"], MASKS[mask]["bins"]) \
                            and m["percent"] > MASKS[mask]["percent"]:
                        SCORES[f"masked_{sim}_{big}_SCORED_ON_{mask}{dates}"] = base | {
                            "run": f"masked_{sim}_{big}", "withheld": True}


def flip_tracking_files(name):
    """Inputs of rule flip_tracking for one polarization score name."""
    s = SCORES[name]
    return {
        "truth": f"{SIM_DIR}/{s['sim']}.trees",
        "hidden": f"data/hidden_snps_key_{s['sim']}_{s['mask']}.csv",
        "flip_key": f"data/flip_key_{s['run']}.csv",
        "mut": f"outputs/{s['run']}{s['dates']}.mut.gz",
    }


def score_files(name):
    """Inputs of rule score for one score name; polarization runs add the flip files."""
    s = SCORES[name]
    files = {
        "truth": f"{SIM_DIR}/{s['sim']}.trees",
        "tree": f"outputs/{s['run']}{s['dates']}.trees.tsz",
        "hidden": f"data/hidden_snps_key_{s['sim']}_{s['mask']}.csv",
        "ld": f"results/ld_{s['sim']}_{s['mask']}.csv",
    }
    if s["run"] in FLIPS:
        files["flip_key"] = f"data/flip_key_{s['run']}.csv"
        files["flip_tracking"] = f"results/flip_tracking_{name}.csv"
    return files


def score_args(name):
    """Optional score_hidden_snps.py score arguments for one score name."""
    files = score_files(name)
    args = ["--withheld"] if SCORES[name]["withheld"] else []
    if "flip_key" in files:
        args += ["--flip-key", files["flip_key"], "--flip-tracking", files["flip_tracking"]]
    return " ".join(args)


# Only configured names match, so a wildcard can't swallow a neighbour's text
# (e.g. a suffix like _popsize). Run names contain '.', so they are escaped.
# Rules flip and flip_blocks narrow {flip} further.
wildcard_constraints:
    sim=alternatives(SIMS),
    mask=alternatives(MASKS),
    run=alternatives(RUNS),
    flip=alternatives(FLIPS),
    swap=alternatives(SWAPS),
    gap=alternatives(GAPS),
    chrom=alternatives(CHROMS),
    score=alternatives(SCORES),
    fscore=alternatives(n for n, s in SCORES.items() if s["run"] in FLIPS),




rule all:
    input:
        expand("data/{sim}.{ext}", sim=SIMS, ext=["haps", "sample", "poplabels"]),
        expand("data/masked_{sim}_{mask}.haps", sim=SIMS, mask=MASKS),
        expand("outputs/{run}_popsize.trees.tsz", run=RUNS),
        expand("results/all_methods_{score}.csv", score=SCORES),


rule simulate:
    """Simulate with stdpopsim; write the truth .trees and Relate's inputs.

    The .haps/.sample come from Relate's own ConvertFromVcf, run by the script
    on a temporary VCF. Relate's genetic map (.map) is written from the
    stdpopsim map the simulation used; see scripts/simulate_std_snk.py.
    """
    output:
        trees=f"{SIM_DIR}/{{sim}}.trees",
        haps="data/{sim}.haps",
        sample="data/{sim}.sample",
        poplabels="data/{sim}.poplabels",
        relate_map="data/{sim}.map",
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
            --relate-map {output.relate_map} \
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
    FLIPS; see scripts/flip_haps.py. Block flips are made by rule flip_blocks.
    """
    input:
        haps=lambda w: RUNS[FLIPS[w.flip]["masked"]]["haps"],
    output:
        haps="data/{flip}.haps",
        key="data/flip_key_{flip}.csv",
    wildcard_constraints:
        flip=alternatives(f for f in FLIPS if f not in BLOCK_FLIPS),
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


rule flip_blocks:
    """Block polarization error: as rule flip, plus the blocks table.

    The flip key gains a block_id column linking each flip to
    data/flip_blocks_{flip}.csv; see snp_keys.polarize_blocks.
    """
    input:
        haps=lambda w: RUNS[FLIPS[w.flip]["masked"]]["haps"],
    output:
        haps="data/{flip}.haps",
        key="data/flip_key_{flip}.csv",
        blocks="data/flip_blocks_{flip}.csv",
    wildcard_constraints:
        flip=alternatives(BLOCK_FLIPS),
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
            --blocks {output.blocks} \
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


rule gap:
    """Remove retained SNPs in random blocks (unsequenced gaps); Relate is not told.

    Starts from a masked .haps; the masked run's hidden SNPs stay the probes,
    so the run is scored on the same SNPs as its control. Writes the .haps
    without the gaps, a key of the removed SNPs (hidden-key format) and the
    blocks table. Settings come from GAPS (see gap_runs); see scripts/gap_haps.py.
    """
    input:
        haps=lambda w: RUNS[GAPS[w.gap]["masked"]]["haps"],
        hidden=lambda w: f"data/hidden_snps_key_{GAPS[w.gap]['sim']}_{GAPS[w.gap]['mask']}.csv",
    output:
        haps="data/{gap}.haps",
        key="data/gap_key_{gap}.csv",
        blocks="data/gap_blocks_{gap}.csv",
    params:
        args=lambda w: GAPS[w.gap]["args"],
        bins=lambda w: MASKS[GAPS[w.gap]["mask"]]["bins"],
    log:
        "logs/gap/{gap}.log",
    shell:
        """
        python scripts/gap_haps.py \
            --haps {input.haps} \
            --hidden-key {input.hidden} \
            --bins {params.bins} \
            {params.args} \
            --out-haps {output.haps} \
            --key {output.key} \
            --blocks {output.blocks} \
            > {log} 2>&1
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
        genetic_map=lambda w: f"data/{RUNS[w.run]['sim']}.map",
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
        unpack(lambda w: flip_tracking_files(w.fscore)),
    output:
        "results/flip_tracking_{fscore}.csv",
    params:
        bins=lambda w: MASKS[SCORES[w.fscore]["mask"]]["bins"],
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
        unpack(lambda w: score_files(w.score)),
    output:
        "results/all_methods_{score}.csv",
    params:
        extra=lambda w: score_args(w.score),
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