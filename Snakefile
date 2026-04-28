# ---------------------------------------------------------------------------
# Snakemake workflow: regional LD around index SNPs + gene-track plot
#
# Stages:
#   1. prepare_pop    : convert each population's PLINK fileset to a bigSNP
#                       backing file (one-time per pop, cached).
#   2. extract_region : subset the bigSNP to a +/- window around an index SNP.
#   3. compute_ld     : compute r2 of every SNP in the region vs. the index
#                       SNP, keep those above the threshold, also save the
#                       pairwise LD matrix among the kept SNPs.
#   4. plot_ld        : draw a rotated LD triangle on top + gene-annotation
#                       track (from GFF3) on the bottom.
# ---------------------------------------------------------------------------

import os

configfile: "analysis.yml"

SNPS    = config["snps"]
POPS    = [p.lower() for p in config["pops"]]
WINDOW  = int(config["distances"])
LD_THR  = float(config["ld"])
REFDIR  = config["repanelpathplink"]
OUT     = config["outputfolder"]
GFF     = config["annotation"]


rule all:
    input:
        expand(os.path.join(OUT, "{population}", "{snp}", "plot.png"),
               population=POPS, snp=SNPS),
        expand(os.path.join(OUT, "{population}", "{snp}", "table.xlsx"),
               population=POPS, snp=SNPS),


rule prepare_pop:
    """Read PLINK bed/bim/fam once per population into a bigSNP backing file."""
    input:
        bed = lambda wc: os.path.join(REFDIR, f"g1000_{wc.population}.bed"),
        bim = lambda wc: os.path.join(REFDIR, f"g1000_{wc.population}.bim"),
        fam = lambda wc: os.path.join(REFDIR, f"g1000_{wc.population}.fam"),
    output:
        rds = os.path.join(OUT, "cache", "g1000_{population}.rds"),
        bk  = os.path.join(OUT, "cache", "g1000_{population}.bk"),
    log:
        os.path.join(OUT, "logs", "prepare_pop_{population}.log"),
    script:
        "scripts/prepare_pop.R"


rule extract_region:
    """Subset the bigSNP to SNPs within +/- WINDOW bp of the index SNP."""
    input:
        rds = os.path.join(OUT, "cache", "g1000_{population}.rds"),
    output:
        rds = os.path.join(OUT, "{population}", "{snp}", "region.rds"),
        bk  = os.path.join(OUT, "{population}", "{snp}", "region.bk"),
    params:
        snp    = lambda wc: wc.snp,
        window = WINDOW,
    log:
        os.path.join(OUT, "logs", "extract_region_{population}_{snp}.log"),
    script:
        "scripts/extract_region.R"


rule compute_ld:
    """Filter SNPs by r2 vs. index SNP and save pairwise LD matrix."""
    input:
        rds = os.path.join(OUT, "{population}", "{snp}", "region.rds"),
    output:
        tsv = os.path.join(OUT, "{population}", "{snp}", "ld.tsv"),
        mat = os.path.join(OUT, "{population}", "{snp}", "ld_matrix.rds"),
    params:
        snp    = lambda wc: wc.snp,
        ld_thr = LD_THR,
    log:
        os.path.join(OUT, "logs", "compute_ld_{population}_{snp}.log"),
    script:
        "scripts/compute_ld.R"


rule plot_ld:
    """LocusZoom-style rotated LD triangle stacked over a gene track."""
    input:
        tsv = os.path.join(OUT, "{population}", "{snp}", "ld.tsv"),
        mat = os.path.join(OUT, "{population}", "{snp}", "ld_matrix.rds"),
        gff = GFF,
    output:
        png = os.path.join(OUT, "{population}", "{snp}", "plot.png"),
    params:
        snp    = lambda wc: wc.snp,
        window = WINDOW,
        ld_thr = LD_THR,
    log:
        os.path.join(OUT, "logs", "plot_ld_{population}_{snp}.log"),
    script:
        "scripts/plot_ld.R"


rule snp_table:
    """Excel table of all kept SNPs (r2 vs target, alleles, MAF, gene)."""
    input:
        tsv = os.path.join(OUT, "{population}", "{snp}", "ld.tsv"),
        gff = GFF,
    output:
        xlsx = os.path.join(OUT, "{population}", "{snp}", "table.xlsx"),
    params:
        snp    = lambda wc: wc.snp,
        window = WINDOW,
        ld_thr = LD_THR,
    log:
        os.path.join(OUT, "logs", "snp_table_{population}_{snp}.log"),
    script:
        "scripts/snp_table.R"
