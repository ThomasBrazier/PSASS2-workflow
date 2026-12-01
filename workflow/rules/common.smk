# import basic packages
import os

import pandas as pd
from snakemake.utils import validate

POOLS = ["female", "male"]
READS = ["R1", "R2"]


# read and validate the sample sheet, before indexing on columns it may lack.
# Empty cells stay empty strings so that hap2_fasta can be left blank.
samples = pd.read_csv(config["sample_sheet"], sep="\t", dtype=str, keep_default_na=False)
validate(samples, schema="../schemas/samples.schema.yaml")
samples = samples.set_index(["pool", "lane"], drop=False).sort_index()


# hap2 is only analysed if the sheet gives a FASTA for it
HAPLOTYPES = ["hap1"]
if "hap2_fasta" in samples.columns and samples["hap2_fasta"].str.strip().ne("").any():
    HAPLOTYPES.append("hap2")


wildcard_constraints:
    pool="|".join(POOLS),
    hap="|".join(HAPLOTYPES),
    read="|".join(READS),
    lane=r"[A-Za-z0-9-]+",
    chunk=r"\d+",


# validate config file
validate(config, schema="../schemas/config.schema.yaml")


# everything a run writes goes in the folder of its sample
OUTDIR = f"results/{config['sample_name']}"
LOGDIR = f"{OUTDIR}/logs"
BENCHDIR = f"{OUTDIR}/benchmarks"


def find_sample_sheet_problems(samples):
    """Return what the schema can't check and would make a sample sheet unusable."""
    problems = []

    missing_pools = set(POOLS) - set(samples["pool"])
    if missing_pools:
        problems.append(f"no rows for pool: {', '.join(sorted(missing_pools))}")

    duplicate_lanes = samples.index[samples.index.duplicated()]
    if not duplicate_lanes.empty:
        lanes = ", ".join(f"{pool} {lane}" for pool, lane in duplicate_lanes)
        problems.append(f"lane listed more than once: {lanes}")

    # a FASTQ file listed twice would silently double-count its reads
    fastq_paths = pd.concat([samples["fastq_R1"], samples["fastq_R2"]])
    duplicate_fastqs = fastq_paths[fastq_paths.duplicated()]
    if not duplicate_fastqs.empty:
        problems.append(f"FASTQ file listed more than once: {', '.join(duplicate_fastqs)}")

    for hap in HAPLOTYPES:
        fastas = samples[f"{hap}_fasta"].unique()
        if len(fastas) != 1:
            found = ", ".join(f or "(empty)" for f in fastas)
            problems.append(f"all rows must use the same {hap}_fasta, found: {found}")

    return problems


sample_sheet_problems = find_sample_sheet_problems(samples)
if sample_sheet_problems:
    raise ValueError(f"{config['sample_sheet']}: {'; '.join(sample_sheet_problems)}")


PYPSASS_PLOT = config["pypsass"]["plot"]


RAW_FASTQC_ZIPS = [
    f"{OUTDIR}/fastqc/raw/{pool}_{lane}_{read}_fastqc.zip"
    for pool, lane in samples.index
    for read in READS
]


def get_fastqs_to_merge(wildcards):
    """Return the FASTQ paths of a read in each lane of a pool, in lane order."""
    return samples.loc[wildcards.pool][f"fastq_{wildcards.read}"].tolist()


def get_fastqs_to_trim(wildcards):
    """Return the paired FASTQ paths to trim, merged if a pool has several lanes."""
    lanes = samples.loc[wildcards.pool]
    if len(lanes) == 1:
        return {"r1": lanes["fastq_R1"].iloc[0], "r2": lanes["fastq_R2"].iloc[0]}
    return {
        read.lower(): f"{OUTDIR}/merged_fastq/{wildcards.pool}_{read}.fastq.gz"
        for read in READS
    }


def get_lane_fastq(wildcards):
    """Return the FASTQ path of a read in one lane of a pool."""
    return samples.loc[(wildcards.pool, wildcards.lane), f"fastq_{wildcards.read}"]


def get_haplotype_fasta(wildcards):
    """Return the reference FASTA path of a haplotype."""
    return samples[f"{wildcards.hap}_fasta"].iloc[0]


def get_chunk_vcfs(wildcards):
    """Return the VCF path of each freebayes chunk of a haplotype."""
    chunks = checkpoints.freebayes_chunks.get(hap=wildcards.hap).output.chunks
    return expand(
        OUTDIR + "/variant_calling/chunk_vcfs/{hap}/{chunk}.vcf",
        hap=wildcards.hap,
        chunk=glob_wildcards(f"{chunks}/{{chunk}}.bed").chunk,
    )
