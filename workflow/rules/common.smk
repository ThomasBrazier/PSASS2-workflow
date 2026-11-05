# import basic packages
import pandas as pd
from snakemake.utils import validate

POOLS = ["female", "male"]
HAPLOTYPES = ["hap1", "hap2"]
READS = ["R1", "R2"]


wildcard_constraints:
    pool="|".join(POOLS),
    hap="|".join(HAPLOTYPES),
    read="|".join(READS),
    lane=r"[A-Za-z0-9-]+",
    chunk=r"\d+",


# read and validate the sample sheet, before indexing on columns it may lack
samples = pd.read_csv(config["sample_sheet"], sep="\t", dtype=str)
validate(samples, schema="../schemas/samples.schema.yaml")
samples = samples.set_index(["pool", "lane"], drop=False).sort_index()


# validate config file
validate(config, schema="../schemas/config.schema.yaml")


missing_pools = set(POOLS) - set(samples["pool"])
if missing_pools:
    raise ValueError(
        f"{config['sample_sheet']}: no rows for pool: "
        f"{', '.join(sorted(missing_pools))}"
    )

duplicate_lanes = samples.index[samples.index.duplicated()]
if not duplicate_lanes.empty:
    raise ValueError(
        f"{config['sample_sheet']}: lane listed more than once: "
        f"{', '.join(f'{pool} {lane}' for pool, lane in duplicate_lanes)}"
    )

# a FASTQ file listed twice would silently double-count its reads
fastq_paths = pd.concat([samples["fastq_R1"], samples["fastq_R2"]])
duplicate_fastqs = fastq_paths[fastq_paths.duplicated()]
if not duplicate_fastqs.empty:
    raise ValueError(
        f"{config['sample_sheet']}: FASTQ file listed more than once: "
        f"{', '.join(duplicate_fastqs)}"
    )

for hap in HAPLOTYPES:
    if samples[f"{hap}_fasta"].nunique() != 1:
        raise ValueError(
            f"{config['sample_sheet']}: both pools must use the same "
            f"{hap}_fasta, found: {', '.join(samples[f'{hap}_fasta'])}"
        )


RAW_FASTQC_ZIPS = [
    f"results/fastqc/raw/{pool}_{lane}_{read}_fastqc.zip"
    for pool, lane in samples.index
    for read in READS
]


def get_lane_fastqs(wildcards):
    """Return the FASTQ paths of a read in each lane of a pool, in lane order."""
    return samples.loc[wildcards.pool][f"fastq_{wildcards.read}"].tolist()


def get_fastq(wildcards):
    """Return the paired FASTQ paths to trim, merged if a pool has several lanes."""
    lanes = samples.loc[wildcards.pool]
    if len(lanes) == 1:
        return {"r1": lanes["fastq_R1"].iloc[0], "r2": lanes["fastq_R2"].iloc[0]}
    return {
        read.lower(): f"results/merged_fastq/{wildcards.pool}_{read}.fastq.gz"
        for read in READS
    }


def get_raw_fastq(wildcards):
    """Return the FASTQ path of a read in one lane of a pool."""
    return samples.loc[(wildcards.pool, wildcards.lane), f"fastq_{wildcards.read}"]


def get_haplotype_fasta(wildcards):
    """Return the reference FASTA path of a haplotype."""
    return samples[f"{wildcards.hap}_fasta"].iloc[0]


def get_chunk_vcfs(wildcards):
    """Return the VCF path of each freebayes chunk of a haplotype."""
    chunks = checkpoints.freebayes_chunks.get(hap=wildcards.hap).output.chunks
    return expand(
        "results/variant_calling/chunk_vcfs/{hap}/{chunk}.vcf",
        hap=wildcards.hap,
        chunk=glob_wildcards(f"{chunks}/{{chunk}}.bed").chunk,
    )
