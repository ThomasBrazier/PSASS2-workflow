# import basic packages
import pandas as pd
from snakemake.utils import validate

POOLS = ["female", "male"]
HAPLOTYPES = ["hap1", "hap2"]
READS = ["R1", "R2"]
STAGES = ["raw", "trimmed"]


wildcard_constraints:
    pool="|".join(POOLS),
    hap="|".join(HAPLOTYPES),
    read="|".join(READS),
    stage="|".join(STAGES),
    contig="[^/]+",


# read sample sheet
samples = (
    pd.read_csv(config["sample_sheet"], sep="\t", dtype=str)
    .set_index("pool", drop=False)
    .sort_index()
)


# validate sample sheet and config file
validate(samples, schema="../schemas/samples.schema.yaml")
validate(config, schema="../schemas/config.schema.yaml")


if samples.index.tolist() != POOLS:
    raise ValueError(
        f"{config['sample_sheet']}: expected exactly one row per pool "
        f"({', '.join(POOLS)}), found: {', '.join(samples.index)}"
    )

for hap in HAPLOTYPES:
    if samples[f"{hap}_fasta"].nunique() != 1:
        raise ValueError(
            f"{config['sample_sheet']}: both pools must use the same "
            f"{hap}_fasta, found: {', '.join(samples[f'{hap}_fasta'])}"
        )


def get_fastq(wildcards):
    """Return the paired FASTQ paths of a pool."""
    row = samples.loc[wildcards.pool]
    return {"r1": row["fastq_R1"], "r2": row["fastq_R2"]}


def get_haplotype_fasta(wildcards):
    """Return the reference FASTA path of a haplotype."""
    return samples[f"{wildcards.hap}_fasta"].iloc[0]


def get_qc_fastq(wildcards):
    """Return the FASTQ path of a read at a QC stage."""
    if wildcards.stage == "raw":
        return get_fastq(wildcards)[wildcards.read.lower()]
    return f"results/trimmomatic/{wildcards.pool}_{wildcards.read}.paired.fastq.gz"


def get_contig_vcfs(wildcards):
    """Return the VCF paths of a haplotype: one per large contig, one for the rest."""
    genome = checkpoints.genome_file.get(hap=wildcards.hap).output.genome
    group_below = config["freebayes"]["group_contigs_below"]
    vcfs = []
    grouped = False
    with open(genome) as handle:
        for line in handle:
            contig, length = line.rstrip("\n").split("\t")
            if int(length) < group_below:
                grouped = True
            else:
                vcfs.append(f"results/variant_calling/contigs/{wildcards.hap}/{contig}.vcf")
    if grouped:
        vcfs.append(f"results/variant_calling/contigs/{wildcards.hap}.unplaced.vcf")
    return vcfs


def get_freebayes_options(wildcards):
    """Return the freebayes options shared by all of its jobs."""
    options = config["freebayes"]
    return (
        "--pooled-continuous"
        f" --min-alternate-fraction {options['min_alternate_fraction']}"
        f" --min-alternate-count {options['min_alternate_count']}"
        f" --min-base-quality {options['min_base_quality']}"
        f" --min-mapping-quality {config['mapping_qc']['min_mapq']}"
        f" --use-best-n-alleles {options['use_best_n_alleles']}"
        f" --skip-coverage {options['skip_coverage']}"
    )
