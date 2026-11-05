# concatenate the lanes of a pool, which keeps read pairs in the same order
# because R1 and R2 list the lanes in the same order
# -----------------------------------------------------
rule merge_lanes:
    """Concatenate one read file across the lanes of a pool. Only runs for pools with several lanes, and the merged file is deleted once it has been trimmed and is no longer needed."""
    input:
        get_lane_fastqs,
    output:
        temp("results/merged_fastq/{pool}_{read}.fastq.gz"),
    log:
        "logs/merge_lanes/{pool}_{read}.log",
    benchmark:
        "benchmarks/merge_lanes/{pool}_{read}.tsv",
    threads: 1
    message:
        """--- Merging lanes of {wildcards.pool} {wildcards.read} reads."""
    shell:
        "cat {input} >{output} 2>{log}"


# remove adapters from a paired-end pool
# -----------------------------------------------------
rule trimmomatic:
    """Remove adapters from the paired reads of a pool, with no quality trimming. Read pairs with a read shorter than min_length are not used for mapping."""
    input:
        unpack(get_fastq),
    output:
        r1="results/trimmomatic/{pool}_R1.paired.fastq.gz",
        r2="results/trimmomatic/{pool}_R2.paired.fastq.gz",
        r1_unpaired=temp("results/trimmomatic/{pool}_R1.unpaired.fastq.gz"),
        r2_unpaired=temp("results/trimmomatic/{pool}_R2.unpaired.fastq.gz"),
        # kept as an output because MultiQC can't take a log file as input
        report="results/trimmomatic/{pool}.trimmomatic.txt",
    log:
        "logs/trimmomatic/{pool}.log",
    benchmark:
        "benchmarks/trimmomatic/{pool}.tsv",
    conda:
        "../envs/trimmomatic.yaml"
    threads: 8
    params:
        adapters=lookup(within=config, dpath="trimmomatic/adapters"),
        min_length=lookup(within=config, dpath="trimmomatic/min_length"),
    message:
        """--- Removing adapters from {wildcards.pool} pool with Trimmomatic."""
    shell:
        """
        trimmomatic PE -phred33 -threads {threads} \
            {input.r1} {input.r2} \
            {output.r1} {output.r1_unpaired} \
            {output.r2} {output.r2_unpaired} \
            ILLUMINACLIP:{params.adapters}:2:30:10:2:True \
            MINLEN:{params.min_length} 2>&1 | tee {output.report} >{log}
        """


# check read quality of each lane, so a bad lane stays visible after merging
# -----------------------------------------------------
rule fastqc_raw:
    """Report the quality of one read file of one lane, before merging and trimming."""
    input:
        fastq=get_raw_fastq,
    output:
        html="results/fastqc/raw/{pool}_{lane}_{read}_fastqc.html",
        zip="results/fastqc/raw/{pool}_{lane}_{read}_fastqc.zip",
    log:
        "logs/fastqc/raw/{pool}_{lane}_{read}.log",
    benchmark:
        "benchmarks/fastqc/raw/{pool}_{lane}_{read}.tsv",
    threads: 1
    params:
        extra="--quiet",
    message:
        """--- Checking raw {wildcards.pool} {wildcards.lane} {wildcards.read} reads with FastQC."""
    wrapper:
        "v7.6.0/bio/fastqc"


# check read quality of each pool after trimming
# -----------------------------------------------------
rule fastqc_trimmed:
    """Report the quality of one read file of a pool after trimming."""
    input:
        fastq="results/trimmomatic/{pool}_{read}.paired.fastq.gz",
    output:
        html="results/fastqc/trimmed/{pool}_{read}_fastqc.html",
        zip="results/fastqc/trimmed/{pool}_{read}_fastqc.zip",
    log:
        "logs/fastqc/trimmed/{pool}_{read}.log",
    benchmark:
        "benchmarks/fastqc/trimmed/{pool}_{read}.tsv",
    threads: 1
    params:
        extra="--quiet",
    message:
        """--- Checking trimmed {wildcards.pool} {wildcards.read} reads with FastQC."""
    wrapper:
        "v7.6.0/bio/fastqc"


# collect read QC results in one report, available before any mapping
# -----------------------------------------------------
rule multiqc_read_qc:
    """Collect the FastQC and Trimmomatic results in one report, which can be built before any mapping."""
    input:
        fastqc=[
            *RAW_FASTQC_ZIPS,
            *expand(
                "results/fastqc/trimmed/{pool}_{read}_fastqc.zip",
                pool=POOLS,
                read=READS,
            ),
        ],
        trimmomatic=expand("results/trimmomatic/{pool}.trimmomatic.txt", pool=POOLS),
        config=workflow.source_path("../resources/multiqc_config.yaml"),
    output:
        report="results/multiqc/read_qc_report.html",
    log:
        "logs/multiqc/read_qc.log",
    benchmark:
        "benchmarks/multiqc/read_qc.tsv",
    params:
        extra="--verbose",
    message:
        """--- Generating read QC MultiQC report."""
    wrapper:
        "v8.1.1/bio/multiqc"
