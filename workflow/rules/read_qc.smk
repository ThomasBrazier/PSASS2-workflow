# remove adapters from a paired-end pool
# -----------------------------------------------------
rule trimmomatic:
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


# check read quality before and after trimming
# -----------------------------------------------------
rule fastqc:
    input:
        fastq=get_qc_fastq,
    output:
        html="results/fastqc/{stage}/{pool}_{read}_fastqc.html",
        zip="results/fastqc/{stage}/{pool}_{read}_fastqc.zip",
    log:
        "logs/fastqc/{stage}/{pool}_{read}.log",
    threads: 1
    params:
        extra="--quiet",
    message:
        """--- Checking {wildcards.stage} {wildcards.pool} {wildcards.read} reads with FastQC."""
    wrapper:
        "v7.6.0/bio/fastqc"


# collect read QC results in one report, available before any mapping
# -----------------------------------------------------
rule multiqc_read_qc:
    input:
        fastqc=expand(
            "results/fastqc/{stage}/{pool}_{read}_fastqc.zip",
            stage=STAGES,
            pool=POOLS,
            read=READS,
        ),
        trimmomatic=expand("results/trimmomatic/{pool}.trimmomatic.txt", pool=POOLS),
        config=workflow.source_path("../resources/multiqc_config.yaml"),
    output:
        report="results/multiqc/read_qc_report.html",
    log:
        "logs/multiqc/read_qc.log",
    params:
        extra="--verbose",
    message:
        """--- Generating read QC MultiQC report."""
    wrapper:
        "v8.1.1/bio/multiqc"
