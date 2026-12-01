rule samtools_stats:
    """Report alignment metrics of a pool on a haplotype, counting all reads."""
    input:
        bam=rules.minibwa_map.output.bam,
    output:
        stats=OUTDIR + "/mapping_qc/samtools_stats/{pool}.{hap}.stats.txt",
    log:
        LOGDIR + "/samtools_stats/{pool}.{hap}.log",
    benchmark:
        BENCHDIR + "/samtools_stats/{pool}.{hap}.tsv",
    conda:
        "../envs/samtools.yaml"
    threads: 4
    params:
        # samtools -@ counts threads in addition to its main one
        extra_threads=lambda wildcards, threads: threads - 1,
    message:
        """--- Collecting alignment metrics of {wildcards.pool} pool on {wildcards.hap}."""
    shell:
        """
        samtools stats -@ {params.extra_threads} \
            {input.bam} >{output.stats} 2>{log}
        """


rule mosdepth:
    """Measure the depth of a pool on a haplotype, overall and in fixed windows. Only counts non-duplicate reads that reach min_mapq."""
    input:
        bam=rules.minibwa_map.output.bam,
        csi=rules.minibwa_map.output.csi,
    output:
        summary=OUTDIR + "/mapping_qc/mosdepth/{pool}.{hap}.mosdepth.summary.txt",
        distribution=OUTDIR + "/mapping_qc/mosdepth/{pool}.{hap}.mosdepth.global.dist.txt",
        region_distribution=OUTDIR + "/mapping_qc/mosdepth/{pool}.{hap}.mosdepth.region.dist.txt",
        regions=OUTDIR + "/mapping_qc/mosdepth/{pool}.{hap}.regions.bed.gz",
        regions_csi=OUTDIR + "/mapping_qc/mosdepth/{pool}.{hap}.regions.bed.gz.csi",
    log:
        LOGDIR + "/mosdepth/{pool}.{hap}.log",
    benchmark:
        BENCHDIR + "/mosdepth/{pool}.{hap}.tsv",
    conda:
        "../envs/mosdepth.yaml"
    # mosdepth documents no benefit above 4 decompression threads
    threads: 4
    params:
        # mosdepth -t counts threads in addition to its main one
        extra_threads=lambda wildcards, threads: threads - 1,
        min_mapq=lookup(within=config, dpath="mapping_qc/min_mapq"),
        window_size=lookup(within=config, dpath="mapping_qc/window_size"),
        prefix=lambda wildcards, output: output.summary.removesuffix(
            ".mosdepth.summary.txt"
        ),
    message:
        """--- Measuring depth of {wildcards.pool} pool on {wildcards.hap}."""
    shell:
        """
        mosdepth -t {params.extra_threads} -n -Q {params.min_mapq} \
            --by {params.window_size} \
            {params.prefix} \
            {input.bam} >{log} 2>&1
        """


rule multiqc:
    """Collect the read and mapping QC results in one report."""
    input:
        rules.multiqc_read_qc.input.fastqc,
        rules.multiqc_read_qc.input.trimmomatic,
        expand(
            OUTDIR + "/mapping_qc/samtools_stats/{pool}.{hap}.stats.txt",
            pool=POOLS,
            hap=HAPLOTYPES,
        ),
        expand(
            OUTDIR + "/mapping_qc/mosdepth/{pool}.{hap}.mosdepth.{metric}.txt",
            pool=POOLS,
            hap=HAPLOTYPES,
            metric=["summary", "global.dist"],
        ),
        config=rules.multiqc_read_qc.input.config,
    output:
        report=OUTDIR + "/multiqc/multiqc_report.html",
    log:
        LOGDIR + "/multiqc/multiqc.log",
    benchmark:
        BENCHDIR + "/multiqc/multiqc.tsv",
    params:
        extra="--verbose",
    message:
        """--- Generating MultiQC report."""
    wrapper:
        "v8.1.1/bio/multiqc"
