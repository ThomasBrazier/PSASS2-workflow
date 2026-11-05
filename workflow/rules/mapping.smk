# index a haplotype reference with miniBWA
# -----------------------------------------------------
rule minibwa_index:
    """Build the miniBWA index of a haplotype reference."""
    input:
        fasta=get_haplotype_fasta,
    output:
        multiext("results/minibwa_index/{hap}", ".l2b", ".mbw"),
    log:
        "logs/minibwa_index/{hap}.log",
    benchmark:
        "benchmarks/minibwa_index/{hap}.tsv",
    conda:
        "../envs/minibwa.yaml"
    threads: 8
    params:
        prefix=lambda wildcards, output: output[0].removesuffix(".l2b"),
    message:
        """--- Indexing {wildcards.hap} with miniBWA."""
    shell:
        """
        minibwa index -t {threads} \
            {input.fasta} \
            {params.prefix} >{log} 2>&1
        """


# map a paired-end pool on a haplotype, then sort, mark duplicates and index
# -----------------------------------------------------
rule minibwa_map:
    """Map the trimmed reads of a pool on a haplotype, then sort by coordinate and mark duplicates. Duplicates are flagged and kept in the BAM file."""
    input:
        r1=rules.trimmomatic.output.r1,
        r2=rules.trimmomatic.output.r2,
        index=rules.minibwa_index.output,
    output:
        bam="results/mapping/{pool}.{hap}.bam",
        csi="results/mapping/{pool}.{hap}.bam.csi",
        markdup_stats="results/mapping/{pool}.{hap}.markdup_stats.txt",
    log:
        "logs/minibwa_map/{pool}.{hap}.log",
    benchmark:
        "benchmarks/minibwa_map/{pool}.{hap}.tsv",
    conda:
        "../envs/minibwa.yaml"
    threads: 16
    params:
        prefix=lambda wildcards, input: input.index[0].removesuffix(".l2b"),
        read_group=lambda wildcards: rf"@RG\tID:{wildcards.pool}\tSM:{wildcards.pool}",
        # samtools -@ counts threads in addition to its main one, used by
        # both samtools sort and samtools markdup
        samtools_threads=lambda wildcards, threads: threads // 8,
        # the rest after the main threads of fixmate, sort and markdup
        map_threads=lambda wildcards, threads: max(1, threads - 3 - 2 * (threads // 8)),
    message:
        """--- Mapping {wildcards.pool} pool on {wildcards.hap} with miniBWA and marking duplicates."""
    shell:
        "(minibwa map"
        " -t {params.map_threads}"
        " -R '{params.read_group}'"
        " {params.prefix}"
        " {input.r1}"
        " {input.r2}"
        " | samtools fixmate -m -u - -"
        " | samtools sort -@ {params.samtools_threads} -u -"
        " | samtools markdup"
        " -@ {params.samtools_threads}"
        " -f {output.markdup_stats}"
        " -O bam"
        " --write-index"
        " - {output.bam}##idx##{output.csi}"
        ") 2> {log}"
