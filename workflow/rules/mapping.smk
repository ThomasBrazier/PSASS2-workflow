# index a haplotype reference with miniBWA
# -----------------------------------------------------
rule minibwa_index:
    input:
        fasta=get_haplotype_fasta,
    output:
        multiext("results/minibwa_index/{hap}", ".l2b", ".mbw"),
    log:
        "logs/minibwa_index/{hap}.log",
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
            {params.prefix} > {log} 2>&1
        """


# map a paired-end pool on a haplotype, then sort and index the alignments
# -----------------------------------------------------
rule minibwa_map:
    input:
        unpack(get_fastq),
        index=rules.minibwa_index.output,
    output:
        bam="results/mapping/{pool}.{hap}.bam",
        csi="results/mapping/{pool}.{hap}.bam.csi",
    log:
        "logs/minibwa_map/{pool}.{hap}.log",
    conda:
        "../envs/minibwa.yaml"
    threads: 16
    params:
        prefix=lambda wildcards, input: input.index[0].removesuffix(".l2b"),
        read_group=lambda wildcards: rf"@RG\tID:{wildcards.pool}\tSM:{wildcards.pool}",
        # samtools -@ counts threads in addition to its main one
        map_threads=lambda wildcards, threads: max(1, threads - threads // 4),
        sort_threads=lambda wildcards, threads: threads // 4,
    message:
        """--- Mapping {wildcards.pool} pool on {wildcards.hap} with miniBWA."""
    shell:
        """
        (minibwa map \
         -t {params.map_threads} \
         -R '{params.read_group}' \
         {params.prefix} \
         {input.r1} \
         {input.r2} \
         | samtools sort \
         -@ {params.sort_threads} \
         -O bam \
         --write-index \
         -o {output.bam}##idx##{output.csi} \
         -) 2> {log}
        """
