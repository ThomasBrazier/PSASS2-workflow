# copy a haplotype reference for freebayes, which reads neither gzip nor bgzip
# and writes a missing .fai next to its input
# -----------------------------------------------------
rule freebayes_reference:
    input:
        fasta=get_haplotype_fasta,
    output:
        fasta=temp("results/variant_calling/reference/{hap}.fa"),
        fai=temp("results/variant_calling/reference/{hap}.fa.fai"),
    log:
        "logs/freebayes_reference/{hap}.log",
    conda:
        "../envs/samtools.yaml"
    threads: 1
    message:
        """--- Preparing the reference of {wildcards.hap} for freebayes."""
    shell:
        """
        (
            gzip -cdf {input.fasta} >{output.fasta}
            samtools faidx {output.fasta}
        ) 2>{log}
        """


# call variants of both pools jointly on one large contig, as allele observation
# counts per pool instead of genotypes
# -----------------------------------------------------
rule freebayes:
    input:
        fasta=rules.freebayes_reference.output.fasta,
        fai=rules.freebayes_reference.output.fai,
        bams=expand("results/mapping/{pool}.{{hap}}.bam", pool=POOLS),
        csis=expand("results/mapping/{pool}.{{hap}}.bam.csi", pool=POOLS),
    output:
        vcf=temp("results/variant_calling/contigs/{hap}/{contig}.vcf"),
    log:
        "logs/freebayes/{hap}/{contig}.log",
    conda:
        "../envs/freebayes.yaml"
    threads: 1
    params:
        # freebayes splits a region at its last colon, so the explicit range
        # keeps contig names that contain a colon in one piece
        region=lambda wildcards: f"{wildcards.contig}:0-",
        options=get_freebayes_options,
    message:
        """--- Calling variants on contig {wildcards.contig} of {wildcards.hap} with freebayes."""
    shell:
        """
        freebayes -f {input.fasta} \
            -r {params.region:q} \
            {params.options} \
            {input.bams} >{output.vcf:q} 2>{log:q}
        """


# call variants on all small contigs of a haplotype in a single job, so that
# a fragmented assembly doesn't need one cluster job per contig
# -----------------------------------------------------
rule freebayes_unplaced:
    input:
        fasta=rules.freebayes_reference.output.fasta,
        fai=rules.freebayes_reference.output.fai,
        genome=rules.genome_file.output.genome,
        bams=expand("results/mapping/{pool}.{{hap}}.bam", pool=POOLS),
        csis=expand("results/mapping/{pool}.{{hap}}.bam.csi", pool=POOLS),
    output:
        vcf=temp("results/variant_calling/contigs/{hap}.unplaced.vcf"),
        bed=temp("results/variant_calling/contigs/{hap}.unplaced.bed"),
    log:
        "logs/freebayes/{hap}.unplaced.log",
    conda:
        "../envs/freebayes.yaml"
    threads: 1
    params:
        group_below=lookup(within=config, dpath="freebayes/group_contigs_below"),
        options=get_freebayes_options,
    message:
        """--- Calling variants on the small contigs of {wildcards.hap} with freebayes."""
    shell:
        """
        (
            awk -v below={params.group_below} \
                'BEGIN {{FS = OFS = "\\t"}} $2 < below {{print $1, 0, $2}}' \
                {input.genome} >{output.bed}
            freebayes -f {input.fasta} \
                -t {output.bed} \
                {params.options} \
                {input.bams} >{output.vcf}
        ) 2>{log}
        """


# merge the variants of a haplotype, sorting because small contigs can sit
# between large ones in the reference
# -----------------------------------------------------
rule freebayes_merge:
    input:
        vcfs=get_contig_vcfs,
        genome=rules.genome_file.output.genome,
    output:
        vcf="results/variant_calling/{hap}.vcf.gz",
        csi="results/variant_calling/{hap}.vcf.gz.csi",
        vcf_list=temp("results/variant_calling/contigs/{hap}.list"),
    log:
        "logs/freebayes_merge/{hap}.log",
    conda:
        "../envs/bcftools.yaml"
    threads: 2
    params:
        group_below=lookup(within=config, dpath="freebayes/group_contigs_below"),
        # bcftools --threads counts threads in addition to its main one
        extra_threads=lambda wildcards, threads: threads - 1,
    message:
        """--- Merging the variants of {wildcards.hap}."""
    shell:
        # the list comes from the genome file because the paths of all contigs
        # of a fragmented assembly can exceed the length limit of a shell command;
        # the index is a separate step because the one from bcftools --write-index
        # finds no records in region queries
        """
        (
            awk -v below={params.group_below} \
                -v dir=results/variant_calling/contigs/{wildcards.hap}/ \
                -v unplaced=results/variant_calling/contigs/{wildcards.hap}.unplaced.vcf \
                'BEGIN {{FS = "\\t"}}
                $2 >= below {{print dir $1 ".vcf"}}
                $2 < below {{grouped = 1}}
                END {{if (grouped) print unplaced}}' \
                {input.genome} >{output.vcf_list}
            bcftools concat --file-list {output.vcf_list} -O u \
                | bcftools sort -T {resources.tmpdir}/bcftools.XXXXXX -O z -o {output.vcf}
            bcftools index --csi --threads {params.extra_threads} \
                -o {output.csi} {output.vcf}
        ) 2>{log}
        """
