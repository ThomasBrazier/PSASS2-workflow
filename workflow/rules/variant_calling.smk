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


# call variants of both pools jointly on one contig, as allele observation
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
        min_alternate_fraction=lookup(
            within=config, dpath="freebayes/min_alternate_fraction"
        ),
        min_alternate_count=lookup(
            within=config, dpath="freebayes/min_alternate_count"
        ),
        min_base_quality=lookup(within=config, dpath="freebayes/min_base_quality"),
        min_mapq=lookup(within=config, dpath="mapping_qc/min_mapq"),
        use_best_n_alleles=lookup(within=config, dpath="freebayes/use_best_n_alleles"),
        skip_coverage=lookup(within=config, dpath="freebayes/skip_coverage"),
    message:
        """--- Calling variants on contig {wildcards.contig} of {wildcards.hap} with freebayes."""
    shell:
        """
        freebayes -f {input.fasta} \
            -r {params.region:q} \
            --pooled-continuous \
            --min-alternate-fraction {params.min_alternate_fraction} \
            --min-alternate-count {params.min_alternate_count} \
            --min-base-quality {params.min_base_quality} \
            --min-mapping-quality {params.min_mapq} \
            --use-best-n-alleles {params.use_best_n_alleles} \
            --skip-coverage {params.skip_coverage} \
            {input.bams} >{output.vcf:q} 2>{log:q}
        """


# merge the contigs of a haplotype in reference order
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
    threads: 4
    params:
        # bcftools --threads counts threads in addition to its main one
        extra_threads=lambda wildcards, threads: threads - 1,
    message:
        """--- Merging the variants of {wildcards.hap}."""
    shell:
        # the list comes from the genome file because the paths of all contigs
        # of a fragmented assembly can exceed the length limit of a shell command;
        # the index is a separate step because the one from bcftools concat
        # --write-index finds no records in region queries
        """
        (
            awk -v dir=results/variant_calling/contigs/{wildcards.hap}/ \
                'BEGIN {{FS = "\\t"}} {{print dir $1 ".vcf"}}' \
                {input.genome} >{output.vcf_list}
            bcftools concat --file-list {output.vcf_list} \
                --threads {params.extra_threads} \
                -O z -o {output.vcf}
            bcftools index --csi --threads {params.extra_threads} \
                -o {output.csi} {output.vcf}
        ) 2>{log}
        """
