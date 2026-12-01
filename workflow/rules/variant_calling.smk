checkpoint freebayes_chunks:
    """Split a haplotype into BED files to call separately. Contigs of at least group_contigs_below bases each get a chunk, and shorter contigs share chunk 000000."""
    input:
        genome=rules.genome_file.output.genome,
    output:
        chunks=directory(OUTDIR + "/variant_calling/chunks/{hap}"),
    log:
        LOGDIR + "/freebayes_chunks/{hap}.log",
    benchmark:
        BENCHDIR + "/freebayes_chunks/{hap}.tsv",
    conda:
        "../envs/bedtools.yaml"
    threads: 1
    params:
        group_below=lookup(within=config, dpath="freebayes/group_contigs_below"),
    message:
        """--- Splitting {wildcards.hap} into chunks for freebayes."""
    shell:
        """
        (
            mkdir -p {output.chunks}
            awk -v below={params.group_below} -v dir={output.chunks} \
                'BEGIN {{FS = OFS = "\\t"}}
                $2 < below {{print $1, 0, $2 > sprintf("%s/000000.bed", dir)}}
                $2 >= below {{
                    file = sprintf("%s/%06d.bed", dir, ++chunk)
                    print $1, 0, $2 > file
                    close(file)
                }}' \
                {input.genome}
        ) 2>{log}
        """


rule freebayes:
    """Call variants of both pools jointly on one chunk with freebayes, in pooled-continuous mode. Nearby variants are not merged into complex records. Reports allele observation counts per pool rather than genotypes, and emits a gVCF with reference blocks between variant sites."""
    input:
        fasta=rules.uncompressed_reference.output.fasta,
        fai=rules.uncompressed_reference.output.fai,
        bed=OUTDIR + "/variant_calling/chunks/{hap}/{chunk}.bed",
        bams=expand(OUTDIR + "/mapping/{pool}.{{hap}}.bam", pool=POOLS),
        csis=expand(OUTDIR + "/mapping/{pool}.{{hap}}.bam.csi", pool=POOLS),
    output:
        vcf=temp(OUTDIR + "/variant_calling/chunk_vcfs/{hap}/{chunk}.vcf"),
    log:
        LOGDIR + "/freebayes/{hap}/{chunk}.log",
    benchmark:
        BENCHDIR + "/freebayes/{hap}/{chunk}.tsv",
    conda:
        "../envs/freebayes.yaml"
    threads: 1
    params:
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
        haplotype_length=lookup(within=config, dpath="freebayes/haplotype_length"),
        no_mnps=lambda wildcards: (
            "--no-mnps" if lookup(within=config, dpath="freebayes/no_mnps") else ""
        ),
    message:
        """--- Calling variants on chunk {wildcards.chunk} of {wildcards.hap} with freebayes."""
    shell:
        """
        freebayes -f {input.fasta} \
            -t {input.bed} \
            --pooled-continuous \
            --min-alternate-fraction {params.min_alternate_fraction} \
            --min-alternate-count {params.min_alternate_count} \
            --min-base-quality {params.min_base_quality} \
            --min-mapping-quality {params.min_mapq} \
            --use-best-n-alleles {params.use_best_n_alleles} \
            --skip-coverage {params.skip_coverage} \
            --haplotype-length {params.haplotype_length} \
            {params.no_mnps} \
            {input.bams} >{output.vcf} 2>{log}
        """


# merge the chunks of a haplotype, sorting because short contigs can sit
# between long ones in the reference
rule freebayes_merge:
    """Concatenate the chunk VCF files of a haplotype into one sorted, compressed and indexed VCF file."""
    input:
        vcfs=get_chunk_vcfs,
        chunks=rules.freebayes_chunks.output.chunks,
    output:
        vcf=OUTDIR + "/variant_calling/{hap}.vcf.gz",
        csi=OUTDIR + "/variant_calling/{hap}.vcf.gz.csi",
        vcf_list=temp(OUTDIR + "/variant_calling/chunk_vcfs/{hap}.list"),
    log:
        LOGDIR + "/freebayes_merge/{hap}.log",
    benchmark:
        BENCHDIR + "/freebayes_merge/{hap}.tsv",
    conda:
        "../envs/bcftools.yaml"
    threads: 2
    params:
        # bcftools --threads counts threads in addition to its main one
        extra_threads=lambda wildcards, threads: threads - 1,
        chunk_dir=OUTDIR + "/variant_calling/chunk_vcfs/{hap}",
    message:
        """--- Merging the variants of {wildcards.hap}."""
    shell:
        # the list comes from the chunks directory because the paths of all
        # chunks can exceed the length limit of a shell command; the index is a
        # separate step because the one from bcftools --write-index finds no
        # records in region queries
        """
        (
            ls {input.chunks} \
                | sed -e 's#[.]bed$#.vcf#' -e 's#^#{params.chunk_dir}/#' \
                >{output.vcf_list}
            bcftools concat --file-list {output.vcf_list} -O u \
                | bcftools sort -T {resources.tmpdir}/bcftools.XXXXXX -O z -o {output.vcf}
            bcftools index --csi --threads {params.extra_threads} \
                -o {output.csi} {output.vcf}
        ) 2>{log}
        """
