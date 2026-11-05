# copy a haplotype reference for the tools that can't read a compressed FASTA:
# GenMap rejects it, and freebayes also writes a missing .fai next to its input
# -----------------------------------------------------
rule uncompressed_reference:
    """Write a temporary uncompressed and indexed copy of a haplotype reference, used by GenMap and freebayes."""
    input:
        fasta=get_haplotype_fasta,
    output:
        fasta=temp("results/reference/{hap}.fa"),
        fai=temp("results/reference/{hap}.fa.fai"),
    log:
        "logs/uncompressed_reference/{hap}.log",
    benchmark:
        "benchmarks/uncompressed_reference/{hap}.tsv",
    conda:
        "../envs/samtools.yaml"
    threads: 1
    message:
        """--- Writing an uncompressed copy of the {wildcards.hap} reference."""
    shell:
        """
        (
            gzip -cdf {input.fasta} >{output.fasta}
            samtools faidx {output.fasta}
        ) 2>{log}
        """


# classify depth along the genome, with the same reads as the depth report
# -----------------------------------------------------
rule mosdepth_quantize:
    """Classify each base of a haplotype as no, low, callable or high coverage in a pool. High coverage starts at max_depth_factor times the mean depth of the pool."""
    input:
        bam=rules.minibwa_map.output.bam,
        csi=rules.minibwa_map.output.csi,
        summary=rules.mosdepth.output.summary,
    output:
        quantized="results/callability/quantized/{pool}.{hap}.quantized.bed.gz",
        quantized_csi="results/callability/quantized/{pool}.{hap}.quantized.bed.gz.csi",
        summary=temp("results/callability/quantized/{pool}.{hap}.mosdepth.summary.txt"),
        distribution=temp(
            "results/callability/quantized/{pool}.{hap}.mosdepth.global.dist.txt"
        ),
    log:
        "logs/mosdepth_quantize/{pool}.{hap}.log",
    benchmark:
        "benchmarks/mosdepth_quantize/{pool}.{hap}.tsv",
    conda:
        "../envs/mosdepth.yaml"
    # mosdepth documents no benefit above 4 decompression threads
    threads: 4
    params:
        # mosdepth -t counts threads in addition to its main one
        extra_threads=lambda wildcards, threads: threads - 1,
        min_mapq=lookup(within=config, dpath="mapping_qc/min_mapq"),
        min_depth=lookup(within=config, dpath="callability/min_depth"),
        max_depth_factor=lookup(within=config, dpath="callability/max_depth_factor"),
        prefix=lambda wildcards, output: output.quantized.removesuffix(
            ".quantized.bed.gz"
        ),
    message:
        """--- Classifying depth of {wildcards.pool} pool on {wildcards.hap}."""
    shell:
        """
        (
            upper=$(awk -F'\\t' '$1 == "total" {{printf "%.0f", $4 * {params.max_depth_factor}}}' {input.summary})
            if [ "$upper" -le {params.min_depth} ]; then
                echo "{wildcards.pool} on {wildcards.hap}: the maximum depth ($upper) is not above callability/min_depth ({params.min_depth})" >&2
                exit 1
            fi

            export MOSDEPTH_Q0=NO_COVERAGE
            export MOSDEPTH_Q1=LOW_COVERAGE
            export MOSDEPTH_Q2=CALLABLE
            export MOSDEPTH_Q3=HIGH_COVERAGE
            mosdepth -t {params.extra_threads} -n -Q {params.min_mapq} \
                --quantize 0:1:{params.min_depth}:$upper: \
                {params.prefix} \
                {input.bam}
        ) >{log} 2>&1
        """


# index a haplotype reference with GenMap
# -----------------------------------------------------
rule genmap_index:
    """Build the GenMap index of a haplotype reference."""
    input:
        fasta=rules.uncompressed_reference.output.fasta,
    output:
        index=directory("results/genmap_index/{hap}"),
    log:
        "logs/genmap_index/{hap}.log",
    benchmark:
        "benchmarks/genmap_index/{hap}.tsv",
    conda:
        "../envs/genmap.yaml"
    threads: 1
    params:
        # genmap index refuses a directory that already exists
        index=lambda wildcards, output: f"{output.index}/index",
    message:
        """--- Indexing {wildcards.hap} with GenMap."""
    shell:
        """
        (
            mkdir -p {output.index}
            genmap index -F {input.fasta} -I {params.index}
        ) >{log} 2>&1
        """


# compute the mappability of each k-mer of a haplotype
# -----------------------------------------------------
rule genmap_map:
    """Compute the mappability of each k-mer of a haplotype as a temporary bedGraph file."""
    input:
        index=rules.genmap_index.output.index,
    output:
        bedgraph=temp("results/mappability/{hap}.bedgraph"),
    log:
        "logs/genmap_map/{hap}.log",
    benchmark:
        "benchmarks/genmap_map/{hap}.tsv",
    conda:
        "../envs/genmap.yaml"
    threads: 8
    params:
        k=lookup(within=config, dpath="mappability/k"),
        max_errors=lookup(within=config, dpath="mappability/max_errors"),
        # genmap map adds the .bedgraph extension
        prefix=lambda wildcards, output: output.bedgraph.removesuffix(".bedgraph"),
    message:
        """--- Computing mappability of {wildcards.hap} with GenMap."""
    shell:
        """
        genmap map -K {params.k} -E {params.max_errors} \
            -I {input.index}/index \
            -O {params.prefix} \
            -bg -T {threads} >{log} 2>&1
        """


# keep the mappable regions of a haplotype
# -----------------------------------------------------
rule mappable_bed:
    """Keep the regions of a haplotype that reach the minimum mappability. Regions separated by at most the merge distance are joined."""
    input:
        bedgraph=rules.genmap_map.output.bedgraph,
    output:
        mappable="results/mappability/{hap}.mappable.bed",
    log:
        "logs/mappable_bed/{hap}.log",
    benchmark:
        "benchmarks/mappable_bed/{hap}.tsv",
    conda:
        "../envs/bedtools.yaml"
    threads: 1
    params:
        min=lookup(within=config, dpath="mappability/min"),
        merge=lookup(within=config, dpath="mappability/merge"),
    message:
        """--- Selecting mappable regions of {wildcards.hap}."""
    shell:
        """
        (awk 'BEGIN {{FS = OFS = "\\t"}} $4 >= {params.min} {{print $1, $2, $3}}' {input.bedgraph} \
            | bedtools sort -i stdin \
            | bedtools merge -d {params.merge} -i stdin >{output.mappable}) 2>{log}
        """


# list the contigs of a haplotype and their lengths
# -----------------------------------------------------
rule genome_file:
    """List the contigs of a haplotype and their lengths."""
    input:
        fasta=get_haplotype_fasta,
    output:
        genome="results/callability/{hap}.genome",
        fai=temp("results/callability/{hap}.fai"),
    log:
        "logs/genome_file/{hap}.log",
    benchmark:
        "benchmarks/genome_file/{hap}.tsv",
    conda:
        "../envs/samtools.yaml"
    threads: 1
    message:
        """--- Listing contig lengths of {wildcards.hap}."""
    shell:
        """
        (
            samtools faidx --fai-idx {output.fai} {input.fasta}
            cut -f1,2 {output.fai} >{output.genome}
        ) 2>{log}
        """


# mask what is not callable, keeping regions covered in a single pool because
# sex-specific sequence has almost no reads in the other pool
# -----------------------------------------------------
rule non_callable_mask:
    """Write the callable regions of a haplotype and their complement, the non-callable mask. A callable base is mappable, reaches min_depth in at least one pool, and is not at high coverage in either pool."""
    input:
        quantized=expand(
            "results/callability/quantized/{pool}.{{hap}}.quantized.bed.gz",
            pool=POOLS,
        ),
        mappable=rules.mappable_bed.output.mappable,
        genome=rules.genome_file.output.genome,
    output:
        callable="results/callability/{hap}.callable.bed",
        non_callable="results/callability/{hap}.non_callable.bed",
        callable_any=temp("results/callability/{hap}.callable_any.bed"),
        high_any=temp("results/callability/{hap}.high_any.bed"),
    log:
        "logs/non_callable_mask/{hap}.log",
    benchmark:
        "benchmarks/non_callable_mask/{hap}.tsv",
    conda:
        "../envs/bedtools.yaml"
    threads: 1
    message:
        """--- Building the non-callable mask of {wildcards.hap}."""
    shell:
        """
        (
            gzip -dc {input.quantized} \
                | awk 'BEGIN {{FS = OFS = "\\t"}} $4 == "CALLABLE" {{print $1, $2, $3}}' \
                | bedtools sort -g {input.genome} -i stdin \
                | bedtools merge -i stdin >{output.callable_any}

            gzip -dc {input.quantized} \
                | awk 'BEGIN {{FS = OFS = "\\t"}} $4 == "HIGH_COVERAGE" {{print $1, $2, $3}}' \
                | bedtools sort -g {input.genome} -i stdin \
                | bedtools merge -i stdin >{output.high_any}

            bedtools subtract -a {output.callable_any} -b {output.high_any} \
                | bedtools intersect -a stdin -b {input.mappable} \
                | bedtools sort -g {input.genome} -i stdin \
                | bedtools merge -i stdin >{output.callable}

            if [ ! -s {output.callable} ]; then
                echo "{wildcards.hap}: no callable region, check the callability and mappability settings" >&2
                exit 1
            fi

            bedtools complement -i {output.callable} -g {input.genome} >{output.non_callable}
        ) 2>{log}
        """
