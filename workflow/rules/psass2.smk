# PSASS2 reads allele counts from the VCF and depth from the BAM files. It
# gets the non-callable mask so that unreliable regions leave every statistic.
# The VCF must hold all variable sites, since callable bases without a site
# count as invariant in the diversity estimates.
rule psass2:
    """Search a haplotype for sex-linked regions with PSASS2, from the variants and the depth of both pools. Bases of the non-callable mask are excluded."""
    input:
        vcf=rules.freebayes_merge.output.vcf,
        csi=rules.freebayes_merge.output.csi,
        female_bam=OUTDIR + "/mapping/female.{hap}.bam",
        male_bam=OUTDIR + "/mapping/male.{hap}.bam",
        bam_csis=expand(OUTDIR + "/mapping/{pool}.{{hap}}.bam.csi", pool=POOLS),
        mask=rules.non_callable_mask.output.non_callable,
    output:
        windows=OUTDIR + "/psass2/{hap}/windows.tsv",
        pool_specific_snps=OUTDIR + "/psass2/{hap}/pool_specific_snps.tsv",
        fst_sites=OUTDIR + "/psass2/{hap}/fst_sites.tsv",
        qc_report=OUTDIR + "/psass2/{hap}/qc_report.txt",
        figures=directory(OUTDIR + "/psass2/{hap}/figure") if PSASS2_PLOT else [],
        dashboard=OUTDIR + "/psass2/{hap}/dashboard.html" if PSASS2_PLOT else [],
    log:
        LOGDIR + "/psass2/{hap}.log",
    benchmark:
        BENCHDIR + "/psass2/{hap}.tsv",
    conda:
        "../envs/psass2.yaml"
    threads: 1
    params:
        outdir=lambda wildcards, output: os.path.dirname(output.windows),
        window_size=lookup(within=config, dpath="psass2/window_size"),
        output_resolution=lookup(within=config, dpath="psass2/output_resolution"),
        min_depth=lookup(within=config, dpath="psass2/min_depth"),
        min_fst=lookup(within=config, dpath="psass2/min_fst"),
        freq_het=lookup(within=config, dpath="psass2/freq_het"),
        range_het=lookup(within=config, dpath="psass2/range_het"),
        freq_hom=lookup(within=config, dpath="psass2/freq_hom"),
        range_hom=lookup(within=config, dpath="psass2/range_hom"),
        min_map_quality=lookup(within=config, dpath="psass2/min_map_quality"),
        figure_contigs=lookup(within=config, dpath="psass2/figure_contigs"),
        flags=" ".join(
            flag
            for flag, enabled in {
                "--biallelic-snps": config["psass2"]["strict_biallelic"],
                "--no-plot": not PSASS2_PLOT,
            }.items()
            if enabled
        ),
    message:
        """--- Searching {wildcards.hap} for sex-linked regions with PSASS2."""
    shell:
        # the PSASS2 package installs its command as pypsass
        """
        pypsass \
            --vcf {input.vcf} \
            --female-sample female --male-sample male \
            --female-bam {input.female_bam} --male-bam {input.male_bam} \
            --mask {input.mask} \
            --window-size {params.window_size} \
            --output-resolution {params.output_resolution} \
            --min-depth {params.min_depth} \
            --min-fst {params.min_fst} \
            --freq-het {params.freq_het} --range-het {params.range_het} \
            --freq-hom {params.freq_hom} --range-hom {params.range_hom} \
            --min-map-quality {params.min_map_quality} \
            --figure-contigs {params.figure_contigs} \
            {params.flags} \
            -o {params.outdir} >{log} 2>&1
        """
