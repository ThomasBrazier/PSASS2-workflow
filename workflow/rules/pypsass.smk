# pyPSASS reads allele counts from the VCF and depth from the BAM files. It
# gets the non-callable mask so that unreliable regions leave every statistic.
# The VCF must hold all variable sites, since callable bases without a site
# count as invariant in the diversity estimates.
rule pypsass:
    """Search a haplotype for sex-linked regions with pyPSASS, from the variants and the depth of both pools. Bases of the non-callable mask are excluded."""
    input:
        vcf=rules.freebayes_merge.output.vcf,
        csi=rules.freebayes_merge.output.csi,
        female_bam=OUTDIR + "/mapping/female.{hap}.bam",
        male_bam=OUTDIR + "/mapping/male.{hap}.bam",
        bam_csis=expand(OUTDIR + "/mapping/{pool}.{{hap}}.bam.csi", pool=POOLS),
        mask=rules.non_callable_mask.output.non_callable,
    output:
        windows=OUTDIR + "/pypsass/{hap}/windows.tsv",
        pool_specific_snps=OUTDIR + "/pypsass/{hap}/pool_specific_snps.tsv",
        fst_sites=OUTDIR + "/pypsass/{hap}/fst_sites.tsv",
        qc_report=OUTDIR + "/pypsass/{hap}/qc_report.txt",
        figures=directory(OUTDIR + "/pypsass/{hap}/figure") if PYPSASS_PLOT else [],
        dashboard=OUTDIR + "/pypsass/{hap}/dashboard.html" if PYPSASS_PLOT else [],
    log:
        LOGDIR + "/pypsass/{hap}.log",
    benchmark:
        BENCHDIR + "/pypsass/{hap}.tsv",
    conda:
        "../envs/pypsass.yaml"
    threads: 1
    params:
        outdir=lambda wildcards, output: os.path.dirname(output.windows),
        window_size=lookup(within=config, dpath="pypsass/window_size"),
        output_resolution=lookup(within=config, dpath="pypsass/output_resolution"),
        min_depth=lookup(within=config, dpath="pypsass/min_depth"),
        min_fst=lookup(within=config, dpath="pypsass/min_fst"),
        freq_het=lookup(within=config, dpath="pypsass/freq_het"),
        range_het=lookup(within=config, dpath="pypsass/range_het"),
        freq_hom=lookup(within=config, dpath="pypsass/freq_hom"),
        range_hom=lookup(within=config, dpath="pypsass/range_hom"),
        min_map_quality=lookup(within=config, dpath="pypsass/min_map_quality"),
        figure_contigs=lookup(within=config, dpath="pypsass/figure_contigs"),
        flags=" ".join(
            flag
            for flag, enabled in {
                "--biallelic-snps": config["pypsass"]["strict_biallelic"],
                "--no-plot": not PYPSASS_PLOT,
            }.items()
            if enabled
        ),
    message:
        """--- Searching {wildcards.hap} for sex-linked regions with pyPSASS."""
    shell:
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
