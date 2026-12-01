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
        pool_specific_indels=OUTDIR + "/psass2/{hap}/pool_specific_indels.tsv",
        fst_sites=OUTDIR + "/psass2/{hap}/fst_sites.tsv",
        summary=OUTDIR + "/psass2/{hap}/summary.json",
        sex_sites=(
            OUTDIR + "/psass2/{hap}/sex_model_sites.tsv"
            if config["psass2"]["sex_model"] != "off"
            else []
        ),
        qc_report=OUTDIR + "/psass2/{hap}/qc_report.txt",
        figures=directory(OUTDIR + "/psass2/{hap}/figure") if PSASS2_PLOT else [],
        dashboard=OUTDIR + "/psass2/{hap}/dashboard.html" if PSASS2_PLOT else [],
        dashboard_files=(
            OUTDIR + "/psass2/{hap}/dashboard_files.json" if PSASS2_PLOT else []
        ),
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
        indel_size_weight=lookup(within=config, dpath="psass2/indel_size_weight"),
        sfs_samples=lookup(within=config, dpath="psass2/sfs_samples"),
        sequencing_error=lookup(within=config, dpath="psass2/sequencing_error"),
        sex_model=lookup(within=config, dpath="psass2/sex_model"),
        sex_likelihood=lookup(within=config, dpath="psass2/sex_likelihood"),
        overdispersion=lookup(within=config, dpath="psass2/overdispersion"),
        min_minor_reads=lookup(within=config, dpath="psass2/min_minor_reads"),
        min_model_sites=lookup(within=config, dpath="psass2/min_model_sites"),
        posterior_threshold=lookup(within=config, dpath="psass2/posterior_threshold"),
        bootstrap=lookup(within=config, dpath="psass2/bootstrap"),
        # PSASS2 asks for the thresholds the variants were called with
        min_alternate_count=lookup(
            within=config, dpath="freebayes/min_alternate_count"
        ),
        min_alternate_fraction=lookup(
            within=config, dpath="freebayes/min_alternate_fraction"
        ),
        # options without a value unless the config gives one
        optional=" ".join(
            f"--{key.replace('_', '-')} {config['psass2'][key]}"
            for key in ("pool_size_female", "pool_size_male", "sex_min_block")
            if config["psass2"][key] is not None
        ),
        flags=" ".join(
            flag
            for flag, enabled in {
                "--biallelic-snps": config["psass2"]["biallelic_snps"],
                "--estimate-error": config["psass2"]["estimate_error"],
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
            --indel-size-weight {params.indel_size_weight} \
            --sfs-samples {params.sfs_samples} \
            --sequencing-error {params.sequencing_error} \
            --sex-model {params.sex_model} \
            --sex-likelihood {params.sex_likelihood} \
            --overdispersion {params.overdispersion} \
            --min-minor-reads {params.min_minor_reads} \
            --min-model-sites {params.min_model_sites} \
            --posterior-threshold {params.posterior_threshold} \
            --bootstrap {params.bootstrap} \
            --min-alternate-count {params.min_alternate_count} \
            --min-alternate-fraction {params.min_alternate_fraction} \
            --threads {threads} \
            {params.optional} {params.flags} \
            -o {params.outdir} >{log} 2>&1
        """


rule psass2_hypotheses:
    """Compare the segregation hypotheses (Z, W and X) between the PSASS2 results of the two haplotypes. No sex system is called."""
    input:
        summaries=expand(rules.psass2.output.summary, hap=["hap1", "hap2"]),
        windows=expand(rules.psass2.output.windows, hap=["hap1", "hap2"]),
        snps=expand(rules.psass2.output.pool_specific_snps, hap=["hap1", "hap2"]),
    output:
        by_contig=OUTDIR + "/psass2/hypotheses/hypotheses_by_contig.tsv",
        windows=OUTDIR + "/psass2/hypotheses/hypothesis_windows.tsv",
        figure=OUTDIR + "/psass2/hypotheses/hypotheses.jpeg" if PSASS2_PLOT else [],
        figure_data=OUTDIR + "/psass2/hypotheses/hypotheses.rds" if PSASS2_PLOT else [],
    log:
        LOGDIR + "/psass2_hypotheses/hypotheses.log",
    benchmark:
        BENCHDIR + "/psass2_hypotheses/hypotheses.tsv",
    conda:
        "../envs/psass2.yaml"
    threads: 1
    params:
        hap1=lambda wildcards, input: os.path.dirname(input.summaries[0]),
        hap2=lambda wildcards, input: os.path.dirname(input.summaries[1]),
        outdir=lambda wildcards, output: os.path.dirname(output.by_contig),
        window_size=lookup(within=config, dpath="psass2/hypotheses/window_size"),
        step=lookup(within=config, dpath="psass2/hypotheses/step"),
        min_contig_length=lookup(
            within=config, dpath="psass2/hypotheses/min_contig_length"
        ),
        no_plot="" if PSASS2_PLOT else "--no-plot",
    message:
        """--- Comparing the segregation hypotheses of the two haplotypes."""
    shell:
        # the PSASS2 package installs its command as pypsass-hypotheses
        """
        pypsass-hypotheses \
            --hap1 {params.hap1} --hap2 {params.hap2} \
            --window-size {params.window_size} \
            --step {params.step} \
            --min-contig-length {params.min_contig_length} \
            {params.no_plot} \
            -o {params.outdir} >{log} 2>&1
        """
