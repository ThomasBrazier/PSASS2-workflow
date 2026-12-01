## Workflow overview

This workflow maps paired-end short reads from a male and a female sequencing pool on two haplotype reference genomes.
The workflow is built using [snakemake](https://snakemake.readthedocs.io/en/stable/) and consists of the following steps:

1. Merge the lanes of each pool and remove adapters from the reads (`cat`, `Trimmomatic`)
2. Check read quality of each lane before trimming and of each pool after trimming (`FastQC`), and collect the results in a read QC report (`MultiQC`)
3. Index each haplotype reference (`minibwa index`)
4. Map the trimmed reads of each pool on each haplotype (`minibwa map`), then sort, mark duplicates and index the alignments (`samtools fixmate`, `sort`, `markdup`)
5. Report alignment metrics (`samtools stats`) and depth (`mosdepth`), and collect all read and mapping QC results in one report (`MultiQC`)
6. Map depth along each haplotype in fixed windows (`mosdepth`)
7. Build a mask of the non-callable regions of each haplotype from the depth of both pools (`mosdepth --quantize`) and mappability (`GenMap`, `bedtools`)
8. Call variants of both pools jointly on each haplotype, one chunk at a time (`freebayes --pooled-continuous`), then merge the chunks (`bcftools`)
9. Search each haplotype for sex-linked regions from the variants and the depth of both pools (`PSASS2`)
10. With two haplotypes, compare the segregation hypotheses (Z, W and X) between them (`pypsass-hypotheses`, part of PSASS2)

## Running the workflow

### Input data

The sample sheet linked in `config/config.yaml` (default: `config/samples.tsv`) is a tab-separated table with one row per sequencing lane of a pool:

| pool   | lane | fastq_R1                     | fastq_R2                     | hap1_fasta   | hap2_fasta   |
| ------ | ---- | ---------------------------- | ---------------------------- | ------------ | ------------ |
| male   | L001 | path/male_L001_R1.fastq.gz   | path/male_L001_R2.fastq.gz   | path/hap1.fa | path/hap2.fa |
| male   | L002 | path/male_L002_R1.fastq.gz   | path/male_L002_R2.fastq.gz   | path/hap1.fa | path/hap2.fa |
| female | L001 | path/female_L001_R1.fastq.gz | path/female_L001_R2.fastq.gz | path/hap1.fa | path/hap2.fa |

- `pool` must be `male` or `female`, and each pool needs at least one row.
- `lane` names a lane within its pool, using letters, digits and hyphens. A pool sequenced once still needs a `lane` value.
- FASTQ files must be gzipped (`.gz`), and each file can only be listed once.
- The lanes of a pool are concatenated before trimming, in the sorted order of `lane`. Everything after trimming is per pool, so the read group doesn't record the lane.
- Both pools must use the same `hap1_fasta` and the same `hap2_fasta`.
- To analyse a single haplotype, leave out the `hap2_fasta` column or leave it empty in every row. Every `{hap}` output is then only produced for `hap1`.
- Relative paths are resolved from the working directory of the run.

### Configuration

Set in `config/config.yaml`:

- `sample_name` (required): name of the run. All outputs, logs and benchmarks are written to `results/{sample_name}/`, so runs with different names don't overwrite each other. Use letters, digits, `.`, `_` and `-`, starting with a letter or digit.
- `trimmomatic/adapters`: adapter FASTA, either a file name bundled with Trimmomatic (default: `TruSeq3-PE-2.fa`) or a path to your own file. For two-colour chemistry such as NovaSeq or NextSeq, `TruSeq3-PE-2-GGGGG.fa` also trims polyG tails.
- `trimmomatic/min_length`: read pairs with a read shorter than this after trimming are not used for mapping (default: 36).

- `mapping_qc/min_mapq`: minimum mapping quality of the reads counted in the depth report and used to call variants (default: 20). No reads are removed from the BAM files.
- `mapping_qc/window_size`: size in bases of the windows of the coverage map (default: 10000).

- `callability/min_depth`: minimum depth of a callable base, which must be reached in at least one pool (default: 10).
- `callability/max_depth_factor`: a base is not callable if its depth in either pool is at or above this many times the mean depth of that pool (default: 5).
- `mappability/k`: k-mer size used to compute mappability, which should match the read length (default: 150).
- `mappability/max_errors`: number of mismatches allowed when counting the matches of a k-mer (default: 0). With 0, only exact matches count, which overestimates mappability for reads with mismatches.
- `mappability/min`: minimum mappability of a callable base, where 1 means the k-mer has a single match (default: 1).
- `mappability/merge`: mappable regions separated by this many bases or fewer are merged, so the gap stays callable (default: 100). Set it to 0 for strict filtering.
- `freebayes/min_alternate_fraction`: a site is evaluated if an alternate allele reaches this fraction of the observations in at least one pool (default: 0.05).
- `freebayes/min_alternate_count`: a site is evaluated if an alternate allele reaches this number of observations in at least one pool (default: 2).
- `freebayes/min_base_quality`: alleles with a lower base quality are not used (default: 20).
- `freebayes/use_best_n_alleles`: number of SNP alleles evaluated at a site, ranked by summed quality, or 0 for all of them (default: 4). Lower values shorten the runtime but can miss low-frequency alleles.
- `freebayes/skip_coverage`: skip alignments overlapping positions above this depth, or 0 for no limit (default: 0). This can shorten the runtime on collapsed repeats, but also removes data near those positions.
- `freebayes/haplotype_length`: nearby variants separated by at most this many matching bases are merged into one complex record, or -1 to never merge them (default: -1). PSASS2 drops merged records, so merging loses SNPs.
- `psass2/*`: settings of PSASS2, which searches each haplotype for sex-linked regions. Every key maps to the option of the same name (`window_size` is `--window-size`, and so on) and defaults to the value PSASS2 uses; see `psass2_readme.md`. Outputs are in `results/{sample_name}/psass2/{hap}/`.
    - `pool_size_female`, `pool_size_male`: diploid individuals in each pool. Set them if you know them: they improve the sex-linkage model and add the pool-model SFS (`sfs.tsv`). `null` leaves the option off.
    - `plot: false` skips the figures and dashboards, so R is not needed (`--no-plot`).
    - `--min-alternate-count` and `--min-alternate-fraction` have no key here: they are taken from `freebayes/*`, the thresholds the variants were called with.
    - `range_het` and `range_hom` take a width, or the frequency interval itself as `"MIN,MAX"`.
    - Keep `"off"` and `"on"` in quotes, because YAML reads them unquoted as booleans.
- `psass2/hypotheses/*`: `window_size`, `step` and `min_contig_length` of the comparison of the two haplotypes, which only runs when there are two.
- `freebayes/group_contigs_below`: contigs shorter than this many bases, such as unplaced scaffolds, share one freebayes chunk, and every other contig is its own chunk (default: 1000000). Set it to 0 to give each contig its own chunk. The setting only changes how the work is split, not the variants.

Trimming removes adapters only, with no quality trimming.

### Output

- `results/{sample_name}/multiqc/read_qc_report.html`: read QC results of both pools. To check them before mapping, run `snakemake results/{sample_name}/multiqc/read_qc_report.html`.
- `results/{sample_name}/multiqc/multiqc_report.html`: read and mapping QC results of both pools
- `results/{sample_name}/fastqc/raw/{pool}_{lane}_{R1,R2}_fastqc.{html,zip}`: FastQC reports of each lane before trimming
- `results/{sample_name}/fastqc/trimmed/{pool}_{R1,R2}_fastqc.{html,zip}`: FastQC reports of each pool after trimming
- `results/{sample_name}/merged_fastq/{pool}_{R1,R2}.fastq.gz`: merged reads of a pool with several lanes, deleted once they have been trimmed
- `results/{sample_name}/trimmomatic/{pool}_{R1,R2}.paired.fastq.gz`: trimmed reads used for mapping. These take about as much disk as the raw reads.
- `results/{sample_name}/trimmomatic/{pool}.trimmomatic.txt`: Trimmomatic report
- `results/{sample_name}/minibwa_index/{hap}.*`: miniBWA index of each haplotype
- `results/{sample_name}/mapping/{pool}.{hap}.bam`: coordinate-sorted alignments with duplicates marked, with the pool name as read group ID and sample
- `results/{sample_name}/mapping/{pool}.{hap}.bam.csi`: index of the alignments
- `results/{sample_name}/mapping/{pool}.{hap}.markdup_stats.txt`: duplicate statistics from `samtools markdup`
- `results/{sample_name}/mapping_qc/samtools_stats/{pool}.{hap}.stats.txt`: alignment metrics on all reads
- `results/{sample_name}/mapping_qc/mosdepth/{pool}.{hap}.mosdepth.*.txt`: depth on non-duplicate reads that reach `min_mapq`
- `results/{sample_name}/mapping_qc/mosdepth/{pool}.{hap}.regions.bed.gz`: coverage map along the genome, in BED format with the mean depth of each window (`chrom`, `start`, `end`, `mean_depth`), counting the same reads as the depth report. The index is alongside it (`.csi`).
- `results/{sample_name}/callability/{hap}.non_callable.bed`: mask of the non-callable regions of a haplotype, in BED format
- `results/{sample_name}/callability/{hap}.callable.bed`: the regions of the haplotype outside the mask
- `results/{sample_name}/callability/quantized/{pool}.{hap}.quantized.bed.gz`: depth class along the haplotype in each pool
- `results/{sample_name}/mappability/{hap}.mappable.bed`: mappable regions of a haplotype
- `results/{sample_name}/genmap_index/{hap}/`: GenMap index of a haplotype
- `results/{sample_name}/variant_calling/{hap}.vcf.gz`: variants of both pools on a haplotype, one sample per pool. The index is alongside it (`.csi`).
- `results/{sample_name}/variant_calling/chunks/{hap}/{chunk}.bed`: regions of each freebayes chunk, where chunk `000000` holds the contigs below `freebayes/group_contigs_below`
- `results/{sample_name}/psass2/{hap}/windows.tsv`: statistics of both pools in sliding windows
- `results/{sample_name}/psass2/{hap}/pool_specific_snps.tsv` and `pool_specific_indels.tsv`: variants specific to one pool
- `results/{sample_name}/psass2/{hap}/fst_sites.tsv`: sites with Fst of at least `psass2/min_fst`
- `results/{sample_name}/psass2/{hap}/summary.json` and `qc_report.txt`: genome-wide statistics, read counts and depth of both pools
- `results/{sample_name}/psass2/{hap}/figure/` and `dashboard.html`: figures and interactive dashboard, unless `psass2/plot` is false. `dashboard_files.json` lists the BAM and VCF files that `pypsass-view` serves with the dashboard.
- `results/{sample_name}/psass2/{hap}/sex_model_sites.tsv`: sites of the sex-linkage model, unless `psass2/sex_model` is `"off"`. See `psass2_readme.md` for all columns.
- `results/{sample_name}/psass2/hypotheses/`: `hypotheses_by_contig.tsv` and `hypothesis_windows.tsv`, counts of the SNPs expected under the Z, W and X hypotheses in both haplotypes, and the figure `hypotheses.jpeg` (`.rds`) unless `psass2/plot` is false. No sex system is called here: compare the panels.
- `results/{sample_name}/logs/{rule}/*.log`: log of each job
- `results/{sample_name}/benchmarks/{rule}/*.tsv`: runtime and peak memory of each job, in a file named like its log. `s` is the runtime in seconds and `max_rss` the peak memory in MB. Use these to adjust the resources in a profile.

Duplicates are flagged (SAM flag 1024) but kept in the BAM files. Optical duplicates are not distinguished from PCR duplicates.

### Checking mapping quality

These are comparisons to look at in the MultiQC report. The workflow doesn't stop on a poor value.

- Male and female pools should have similar depth, mapping rate and duplicate rate, because large differences between pools can look like sex signal.
- The same pool should give similar results on `hap1` and `hap2`.
- Look at the share of the genome at 10x or more, the default of `psass2/min_depth`.

### Non-callable mask

A base is callable if it is mappable and its depth in the two pools fits this table, where `HIGH_COVERAGE` starts at `max_depth_factor` × the mean depth of the pool:

| One pool                      | Other pool                                | Result                            |
| ----------------------------- | ----------------------------------------- | --------------------------------- |
| `CALLABLE`                    | `CALLABLE`, `LOW_COVERAGE`, `NO_COVERAGE` | callable                          |
| `LOW_COVERAGE`, `NO_COVERAGE` | `LOW_COVERAGE`, `NO_COVERAGE`             | masked                            |
| `HIGH_COVERAGE`               | any                                       | masked, likely a collapsed repeat |

Regions covered in only one pool stay callable because sex-specific sequence has almost no reads in the other pool.
Y- or W-specific regions sit at about half the mean depth of the pool that carries them, so they are masked if that is below `min_depth`. Check `min_depth` against the depth of your pools.

### Variant calling

Variants are called on the whole genome, including the regions in the non-callable mask, and the VCF is not filtered on quality. With `--pooled-continuous`, freebayes reports every allele that passes the `freebayes` settings, whatever the genotyping outcome.

- Use `RO` (reference) and `AO` (alternate, one value per allele) of each sample to get the allele frequencies of a pool. The genotypes (`GT`) don't describe a pool.
- Select pools by sample name, because the order of the samples in the VCF isn't fixed.
- Records can be SNPs, indels, MNPs or complex alleles (`TYPE`).
- `QUAL` comes from the genotype model, so a threshold on it can remove real low-frequency alleles.

To remove the masked regions:

```bash
bcftools view -T ^results/{sample_name}/callability/{hap}.non_callable.bed results/{sample_name}/variant_calling/{hap}.vcf.gz
```

### Resources

Each freebayes chunk is one job on one thread. A contig is never split, so the runtime depends on the largest or most repetitive contigs. If most of an assembly is in contigs below `freebayes/group_contigs_below`, one chunk runs most of the genome on one thread, so lower the threshold. The uncompressed VCF of each chunk stays on disk until the haplotype is merged.


GenMap indexing uses about 6 × the genome size in RAM, or 10 × for a FASTA file over 2 GB, according to the GenMap documentation. The mask needs a reference FASTA that is uncompressed or compressed with `bgzip`.

Indexing uses about 18 × the genome size in RAM, according to the miniBWA documentation.
The workflow doesn't set memory requirements, so set them in a profile when running on a cluster (see [`profiles/README.md`](../profiles/README.md)).
