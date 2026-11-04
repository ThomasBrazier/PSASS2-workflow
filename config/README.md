## Workflow overview

This workflow maps paired-end short reads from a male and a female sequencing pool on two haplotype reference genomes.
The workflow is built using [snakemake](https://snakemake.readthedocs.io/en/stable/) and consists of the following steps:

1. Remove adapters from the reads (`Trimmomatic`)
2. Check read quality before and after trimming (`FastQC`), and collect the results in one report (`MultiQC`)
3. Index each haplotype reference (`minibwa index`)
4. Map the trimmed reads of each pool on each haplotype (`minibwa map`), then sort, mark duplicates and index the alignments (`samtools fixmate`, `sort`, `markdup`)

## Running the workflow

### Input data

The sample sheet linked in `config/config.yaml` (default: `config/samples.tsv`) is a tab-separated table with exactly one row per pool:

| pool   | fastq_R1                 | fastq_R2                 | hap1_fasta   | hap2_fasta   |
| ------ | ------------------------ | ------------------------ | ------------ | ------------ |
| male   | path/male_R1.fastq.gz    | path/male_R2.fastq.gz    | path/hap1.fa | path/hap2.fa |
| female | path/female_R1.fastq.gz  | path/female_R2.fastq.gz  | path/hap1.fa | path/hap2.fa |

- `pool` must be `male` or `female`.
- Both pools must use the same `hap1_fasta` and the same `hap2_fasta`.
- Relative paths are resolved from the working directory of the run.

### Configuration

Set in `config/config.yaml`:

- `trimmomatic/adapters`: adapter FASTA, either a file name bundled with Trimmomatic (default: `TruSeq3-PE-2.fa`) or a path to your own file. For two-colour chemistry such as NovaSeq or NextSeq, `TruSeq3-PE-2-GGGGG.fa` also trims polyG tails.
- `trimmomatic/min_length`: read pairs with a read shorter than this after trimming are not used for mapping (default: 36).

Trimming removes adapters only, with no quality trimming.

### Output

- `results/multiqc/multiqc_report.html`: FastQC and Trimmomatic results of both pools
- `results/fastqc/{raw,trimmed}/{pool}_{R1,R2}_fastqc.{html,zip}`: FastQC reports
- `results/trimmomatic/{pool}_{R1,R2}.paired.fastq.gz`: trimmed reads used for mapping. These take about as much disk as the raw reads.
- `results/trimmomatic/{pool}.trimmomatic.txt`: Trimmomatic report
- `results/minibwa_index/{hap}.*`: miniBWA index of each haplotype
- `results/mapping/{pool}.{hap}.bam`: coordinate-sorted alignments with duplicates marked, with the pool name as read group ID and sample
- `results/mapping/{pool}.{hap}.bam.csi`: index of the alignments
- `results/mapping/{pool}.{hap}.markdup_stats.txt`: duplicate statistics from `samtools markdup`

Duplicates are flagged (SAM flag 1024) but kept in the BAM files. Optical duplicates are not distinguished from PCR duplicates.

### Resources

Indexing uses about 18 × the genome size in RAM, according to the miniBWA documentation.
The workflow doesn't set memory requirements, so set them in a profile when running on a cluster (see [`profiles/README.md`](../profiles/README.md)).
