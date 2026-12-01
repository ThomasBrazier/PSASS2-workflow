#!/usr/bin/env bash
# Run the Snakemake controller as a Slurm job, so a run survives logging out.
# The controller submits every other job with the profile in this folder.
#
# Run from the root of the repository, because Slurm needs logs/ to exist before
# the job starts. Options set on the command line override the values below:
#   mkdir -p logs
#   sbatch --partition=YOUR_PARTITION --account=YOUR_ACCOUNT profiles/slurm/submit.sh
#
# Arguments after the script name go to Snakemake:
#   sbatch ... profiles/slurm/submit.sh results/YOUR_SAMPLE_NAME/multiqc/read_qc_report.html

#SBATCH --job-name=pypsass-workflow
#SBATCH --output=logs/snakemake-%j.log
# Must outlast the whole run. Lower it if your partition has a shorter limit.
#SBATCH --time=7-00:00:00
# The controller also runs the MultiQC rules.
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G

set -euo pipefail

snakemake --workflow-profile profiles/slurm "$@"
