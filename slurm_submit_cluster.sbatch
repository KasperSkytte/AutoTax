#!/usr/bin/bash -l
#SBATCH --job-name=autotax
#SBATCH --output=job_%j_%x.out
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=1-00:00:00
#SBATCH --mail-type=END,FAIL,TIME_LIMIT_90

# Cluster mode: each step is submitted as a separate SLURM job with the
# memory and runtime calculated from the size of the input data (see workflow/rules/common.smk).
# If a job runs out of memory or time, it is resubmitted with double (then triple) resources.
# Never set a partition, it's selected automatically.

# Exit on first error and if any variables are unset
set -eu

# Activate conda environment with snakemake and the SLURM executor plugin
conda activate autotax

# Main workflow. The "SLURM job context" warning can be ignored
snakemake \
  --executor slurm \
  --jobs 20 \
  --retries 2 \
  --keep-going \
  --slurm-efficiency-report
