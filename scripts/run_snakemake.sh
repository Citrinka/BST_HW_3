#!/usr/bin/env bash

#SBATCH --chdir=/scratch/lustre/home/keku0977/src/StudDardai_2026/HW_3
#SBATCH --job-name=run_snakemake_file
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=logs/slurm_%j.out

set -eo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate snakemake
set -u
snakemake --cores 4 --software-deployment-method conda "$@"