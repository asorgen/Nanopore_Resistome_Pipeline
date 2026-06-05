#!/bin/bash
#SBATCH --job-name=snakemake_ont
#SBATCH --output=logs/snakemake_%j.out
#SBATCH --error=logs/snakemake_%j.err
#SBATCH --time=72:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --partition=Orion
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=user@example.edu

source ~/miniforge3/etc/profile.d/conda.sh
conda activate snakemake

cd <project_dir>/HCT_Gut_Resistome_Study/Nanopore_Resistome_Pipeline

snakemake \
    --executor slurm \
    --slurm-jobname-prefix ont \
    --use-conda \
    --conda-frontend conda \
    --configfile config/config.hpc.yaml \
    --jobs 14 \
    --default-resources mem_mb=4000 runtime=30 \
    --latency-wait 60 \
    --rerun-incomplete
