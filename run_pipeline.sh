#!/bin/bash
# Run from the Nanopore_Resistome_Pipeline directory on the login node.
# Usage: bash run_pipeline.sh
# Snakemake runs in the background (nohup); logs go to logs/snakemake.out and logs/snakemake.err.

set -euo pipefail

mkdir -p logs

source ~/miniforge3/etc/profile.d/conda.sh
conda activate snakemake

nohup snakemake \
    --executor slurm \
    --slurm-jobname-prefix ont \
    --use-conda \
    --conda-frontend conda \
    --configfile config/config.hpc.yaml \
    --jobs 14 \
    --default-resources mem_mb=4000 runtime=30 \
    --latency-wait 60 \
    --rerun-triggers mtime input software-env params \
    > logs/snakemake.out 2> logs/snakemake.err &

echo "Snakemake started (PID $!). Logs: logs/snakemake.out / logs/snakemake.err"
