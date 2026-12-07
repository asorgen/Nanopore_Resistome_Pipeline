#!/bin/bash
#SBATCH --job-name=zymo_smoke_download
#SBATCH --output=download_smoke_%j.log
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2

set -euo pipefail

# Run (or sbatch) from anywhere inside the cloned repo; output goes to tests/data/smoke/.
SMOKE_DIR="$(git rev-parse --show-toplevel)/tests/data/smoke"
TMPFILE="${SMOKE_DIR}/Zymo-GridION-EVEN-BB-SN.fq.gz"
OUT="${SMOKE_DIR}/smoke_test.fastq.gz"

echo "[$(date)] Downloading Zymo GridION even-community FASTQ..."
wget -q -O "$TMPFILE" \
    "https://nanopore.s3.climb.ac.uk/Zymo-GridION-EVEN-BB-SN.fq.gz"

echo "[$(date)] Subsampling to 10,000 reads (seed 42)..."
module load seqtk/1.4
seqtk sample -s 42 "$TMPFILE" 10000 | gzip > "$OUT"

echo "[$(date)] Cleaning up full download..."
rm "$TMPFILE"

echo "[$(date)] Done. Output: $OUT"
