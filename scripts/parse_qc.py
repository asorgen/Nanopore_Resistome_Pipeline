#!/usr/bin/env python3
"""Parse NanoPlot NanoStats.txt and count reads from trimmed/host-removed FASTQs
to produce a per-sample QC summary TSV."""

import argparse
import csv
import gzip
import re


def parse_nanostats(path):
    """Extract raw read count and pre-trim quality/length medians from NanoStats.txt."""
    stats = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if m := re.match(r"Number of reads:\s+([\d,\.]+)", line):
                stats["raw_reads"] = int(float(m.group(1).replace(",", "")))
            elif m := re.match(r"Median read quality:\s+([\d,\.]+)", line):
                stats["median_quality_pre"] = float(m.group(1).replace(",", ""))
            elif m := re.match(r"Median read length:\s+([\d,\.]+)", line):
                stats["median_length_pre"] = int(float(m.group(1).replace(",", "")))
    return stats


def count_reads_fastq_gz(path):
    """Count reads in a gzipped FASTQ file (line count / 4).

    Raises ValueError if the line count is not a multiple of 4, which means the
    file is truncated or malformed; rounding down would silently undercount.
    """
    n = 0
    with gzip.open(path, "rt") as fh:
        for _ in fh:
            n += 1
    if n % 4 != 0:
        raise ValueError(f"{path}: {n} lines is not a multiple of 4 (truncated or malformed FASTQ)")
    return n // 4


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nanostats", required=True, help="NanoStats.txt from NanoPlot pre-QC")
    p.add_argument("--trimmed", required=True, help="Trimmed reads FASTQ.gz (chopper output)")
    p.add_argument(
        "--clean", required=True, help="Host-removed reads FASTQ.gz (minimap2/samtools output)"
    )
    p.add_argument("--sample-id", required=True, dest="sample_id", help="Sample identifier")
    p.add_argument("--output", required=True, help="Output TSV path")
    args = p.parse_args()

    stats = parse_nanostats(args.nanostats)
    trimmed_reads = count_reads_fastq_gz(args.trimmed)
    clean_reads = count_reads_fastq_gz(args.clean)

    raw_reads = stats.get("raw_reads", 0)
    host_reads_removed = trimmed_reads - clean_reads
    pct_reads_kept = round(trimmed_reads / raw_reads * 100, 2) if raw_reads > 0 else 0.0
    pct_host_removed = (
        round(host_reads_removed / trimmed_reads * 100, 2) if trimmed_reads > 0 else 0.0
    )

    row = {
        "sample_id": args.sample_id,
        "raw_reads": raw_reads,
        "median_quality_pre": stats.get("median_quality_pre", ""),
        "median_length_pre": stats.get("median_length_pre", ""),
        "trimmed_reads": trimmed_reads,
        "pct_reads_kept": pct_reads_kept,
        "host_reads_removed": host_reads_removed,
        "clean_reads": clean_reads,
        "pct_host_removed": pct_host_removed,
    }

    fieldnames = [
        "sample_id", "raw_reads", "median_quality_pre", "median_length_pre",
        "trimmed_reads", "pct_reads_kept", "host_reads_removed", "clean_reads", "pct_host_removed",
    ]
    with open(args.output, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerow(row)


if __name__ == "__main__":
    main()
