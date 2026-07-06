#!/usr/bin/env python3
"""Aggregate per-sample QUAST report.tsv files into one assembly summary TSV."""

import argparse

import pandas as pd

# QUAST row label -> output column name
METRICS = {
    "Total length": "total_length",
    "# contigs": "num_contigs",
    "N50": "n50",
    "Largest contig": "largest_contig",
}


def load_report(path):
    """Pull the summary metrics out of one single-sample QUAST report.tsv."""
    df = pd.read_csv(path, sep="\t", index_col=0)
    sample_id = df.columns[0]
    row = {col: df.loc[label, sample_id] for label, col in METRICS.items()}
    row["sample_id"] = sample_id
    return row


def build_summary(rows):
    """Assemble per-sample metric rows into the aggregated summary DataFrame."""
    columns = ["sample_id", "total_length", "num_contigs", "n50", "largest_contig"]
    summary = pd.DataFrame(rows)[columns]
    # QUAST's report.tsv is a single column mixing integer counts with floats
    # (GC %, auN), so pandas infers the whole column as float64 on read; these
    # metrics are always whole numbers in QUAST's output, so cast back to int.
    int_cols = ["total_length", "num_contigs", "n50", "largest_contig"]
    summary[int_cols] = summary[int_cols].astype(int)
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", nargs="+", required=True, help="Per-sample QUAST report.tsv files")
    p.add_argument("--output", required=True, help="Output aggregated TSV")
    args = p.parse_args()

    rows = [load_report(path) for path in args.input]
    build_summary(rows).to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
