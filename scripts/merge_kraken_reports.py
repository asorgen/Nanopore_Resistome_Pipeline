#!/usr/bin/env python3
"""Merge per-sample Bracken reports into a species x sample abundance matrix (TSV)."""

import argparse
import os

import pandas as pd


def sample_id_from_path(path):
    """Derive the sample ID from a `<sample>.bracken.out` filename."""
    return os.path.basename(path).removesuffix(".bracken.out")


def load_bracken(path):
    """Load a Bracken report, keeping species name and re-estimated read count."""
    df = pd.read_csv(path, sep="\t")
    df["sample_id"] = sample_id_from_path(path)
    return df[["name", "sample_id", "new_est_reads"]]


def build_matrix(merged):
    """Pivot concatenated Bracken rows into a species x sample matrix."""
    matrix = merged.pivot_table(
        index="name", columns="sample_id", values="new_est_reads", fill_value=0
    )
    matrix.index.name = "species"
    return matrix


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--input", nargs="+", required=True, help="Per-sample Bracken .bracken.out files"
    )
    p.add_argument("--output", required=True, help="Output species x sample TSV")
    args = p.parse_args()

    merged = pd.concat([load_bracken(path) for path in args.input], ignore_index=True)
    build_matrix(merged).to_csv(args.output, sep="\t")


if __name__ == "__main__":
    main()
