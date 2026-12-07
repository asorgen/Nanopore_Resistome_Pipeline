#!/usr/bin/env python3
"""Merge per-sample Kraken2 reports into a species x sample abundance matrix (TSV).

Species abundance comes from the Kraken2 report directly, NOT from Bracken. Bracken
re-estimates abundance using a k-mer distribution built for a fixed read length, and
the longest distribution available in the HPC Kraken2 database is 250 bp while this cohort's
mean read lengths run 543 bp - 5,934 bp (a 10.9x spread across samples, with per-sample
SD often exceeding the mean). Applying a 150/250 bp model to multi-kilobase reads
assumes far more classification ambiguity than long reads actually have, so Bracken
systematically over-corrects -- and it over-corrects most on the short, low-quality
samples, which in this cohort are disproportionately early timepoints.

Reading the Kraken2 report directly avoids that. It is well supported here because
78-97% of classified reads already land at species level or below without any
redistribution; reads that classify only to genus or above are simply not counted as
species, rather than being spread across species by a mismatched model.
"""

import argparse
import os

import pandas as pd

# Kraken2 report columns (no header in the file itself).
KREPORT_COLUMNS = ["pct", "clade_reads", "direct_reads", "rank_code", "taxid", "name"]


def sample_id_from_path(path, suffix=".kreport"):
    """Derive the sample ID from a `<sample><suffix>` filename."""
    return os.path.basename(path).removesuffix(suffix)


def load_kreport(path):
    """Load species-level rows from a Kraken2 report.

    Uses `clade_reads` (column 2), not `direct_reads`: the clade count for a species
    already includes anything assigned below it (S1/S2 subspecies and strain rows), so
    summing rank_code == "S" gives each species its full total without double-counting.
    Rows above species (G, F, O, ...) are deliberately excluded -- those are the reads
    Bracken would have redistributed.
    """
    df = pd.read_csv(path, sep="\t", header=None, names=KREPORT_COLUMNS)
    species = df[df["rank_code"] == "S"].copy()
    species["name"] = species["name"].str.strip()
    species["sample_id"] = sample_id_from_path(path)
    return species[["name", "sample_id", "clade_reads"]]


def load_bracken(path):
    """Load a Bracken report, keeping species name and re-estimated read count.

    Retained so a Bracken-based matrix can still be produced for comparison, but it is
    no longer what the pipeline reports -- see this module's docstring.
    """
    df = pd.read_csv(path, sep="\t")
    df["sample_id"] = sample_id_from_path(path, ".bracken.out")
    return df[["name", "sample_id", "new_est_reads"]].rename(
        columns={"new_est_reads": "clade_reads"}
    )


def build_matrix(merged):
    """Pivot concatenated per-sample species rows into a species x sample matrix."""
    matrix = merged.pivot_table(
        index="name", columns="sample_id", values="clade_reads", fill_value=0
    )
    matrix.index.name = "species"
    return matrix


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", nargs="+", required=True, help="Per-sample .kreport files")
    p.add_argument("--output", required=True, help="Output species x sample TSV")
    p.add_argument(
        "--from-bracken",
        action="store_true",
        help="Parse inputs as Bracken .bracken.out instead of Kraken2 reports "
        "(for producing a comparison matrix; not the pipeline default)",
    )
    args = p.parse_args()

    load = load_bracken if args.from_bracken else load_kreport
    merged = pd.concat([load(path) for path in args.input], ignore_index=True)
    build_matrix(merged).to_csv(args.output, sep="\t")


if __name__ == "__main__":
    main()
