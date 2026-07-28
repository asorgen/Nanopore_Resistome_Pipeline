#!/usr/bin/env python3
"""Bar charts of per-sample assembly N50 and total assembly length (QUAST)."""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--summary", required=True, help="Aggregated assembly_summary.tsv")
    p.add_argument("--png", required=True, help="Output PNG path")
    args = p.parse_args()

    summary = pd.read_csv(args.summary, sep="\t")

    fig, (ax_n50, ax_len) = plt.subplots(1, 2, figsize=(max(8, 1.2 * len(summary)), 5))

    ax_n50.bar(summary["sample_id"], summary["n50"], color="steelblue")
    ax_n50.set_title("Assembly N50")
    ax_n50.set_ylabel("N50 (bp)")
    ax_n50.tick_params(axis="x", rotation=45)

    ax_len.bar(summary["sample_id"], summary["total_length"], color="darkorange")
    ax_len.set_title("Total assembly length")
    ax_len.set_ylabel("Length (bp)")
    ax_len.tick_params(axis="x", rotation=45)

    fig.tight_layout()
    fig.savefig(args.png, dpi=300)


if __name__ == "__main__":
    main()
