#!/usr/bin/env python3
"""Stacked bar chart of the top-N most abundant species per sample.

Abundances come from the Kraken2 reports (clade counts at rank S), not Bracken --
see scripts/merge_kraken_reports.py for why Bracken is not used on these read lengths."""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def top_n_with_other(matrix, n):
    """Rank species by total raw abundance, keep the top N as relative-abundance
    rows, and collapse everything else into a single 'Other' row."""
    totals = matrix.sum(axis=1).sort_values(ascending=False)
    top = totals.index[:n]

    proportions = matrix.div(matrix.sum(axis=0), axis=1)
    reduced = proportions.loc[top].copy()
    other = proportions.drop(index=top).sum(axis=0)
    if other.sum() > 0:
        reduced.loc["Other"] = other
    return reduced


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--matrix", required=True, help="Species x sample abundance TSV")
    p.add_argument(
        "--top-n", type=int, default=10, dest="top_n", help="Number of top species to show"
    )
    p.add_argument("--png", required=True, help="Output PNG path")
    p.add_argument("--svg", required=True, help="Output SVG path")
    args = p.parse_args()

    matrix = pd.read_csv(args.matrix, sep="\t", index_col="species")
    reduced = top_n_with_other(matrix, args.top_n)

    fig, ax = plt.subplots(figsize=(max(6, 0.8 * len(matrix.columns)), 6))
    reduced.T.plot(kind="bar", stacked=True, ax=ax, colormap="tab20")
    ax.set_xlabel("Sample")
    ax.set_ylabel("Relative abundance")
    ax.set_title(f"Top {args.top_n} species by sample (Kraken2)")
    ax.legend(loc="center left", bbox_to_anchor=(1.0, 0.5), title="Species", fontsize="small")
    fig.tight_layout()

    fig.savefig(args.png, dpi=300)
    fig.savefig(args.svg)


if __name__ == "__main__":
    main()
