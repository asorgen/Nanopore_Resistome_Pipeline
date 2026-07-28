#!/usr/bin/env python3
"""Heatmap of AMR gene calls (gene x sample), color = combined tool-call count."""

import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--matrix", required=True, help="Gene x sample AMR matrix TSV")
    p.add_argument("--png", required=True, help="Output PNG path")
    p.add_argument("--svg", required=True, help="Output SVG path")
    args = p.parse_args()

    matrix = pd.read_csv(args.matrix, sep="\t", index_col="gene")

    fig, ax = plt.subplots(
        figsize=(max(6, 0.6 * len(matrix.columns)), max(4, 0.3 * len(matrix.index)))
    )
    sns.heatmap(matrix, cmap="viridis", linewidths=0.5, ax=ax, cbar_kws={"label": "tool calls"})
    ax.set_xlabel("Sample")
    ax.set_ylabel("Gene")
    ax.set_title("AMR gene calls (AMRFinder+ / RGI, nucleotide + protein tracks)")
    fig.tight_layout()

    fig.savefig(args.png, dpi=300)
    fig.savefig(args.svg)


if __name__ == "__main__":
    main()
