#!/usr/bin/env python3
"""Heatmap of AMR gene calls (gene x sample), colour = combined tool-call count.

The full matrix is not plottable as-is: on the real HCT cohort it is 263 genes x 14
samples, 71% of cells are zero, 95 genes occur in a single sample, and the non-zero
median is 3 while the maximum is 302 (a handful of van-cluster genes). Plotting all of
it on a linear scale produced a 2,520 x 23,670 px strip in which 36 cells (1%) occupied
the top five-sixths of the colour range and everything else rendered as flat background.

Three fixes, all applied here:
  * rows are restricted to the most prevalent genes (--top-n), which is what makes the
    aspect ratio sane; the full matrix stays available as the TSV
  * colour is log1p-scaled so a count of 3 is visibly distinct from 0, with the colour
    bar ticked in raw call counts
  * columns are ordered by patient then timepoint, so the longitudinal structure reads
    left-to-right instead of sample-sheet order
"""

import argparse
import re

import pandas as pd

# matplotlib/seaborn/numpy are imported inside main() so the pure selection and ordering
# helpers below can be imported (and tested) from an environment without the plotting
# stack -- the test env has pandas but not matplotlib.

# Sample IDs look like D00001PRE / D00001D1 / D00002D58: a patient id, then either the
# pre-transplant sample or a day number. Non-greedy patient so the trailing timepoint
# wins the backtrack (D00001D1 -> patient D00001, timepoint D1).
SAMPLE_RE = re.compile(r"^(?P<patient>D\d+?)(?P<timepoint>PRE|D\d+)$")


def sample_sort_key(sample):
    """(patient, day) sort key; PRE sorts before day 0. None if the id doesn't parse."""
    m = SAMPLE_RE.match(sample)
    if not m:
        return None
    tp = m.group("timepoint")
    return (m.group("patient"), -1 if tp == "PRE" else int(tp[1:]))


def order_samples(columns):
    """Order columns by patient then timepoint, falling back to the given order if any
    sample id doesn't parse (e.g. the smoke-test sample)."""
    keys = {c: sample_sort_key(c) for c in columns}
    if any(k is None for k in keys.values()):
        return list(columns)
    return sorted(columns, key=lambda c: keys[c])


def select_genes(matrix, top_n):
    """Keep the `top_n` most prevalent genes, breaking ties on total call count.

    Prevalence (how many samples carry the gene) rather than raw abundance, so the
    figure shows genes that characterise the cohort instead of a few very high-copy
    genes in one sample. Genes are returned most-prevalent first.
    """
    if top_n <= 0 or top_n >= len(matrix.index):
        ranked = matrix.copy()
    else:
        rank = pd.DataFrame(
            {"prevalence": (matrix > 0).sum(axis=1), "total": matrix.sum(axis=1)}
        )
        keep = rank.sort_values(["prevalence", "total"], ascending=False).head(top_n).index
        ranked = matrix.loc[keep]
    order = pd.DataFrame(
        {"prevalence": (ranked > 0).sum(axis=1), "total": ranked.sum(axis=1)}
    ).sort_values(["prevalence", "total"], ascending=False).index
    return ranked.loc[order]


def truncate_labels(names, limit=42):
    """Shorten over-long gene names for the y axis.

    RGI reports some entries as full sentences (e.g. "Mycobacterium tuberculosis rpoC
    mutations confer resistance to rifampicin", 72 chars). Left intact they dominate the
    figure width and squeeze the heatmap into a corner. The TSV keeps the full names.
    """
    return [n if len(n) <= limit else n[: limit - 1] + "\u2026" for n in names]


def figure_size(n_rows, n_cols, longest_label):
    """Figure size in inches. Width has to allow for the y tick labels, otherwise a long
    gene name pushes the axes area off the canvas and clips the title and colour bar."""
    width = 0.55 * n_cols + 0.085 * longest_label + 2.0
    height = 0.22 * n_rows + 2.0
    return (max(8.0, width), max(4.0, height))


def colourbar_ticks(max_value):
    """Raw-count tick positions for the log1p colour scale."""
    candidates = [0, 1, 3, 10, 30, 100, 300, 1000]
    return [v for v in candidates if v <= max_value] or [0]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--matrix", required=True, help="Gene x sample AMR matrix TSV")
    p.add_argument("--png", required=True, help="Output PNG path")
    p.add_argument("--svg", required=True, help="Output SVG path")
    p.add_argument(
        "--top-n",
        type=int,
        default=50,
        help="Plot only the N most prevalent genes (0 = all). Default 50.",
    )
    args = p.parse_args()

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import seaborn as sns

    matrix = pd.read_csv(args.matrix, sep="\t", index_col="gene")
    n_total = len(matrix.index)

    # No ARG in any sample is a real result (merge_amr keeps zero-ARG samples as
    # all-zero columns), but there is nothing to draw a heatmap of: write a labelled
    # placeholder so the rule still produces its outputs.
    if n_total == 0:
        fig, ax = plt.subplots(figsize=(8, 3))
        ax.axis("off")
        ax.text(
            0.5, 0.5,
            f"No AMR genes detected by AMRFinder+ or RGI\nin {len(matrix.columns)} sample(s)",
            ha="center", va="center", fontsize=12,
        )
        fig.savefig(args.png, dpi=300)
        fig.savefig(args.svg)
        return

    matrix = matrix[order_samples(matrix.columns)]
    matrix = select_genes(matrix, args.top_n)

    labels = truncate_labels(matrix.index)
    logged = np.log1p(matrix)
    ticks = colourbar_ticks(int(matrix.values.max()))

    fig, ax = plt.subplots(
        figsize=figure_size(len(matrix.index), len(matrix.columns), max(len(x) for x in labels))
    )
    sns.heatmap(
        logged,
        cmap="viridis",
        linewidths=0.5,
        ax=ax,
        yticklabels=labels,
        cbar_kws={"label": "tool calls", "ticks": np.log1p(ticks)},
    )
    ax.collections[0].colorbar.set_ticklabels([str(t) for t in ticks])
    ax.set_yticklabels(labels, rotation=0)
    ax.set_xticklabels(matrix.columns, rotation=45, ha="right")
    ax.set_xlabel("Sample (patient, then timepoint)")
    ax.set_ylabel("Gene")
    shown = "all genes" if len(matrix.index) == n_total else f"top {len(matrix.index)} of {n_total} genes by prevalence"
    ax.set_title(
        "AMR gene calls (AMRFinder+ / RGI, nucleotide + protein tracks)\n"
        f"{shown}; colour is log-scaled"
    )
    fig.tight_layout()

    fig.savefig(args.png, dpi=300)
    fig.savefig(args.svg)


if __name__ == "__main__":
    main()
