#!/usr/bin/env python3
"""Master post-processor: aggregates per-sample QC, taxonomy, assembly, and AMR
outputs into one tidy results bundle under results/summary/. Replaces the bash
pipeline_summary.sh; imports the per-stage merge scripts as modules rather than
reimplementing their parsing/pivot logic."""

import argparse
from pathlib import Path

import pandas as pd
from assembly_summary import build_summary, load_report
from merge_amr import build_matrix as build_amr_matrix
from merge_amr import find_disagreements, load_amrfinder, load_rgi, sample_id_from_path
from merge_kraken_reports import build_matrix as build_species_matrix
from merge_kraken_reports import load_kreport


def merge_qc(paths):
    """Concatenate per-sample qc_summary.tsv files into one QC table."""
    return pd.concat([pd.read_csv(p, sep="\t") for p in paths], ignore_index=True)


def merge_amr_tracks(nt_amrfinder, nt_rgi, aa_amrfinder, aa_rgi):
    """Combine the nucleotide- and protein-level AMR tracks into one gene x sample
    matrix and one disagreements table, each tagged by track. Disagreements are
    computed per track (not on the pooled calls) since locus IDs from the nt and
    aa tracks live in unrelated ID spaces -- see rules/amr_nt.smk."""
    nt_calls = pd.concat(
        [load_amrfinder(f) for f in nt_amrfinder] + [load_rgi(f) for f in nt_rgi],
        ignore_index=True,
    )
    aa_calls = pd.concat(
        [load_amrfinder(f) for f in aa_amrfinder] + [load_rgi(f) for f in aa_rgi],
        ignore_index=True,
    )
    nt_calls["track"] = "nt"
    aa_calls["track"] = "aa"

    # Sample set comes from the input filenames, not from the calls, so a sample where
    # both tools found zero ARGs still gets an all-zero column instead of disappearing
    # from the matrix -- see build_matrix's docstring in merge_amr.py.
    samples = (
        {sample_id_from_path(f, ".amrfinder.tsv") for f in nt_amrfinder}
        | {sample_id_from_path(f, ".amrfinder.tsv") for f in aa_amrfinder}
        | {sample_id_from_path(f, ".rgi.txt") for f in nt_rgi}
        | {sample_id_from_path(f, ".rgi.txt") for f in aa_rgi}
    )
    matrix = build_amr_matrix(pd.concat([nt_calls, aa_calls], ignore_index=True), samples)

    nt_disagreements = find_disagreements(nt_calls)
    nt_disagreements["track"] = "nt"
    aa_disagreements = find_disagreements(aa_calls)
    aa_disagreements["track"] = "aa"
    disagreements = pd.concat([nt_disagreements, aa_disagreements], ignore_index=True)

    return matrix, disagreements


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--qc", nargs="+", required=True, help="Per-sample qc_summary.tsv files")
    p.add_argument("--kreport", nargs="+", required=True, help="Per-sample Kraken2 .kreport files")
    p.add_argument("--quast", nargs="+", required=True, help="Per-sample QUAST report.tsv files")
    p.add_argument("--amr-nt-amrfinder", nargs="+", required=True, dest="amr_nt_amrfinder")
    p.add_argument("--amr-nt-rgi", nargs="+", required=True, dest="amr_nt_rgi")
    p.add_argument("--amr-aa-amrfinder", nargs="+", required=True, dest="amr_aa_amrfinder")
    p.add_argument("--amr-aa-rgi", nargs="+", required=True, dest="amr_aa_rgi")
    p.add_argument("--outdir", required=True, help="Output directory for the summary bundle")
    args = p.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    merge_qc(args.qc).to_csv(outdir / "qc_summary.tsv", sep="\t", index=False)

    species = build_species_matrix(
        pd.concat([load_kreport(f) for f in args.kreport], ignore_index=True)
    )
    species.to_csv(outdir / "species_abundance.tsv", sep="\t")

    assembly = build_summary([load_report(f) for f in args.quast])
    assembly.to_csv(outdir / "assembly_summary.tsv", sep="\t", index=False)

    matrix, disagreements = merge_amr_tracks(
        args.amr_nt_amrfinder, args.amr_nt_rgi, args.amr_aa_amrfinder, args.amr_aa_rgi
    )
    matrix.to_csv(outdir / "amr_gene_matrix.tsv", sep="\t")
    disagreements.to_csv(outdir / "amr_disagreements.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
