#!/usr/bin/env python3
"""Merge per-sample AMRFinder+ and RGI outputs into a gene x sample matrix (TSV)
and flag same-locus calls where the two tools disagree on gene name or drug class."""

import argparse
import os

import numpy as np
import pandas as pd


def sample_id_from_path(path, suffix):
    """Derive the sample ID from a `<sample><suffix>` filename."""
    return os.path.basename(path).removesuffix(suffix)


def load_amrfinder(path):
    """Load an AMRFinder+ TSV, keyed by the locus (`Protein id`) it was called on."""
    df = pd.read_csv(path, sep="\t")
    df["sample_id"] = sample_id_from_path(path, ".amrfinder.tsv")
    df["locus_id"] = df["Protein id"]
    df["gene"] = df["Element symbol"]
    df["drug_class"] = df["Class"]
    df["tool"] = "amrfinder"
    return df[["sample_id", "locus_id", "gene", "drug_class", "tool"]]


def load_rgi(path):
    """Load an RGI `main` output, keyed by the locus encoded in `ORF_ID`
    (Prodigal writes it as `<contig>_<n> # start # stop # strand # ...`)."""
    df = pd.read_csv(path, sep="\t")
    df["sample_id"] = sample_id_from_path(path, ".rgi.txt")
    df["locus_id"] = df["ORF_ID"].str.split(" # ", n=1).str[0]
    df["gene"] = df["Best_Hit_ARO"]
    df["drug_class"] = df["Drug Class"]
    df["tool"] = "rgi"
    return df[["sample_id", "locus_id", "gene", "drug_class", "tool"]]


def build_matrix(calls, samples):
    """Gene x sample matrix. Value is the number of tool-calls for that gene in that
    sample: 2 means AMRFinder+ and RGI both called it (independent corroboration),
    1 means only one tool called it.

    Columns are reindexed onto `samples` (every sample whose files were passed in)
    rather than onto the samples that happen to appear in `calls`. A sample where
    both tools found zero ARGs contributes no rows to `calls`, so the groupby alone
    would drop it from the matrix entirely -- making "no ARGs detected" (a real
    result, e.g. the low-biomass D00002PRE assembly) indistinguishable downstream
    from "sample was never run"."""
    matrix = calls.groupby(["gene", "sample_id"]).size().unstack(fill_value=0)
    matrix = matrix.reindex(columns=sorted(samples), fill_value=0)
    matrix.index.name = "gene"
    return matrix


def normalize_class(drug_class):
    """Reduce a drug-class string to a comparable token set. AMRFinder+ and RGI use
    incompatible class vocabularies (e.g. 'GLYCOPEPTIDE' vs 'glycopeptide antibiotic'),
    so exact string comparison would flag every matched locus. Lowercase, drop the
    generic 'antibiotic' qualifier, and split on '/' or ';' delimiters instead."""
    tokens = drug_class.lower().replace(" antibiotic", "")
    return frozenset(t.strip() for t in tokens.replace(";", "/").split("/") if t.strip())


def find_disagreements(calls):
    """Same sample + same locus called by both tools, where the gene name and/or
    normalized drug class differ. Not an error -- differing tool nomenclature and
    classification granularity are expected and worth surfacing for review."""
    amr = calls[calls["tool"] == "amrfinder"]
    rgi = calls[calls["tool"] == "rgi"]
    joined = amr.merge(rgi, on=["sample_id", "locus_id"], suffixes=("_amrfinder", "_rgi"))

    name_differs = joined["gene_amrfinder"].str.lower() != joined["gene_rgi"].str.lower()
    class_differs = joined["drug_class_amrfinder"].map(normalize_class) != joined[
        "drug_class_rgi"
    ].map(normalize_class)

    disagreements = joined[name_differs | class_differs].copy()
    disagreements["disagreement_type"] = np.select(
        [
            name_differs[name_differs | class_differs]
            & class_differs[name_differs | class_differs],
            name_differs[name_differs | class_differs],
        ],
        ["name+class", "name"],
        default="class",
    )
    return disagreements[
        [
            "sample_id",
            "locus_id",
            "gene_amrfinder",
            "gene_rgi",
            "drug_class_amrfinder",
            "drug_class_rgi",
            "disagreement_type",
        ]
    ]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--amrfinder", nargs="+", required=True, help="Per-sample <sample>.amrfinder.tsv files"
    )
    p.add_argument("--rgi", nargs="+", required=True, help="Per-sample <sample>.rgi.txt files")
    p.add_argument("--output", required=True, help="Output gene x sample matrix TSV")
    p.add_argument(
        "--disagreements", required=True, help="Output TSV of same-locus tool disagreements"
    )
    args = p.parse_args()

    calls = pd.concat(
        [load_amrfinder(f) for f in args.amrfinder] + [load_rgi(f) for f in args.rgi],
        ignore_index=True,
    )
    samples = {sample_id_from_path(f, ".amrfinder.tsv") for f in args.amrfinder} | {
        sample_id_from_path(f, ".rgi.txt") for f in args.rgi
    }

    build_matrix(calls, samples).to_csv(args.output, sep="\t")
    find_disagreements(calls).to_csv(args.disagreements, sep="\t", index=False)


if __name__ == "__main__":
    main()
