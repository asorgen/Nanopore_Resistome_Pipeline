import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

FIXTURES = Path(__file__).parent / "data" / "fixtures"
SCRIPT = Path(__file__).parent.parent / "scripts" / "merge_amr.py"


@pytest.fixture(scope="module")
def merge_outputs(tmp_path_factory):
    outdir = tmp_path_factory.mktemp("merge_amr")
    matrix = outdir / "gene_matrix.tsv"
    disagreements = outdir / "disagreements.tsv"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--amrfinder",
            str(FIXTURES / "sample1.amrfinder.tsv"),
            str(FIXTURES / "sample2.amrfinder.tsv"),
            "--rgi",
            str(FIXTURES / "sample1.rgi.txt"),
            str(FIXTURES / "sample2.rgi.txt"),
            "--output",
            str(matrix),
            "--disagreements",
            str(disagreements),
        ],
        check=True,
    )
    return {
        "matrix": pd.read_csv(matrix, sep="\t", index_col="gene"),
        "disagreements": pd.read_csv(disagreements, sep="\t"),
    }


def test_matrix_shape(merge_outputs):
    # 8 distinct gene strings across the two tools/samples, 2 samples
    assert merge_outputs["matrix"].shape == (8, 2)


def test_matrix_column_names(merge_outputs):
    assert list(merge_outputs["matrix"].columns) == ["sample1", "sample2"]


def test_no_duplicate_gene_rows(merge_outputs):
    assert not merge_outputs["matrix"].index.duplicated().any()


def test_both_tools_agreeing_gives_higher_count(merge_outputs):
    # vanA: sample1 called by both AMRFinder+ and RGI at the same locus (agreement)
    assert merge_outputs["matrix"].loc["vanA", "sample1"] == 2


def test_single_tool_call_gives_count_one(merge_outputs):
    # mefA: AMRFinder+-only call in sample2
    assert merge_outputs["matrix"].loc["mefA", "sample2"] == 1


def test_missing_combination_filled_with_zero(merge_outputs):
    assert merge_outputs["matrix"].loc["mefA", "sample1"] == 0


def test_disagreement_count(merge_outputs):
    # 3 same-locus calls where the tools differ: aac(6')-Ib-cr (class), tet(M)/tet(O) (name),
    # blaCTX-M-15/CTX-M-15 (name+class)
    assert len(merge_outputs["disagreements"]) == 3


def test_disagreement_types_cover_name_and_class(merge_outputs):
    types = set(merge_outputs["disagreements"]["disagreement_type"])
    assert types == {"name", "class", "name+class"}


def test_name_disagreement_row(merge_outputs):
    disagreements = merge_outputs["disagreements"].set_index("locus_id")
    row = disagreements.loc["NODE_2_length_61003_cov_29.9_14"]
    assert row["gene_amrfinder"] == "tet(M)"
    assert row["gene_rgi"] == "tet(O)"
    assert row["disagreement_type"] == "name"


def test_matched_locus_full_agreement_not_flagged(merge_outputs):
    # vanA in sample1: same locus, same name, equivalent class after
    # normalization -- not a disagreement
    assert "NODE_3_length_52210_cov_18.4_7" not in set(merge_outputs["disagreements"]["locus_id"])
