import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

FIXTURES = Path(__file__).parent / "data" / "fixtures"
SCRIPT = Path(__file__).parent.parent / "scripts" / "merge_kraken_reports.py"


@pytest.fixture(scope="module")
def merged_matrix(tmp_path_factory):
    output = tmp_path_factory.mktemp("merge_kraken") / "species_abundance.tsv"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--input",
            str(FIXTURES / "sample1.bracken.out"),
            str(FIXTURES / "sample2.bracken.out"),
            "--output",
            str(output),
        ],
        check=True,
    )
    return pd.read_csv(output, sep="\t", index_col="species")


def test_shape(merged_matrix):
    # 7 distinct species across the two fixtures (Escherichia coli shared), 2 samples
    assert merged_matrix.shape == (7, 2)


def test_column_names(merged_matrix):
    assert list(merged_matrix.columns) == ["sample1", "sample2"]


def test_species_present_in_at_least_one_sample(merged_matrix):
    assert (merged_matrix.sum(axis=1) > 0).all()


def test_shared_species_has_values_for_both_samples(merged_matrix):
    row = merged_matrix.loc["Escherichia coli"]
    assert row["sample1"] == 550
    assert row["sample2"] == 330


def test_missing_combination_filled_with_zero(merged_matrix):
    assert merged_matrix.loc["Bacillus subtilis", "sample2"] == 0
    assert merged_matrix.loc["Salmonella enterica", "sample1"] == 0
