import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

FIXTURES = Path(__file__).parent / "data" / "fixtures"
SCRIPT = Path(__file__).parent.parent / "scripts" / "merge_kraken_reports.py"


def run_merge(tmpdir, inputs, extra=()):
    output = tmpdir / "species_abundance.tsv"
    subprocess.run(
        [sys.executable, str(SCRIPT), "--input", *inputs, "--output", str(output), *extra],
        check=True,
    )
    return pd.read_csv(output, sep="\t", index_col="species")


@pytest.fixture(scope="module")
def merged_matrix(tmp_path_factory):
    """Default path: species abundance parsed straight from Kraken2 reports."""
    return run_merge(
        tmp_path_factory.mktemp("merge_kreport"),
        [str(FIXTURES / f"sample{i}.kreport") for i in (1, 2)],
    )


def test_shape(merged_matrix):
    # 5 distinct rank-S species across the two fixtures, 2 samples
    assert merged_matrix.shape == (5, 2)


def test_column_names(merged_matrix):
    assert list(merged_matrix.columns) == ["sample1", "sample2"]


def test_uses_clade_reads_not_direct(merged_matrix):
    # E. coli: clade_reads=550 (col 2), direct_reads=400 (col 3). The clade count is
    # correct because it already includes the S1 subspecies row beneath it.
    assert merged_matrix.loc["Escherichia coli", "sample1"] == 550
    assert merged_matrix.loc["Escherichia coli", "sample2"] == 330


def test_subspecies_rows_not_double_counted(merged_matrix):
    # "Escherichia coli O157" is rank S1 and must not appear as its own species row.
    assert "Escherichia coli O157" not in merged_matrix.index


def test_above_species_ranks_excluded(merged_matrix):
    # Genus/phylum/domain rows carry large clade counts but are not species. These are
    # exactly the reads Bracken would have redistributed; here they are simply dropped.
    for taxon in ("Escherichia", "Salmonella", "Proteobacteria", "Firmicutes", "Bacteria"):
        assert taxon not in merged_matrix.index


def test_names_are_stripped_of_kreport_indentation(merged_matrix):
    assert all(name == name.strip() for name in merged_matrix.index)


def test_missing_combination_filled_with_zero(merged_matrix):
    assert merged_matrix.loc["Bacillus subtilis", "sample2"] == 0
    assert merged_matrix.loc["Enterococcus faecalis", "sample1"] == 0


def test_bracken_path_still_available(tmp_path_factory):
    """--from-bracken is retained so a comparison matrix can still be built."""
    matrix = run_merge(
        tmp_path_factory.mktemp("merge_bracken"),
        [str(FIXTURES / f"sample{i}.bracken.out") for i in (1, 2)],
        extra=("--from-bracken",),
    )
    assert list(matrix.columns) == ["sample1", "sample2"]
    assert matrix.loc["Escherichia coli", "sample1"] == 550
