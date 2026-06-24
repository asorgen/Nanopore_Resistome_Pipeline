import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

FIXTURES = Path(__file__).parent / "data" / "fixtures"
SCRIPT = Path(__file__).parent.parent / "scripts" / "assembly_summary.py"


@pytest.fixture(scope="module")
def summary(tmp_path_factory):
    output = tmp_path_factory.mktemp("assembly_summary") / "assembly_summary.tsv"
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--input",
            str(FIXTURES / "sample1.report.tsv"),
            str(FIXTURES / "sample2.report.tsv"),
            "--output",
            str(output),
        ],
        check=True,
    )
    return pd.read_csv(output, sep="\t")


def test_shape(summary):
    assert summary.shape == (2, 5)


def test_columns(summary):
    assert list(summary.columns) == [
        "sample_id",
        "total_length",
        "num_contigs",
        "n50",
        "largest_contig",
    ]


def test_n50_is_numeric(summary):
    assert pd.api.types.is_numeric_dtype(summary["n50"])


def test_no_nan_in_required_columns(summary):
    assert not summary.isna().any().any()


def test_sample_values(summary):
    row = summary.set_index("sample_id").loc["sample1"]
    assert row["total_length"] == 2500000
    assert row["num_contigs"] == 45
    assert row["n50"] == 85000
    assert row["largest_contig"] == 125000
