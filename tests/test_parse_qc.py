"""Tests for scripts/parse_qc.py.

Inputs are built inside each test with pytest's tmp_path (a fresh temporary
directory per test), so no fixture files are committed for this script.

Two layers:
  - unit tests call parse_nanostats() / count_reads_fastq_gz() directly
  - one end-to-end test runs the script as a subprocess and checks the output row
"""

import gzip
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from parse_qc import count_reads_fastq_gz, parse_nanostats  # noqa: E402

SCRIPT = Path(__file__).parent.parent / "scripts" / "parse_qc.py"


# ---------------------------------------------------------------- helpers

def write_nanostats(path, n_reads="1,000.0", median_q="13.1", median_len="4,728.0"):
    """Write a NanoStats.txt in NanoPlot's real layout (commas, trailing .0).

    Pass None for a field to leave that line out.
    """
    lines = ["General summary:         ", "Mean read length:                   5,934.4"]
    if median_len is not None:
        lines.append(f"Median read length:                 {median_len}")
    if median_q is not None:
        lines.append(f"Median read quality:                   {median_q}")
    if n_reads is not None:
        lines.append(f"Number of reads:               {n_reads}")
    lines.append("Total bases:              172,873,834,130.0")
    path.write_text("\n".join(lines) + "\n")
    return path


def write_fastq_gz(path, n_reads, extra_lines=0):
    """Write a gzipped FASTQ with n_reads 4-line records, plus extra_lines of junk
    at the end to imitate a file cut off mid-record."""
    with gzip.open(path, "wt") as fh:
        for i in range(n_reads):
            fh.write(f"@read{i}\nACGT\n+\nIIII\n")
        for _ in range(extra_lines):
            fh.write("@partial\n")
    return path


@pytest.fixture
def nanostats(tmp_path):
    """A default NanoStats.txt: 1,000 raw reads, median Q 13.1, median length 4,728."""
    return write_nanostats(tmp_path / "NanoStats.txt")


# ---------------------------------------------------------------- parse_nanostats

def test_parse_nanostats_reads_all_three_fields(nanostats):
    stats = parse_nanostats(nanostats)
    assert stats == {
        "raw_reads": 1000,
        "median_quality_pre": 13.1,
        "median_length_pre": 4728,
    }


@pytest.mark.parametrize(
    "text, expected",
    [
        ("29,131,038.0", 29131038),  # real production value: commas + trailing .0
        ("1000", 1000),              # no commas, no decimal
        ("0.0", 0),
    ],
)
def test_parse_nanostats_number_formats(tmp_path, text, expected):
    path = write_nanostats(tmp_path / "NanoStats.txt", n_reads=text)
    assert parse_nanostats(path)["raw_reads"] == expected


def test_parse_nanostats_missing_field(tmp_path):
    # A missing line leaves that key out; the other fields are still parsed.
    path = write_nanostats(tmp_path / "NanoStats.txt", median_q=None)
    stats = parse_nanostats(path)
    assert "median_quality_pre" not in stats
    assert stats["raw_reads"] == 1000
    assert stats["median_length_pre"] == 4728


# ---------------------------------------------------------------- count_reads_fastq_gz

@pytest.mark.parametrize("n_reads", [0, 1, 250])
def test_count_reads_fastq_gz(tmp_path, n_reads):
    path = write_fastq_gz(tmp_path / "x.fastq.gz", n_reads)
    assert count_reads_fastq_gz(path) == n_reads


def test_count_reads_truncated_fastq_raises(tmp_path):
    # 5 full records + 1 stray header line = 21 lines, not a multiple of 4
    path = write_fastq_gz(tmp_path / "x.fastq.gz", n_reads=5, extra_lines=1)
    with pytest.raises(ValueError, match="multiple of 4"):
        count_reads_fastq_gz(path)


# ---------------------------------------------------------------- end to end

def run_parse_qc(tmp_path, nanostats_path, trimmed_reads, clean_reads):
    trimmed = write_fastq_gz(tmp_path / "trimmed.fastq.gz", trimmed_reads)
    clean = write_fastq_gz(tmp_path / "clean.fastq.gz", clean_reads)
    output = tmp_path / "qc_summary.tsv"
    subprocess.run(
        [
            sys.executable, str(SCRIPT),
            "--nanostats", str(nanostats_path),
            "--trimmed", str(trimmed),
            "--clean", str(clean),
            "--sample-id", "S1",
            "--output", str(output),
        ],
        check=True,
    )
    return pd.read_csv(output, sep="\t")


def test_end_to_end_row(tmp_path, nanostats):
    # 1,000 raw -> 800 trimmed -> 600 clean (200 host reads removed)
    df = run_parse_qc(tmp_path, nanostats, trimmed_reads=800, clean_reads=600)
    assert len(df) == 1
    row = df.iloc[0]
    assert row["sample_id"] == "S1"
    assert row["raw_reads"] == 1000
    assert row["trimmed_reads"] == 800
    assert row["pct_reads_kept"] == 80.0
    assert row["host_reads_removed"] == 200
    assert row["clean_reads"] == 600
    assert row["pct_host_removed"] == 25.0


def test_end_to_end_zero_raw_reads(tmp_path):
    # Empty sample: the divide-by-zero guards should give 0.0, not crash.
    stats = write_nanostats(tmp_path / "NanoStats.txt", n_reads="0.0")
    df = run_parse_qc(tmp_path, stats, trimmed_reads=0, clean_reads=0)
    row = df.iloc[0]
    assert row["raw_reads"] == 0
    assert row["pct_reads_kept"] == 0.0
    assert row["pct_host_removed"] == 0.0
