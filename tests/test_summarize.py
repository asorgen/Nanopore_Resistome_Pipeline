"""Coverage for summarize.py's use of the per-stage merge helpers.

summarize.py imports build_matrix/find_disagreements from merge_amr rather than
reimplementing them, so a signature change there breaks summarize.py without
failing test_merge_amr.py. That is exactly what happened once: build_matrix gained
a required `samples` argument and summarize.py kept calling it with one. These
tests pin the call contract from summarize.py's side.
"""

import sys
from pathlib import Path

import pandas as pd
import pytest

FIXTURES = Path(__file__).parent / "data" / "fixtures"
sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from summarize import merge_amr_tracks  # noqa: E402


@pytest.fixture(scope="module")
def tracks():
    """sample1/sample2 carry calls; sample3's tool outputs are header-only."""
    amrfinder = [str(FIXTURES / f"sample{i}.amrfinder.tsv") for i in (1, 2, 3)]
    rgi = [str(FIXTURES / f"sample{i}.rgi.txt") for i in (1, 2, 3)]
    matrix, disagreements = merge_amr_tracks(amrfinder, rgi, amrfinder, rgi)
    return {"matrix": matrix, "disagreements": disagreements}


def test_merge_amr_tracks_runs(tracks):
    # Regression: build_matrix's `samples` argument must be supplied by summarize.py.
    assert isinstance(tracks["matrix"], pd.DataFrame)


def test_all_samples_present_including_zero_arg(tracks):
    assert list(tracks["matrix"].columns) == ["sample1", "sample2", "sample3"]


def test_zero_arg_sample_column_is_all_zero(tracks):
    assert (tracks["matrix"]["sample3"] == 0).all()


def test_disagreements_tagged_by_track(tracks):
    assert set(tracks["disagreements"]["track"]) == {"nt", "aa"}


def test_pooling_tracks_doubles_counts(tracks):
    # The same fixtures are passed as both the nt and aa track, so every call is
    # counted twice -- confirms the matrix pools tracks rather than overwriting.
    assert tracks["matrix"].loc["vanA", "sample1"] == 4
