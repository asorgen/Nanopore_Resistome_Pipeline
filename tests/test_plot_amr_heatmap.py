"""Tests for the AMR heatmap's row-selection and column-ordering logic.

The plotting itself isn't tested (it just writes pixels), but the two decisions that
change what the figure *says* -- which genes are shown and what order the samples appear
in -- are pure functions and are pinned here.
"""

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from plot_amr_heatmap import (  # noqa: E402
    colourbar_ticks,
    order_samples,
    sample_sort_key,
    select_genes,
)


def test_sample_sort_key_parses_pre_and_day():
    assert sample_sort_key("D00001PRE") == ("D00001", -1)
    assert sample_sort_key("D00001D1") == ("D00001", 1)
    assert sample_sort_key("D00002D58") == ("D00002", 58)


def test_pre_sorts_before_day_zero():
    assert sample_sort_key("D00002PRE") < sample_sort_key("D00002D0")


def test_days_sort_numerically_not_lexically():
    # The bug this guards: "D9" > "D58" as strings, but day 9 precedes day 58.
    assert sample_sort_key("D00001D9") < sample_sort_key("D00001D58")


def test_order_samples_groups_patient_then_timepoint():
    cols = ["D00002D10", "D00001D1", "D00002PRE", "D00001PRE", "D00001D14"]
    assert order_samples(cols) == [
        "D00001PRE",
        "D00001D1",
        "D00001D14",
        "D00002PRE",
        "D00002D10",
    ]


def test_order_samples_falls_back_when_an_id_does_not_parse():
    # The smoke-test sample isn't D<patient><timepoint>; ordering must not crash or drop it.
    cols = ["D00001D1", "smoke_test", "D00001PRE"]
    assert order_samples(cols) == cols


def _matrix():
    # gene: counts across 4 samples
    return pd.DataFrame(
        {
            "D00001PRE": [1, 0, 0, 5],
            "D00001D1": [1, 0, 0, 2],
            "D00001D8": [1, 300, 0, 0],
            "D00001D14": [1, 0, 7, 0],
        },
        index=["widespread", "one_sample_huge", "one_sample_small", "two_samples"],
    )


def test_select_genes_ranks_by_prevalence_not_abundance():
    # "widespread" (4 samples, 4 calls) must outrank "one_sample_huge" (1 sample, 300).
    kept = select_genes(_matrix(), top_n=2)
    assert list(kept.index) == ["widespread", "two_samples"]


def test_select_genes_breaks_prevalence_ties_on_total():
    kept = select_genes(_matrix(), top_n=3)
    # one_sample_huge and one_sample_small are both prevalence 1; 300 beats 7.
    assert list(kept.index)[2] == "one_sample_huge"


def test_select_genes_top_n_zero_keeps_all():
    assert len(select_genes(_matrix(), top_n=0)) == 4


def test_select_genes_top_n_larger_than_matrix_keeps_all():
    assert len(select_genes(_matrix(), top_n=999)) == 4


def test_colourbar_ticks_stay_within_data_range():
    assert colourbar_ticks(302) == [0, 1, 3, 10, 30, 100, 300]
    assert colourbar_ticks(5) == [0, 1, 3]
    assert colourbar_ticks(0) == [0]


def test_truncate_labels_shortens_only_long_names():
    from plot_amr_heatmap import truncate_labels

    names = ["vanG", "Mycobacterium tuberculosis rpoC mutations confer resistance to rifampicin"]
    out = truncate_labels(names, limit=20)
    assert out[0] == "vanG"
    assert len(out[1]) == 20 and out[1].endswith("…")


def test_figure_size_widens_for_long_labels():
    from plot_amr_heatmap import figure_size

    narrow = figure_size(50, 14, 10)
    wide = figure_size(50, 14, 42)
    assert wide[0] > narrow[0]
    assert wide[1] == narrow[1]  # height depends on rows only
