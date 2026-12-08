"""Exercise local filtering with synthetic data and duplicate index labels."""

import pandas as pd
import pytest

from src.dataset_filters import DatasetFilters, category_options, matching_positions, numeric_bounds
from src.protein_analysis import analyze_dataframe


@pytest.fixture
def proteins():
    return analyze_dataframe(pd.DataFrame({
        "accession": ["P00001", "P00001", "P00002", "P00003"],
        "protein_name": ["Alpha[1]", "Alpha[2]", "Beta", "Gamma"],
        "organism": ["Bacterium", "Human", "Human", None],
        "ec_numbers": [("1.8.5.4",), ("1.8.5.8", "1.8.5.4"), (), ()],
        "reviewed": pd.array([True, False, None, False], dtype="boolean"),
        "sequence": ["AC", "ACCC", None, "A"],
    }, index=[4, 4, 3, 4]))


def test_literal_case_insensitive_text_and_input_preservation(proteins):
    original = proteins.copy(deep=True)
    filters = DatasetFilters(text={"accession": "p00001", "protein_name": "["})
    assert matching_positions(proteins, filters) == [0, 1]
    pd.testing.assert_frame_equal(original, proteins)


def test_categories_use_or_within_and_and_between(proteins):
    active = DatasetFilters(categories={"organism": ["Human", None], "reviewed": ["Unreviewed", None]})
    assert matching_positions(proteins, active) == [1, 2, 3]
    assert category_options(proteins, "reviewed") == ["Reviewed", "Unreviewed", None]
    active.categories["analysis_status"] = ["missing_sequence"]
    assert matching_positions(proteins, active) == [2]


def test_ec_lists_match_any_selection_or_missing(proteins):
    assert category_options(proteins, "ec_numbers") == ["1.8.5.4", "1.8.5.8", None]
    assert matching_positions(proteins, DatasetFilters(categories={"ec_numbers": ["1.8.5.8", None]})) == [1, 2, 3]
    assert matching_positions(proteins, DatasetFilters(categories={"ec_numbers": ["1.8.5.4"]})) == [0, 1]


def test_numeric_boundaries_include_endpoints_and_exclude_missing(proteins):
    assert numeric_bounds(proteins)["calculated_length"] == (1, 4)
    assert matching_positions(proteins, DatasetFilters()) == [0, 1, 2, 3]
    active = DatasetFilters(ranges={"calculated_length": (2, 4), "cysteine_fraction": (0.5, 0.75)})
    assert matching_positions(proteins, active) == [0, 1]
    active.ranges["gravy"] = (100, 200)
    assert matching_positions(proteins, active) == []
    assert matching_positions(proteins.iloc[:0], DatasetFilters(categories={"ec_numbers": [None]})) == []
    assert numeric_bounds(proteins.iloc[:0]) == {}
