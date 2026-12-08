"""Verify summary statistics on synthetic records."""

from copy import deepcopy
from math import sqrt

import pandas as pd
import pytest

from src.protein_analysis import analyze_dataframe
from src.protein_statistics import (
    dataset_overview,
    describe_protein_properties,
    grouped_protein_statistics,
    mean_amino_acid_composition,
)


@pytest.fixture
def enriched():
    return analyze_dataframe(pd.DataFrame({
        "accession": ["fixture_a", "fixture_a", "fixture_b", "fixture_c"],
        "organism": pd.Categorical(["fixture taxon", "fixture taxon", "other taxon", None],
                                   categories=["fixture taxon", "other taxon", "unused"]),
        "reviewed": pd.array([True, False, None, None], dtype="boolean"),
        "sequence": pd.array(["A", "CCC", "X", None], dtype="string"),
    }, index=[3, 5, 5, 2]))


def test_overview_counts_records_and_unique_accessions_separately(enriched):
    assert dataset_overview(enriched) == {
        "total_records": 4,
        "unique_accessions": 3,
        "unique_organisms": 2,
        "reviewed_records": 1,
        "unreviewed_records": 1,
        "unknown_review_status": 2,
        "successful_analyses": 2,
        "missing_sequences": 1,
        "invalid_sequences": 1,
        "analysis_success_rate": 0.5,
    }


def test_numeric_properties_are_hand_verifiable_and_ignore_failed_rows(enriched):
    length_column = enriched.columns.get_loc("calculated_length")
    enriched.iloc[2, length_column] = 100
    result = describe_protein_properties(enriched)
    assert len(result) == 8
    assert result.loc["calculated_length"].to_dict() == {
        "count": 2, "mean": 2.0, "median": 2.0,
        "std": pytest.approx(sqrt(2)), "min": 1.0, "max": 3.0,
    }
    assert result.loc["cysteine_fraction", "mean"] == 0.5
    assert result.loc["calculated_mass_da", "mean"] == pytest.approx(
        (89.0932 + (3 * 121.1582 - 2 * 18.0153)) / 2
    )


def test_overview_accepts_categorical_boolean_review_status(enriched):
    expected = dataset_overview(enriched)
    categorical = enriched.assign(reviewed=enriched["reviewed"].astype("category"))
    assert dataset_overview(categorical) == expected


def test_missing_observations_and_single_observation_std(enriched):
    enriched.iloc[0, enriched.columns.get_loc("gravy")] = pd.NA
    row = describe_protein_properties(enriched).loc["gravy"]
    assert row["count"] == 1
    assert row["mean"] == row["median"] == row["min"] == row["max"] == 2.5
    assert pd.isna(row["std"])


@pytest.mark.parametrize("group_by, groups, sizes, successes", [
    ("organism", ["fixture taxon", "other taxon"], [2, 1, 1], [2, 0, 0]),
    ("reviewed", [True, False], [1, 1, 2], [1, 1, 0]),
])
def test_group_summaries_keep_missing_labels(enriched, group_by, groups, sizes, successes):
    result = grouped_protein_statistics(enriched, group_by)
    lengths = result[result["property"].eq("calculated_length")]
    assert len(result) == len(sizes) * 8
    assert lengths["group"].dropna().tolist() == groups
    assert lengths["group"].isna().sum() == 1
    assert lengths["group_size"].tolist() == sizes
    assert lengths["successful_analyses"].tolist() == successes
    assert lengths["count"].tolist() == successes
    assert pd.isna(lengths.iloc[-1]["mean"])


def test_composition_distinguishes_equal_protein_and_residue_weighting(enriched):
    result = mean_amino_acid_composition(enriched)
    assert result.index.tolist() == list("ACDEFGHIKLMNPQRSTVWY")
    assert result.loc["A"].to_dict() == {
        "mean_per_protein_frequency": 0.5,
        "pooled_residue_frequency": 0.25,
        "total_residue_count": 1,
    }
    assert result.loc["C", "mean_per_protein_frequency"] == 0.5
    assert result.loc["C", "pooled_residue_frequency"] == 0.75
    assert result["total_residue_count"].sum() == 4
    assert result["mean_per_protein_frequency"].sum() == pytest.approx(1.0)
    assert result["pooled_residue_frequency"].sum() == pytest.approx(1.0)


@pytest.mark.parametrize("group_by", ["organism", "reviewed", "taxonomy_id"])
def test_group_label_dtype_matches_source_for_empty_and_populated_output(enriched, group_by):
    enriched["taxonomy_id"] = pd.array([2**53, 2**53 + 1, None, None], dtype="Int64")
    for frame in (enriched, enriched.iloc[:0]):
        assert grouped_protein_statistics(frame, group_by)["group"].dtype == frame[group_by].dtype
    if group_by == "taxonomy_id":
        labels = grouped_protein_statistics(enriched, group_by)["group"].dropna().unique()
        assert labels.tolist() == [2**53, 2**53 + 1]


@pytest.mark.parametrize("start, rate", [(2, 0.0), (4, None)])
def test_empty_and_unsuccessful_data(enriched, start, rate):
    subset = enriched.iloc[start:]
    assert dataset_overview(subset)["analysis_success_rate"] == rate
    stats = describe_protein_properties(subset)
    assert stats["count"].eq(0).all()
    assert stats.drop(columns="count").isna().all().all()
    composition = mean_amino_acid_composition(subset)
    assert composition["total_residue_count"].eq(0).all()
    assert composition.drop(columns="total_residue_count").isna().all().all()
    grouped = grouped_protein_statistics(subset, "organism")
    assert grouped.empty == subset.empty
    assert grouped["successful_analyses"].eq(0).all()


@pytest.mark.parametrize("function, args, missing", [
    (dataset_overview, (), "reviewed"),
    (describe_protein_properties, (), "gravy"),
    (grouped_protein_statistics, ("organism",), "calculated_length"),
    (mean_amino_acid_composition, (), "amino_acid_counts"),
])
def test_required_columns(enriched, function, args, missing):
    with pytest.raises(ValueError, match=missing):
        function(enriched.drop(columns=missing), *args)


def test_invalid_grouping_columns(enriched):
    with pytest.raises(ValueError, match="nonexistent"):
        grouped_protein_statistics(enriched, "nonexistent")
    enriched["unhashable"] = [[] for _ in range(len(enriched))]
    with pytest.raises(ValueError, match="hashable"):
        grouped_protein_statistics(enriched, "unhashable")


def test_unexpected_status_review_and_numeric_values_raise(enriched):
    with pytest.raises(ValueError, match="analysis_status"):
        dataset_overview(enriched.assign(analysis_status="unknown"))
    with pytest.raises(ValueError, match="reviewed"):
        dataset_overview(enriched.assign(reviewed=1))
    with pytest.raises(ValueError, match="gravy"):
        describe_protein_properties(enriched.assign(gravy=float("inf")))


def test_inconsistent_composition_is_rejected(enriched):
    frequencies = enriched.iloc[0]["amino_acid_frequencies"].copy()
    frequencies["A"] = 0.5
    enriched.iat[0, enriched.columns.get_loc("amino_acid_frequencies")] = frequencies
    with pytest.raises(ValueError, match="agree with the residue counts"):
        mean_amino_acid_composition(enriched)


def test_all_functions_preserve_input(enriched):
    original_rows = deepcopy(enriched.to_dict(orient="records"))
    original = enriched.copy()
    dataset_overview(enriched)
    describe_protein_properties(enriched)
    grouped_protein_statistics(enriched, "organism")
    mean_amino_acid_composition(enriched)
    pd.testing.assert_frame_equal(enriched, original)
    assert enriched.to_dict(orient="records") == original_rows
