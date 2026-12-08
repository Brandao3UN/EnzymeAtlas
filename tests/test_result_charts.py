"""Verify plotting inputs and the handling of sparse scientific data."""

import pandas as pd
import pytest

from src.protein_analysis import analyze_dataframe, analyze_protein
from src.protein_statistics import mean_amino_acid_composition
from src.result_charts import (
    PAGE_LENGTH, RESIDUES, composition_chart, distribution_chart, distribution_options,
    family_composition, property_observations, residue_chart, residue_positions, sequence_composition, sequence_page,
)


def test_composition_preserves_counts_and_fractions_for_all_twenty_residues():
    data = sequence_composition(analyze_protein("MKACVGLCT"))
    assert data["Residue"].tolist() == list(RESIDUES)
    cys = data.set_index("Residue").loc["C"]
    assert cys["Count"] == 2
    assert cys["Frequency"] == pytest.approx(2 / 9)
    assert data["Frequency"].sum() == pytest.approx(1)
    spec = composition_chart(data).to_dict()
    assert spec["encoding"]["y"]["axis"]["format"] == ".0%"


def test_family_composition_uses_distinct_validated_denominators():
    proteins = analyze_dataframe(pd.DataFrame({"sequence": ["A", "CCC", "X"]}))
    summary = mean_amino_acid_composition(proteins)
    mean = family_composition(summary, "mean_per_protein_frequency").set_index("Residue")
    pooled = family_composition(summary, "pooled_residue_frequency").set_index("Residue")
    assert mean.at["C", "Frequency"] == pytest.approx(.5)
    assert pooled.at["C", "Frequency"] == pytest.approx(.75)
    assert mean.at["C", "Count"] == pooled.at["C", "Count"] == 3


def test_missing_failed_and_nonfinite_observations_do_not_enter_a_plot():
    proteins = pd.DataFrame({
        "accession": ["A", "B", "C", "D"],
        "organism": ["One"] * 4,
        "analysis_status": ["success", "success", "success", "missing_sequence"],
        "gravy": [0.0, None, float("inf"), 3.0],
    })
    points = property_observations(proteins, "gravy")
    assert points["accession"].tolist() == ["A"]
    assert points["value"].tolist() == [0.0]
    assert distribution_options(points) == ["Observations"]
    assert distribution_options(points.iloc[:0]) == ["Observations"]
    distribution_chart(points, "gravy", "Observations").to_dict()


@pytest.mark.parametrize("view", ["Histogram", "Box plot"])
def test_nonconstant_larger_samples_offer_distribution_summaries(view):
    points = pd.DataFrame({"value": range(10), "accession": ["fixture"] * 10,
                           "organism": ["Synthetic fixture"] * 10, "observation": range(1, 11)})
    assert view in distribution_options(points)
    distribution_chart(points, "calculated_length", view).to_dict()
    assert distribution_options(points.assign(value=5)) == ["Observations"]


def test_sequence_highlighting_is_case_insensitive_and_page_positions_are_absolute():
    _, matches = sequence_page("MKaCVGLcT", ["C", "T"], 1)
    assert matches == [4, 8, 9]
    page, matches = sequence_page("A" * PAGE_LENGTH + "cD", ["C"], 2)
    assert matches == [241]
    assert '<mark title="Cysteine · 241">c</mark>' in page
    assert len(page) < 400


def test_composition_tooltip_has_standard_names_and_explicit_family_frequency():
    data = sequence_composition(analyze_protein("AC"))
    spec = composition_chart(
        data, count_title="Pooled residue count", frequency_title="Mean per protein"
    ).to_dict()
    tooltip = spec["encoding"]["tooltip"]
    assert [entry["title"] for entry in tooltip] == [
        "One-letter code", "Three-letter code", "Full name", "Pooled residue count", "Mean per protein"
    ]
    residues = next(iter(spec["datasets"].values()))
    assert len(residues) == 20
    assert next(row for row in residues if row["Residue"] == "C") == {
        "Residue": "C", "Count": 1, "Frequency": 0.5, "ThreeLetter": "Cys", "AminoAcid": "Cysteine"
    }


def test_residue_colors_are_neutral_by_default_and_selection_is_generic():
    data = sequence_composition(analyze_protein("AAAC"))
    assert composition_chart(data).to_dict()["encoding"]["color"] == {"value": "#75CE98"}
    chosen = composition_chart(data, selected="A").to_dict()["encoding"]["color"]
    assert chosen["value"] == "#75CE98"
    assert chosen["condition"]["value"] == "#D6E99A"
    assert "'A'" in chosen["condition"]["test"]
    chart = residue_chart("A", 3, 4, .75).to_dict()
    assert chart["encoding"]["color"]["scale"]["domain"] == ["Alanine", "Other residues"]
    assert list(next(iter(chart["datasets"].values()))[0].values())[-2:] == [3, .75]


def test_empty_selection_and_full_sequence_positions():
    sequence = "C" + "A" * 239 + "lc"
    markup, positions = sequence_page(sequence, [], 1)
    assert "<mark " not in markup
    assert positions == []
    assert residue_positions(sequence, ["L", "C"]) == [1, 241, 242]
    _, second_page = sequence_page(sequence, ["L", "C"], 2)
    assert second_page == [241, 242]
