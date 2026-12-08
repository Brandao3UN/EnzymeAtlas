"""Offline integration from mocked UniProt JSON through summary statistics."""

import json
from math import sqrt

import pandas as pd
import pytest
import requests

from src.protein_analysis import analyze_dataframe
from src.protein_parser import proteins_to_dataframe
from src.protein_statistics import (
    dataset_overview,
    describe_protein_properties,
    grouped_protein_statistics,
    mean_amino_acid_composition,
)
from src.uniprot_client import search_proteins


def _response(records, next_url=None):
    response = requests.Response()
    response.status_code = 200
    response.encoding = "utf-8"
    response._content = json.dumps({"results": records}).encode("utf-8")
    if next_url:
        response.headers["Link"] = f'<{next_url}>; rel="next"'
    return response


def test_paginated_records_keep_annotations_and_produce_expected_statistics(monkeypatch):
    reviewed = "UniProtKB reviewed (Swiss-Prot)"
    first_page = [
        {
            "primaryAccession": "P00001",
            "entryType": reviewed,
            "organism": {"scientificName": "Synthetic taxon"},
            "sequence": {"value": "A", "length": 1, "molWeight": 89},
        },
        {"primaryAccession": "P00002", "sequence": {"value": "AX", "length": 2}},
    ]
    second_page = [
        {
            "primaryAccession": "P00001",
            "entryType": reviewed,
            "organism": {"scientificName": "Synthetic taxon"},
            "sequence": {"value": "CCC", "length": 3, "molWeight": 327},
        },
        {"primaryAccession": "P00003"},
    ]
    pages = iter([
        _response(first_page, "https://rest.uniprot.org/uniprotkb/search?cursor=synthetic"),
        _response(second_page),
    ])
    monkeypatch.setattr(requests, "get", lambda *args, **kwargs: next(pages))

    records = search_proteins("synthetic query", limit=4)
    parsed = proteins_to_dataframe(records)
    parsed.index = pd.Index([4, 4, 2, 4], name="source_row")
    result = analyze_dataframe(parsed)

    assert records == first_page + second_page
    pd.testing.assert_frame_equal(result[parsed.columns], parsed)
    assert result["analysis_status"].tolist() == [
        "success", "invalid_sequence", "success", "missing_sequence"
    ]
    assert result["molecular_weight_da"].iloc[[0, 2]].tolist() == [89, 327]
    assert result["calculated_mass_da"].iloc[[0, 2]].tolist() == pytest.approx(
        [89.0932, 3 * 121.1582 - 2 * 18.0153]
    )
    assert result["calculated_mass_da"].iloc[[1, 3]].isna().all()
    overview = dataset_overview(result)
    assert (overview["total_records"], overview["unique_accessions"]) == (4, 3)
    assert overview["unknown_review_status"] == 2
    assert overview["analysis_success_rate"] == 0.5

    length = describe_protein_properties(result).loc["calculated_length"]
    assert length["count"] == 2
    assert length["mean"] == length["median"] == 2
    assert length["std"] == pytest.approx(sqrt(2))
    grouped = grouped_protein_statistics(result, "organism")
    missing_group = grouped[grouped["group"].isna() & grouped["property"].eq("calculated_length")]
    assert missing_group["group_size"].item() == 2
    assert missing_group["successful_analyses"].item() == 0
    assert missing_group["mean"].isna().all()

    composition = mean_amino_acid_composition(result)
    assert composition["total_residue_count"].sum() == 4
    assert composition.loc["A", "mean_per_protein_frequency"] == 0.5
    assert composition.loc["A", "pooled_residue_frequency"] == 0.25


def test_empty_search_keeps_a_usable_schema(monkeypatch):
    monkeypatch.setattr(requests, "get", lambda *args, **kwargs: _response([]))
    result = analyze_dataframe(proteins_to_dataframe(search_proteins("synthetic query")))
    assert result.empty
    assert str(result["calculated_length"].dtype) == "Int64"
    assert str(result["reviewed"].dtype) == "boolean"
    assert dataset_overview(result)["analysis_success_rate"] is None
    assert describe_protein_properties(result)["std"].isna().all()
    assert grouped_protein_statistics(result, "reviewed").empty
    assert mean_amino_acid_composition(result)["pooled_residue_frequency"].isna().all()
