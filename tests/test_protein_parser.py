"""Tests with synthetic JSON fixtures, not biological records."""

from copy import deepcopy

import pandas as pd
import pytest

from src.protein_parser import parse_protein, proteins_to_dataframe


EXPECTED_DTYPES = {
    "accession": "string",
    "protein_name": "string",
    "gene_name": "string",
    "organism": "string",
    "taxonomy_id": "Int64",
    "ec_numbers": "object",
    "sequence": "string",
    "sequence_length": "Int64",
    "molecular_weight_da": "Int64",
    "reviewed": "boolean",
}


@pytest.fixture
def synthetic_record():
    return {
        "primaryAccession": "P00001",
        "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "proteinDescription": {
            "recommendedName": {
                "fullName": {"value": "Synthetic enzyme fixture"},
                "ecNumbers": [{"value": "2.7.1.1"}],
            },
            "alternativeNames": [{"fullName": {"value": "Synthetic alternative"}}],
        },
        "genes": [{"geneName": {"value": "FIXTURE1"}}],
        "organism": {"scientificName": "Synthetic organism fixture", "taxonId": 123},
        "sequence": {"value": "ACDXU", "length": 5, "molWeight": 1234},
    }


def test_complete_record(synthetic_record):
    assert parse_protein(synthetic_record) == {
        "accession": "P00001",
        "protein_name": "Synthetic enzyme fixture",
        "gene_name": "FIXTURE1",
        "organism": "Synthetic organism fixture",
        "taxonomy_id": 123,
        "ec_numbers": ["2.7.1.1"],
        "sequence": "ACDXU",
        "sequence_length": 5,
        "molecular_weight_da": 1234,
        "reviewed": True,
    }


def test_optional_missing_fields_and_explicit_nulls():
    parsed = parse_protein({"primaryAccession": "P00001", "organism": None})
    assert list(parsed) == list(EXPECTED_DTYPES)
    assert parsed["accession"] == "P00001"
    assert parsed["ec_numbers"] == []
    assert all(
        value is None
        for field, value in parsed.items()
        if field not in {"accession", "ec_numbers"}
    )


def test_sequence_without_reported_length_or_mass():
    parsed = parse_protein({"primaryAccession": "P00001", "sequence": {"value": "ACX"}})
    assert parsed["sequence"] == "ACX"
    assert parsed["sequence_length"] is None
    assert parsed["molecular_weight_da"] is None


@pytest.mark.parametrize("name_field", ["alternativeNames", "submissionNames"])
def test_protein_name_falls_back_to_first_available_full_name(name_field):
    record = {
        "primaryAccession": "P00001",
        "entryType": "UniProtKB unreviewed (TrEMBL)",
        "proteinDescription": {
            "recommendedName": {},
            name_field: [{}, {"fullName": {"value": "Synthetic fallback"}}],
        },
        "genes": [{}, {"geneName": {"value": "FIXTURE2"}}],
    }
    parsed = parse_protein(record)
    assert parsed["protein_name"] == "Synthetic fallback"
    assert parsed["gene_name"] == "FIXTURE2"
    assert parsed["reviewed"] is False


def test_collects_distinct_ec_numbers_in_order(synthetic_record):
    description = synthetic_record["proteinDescription"]
    description["alternativeNames"][0]["ecNumbers"] = [{"value": "2.7.1.-"}]
    description["includes"] = [{"recommendedName": {"ecNumbers": [{"value": "2.7.1.n2"}]}}]
    description["contains"] = [{"submissionNames": [{"ecNumbers": [{"value": "1.-.-.-"}]}]}]
    synthetic_record["comments"] = [
        {"commentType": "CATALYTIC ACTIVITY", "reaction": {"ecNumber": "2.7.1.1"}},
        {"commentType": "CATALYTIC ACTIVITY", "reaction": {"ecNumber": "2.7.1.2"}},
        {"commentType": "CATALYTIC ACTIVITY", "reaction": {}},
    ]

    assert parse_protein(synthetic_record)["ec_numbers"] == [
        "2.7.1.1",
        "2.7.1.-",
        "2.7.1.n2",
        "1.-.-.-",
        "2.7.1.2",
    ]


@pytest.mark.parametrize(
    "record,field",
    [
        ([], "JSON object"),
        ({}, "primaryAccession"),
        ({"primaryAccession": "synthetic"}, "primaryAccession"),
        ({"primaryAccession": 123}, "primaryAccession"),
        ({"organism": {"taxonId": "123"}}, "organism.taxonId"),
        ({"sequence": []}, "sequence"),
        ({"sequence": {"value": "AC D"}}, "sequence.value"),
        ({"sequence": {"value": "ACD", "length": 4}}, "sequence.length"),
        ({"sequence": {"molWeight": True}}, "sequence.molWeight"),
        ({"genes": [{}, None]}, "genes"),
        ({"entryType": "unknown"}, "entryType"),
        ({"proteinDescription": {"alternativeNames": "invalid"}}, "alternativeNames"),
        (
            {"proteinDescription": {"recommendedName": {"ecNumbers": [{"value": "invalid"}]}}},
            "ecNumbers",
        ),
    ],
)
def test_malformed_records_raise_field_specific_errors(record, field):
    if isinstance(record, dict) and record and "primaryAccession" not in record:
        record = {"primaryAccession": "P00001", **record}
    with pytest.raises(ValueError) as error:
        parse_protein(record)
    assert field in str(error.value)


def test_dataframe_has_stable_dtypes_for_empty_and_mixed_records(synthetic_record):
    empty = proteins_to_dataframe([])
    mixed = proteins_to_dataframe(iter([synthetic_record, {"primaryAccession": "P00002"}]))

    assert empty.empty
    for frame in (empty, mixed):
        assert list(frame.columns) == list(EXPECTED_DTYPES)
        assert frame.dtypes.astype(str).to_dict() == EXPECTED_DTYPES
    assert mixed.loc[0, "ec_numbers"] == ["2.7.1.1"]
    assert mixed.loc[1, "ec_numbers"] == []
    for field in ("taxonomy_id", "sequence", "sequence_length", "molecular_weight_da", "reviewed"):
        assert pd.isna(mixed.loc[1, field])


def test_parsing_and_changing_output_preserves_input(synthetic_record):
    original = deepcopy(synthetic_record)
    parsed = parse_protein(synthetic_record)
    frame = proteins_to_dataframe([synthetic_record])
    parsed["ec_numbers"].append("2.7.1.2")
    frame.at[0, "ec_numbers"].clear()
    assert synthetic_record == original
