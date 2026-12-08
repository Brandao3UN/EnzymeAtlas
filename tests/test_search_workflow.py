"""Verify orchestration independently of Streamlit using synthetic records."""

from copy import deepcopy

from datetime import datetime, timezone

import pandas as pd
import pytest

from src import search_workflow as workflow, uniprot_client


METADATA = uniprot_client.RetrievalMetadata(datetime.now(timezone.utc))


@pytest.mark.parametrize(
    "value,is_ec_number,review,expected",
    [
        (" 1.8.5.4 ", True, "Reviewed", "(ec:1.8.5.4) AND reviewed:true"),
        ("ec:1.8.5.4 OR ec:1.8.5.8", False, "Unreviewed",
         "(ec:1.8.5.4 OR ec:1.8.5.8) AND reviewed:false"),
        (" ec:1.8.5.8 ", False, "Both", " ec:1.8.5.8 "),
    ],
)
def test_query_construction(value, is_ec_number, review, expected):
    assert workflow.build_family_query(value, is_ec_number=is_ec_number, review_status=review) == expected


def test_rejects_bad_ec_number_and_excessive_limit():
    with pytest.raises(ValueError, match="four-part notation"):
        workflow.build_family_query("not an EC", is_ec_number=True, review_status="Both")
    with pytest.raises(ValueError, match="between 1 and 1,000"):
        workflow.search_family("ec:1.8.5.8", 1001)


def test_lookup_preserves_raw_annotations_and_calculates_properties(monkeypatch):
    record = {
        "primaryAccession": "P00001",
        "sequence": {"value": "AC", "length": 2, "molWeight": 192},
        "references": [{"syntheticFixture": {"text": "Source annotation"}}],
    }
    original = deepcopy(record)
    monkeypatch.setattr(uniprot_client, "fetch_protein_with_metadata", lambda accession: (record, METADATA))
    result = workflow.lookup_protein("P00001")
    assert result.records == [original]
    assert record == original
    row = result.proteins.iloc[0]
    assert row["molecular_weight_da"] == 192
    assert row["calculated_mass_da"] == pytest.approx(89.0932 + 121.1582 - 18.0153)
    assert row["cysteine_fraction"] == 0.5


def test_family_summary_keeps_unsuccessful_records(monkeypatch):
    def search(query, limit):
        assert (query, limit) == ("ec:1.8.5.8", 2)
        return [
            {"primaryAccession": "P00001", "sequence": {"value": "ACD", "length": 3}},
            {"primaryAccession": "P00002"},
        ]

    monkeypatch.setattr(uniprot_client, "search_proteins_with_metadata", lambda query, limit, on_page=None: (search(query, limit), METADATA))
    result = workflow.search_family("ec:1.8.5.8", 2)
    assert result.proteins["analysis_status"].tolist() == ["success", "missing_sequence"]
    assert result.overview["analysis_success_rate"] == 0.5
    assert result.statistics.at["calculated_length", "count"] == 1
    assert result.statistics.at["calculated_length", "mean"] == 3
    assert pd.isna(result.statistics.at["calculated_length", "std"])


def test_literal_discovery_quotes_and_restrictions():
    assert workflow.build_discovery_query(
        '"SQOR"', by_gene=True, organism="Homo sapiens", review_status="Unreviewed"
    ) == '(gene_exact:"SQOR") AND organism_name:"Homo sapiens" AND reviewed:false'
    assert workflow.build_discovery_query(
        'Hexokinase (A/B) "alpha"', by_gene=False, organism="9606", review_status="Both"
    ) == r'(protein_name:"Hexokinase (A/B) \"alpha\"") AND organism_id:9606'
    assert workflow.build_family_query(
        "Sulfide quinone oxidoreductase", is_ec_number=False, is_name=True,
        organism="Homo sapiens", review_status="Reviewed",
    ) == '(protein_name:"Sulfide quinone oxidoreductase") AND organism_name:"Homo sapiens" AND reviewed:true'


@pytest.mark.parametrize("value", ['"missing end', "", '""', "x\ny", "???"])
def test_discovery_rejects_malformed_text(value):
    with pytest.raises(ValueError):
        workflow.build_discovery_query(value, by_gene=False)


def test_advanced_expression_is_preserved_and_grouped():
    query = '  (gene_exact:SQOR OR protein_name:"A (B)") AND NOT ec:1.2.3.4 '
    assert workflow.build_family_query(query, is_ec_number=False, review_status="Both") == query
    assert workflow.build_family_query(query, is_ec_number=False, review_status="Reviewed", organism="9606") == (
        f"({query}) AND organism_id:9606 AND reviewed:true"
    )
    for malformed in ('(', 'gene:"x', '())', 'abc\\'):
        with pytest.raises(ValueError, match="quotes"):
            workflow.build_family_query(malformed, is_ec_number=False, review_status="Both")


def test_discovery_bounds_candidates_and_analyzes_only_selected_record(monkeypatch):
    entries = [
        {"primaryAccession": "P00001"},
        {"primaryAccession": "P00002", "sequence": {"value": "AC", "length": 2}},
    ]
    calls = []

    def retrieve(query, limit):
        calls.append((query, limit))
        return entries, METADATA

    monkeypatch.setattr(uniprot_client, "search_proteins_with_metadata", retrieve)
    discovered = workflow.discover_proteins('protein_name:"Test"')
    assert discovered.candidates[0]["protein_name"] is None
    assert discovered.candidates[0]["reviewed"] is None
    with pytest.raises(ValueError, match="current discovery"):
        workflow.analyze_candidate(discovered, -1)

    def unexpected_lookup(accession):
        pytest.fail(f"Unnecessary request for {accession}")

    result = workflow.analyze_candidate(discovered, 1, lookup=unexpected_lookup)
    assert result.records == [entries[1]]
    assert result.retrieved_at == METADATA.retrieved_at
    assert result.proteins.iloc[0]["cysteine_fraction"] == 0.5
    assert calls == [('protein_name:"Test"', workflow.DISCOVERY_LIMIT)]
    fallback_calls = []
    assert workflow.analyze_candidate(
        discovered, 0, lookup=lambda accession: fallback_calls.append(accession) or result,
    ) is result
    assert fallback_calls == ["P00001"]


def test_interactive_inputs_are_rejected_at_limits_without_truncation():
    with pytest.raises(ValueError, match="20,000"):
        workflow.analyze_sequence("A" * (workflow.MAX_RAW_SEQUENCE_LENGTH + 1))
    with pytest.raises(ValueError, match="2,048"):
        workflow.build_family_query("A" * (workflow.MAX_QUERY_LENGTH + 1), is_ec_number=False, review_status="Both")


@pytest.mark.parametrize("limit", [250, 500, 1000])
def test_large_limits_reach_client_and_report_completed_stages(monkeypatch, limit):
    records = [{"primaryAccession": "P00001", "sequence": {"value": "AC"}}]

    def retrieve(query, requested, *, on_page):
        assert (query, requested) == ("fixture", limit)
        on_page(uniprot_client.RetrievalProgress(1, requested, 1))
        return records, METADATA

    monkeypatch.setattr(uniprot_client, "search_proteins_with_metadata", retrieve)
    progress = []
    result = workflow.search_family("fixture", limit, on_progress=progress.append)
    assert result.records == records
    assert result.requested_limit == limit
    assert result.retrieved_at == METADATA.retrieved_at
    assert progress == [uniprot_client.RetrievalProgress(1, limit, 1), "characterization", "statistics"]


@pytest.mark.parametrize("setting", ["0", "1001", "-1", "fifty", "1.5", ""])
def test_malformed_retrieval_cap_is_rejected(monkeypatch, setting):
    monkeypatch.setenv(workflow.FAMILY_LIMIT_ENV, setting)
    with pytest.raises(ValueError, match=workflow.FAMILY_LIMIT_ENV):
        workflow.configured_family_limit()


def test_deployment_cap_restricts_requested_limit_before_retrieval(monkeypatch):
    monkeypatch.setenv(workflow.FAMILY_LIMIT_ENV, "250")
    assert workflow.configured_family_limit() == 250
    for limit in [251, 0, True, 1.5]:
        with pytest.raises(ValueError, match="between 1 and 250"):
            workflow.search_family("fixture", limit)
