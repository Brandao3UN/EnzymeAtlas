"""Exercise the Streamlit forms with offline synthetic UniProt responses."""

from datetime import datetime, timezone
from pathlib import Path

import pytest
import requests
import streamlit as st
from streamlit.testing.v1 import AppTest

from src import uniprot_client

APP_PATH = Path(__file__).resolve().parents[1] / "app.py"
SQR_QUERY = "(ec:1.8.5.4 OR ec:1.8.5.8)"


@pytest.fixture
def requests_made(monkeypatch):
    calls = []

    def forbidden(*args, **kwargs):
        pytest.fail("App tests must not make live UniProt requests.")

    monkeypatch.setattr(requests.sessions.Session, "request", forbidden)

    def lookup(accession):
        calls.append(("accession", accession))
        if accession == "P00002":
            raise uniprot_client.UniProtError("Synthetic UniProt failure.")
        return {
            "primaryAccession": accession,
            "sequence": {"value": "ACDC", "length": 4, "molWeight": 411},
            "organism": {"scientificName": "Synthetic organism fixture"},
            "comments": [{"commentType": "FUNCTION", "texts": [{"value": "Synthetic fixture"}]}],
        }

    def family(query, limit):
        calls.append(("family", query, limit))
        if query.startswith("none"):
            return []
        if query.startswith("unusable"):
            return [{"primaryAccession": "P00003", "sequence": {"value": "AX", "length": 2}}]
        return [lookup("P00001")]

    metadata = uniprot_client.RetrievalMetadata(datetime.now(timezone.utc), 27, "2026_04", "04-November-2026")
    monkeypatch.setattr(uniprot_client, "fetch_protein_with_metadata", lambda accession: (lookup(accession), metadata))
    monkeypatch.setattr(uniprot_client, "search_proteins_with_metadata", lambda query, limit, on_page=None: (family(query, limit), metadata))
    return calls


@pytest.fixture
def app(requests_made):
    st.cache_data.clear()
    return AppTest.from_file(str(APP_PATH)).run()


def select_mode(app, mode):
    return app.segmented_control(key="search_mode").set_value(mode).run()


def submit(app):
    return app.button(key="run_analysis").click().run()


def test_initial_layout_loads_with_protein_lookup(app):
    assert not app.exception
    assert app.segmented_control(key="search_mode").options == [
        ":material/search: Protein lookup",
        ":material/layers: Enzyme family",
        ":material/genetics: Raw sequence",
    ]
    assert app.segmented_control(key="search_mode").value == "Protein lookup"
    assert [field.label for field in app.text_input] == ["UniProt accession"]
    assert not app.text_area
    assert not app.sidebar.button


def test_family_mode_displays_ec_review_and_limit_controls(app):
    select_mode(app, "Enzyme family")
    assert not app.exception
    assert [field.label for field in app.text_input] == ["EC number", "Organism (optional)"]
    assert app.selectbox(key="review_status").options == ["Reviewed", "Unreviewed", "Both"]
    presets = app.selectbox(key="retrieval_preset")
    assert presets.options == ["50", "100", "250", "500", "1,000", "Custom"]
    assert presets.value == 100
    presets.select("Custom").run()
    limit = app.number_input(key="retrieval_limit")
    assert (limit.min, limit.max, limit.value) == (1, 1000, 100)


def test_sqr_preset_switches_to_editable_advanced_query(app):
    select_mode(app, "Enzyme family")
    app.selectbox(key="retrieval_preset").select("Custom").run()
    app.selectbox(key="review_status").select("Both")
    app.number_input(key="retrieval_limit").set_value(25)
    submit(app)
    app.button(key="sqr_preset").click().run()

    assert not app.exception
    assert not app.warning
    assert app.segmented_control(key="family_query_kind").value == "Advanced UniProt query"
    assert [field.label for field in app.text_input] == ["Advanced UniProt query", "Organism (optional)"]
    assert app.text_input(key="family_query").value == SQR_QUERY
    assert app.selectbox(key="review_status").value == "Both"
    assert app.number_input(key="retrieval_limit").value == 25
    custom_query = f"{SQR_QUERY} AND organism_id:9606"
    app.text_input(key="family_query").set_value(custom_query)
    submit(app)
    assert app.text_input(key="family_query").value == custom_query
    assert not app.exception
    assert app.subheader[0].value == "Physicochemical summary"
    table = next(element.value for element in app.dataframe if "accession" in element.value)
    assert table["accession"].tolist() == ["P00001"]


def test_sqr_preset_is_available_from_other_modes(app):
    select_mode(app, "Raw sequence")
    submit(app)
    assert app.warning

    app.button(key="sqr_preset").click().run()

    assert not app.exception
    assert not app.warning
    assert not app.text_area
    assert app.segmented_control(key="search_mode").value == "Enzyme family"
    assert app.text_input(key="family_query").value == SQR_QUERY


def test_mode_switch_clears_feedback_and_only_shows_current_inputs(app):
    app.text_input(key="accession").set_value("Q9Y6N5")
    submit(app)
    assert not app.exception
    assert app.subheader[0].value == "UniProtKB Q9Y6N5"

    select_mode(app, "Raw sequence")
    assert not app.exception
    assert not app.info
    assert not app.text_input
    assert [field.label for field in app.text_area] == ["Amino acid sequence"]
    assert app.text_area(key="raw_sequence").value == ""
    app.text_area(key="raw_sequence").set_value("ACDE\nFGH")
    submit(app)
    assert app.text_area(key="raw_sequence").value == "ACDE\nFGH"
    assert "position 5" in app.warning[0].value
    assert "previous successful analysis" in app.info[0].value
    assert app.subheader[0].value == "UniProtKB Q9Y6N5"

    select_mode(app, "Protein lookup")
    assert not app.exception
    assert not app.info
    assert not app.text_area
    assert app.text_input(key="accession").value == ""


def test_blank_submission_gives_guidance_and_no_results(app):
    submit(app)
    assert not app.exception
    assert app.warning[0].value == "Enter a UniProt accession."
    assert not app.dataframe


def test_lookup_shows_calculated_properties_and_unmodified_record(app, requests_made):
    assert not requests_made
    app.text_input(key="accession").set_value(" q9y6n5 ")
    submit(app)
    assert not app.exception
    assert requests_made == [("accession", "Q9Y6N5")]
    assert any("Synthetic fixture" in block.value for block in app.json)
    assert app.dataframe[0].value.set_index("Residue").loc["C", "Count"] == 2
    app.run()
    assert requests_made == [("accession", "Q9Y6N5")]
    assert app.subheader[0].value == "UniProtKB Q9Y6N5"


def test_raw_sequence_calculates_properties_without_uniprot(app, requests_made):
    select_mode(app, "Raw sequence")
    app.text_area(key="raw_sequence").set_value("ACCC")
    submit(app)
    assert not app.exception
    assert not requests_made
    assert app.dataframe[0].value.set_index("Residue").loc["C", "Frequency"] == 0.75


def test_failed_lookup_keeps_the_previous_result_labeled(app):
    app.text_input(key="accession").set_value("P00001")
    submit(app)
    assert app.dataframe

    app.text_input(key="accession").set_value("P00002")
    submit(app)
    assert not app.exception
    assert app.error[0].value == "Synthetic UniProt failure."
    assert "previous successful analysis" in app.info[0].value
    assert app.subheader[0].value == "UniProtKB P00001"


def test_empty_family_search_has_a_distinct_message(app, requests_made):
    app.button(key="sqr_preset").click().run()
    app.text_input(key="family_query").set_value("none")
    app.selectbox(key="review_status").select("Both")
    submit(app)
    assert not app.exception
    assert requests_made == [("family", "none", 100)]
    assert app.info[0].value == "No UniProt entries matched this query."


def test_family_visual_controls_and_record_inspection_use_stored_results(app, requests_made):
    app.button(key="sqr_preset").click().run()
    submit(app)
    before = requests_made.copy()
    assert before
    app.selectbox(key="result_property_1").select("Aromaticity (%)").run()
    app.selectbox(key="result_group_1").select("Review status").run()
    app.segmented_control(key="result_frequency_1").set_value("Pooled residues").run()
    app.selectbox(key="result_protein_1").select("P00001 · record 1").run()
    assert not app.exception
    assert any(item.value == "UniProtKB P00001" for item in app.subheader)
    assert app.selectbox(key="result_record_0_1_composition").value is None
    assert not app.pills(key="result_record_0_1_residues").value
    assert not any(item.value.endswith("Cysteine profile") for item in app.subheader)
    app.pills(key="result_record_0_1_residues").set_value(["A", "D"]).run()
    sequence_html = next(item.proto.body for item in app.get("html") if "ea-sequence-view" in item.proto.body)
    assert '<mark title="Alanine · 1">A</mark>' in sequence_html
    assert '<mark title="Aspartic acid · 3">D</mark>' in sequence_html
    assert requests_made == before


def test_unsuccessful_family_records_remain_visible(app, requests_made):
    app.button(key="sqr_preset").click().run()
    app.text_input(key="family_query").set_value("unusable")
    app.selectbox(key="review_status").select("Both")
    submit(app)
    assert not app.exception
    assert app.warning
    table = next(element.value for element in app.dataframe if "accession" in element.value)
    assert table["analysis_status"].tolist() == ["invalid_sequence"]
    assert table["analysis_error"].str.contains("Unsupported").all()
    assert not app.get("vega_lite_chart")
    assert requests_made == [("family", "unusable", 100)]


def test_filter_selection_export_scopes_and_reset_use_cached_data(app, requests_made, monkeypatch):
    from io import StringIO
    import json

    import pandas as pd

    downloads = {}
    original_download = st.download_button

    def capture(label, data, **kwargs):
        downloads[label] = data
        return original_download(label, data, **kwargs)

    monkeypatch.setattr(st, "download_button", capture)
    app.button(key="sqr_preset").click().run()
    submit(app)
    original_timestamp = app.session_state["analysis_result"].retrieved_at
    calls = requests_made.copy()
    app.selectbox(key="result_protein_1").select("P00001 · record 1").run()
    app.text_input(key="result_filter_1_0_accession").set_value("unknown").run()
    assert not app.exception
    assert not any(item.value == "UniProtKB P00001" for item in app.subheader)
    assert any("No records match" in item.value for item in app.info)
    context = json.loads(downloads["Provenance JSON"]())
    assert context["filtered_record_count"] == context["export_record_count"] == 0
    assert context["total_database_matches"] == 27
    assert context["review_status_selection"] == "Reviewed"
    assert context["submitted_query_or_accession"] == SQR_QUERY

    app.radio(key="result_export_scope_1").set_value("retrieved").run()
    context = json.loads(downloads["Provenance JSON"]())
    assert context["export_record_count"] == 1
    assert context["filtered_record_count"] == 0
    assert context["applied_export_filters"] == {}
    assert context["retrieved_at"] == original_timestamp.isoformat()
    descriptive = pd.read_csv(StringIO(downloads["Descriptive statistics CSV"]())).set_index("property")
    assert descriptive.at["calculated_length", "mean"] == 4
    app.button(key="result_reset_filters").click().run()
    assert app.text_input(key="result_filter_1_1_accession").value == ""
    assert app.selectbox(key="result_protein_1").value is None
    assert not app.exception
    submit(app)
    assert app.session_state["analysis_result"].retrieved_at == original_timestamp
    assert app.text_input(key="result_filter_2_0_accession").value == ""
    assert requests_made == calls


def test_filter_recalculates_statistics_for_successful_rows_only(app, requests_made, monkeypatch):
    original = uniprot_client.search_proteins_with_metadata

    def family(query, limit, *, on_page=None):
        records, metadata = original(query, limit, on_page=on_page)
        return records + [
            {"primaryAccession": "P00004", "sequence": {"value": "AC"}},
            {"primaryAccession": "P00005"},
        ], metadata

    monkeypatch.setattr(uniprot_client, "search_proteins_with_metadata", family)
    app.button(key="sqr_preset").click().run()
    submit(app)
    calls = requests_made.copy()
    app.multiselect(key="result_filter_1_0_reviewed").set_value([None]).run()
    assert not app.exception
    app.multiselect(key="result_filter_1_0_properties").set_value(["calculated_length"]).run()
    app.slider(key="result_filter_1_0_range_calculated_length").set_value((2.0, 2.0)).run()
    assert not app.exception
    properties = next(item.value for item in app.dataframe if "Length (residues)" in item.value.index)
    assert properties.at["Length (residues)", "mean"] == 2
    table = next(item.value for item in app.dataframe if "accession" in item.value.columns)
    assert table["accession"].tolist() == ["P00004"]
    assert len(app.session_state["analysis_result"].proteins) == 3
    assert requests_made == calls


def test_discovery_selection_cache_and_provenance(app, requests_made, monkeypatch):
    original = uniprot_client.search_proteins_with_metadata

    def discovery(query, limit):
        records, metadata = original(query, limit)
        return records + [
            {"primaryAccession": "P00003", "sequence": {"value": "AC", "length": 2}}
        ], metadata

    monkeypatch.setattr(uniprot_client, "search_proteins_with_metadata", discovery)
    app.segmented_control(key="protein_search_kind").set_value("Protein discovery").run()
    app.text_input(key="discovery_term").set_value("Hexokinase")
    assert not requests_made
    assert not any(item.value == "Discovery results" for item in app.subheader)
    submit(app)
    assert not app.exception
    assert not app.dataframe
    assert app.button(key="analyze_candidate").disabled
    assert any("Showing 2 of 27" in item.value for item in app.caption)
    assert any("Protein name unavailable" == item.value for item in app.text)
    calls = requests_made.copy()
    timestamp = app.session_state["discovery_result"].metadata.retrieved_at
    app.button(key="discovery_candidate_1").click().run()
    assert not app.dataframe
    app.button(key="analyze_candidate").click().run()
    assert app.dataframe[0].value.set_index("Residue").loc["C", "Frequency"] == 0.5
    context = app.session_state["result_submission"]
    assert context["submitted_query_or_accession"] == "P00003"
    assert context["candidate_selection"]["effective_query"] == '(protein_name:"Hexokinase") AND reviewed:true'
    assert requests_made == calls
    submit(app)
    assert app.button(key="analyze_candidate").disabled
    assert app.session_state["discovery_result"].metadata.retrieved_at == timestamp
    assert requests_made == calls
    assert any("previous successful analysis" in item.value for item in app.info)


def test_gene_and_family_name_controls_send_explicit_restrictions(app, requests_made):
    app.segmented_control(key="protein_search_kind").set_value("Protein discovery").run()
    app.selectbox(key="discovery_field").select("Gene name")
    app.text_input(key="discovery_term").set_value("SQOR")
    app.text_input(key="discovery_organism").set_value("Homo sapiens")
    app.selectbox(key="discovery_review").select("Both")
    submit(app)
    assert requests_made[0] == ("family", '(gene_exact:"SQOR") AND organism_name:"Homo sapiens"', 6)
    select_mode(app, "Enzyme family")
    app.segmented_control(key="family_query_kind").set_value("Family name").run()
    app.text_input(key="family_name").set_value("Sulfide quinone oxidoreductase")
    app.text_input(key="family_organism").set_value("9606")
    submit(app)
    assert requests_made[2] == (
        "family", '(protein_name:"Sulfide quinone oxidoreductase") AND organism_id:9606 AND reviewed:true', 100
    )


def test_discovery_empty_invalid_and_failed_search_preserve_previous_result(app, requests_made, monkeypatch):
    original = uniprot_client.search_proteins_with_metadata

    def discovery(query, limit):
        if "empty" in query:
            return [], original(query, limit)[1]
        raise uniprot_client.UniProtError("Synthetic discovery network error.")

    monkeypatch.setattr(uniprot_client, "search_proteins_with_metadata", discovery)
    app.text_input(key="accession").set_value("P00001")
    submit(app)
    app.segmented_control(key="protein_search_kind").set_value("Protein discovery").run()
    app.text_input(key="discovery_term").set_value('"')
    submit(app)
    assert "matching outer quotes" in app.warning[0].value
    assert requests_made == [("accession", "P00001")]
    app.text_input(key="discovery_term").set_value("empty")
    submit(app)
    assert any("No UniProt proteins match" in item.value for item in app.info)
    app.text_input(key="discovery_term").set_value("fail")
    submit(app)
    assert app.error[0].value == "Synthetic discovery network error."
    assert any("previous successful analysis" in item.value for item in app.info)
    assert any(item.value == "UniProtKB P00001" for item in app.subheader)


def test_composition_and_sequence_selections_sync_and_clear(app, requests_made):
    select_mode(app, "Raw sequence")
    app.text_area(key="raw_sequence").set_value("MKACVGLCT")
    submit(app)
    composition = "result_raw_1_composition"
    highlights = "result_raw_1_residues"
    clear = "result_raw_1_clear_residues"
    assert app.selectbox(key=composition).value is None
    assert not app.pills(key=highlights).value
    assert app.button(key=clear).disabled
    assert not any(item.value.endswith(" profile") and item.value != "Physicochemical profile" for item in app.subheader)

    app.selectbox(key=composition).set_value("L").run()
    assert app.pills(key=highlights).value == ["L"]
    assert any(item.value == "Leucine profile" for item in app.subheader)
    assert any(item.value == "1 of 9 residues · 11.11% of the full sequence" for item in app.caption)

    app.pills(key=highlights).set_value(["A", "C", "L"]).run()
    assert app.selectbox(key=composition).value == "L"
    app.pills(key=highlights).set_value(["A", "C"]).run()
    assert app.selectbox(key=composition).value is None
    assert any("inspect its individual profile" in item.value for item in app.caption)
    summary = next(item.proto.body for item in app.get("html") if "ea-highlight-summary" in item.proto.body)
    assert "Alanine</th><td>1</td><td>1</td>" in summary
    assert "Cysteine</th><td>2</td><td>2</td>" in summary

    app.pills(key=highlights).set_value(["A"]).run()
    assert app.selectbox(key=composition).value == "A"
    assert any(item.value == "Alanine profile" for item in app.subheader)
    app.selectbox(key=composition).set_value("C").run()
    assert app.pills(key=highlights).value == ["A", "C"]
    app.selectbox(key=composition).set_value(None).run()
    assert app.pills(key=highlights).value == ["A", "C"]
    app.button(key=clear).click().run()
    assert not app.pills(key=highlights).value
    assert app.selectbox(key=composition).value is None
    assert not any(item.value == "Cysteine profile" for item in app.subheader)

    app.selectbox(key=composition).set_value("C").run()
    app.text_area(key="raw_sequence").set_value("AC")
    submit(app)
    assert app.selectbox(key="result_raw_2_composition").value is None
    assert not app.pills(key="result_raw_2_residues").value
    assert not requests_made
    assert not app.exception


def test_sequence_explorer_reports_page_and_whole_sequence_counts(app):
    select_mode(app, "Raw sequence")
    app.text_area(key="raw_sequence").set_value("C" + "A" * 239 + "cc")
    submit(app)
    app.pills(key="result_raw_1_residues").set_value(["C"]).run()
    app.number_input(key="result_raw_1_sequence_page").set_value(2).run()
    assert any("Page 2 of 2 · Showing residues 241–242 of 242" in item.value for item in app.caption)
    html = "\n".join(item.proto.body for item in app.get("html"))
    assert '<mark title="Cysteine · 241">c</mark>' in html
    assert '<mark title="Cysteine · 242">c</mark>' in html
    assert "Cysteine</th><td>2</td><td>3</td>" in html
    assert not app.exception


def test_metric_markup_preserves_values_and_units_when_missing_or_large():
    from src.result_workspace import _value, metric_cards

    html = metric_cards({"Calculated mass": ("259.99", "kDa"), "GRAVY": "-0.515",
                         "Aromaticity": ("6.22", "%"), "Missing": (_value(None, ".2f"), "kDa")})
    assert "259.99</span><span" in html and ">kDa</span>" in html
    assert ">-0.515</span>" in html and ">%</span>" in html
    assert ">Unavailable</span></dd>" in html
    assert "..." not in html


def test_family_taxonomy_query_reaches_retrieval_and_provenance(app, requests_made):
    app.button(key="sqr_preset").click().run()
    query = SQR_QUERY + " AND taxonomy_id:2"
    app.text_input(key="family_query").set_value(query)
    submit(app)
    expected = f"({query}) AND reviewed:true"
    assert requests_made[0] == ("family", expected, 100)
    assert any(item.value == f"UniProtKB input: {expected}" for item in app.text)
    assert any("Total database matches:" in item.value for item in app.markdown)


def test_family_presets_follow_deployment_cap(app, monkeypatch):
    monkeypatch.setenv("ENZYMEATLAS_MAX_FAMILY_RESULTS", "250")
    select_mode(app, "Enzyme family")
    assert app.selectbox(key="retrieval_preset").options == ["50", "100", "250", "Custom"]
    app.selectbox(key="retrieval_preset").select("Custom").run()
    assert app.number_input(key="retrieval_limit").max == 250


def test_partial_family_failure_preserves_previous_result(app, requests_made, monkeypatch):
    original = uniprot_client.search_proteins_with_metadata

    def retrieve(query, limit, *, on_page=None):
        if "interrupted" in query:
            on_page(uniprot_client.RetrievalProgress(500, limit, limit))
            raise uniprot_client.UniProtError("UniProt retrieval stopped after 500 records.")
        return original(query, limit, on_page=on_page)

    monkeypatch.setattr(uniprot_client, "search_proteins_with_metadata", retrieve)
    app.button(key="sqr_preset").click().run()
    submit(app)
    previous = app.session_state["analysis_result"]
    app.selectbox(key="retrieval_preset").select("1,000").run()
    app.text_input(key="family_query").set_value("interrupted")
    submit(app)
    assert app.error[0].value == "UniProt retrieval stopped after 500 records."
    assert any("previous successful analysis" in message.value.lower() for message in app.info)
    assert app.session_state["analysis_result"] is previous
    assert len(previous.proteins) == 1
    assert not app.exception


def test_large_family_controls_preserve_export_scope_without_retrieval(app, monkeypatch):
    import csv
    from io import StringIO

    from Bio import SeqIO

    calls = []
    downloads = {}
    original_download = st.download_button
    records = [{
        "primaryAccession": f"P{i:05}",
        "organism": {"scientificName": "Synthetic A" if i % 2 else "Synthetic B"},
        "sequence": {"value": "AC" + "A" * (i % 5)},
    } for i in range(1000)]
    metadata = uniprot_client.RetrievalMetadata(datetime.now(timezone.utc), 1200, "2026_04")

    def retrieve(query, limit, *, on_page=None):
        calls.append((query, limit))
        for count in (500, 1000):
            on_page(uniprot_client.RetrievalProgress(count, limit, limit))
        return records, metadata

    def capture(label, data, **kwargs):
        downloads[label] = data
        return original_download(label, data, **kwargs)

    monkeypatch.setattr(uniprot_client, "search_proteins_with_metadata", retrieve)
    monkeypatch.setattr(st, "download_button", capture)
    app.button(key="sqr_preset").click().run()
    app.selectbox(key="retrieval_preset").select("1,000").run()
    submit(app)
    assert not app.exception
    result = app.session_state["analysis_result"]
    assert result.statistics.at["calculated_length", "count"] == 1000
    assert any(item.value == "1000 valid observations" for item in app.caption)

    app.segmented_control(key="result_distribution_1").set_value("Histogram").run()
    app.multiselect(key="result_filter_1_0_organism").set_value(["Synthetic A"]).run()
    assert any(item.value == "500 valid observations" for item in app.caption)
    app.selectbox(key="result_protein_1").select("P00999 · record 1000").run()
    assert any(item.value == "UniProtKB P00999" for item in app.subheader)
    assert len(list(csv.DictReader(StringIO(downloads["Protein dataset CSV"]())))) == 500
    assert len(list(SeqIO.parse(StringIO(downloads["Sequences FASTA"]), "fasta"))) == 500
    app.radio(key="result_export_scope_1").set_value("retrieved").run()
    assert len(list(csv.DictReader(StringIO(downloads["Protein dataset CSV"]())))) == 1000
    assert len(list(SeqIO.parse(StringIO(downloads["Sequences FASTA"]), "fasta"))) == 1000
    assert len(calls) == 1
    assert not app.exception
