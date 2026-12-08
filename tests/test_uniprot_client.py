"""Offline tests using synthetic response fixtures, never biological records."""

import json
from unittest.mock import Mock, call

import pytest
import requests

from src import uniprot_client as client


@pytest.fixture
def mock_get(monkeypatch):
    get = Mock(spec=requests.get)
    monkeypatch.setattr(client.requests, "get", get)
    return get


def json_response(payload, *, status=200, next_url=None):
    response = requests.Response()
    response.status_code = status
    response.encoding = "utf-8"
    response._content = json.dumps(payload).encode("utf-8")
    if next_url is not None:
        response.headers["Link"] = f'<{next_url}>; rel="next"'
    return response


@pytest.mark.parametrize("accession", ["A0A000AAA0", "P00001"])
def test_fetch_preserves_nested_fields(mock_get, accession):
    synthetic_entry = {
        "primaryAccession": accession,
        "syntheticFixture": {"values": [1, None]},
    }
    mock_get.return_value = json_response(synthetic_entry)

    assert client.fetch_protein(f" {accession.lower()} ") == synthetic_entry
    mock_get.assert_called_once_with(
        f"https://rest.uniprot.org/uniprotkb/{accession}.json",
        params=None,
        timeout=(5, 30),
    )


@pytest.mark.parametrize("accession", ["", "invalid", "P00001/other", "P00001-2", None])
def test_fetch_rejects_invalid_accessions_before_network(mock_get, accession):
    with pytest.raises(ValueError, match="accession"):
        client.fetch_protein(accession)
    mock_get.assert_not_called()


@pytest.mark.parametrize("status", [400, 404, 410, 429, 503])
def test_fetch_reports_http_errors(mock_get, status):
    mock_get.return_value = json_response({}, status=status)
    with pytest.raises(client.UniProtError, match=f"HTTP {status}"):
        client.fetch_protein("P00001")


@pytest.mark.parametrize("error", [requests.Timeout, requests.ConnectionError])
def test_fetch_reports_network_errors(mock_get, error):
    mock_get.side_effect = error("synthetic network failure")
    with pytest.raises(client.UniProtError, match="request failed") as raised:
        client.fetch_protein("P00001")
    assert isinstance(raised.value.__cause__, error)


def test_fetch_reports_invalid_json(mock_get):
    response = requests.Response()
    response.status_code = 200
    response._content = b"<html>not JSON</html>"
    mock_get.return_value = response
    with pytest.raises(client.UniProtError, match="invalid JSON"):
        client.fetch_protein("P00001")


@pytest.mark.parametrize("payload", [[], {}, {"primaryAccession": None}])
def test_fetch_rejects_invalid_record_shape(mock_get, payload):
    mock_get.return_value = json_response(payload)
    with pytest.raises(client.UniProtError, match="JSON object|primaryAccession"):
        client.fetch_protein("P00001")


def test_search_follows_next_link_and_trims_last_page(mock_get):
    search_url = "https://rest.uniprot.org/uniprotkb/search"
    next_url = f"{search_url}?cursor=synthetic-page-2"
    entries = [{"primaryAccession": f"P{i:05d}"} for i in range(1, 5)]
    mock_get.side_effect = [
        json_response({"results": entries[:2]}, next_url=next_url),
        json_response({"results": entries[2:]}, next_url=f"{search_url}?cursor=unused"),
    ]

    assert client.search_proteins("synthetic query", limit=3) == entries[:3]
    assert mock_get.call_args_list == [
        call(
            search_url,
            params={"query": "synthetic query", "format": "json", "size": 3},
            timeout=(5, 30),
        ),
        call(next_url, params=None, timeout=(5, 30)),
    ]


@pytest.mark.parametrize("results", [[], [{"primaryAccession": "P00001"}]])
def test_search_stops_at_last_page_and_uses_default_limit(mock_get, results):
    mock_get.return_value = json_response({"results": results})
    assert client.search_proteins("synthetic query") == results
    assert mock_get.call_count == 1
    assert mock_get.call_args.kwargs["params"]["size"] == 10


def test_search_caps_page_size_for_large_limits(mock_get):
    mock_get.return_value = json_response({"results": []})
    assert client.search_proteins("synthetic query", limit=250) == []
    assert mock_get.call_args.kwargs["params"]["size"] == 250


def test_zero_limit_avoids_network(mock_get):
    assert client.search_proteins("synthetic query", limit=0) == []
    mock_get.assert_not_called()


@pytest.mark.parametrize(
    "query,limit", [(" ", 10), (None, 10), ("x", -1), ("x", 1.5), ("x", True)]
)
def test_search_rejects_invalid_inputs(mock_get, query, limit):
    with pytest.raises(ValueError):
        client.search_proteins(query, limit)
    mock_get.assert_not_called()


@pytest.mark.parametrize("payload", [{}, {"results": "not a list"}, {"results": [{}]}])
def test_search_rejects_invalid_results(mock_get, payload):
    mock_get.return_value = json_response(payload)
    with pytest.raises(client.UniProtError, match="results list"):
        client.search_proteins("synthetic query")


@pytest.mark.parametrize(
    "link,requests_made",
    [("https://example.invalid/uniprotkb/search?cursor=x", 1), ("?cursor=x", 2)],
)
def test_search_rejects_off_endpoint_or_repeated_links(mock_get, link, requests_made):
    mock_get.return_value = json_response({"results": [{"primaryAccession": "P00001"}]}, next_url=link)
    with pytest.raises(client.UniProtError, match="pagination link"):
        client.search_proteins("synthetic query")
    assert mock_get.call_count == requests_made


@pytest.fixture
def synthetic_entry():
    return {"primaryAccession": "P12345"}


def test_retrieval_metadata_is_from_original_response(mock_get, synthetic_entry):
    first = json_response({"results": [synthetic_entry]}, next_url=f"{client.SEARCH_URL}?cursor=next")
    first.headers.update({"x-total-results": "200", "x-uniprot-release": "2026_04",
                          "x-uniprot-release-date": "04-November-2026"})
    second = json_response({"results": [synthetic_entry]})
    mock_get.side_effect = [first, second]
    entries, metadata = client.search_proteins_with_metadata("example", limit=2)
    assert len(entries) == 2
    assert mock_get.call_count == 2
    assert (metadata.total_results, metadata.release, metadata.release_date) == (
        200, "2026_04", "04-November-2026"
    )
    assert metadata.retrieved_at.utcoffset().total_seconds() == 0


@pytest.mark.parametrize("headers", [{}, {
    "X-Total-Results": "-4", "X-UniProt-Release": "bad", "X-UniProt-Release-Date": "31-February-2026",
}])
def test_unavailable_metadata_does_not_change_returned_record(mock_get, synthetic_entry, headers):
    response = json_response(synthetic_entry)
    response.headers.update(headers)
    mock_get.return_value = response
    record, metadata = client.fetch_protein_with_metadata("P12345")
    assert record == client.fetch_protein("P12345")
    assert metadata.total_results is metadata.release is metadata.release_date is None


@pytest.mark.parametrize("limit, available, page_size, counts", [
    (250, 1_100, 250, [250]),
    (500, 300, 500, [300]),
    (750, 1_100, 375, [375, 750]),
    (1_000, 964, 500, [500, 964]),
    (1_000, 1_100, 500, [500, 1_000]),
])
def test_large_pagination_progress_and_metadata(mock_get, limit, available, page_size, counts):
    entries = [{"primaryAccession": f"P{i:05}", "synthetic": {"order": i}} for i in range(available)]
    pages = []
    for offset in range(0, available, page_size):
        next_url = f"?cursor={offset + page_size}" if offset + page_size < available else None
        page = json_response({"results": entries[offset:offset + page_size]}, next_url=next_url)
        page.headers.update({
            "X-Total-Results": str(available), "X-UniProt-Release": "2026_04" if not offset else "2026_05",
            "X-UniProt-Release-Date": "04-November-2026",
        })
        pages.append(page)
    mock_get.side_effect = pages
    progress = []
    result, metadata = client.search_proteins_with_metadata("fixture", limit, on_page=progress.append)
    target = min(limit, available)
    assert result == entries[:target]
    assert metadata.total_results == available
    assert metadata.release == "2026_04"
    assert metadata.retrieved_at.utcoffset().total_seconds() == 0
    assert progress == [client.RetrievalProgress(count, limit, target) for count in counts]
    assert mock_get.call_count == len(counts)
    assert mock_get.call_args_list[0].kwargs["params"]["size"] == page_size
    if len(counts) > 1:
        assert mock_get.call_args_list[1].args[0] == f"{client.SEARCH_URL}?cursor={page_size}"


@pytest.mark.parametrize("headers", [{"X-Total-Results": "500"}, {"Link": "broken pagination"}])
def test_truncated_search_is_not_a_completed_result(mock_get, synthetic_entry, headers):
    response = json_response({"results": [synthetic_entry]})
    response.headers.update(headers)
    mock_get.return_value = response
    with pytest.raises(client.UniProtError, match="pagination ended after 1 records"):
        client.search_proteins("fixture", 500)


@pytest.mark.parametrize("failure", [requests.Timeout("synthetic timeout"), json_response({}, status=503)])
def test_second_page_failure_keeps_a_partial_result_from_being_published(mock_get, synthetic_entry, failure):
    first = json_response({"results": [synthetic_entry]}, next_url="?cursor=next")
    first.headers["X-Total-Results"] = "500"
    mock_get.side_effect = [first, failure]
    progress = []
    with pytest.raises(client.UniProtError, match="stopped after 1 records"):
        client.search_proteins_with_metadata("fixture", 500, on_page=progress.append)
    assert progress == [client.RetrievalProgress(1, 500, 500)]


@pytest.mark.parametrize("total", [None, "invalid"])
def test_unknown_total_progress_uses_no_estimated_target(mock_get, synthetic_entry, total):
    response = json_response({"results": [synthetic_entry]})
    if total is not None:
        response.headers["X-Total-Results"] = total
    mock_get.return_value = response
    events = []
    records, metadata = client.search_proteins_with_metadata("fixture", 100, on_page=events.append)
    assert records == [synthetic_entry]
    assert metadata.total_results is None
    assert events == [client.RetrievalProgress(1, 100, None)]
