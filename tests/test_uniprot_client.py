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
    assert mock_get.call_args.kwargs["params"]["size"] == 100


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
    mock_get.return_value = json_response({"results": []}, next_url=link)
    with pytest.raises(client.UniProtError, match="pagination link"):
        client.search_proteins("synthetic query")
    assert mock_get.call_count == requests_made
