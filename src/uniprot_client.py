"""Retrieve UniProtKB entries without changing their biological annotations."""

import re
from typing import Any
from urllib.parse import urljoin

import requests

UNIPROTKB_URL = "https://rest.uniprot.org/uniprotkb"
SEARCH_URL = f"{UNIPROTKB_URL}/search"
REQUEST_TIMEOUT = (5, 30)  # Connect and read timeouts in seconds.
PAGE_SIZE = 100
ACCESSION_PATTERN = re.compile(
    r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})"
)


class UniProtError(RuntimeError):
    """A request failed or UniProt returned an unexpected response."""


def _get_json(
    url: str, params: dict[str, str | int] | None = None
) -> tuple[dict[str, Any], requests.Response]:
    try:
        response = requests.get(url, params=params, timeout=REQUEST_TIMEOUT)
    except requests.RequestException as exc:
        raise UniProtError(f"UniProt request failed: {exc}") from exc

    if not 200 <= response.status_code < 300:
        endpoint = url.split("?", 1)[0]
        raise UniProtError(f"UniProt returned HTTP {response.status_code} for {endpoint}")

    try:
        payload = response.json()
    except requests.exceptions.JSONDecodeError as exc:
        raise UniProtError("UniProt returned invalid JSON.") from exc
    if not isinstance(payload, dict):
        raise UniProtError("Expected a JSON object from UniProt.")
    return payload, response


def _is_entry(value: Any) -> bool:
    if not isinstance(value, dict):
        return False
    accession = value.get("primaryAccession")
    return isinstance(accession, str) and bool(accession.strip())


def fetch_protein(accession: str) -> dict[str, Any]:
    """Return one UniProtKB record, or raise for invalid input or retrieval failure."""
    if not isinstance(accession, str):
        raise ValueError("Provide a UniProtKB accession as a string.")
    accession = accession.strip().upper()
    if not ACCESSION_PATTERN.fullmatch(accession):
        raise ValueError("Provide a valid 6- or 10-character UniProtKB accession.")

    entry, _ = _get_json(f"{UNIPROTKB_URL}/{accession}.json")
    if not _is_entry(entry):
        raise UniProtError("UniProt entry is missing a valid primaryAccession.")
    return entry


def search_proteins(query: str, limit: int = 10) -> list[dict[str, Any]]:
    """Return up to limit full UniProtKB entries in the server's result order."""
    if not isinstance(query, str) or not query.strip():
        raise ValueError("Provide a non-empty UniProtKB search query.")
    if type(limit) is not int or limit < 0:
        raise ValueError("The search limit must be a non-negative integer.")

    entries: list[dict[str, Any]] = []
    url = SEARCH_URL
    params: dict[str, str | int] | None = {
        "query": query,
        "format": "json",
        "size": min(limit, PAGE_SIZE),
    }
    visited_urls: set[str] = set()

    while len(entries) < limit:
        page, response = _get_json(url, params)
        results = page.get("results")
        if not isinstance(results, list) or not all(_is_entry(entry) for entry in results):
            raise UniProtError("UniProt search response is missing a valid results list.")

        entries.extend(results[: limit - len(entries)])
        if len(entries) == limit:
            break
        next_link = response.links.get("next")
        if next_link is None:
            break

        try:
            url = urljoin(url, next_link["url"])
        except ValueError as exc:
            raise UniProtError("UniProt returned an invalid pagination link.") from exc
        if not url.startswith(f"{SEARCH_URL}?") or url in visited_urls:
            raise UniProtError("UniProt returned an invalid or repeated pagination link.")
        visited_urls.add(url)
        params = None  # The next link already includes the query and cursor.

    return entries
