"""Retrieve UniProtKB entries without changing their biological annotations."""

import re
from collections.abc import Callable
from dataclasses import dataclass
from datetime import datetime, timezone
from typing import Any
from urllib.parse import urljoin

import requests

UNIPROTKB_URL = "https://rest.uniprot.org/uniprotkb"
SEARCH_URL = f"{UNIPROTKB_URL}/search"
REQUEST_TIMEOUT = (5, 30)  # Connect and read timeouts in seconds.
PAGE_SIZE = 500
ACCESSION_PATTERN = re.compile(
    r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})"
)


class UniProtError(RuntimeError):
    """A request failed or UniProt returned an unexpected response."""


@dataclass(frozen=True)
class RetrievalMetadata:
    retrieved_at: datetime
    total_results: int | None = None
    release: str | None = None
    release_date: str | None = None


@dataclass(frozen=True)
class RetrievalProgress:
    """Records accepted after a valid page and the known retrieval bounds."""

    retrieved: int
    requested: int
    target: int | None


def _metadata(response: requests.Response) -> RetrievalMetadata:
    total = response.headers.get("X-Total-Results", "").strip()
    release = response.headers.get("X-UniProt-Release", "").strip()
    release_date = response.headers.get("X-UniProt-Release-Date", "").strip()
    try:
        datetime.strptime(release_date, "%d-%B-%Y")
    except ValueError:
        release_date = ""
    try:
        count = int(total) if re.fullmatch(r"[0-9]+", total) else None
    except ValueError:
        count = None
    return RetrievalMetadata(
        datetime.now(timezone.utc), count,
        release if re.fullmatch(r"[0-9]{4}_[0-9]{2}", release) else None,
        release_date or None,
    )


def _get_json(
    url: str, params: dict[str, str | int] | None = None
) -> tuple[dict[str, Any], requests.Response]:
    try:
        response = requests.get(url, params=params, timeout=REQUEST_TIMEOUT)
    except requests.RequestException as exc:
        raise UniProtError("UniProt request failed. Check your connection and try again.") from exc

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
    return fetch_protein_with_metadata(accession)[0]


def fetch_protein_with_metadata(accession: str) -> tuple[dict[str, Any], RetrievalMetadata]:
    """Return one record and metadata from the response that supplied it."""
    if not isinstance(accession, str):
        raise ValueError("Provide a UniProtKB accession as a string.")
    accession = accession.strip().upper()
    if not ACCESSION_PATTERN.fullmatch(accession):
        raise ValueError("Provide a valid 6- or 10-character UniProtKB accession.")

    entry, response = _get_json(f"{UNIPROTKB_URL}/{accession}.json")
    if not _is_entry(entry):
        raise UniProtError("UniProt entry is missing a valid primaryAccession.")
    return entry, _metadata(response)


def search_proteins(query: str, limit: int = 10) -> list[dict[str, Any]]:
    """Return up to limit full UniProtKB entries in the server's result order."""
    return search_proteins_with_metadata(query, limit)[0]


def search_proteins_with_metadata(
    query: str, limit: int = 10, *, on_page: Callable[[RetrievalProgress], None] | None = None,
) -> tuple[list[dict[str, Any]], RetrievalMetadata | None]:
    """Return entries and first-page headers. A zero limit makes no request."""
    if not isinstance(query, str) or not query.strip():
        raise ValueError("Provide a non-empty UniProtKB search query.")
    if type(limit) is not int or limit < 0:
        raise ValueError("The search limit must be a non-negative integer.")
    if limit == 0:
        return [], None

    entries: list[dict[str, Any]] = []
    url = SEARCH_URL
    # Balance the fewest pages across the limit to minimize unused records
    # while following the server's next URLs verbatim.
    pages = (limit + PAGE_SIZE - 1) // PAGE_SIZE
    params: dict[str, str | int] | None = {
        "query": query,
        "format": "json",
        "size": (limit + pages - 1) // pages,
    }
    visited_urls: set[str] = set()
    metadata = None

    while len(entries) < limit:
        try:
            page, response = _get_json(url, params)
        except UniProtError as exc:
            if entries:
                raise UniProtError(f"UniProt retrieval stopped after {len(entries):,} records. {exc}") from exc
            raise
        if metadata is None:
            metadata = _metadata(response)
        target = min(limit, metadata.total_results) if metadata.total_results is not None else None
        results = page.get("results")
        if not isinstance(results, list) or not all(_is_entry(entry) for entry in results):
            raise UniProtError("UniProt search response is missing a valid results list.")

        entries.extend(results[: limit - len(entries)])
        if target is not None and len(entries) > target:
            raise UniProtError("UniProt returned more records than its reported search total.")
        if on_page is not None:
            on_page(RetrievalProgress(len(entries), limit, target))
        if len(entries) == limit or len(entries) == target:
            break
        links = response.links
        next_link = links.get("next")
        if next_link is None:
            malformed_link = response.headers.get("Link") and not any(
                link.get("rel") for link in links.values()
            )
            if target is not None or malformed_link:
                raise UniProtError(
                    f"UniProt pagination ended after {len(entries):,} records without a valid next link."
                )
            break
        if not results:
            raise UniProtError("UniProt returned a pagination link for an empty page.")

        try:
            url = urljoin(url, next_link.get("url", ""))
        except ValueError as exc:
            raise UniProtError("UniProt returned an invalid pagination link.") from exc
        if not url.startswith(f"{SEARCH_URL}?") or url in visited_urls:
            raise UniProtError("UniProt returned an invalid or repeated pagination link.")
        visited_urls.add(url)
        params = None  # The next link already includes the query and cursor.

    return entries, metadata
