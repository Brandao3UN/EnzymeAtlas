"""Connect UniProt retrieval, protein analysis, and dataset summaries."""

import os
import re
from collections.abc import Callable
from dataclasses import dataclass, replace
from datetime import datetime
from typing import Any, Literal

import pandas as pd

from . import protein_analysis, protein_parser, protein_statistics, uniprot_client

MAX_FAMILY_RESULTS = 1_000
DEFAULT_FAMILY_RESULTS = 100
FAMILY_LIMIT_ENV = "ENZYMEATLAS_MAX_FAMILY_RESULTS"
FAMILY_LIMIT_PRESETS = (50, 100, 250, 500, MAX_FAMILY_RESULTS)
DISCOVERY_LIMIT = 6
MAX_QUERY_LENGTH = 2_048
MAX_RAW_SEQUENCE_LENGTH = 20_000
REVIEW_FILTERS = {"Reviewed": "reviewed:true", "Unreviewed": "reviewed:false", "Both": None}
FamilyProgress = uniprot_client.RetrievalProgress | Literal["characterization", "statistics"]


def configured_family_limit() -> int:
    """Allow deployments to lower the local safety cap through the environment."""
    setting = os.environ.get(FAMILY_LIMIT_ENV, str(MAX_FAMILY_RESULTS))
    if re.fullmatch(r"[0-9]{1,4}", setting) and 1 <= int(setting) <= MAX_FAMILY_RESULTS:
        return int(setting)
    raise ValueError(f"{FAMILY_LIMIT_ENV} must be an integer from 1 to {MAX_FAMILY_RESULTS:,}.")


def validate_family_limit(limit: int) -> None:
    maximum = configured_family_limit()
    if type(limit) is not int or not 1 <= limit <= maximum:
        raise ValueError(f"Set the retrieval limit between 1 and {maximum:,}.")


class SearchDataError(RuntimeError):
    """Retrieved annotations cannot be parsed into a protein dataset."""


@dataclass(frozen=True)
class UniProtResult:
    """Original records, derived data, and context for one UniProt request."""

    records: list[dict[str, Any]]
    proteins: pd.DataFrame
    submitted_query: str
    retrieved_at: datetime
    requested_limit: int | None
    overview: dict[str, int | float | None]
    statistics: pd.DataFrame
    composition: pd.DataFrame | None
    grouped_statistics: dict[str, pd.DataFrame]
    metadata: uniprot_client.RetrievalMetadata


@dataclass(frozen=True)
class SequenceResult:
    """Properties tied to the exact user-provided sequence submitted."""

    sequence: str
    properties: protein_analysis.ProteinProperties


@dataclass(frozen=True)
class DiscoveryResult:
    """Search matches and source records before an individual analysis is selected."""

    query: str
    records: list[dict[str, Any]]
    candidates: list[protein_parser.ParsedProtein]
    metadata: uniprot_client.RetrievalMetadata


def _literal(field: str, value: str, label: str) -> str:
    value = value.strip()
    if value.startswith('"') and value.endswith('"') and len(value) >= 2:
        value = value[1:-1].strip()
    elif value.count('"') % 2:
        raise ValueError(f"Use matching outer quotes for {label}.")
    if not any(character.isalnum() for character in value):
        raise ValueError(f"Enter {label}.")
    escaped = value.replace("\\", "\\\\").replace('"', '\\"')
    return f'{field}:"{escaped}"'


def _check_query_text(value: str) -> None:
    if not isinstance(value, str) or re.search(r"[\x00-\x1f\x7f]", value):
        raise ValueError("Enter search text on one line without control characters.")
    if len(value) > MAX_QUERY_LENGTH:
        raise ValueError(f"Limit the search field to {MAX_QUERY_LENGTH:,} characters.")


def _validate_advanced(query: str) -> None:
    """Check quote and group balance without editing the user's query."""
    depth = 0
    quoted = escaped = False
    for character in query:
        if escaped:
            escaped = False
        elif character == "\\":
            escaped = True
        elif character == '"':
            quoted = not quoted
        elif not quoted and character in "()":
            depth += 1 if character == "(" else -1
            if depth < 0:
                break
    if quoted or depth or escaped:
        raise ValueError("Check the quotes, parentheses, and escapes in the UniProt query.")


def _with_restrictions(query: str, organism: str, review_status: str) -> str:
    if review_status not in REVIEW_FILTERS:
        raise ValueError("Select Reviewed, Unreviewed, or Both.")
    _check_query_text(organism)
    restrictions = []
    if organism.strip():
        organism = organism.strip()
        restrictions.append(
            f"organism_id:{organism}" if re.fullmatch(r"[1-9][0-9]*", organism)
            else _literal("organism_name", organism, "an organism name")
        )
    if review_filter := REVIEW_FILTERS[review_status]:
        restrictions.append(review_filter)
    return " AND ".join([f"({query})", *restrictions]) if restrictions else query


def build_discovery_query(
    value: str, *, by_gene: bool, organism: str = "", review_status: str = "Reviewed",
) -> str:
    """Search an annotation field for literal words or an exact gene symbol."""
    _check_query_text(value)
    field, label = ("gene_exact", "a gene name") if by_gene else ("protein_name", "a protein name")
    return _with_restrictions(_literal(field, value, label), organism, review_status)


def build_family_query(
    value: str, *, is_ec_number: bool, review_status: str, is_name: bool = False,
    organism: str = "",
) -> str:
    """Prepare a UniProt query and scope the review filter over the full expression."""
    _check_query_text(value)
    if not value.strip() and not is_name:
        raise ValueError("Enter an EC number." if is_ec_number else "Enter a UniProt query.")
    if is_ec_number:
        if not protein_parser.EC_PATTERN.fullmatch(value.strip()):
            raise ValueError("Enter an EC number in four-part notation, such as 1.8.5.4.")
        query = f"ec:{value.strip()}"
    elif is_name:
        query = _literal("protein_name", value, "an enzyme family name")
    else:
        _validate_advanced(value)
        query = value
    return _with_restrictions(query, organism, review_status)


def _family_summaries(proteins: pd.DataFrame) -> dict[str, pd.DataFrame]:
    return {
        group: protein_statistics.grouped_protein_statistics(proteins, group)
        for group in ("organism", "reviewed")
    }


def subset_family(result: UniProtResult, positions: list[int]) -> UniProtResult:
    """Summarize selected original row positions without retrieving or reanalyzing."""
    if positions == list(range(len(result.proteins))):
        return result
    proteins = result.proteins.iloc[positions]
    return replace(
        result, records=[result.records[position] for position in positions], proteins=proteins,
        overview=protein_statistics.dataset_overview(proteins),
        statistics=protein_statistics.describe_protein_properties(proteins),
        composition=protein_statistics.mean_amino_acid_composition(proteins),
        grouped_statistics=_family_summaries(proteins),
    )


def _analyze_records(
    records: list[dict[str, Any]], query: str, limit: int | None,
    metadata: uniprot_client.RetrievalMetadata,
    report: Callable[[FamilyProgress], None] | None = None,
) -> UniProtResult:
    if report is not None:
        report("characterization")
    try:
        parsed = protein_parser.proteins_to_dataframe(records)
    except ValueError as exc:
        raise SearchDataError(f"Could not parse the returned UniProt annotations: {exc}") from exc
    proteins = protein_analysis.analyze_dataframe(parsed)
    if report is not None:
        report("statistics")
    return UniProtResult(
        records=records,
        proteins=proteins,
        submitted_query=query,
        retrieved_at=metadata.retrieved_at,
        requested_limit=limit,
        overview=protein_statistics.dataset_overview(proteins),
        statistics=protein_statistics.describe_protein_properties(proteins),
        composition=protein_statistics.mean_amino_acid_composition(proteins) if limit else None,
        grouped_statistics=_family_summaries(proteins) if limit else {},
        metadata=metadata,
    )


def lookup_protein(accession: str) -> UniProtResult:
    """Retrieve and analyze one UniProt entry without altering its source record."""
    record, metadata = uniprot_client.fetch_protein_with_metadata(accession)
    return _analyze_records([record], accession.strip().upper(), None, metadata)


def discover_proteins(query: str) -> DiscoveryResult:
    """Retrieve at most six candidates and parse annotations without analysis."""
    records, metadata = uniprot_client.search_proteins_with_metadata(query, limit=DISCOVERY_LIMIT)
    assert metadata is not None
    try:
        candidates = [protein_parser.parse_protein(record) for record in records]
    except ValueError as exc:
        raise SearchDataError(f"Could not parse a UniProt discovery record: {exc}") from exc
    return DiscoveryResult(query, records, candidates, metadata)


def analyze_candidate(
    discovery: DiscoveryResult, position: int,
    lookup: Callable[[str], UniProtResult] = lookup_protein,
) -> UniProtResult:
    """Analyze the selected source record, fetching by accession only if it lacks a sequence."""
    if type(position) is not int or not 0 <= position < len(discovery.candidates):
        raise ValueError("Select a protein from the current discovery results.")
    candidate = discovery.candidates[position]
    if candidate["sequence"] is None:
        return lookup(candidate["accession"])
    return _analyze_records(
        [discovery.records[position]], candidate["accession"], None,
        replace(discovery.metadata, total_results=None),
    )


def search_family(
    query: str, limit: int, *, on_progress: Callable[[FamilyProgress], None] | None = None,
) -> UniProtResult:
    """Retrieve and analyze a bounded set of entries in UniProt result order."""
    validate_family_limit(limit)
    records, metadata = uniprot_client.search_proteins_with_metadata(query, limit, on_page=on_progress)
    assert metadata is not None  # The validated positive limit always requests a page.
    return _analyze_records(records, query, limit, metadata, on_progress)


def analyze_sequence(sequence: str) -> SequenceResult:
    """Analyze the original pasted sequence without a network request."""
    if isinstance(sequence, str) and len(sequence) > MAX_RAW_SEQUENCE_LENGTH:
        raise ValueError(f"Limit pasted sequences to {MAX_RAW_SEQUENCE_LENGTH:,} residues.")
    return SequenceResult(sequence, protein_analysis.analyze_protein(sequence))
