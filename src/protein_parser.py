"""Extract a tabular view of UniProtKB JSON records."""

import re
from collections.abc import Iterable
from typing import Any, TypedDict

import pandas as pd

from .uniprot_client import ACCESSION_PATTERN


class ParsedProtein(TypedDict):
    accession: str
    protein_name: str | None
    gene_name: str | None
    organism: str | None
    taxonomy_id: int | None
    ec_numbers: list[str]
    sequence: str | None
    sequence_length: int | None
    molecular_weight_da: int | None
    reviewed: bool | None


COLUMN_DTYPES = {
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

REVIEW_STATUS = {
    "UniProtKB reviewed (Swiss-Prot)": True,
    "UniProtKB unreviewed (TrEMBL)": False,
}
EC_PATTERN = re.compile(r"[0-9]+(?:\.(?:[0-9]+|-)){2}\.(?:[0-9]+|-|n[0-9]*)")


def _object(value: Any, field: str) -> dict[str, Any]:
    if value is None:
        return {}
    if not isinstance(value, dict):
        raise ValueError(f"{field} must be a JSON object.")
    return value


def _objects(value: Any, field: str) -> list[dict[str, Any]]:
    if value is None:
        return []
    if not isinstance(value, list) or not all(isinstance(item, dict) for item in value):
        raise ValueError(f"{field} must be a list of JSON objects.")
    return value


def _text(value: Any, field: str) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field} must be a non-empty string.")
    return value


def _positive_integer(value: Any, field: str) -> int | None:
    if value is None:
        return None
    if type(value) is not int or value <= 0:
        raise ValueError(f"{field} must be a positive integer.")
    return value


def _name_groups(description: dict[str, Any]) -> Iterable[tuple[str, dict[str, Any]]]:
    recommended = _object(description.get("recommendedName"), "recommendedName")
    yield "recommendedName", recommended
    for field in ("alternativeNames", "submissionNames"):
        for name in _objects(description.get(field), field):
            yield field, name


def _protein_name(description: dict[str, Any]) -> str | None:
    for field, name in _name_groups(description):
        full_name = _object(name.get("fullName"), f"{field}.fullName")
        value = _text(full_name.get("value"), f"{field}.fullName.value")
        if value is not None:
            return value
    return None


def _gene_name(record: dict[str, Any]) -> str | None:
    for gene in _objects(record.get("genes"), "genes"):
        name = _object(gene.get("geneName"), "genes.geneName")
        value = _text(name.get("value"), "genes.geneName.value")
        if value is not None:
            return value
    return None


def _ec_number(value: Any, field: str) -> str | None:
    number = _text(value, field)
    if number is not None and not EC_PATTERN.fullmatch(number):
        raise ValueError(f"{field} must have the format of an EC number.")
    return number


def _ec_numbers(description: dict[str, Any], record: dict[str, Any]) -> list[str]:
    numbers: dict[str, None] = {}
    sections = [description]
    for field in ("includes", "contains"):
        sections.extend(_objects(description.get(field), f"proteinDescription.{field}"))
    for section in sections:
        for field, name in _name_groups(section):
            for annotation in _objects(name.get("ecNumbers"), f"{field}.ecNumbers"):
                number = _ec_number(annotation.get("value"), f"{field}.ecNumbers.value")
                if number is None:
                    raise ValueError(f"{field}.ecNumbers annotation is missing its value.")
                numbers[number] = None

    for comment in _objects(record.get("comments"), "comments"):
        if comment.get("commentType") == "CATALYTIC ACTIVITY":
            reaction = _object(comment.get("reaction"), "comments.reaction")
            number = _ec_number(reaction.get("ecNumber"), "comments.reaction.ecNumber")
            if number is not None:
                numbers[number] = None
    return list(numbers)


def parse_protein(record: dict[str, Any]) -> ParsedProtein:
    """Extract one entry without modifying it.

    Missing fields become None, or an empty list for EC numbers. A missing
    accession or malformed field raises ValueError. Molecular weight is copied
    from UniProtKB's sequence.molWeight, in daltons (Da).
    """
    if not isinstance(record, dict):
        raise ValueError("A UniProtKB record must be a JSON object.")
    accession = _text(record.get("primaryAccession"), "primaryAccession")
    if accession is None:
        raise ValueError("A UniProtKB record must include primaryAccession.")
    if not ACCESSION_PATTERN.fullmatch(accession):
        raise ValueError("primaryAccession must be a standard UniProtKB accession.")

    description = _object(record.get("proteinDescription"), "proteinDescription")
    organism = _object(record.get("organism"), "organism")
    sequence_data = _object(record.get("sequence"), "sequence")
    sequence = _text(sequence_data.get("value"), "sequence.value")
    length = _positive_integer(sequence_data.get("length"), "sequence.length")
    if sequence is not None:
        if not sequence.isascii() or not sequence.isalpha():
            raise ValueError("sequence.value must contain only ASCII letters.")
        if length is not None and len(sequence) != length:
            raise ValueError("sequence.length does not match sequence.value.")

    entry_type = _text(record.get("entryType"), "entryType")
    if entry_type is not None and entry_type not in REVIEW_STATUS:
        raise ValueError(f"Unrecognized UniProtKB entryType: {entry_type!r}.")

    return {
        "accession": accession,
        "protein_name": _protein_name(description),
        "gene_name": _gene_name(record),
        "organism": _text(organism.get("scientificName"), "organism.scientificName"),
        "taxonomy_id": _positive_integer(organism.get("taxonId"), "organism.taxonId"),
        "ec_numbers": _ec_numbers(description, record),
        "sequence": sequence,
        "sequence_length": length,
        "molecular_weight_da": _positive_integer(
            sequence_data.get("molWeight"), "sequence.molWeight"
        ),
        "reviewed": REVIEW_STATUS.get(entry_type) if entry_type is not None else None,
    }


def proteins_to_dataframe(records: Iterable[dict[str, Any]]) -> pd.DataFrame:
    """Parse records into a DataFrame with fixed columns and nullable dtypes."""
    rows = [parse_protein(record) for record in records]
    columns = {
        column: pd.array([row[column] for row in rows], dtype=dtype)
        for column, dtype in COLUMN_DTYPES.items()
    }
    return pd.DataFrame(columns)
