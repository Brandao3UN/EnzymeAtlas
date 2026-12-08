"""Serialize scientific results without changing the source measurements."""

from collections import Counter
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
from io import StringIO
import json
import re
from typing import Any

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from .protein_analysis import STANDARD_SYMBOLS
from .search_workflow import SequenceResult
from .uniprot_client import ACCESSION_PATTERN

APPLICATION_VERSION = "0.1"
ASSUMPTIONS = (
    "Sequence-derived estimates; mass and pI omit cofactors and post-translational modifications. "
    "Mass is in daltons. Aromaticity, cysteine fraction and amino acid frequencies are fractions. "
    "Sample standard deviation uses n−1. Property statistics use successful analyses. "
    "Mean per-protein composition weights proteins equally; pooled composition weights residues equally."
)
CSV_TEXT_PREFIXES = ("=", "+", "-", "@", "＝", "＋", "－", "＠", "'")


def _csv_text(value: Any) -> Any:
    """Reversibly make formula-like strings inert while leaving numeric cells alone."""
    if isinstance(value, str) and (
        value.startswith(("\t", "\r", "\n")) or value.lstrip().startswith(CSV_TEXT_PREFIXES)
    ):
        return "'" + value
    return value


def filename_stem(value: str) -> str:
    """Build a bounded filename stem without path or shell punctuation."""
    return re.sub(r"[^a-zA-Z0-9_-]+", "-", value).strip("-_")[:64] or "enzymeatlas"


def table_csv(frame: pd.DataFrame, index_label: str | None = None) -> str:
    """Use pandas' round-trip float rendering and blank cells for missing values."""
    safe = frame.copy()
    for column in safe.select_dtypes(include=["object", "string", "category"]):
        safe[column] = safe[column].map(_csv_text)
    if index_label is not None:
        safe.index = safe.index.map(_csv_text)
    return safe.to_csv(index=index_label is not None, index_label=index_label, quoting=csv.QUOTE_ALL)


def protein_csv(proteins: pd.DataFrame) -> str:
    """Serialize composition dictionaries and EC lists as JSON inside CSV cells."""
    frame = proteins.copy()
    for column in ("ec_numbers", "amino_acid_counts", "amino_acid_frequencies"):
        if column in frame:
            frame[column] = frame[column].map(
                lambda value: json.dumps(value, allow_nan=False)
                if isinstance(value, (dict, list, tuple)) else None
            )
    return table_csv(frame)


def raw_sequence_frame(result: SequenceResult) -> pd.DataFrame:
    """Make one export row with a local identifier and no invented UniProt fields."""
    return pd.DataFrame([{
        "sequence_id": "user_provided_sequence_1", "source": "user_provided",
        "sequence": result.sequence, **result.properties,
        "analysis_status": "success", "analysis_error": None,
    }])


@dataclass(frozen=True)
class FastaExport:
    content: str
    written: int
    excluded: dict[str, int]


def sequences_fasta(proteins: pd.DataFrame) -> FastaExport:
    """Keep exact valid sequences; report why each unexportable row was excluded."""
    records = []
    excluded: Counter[str] = Counter()
    identifiers: Counter[str] = Counter()
    for row_number, row in enumerate(proteins.to_dict("records"), 1):
        sequence = row.get("sequence")
        if pd.api.types.is_scalar(sequence) and (pd.isna(sequence) or sequence == ""):
            excluded["Missing sequence"] += 1
            continue
        if not isinstance(sequence, str) or not set(sequence) <= STANDARD_SYMBOLS:
            excluded["Invalid sequence or unsupported residue"] += 1
            continue
        accession = row.get("accession")
        if isinstance(accession, str) and ACCESSION_PATTERN.fullmatch(accession):
            base_id = accession
            description = f"UniProtKB accession={accession}"
        elif row.get("source") == "user_provided":
            base_id = "user_provided_sequence_1"
            description = "User-provided sequence"
        else:
            base_id = f"record_{row_number}"
            description = "Accession unavailable"
        identifiers[base_id] += 1
        identifier = base_id if identifiers[base_id] == 1 else f"{base_id}__{identifiers[base_id]}"
        records.append(SeqRecord(Seq(sequence), id=identifier, description=description))
    buffer = StringIO()
    SeqIO.write(records, buffer, "fasta")
    return FastaExport(buffer.getvalue(), len(records), dict(excluded))


def provenance_json(context: dict[str, Any]) -> str:
    """Serialize an explicit context with a UTC export timestamp and scientific conventions."""
    return json.dumps({
        "application_version": APPLICATION_VERSION,
        **context, "scientific_assumptions": ASSUMPTIONS,
        "exported_at": datetime.now(timezone.utc).isoformat(),
    }, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
