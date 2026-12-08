"""Calculate sequence-based protein properties with Biopython ProtParam."""

from typing import TypedDict

import pandas as pd
from Bio.Data.IUPACData import protein_letters
from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint
from Bio.SeqUtils.ProtParam import ProteinAnalysis

STANDARD_SYMBOLS = frozenset(protein_letters + protein_letters.lower())

PROPERTY_DTYPES = {
    "calculated_length": "Int64",
    "calculated_mass_da": "Float64",
    "isoelectric_point": "Float64",
    "aromaticity": "Float64",
    "instability_index": "Float64",
    "gravy": "Float64",
    "amino_acid_counts": "object",
    "amino_acid_frequencies": "object",
    "cysteine_count": "Int64",
    "cysteine_fraction": "Float64",
}


class SequenceTypeError(TypeError):
    """The supplied sequence is not a string."""


class SequenceValueError(ValueError):
    """The sequence is empty or contains unsupported symbols."""


class ProteinProperties(TypedDict):
    """Calculated properties and composition of the supplied sequence."""

    calculated_length: int
    calculated_mass_da: float
    isoelectric_point: float
    aromaticity: float
    instability_index: float
    gravy: float
    amino_acid_counts: dict[str, int]
    amino_acid_frequencies: dict[str, float]
    cysteine_count: int
    cysteine_fraction: float


def _isoelectric_point(sequence: str, counts: dict[str, int]) -> float:
    model = IsoelectricPoint(sequence, counts)
    lower, upper = 4.05, 12.0  # Biopython's default search interval.
    if model.charge_at_pH(lower) >= 0 >= model.charge_at_pH(upper):
        return model.pi()

    # Bisection needs a sign change. Extend the interval for extreme compositions.
    while model.charge_at_pH(lower) < 0:
        lower -= 2
    while model.charge_at_pH(upper) > 0:
        upper += 2
    return model.pi(pH=(lower + upper) / 2, min_=lower, max_=upper)


def analyze_protein(sequence: str) -> ProteinProperties:
    """Analyze a nonempty string of standard amino acids, ignoring letter case.

    Length and composition describe exactly the supplied residues. Frequencies
    and cysteine content are fractions of the total length. Cysteine content
    gives no information about disulfide pairing or oxidation.

    Mass is the average-isotope mass in daltons of one linear, unmodified
    chain with free termini. The predicted pI is the pH of zero net charge in
    Biopython's pKa model. The search interval expands as needed to find it.
    Both estimates omit effects such as modifications and cofactors.

    Aromaticity is the F/W/Y fraction. The instability index is an empirical
    score from adjacent residue pairs. A one-residue sequence scores zero
    because it has no pairs. GRAVY is the mean Kyte–Doolittle hydropathy score
    across residues and does not describe local hydropathy or structure.

    Raises TypeError for nonstrings and ValueError for empty strings or
    unsupported symbols, including spaces, gaps and ambiguous residues.
    """
    if not isinstance(sequence, str):
        raise SequenceTypeError("The protein sequence must be a string.")
    if not sequence:
        raise SequenceValueError("The protein sequence must not be empty.")
    for position, symbol in enumerate(sequence, start=1):
        if symbol not in STANDARD_SYMBOLS:
            raise SequenceValueError(
                f"Unsupported amino acid symbol {symbol!r} at position {position}."
            )

    analysis = ProteinAnalysis(sequence.upper(), monoisotopic=False)
    length = len(sequence)
    counts = analysis.count_amino_acids()
    frequencies = {residue: count / length for residue, count in counts.items()}

    return {
        "calculated_length": length,
        "calculated_mass_da": analysis.molecular_weight(),
        "isoelectric_point": _isoelectric_point(analysis.sequence, counts),
        "aromaticity": analysis.aromaticity(),
        "instability_index": analysis.instability_index(),
        "gravy": analysis.gravy(),
        "amino_acid_counts": counts,
        "amino_acid_frequencies": frequencies,
        "cysteine_count": counts["C"],
        "cysteine_fraction": frequencies["C"],
    }


def analyze_dataframe(df: pd.DataFrame) -> pd.DataFrame:
    """Append sequence properties and per-row outcomes to a copy of df.

    Requires a unique `sequence` column and unused output column names.
    Outcomes are `success`, `missing_sequence`, or `invalid_sequence`.
    Failed rows have missing properties, and successful rows have no error.
    """
    if not isinstance(df, pd.DataFrame):
        raise TypeError("Protein records must be supplied as a pandas DataFrame.")
    if "sequence" not in set(df.columns):
        raise ValueError("The DataFrame must contain a 'sequence' column.")
    sequences = df["sequence"]
    if isinstance(sequences, pd.DataFrame):
        raise ValueError("The DataFrame must contain exactly one 'sequence' column.")

    output_columns = (*PROPERTY_DTYPES, "analysis_status", "analysis_error")
    conflicts = [column for column in output_columns if column in df.columns]
    if conflicts:
        raise ValueError(f"Analysis output columns already exist: {', '.join(conflicts)}.")

    properties: list[ProteinProperties | None] = []
    statuses: list[str] = []
    errors: list[str | None] = []
    for sequence in sequences:
        if pd.api.types.is_scalar(sequence) and pd.isna(sequence):
            result, status, error = None, "missing_sequence", "The protein sequence is missing."
        else:
            try:
                result, status, error = analyze_protein(sequence), "success", None
            except (SequenceTypeError, SequenceValueError) as exc:
                result, status, error = None, "invalid_sequence", str(exc)
        properties.append(result)
        statuses.append(status)
        errors.append(error)

    enriched = df.copy()
    # Arrays are assigned by position, even when index labels repeat.
    for column, dtype in PROPERTY_DTYPES.items():
        values = [row[column] if row is not None else pd.NA for row in properties]
        enriched[column] = pd.array(values, dtype=dtype)
    enriched["analysis_status"] = pd.array(statuses, dtype="string")
    enriched["analysis_error"] = pd.array(errors, dtype="string")
    return enriched
