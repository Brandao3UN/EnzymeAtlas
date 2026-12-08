"""Descriptive summaries of enriched EnzymeAtlas protein records."""

from collections.abc import Hashable
from math import isclose, isfinite
from numbers import Integral, Real

import pandas as pd
from Bio.Data.IUPACData import protein_letters

NUMERICAL_PROPERTIES = (
    "calculated_length",
    "calculated_mass_da",
    "isoelectric_point",
    "aromaticity",
    "instability_index",
    "gravy",
    "cysteine_count",
    "cysteine_fraction",
)
ANALYSIS_STATUSES = ("success", "missing_sequence", "invalid_sequence")


def _require_columns(df: pd.DataFrame, *columns: Hashable) -> None:
    if not isinstance(df, pd.DataFrame):
        raise TypeError("Protein records must be supplied as a pandas DataFrame.")
    if not df.columns.is_unique:
        raise ValueError("The DataFrame must have unique column names.")
    missing = [str(column) for column in columns if column not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(missing)}.")


def _success_mask(df: pd.DataFrame) -> pd.Series:
    statuses = df["analysis_status"]
    if not statuses.isin(ANALYSIS_STATUSES).all():
        raise ValueError("analysis_status must contain a recognized status for every row.")
    return statuses.eq("success")


def dataset_overview(df: pd.DataFrame) -> dict[str, int | float | None]:
    """Count records and distinct nonmissing labels; an empty success rate is None."""
    _require_columns(df, "accession", "organism", "reviewed", "analysis_status")
    successful = int(_success_mask(df).sum())
    reviewed = df["reviewed"].dropna()
    if not all(pd.api.types.is_bool(value) for value in reviewed):
        raise ValueError("reviewed must contain Boolean or missing values.")
    for column in ("accession", "organism"):
        labels = df[column].dropna()
        if not all(isinstance(value, str) and value.strip() for value in labels):
            raise ValueError(f"{column} must contain nonempty strings or missing values.")

    record_count = len(df)
    reviewed_count = sum(bool(value) for value in reviewed)
    return {
        "total_records": record_count,
        "unique_accessions": int(df["accession"].nunique()),
        "unique_organisms": int(df["organism"].nunique()),
        "reviewed_records": reviewed_count,
        "unreviewed_records": len(reviewed) - reviewed_count,
        "unknown_review_status": record_count - len(reviewed),
        "successful_analyses": successful,
        "missing_sequences": int(df["analysis_status"].eq("missing_sequence").sum()),
        "invalid_sequences": int(df["analysis_status"].eq("invalid_sequence").sum()),
        "analysis_success_rate": successful / record_count if record_count else None,
    }


def _finite_number(value: object) -> bool:
    return isinstance(value, Real) and not isinstance(value, bool) and isfinite(value)


def _successful_properties(df: pd.DataFrame) -> pd.DataFrame:
    _require_columns(df, "analysis_status", *NUMERICAL_PROPERTIES)
    selected = df.loc[_success_mask(df), list(NUMERICAL_PROPERTIES)]
    for column in selected:
        if not all(_finite_number(value) for value in selected[column].dropna()):
            raise ValueError(f"{column} must contain finite real numbers or missing values.")
    return selected.astype("Float64")


def _describe(properties: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "count": properties.count(),
            "mean": properties.mean(),
            "median": properties.median(),
            "std": properties.std(ddof=1),
            "min": properties.min(),
            "max": properties.max(),
        }
    ).rename_axis("property")


def describe_protein_properties(df: pd.DataFrame) -> pd.DataFrame:
    """Summarize successful rows by property, omitting missing observations.

    Units are unchanged, including daltons for calculated mass. Each record
    has equal weight. Sample standard deviation uses n−1 and needs two values.
    """
    return _describe(_successful_properties(df))


def grouped_protein_statistics(df: pd.DataFrame, group_by: Hashable) -> pd.DataFrame:
    """Return one row per observed group and property, including missing group labels.

    Group sizes count all records. Property summaries count only successful
    rows with a value for that property.
    """
    if not isinstance(group_by, Hashable):
        raise ValueError("group_by must identify one DataFrame column.")
    _require_columns(df, group_by, "analysis_status", *NUMERICAL_PROPERTIES)
    group_labels = df[group_by]
    try:
        for label in group_labels.dropna():
            hash(label)
    except TypeError as exc:
        raise ValueError("Grouping values must be hashable, such as strings or numbers.") from exc

    summaries = []
    for label, group in df.groupby(group_labels, dropna=False, observed=True, sort=False):
        properties = _successful_properties(group)
        summary = _describe(properties).reset_index()
        summary.insert(0, "successful_analyses", len(properties))
        summary.insert(0, "group_size", len(group))
        summary.insert(0, "group", pd.array([label] * len(summary), dtype=group_labels.dtype))
        summaries.append(summary)
    if summaries:
        return pd.concat(summaries, ignore_index=True)

    summary = describe_protein_properties(df).iloc[:0].reset_index()
    summary.insert(0, "successful_analyses", pd.Series(dtype="int64"))
    summary.insert(0, "group_size", pd.Series(dtype="int64"))
    summary.insert(0, "group", pd.Series(dtype=group_labels.dtype))
    return summary


def mean_amino_acid_composition(df: pd.DataFrame) -> pd.DataFrame:
    """Compare equal-record mean frequencies with frequencies pooled over residues.

    Only successful records contribute. Composition dictionaries must have
    all 20 standard amino acids and agree with each other. When no records
    contribute, counts are zero and both frequencies are undefined.
    """
    _require_columns(df, "analysis_status", "amino_acid_counts", "amino_acid_frequencies")
    columns = ["amino_acid_counts", "amino_acid_frequencies"]
    successful = df.loc[_success_mask(df), columns]
    amino_acids = list(protein_letters)
    alphabet = set(amino_acids)
    for counts, frequencies in successful.itertuples(index=False, name=None):
        if any(
            not isinstance(values, dict) or values.keys() != alphabet
            for values in (counts, frequencies)
        ):
            raise ValueError("Composition dictionaries must contain all 20 standard amino acids.")
        if any(
            not isinstance(count, Integral) or isinstance(count, bool) or count < 0
            for count in counts.values()
        ):
            raise ValueError("Amino acid counts must be nonnegative integers.")
        length = sum(counts.values())
        if length == 0:
            raise ValueError("A successful analysis must contain at least one residue.")
        for residue in amino_acids:
            frequency = frequencies[residue]
            if (
                not _finite_number(frequency)
                or not 0 <= frequency <= 1
                or not isclose(frequency, counts[residue] / length, rel_tol=1e-12)
            ):
                raise ValueError("Amino acid frequencies must agree with the residue counts.")

    counts_table = pd.DataFrame(successful["amino_acid_counts"].tolist(), columns=amino_acids)
    frequency_table = pd.DataFrame(successful["amino_acid_frequencies"].tolist(), columns=amino_acids)
    counts = counts_table.sum().astype("int64")
    total_residues = int(counts.sum())
    return pd.DataFrame(
        {
            "mean_per_protein_frequency": frequency_table.mean().astype("Float64"),
            "pooled_residue_frequency": counts.astype("Float64") / (total_residues or pd.NA),
            "total_residue_count": counts,
        }
    ).rename_axis("amino_acid")
