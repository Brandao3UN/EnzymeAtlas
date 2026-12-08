"""Select original row positions with explicit local filter semantics."""

from dataclasses import dataclass, field

import pandas as pd

from .protein_statistics import NUMERICAL_PROPERTIES

TEXT_FIELDS = {"accession": "Accession contains", "protein_name": "Protein name contains"}
CATEGORY_FIELDS = {
    "organism": "Organism", "ec_numbers": "EC number",
    "reviewed": "Record review status", "analysis_status": "Analysis status",
}
MISSING = {"organism": "Missing organism", "ec_numbers": "No EC annotation"}


@dataclass
class DatasetFilters:
    text: dict[str, str] = field(default_factory=dict)
    categories: dict[str, list[str | None]] = field(default_factory=dict)
    ranges: dict[str, tuple[float, float]] = field(default_factory=dict)


def category_values(proteins: pd.DataFrame, column: str) -> pd.Series:
    """Get matching values, with review labels and explicit missing markers."""
    values = proteins[column]
    if column == "reviewed":
        values = values.map({True: "Reviewed", False: "Unreviewed"})
    return values.astype(object).where(values.notna(), None)


def category_options(proteins: pd.DataFrame, column: str) -> list[str | None]:
    values = category_values(proteins, column)
    if column == "ec_numbers":
        return sorted({ec for codes in values for ec in (codes or [])}) + (
            [None] if any(not codes for codes in values) else []
        )
    return sorted(set(values.dropna()), key=str.casefold) + ([None] if values.isna().any() else [])


def numeric_bounds(proteins: pd.DataFrame) -> dict[str, tuple[float, float]]:
    """Get finite inclusive range endpoints from retrieved property values."""
    bounds = {}
    for column in NUMERICAL_PROPERTIES:
        values = proteins[column].dropna()
        values = values[~values.isin([float("inf"), -float("inf")])]
        if not values.empty:
            bounds[column] = (float(values.min()), float(values.max()))
    return bounds


def matching_positions(proteins: pd.DataFrame, filters: DatasetFilters) -> list[int]:
    """AND across filters, OR within a category, and exclude missing ranged values."""
    rows = proteins.reset_index(drop=True)
    mask = pd.Series(True, index=rows.index)
    for column, value in filters.text.items():
        mask &= rows[column].str.contains(value, case=False, regex=False, na=False)
    for column, selected in filters.categories.items():
        values = category_values(rows, column)
        if column == "ec_numbers":
            allowed = set(selected)
            mask &= values.map(lambda codes: bool(allowed.intersection(codes or [None]))).astype(bool)
        else:
            mask &= values.isin(selected)
    for column, (lower, upper) in filters.ranges.items():
        mask &= rows[column].between(lower, upper).fillna(False)
    return rows.index[mask].tolist()
