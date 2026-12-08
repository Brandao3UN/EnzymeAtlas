"""Prepare and encode scientific results for display without changing the source data."""

from collections.abc import Collection, Mapping
from html import escape
from typing import Any

import altair as alt
import pandas as pd
from Bio.Data.IUPACData import protein_letters, protein_letters_1to3

RESIDUES = tuple(protein_letters)
RESIDUE_NAMES = dict(zip(RESIDUES, (
    "Alanine", "Cysteine", "Aspartic acid", "Glutamic acid", "Phenylalanine",
    "Glycine", "Histidine", "Isoleucine", "Lysine", "Leucine", "Methionine",
    "Asparagine", "Proline", "Glutamine", "Arginine", "Serine", "Threonine",
    "Valine", "Tryptophan", "Tyrosine",
), strict=True))
ROW_LENGTH = 30
PAGE_LENGTH = 240
MINT, LIME, EMERALD = "#75CE98", "#D6E99A", "#438D65"
PROPERTY_LABELS = {
    "calculated_length": "Length (residues)",
    "calculated_mass_da": "Calculated mass (Da)",
    "isoelectric_point": "Theoretical pI",
    "aromaticity": "Aromaticity (%)",
    "instability_index": "Instability index",
    "gravy": "GRAVY",
    "cysteine_count": "Cysteines (residues)",
    "cysteine_fraction": "Cysteine (%)",
}
PERCENT_PROPERTIES = {"aromaticity", "cysteine_fraction"}


def property_format(property_name: str) -> str:
    return ".2%" if property_name in PERCENT_PROPERTIES else ",.4~g"


def sequence_composition(properties: Mapping[str, Any]) -> pd.DataFrame:
    """Make a stable twenty-residue table from an analyzed sequence."""
    counts = properties["amino_acid_counts"]
    frequencies = properties["amino_acid_frequencies"]
    return pd.DataFrame({
        "Residue": RESIDUES,
        "Count": [counts[residue] for residue in RESIDUES],
        "Frequency": [frequencies[residue] for residue in RESIDUES],
    })


def family_composition(summary: pd.DataFrame, frequency_column: str) -> pd.DataFrame:
    """Select an existing statistical measure and retain pooled counts for context."""
    return (
        summary.loc[list(RESIDUES), ["total_residue_count", frequency_column]]
        .rename_axis("Residue").reset_index()
        .rename(columns={"total_residue_count": "Count", frequency_column: "Frequency"})
    )


def composition_chart(
    data: pd.DataFrame, *, selected: str | None = None,
    count_title: str = "Count", frequency_title: str = "Frequency",
) -> alt.Chart:
    labels = data.assign(
        ThreeLetter=data["Residue"].map(protein_letters_1to3),
        AminoAcid=data["Residue"].map(RESIDUE_NAMES),
    )
    return (
        alt.Chart(labels).mark_bar(cornerRadiusTopLeft=3, cornerRadiusTopRight=3)
        .encode(
            x=alt.X("Residue:N", sort=list(RESIDUES), title="Amino acid", axis=alt.Axis(labelAngle=0)),
            y=alt.Y("Frequency:Q", title="Frequency (%)", axis=alt.Axis(format=".0%")),
            color=alt.value(MINT) if selected is None else alt.condition(
                alt.datum.Residue == selected, alt.value(LIME), alt.value(MINT),
            ),
            tooltip=[alt.Tooltip("Residue:N", title="One-letter code"),
                     alt.Tooltip("ThreeLetter:N", title="Three-letter code"),
                     alt.Tooltip("AminoAcid:N", title="Full name"),
                     alt.Tooltip("Count:Q", title=count_title, format=",d"),
                     alt.Tooltip("Frequency:Q", title=frequency_title, format=".2%")],
        ).properties(height=230)
    )


def residue_chart(residue: str, count: int, length: int, fraction: float) -> alt.Chart:
    """Compare the selected residue's sequence fraction with all remaining residues."""
    name = RESIDUE_NAMES[residue]
    data = pd.DataFrame({
        "Sequence": ["Whole sequence", "Whole sequence"],
        "Residue class": [name, "Other residues"],
        "Count": [count, length - count],
        "Fraction": [fraction, 1 - fraction],
    })
    return (
        alt.Chart(data).mark_bar(size=24)
        .encode(
            x=alt.X("Fraction:Q", stack="zero", title="Share of sequence (%)",
                    axis=alt.Axis(format=".0%"), scale=alt.Scale(domain=[0, 1])),
            y=alt.Y("Sequence:N", axis=None),
            color=alt.Color("Residue class:N", title=None,
                            scale=alt.Scale(domain=[name, "Other residues"], range=[LIME, EMERALD]),
                            legend=alt.Legend(orient="top")),
            tooltip=["Residue class:N", alt.Tooltip("Count:Q", format=",d"),
                     alt.Tooltip("Fraction:Q", format=".2%")],
        ).properties(height=108)
    )


def property_observations(proteins: pd.DataFrame, property_name: str) -> pd.DataFrame:
    """Keep only successful, finite observations and number them in retrieval order."""
    data = proteins.loc[proteins["analysis_status"].eq("success"),
                        ["accession", "organism", property_name]]
    data = data.loc[data[property_name].notna() & ~data[property_name].isin([float("inf"), -float("inf")])]
    return data.rename(columns={property_name: "value"}).assign(observation=range(1, len(data) + 1))


def distribution_options(data: pd.DataFrame) -> list[str]:
    """Use observed values for sparse or constant inputs."""
    return ["Observations", "Histogram", "Box plot"] if len(data) >= 10 and data["value"].nunique() > 1 else ["Observations"]


def distribution_chart(data: pd.DataFrame, property_name: str, view: str):
    title = PROPERTY_LABELS[property_name]
    fmt = property_format(property_name)
    label_format = ".1%" if property_name in PERCENT_PROPERTIES else alt.Undefined
    axis = alt.Axis(format=label_format)
    value_axis = alt.X("value:Q", title=title, axis=axis, scale=alt.Scale(zero=False))
    tooltips = [alt.Tooltip("accession:N", title="Accession"), alt.Tooltip("organism:N", title="Organism"),
                alt.Tooltip("value:Q", title=title, format=fmt)]
    base = alt.Chart(data)
    if view == "Histogram":
        return (
            base.transform_bin(["bin_start", "bin_end"], "value", bin=alt.Bin(maxbins=12))
            .mark_bar(color=MINT)
            .encode(
                x=alt.X("bin_start:Q", bin="binned", title=title, axis=axis),
                x2="bin_end:Q", y=alt.Y("count():Q", title="Records", axis=alt.Axis(tickMinStep=1)),
                tooltip=[alt.Tooltip("bin_start:Q", title="Bin start", format=fmt),
                         alt.Tooltip("bin_end:Q", title="Bin end", format=fmt),
                         alt.Tooltip("count():Q", title="Records")],
            ).properties(height=225)
        )
    if view == "Box plot":
        box = base.mark_boxplot(color=EMERALD, size=38, outliers=False).encode(x=value_axis)
        points = base.mark_circle(color=LIME, size=45, opacity=.55).encode(x=value_axis, tooltip=tooltips)
        return (box + points).properties(height=100)
    return (
        base.mark_circle(color=MINT, size=75, opacity=.9)
        .encode(x=value_axis, y=alt.Y("observation:O", title="Record", sort="ascending",
                                     axis=alt.Axis(labels=len(data) <= 14, ticks=len(data) <= 14)),
                tooltip=tooltips)
        .properties(height=max(95, min(len(data) * 21, 290)))
    )


def grouped_chart(summary: pd.DataFrame, property_name: str) -> alt.Chart:
    title = PROPERTY_LABELS[property_name]
    return (
        alt.Chart(summary).mark_circle(color=MINT, size=95)
        .encode(
            x=alt.X("mean:Q", title=f"Mean {title}",
                    axis=alt.Axis(format=".1%" if property_name in PERCENT_PROPERTIES else alt.Undefined),
                    scale=alt.Scale(zero=False)),
            y=alt.Y("Group:N", title=None, sort="-x", axis=alt.Axis(labelLimit=160)),
            tooltip=["Group:N", alt.Tooltip("mean:Q", title=f"Mean {title}", format=property_format(property_name)),
                     alt.Tooltip("count:Q", title="Observations"),
                     alt.Tooltip("group_size:Q", title="Group records"),
                     alt.Tooltip("successful_analyses:Q", title="Successful analyses")],
        ).properties(height=max(90, len(summary) * 24))
    )


def residue_positions(sequence: str, residues: Collection[str], start: int = 0) -> list[int]:
    """Find selected identities case-insensitively, with one-based numbering."""
    selected = set(residues)
    return [index for index, residue in enumerate(sequence, start + 1) if residue.upper() in selected]


def sequence_page(sequence: str, residues: Collection[str], page: int) -> tuple[str, list[int]]:
    """Build escaped markup and one-based matches for one bounded sequence slice."""
    start = (page - 1) * PAGE_LENGTH
    end = min(start + PAGE_LENGTH, len(sequence))
    positions = residue_positions(sequence[start:end], residues, start)
    highlighted = set(positions)
    rows = []
    for offset in range(start, end, ROW_LENGTH):
        residues_html = []
        for index in range(offset, min(offset + ROW_LENGTH, end)):
            residue = sequence[index]
            name = RESIDUE_NAMES.get(residue.upper(), "Unrecognized residue")
            tag = "mark" if index + 1 in highlighted else "span"
            residues_html.append(f'<{tag} title="{name} · {index + 1}">{escape(residue)}</{tag}>')
        rows.append(
            f'<div class="ea-sequence-line"><span class="ea-sequence-number">{offset + 1}</span>'
            f'<code>{"".join(residues_html)}</code></div>'
        )
    return '<div class="ea-sequence-view">' + "".join(rows) + "</div>", positions
