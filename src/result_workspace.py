"""Render scientific results from the current EnzymeAtlas session."""

from collections import Counter
from collections.abc import Mapping
from html import escape
from math import ceil
from typing import Any

import pandas as pd
import streamlit as st

from . import result_charts as charts
from .dataset_filters import DatasetFilters, matching_positions
from .result_controls import family_filters, render_exports
from .search_workflow import SequenceResult, UniProtResult, subset_family

LIMITATIONS = (
    "Calculated properties describe the entire analyzed sequence, including any signal peptide "
    "or propeptide in the source. Mass and pI omit effects such as cofactors and "
    "post-translational modifications. Residue highlights indicate identity only."
)
COMPOSITION_MODES = {
    "Mean per protein": ("mean_per_protein_frequency", "Each successfully analyzed protein has equal weight."),
    "Pooled residues": ("pooled_residue_frequency", "Each residue has equal weight, so longer sequences contribute more."),
}
GROUP_FIELDS = {"Organism": "organism", "Review status": "reviewed"}
STAT_LABELS = {"count": "Count", "mean": "Mean", "median": "Median", "std": "Sample SD",
               "min": "Minimum", "max": "Maximum"}


def metric_cards(cards: Mapping[str, tuple[str, str] | str | int]) -> str:
    """Render accessible label/value pairs with room for complete numbers and units."""
    entries = []
    for label, display in cards.items():
        value, unit = display if isinstance(display, tuple) else (str(display), "")
        unit_html = f'<span class="ea-metric-unit">{escape(unit)}</span>' if unit and value != "Unavailable" else ""
        entries.append(
            f'<div><dt>{escape(label)}</dt><dd><span class="ea-metric-value">'
            f'{escape(value)}</span>{unit_html}</dd></div>'
        )
    return '<dl class="ea-metrics">' + "".join(entries) + "</dl>"


def _value(value: object, format_spec: str) -> str:
    return "Unavailable" if pd.isna(value) else format(value, format_spec)


def _include_profile_residue(prefix: str) -> None:
    residue = st.session_state[f"{prefix}_composition"]
    key = f"{prefix}_residues"
    selected = st.session_state.get(key) or []
    if residue and residue not in selected:
        st.session_state[key] = [*selected, residue]


def _focus_sequence_residue(prefix: str) -> None:
    selected = st.session_state[f"{prefix}_residues"] or []
    key = f"{prefix}_composition"
    if len(selected) == 1:
        st.session_state[key] = selected[0]
    elif st.session_state.get(key) not in selected:
        st.session_state[key] = None


def _clear_sequence_highlights(prefix: str) -> None:
    st.session_state[f"{prefix}_residues"] = []
    st.session_state[f"{prefix}_composition"] = None


def _sequence_explorer(sequence: str, prefix: str) -> None:
    with st.container(border=True, key="sequence_explorer", gap="small"):
        st.subheader("Sequence explorer", anchor=False)
        _sequence_controls(sequence, prefix)


def _sequence_controls(sequence: str, prefix: str) -> None:
    with st.container(horizontal=True, vertical_alignment="bottom", gap="small"):
        selected = st.pills(
            "Residues to highlight", charts.RESIDUES, selection_mode="multi", key=f"{prefix}_residues",
            help="Highlight by amino acid identity. A single highlighted residue also opens its profile.",
            on_change=_focus_sequence_residue, args=(prefix,),
        ) or []
        st.button("Clear highlights", key=f"{prefix}_clear_residues", disabled=not selected,
                  on_click=_clear_sequence_highlights, args=(prefix,), icon=":material/restart_alt:")
    pages = ceil(len(sequence) / charts.PAGE_LENGTH)
    with st.container(horizontal=True, vertical_alignment="center", gap="medium"):
        page = 1
        if pages > 1:
            page = st.number_input("Sequence page", min_value=1, max_value=pages, value=1, step=1,
                                   key=f"{prefix}_sequence_page", width=170)
        start = (page - 1) * charts.PAGE_LENGTH + 1
        end = min(page * charts.PAGE_LENGTH, len(sequence))
        page_label = f"Page {page:,} of {pages:,} · " if pages > 1 else ""
        st.caption(
            f"{page_label}Showing residues {start:,}–{end:,} of {len(sequence):,} · Positions are one-based."
        )
    markup, positions = charts.sequence_page(sequence, selected, page)
    st.html(markup)
    if selected:
        _highlight_summary(sequence, selected, positions, pages, prefix)
    with st.expander(f"Complete sequence · {len(sequence):,} residues",
                     key=f"{prefix}_complete_sequence", on_change="rerun") as complete:
        if complete.open:
            st.code(sequence, language=None, wrap_lines=True)


def _highlight_summary(sequence: str, selected: list[str], positions: list[int], pages: int, prefix: str) -> None:
    full_positions = charts.residue_positions(sequence, selected) if pages > 1 else positions
    page_counts = Counter(sequence[position - 1].upper() for position in positions)
    full_counts = Counter(sequence[position - 1].upper() for position in full_positions)
    st.html(
        '<table class="ea-highlight-summary" aria-label="Highlighted residue counts">'
        '<thead><tr><th scope="col">Highlighted residue</th><th scope="col">On this page</th>'
        '<th scope="col">Full sequence</th></tr></thead><tbody>'
        + "".join(
            f'<tr><th scope="row"><span>{code}</span> {charts.RESIDUE_NAMES[code]}</th>'
            f'<td>{page_counts[code]:,}</td><td>{full_counts[code]:,}</td></tr>' for code in selected
        )
        + "</tbody></table>"
    )
    with st.expander("Highlighted positions", key=f"{prefix}_positions", on_change="rerun") as detail:
        if detail.open:
            st.caption("On this page")
            st.code(", ".join(map(str, positions)) or "None", language=None, wrap_lines=True)
            if pages > 1:
                st.caption("Full sequence")
                st.code(", ".join(map(str, full_positions)) or "None", language=None, wrap_lines=True)


def _composition_selector(prefix: str, *, link_sequence: bool = False) -> str | None:
    return st.selectbox(
        "Amino acid of interest", charts.RESIDUES, index=None, key=f"{prefix}_composition",
        format_func=lambda code: f"{charts.RESIDUE_NAMES[code]} ({code})",
        placeholder="Select an amino acid", width=265,
        help=("Choose one residue for the profile and highlight it in the explorer."
              if link_sequence else "Choose one residue to highlight in the chart."),
        on_change=_include_profile_residue if link_sequence else None, args=(prefix,),
    )


def _individual(properties: Mapping[str, Any], sequence: str, prefix: str) -> None:
    st.subheader("Physicochemical profile")
    mass = properties["calculated_mass_da"]
    st.html(metric_cards({
        "Sequence length": (_value(properties["calculated_length"], ",d"), "residues"),
        "Calculated mass": (_value(mass / 1000 if pd.notna(mass) else mass, ",.2f"), "kDa"),
        "Theoretical pI": _value(properties["isoelectric_point"], ".2f"),
        "Aromaticity": (_value(properties["aromaticity"] * 100, ".2f"), "%"),
        "Instability index": _value(properties["instability_index"], ".2f"),
        "GRAVY": _value(properties["gravy"], ".3f"),
    }))
    with st.expander("Detailed calculated properties"):
        details = {
            label: _value(properties[key], ",.0f" if key.endswith(("length", "count"))
                          else ".2%" if key in charts.PERCENT_PROPERTIES else ",.6g")
            for key, label in charts.PROPERTY_LABELS.items()
        }
        st.table(details, border="horizontal", alt="Detailed sequence-derived properties with units.")

    st.subheader("Amino acid composition")
    composition = charts.sequence_composition(properties)
    residue = _composition_selector(prefix, link_sequence=True)
    st.altair_chart(
        charts.composition_chart(composition, selected=residue),
        alt="Frequency of each standard amino acid in the analyzed sequence."
            + (f" {charts.RESIDUE_NAMES[residue]} is highlighted." if residue else ""),
    )
    with st.expander("Composition values"):
        st.dataframe(
            composition, hide_index=True, column_config={"Frequency": st.column_config.NumberColumn(format="percent")},
            alt="Exact amino acid counts and their fractions of the sequence.",
        )

    if residue:
        name = charts.RESIDUE_NAMES[residue]
        count = properties["amino_acid_counts"][residue]
        length = properties["calculated_length"]
        fraction = properties["amino_acid_frequencies"][residue]
        st.subheader(f"{name} profile")
        st.caption(f"{count:,} of {length:,} residues · {fraction:.2%} of the full sequence")
        st.altair_chart(
            charts.residue_chart(residue, count, length, fraction),
            alt=f"Share of {name.lower()} compared with all other residues in the analyzed sequence.",
        )
    elif len(st.session_state.get(f"{prefix}_residues") or []) > 1:
        st.caption("Choose an amino acid above to inspect its individual profile.")
    _sequence_explorer(sequence, prefix)


def _protein(result: UniProtResult, position: int, prefix: str) -> None:
    protein = result.proteins.iloc[position].to_dict()
    accession = protein["accession"]
    st.subheader(f"UniProtKB {accession}")
    if pd.notna(protein["protein_name"]):
        st.text(protein["protein_name"])
    review = protein["reviewed"]
    fields = [
        str(protein["organism"]) if pd.notna(protein["organism"]) else "Organism unavailable",
        "Review status unknown" if pd.isna(review) else "Reviewed" if review else "Unreviewed",
    ]
    if pd.notna(protein["gene_name"]):
        fields.append(f"Gene: {protein['gene_name']}")
    if protein["ec_numbers"]:
        fields.append("EC " + ", ".join(protein["ec_numbers"]))
    st.text(" · ".join(fields))
    st.link_button("Open UniProt record", f"https://www.uniprot.org/uniprotkb/{accession}/entry")
    if protein["analysis_status"] == "success":
        _individual(protein, protein["sequence"], prefix)
    else:
        st.warning(protein["analysis_error"])
    with st.expander("Original UniProt annotations and sequence"):
        st.json(result.records[position], expanded=False)


def _stat_table(frame: pd.DataFrame, *, grouped: bool = False) -> None:
    table = frame.copy()
    # The backend stores fractions. Convert only a UI copy for the percentage-labelled rows.
    percentages = table["property"].isin(charts.PERCENT_PROPERTIES) if grouped else table.index.isin(charts.PERCENT_PROPERTIES)
    table.loc[percentages, ["mean", "median", "std", "min", "max"]] *= 100
    columns = {key: st.column_config.NumberColumn(label, format="%d" if key == "count" else "%.4g")
               for key, label in STAT_LABELS.items()}
    if grouped:
        columns.update({"group_size": "Group records", "successful_analyses": "Successful analyses"})
        table = table.drop(columns="property")
        table = table.loc[:, ["Group", "group_size", "successful_analyses", *STAT_LABELS]]
    else:
        table = table.rename(index=charts.PROPERTY_LABELS)
    st.dataframe(
        table, hide_index=grouped, column_config=columns,
        alt="Descriptive statistics with missing values for undefined estimates.",
    )


def _family_properties(result: UniProtResult, revision: int) -> str:
    st.subheader("Physicochemical summary")
    property_name = st.selectbox(
        "Property", list(charts.PROPERTY_LABELS), format_func=charts.PROPERTY_LABELS.__getitem__,
        key=f"result_property_{revision}",
    )
    observations = charts.property_observations(result.proteins, property_name)
    if observations.empty:
        st.info("No successful records have a value for this property.")
    else:
        views = charts.distribution_options(observations)
        view = (st.segmented_control("Distribution view", views, default="Observations",
                                     required=True, key=f"result_distribution_{revision}")
                if len(views) > 1 else "Observations")
        st.caption(f"{len(observations)} valid observations")
        if len(views) == 1:
            reason = "All observed values are equal." if len(observations) > 1 and observations["value"].nunique() == 1 else "Individual observations shown for this small sample."
            st.caption(reason)
        st.altair_chart(
            charts.distribution_chart(observations, property_name, view or "Observations"),
            alt=f"Distribution of {charts.PROPERTY_LABELS[property_name]} across valid observations.",
        )
    with st.expander("Descriptive statistics"):
        _stat_table(result.statistics)
    group = st.selectbox("Group by", list(GROUP_FIELDS), key=f"result_group_{revision}")
    grouped = result.grouped_statistics[GROUP_FIELDS[group]]
    grouped = grouped.loc[grouped["property"].eq(property_name)].copy()
    if group == "Review status":
        grouped["Group"] = grouped["group"].map({True: "Reviewed", False: "Unreviewed"}).fillna("Unknown")
    else:
        grouped["Group"] = grouped["group"].astype("string").fillna("Missing organism")
    with st.expander("Grouped statistics", expanded=True):
        chart_groups = grouped.dropna(subset=["mean"])
        if 2 <= len(chart_groups) <= 15:
            st.altair_chart(
                charts.grouped_chart(chart_groups, property_name),
                alt=f"Mean {charts.PROPERTY_LABELS[property_name]} by {group.lower()}, for groups with observations.",
            )
        _stat_table(grouped.drop(columns="group"), grouped=True)
    return GROUP_FIELDS[group]


def _family(result: UniProtResult, revision: int) -> tuple[UniProtResult, DatasetFilters, str | None]:
    matches = result.metadata.total_results
    displayed_matches = f"{matches:,}" if matches is not None else "Unavailable"
    st.markdown(f"**Total database matches:** {displayed_matches}")
    st.caption(f"Requested limit: {result.requested_limit:,} records · "
               "Server-ordered retrieval can yield an unrepresentative subset.")
    active = family_filters(result.proteins, revision) if not result.proteins.empty else DatasetFilters()
    positions = matching_positions(result.proteins, active)
    cached_view = st.session_state.get("result_filtered_view")
    if cached_view is not None and cached_view[:2] == (revision, positions):
        view = cached_view[2]
    else:
        view = subset_family(result, positions)
        st.session_state["result_filtered_view"] = revision, positions, view
    overview = view.overview
    total, successful = overview["total_records"], overview["successful_analyses"]
    st.html(metric_cards({
        "Retrieved records": len(result.proteins),
        "Filtered records": total,
        "Unique accessions": overview["unique_accessions"],
        "Unique organisms": overview["unique_organisms"],
        "Reviewed": overview["reviewed_records"],
        "Unreviewed": overview["unreviewed_records"],
        "Successful analyses": successful,
        "Unsuccessful analyses": total - successful,
        "Success rate": _value(overview["analysis_success_rate"], ".1%"),
    }))
    st.caption(f"Unknown review status in filtered rows: {overview['unknown_review_status']}")
    selection_key = f"result_protein_{revision}"
    if st.session_state.get(selection_key) not in positions and selection_key in st.session_state:
        st.session_state[selection_key] = None
    if result.proteins.empty:
        st.info("No UniProt entries matched this query.")
        return view, active, None
    if view.proteins.empty:
        st.info("No records match the active filters. Reset or adjust the filters to see records.")
    elif not successful:
        st.warning("No sequences in this view could be analyzed. See the protein records below.")
    group = _family_properties(view, revision)
    if view.proteins.empty:
        return view, active, group
    if successful and view.composition is not None:
        st.subheader("Amino acid composition")
        measure = st.segmented_control("Frequency measure", list(COMPOSITION_MODES),
                                       default="Mean per protein", required=True, key=f"result_frequency_{revision}")
        column, explanation = COMPOSITION_MODES[measure or "Mean per protein"]
        st.caption(explanation)
        composition = charts.family_composition(view.composition, column)
        residue = _composition_selector(f"result_family_{revision}")
        st.altair_chart(
            charts.composition_chart(composition, selected=residue, count_title="Pooled residue count",
                                     frequency_title=measure or "Mean per protein"),
            alt=f"Family amino acid frequencies using {measure or 'mean per protein'} weighting.",
        )

    st.subheader("Protein records")
    table = view.proteins.loc[:, [
        "accession", "protein_name", "organism", "gene_name", "reviewed", "ec_numbers",
        "calculated_length", "calculated_mass_da", "isoelectric_point", "cysteine_count",
        "analysis_status", "analysis_error",
    ]]
    st.dataframe(
        table, hide_index=True, height=min(350, 42 + len(table) * 35),
        column_config={"accession": st.column_config.TextColumn("Accession", pinned=True),
                       "calculated_mass_da": st.column_config.NumberColumn("Calculated mass (Da)", format="%.2f"),
                       "analysis_status": "Analysis status", "analysis_error": "Analysis error"},
        alt="Retrieved protein records with selected properties and per-record analysis outcomes.",
    )
    accessions = result.proteins["accession"].tolist()
    row = st.selectbox(
        "Inspect a retrieved protein", positions, index=None, key=selection_key,
        format_func=lambda position: f"{accessions[position]} · record {position + 1}",
        placeholder="Choose a protein",
    )
    if row is not None:
        with st.container(border=True):
            _protein(result, row, f"result_record_{row}_{revision}")
    return view, active, group


def render_result(
    result: UniProtResult | SequenceResult, submission: dict[str, Any], revision: int,
) -> None:
    """Render the stored outcome without invoking the retrieval or analysis pipeline."""
    st.header("Scientific overview", anchor=False)
    view, active, group = None, None, None
    if isinstance(result, SequenceResult):
        st.subheader("User-provided sequence")
        st.caption("Source: user-provided amino acid sequence.")
        _individual(result.properties, result.sequence, f"result_raw_{revision}")
    elif result.requested_limit is None:
        _protein(result, 0, f"result_lookup_{revision}")
    else:
        view, active, group = _family(result, revision)
    render_exports(result, view, active, group, submission, revision)
    with st.expander("Provenance and scientific limitations"):
        if isinstance(result, UniProtResult):
            st.text(f"UniProtKB input: {result.submitted_query}")
            st.caption(f"Retrieved {result.retrieved_at:%Y-%m-%d %H:%M UTC}.")
            st.caption(f"UniProt release: {result.metadata.release or 'Unavailable'} · "
                       f"Release date: {result.metadata.release_date or 'Unavailable'}")
            if result.requested_limit is not None:
                st.caption(f"Requested limit: {result.requested_limit} records.")
            if discovery := submission.get("candidate_selection"):
                st.text(f"Discovery query: {discovery['effective_query']}")
                st.caption("The completed analysis covers the selected accession. The discovery query supplied the candidate list.")
        else:
            st.caption("Analysis used the submitted amino acid sequence.")
        st.caption(LIMITATIONS)
