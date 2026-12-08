"""Render family filters and download controls for stored results."""

from dataclasses import asdict
from functools import partial

from collections.abc import Callable
from typing import Any

import pandas as pd
import streamlit as st

from . import data_export as export, dataset_filters as filters, protein_statistics as statistics
from .result_charts import PERCENT_PROPERTIES, PROPERTY_LABELS
from .search_workflow import SequenceResult, UniProtResult

def _reset_filters() -> None:
    st.session_state["result_filter_revision"] = st.session_state.get("result_filter_revision", 0) + 1


def family_filters(proteins: pd.DataFrame, revision: int) -> filters.DatasetFilters:
    """Keep local filter values tied to the original retrieved dataset."""
    active = filters.DatasetFilters()
    prefix = f"result_filter_{revision}_{st.session_state.get('result_filter_revision', 0)}_"
    with st.expander("Filter dataset"):
        st.caption("All active filters must match. Within each category, any selected value matches. "
                   "Numeric ranges are inclusive and exclude rows with missing values.")
        with st.grid("auto", min_column_width=235, gap="small"):
            for column, label in filters.TEXT_FIELDS.items():
                value = st.text_input(label, key=f"{prefix}{column}").strip()
                if value:
                    active.text[column] = value
            for column, label in filters.CATEGORY_FIELDS.items():
                selected = st.multiselect(
                    label, filters.category_options(proteins, column), key=f"{prefix}{column}",
                    format_func=lambda value, c=column: value if value is not None else filters.MISSING.get(c, "Unknown"),
                )
                if selected:
                    active.categories[column] = selected
        bounds = filters.numeric_bounds(proteins)
        labels = {
            column: PROPERTY_LABELS[column].replace("(%)", "(fraction)")
            if column in PERCENT_PROPERTIES else PROPERTY_LABELS[column] for column in bounds
        }
        enabled = st.multiselect("Properties to filter", list(bounds), format_func=labels.__getitem__,
                                 key=f"{prefix}properties")
        with st.grid("auto", min_column_width=235, gap="small"):
            for column in enabled:
                low, high = bounds[column]
                if low == high:
                    st.caption(f"{labels[column]} · Only observed value: {low:.8g}")
                    active.ranges[column] = (low, high)
                else:
                    active.ranges[column] = st.slider(
                        labels[column], low, high, (low, high), step=(high - low) / 1000,
                        format="%.8g", key=f"{prefix}range_{column}",
                    )
        st.button("Reset filters", on_click=_reset_filters, key="result_reset_filters")
    return active


def _download(label: str, data: str | Callable[[], str], filename: str, mime: str) -> None:
    st.download_button(label, data, file_name=filename, mime=mime, on_click="ignore",
                       icon=":material/download:", key=f"result_download_{filename}")


def render_exports(
    result: UniProtResult | SequenceResult,
    view: UniProtResult | None,
    active: filters.DatasetFilters | None,
    group: str | None,
    submission: dict[str, Any],
    revision: int,
) -> None:
    """Download a consistent snapshot of the selected scope and its provenance."""
    family = isinstance(result, UniProtResult) and result.requested_limit is not None
    with st.expander("Export data"):
        scope = "analysis_result"
        if family:
            scope = st.radio(
                "Export scope", ["filtered", "retrieved"], horizontal=True, key=f"result_export_scope_{revision}",
                format_func={"filtered": "Current filtered dataset",
                             "retrieved": "Original retrieved dataset"}.__getitem__,
            )
        selected = view if scope == "filtered" else result
        if isinstance(selected, SequenceResult):
            frame = export.raw_sequence_frame(selected)
            stem = "user-provided-sequence"
            summary = statistics.describe_protein_properties(frame)
            composition = statistics.mean_amino_acid_composition(frame)
        else:
            assert selected is not None
            frame = selected.proteins
            stem = "uniprot-family" if family else export.filename_stem(selected.submitted_query)
            summary = selected.statistics
            composition = (selected.composition if family else statistics.mean_amino_acid_composition(frame))

        count = len(frame)
        successful = int(frame["analysis_status"].eq("success").sum())
        st.caption(f"{count:,} export records · {successful:,} successful analyses")
        if not count:
            st.info("There are no records in this scope to export.")
        stem = f"{stem}-{scope}"
        fasta = export.sequences_fasta(frame)
        if fasta.excluded:
            reasons = "; ".join(f"{reason}: {number}" for reason, number in fasta.excluded.items())
            st.caption(f"FASTA includes {fasta.written} of {count} records. Excluded — {reasons}.")
        context = {
            **submission,
            "export_scope": scope,
            "export_record_count": count,
            "filtered_record_count": len(view.proteins) if view is not None else None,
            "active_filters": asdict(active) if active is not None else {},
            "applied_export_filters": asdict(active) if scope == "filtered" and active is not None else {},
            "successful_analyses": successful,
            "unsuccessful_analyses": count - successful,
            "group_by": group,
            "fasta_exclusions": fasta.excluded,
        }
        if isinstance(result, UniProtResult):
            context.update(
                effective_query_or_accession=result.submitted_query,
                requested_retrieval_limit=result.requested_limit,
                retrieved_at=result.retrieved_at.isoformat(),
                uniprot_release=result.metadata.release,
                uniprot_release_date=result.metadata.release_date,
                total_database_matches=result.metadata.total_results,
                retrieved_record_count=len(result.proteins),
            )
        with st.container(horizontal=True, gap="small"):
            if count:
                _download("Protein dataset CSV", partial(export.protein_csv, frame),
                          f"{stem}-proteins.csv", "text/csv")
            if fasta.written:
                _download("Sequences FASTA", fasta.content, f"{stem}-sequences.fasta", "text/plain")
            if successful:
                _download("Descriptive statistics CSV", partial(export.table_csv, summary, "property"),
                          f"{stem}-descriptive.csv", "text/csv")
                _download("Amino acid composition CSV", partial(export.table_csv, composition, "amino_acid"),
                          f"{stem}-composition.csv", "text/csv")
            if count and group is not None and isinstance(selected, UniProtResult):
                grouped = selected.grouped_statistics[group]
                _download("Grouped statistics CSV", partial(export.table_csv, grouped),
                          f"{stem}-grouped-{group}.csv", "text/csv")
            _download("Provenance JSON", partial(export.provenance_json, context),
                      f"{stem}-provenance.json", "application/json")
