"""Show UniProt annotation matches and collect an explicit candidate choice."""

import streamlit as st

from .search_workflow import DISCOVERY_LIMIT, DiscoveryResult


def select_candidate(discovery: DiscoveryResult, selected: int | None) -> tuple[int | None, bool]:
    """Render compact result cards and return the selection and analysis action."""
    st.subheader("Discovery results", anchor=False)
    if not discovery.candidates:
        st.info("No UniProt proteins match this discovery search.")
        return None, False
    count = len(discovery.candidates)
    total = discovery.metadata.total_results
    heading = f"Showing {count} of {total:,} matches" if total is not None else f"Showing {count} matches"
    st.caption(f"{heading} · Up to {DISCOVERY_LIMIT} candidates per search. "
               "Select a record by accession or organism. A search match alone does not establish function.")
    for position, candidate in enumerate(discovery.candidates):
        accession = candidate["accession"]
        name = candidate["protein_name"] or "Protein name unavailable"
        status = {True: "Reviewed", False: "Unreviewed", None: "Review status unknown"}[candidate["reviewed"]]
        identity = [accession]
        if candidate["gene_name"]:
            identity.append(f"Gene {candidate['gene_name']}")
        details = [candidate["organism"] or "Organism unavailable", status]
        length = candidate["sequence_length"]
        details.append(f"{length:,} residues" if length is not None else "Sequence length unavailable")
        if candidate["ec_numbers"]:
            details.append("EC " + ", ".join(candidate["ec_numbers"]))
        with st.container(border=True, horizontal=True, vertical_alignment="center", gap="medium"):
            with st.container(gap=None):
                st.text(name)
                st.text(" · ".join(identity + details))
            chosen = selected == position
            if st.button(
                f"{'Selected' if chosen else 'Select'} {accession}",
                key=f"discovery_candidate_{position}", type="primary" if chosen else "secondary",
                width="content", disabled=chosen,
            ):
                st.session_state["discovery_selection"] = position
                st.session_state["discovery_analyzed"] = False
                st.session_state.pop("layout_feedback", None)
                st.rerun()
    action = st.button(
        "Analyze selected protein", key="analyze_candidate", type="primary",
        disabled=selected is None, icon=":material/arrow_forward:", width="stretch",
    )
    return selected, action
