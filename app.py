"""Single-page Streamlit workspace for the EnzymeAtlas layout milestone."""

from base64 import b64encode
from collections import OrderedDict
from pathlib import Path
from string import Template
from time import monotonic
from typing import Any

import streamlit as st

from src import search_workflow
from src.discovery_workspace import select_candidate
from src.result_workspace import render_result
from src.uniprot_client import RetrievalProgress, UniProtError

PROTEIN, FAMILY, SEQUENCE = "Protein lookup", "Enzyme family", "Raw sequence"
EC_NUMBER, ADVANCED_QUERY = "EC number", "Advanced UniProt query"
DIRECT, DISCOVERY = "Direct accession", "Protein discovery"
FAMILY_NAME = "Family name"
SQR_QUERY = "(ec:1.8.5.4 OR ec:1.8.5.8)"
ASSETS = Path(__file__).resolve().parent / "app_assets"
MODE_ICONS = {PROTEIN: "search", FAMILY: "layers", SEQUENCE: "genetics"}
FAMILY_CACHE_TTL = 900
FAMILY_CACHE_ENTRIES = 3

# Each cache belongs to one session. Pasted sequences bypass the caches.
cached_lookup = st.cache_data(ttl=900, max_entries=32, scope="session", show_spinner=False)(
    search_workflow.lookup_protein
)
cached_discovery = st.cache_data(ttl=900, max_entries=32, scope="session", show_spinner=False)(
    search_workflow.discover_proteins
)


def retrieve_family(query: str, limit: int) -> search_workflow.UniProtResult:
    """Render progress for completed pages and the current processing stage."""
    search_workflow.validate_family_limit(limit)
    # Keep completed results session-local so cached searches do not replay
    # progress elements or duplicate a large result through serialization.
    cache = st.session_state.setdefault("family_result_cache", OrderedDict())
    key = (query, limit)
    now = monotonic()
    for cached_key, (expires_at, _) in list(cache.items()):
        if expires_at <= now:
            del cache[cached_key]
    if key in cache:
        cache.move_to_end(key)
        return cache[key][1]

    progress = st.empty()
    progress.caption(f"Retrieving UniProt records · Requested limit: {limit:,}")

    def report(event: search_workflow.FamilyProgress) -> None:
        if isinstance(event, RetrievalProgress):
            requested = f"Requested limit: {event.requested:,}"
            if event.target:
                progress.progress(event.retrieved / event.target, text=(
                    f"Retrieved {event.retrieved:,} of {event.target:,} records · {requested}"
                ))
            else:
                progress.caption(f"Retrieved {event.retrieved:,} records · {requested}")
        elif event == "characterization":
            progress.caption("Characterizing retrieved proteins…")
        else:
            progress.caption("Calculating dataset statistics…")

    try:
        result = search_workflow.search_family(query, limit, on_progress=report)
        cache[key] = monotonic() + FAMILY_CACHE_TTL, result
        if len(cache) > FAMILY_CACHE_ENTRIES:
            cache.popitem(last=False)
        return result
    finally:
        progress.empty()


def svg_source(name: str) -> str:
    """Embed a local, app-owned SVG as a decorative image."""
    data = b64encode((ASSETS / f"{name}.svg").read_bytes()).decode("ascii")
    return f"data:image/svg+xml;base64,{data}"


def render_brand() -> None:
    """Render the product masthead and decorative mark."""
    logo = svg_source("fold")
    st.html(f"""
        <header class="ea-brand">
          <img class="ea-logo" src="{logo}" alt="">
          <div class="ea-brand-text">
            <h1>Enzyme<span>Atlas</span></h1>
            <p>Computational Enzyme Exploration</p>
          </div>
          <span class="ea-version" aria-label="Version 0.1">v0.1</span>
        </header>
    """)


def clear_result_controls() -> None:
    for key in list(st.session_state):
        if key.startswith("result_") and key != "result_revision":
            del st.session_state[key]


def clear_discovery() -> None:
    for key in ("discovery_result", "discovery_selection", "discovery_submission", "discovery_analyzed"):
        st.session_state.pop(key, None)


def clear_feedback() -> None:
    """Clear visible outputs when changing search context, keeping the last success."""
    for key in ("layout_feedback", "analysis_result"):
        st.session_state.pop(key, None)
    clear_discovery()
    clear_result_controls()


def save_analysis(result: search_workflow.UniProtResult | search_workflow.SequenceResult,
                  context: dict[str, Any]) -> None:
    clear_result_controls()
    st.session_state["analysis_result"] = result
    st.session_state["result_submission"] = context
    st.session_state["last_analysis"] = (result, context)
    st.session_state["result_revision"] = st.session_state.get("result_revision", 0) + 1


def load_sqr_preset() -> None:
    """Open the family form and populate its editable advanced query."""
    st.session_state["search_mode"] = FAMILY
    st.session_state["family_query_kind"] = ADVANCED_QUERY
    st.session_state["family_query"] = SQR_QUERY
    clear_feedback()


def render_family_query_type() -> str:
    """Show controls that change the family form immediately."""
    if "family_query_kind" not in st.session_state:
        st.session_state["family_query_kind"] = EC_NUMBER
    with st.container(horizontal=True, vertical_alignment="bottom", gap="medium"):
        kind = st.segmented_control(
            "Family query type",
            [EC_NUMBER, FAMILY_NAME, ADVANCED_QUERY],
            required=True,
            key="family_query_kind",
            on_change=clear_feedback,
        )
    return kind or EC_NUMBER


def render_search_form(mode: str, query_type: str | None) -> None:
    """Collect the active mode's input and run analysis on explicit submission."""
    review_status = "Both"
    limit = search_workflow.DEFAULT_FAMILY_RESULTS
    if mode == FAMILY:
        try:
            maximum = search_workflow.configured_family_limit()
        except ValueError as exc:
            st.error(str(exc))
            return
        default = min(limit, maximum)
        presets = sorted({default, *(option for option in search_workflow.FAMILY_LIMIT_PRESETS if option <= maximum)})
        preset = st.selectbox(
            "Retrieval limit", [*presets, "Custom"], index=presets.index(default),
            format_func=lambda value: f"{value:,}" if isinstance(value, int) else value,
            key="retrieval_preset", width=175,
        )
        limit = default if preset == "Custom" else preset
    organism = ""
    discovery = mode == PROTEIN and query_type == DISCOVERY
    with st.form(f"search_{mode}", enter_to_submit=False, border=False):
        if discovery:
            with st.container(horizontal=True, vertical_alignment="bottom", gap="medium"):
                discovery_field = st.selectbox("Search by", ["Protein name", "Gene name"],
                                               key="discovery_field", width=190)
                value = st.text_input("Protein or gene name", key="discovery_term",
                                      placeholder="e.g. Hexokinase or SQOR", icon=":material/search:")
            empty_message = "Enter a protein or gene name."
        elif mode == PROTEIN:
            value = st.text_input(
                "UniProt accession", key="accession", placeholder="e.g. Q9Y6N5",
                icon=":material/search:",
            )
            empty_message = "Enter a UniProt accession."
        elif mode == FAMILY:
            if query_type == ADVANCED_QUERY:
                value = st.text_input(
                    ADVANCED_QUERY,
                    value=None,
                    key="family_query",
                    placeholder="e.g. ec:1.8.5.4 OR ec:1.8.5.8",
                )
                empty_message = "Enter a UniProt query."
            elif query_type == FAMILY_NAME:
                value = st.text_input("Protein or enzyme family name", key="family_name",
                                      placeholder="e.g. Sulfide quinone oxidoreductase")
                st.caption("Matches protein-name annotations in UniProt.")
                empty_message = "Enter an enzyme family name."
            else:
                value = st.text_input(EC_NUMBER, key="ec_number", placeholder="e.g. 1.8.5.4")
                empty_message = "Enter an EC number."
        else:
            value = st.text_area(
                "Amino acid sequence",
                key="raw_sequence",
                height=142,
                placeholder="Paste an amino acid sequence",
                help=f"Use up to {search_workflow.MAX_RAW_SEQUENCE_LENGTH:,} standard amino acid letters. "
                     "Spaces and gaps are unsupported.",
            )
            empty_message = "Enter an amino acid sequence."

        if discovery or mode == FAMILY:
            with st.container(horizontal=True, gap="medium"):
                review_status = st.selectbox(
                    "Review status", list(search_workflow.REVIEW_FILTERS),
                    key="discovery_review" if discovery else "review_status", width=210,
                )
                if mode == FAMILY and preset == "Custom":
                    limit = st.number_input(
                        "Custom retrieval limit", min_value=1, max_value=maximum,
                        value=default, step=1, key="retrieval_limit", width=175,
                    )
                organism = st.text_input(
                    "Organism (optional)", key="discovery_organism" if discovery else "family_organism",
                    placeholder="e.g. Homo sapiens or 9606",
                )
        with st.container(key="run_action"):
            submitted = st.form_submit_button(
                "Find proteins" if discovery else "Run analysis",
                type="primary", key="run_analysis", width="stretch",
                icon=":material/arrow_forward:", icon_position="right",
            )

    if submitted:
        st.session_state.pop("layout_feedback", None)
        clear_discovery()
        if not value or not value.strip():
            st.session_state["layout_feedback"] = ("warning", empty_message)
        else:
            try:
                if discovery:
                    query = search_workflow.build_discovery_query(
                        value, by_gene=discovery_field == "Gene name", organism=organism,
                        review_status=review_status,
                    )
                    with st.spinner("Finding UniProt candidates…"):
                        st.session_state["discovery_result"] = cached_discovery(query)
                    st.session_state["discovery_submission"] = {
                        "search_field": discovery_field, "submitted_term": value,
                        "organism_restriction": organism, "review_status_selection": review_status,
                    }
                elif mode == SEQUENCE:
                    result = search_workflow.analyze_sequence(value)
                elif mode == PROTEIN:
                    with st.spinner("Retrieving and analyzing UniProt records…"):
                        result = cached_lookup(value.strip().upper())
                else:
                    query = search_workflow.build_family_query(
                        value, is_ec_number=query_type == EC_NUMBER,
                        is_name=query_type == FAMILY_NAME, organism=organism, review_status=review_status,
                    )
                    result = retrieve_family(query, limit)
                if not discovery:
                    context = {"search_mode": {PROTEIN: "protein_lookup", FAMILY: "enzyme_family",
                                               SEQUENCE: "raw_sequence"}[mode]}
                    if mode != SEQUENCE:
                        context["submitted_query_or_accession"] = value
                    if mode == FAMILY:
                        context.update(review_status_selection=review_status, search_field=query_type,
                                       organism_restriction=organism)
                    if isinstance(result, search_workflow.UniProtResult) and result.proteins.empty:
                        st.session_state["layout_feedback"] = ("info", "No UniProt entries matched this query.")
                    else:
                        save_analysis(result, context)
            except ValueError as exc:
                st.session_state["layout_feedback"] = ("warning", str(exc))
            except (UniProtError, search_workflow.SearchDataError) as exc:
                st.session_state["layout_feedback"] = ("error", str(exc))

    if discovery and (matches := st.session_state.get("discovery_result")) is not None:
        render_discovery(matches)

    feedback = st.session_state.get("layout_feedback")
    if feedback:
        level, message = feedback
        if level == "warning":
            st.warning(message)
        elif level == "error":
            st.error(message)
        else:
            st.info(message)


def render_discovery(matches: search_workflow.DiscoveryResult) -> None:
    """Keep candidate discovery separate from the most recent completed analysis."""
    selection, submitted = select_candidate(matches, st.session_state.get("discovery_selection"))
    if not submitted or selection is None:
        return
    st.session_state.pop("layout_feedback", None)
    try:
        with st.spinner("Analyzing the selected protein…"):
            result = search_workflow.analyze_candidate(matches, selection, lookup=cached_lookup)
    except (UniProtError, search_workflow.SearchDataError, ValueError) as exc:
        st.session_state["layout_feedback"] = ("error", str(exc))
        return
    save_analysis(result, {
        "search_mode": "protein_discovery",
        "submitted_query_or_accession": result.submitted_query,
        "candidate_selection": {
            **st.session_state["discovery_submission"], "effective_query": matches.query,
            "retrieved_at": matches.metadata.retrieved_at.isoformat(),
            "total_database_matches": matches.metadata.total_results,
            "retrieved_record_count": len(matches.records), "requested_retrieval_limit": search_workflow.DISCOVERY_LIMIT,
            "uniprot_release": matches.metadata.release, "uniprot_release_date": matches.metadata.release_date,
        },
    })
    st.session_state["discovery_analyzed"] = True


def render_workspace() -> None:
    """Show the approved landing artwork until a result is available."""
    result = st.session_state.get("analysis_result")
    context = st.session_state.get("result_submission", {})
    pending = st.session_state.get("discovery_result") is not None and not st.session_state.get("discovery_analyzed")
    previous = bool(st.session_state.get("layout_feedback") or pending)
    if result is None and previous and "last_analysis" in st.session_state:
        result, context = st.session_state["last_analysis"]
    if result is not None:
        with st.container(key="scientific_workspace"):
            if previous:
                description = (f"UniProtKB input: {result.submitted_query}"
                               if isinstance(result, search_workflow.UniProtResult) else "User-provided sequence")
                st.info(f"Showing the previous successful analysis. {description}")
            render_result(result, context, st.session_state["result_revision"])
        return
    template = Template((ASSETS / "scientific_workspace.html").read_text(encoding="utf-8"))
    artwork = {name: svg_source(name) for name in ("ribbon", "sequence", "properties", "comparison")}
    with st.container(key="scientific_workspace"):
        st.html(template.substitute(artwork))


def render_footer() -> None:
    """Credit the scientific resources used by EnzymeAtlas."""
    st.html("""
        <footer class="ea-footer">
          EnzymeAtlas · Powered by <a href="https://www.uniprot.org/">UniProt</a>
          &amp; <a href="https://biopython.org/">Biopython</a>
        </footer>
    """)


st.set_page_config(page_title="EnzymeAtlas", layout="wide")
st.session_state.setdefault("search_mode", PROTEIN)
st.html(ASSETS / "workspace.css")

with st.container(horizontal=True, horizontal_alignment="center"):
    with st.container(width=1320, gap="small"):
        render_brand()
        st.html("""
            <section class="ea-intro" aria-labelledby="search-heading">
              <h2 id="search-heading">Explore the enzyme landscape.</h2>
              <p>From amino acid sequences to scientific insights.</p>
            </section>
        """)
        with st.container(key="search_panel", gap="small"):
            mode = st.segmented_control(
                "Search mode",
                [PROTEIN, FAMILY, SEQUENCE],
                format_func=lambda label: f":material/{MODE_ICONS[label]}: {label}",
                required=True,
                key="search_mode",
                on_change=clear_feedback,
                width="stretch",
                wrap=True,
                label_visibility="collapsed",
            )
            query_type = None
            if mode == FAMILY:
                query_type = render_family_query_type()
            elif mode == PROTEIN:
                query_type = st.segmented_control(
                    "Protein search type", [DIRECT, DISCOVERY], default=DIRECT, required=True,
                    key="protein_search_kind", on_change=clear_feedback,
                )
            render_search_form(mode or PROTEIN, query_type)
            with st.container(horizontal_alignment="center"):
                st.button(
                    "Try example: SQR / SQOR (EC 1.8.5.4, 1.8.5.8)",
                    key="sqr_preset",
                    type="tertiary",
                    icon=":material/science:",
                    on_click=load_sqr_preset,
                )
        render_workspace()
        render_footer()
