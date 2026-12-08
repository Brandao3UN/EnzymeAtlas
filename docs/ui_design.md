# EnzymeAtlas v0.1 UI design

This specification covers the approved MVP and the refined landing workspace.
Step 5.5.5 connects the search modes to live analysis. Step 5.5.6 adds
interactive scientific charts, sequence exploration, and dataset summaries.
Step 5.5.7 adds local family filters, scientific downloads and retrieval metadata.
Step 5.5.7.1 adds protein discovery and family-name searches.
Step 5.5.8 applies the beta refinements and records [MVP validation](mvp_validation.md).

## Product and search modes

EnzymeAtlas is a general-purpose computational enzyme exploration tool. A
single workspace takes a user from a sequence or UniProt query to analysis,
interpretation, and export. All interface copy is in English. SQR/SQOR is the
primary demonstration. Offer the editable query
`(ec:1.8.5.4 OR ec:1.8.5.8)` to illustrate bacterial and eukaryotic entries
using live UniProt annotations. The demonstration uses the same controls and
pipeline as any other query. For context, see the [SQR case study](sqr_case_study.md).

| Search mode | Input and behavior | Scientific workflow |
|---|---|---|
| Protein lookup | Direct accession lookup, or discovery by protein name or exact gene symbol, with optional organism and review filters. Discovery presents up to six candidates and waits for an explicit choice and analysis action. | Retrieve annotations and sequence → `proteins_to_dataframe()` → `analyze_dataframe()` for the chosen record |
| Enzyme family | An EC number, protein or family name, or advanced UniProt query. Optional organism restriction, Reviewed / Unreviewed / Both, and a local retrieval limit of 1–1,000 (default 100). Presets are 50, 100, 250, 500 and 1,000, with a custom option. Group advanced expressions before appending restrictions. | `search_proteins()` → `proteins_to_dataframe()` → `analyze_dataframe()` → existing statistics functions |
| Raw sequence | One pasted amino acid sequence. Explain that spaces, gaps, ambiguous residues, and empty input fail validation. Report a character position when the analyzer supplies one. Label the source as user-provided. | `analyze_protein()`, using the supplied sequence directly |

## Single-page workspace

Use the main content area for all controls and results. A search-mode control
in the search workspace changes the form and results shown on the same page.
Keep this vertical order, including on narrow screens:

1. **Brand and header.** Pair an original folding-inspired SVG mark with the
   ivory and mint EnzymeAtlas wordmark, the subtitle “Computational Enzyme
   Exploration,” and a compact right-aligned v0.1 badge above a thin divider.
2. **Search workspace.** Introduce the panel with “Explore the enzyme
   landscape.” and “From amino acid sequences to scientific insights.” Use
   equal-width, icon-labeled modes where space permits, with a mint outline
   and restrained emerald fill for the active mode. Group the current form,
   the full-width mint Run analysis button, and the SQR/SQOR example in one
   panel. Discovery uses a Find proteins action followed by selectable candidate
   cards and a separate Analyze selected protein action. The example opens the
   family mode and fills its editable query.
3. **Scientific overview.** Show record identity and physicochemical indicators
   for single sequences. For a family, show record and accession counts,
   analysis success, descriptive statistics, and the number of records shown.
4. **Scientific visualizations.** Show composition appropriate to the active
   mode. For families, offer property distributions and an explicit choice
   between mean per-protein and pooled composition. Show the observation
   count and handle empty or single-value populations explicitly.
5. **Interactive protein dataset.** Offer a sortable family table with status
   and error columns. A keyboard-friendly record selector opens the same
   individual profile and sequence explorer from the stored result.
   The filter panel applies to the family overview, charts, table and record inspector.
6. **Export and provenance.** Offer CSV and FASTA when applicable. State
   whether exports and summaries use the filtered rows or the full result.
   Show the source, submitted input context, analysis assumptions and limitations.

The workspace has no permanent sidebar or separate feature pages. Keep
controls and data in the vertical reading order as the viewport narrows.

Before analysis is submitted, a compact split empty state places an
abstract sequence ribbon beside “Your next discovery starts with a sequence.”
and “Retrieve, characterize and compare enzymes.” Its nine residue labels spell
`MKACVGLCT`, with a uniform treatment of every residue. The SVG is
decorative, with no structural or analytical meaning. Three static capability
cards introduce Sequence (Residue exploration), Properties (Physicochemical
profiles), and Comparison (Dataset statistics). On narrow screens the ribbon
and cards stack. A centered footer credits UniProt and Biopython below a divider.

## Design system

Use a neutral charcoal theme with green as an accent. Scientific values, units,
and annotations drive the hierarchy. Use modern sans-serif typography, compact
vertical spacing, subtle borders, and flat charcoal surfaces.

| Token | Hex | Role |
|---|---|---|
| Main background | `#191B1D` | Page canvas |
| Secondary background | `#222527` | Form and result surfaces |
| Inputs | `#292C2F` | Search fields and table header |
| Borders | `#35393C` | Dividers and surface edges |
| Emerald accent | `#438D65` | Selected controls and chart series |
| Mint accent | `#75CE98` | Primary actions and emphasis |
| Highlight accent | `#D6E99A` | Selected residues and reference emphasis |
| Primary text | `#F1F3F4` | Main copy and numerical values |
| Secondary text | `#A3A8AD` | Supporting labels and explanatory text |

Pair colors with text, labels, or markers for status and chart distinctions.
Check keyboard focus and contrast in the implemented theme, including text
on accent fills. Use readable units on axes and distinguish missing results
from zero values. Keep the visual language specific to enzyme exploration,
with the vertical layout and palette above. Exclude central-node graphics,
split input/output layouts, pronounced gradients, and neon effects. Set
shared theme values in Streamlit configuration and scope CSS to owned
markup or public widget keys. Embed the artwork locally as SVG.

## Scientific visualization roadmap

Metric cards use named label and value pairs. Family cards form a 3 × 3
grid at desktop and laptop widths and reflow to two columns below 540 px.
The total database match count is immediately above the family filters.
Unavailable metadata is labeled explicitly. Individual cards place values
and units on separate lines, with calculations retaining daltons and fractions.

Composition charts initially use mint for all 20 standard amino acids. A
clearable single-residue selector uses lime for the selected bar. In individual
views it also reveals the residue's count, sequence length, percentage and
share chart. Family composition uses the current weighting convention and has
no individual profile. Cysteine statistics remain available as properties,
filters and exports.

The Sequence Explorer starts with no highlights. In an individual view,
choosing a residue in the composition selector adds it to the explorer. A
single highlighted residue opens its profile, and adding more highlights
keeps the active profile in focus. If several highlights remain after the
active residue is removed, choose one in the composition selector to inspect.
Clearing the composition selector closes the profile and preserves the
highlight set. **Clear highlights** clears both. Family-level composition
remains scoped to the aggregate dataset.

The explorer displays up to 240 residues per page in numbered monospace
rows, with 30-residue blocks that wrap on narrow screens. Hover text shows
the residue name and one-based position. A count table compares this page
with the whole sequence for every highlighted residue. Positions and a
copyable complete sequence are available in expandable sections.
Highlights identify residues by letter and do not imply biological importance.

Family statistics cover the current filtered view of the retrieved records.
The full database match count is shown separately when reported by UniProt.
Distribution plots omit missing values
and failed analyses. All valid observations enter the charts and statistics.
Histograms aggregate into bins, and large observation or box plots can have
overlapping marks. The grouped dot chart appears for 2–15 groups with valid
means. The grouped table and exported statistics include every group. Samples with fewer than ten observations or constant
values show individual observations. Larger, variable samples also offer
histograms and box plots. Groups show the retrieved and successful counts
alongside the number of valid observations for the selected property.
Group-mean dots are descriptive. Mean per-protein composition weights each
analyzed protein equally. Pooled composition weights each residue equally.

**Future.** Interactive 3D molecular structures, sequence alignments,
sequence logos, conservation heatmaps, PCA and UMAP, sequence clustering,
phylogenetic trees, and catalytic site visualization are outside v0.1.
Document data and evidence requirements when those features are designed.

## Proposed files and responsibilities

| File | Responsibility |
|---|---|
| `app.py` | Streamlit entry point. Render the sections, submit forms, manage state, and present errors. |
| `app_assets/workspace.css`, `app_assets/scientific_workspace.html` | Scoped landing styles and decorative SVG artwork with informational cards. |
| `.streamlit/config.toml` | Streamlit theme defaults. Keep styling changes small and test them in the browser. |
| `src/search_workflow.py`, `src/discovery_workspace.py` | Streamlit-free query construction, discovery and analysis orchestration, plus the native candidate selection UI. |
| `src/result_charts.py`, `src/result_workspace.py` | Display preparation and Altair specifications, then Streamlit result rendering. |
| `src/dataset_filters.py`, `src/data_export.py`, `src/result_controls.py` | Local row selection, Streamlit-free serialization, and native filter and download controls. |
| `tests/test_search_workflow.py` | Unit tests for queries, analysis routing, and annotation preservation. |
| `tests/test_app.py` | Streamlit AppTest coverage, including mode switching and the example preset. |

The UniProt client owns retrieval, the parser owns annotation extraction,
the analysis module owns physicochemical calculations, and the statistics
module owns aggregation. UI code calls these functions and handles display
formatting only. Changes to a scientific method belong in its existing module
and its scientific tests.

## State and caching

- Keep the active mode, the last submitted input and result, and display
  filters in `st.session_state`. Tie each displayed result to its submitted
  query or sequence to avoid presenting an old result as a new one.
- Trigger retrieval only on form submission or when explicit candidate
  analysis needs an accession lookup because the search record lacks a
  sequence. Apply display filters to the stored frame and derive summaries
  and exports from the selected rows.
- Compute both family composition measures and organism/review group summaries
  for the original dataset on retrieval. A filter change summarizes selected
  row positions using the same functions. It does not retrieve records or rerun
  the sequence analysis. Positions preserve duplicate index labels and accessions.
- Successful individual lookups and discovery use session-scoped Streamlit
  caches with a 15-minute TTL and 32 entries each. Completed family results
  use a session-local cache of three entries for 15 minutes. Its keys are the
  effective query and requested limit. The current local filtered view reuses
  its summaries while membership stays the same. Cached results keep the
  original fetch timestamp. Pasted sequences bypass these caches. Candidate
  selections clear on resubmission, even when the query hits the cache.

## Errors, exports, and provenance

- Distinguish invalid inputs, no matches, and UniProt failures. On a failed
  refresh, label any retained result with its original query and fetch time.
  Show row-level analysis failures with their status and explanation and
  exclude them from calculated-property summaries according to the existing
  statistics rules.
- Display source accessions, the submitted query and review filter, retrieval
  time, requested limit, number retrieved, and number displayed. Label
  user-provided sequences separately. Show the UniProt release when the
  metadata-aware client receives the header in the original response. On a
  paginated search the first page supplies the query-level headers. The
  legacy client methods still return records only. Missing or malformed
  headers are unavailable. The number of retrieved rows never substitutes
  for the match count.
- Distinguish reviewed database annotations from computed estimates. Explain
  that sequence-based mass and pI omit effects such as cofactors and
  modifications. Present the demo results as a query-defined sample.

## Discovery semantics and deployment limits

- Discovery uses the UniProtKB `protein_name` field or the exact `gene_exact`
  field. Family-name mode uses `protein_name`; EC mode uses `ec`. Organism
  restrictions use `organism_name` for names and `organism_id` for positive
  taxonomy IDs. Descriptive terms are quoted and embedded quotes and
  backslashes are escaped. Advanced expressions are preserved. When filters
  are active, group the expression before adding the `AND` clauses. UniProt
  validates advanced fields and operators.
  [UniProtKB advanced search](https://www.uniprot.org/help/advanced_search)
- Candidate cards use annotations from the actual response. Missing fields are
  shown as unavailable or omitted. Candidate matches do not establish
  homology, functional equivalence or experimental characterization. Name
  searches may differ from EC-based searches.
- Selection does not retrieve or calculate anything. Analysis reuses the
  chosen full record. If the search response has no sequence, try the cached
  accession lookup. Analysis provenance records the selected accession,
  while a separate discovery section records the originating query, response
  counts, release and timestamp.
- The six-candidate discovery cap and 1,000-record local family cap bound
  response size. Set the environment variable
  `ENZYMEATLAS_MAX_FAMILY_RESULTS` before launch to lower the family maximum.
  It accepts an integer from 1 to 1,000. The UI shows available presets and a
  custom limit, with a default of 100 or the configured maximum if lower.
  The workflow validates each requested limit. Begin public testing at a cap
  of 100, subject to host load tests, request controls and monitoring.
- The API client requests up to 500 records per page. For multi-page limits
  it balances the page size across the fewest requests, follows the
  server-provided next URLs and trims the last page to the requested count.
  A valid API total sets the progress target to the smaller of the API
  total and requested limit. With an unavailable total, show completed
  records and the requested limit. Characterization and statistics use
  stage labels. A broken or prematurely ended pagination chain fails the
  new search and keeps any previous successful result clearly labeled.
- Results follow UniProt order. This bounded subset may be unrepresentative
  of the family. The overview keeps the requested limit, database matches,
  actual retrieved records and filtered rows distinct. The exported data
  and statistics use all records eligible for their selected scope.

## Filtering and export conventions

- Text filters use case-insensitive literal substrings. Different active filters
  use AND; options within a category use OR. An EC option matches any of the
  record's annotated EC numbers. Unknown review, missing organism, and no EC
  annotation can be selected explicitly. Numeric bounds are inclusive and come
  from finite values in the original dataset. Active numeric filters exclude
  missing values even at full range. An inactive numeric filter retains them.
  The UI uses daltons and unitless fractions for numeric bounds.
- New submissions clear filters and the selected protein. Reset clears filters
  without making a network request. An excluded protein is deselected. The
  retrieval total and filtered total remain independently visible.
- Downloads use either the filtered view or the original retrieved dataset.
  Descriptive and grouped CSVs use the corresponding rows and the selected
  grouping column. Composition includes all 20 standard amino acids and both
  frequency conventions. Where analyses fail, protein CSV retains the original
  data and error. The provenance JSON remains available for empty scopes.
- CSV field names preserve backend units. Mass is in Da. Aromaticity, cysteine
  fraction and composition frequencies use 0–1 fractions; chart axes show
  percentages. Missing CSV cells are blank. EC numbers are JSON arrays and
  amino acid counts/frequencies are JSON objects keyed by one-letter codes.
  For example, an empty EC array means no supplied EC annotation. Import
  annotations as text when opening CSV with spreadsheet software. CSV files
  quote every cell. Text with a formula-like prefix or an original leading
  apostrophe receives one extra leading apostrophe as a reversible guard.
  Remove that one added apostrophe after parsing into a data-only environment
  to recover the original annotation. Numeric values and source records are
  unchanged. The table toolbar's shortcuts are disabled so users export
  through this guarded format. Import CSV as text, especially before saving
  and reopening it in a spreadsheet.
- FASTA preserves exact letters and their case. Only nonempty sequences using
  the same 20 standard amino acids as the analyzer are included. The export
  panel and provenance report exclusions by reason. The first valid row for
  an accession uses that accession verbatim; repeated rows append
  `__2`, `__3` and so on, and retain the accession in their descriptions.
  Pasted sequences use `user_provided_sequence_1`.
- Provenance captures the submitted and effective UniProt inputs, selected
  review status, counts, available release metadata, the original retrieval
  timestamp, filters and their scope, and the download timestamp in UTC.
  The raw sequence is omitted from raw-sequence provenance. Its CSV and FASTA
  contain the sequence by design.
- Composition tooltips use one-letter codes, three-letter codes and English
  names. Family tooltips label pooled counts and the chosen frequency measure.

## Testing and MVP acceptance

- All three search modes run in one page using clear English forms and
  corresponding results. The header, search, overview, visualization, data,
  and export/provenance sections follow the approved order.
- Unit tests cover accession lookup routing, EC query and review-filter
  construction, limits, and exact sequence preservation in FASTA. CSV and
  FASTA tests cover the same selected rows and missing sequence behavior.
- Offline AppTest scenarios cover submission for each mode, repeat reruns,
  empty results, failed requests, invalid sequences, filters, and visible
  provenance. Synthetic fixtures are test-only and explicitly labelled.
- Results match the existing scientific modules. Both composition modes are
  clearly labelled, table filters and export scope agree, and missing values
  and failed analyses remain distinguishable.
- Verify charts, downloads, keyboard navigation, and readability on desktop
  and narrow screens in a browser. Use a separate live SQR/SQOR walkthrough
  for biological content, within the same general-purpose workspace.
- The hash-locked environment launches locally and the full automated suite
  passes. The future roadmap is clearly identified as planned work.
