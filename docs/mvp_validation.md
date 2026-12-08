# EnzymeAtlas v0.1 MVP validation

## Scope and environment

Step 5.5.8 was assessed on 8 December 2026 on the `feature/streamlit-ui`
branch. The local environment was macOS arm64, CPython 3.15.2, pip 26.2.2,
Streamlit 1.68.0, Altair 6.4.0, pandas 3.1.2, and Biopython 1.88.
The assessment covers retrieval, analysis, filtering, visualization,
exports, and public release readiness. The library pins and scientific
calculation modules were left unchanged.

## Functional and automated acceptance

- **175 offline tests passed.** Regressions cover empty and invalid
  sequences, annotation preservation, search grouping and effective queries,
  discovery selection and caching, previous-result labeling, filtered and
  original export scopes, neutral default residues, dynamic profiles, clear
  actions, exact positions, complete metric values, input caps, and CSV text
  escaping. No automated test depends on the network.
- `pip check` reported no broken installed requirements.
  `git diff --check` was clean.
- Direct accessions, gene and protein discovery, organism restrictions, family
  names, EC queries and advanced queries were exercised through live cases or
  offline UI tests. Tests check that candidate selection, filtered views,
  charts and exports can reuse retrieved data without a UniProt call.
- The previous successful analysis stays clearly labeled after an error.
  Successful new analyses start separate result controls. Raw sequence
  input and results live in the active Streamlit session.

## Live scientific verification

UniProtKB reported release `2026_04` for the family queries below.
These are observed results and counts at validation time.

| Accession | Retrieved identity | Length (residues) | Calculated mass (kDa) | Theoretical pI | Aromaticity (%) | Instability index | GRAVY | Cysteines |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Q9Y6N5 | Human sulfide:quinone oxidoreductase, mitochondrial | 450 | 49.96 | 9.18 | 9.33 | 36.90 | -0.212 | 5 |
| P19367 | Human hexokinase-1 | 917 | 102.48 | 6.36 | 6.98 | 37.84 | -0.210 | 20 |
| P01308 | Human insulin precursor | 110 | 11.98 | 5.22 | 8.18 | 40.33 | 0.193 | 6 |
| P04040 | Human catalase | 527 | 59.76 | 6.90 | 11.20 | 30.15 | -0.586 | 4 |
| P68871 | Human hemoglobin subunit beta | 147 | 16.00 | 6.74 | 8.84 | 6.16 | 0.014 | 2 |
| A0A553R591 | Mitochondrial sulfide:quinone oxidoreductase, *Danionella cerebrum* | 2,330 | 259.99 | 8.04 | 6.22 | 55.21 | -0.515 | 34 |

Checked the input sequence and source mass against each retrieved JSON record.
Independently counted residues and computed average sequence mass as the sum of
free amino acid masses minus one water per peptide bond. Direct ProtParam calls
confirmed aromaticity, instability, and GRAVY. Predicted charge at each reported
pI had magnitude below 0.03 in the same model. These results are sequence-derived
estimates. P01308 uses the full **110-residue precursor**. Mature insulin has
51 residues across two chains. The application preserves the sequence supplied
by UniProt, including signal peptides, propeptides and other domains.

| Family | Effective UniProt query | Matches | Retrieved | Analyzed |
|---|---|---:|---:|---:|
| Reviewed SQR/SQOR | `((ec:1.8.5.4 OR ec:1.8.5.8)) AND reviewed:true` | 6 | 6 | 6 |
| SQR/SQOR, both review statuses | `(ec:1.8.5.4 OR ec:1.8.5.8)` | 2,656 | 30 | 30 |
| Bacterial SQR/SQOR, both review statuses | `(ec:1.8.5.4 OR ec:1.8.5.8) AND taxonomy_id:2` | 964 | 30 | 30 |
| Reviewed catalase | `(ec:1.11.1.6) AND reviewed:true` | 150 | 20 | 20 |
| Reviewed hexokinase | `(ec:2.7.1.1) AND reviewed:true` | 58 | 20 | 20 |
| Reviewed mammalian insulin | `(gene_exact:INS AND taxonomy_id:40674) AND reviewed:true` | 34 | 20 | 19 |

All 30 sampled bacterial search records had the Bacteria lineage. The
*Danionella* record verified by accession is a eukaryotic fish entry.
The correctly grouped bacterial query did not reproduce its appearance.
The original beta query is unknown, so the cause of the earlier observation
cannot be established. The review selector applies to the whole submitted
expression and the effective query is visible in provenance.

For each family, checked retrieval order, sample size, residue weighting,
sample standard deviation and grouped row counts. The unsuccessful mammalian
insulin row remains in the dataset, with calculated-property summaries based
on successful rows. Sparse and constant samples use observation plots. Box
plots summarize a distribution, and visual extremes carry no significance
claim. Functional equivalence, enzyme subtype, experimental stability and
homology require independent evidence.

Raw cases included `MKACVGLCT`, a cysteine-free sequence, repeated residues,
lowercase, empty input, an unsupported symbol, and 20,000 valid residues.
Expected sequences and counts were preserved. Empty and invalid inputs were
rejected. The browser independently verified positions 3, 4 and 8 for A/C in
the nine-residue example, and 34 whole-sequence cysteines versus eight on the
last page of the long UniProt record.

## Browser verification

Inspected the in-app browser at 1440 × 900, 1280 × 800, and 430 × 900.
Verified the charcoal search and discovery surfaces, family cards in three
columns on laptop and two at 430 px, no page-level horizontal overflow at
430 px, and separate complete 11.98 and 259.99 mass values with kDa units.
Tables have their own horizontal scrolling where needed. Checked keyboard
selection, default and selected composition colors, the clearable residue
profile, sequence pagination and clearing, bacterial taxonomy and review
filtering, the histogram, box plot and observation view, stored-protein
inspection, all six explicit export controls, and previous-result labeling.
Verified the rendered tooltip showed Leucine, L, Leu, count 1 and frequency
11.11% for the raw example. A fresh browser tab started with an empty
sequence and no results while the first tab retained its analysis.
This was a visual and keyboard check on one browser engine, without formal
accessibility certification or a screen-reader/language matrix.

## Final Sequence Explorer refinement

The approved charcoal explorer uses 20 residue chips, with no default
selection. The composition selector and individual residue profile stay
linked to the explorer. Multi-selection supports inspection of different
amino acids in context. The count panel separates page and whole-sequence
totals and keeps positions and the full sequence available. Browser checks
at 1440, 1280 and 430 px verified the linked selection, responsive wrapping,
page navigation, clearing, and exact counts on live human SQOR. Glycine
and lysine each totaled 34 residues across the two displayed pages.

## Export verification

Reopened protein CSV, descriptive and grouped statistics CSV, composition
CSV, FASTA, and provenance JSON for original and filtered snapshots of the
mixed SQR/SQOR result. Checked row identity and statistics scope, and parsed
FASTA with Biopython. Automated cases cover precision, missing versus zero,
duplicate accessions, unsupported residues, safe filenames, text escaping,
and the omission of pasted raw sequences from provenance. CSV annotations
with formula-like prefixes receive a reversible apostrophe before quoting.
Source records and numerical values remain unchanged. The app directs users
to the explicit downloads by disabling the native table export shortcuts.
Spreadsheet behavior varies, especially after saving and reopening a CSV.
[OWASP CSV Injection](https://community.owasp.org/attacks/CSV_Injection)

## Performance and limits

Bounded live family retrievals of 6–30 records took **0.58–2.64 s** for
network retrieval and **0.04–0.10 s** for local parsing, analysis and
summaries. The measurements are specific to the local network and records.

Offline tests replicated the same saved-in-memory public sample to stress
the scientific backend without making further requests. These are one-run
wall-clock timings with Python allocation tracing enabled. The chart column
measures Altair JSON preparation. Peak memory is traced Python allocation
and excludes native/browser/server memory. Output sizes include all generated
tabular and FASTA strings.

| Rows | Parse (s) | Analyze (s) | Statistics (s) | Filter (s) | Chart spec (s) | Exports (s) | Peak (MiB) | Export size (MB) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | .001 | .009 | .050 | .001 | .069 | .008 | 1.59 | .039 |
| 100 | .002 | .073 | .120 | .001 | .014 | .021 | .98 | .296 |
| 500 | .007 | .359 | .135 | .001 | .019 | .082 | 3.56 | 1.385 |
| 1,000 | .013 | .733 | .152 | .002 | .025 | .155 | 7.01 | 2.749 |

The first chart measurement includes initialization. Browser filtering and
chart changes at the tested sizes appeared responsive. No frame-rate or
concurrent-user load measurement was made. These beta-era 500- and 1,000-row cases exercised the backend only. The
scalability follow-up below supersedes the earlier local 100-row cap. Pasted
sequences are limited to 20,000 characters, and search fields to 2,048.

## Step 5.5.9.2.1 retrieval scalability

Local family retrieval now offers presets of 50, 100, 250, 500 and 1,000
and a custom limit. The default is 100. Set
`ENZYMEATLAS_MAX_FAMILY_RESULTS=100` before launching a public trial.
The variable accepts 1 through 1,000. Discovery retains its six-candidate
cap. Measurements below were taken on macOS arm64 with CPython 3.15.2.

### Live validation

On 8 December 2026 UTC, UniProt reported release `2026_04` dated
4 November 2026. Each query ran once, passing a limit of 1,000 and
using two pages of at most 500 entries. All 964 records from the bacterial
query had a bacterial lineage. One record retained in that dataset,
`A0A7L6AMG4`, contains an unsupported `X` at position 94 and could not
be characterized. Its sequence and failure message remain available in the
dataset and CSV. FASTA excludes unsupported sequences with a reason.

| UniProt query | Matches | Retrieved | Analyzed | Retrieval elapsed | Decoded JSON |
|---|---:|---:|---:|---:|---:|
| `(ec:1.8.5.4 OR ec:1.8.5.8) AND taxonomy_id:2` | 964 | 964 | 963 | 3.317 s | 7.80 MB |
| `(ec:1.8.5.4 OR ec:1.8.5.8)` | 2,656 | 1,000 | 1,000 | 3.851 s | 9.14 MB |

The first response set the bacterial progress target to 964 with events at
500 and 964. The broader search used a target of 1,000 with events at 500
and 1,000. The broader server-ordered subset supplied the 1,000-row case
and all of the smaller offline prefixes. These data describe the retrieved
subsets and their sampling may be unrepresentative.

### Offline performance

Fixed prefixes of the broader response exercised parsing, characterization,
all summary calculations, chart preparation, local selection, and all six
export formats. Time values are medians of three runs after a warm-up.
Chart timing covers generating specifications for observations, histogram,
box plot and amino acid composition. Filter timing covers applying a
review-status mask and selecting rows. Recomputing summaries for a changed
filter is measured separately below. Export timing includes generating
strings in memory. Peak memory is traced Python allocation for a separate
run of each size, excluding the already-loaded input JSON, native libraries,
browser memory and network or server buffers.

| Records | Parse (s) | Analyze (s) | Statistics (s) | Chart specs (s) | Filter (s) | Exports (s) | Peak (MiB) | Export size (MB) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | .0007 | .0114 | .1389 | .0135 | .0005 | .0068 | 1.83 | .315 |
| 250 | .0016 | .0263 | .3550 | .0153 | .0006 | .0141 | 4.07 | .753 |
| 500 | .0026 | .0456 | .7899 | .0158 | .0007 | .0249 | 8.83 | 1.495 |
| 1,000 | .0051 | .0863 | 1.6597 | .0180 | .0008 | .0471 | 17.06 | 2.969 |

The 1,000-record dataset had 910 unique organisms. Grouped statistics
dominated local processing. In one offline Streamlit AppTest run, the
initial render took 2.118 s, changing the chart took .109 s, filtering to
994 unreviewed records and recalculating summaries took 2.233 s, and
switching the composition measure afterward took .085 s. These figures
do not represent network latency or concurrency. A 100-record starting
public cap leaves room for concurrent use while host-side measurements
are collected. Monitor API errors, response latency and per-session
memory, and enforce request limits before opening public access.

### Browser and regression checks

At 1440 × 900 and 1280 × 800, the app replayed the saved API pages through
the standard paginator. The 1,000-record workspace rendered in about
2.2 s after submission in one local browser observation, excluding live
network retrieval. Checked overview counts, observation, histogram
and box plots, descriptive and grouped statistics, pooled composition,
filter reset, the protein table and selector, the linked glycine
profile and second sequence page, and export scopes of six filtered
and 1,000 original records. The box plot retained all 1,000 observation
marks. The replay logged only the initial two page requests.

All 200 automated tests passed. `pip check` and `git diff --check` passed.
The suite includes exact page-limit and progress assertions,
failure after a partial retrieval, preservation of first-page metadata,
configuration validation, and 1,000-row filtering, statistics and export
coverage. The refreshed worktree scan found no credential-like content,
local absolute paths, or unignored generated data. Windows/Linux wheel verification and deployment limitations
remain as documented below. Raw replay snapshots and validation tools
belong under ignored output paths.

## Security and privacy review

- A path and common credential-pattern scan covered the current release
  candidate and reachable Git blobs. It found no likely secrets, local
  absolute home paths, or tracked private data or generated results. This
  pattern scan is bounded to reachable history and cannot prove absence
  of secrets. Commit author contact metadata exists. Verify it is suitable
  for public attribution before opening the repository.
- The application has no credential requirement. UniProt requests are
  bounded and have five-second connect and thirty-second read timeouts.
  Network notices omit exception URLs and raw connection details. Unexpected
  UI errors omit internal tracebacks. Biological annotations use text/table
  rendering, and generated HTML escapes residue elements and metric values.
- Raw sequence inputs stay in the current session, bypass UniProt and shared
  caches, and appear in intentional CSV/FASTA downloads. Public UniProt
  responses use bounded session caches. Qualitative and automated checks
  do not replace multi-user isolation and load validation on the final host.

## Platform compatibility and release status

Step 5.5.9.1 regenerates the runtime and development locks with uv's
universal marker evaluation. Every pre-existing pin remained at the same
version. Both locks now include `watchdog==7.1.1` for non-macOS systems.
The development lock includes `colorama==0.4.6` for Windows. Altair is
recorded in `requirements.in` because the application imports it directly.
The hashes are generated from the Python package index. Repeating the
documented compilation gave byte-for-byte identical locks.
[Installation and lock generation](../README.md#dependency-updates)

| Environment | Dependency verification | Tests and app execution |
|---|---|---|
| macOS arm64, CPython 3.15.2 | Clean hash-checked runtime install (40 packages) and development install (44 packages). `pip check` passed. | 176 offline tests passed in both environments. Clean Streamlit startup, HTTP 200 on `/_stcore/health`, and the first page rendered through the interaction API. |
| Windows x86-64, CPython 3.15.2 target | Both locks resolved. Downloaded and checked the hashes and dependency metadata for 41 runtime and 46 development wheels. | Native installation, tests and execution remain unverified. |
| Linux x86-64, CPython 3.15.2 target | Both locks resolved. Downloaded and checked the hashes and dependency metadata for 41 runtime and 45 development wheels compatible with the manylinux 2.28 baseline. | Native installation, tests and execution remain unverified. |
| Streamlit Community Cloud | The published policy includes the released 3.15 series, and 3.12 is the default. A binary-only, hash-enforced dry run for Linux x86-64 at the manylinux 2.31 baseline resolved 41 runtime packages. | Actual Cloud Python patch version, installation, health, and public execution remain unverified. |

Use the host's available Python 3.15 release for eventual deployment.
Community Cloud documents Debian Linux and recognizes the root
`requirements.txt`. The manylinux 2.31 check models a compatible Linux
environment without assuming that it is the live host image. Validate the
actual platform interpreter and installer through a deployment smoke test.
[Community Cloud Python versions](https://docs.streamlit.io/deploy/streamlit-community-cloud/deploy-your-app/deploy)
[Community Cloud dependency selection](https://docs.streamlit.io/deploy/streamlit-community-cloud/deploy-your-app/app-dependencies)
[Supported CPython releases](https://devguide.python.org/versions/)

### Pre-commit review

The project working tree and reachable Git history were checked for common
credential patterns, absolute home paths, private files and generated
outputs. No likely credential exposure or confidential dataset was
identified. Reachable commits contain one ordinary author/committer contact.
Confirm that this address can be published before changing repository
visibility. The project keeps its technical guidelines in `AGENTS.md`.
The locally generated Streamlit skill symlink is ignored because it targets
the local virtual environment.

Include application source, tests, Streamlit theme configuration, source SVGs
and CSS, dependency inputs and locks, and design and validation documentation.
Exclude local environments, caches, secrets, generated data, screenshots and
temporary validation artifacts. SVG artwork is app-owned. No copied font
files or externally hosted artwork were identified in the candidate files.
Project licensing remains a later release decision.

**Acceptance status.** Local MVP validation and portable dependency
resolution passed. The feature branch is ready for the separately approved
commit and merge step from the verified macOS baseline. Public release and
deployment still need confirmation of author metadata, license and asset
attribution review, native Windows/Linux execution checks, and rollout
verification with request limiting and monitoring.
