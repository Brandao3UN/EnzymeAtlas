# EnzymeAtlas

**Computational enzyme exploration — from amino acid sequences to scientific insights.**

`v0.1.0 MVP` · `Python` · `Biopython` · `pandas` · `Streamlit` · `200 tests passed (macOS)`

![EnzymeAtlas home screen](docs/screenshots/homepage.png)

## Overview

EnzymeAtlas is an interactive bioinformatics portfolio project for retrieving, characterising and comparing proteins and enzyme families. It combines UniProtKB retrieval, sequence-based physicochemical analysis and interactive scientific visualisation in a single workspace.

The first MVP supports exploratory protein analysis and reproducible data exports. It is intended for educational and research exploration, not clinical or experimental decision-making.

## Core features

| Capability | Description |
| --- | --- |
| Protein lookup | Retrieve a UniProt accession or discover candidates by protein name or gene symbol. |
| Enzyme family analysis | Search by EC number, family name or advanced UniProt query; restrict by review status and organism. |
| Raw sequence analysis | Characterise a supplied amino acid sequence without a UniProt request. |
| Physicochemical profiling | Length, calculated mass, theoretical pI, aromaticity, instability index, GRAVY, cysteine count and fraction. |
| Sequence exploration | Inspect numbered residues, amino acid composition and residue positions; highlight multiple amino acids. |
| Comparative analysis | Distributions, descriptive and grouped statistics, mean per-protein and pooled residue composition. |
| Filtering and exports | Filter retrieved datasets and export CSV, FASTA and JSON provenance. Family exports support original and filtered scopes. |

## Application previews

### Individual protein characterisation

Human mitochondrial sulfide:quinone oxidoreductase (SQOR; UniProtKB `Q9Y6N5`).

![SQOR physicochemical profile](docs/screenshots/protein-analysis.png)

![SQOR amino acid composition](docs/screenshots/amino-acid-composition.png)

### Sequence explorer

![Numbered SQOR amino acid sequence](docs/screenshots/sequence-explorer.png)

<details>
<summary>Additional search modes</summary>

**Enzyme family search**

![Enzyme family query controls](docs/screenshots/family-search.png)

**Raw sequence analysis**

![Raw sequence input](docs/screenshots/raw-sequence.png)

</details>

## Scientific workflow

```mermaid
flowchart TD
    A[Protein lookup or family query] --> B[UniProt REST API]
    B --> C[Record parsing]
    D[Raw amino acid sequence] --> E[Sequence validation]
    C --> E
    E --> F[Biopython physicochemical analysis]
    F --> G[Statistics and visualisation]
    G --> H[Interactive exploration and export]
```

Records with missing or unsupported sequences are retained in family datasets with an explicit analysis status rather than silently discarded. Retrieval metadata distinguishes database matches from retrieved and successfully analysed records.

## Getting started

The validated baseline is CPython **3.15.2 on macOS arm64**. Windows x86-64 and Linux x86-64 wheel resolution have been checked, but native execution on those platforms is not yet confirmed. See [MVP validation](docs/mvp_validation.md#platform-compatibility-and-release-status).

Clone the repository through GitHub Desktop or Git and open a terminal in its root directory. Use CPython 3.15 for the documented installation baseline.

### macOS / Linux

```bash
python3.15 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: --require-hashes -r requirements.txt
.venv/bin/python -m pip check
.venv/bin/python -m streamlit run app.py
```

### Windows (PowerShell)

```powershell
py -3.15 -m venv .venv
.venv\Scripts\python.exe -m pip install --only-binary=:all: --require-hashes -r requirements.txt
.venv\Scripts\python.exe -m pip check
.venv\Scripts\python.exe -m streamlit run app.py
```

Open <http://localhost:8501>. Stop the server with `Ctrl+C`. Shell activation is not required.

## Try it out

| Mode | Example |
| --- | --- |
| Direct accession | `Q9Y6N5` — human SQOR |
| Protein discovery | `Hexokinase` — protein name |
| Enzyme family (EC number) | `2.7.1.1` — hexokinase |
| Advanced UniProt query | `(ec:1.8.5.4 OR ec:1.8.5.8) AND taxonomy_id:2` — bacterial SQR/SQOR |
| Raw sequence | `MKACVGLCT` — short demonstration sequence |

Select **Both** review statuses to include reviewed and unreviewed entries in the bacterial query. The default family retrieval limit is 100; local installations support up to 1,000. `ENZYMEATLAS_MAX_FAMILY_RESULTS` can lower the deployment cap.

## Architecture

| Component | Responsibility |
| --- | --- |
| `app.py`, `app_assets/`, `.streamlit/` | Application interface and styling |
| `src/uniprot_client.py` | API requests, pagination and retrieval metadata |
| `src/protein_parser.py` | Structured protein records |
| `src/protein_analysis.py` | Sequence-based properties |
| `src/protein_statistics.py` | Dataset-level statistics |
| `src/search_workflow.py` | Search and analysis orchestration |
| `src/result_*.py`, `src/discovery_workspace.py` | Interactive results and discovery |
| `src/dataset_filters.py`, `src/data_export.py` | Filtering and scientific exports |
| `tests/` | Automated tests |
| `docs/` | Design, validation and case studies |
| `data/raw/`, `data/processed/`, `results/`, `notebooks/` | Data, generated outputs and exploratory work |

## Scientific validation and performance

The MVP development run on macOS passed **200 automated tests** and dependency checks. Validation included live UniProt searches, mocked failure scenarios, parser and analysis tests, and browser-based interaction checks.

On 8 December 2026 UTC, a live bacterial SQR/SQOR query returned 964 records. Of those, 963 were successfully characterised and one contained an unsupported `X` residue. A broader query retrieved and characterised the first 1,000 of 2,656 matches in two pages.

| Records | Parse + analyse | Statistics | Peak traced Python allocations |
| ---: | ---: | ---: | ---: |
| 100 | 0.012 s | 0.139 s | 1.83 MiB |
| 250 | 0.028 s | 0.355 s | 4.07 MiB |
| 500 | 0.048 s | 0.790 s | 8.83 MiB |
| 1,000 | 0.091 s | 1.660 s | 17.06 MiB |

These local offline timings used fixed prefixes of the broader response on macOS arm64 with CPython 3.15.2. The validation report gives medians of three timed runs after warm-up for each phase. Peak traced allocations came from a separate run and exclude already-loaded input JSON, native allocations, browser memory and network or server buffers. The broader live retrieval took 3.85 s in a single run. Network performance, database content and hosted performance may differ, and concurrent sessions were outside the benchmark.

See the [SQR case study](docs/sqr_case_study.md), [MVP validation report](docs/mvp_validation.md) and [UI design](docs/ui_design.md) for methods, results and limitations.

## Scientific limitations

- Calculated properties are sequence-derived estimates, not experimentally measured values.
- UniProt annotations vary in evidence and completeness; unreviewed records require particular care.
- Limited searches return server-ordered subsets, not necessarily representative samples.
- Mean per-protein composition and pooled residue composition answer different statistical questions.
- Global sequence properties do not establish catalytic residues, enzyme activity or structural relationships.
- Native Windows/Linux execution, hosted performance and concurrent-session behaviour still require validation.

## Development and reproducibility

Install `requirements-dev.txt` instead of `requirements.txt` to include pytest, then run:

```bash
.venv/bin/python -m pytest -q
.venv/bin/python -m pip check
```

On Windows, use `.venv\Scripts\python.exe` instead of `.venv/bin/python`.

<details>
<summary>Dependency lock maintenance</summary>

The `.in` files declare direct dependencies. The `.txt` files contain
exact direct and transitive pins and SHA-256 hashes for wheels. Platform
markers select `watchdog` on non-macOS platforms and `colorama` for Windows
development. Regenerate with the pinned universal resolver **uv 0.13.13**.
The previous pip-tools procedure on macOS evaluated markers only for its
host, so it omitted these two dependencies. Install uv in a separate
tooling environment and compile runtime first because the development
input constrains matching packages through `requirements.txt`.

```sh
python3.15 -m venv .venv/lock-uv
.venv/lock-uv/bin/python -m pip install --only-binary=:all: --no-deps uv==0.13.13
.venv/lock-uv/bin/uv --no-config pip compile requirements.in --universal --python-version 3.15.2 --no-build --generate-hashes --default-index https://pypi.org/simple --output-file requirements.txt
.venv/lock-uv/bin/uv --no-config pip compile requirements-dev.in --universal --python-version 3.15.2 --no-build --generate-hashes --default-index https://pypi.org/simple --output-file requirements-dev.txt
```

On Windows use `py -3.15` for the first command and the executables in
`.venv\lock-uv\Scripts\` for the others. Keep the existing output files in
place during regeneration so uv can reuse compatible pins. Review the
resulting dependency diff and verify a clean hash-checked install. Wheel
verification must evaluate the target platform's markers separately when
using pip from a foreign operating system.

</details>

## Roadmap

| Version | Scope | Status |
| --- | --- | --- |
| v0.1.0 | Retrieval, physicochemical profiling, visualisation and exports | Implemented |
| v0.2 | Sequence alignment, conservation, phylogeny and basic 3D structure viewing | Planned |
| v0.3 | Exploratory machine learning and dimensionality reduction | Proposed |
| v0.4 | Protein embeddings and AI-assisted analysis | Future direction |

## Acknowledgements and licensing

EnzymeAtlas source code is available under the [MIT License](LICENSE). See [CITATION.cff](CITATION.cff) for software citation metadata and the [changelog](CHANGELOG.md) for release details.

Protein records and annotations shown in the SQOR screenshots are from the [UniProt Consortium's UniProtKB entry Q9Y6N5](https://www.uniprot.org/uniprotkb/Q9Y6N5/entry). EnzymeAtlas reformats those records and calculates its own sequence-derived properties. UniProt applies [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) to the copyrightable parts of its databases. Keep the UniProt credit, licence information and available retrieval provenance when sharing exported UniProt data, and indicate any changes. See the [UniProt licence](https://www.uniprot.org/help/license).

EnzymeAtlas uses [Requests](https://requests.readthedocs.io/), [pandas](https://pandas.pydata.org/), [NumPy](https://numpy.org/), [Biopython](https://biopython.org/), [Matplotlib](https://matplotlib.org/), [Altair](https://altair-viz.github.io/) and [Streamlit](https://streamlit.io/), with [pytest](https://docs.pytest.org/) for development. Dependencies are installed separately and retain their upstream licences and notices. The interface uses [Google Material Symbols](https://github.com/google/material-design-icons#license) via Streamlit under Apache 2.0. The repository contains the workspace artwork as editable source in [app_assets/](app_assets/).

Developed as a personal bioinformatics portfolio project using an AI-assisted development workflow, with human-led project decisions, scientific interpretation and validation.
