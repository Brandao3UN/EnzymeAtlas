# Changelog

All notable changes to EnzymeAtlas will be documented in this file.

## [0.1.0]

Initial release of EnzymeAtlas, an interactive platform for computational enzyme exploration.

### Added

- Protein discovery through the UniProt REST API using accessions, protein names and gene symbols.
- Enzyme family searches using EC numbers, family names and advanced UniProt queries, with organism and review-status restrictions.
- Paginated retrieval of up to 1,000 protein records per local family search, with a configurable deployment limit and retrieval progress reporting.
- Local analysis of user-provided amino acid sequences.
- Sequence-derived physicochemical properties, including molecular mass, theoretical isoelectric point, aromaticity, instability index and GRAVY.
- Amino acid counts and frequencies, cysteine characterization and an interactive sequence explorer with residue highlighting.
- Dataset-level descriptive statistics, grouped comparisons and interactive distribution charts.
- Mean per-protein and pooled-residue amino acid composition summaries.
- Dataset filtering and individual protein inspection without additional retrieval requests.
- CSV, FASTA and JSON provenance exports, with explicit original and filtered dataset scopes where applicable.
- Retrieval metadata, source attribution and handling of missing or unsupported sequences without silently dropping records.
- Streamlit application with a responsive charcoal-themed interface.
- Reproducible, hash-pinned Python dependency locks, automated regression tests and cross-platform CI configuration.
- Documentation of the SQR/SQOR case study, computational validation and performance benchmarks.

### Validation

- 200 automated tests passed on the local macOS validation environment (CPython 3.15.2).
- Dependency integrity checks passed in that environment.
- Live retrieval and characterization were exercised with UniProt datasets of up to 1,000 records.
- Cross-platform wheel resolution was checked for the documented Python baseline; native Windows and Linux test results must be confirmed separately.

### Known limitations

- Calculated protein properties are sequence-derived estimates, not experimental measurements or functional predictions.
- Retrieved subsets follow UniProt result ordering and are not necessarily representative of complete enzyme families.
- Sequences containing unsupported residues are retained but are not characterized.
- Sequence alignment, phylogenetic analysis, structural visualization and machine learning are outside the scope of this release.
- Hosted performance, concurrent-session behavior and deployment-specific limits require separate validation.
