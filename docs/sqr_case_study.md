# SQR/SQOR case study

Phase 5.7 validates EnzymeAtlas on the reviewed UniProtKB records indexed under
two EC numbers for sulfide:quinone oxidoreductase. The statistics describe this
set of records. The human SQOR entry serves as a reference.

## Dataset identification and provenance

UniProtKB was queried on **8 December 2026, 10:07:21–10:07:29 Europe/Lisbon
(UTC+00:00)**. All saved requests reported release **2026_04**, dated
**4 November 2026**. Each count came from the `X-Total-Results` header of
`GET https://rest.uniprot.org/uniprotkb/search` with `format=json` and
`size=1`. The header reports total hits across pages, regardless of how many
records are in the response body. [UniProt API reference paper](https://academic.oup.com/nar/article/53/W1/W547/8126256)

| Exact UniProtKB query | Hits |
|---|---:|
| `ec:1.8.5.4` | 967 |
| `ec:1.8.5.8` | 1,689 |
| `(ec:1.8.5.4 OR ec:1.8.5.8)` | 2,656 |
| `ec:1.8.5.4 AND reviewed:true` | 3 |
| `ec:1.8.5.8 AND reviewed:true` | 3 |
| `(ec:1.8.5.4 OR ec:1.8.5.8) AND reviewed:true` | 6 |

Both unions equalled the sum of their individual counts in this release,
which implies zero overlap in the indexed hits. All six reviewed hits were
retrieved in UniProt order. They represent six distinct accessions and six
distinct organism labels. Human SQOR, Q9Y6N5, was fetched separately from
`/uniprotkb/Q9Y6N5.json`; its sequence and all calculated properties matched
the corresponding row in the six-record set. The separate fetch contributes
no additional row to the statistics.

The IUBMB lists EC 1.8.5.4 as bacterial sulfide:quinone reductase, a
polysulfide-producing activity, and EC 1.8.5.8 as eukaryotic sulfide quinone
oxidoreductase, a sulfane sulfur transfer activity. An EC query selects indexed
activity annotations. Its hits can include entries outside the taxonomic
wording of the accepted name, such as the archaeal record Q7ZAG8 in this set.
Unannotated or differently annotated homologs may be missed. Review status
describes curation, and the evidence attached to individual annotations can
vary. The reviewed set is a release-specific subset of available annotations.
[IUBMB EC 1.8.5.4](https://iubmb.qmul.ac.uk/enzyme/EC1/8/5/4.html) · [IUBMB EC 1.8.5.8](https://iubmb.qmul.ac.uk/enzyme/EC1/8/5/8.html)

## Analysis and results

The existing UniProt client retrieved the full JSON record objects. The parser
structured the annotations and sequences, then `analyze_dataframe()`
computed all ten properties. All six reviewed records succeeded, with zero
missing and zero invalid sequences. The mass calculation uses average isotopic
masses for a linear, unmodified chain with free termini. pI is the zero-charge
point of Biopython's sequence-based pKa model. GRAVY is the mean
Kyte–Doolittle hydropathy score. Aromaticity is the sequence fraction made up of
phenylalanine, tryptophan and tyrosine. The instability index is an empirical
sequence score based on adjacent residue pairs. [Biopython ProtParam documentation](https://biopython.org/docs/latest/api/Bio.SeqUtils.ProtParam.html)

Each organism group contained one reviewed and successfully analyzed record.
For any property in an organism group, count was 1, mean, median, minimum and
maximum equalled that record's value, and sample standard deviation was
undefined. Organism labels below are shortened for display. The source labels
and complete group statistics are in the JSON exports.

| Accession | Organism | EC | Residues | UniProt mass (Da) | Calculated mass (Da) | pI | GRAVY | Cys count | Cys fraction |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| Q9Y6N5 | *Homo sapiens* | 1.8.5.8 | 450 | 49,961 | 49,960.1148 | 9.1803 | −0.2124 | 5 | 0.011111 |
| B7JBP8 | *Acidithiobacillus ferrooxidans* | 1.8.5.4 | 434 | 47,406 | 47,405.2113 | 6.3334 | −0.0965 | 5 | 0.011521 |
| Q7ZAG8 | *Acidianus ambivalens* | 1.8.5.4 | 409 | 45,152 | 45,151.2991 | 6.3348 | −0.1946 | 3 | 0.007335 |
| Q9R112 | *Mus musculus* | 1.8.5.8 | 450 | 50,282 | 50,281.8172 | 9.1977 | −0.1716 | 8 | 0.017778 |
| O67931 | *Aquifex aeolicus* (VF5) | 1.8.5.4 | 430 | 47,449 | 47,448.4822 | 6.5282 | −0.0323 | 7 | 0.016279 |
| Q54DK1 | *Dictyostelium discoideum* | 1.8.5.8 | 452 | 50,145 | 50,143.9197 | 8.9771 | −0.3274 | 4 | 0.008850 |

Descriptive statistics over the six records are below. SD is the sample
standard deviation, using `n − 1`. Values are rounded for display only.

| Property | n | Mean | Median | Sample SD | Min | Max |
|---|---:|---:|---:|---:|---:|---:|
| Length (residues) | 6 | 437.5 | 442 | 16.7541 | 409 | 452 |
| Calculated mass (Da) | 6 | 48,398.4741 | 48,704.2985 | 2,071.9790 | 45,151.2991 | 50,281.8172 |
| Predicted pI | 6 | 7.7586 | 7.7527 | 1.4932 | 6.3334 | 9.1977 |
| Aromaticity (fraction) | 6 | 0.098712 | 0.100052 | 0.005085 | 0.092166 | 0.103982 |
| Instability index | 6 | 35.1501 | 35.8806 | 7.8956 | 21.1291 | 42.7996 |
| GRAVY | 6 | −0.1725 | −0.1831 | 0.1015 | −0.3274 | −0.0323 |
| Cysteine count | 6 | 5.3333 | 5 | 1.8619 | 3 | 8 |
| Cysteine fraction | 6 | 0.012146 | 0.011316 | 0.004105 | 0.007335 | 0.017778 |

The six sequences contributed **2,625 residues**, of which **32** were
cysteine. The mean per-protein cysteine fraction was **0.012146 (1.2146%)**.
The pooled fraction was **32 / 2,625 = 0.012190 (1.2190%)**. The first gives
each protein equal weight, while the second gives each residue equal weight
and therefore weights longer proteins more heavily. The export contains both
frequency measures and total counts for all 20 standard amino acids.

## Human SQOR reference and scientific interpretation

[UniProtKB Q9Y6N5](https://www.uniprot.org/uniprotkb/Q9Y6N5/entry) is the
reviewed human mitochondrial SQOR record (gene `SQOR`, entry version 194,
sequence version 1). The retrieved record lists evidence at the protein level.
The listed sequence has 450 residues and five cysteines (1.1111%). Its
calculated mass is **49,960.1148 Da**, versus **49,961 Da** in UniProt
(calculated minus UniProt **−0.8852 Da**). Its predicted pI is **9.1803**,
GRAVY is **−0.2124**, aromaticity is **0.093333**, and the instability index
is **36.9031**. Published biochemical and structural studies characterize
human SQOR as an FAD-dependent enzyme involved in the first step of
mitochondrial sulfide oxidation. That evidence is independent of the
composition and property calculations here. [Biochemical study](https://pubmed.ncbi.nlm.nih.gov/22852582/) · [Structural study](https://pubmed.ncbi.nlm.nih.gov/30905673/)

- **Cysteine content** describes how many cysteines are present. It gives no
  positional or mechanistic evidence about catalysis, oxidation state, or
  which residues participate in sulfur transfer. Residue-level conclusions
  require curated evidence, experimental results, or appropriately validated
  structural and sequence comparisons.
- **Length and mass** describe the full sequence supplied by UniProt. A mature
  mitochondrial chain, a recombinant construct, or a cofactor-bound protein
  can have a different mass. Both mass columns are sequence-based values,
  separate from experimental mass measurements.
- **pI and GRAVY** describe modeled charge and average hydropathy. A negative
  whole-sequence GRAVY is compatible with membrane association through local
  regions. The average cannot locate those regions. Predicted pI is distinct
  from an experimental pI or a catalytic pH optimum.
- **Scope** is limited to these six reviewed records. Each organism is
  represented once, so the group summaries provide no estimate of
  within-organism variability. The case study makes no type I–VI assignments.
  Published SQR classifications use structural and evolutionary evidence.
  [Structure-based SQR classification](https://pubmed.ncbi.nlm.nih.gov/20077566/)

## Validation and local files

- Compared every calculated length with both the source sequence length and
  the annotated UniProt length. Independently counted residues from the raw
  sequences and checked all counts, fractions, and cysteine values. The
  residue frequencies summed to 1 within floating-point tolerance.
- Cross-checked mass by summing average free-amino-acid masses and subtracting
  one water mass per peptide bond. Calculated minus UniProt mass ranged from
  **−1.0803 to −0.1828 Da**. The source of that small difference was not
  established by this comparison.
- Re-evaluated predicted charge at each returned pI with Biopython's charge
  model. All absolute residuals were below **0.001 elementary-charge units**.
  The largest was **0.000413 e** and the human residual was **+0.000294 e**.
  This verifies the numerical root within the model.
- Cross-checked overall and organism statistics using Python's
  `statistics` module, and both composition measures by independent residue
  counting. Confirmed that the analysis preserved the original parsed
  annotations and sequences.
- Complete automated suite on Python 3.15.2, Biopython 1.88, and pandas 3.1.2:
  **120 passed**.

The source and derived files are under the existing Git-ignored data directories.
Raw exports preserve all retrieved record objects, including sequences and
annotation evidence. The processed exports preserve the parsed fields and add
the calculated properties at full stored precision.

| File | Contents |
|---|---|
| [sqr_provenance_2026-12-08.json](../data/raw/sqr_provenance_2026-12-08.json) | Timestamp, request URLs, count headers, release and selection |
| [sqr_reviewed_2026-12-08.json](../data/raw/sqr_reviewed_2026-12-08.json) | Six full source records |
| [sqr_human_Q9Y6N5_2026-12-08.json](../data/raw/sqr_human_Q9Y6N5_2026-12-08.json) | Separately retrieved human source record |
| [sqr_analyzed_2026-12-08.json](../data/processed/sqr_analyzed_2026-12-08.json) | Six rows with source annotations and all ten properties |
| [sqr_human_Q9Y6N5_analyzed_2026-12-08.json](../data/processed/sqr_human_Q9Y6N5_analyzed_2026-12-08.json) | Human reference analyzed independently |
| [sqr_statistics_2026-12-08.json](../data/processed/sqr_statistics_2026-12-08.json) | Overview, descriptive and organism summaries, all frequencies and validation residuals |

To reproduce the numeric summaries from the saved snapshot in the project
environment:

```python
import json
from pathlib import Path

from src.protein_analysis import analyze_dataframe
from src.protein_parser import proteins_to_dataframe
from src.protein_statistics import (
    dataset_overview,
    describe_protein_properties,
    grouped_protein_statistics,
    mean_amino_acid_composition,
)

source = Path("data/raw/sqr_reviewed_2026-12-08.json")
records = json.loads(source.read_text(encoding="utf-8"))
result = analyze_dataframe(proteins_to_dataframe(records))
overview = dataset_overview(result)
properties = describe_protein_properties(result)
organisms = grouped_protein_statistics(result, "organism")
composition = mean_amino_acid_composition(result)
```
