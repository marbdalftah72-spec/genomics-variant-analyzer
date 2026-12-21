# Architecture

## Design principles

1. **Standard library only.** No pip installs; runs anywhere Python 3.10+ runs.
2. **Typed domain models.** `Variant`, `Gene`, `Sample`, and `Annotation`
   dataclasses flow between stages; raw dicts appear only at I/O boundaries.
3. **Pure stages, one facade.** Parsing, annotation, population lookup,
   scoring, classification, filtering, and reporting are independent
   functions. `VariantAnalyzer` (api.py) wires them into a pipeline.
4. **Fail loudly with typed errors.** `GenomicsError` subclasses distinguish
   validation, parse (with line numbers), filter-syntax, and persistence
   failures. The CLI maps them to exit code 2 with a readable message.
5. **Transparent heuristics.** Every score component and ACMG criterion is
   inspectable; nothing is a black box.

## Pipeline

```
VCF text/file ──► vcf_parser ──► [Variant] ──► validation
                                              │
              GeneIndex ──► annotation ──► [Annotation]
              PopulationDatabase ──┘    │
                                        ▼
                              scoring (ensemble score)
                                        ▼
                              ACMG classify (criteria + combining)
                                        ▼
        ┌───────────────┬───────────────┼────────────────┐
     filtering        stats           report        persistence
     (DSL)         (cohort)     (JSON/MD/HTML)     (SQLite)
```

Side subsystems (pedigree, pharmacogenomics, FASTA/reference, population
genetics) are usable independently of the main pipeline.

## Module map

| Module | Responsibility | Key types |
|---|---|---|
| `models` | Domain objects & enums | `Variant`, `Gene`, `Annotation`, `Consequence`, `Classification` |
| `errors` | Exception hierarchy | `GenomicsError`, `ParseError`, `ValidationError`, … |
| `validation` | Input rules | `validate_variant`, `validate_gene`, `collect_errors` |
| `utils` | Sequence math | codon table, Grantham matrix, `translate`, `find_orfs` |
| `vcf_parser` | VCF/TSV I/O | `parse_vcf`, `write_vcf`, `VcfFile` |
| `fasta` | Reference genome | `parse_fasta`, `ReferenceGenome` |
| `annotation` | Consequence prediction | `GeneIndex`, `predict_consequence` |
| `population` | Pop-gen | `PopulationDatabase`, `hardy_weinberg`, `fst`, LD |
| `scoring` | Score + ACMG | `score_annotation`, `detect_criteria`, `combine_criteria` |
| `filtering` | Filter DSL | `FilterExpression`, `filter_variants` |
| `stats` | Cohort stats | `cohort_summary`, `fisher_exact`, `gene_burden` |
| `pedigree` | Families | `parse_ped`, `mendelian_errors`, `inheritance_pattern` |
| `pharmacogenomics` | PGx | `phenotype`, `drug_guidance`, `pgx_panel` |
| `persistence` | SQLite store | `VariantStore` |
| `report` | Rendering | `build_report`, `render_report` |
| `api` | Facade | `VariantAnalyzer` |
| `cli` | Command line | `main`, subcommands |
| `demo` | Built-in dataset | `DEMO_VCF`, `DEMO_PED` |

## Extension points

- **Gene models:** `GeneIndex.from_json(...)` with any transcript set.
- **CDS sequences:** pass `cds_by_gene={symbol: cds}` for codon-accurate
  HGVS and synonymous/missense/nonsense calls.
- **Population data:** `PopulationDatabase.load_rows(...)` from gnomAD-like
  exports; per-population AF and max-population AF are supported.
- **Scoring weights:** `score_annotation(..., weights={...})`; weights are
  validated and normalized.
- **Extra ACMG evidence:** `classify(ann, variant, extra_criteria=["PS3"])`
  or de-novo / in-trans flags feed PS2 / PM3.
