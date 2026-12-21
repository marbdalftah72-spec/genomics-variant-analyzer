# Python API Reference

## Facade: `VariantAnalyzer`

```python
VariantAnalyzer(gene_index=None, pop_db=None, store=None, cds_by_gene=None)
```

| Method | Returns |
|---|---|
| `analyze_vcf(path_or_text, title=...)` | result dict (below) |
| `analyze_text(vcf_text)` | result dict |
| `analyze_variants(variants, samples=None)` | result dict |
| `annotate(variants)` | `list[Annotation]` (scored + classified) |
| `filter(result, expression=..., min_qual=..., max_af=..., genes=..., impacts=..., pass_only=...)` | `list[Variant]` |
| `render(result, fmt)` | `str` — `md`, `json`, `html`, `tsv`, `vcf` |
| `export_report(result, path, fmt=None)` | `Path` written |
| `save(result, label=...)` | `{"run_id": int, "store": {...}}` (needs `store=`) |
| `check_pedigree(result, ped_text)` | problems, Mendelian errors, inheritance patterns |
| `VariantAnalyzer.pgx(gene, diplotype, drug=None)` | phenotype + guidance dict |
| `VariantAnalyzer.pgx_panel({gene: diplotype})` | list of phenotype dicts |
| `VariantAnalyzer.hardy_weinberg(hom_ref, het, hom_alt)` | HW test dict |

**Result dict:** `variants`, `annotations`, `samples`, `report` (JSON-ready),
`summary`, `ranked` (annotations, most suspicious first), and `vcf` when
parsed from a file/text.

## Core types

- `Variant(chrom, pos, ref, alt, vid=".", qual=None, filter_status="PASS",
  info={}, genotypes={})` — `.key`, `.variant_type`, `.zygosity(sample)`,
  `.allele_frequency()`, `.to_dict()` / `Variant.from_dict(d)`.
- `Gene(symbol, chrom, start, end, strand, transcript, exon_starts,
  exon_ends, cds_start, cds_end)` — `.contains()`, `.in_exon()`, `.in_cds()`.
- `Annotation` — consequence, impact, HGVS, population AF, Grantham, score,
  classification, ACMG criteria, notes; `.to_dict()`.
- Enums: `VariantType`, `Consequence`, `Impact`, `Zygosity`, `Classification`.

## Subsystem functions

```python
from genomics_variant_analyzer import (
    parse_vcf, write_vcf, parse_fasta, ReferenceGenome,
    GeneIndex, annotate_variants, PopulationDatabase, hardy_weinberg,
    FilterExpression, filter_variants, VariantStore,
    combine_criteria, score_annotation, phenotype, drug_guidance, parse_ped,
)
```

- `parse_vcf(source)` — path (`.vcf`/`.vcf.gz`) or text → `VcfFile`
  (`.samples`, `.variants`, `.meta`). Multi-allelic sites are split.
- `GeneIndex.from_json(path_or_text_or_list)`; `.overlapping(chrom, pos)`,
  `.nearest(chrom, pos)`, `.by_symbol(name)`.
- `PopulationDatabase.add(key, population, ac, an)`, `.af(key)`,
  `.max_pop_af(key)`, `.populations(key)` with Wilson CIs.
- `FilterExpression("qual >= 30 and af < 0.01").apply(variants, annotations)`.
- `VariantStore(path)` — `save_variants`, `save_annotations`, `save_samples`,
  `query_region`, `annotations_for_gene`, `annotations_by_classification`,
  `top_scored`, `record_run`, `stats`.
- `combine_criteria(["PVS1", "PM2"])` → `Classification.LIKELY_PATHOGENIC`.
- Statistics: `cohort_summary`, `fisher_exact`, `case_control_enrichment`,
  `gene_burden`, `transition_transversion_ratio` (in `stats` module).
- Population: `fst`, `linkage_disequilibrium`, `expected_carrier_frequency`.

## Errors

All public functions raise `GenomicsError` subclasses:
`ValidationError`, `ParseError` (with `.line_no`), `FilterSyntaxError`,
`NotFoundError`, `ConfigurationError`, `PersistenceError`.
