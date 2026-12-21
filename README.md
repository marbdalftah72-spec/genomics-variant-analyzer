# Genomics Variant Analyzer

By Ammar — AI Engineer

A dependency-free (Python 3.10+ standard library only) toolkit for
annotating, scoring, classifying, filtering, and reporting genomic variants
from VCF files — with population genetics, pedigree/inheritance analysis,
pharmacogenomics, SQLite persistence, and multi-format reporting.

> **Disclaimer:** research and education tool. Scores and ACMG-style
> classifications are transparent heuristics, not a clinical diagnosis.
> Clinical interpretation requires validated pipelines and qualified review.

## Features

| Subsystem | What it does |
|---|---|
| VCF I/O | VCF v4.x parser (plain + gzip), multi-allelic splitting with genotype remapping, INFO coercion, VCF/TSV writers |
| FASTA / reference | FASTA parser, region fetching (strand-aware), REF-allele checking, GC stats, ORF finding |
| Annotation | Gene interval index, consequence prediction (missense, synonymous, nonsense, frameshift, splice, UTR, intron, intergenic), codon-level HGVS c./p. from a supplied CDS, Grantham distances |
| Scoring | Transparent weighted ensemble: consequence, Grantham, conservation, population frequency, quality |
| Classification | ACMG/AMP-style criteria detection (PVS1, PS2, PM2, PM3, PM4, PP2, PP3, BA1, BS1, BP7) + Richards et al. combining rules |
| Population genetics | Frequency database with Wilson CIs, Hardy–Weinberg test, Fst, linkage disequilibrium (D, D′, r²), carrier frequencies |
| Statistics | Ti/Tv, zygosity/call-rate per sample, AF spectrum, gene burden, Fisher exact, chi-square, case–control enrichment |
| Filtering | Programmatic filters + a composable expression DSL (`qual >= 90 and af < 0.01`, `gene in (BRCA1, BRCA2)`, `not impact == MODIFIER`) |
| Pedigree | PED parsing, Mendelian error detection, AD/AR/X-linked/de-novo pattern scoring, recurrence risk |
| Pharmacogenomics | Star-allele activity scores → metabolizer phenotypes for CYP2D6, CYP2C19, CYP2C9, TPMT, DPYD, VKORC1 with drug guidance |
| Persistence | SQLite store for variants, annotations, samples, and analysis runs; region/gene/classification queries |
| Reporting | Ranked JSON, Markdown, HTML (escaped), TSV, and annotated VCF exports |

## Quick start

No installation or dependencies needed:

```bash
cd project52-genomics-variant-analyzer

# Built-in demo (12 variants, 3 samples)
python3 -m genomics_variant_analyzer demo
python3 -m genomics_variant_analyzer demo --format html > report.html

# Analyze your own VCF
python3 -m genomics_variant_analyzer analyze sample.vcf --out report.md
python3 -m genomics_variant_analyzer analyze sample.vcf --format json
python3 -m genomics_variant_analyzer stats sample.vcf
python3 -m genomics_variant_analyzer filter sample.vcf \
    --expression "qual >= 30 and af < 0.01 and impact in (HIGH, MODERATE)"

# Pharmacogenomics & population genetics
python3 -m genomics_variant_analyzer pgx CYP2D6 '*1/*4' --drug codeine
python3 -m genomics_variant_analyzer hw 81 18 1

# Persist and query
python3 -m genomics_variant_analyzer init-db sample.vcf --db variants.db
python3 -m genomics_variant_analyzer query --db variants.db --gene BRCA1
python3 -m genomics_variant_analyzer query --db variants.db --region 17:41000000-41300000

# Pedigree checks
python3 -m genomics_variant_analyzer pedigree sample.vcf --ped family.ped
```

## Python API

```python
from genomics_variant_analyzer import VariantAnalyzer, VariantStore

analyzer = VariantAnalyzer(store=VariantStore("variants.db"))
result = analyzer.analyze_vcf("sample.vcf")

print(result["summary"]["classifications"])
for ann in result["ranked"][:10]:
    print(ann.variant_key, ann.gene, ann.consequence.value,
          ann.classification.value, round(ann.score, 3), ann.acmg_criteria)

rare_high = analyzer.filter(result, expression="impact == HIGH and af < 0.001")
analyzer.export_report(result, "report.html")
analyzer.save(result, label="cohort-1")

print(VariantAnalyzer.pgx("CYP2C19", "*2/*2", drug="clopidogrel"))
print(VariantAnalyzer.hardy_weinberg(81, 18, 1))
```

Custom gene models and population data plug in cleanly:

```python
from genomics_variant_analyzer import GeneIndex, PopulationDatabase, VariantAnalyzer

genes = GeneIndex.from_json("genes.json")          # see examples/genes.json
pop = PopulationDatabase()
pop.load_rows([{"chrom": "17", "pos": 41209050, "ref": "C", "alt": "T",
                "population": "global", "ac": 3, "an": 250000}])
analyzer = VariantAnalyzer(gene_index=genes, pop_db=pop)
```

## Project layout

```
genomics_variant_analyzer/   # 16 modules
  models.py            domain models & enums
  errors.py            typed exception hierarchy
  validation.py        variant/gene/genotype/config validation
  utils.py             codon table, Grantham matrix, sequence utilities
  vcf_parser.py        VCF parse/write, TSV export
  fasta.py             FASTA + reference genome
  annotation.py        gene index, consequence + HGVS prediction
  population.py        frequencies, HW, Fst, LD
  scoring.py           pathogenicity score + ACMG classification
  filtering.py         filter DSL + set operations
  stats.py             cohort statistics & enrichment tests
  pedigree.py          PED, Mendelian errors, inheritance
  pharmacogenomics.py  star alleles -> phenotypes
  persistence.py       SQLite store
  report.py            JSON/Markdown/HTML reports
  api.py               VariantAnalyzer facade
  cli.py               command-line interface
  demo.py              built-in demo dataset
tests/                 unittest suite (50+ tests)
docs/                  architecture, user guide, API, formats, ACMG notes
examples/              sample VCF, PED, gene model JSON
```

## Tests

```bash
python3 -m unittest discover -s tests -v
```

## Documentation

- [docs/user_guide.md](docs/user_guide.md) — workflows and CLI reference
- [docs/api.md](docs/api.md) — Python API reference
- [docs/architecture.md](docs/architecture.md) — subsystem design
- [docs/data_formats.md](docs/data_formats.md) — VCF/PED/FASTA/gene JSON
- [docs/acmg.md](docs/acmg.md) — scoring & classification methodology

## License

MIT License.


---

## 🖼️ Project Snapshot

![Genomics Variant Analyzer cover](https://capsule-render.vercel.app/api?type=waving&color=0:11998e,100:38ef7d&height=160&section=header&text=Genomics%20Variant%20Analyzer&fontSize=36&fontColor=ffffff&animation=fadeIn)

![Genomics Variant Analyzer repository card](https://github-readme-stats.vercel.app/api/pin/?username=marbdalftah72-spec&repo=genomics-variant-analyzer&theme=tokyonight&hide_border=true)

[🌐 Portfolio](https://marbdalftah72-spec.github.io/portfolio/) · [🐙 GitHub Profile](https://github.com/marbdalftah72-spec)
