# User Guide

## Install / run

Nothing to install. From the project root:

```bash
python3 -m genomics_variant_analyzer --help
python3 -m genomics_variant_analyzer demo
```

Optionally `pip install .` provides the `genomics-variant-analyzer` command.

## CLI reference

| Command | Purpose | Example |
|---|---|---|
| `demo` | Run built-in demo data | `demo --format html` |
| `analyze` | Full pipeline + report | `analyze in.vcf --out report.md --db v.db` |
| `stats` | Cohort statistics JSON | `stats in.vcf` |
| `filter` | Keep matching variants | `filter in.vcf --expression "af < 0.01"` |
| `annotate` | Ranked annotations JSON | `annotate in.vcf` |
| `pgx` | Metabolizer phenotype | `pgx CYP2C19 '*2/*2' --drug clopidogrel` |
| `hw` | Hardy–Weinberg test | `hw 81 18 1` |
| `pedigree` | Mendelian + inheritance | `pedigree in.vcf --ped family.ped` |
| `init-db` | Analyze + persist | `init-db in.vcf --db v.db` |
| `query` | Query SQLite store | `query --db v.db --gene BRCA1` |
| `genes` | List gene models | `genes` |

Every VCF-taking command accepts `--demo` instead of a file, and
`--genes genes.json` to use a custom gene model.

## Filter expression DSL

Fields: `chrom pos qual af score gene consequence impact classification
type filter grantham aa_ref aa_alt`

Operators: `== != > < >= <=`, `in (a, b, c)`, `and`, `or`, `not`, parentheses.
String comparison is case-insensitive; missing values never match.

```
qual >= 30 and af < 0.01
impact == HIGH or classification == 'Likely pathogenic'
gene in (BRCA1, BRCA2, TP53) and not consequence == synonymous_variant
score > 0.7 and chrom == 17
```

## Typical workflow

1. **QC:** `stats sample.vcf` — check Ti/Tv (~2.0–2.1 exome, ~2.7 genome),
   PASS rate, per-sample call rate and het:hom ratio.
2. **Prioritize:** `analyze sample.vcf --filter "af < 0.01" --out report.md`
   and review the ranked table (Pathogenic → Benign, then score).
3. **Family:** add `--ped` checks for Mendelian errors and de-novo candidates.
4. **Persist:** `--db cohort.db` accumulates variants/annotations/runs for
   later `query` calls across samples.
5. **PGx:** run star-allele diplotypes through `pgx` for drug guidance.

## Interpreting output

- **Score** (0–1): heuristic suspiciousness; see `docs/acmg.md`.
- **Classification:** ACMG-style five-tier result with the criteria that
  produced it listed per variant. Always review criteria, not just the label.
- **AF:** population allele frequency (from your population DB, else INFO/AF).
