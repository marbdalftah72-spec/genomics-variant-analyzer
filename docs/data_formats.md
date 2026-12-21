# Data Formats

## VCF input

Standard VCF v4.x, tab-separated, plain or gzip (`.vcf.gz`):

- `##` meta lines are captured; `#CHROM` header defines samples.
- INFO values are coerced to int/float/list where possible; `INFO/AF` is
  used as population frequency when no population database entry exists.
- FORMAT/GT genotypes are read per sample (`0/1`, `1|1`, `./.`, haploid `1`).
- Multi-allelic ALT (`A>G,T`) is split into biallelic records with genotype
  remapping (other alt alleles become no-calls).
- Chromosomes: `1`–`22`, `X`, `Y`, `MT` (`chr` prefix accepted and stripped).

## Gene model JSON

```json
{"genes": [
  {"symbol": "BRCA1", "chrom": "17", "start": 41196312, "end": 41277500,
   "strand": "-", "transcript": "NM_007294",
   "exon_starts": [41196312, 41209000], "exon_ends": [41197819, 41209100],
   "cds_start": 41197700, "cds_end": 41276000}
]}
```

Coordinates are 1-based inclusive. Exons drive splice/intron calls;
`cds_start`/`cds_end` drive UTR vs coding calls. See `examples/genes.json`.
The built-in set (BRCA1, BRCA2, TP53, CFTR, HBB, EGFR, CYP2D6, CYP2C19) is
illustrative — load a full model for real work.

## CDS FASTA (optional, for HGVS)

Pass `cds_by_gene={"BRCA1": "ATGGCT..."}` to `VariantAnalyzer`, or load with
`annotation.load_cds_fasta(path)` (record name = gene symbol; length must be
a multiple of 3). With a CDS, coding SNVs get exact codon/amino-acid changes
and HGVS c./p.; without one they are called missense with a note.

## PED input

Whitespace-separated: `family individual father mother sex phenotype`
(sex 1=male 2=female; phenotype 1=unaffected 2=affected; `0` = unknown).
See `examples/family.ped`.

## Population rows

```python
pop.load_rows([{"chrom": "17", "pos": 41209050, "ref": "C", "alt": "T",
                "population": "global", "ac": 3, "an": 250000}])
```

## Outputs

- **JSON report:** title, timestamp, cohort summary, ranked variant rows.
- **Markdown / HTML:** human-readable ranked tables (HTML is escaped).
- **TSV:** one row per variant with annotation columns.
- **VCF:** re-emitted variants with samples/genotypes.
- **SQLite:** `variants`, `annotations`, `samples`, `runs` tables.
