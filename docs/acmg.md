# Scoring & ACMG-Style Classification

## Composite score (0–1)

A transparent weighted ensemble; every component is in [0, 1]:

| Component | Weight | Source |
|---|---|---|
| Consequence | 0.40 | stop/frameshift/splice ≈ 1.0 … intergenic ≈ 0.02 |
| Population frequency | 0.20 | log-scaled: AF 1e-5 → 1.0, 1e-3 → 0.5, ≥0.05 → 0; absent → 0.6 |
| Grantham distance | 0.15 | amino-acid physicochemical distance / 215 (missense) |
| Conservation | 0.15 | caller-supplied `annotation.conservation`, else neutral 0.5 |
| Quality | 0.10 | QUAL / 60, capped |

Weights are configurable (`score_annotation(..., weights={...})`) and are
validated + normalized. The score ranks variants; it is **not** a
probability of pathogenicity.

## Auto-detected ACMG criteria

| Criterion | Trigger in this tool |
|---|---|
| BA1 | population AF > 5% |
| BS1 | population AF > 1% |
| PVS1 | HIGH-impact consequence in a gene (null variant) |
| PM2 | absent from population data or AF < 0.01% |
| PM4 | in-frame insertion/deletion |
| PM3 | `in_trans=True` flag (recessive, in trans with pathogenic) |
| PS2 | `de_novo=True` flag |
| PP2 | missense with Grantham ≥ 150 |
| PP3 | composite score ≥ 0.8 (computational evidence) |
| BP7 | synonymous with score ≤ 0.15 |

Additional evidence (functional studies PS3, segregation PP1, etc.) can be
added via `classify(ann, variant, extra_criteria=[...])`.

## Combining rules

Implemented after Richards et al. (2015), simplified and deterministic:

- **Pathogenic:** PVS1 + (PS, or ≥2 PM, or PM+PP, or ≥2 PP); or ≥2 PS.
- **Likely pathogenic:** PVS1+PM; PS + 1–2 PM; PS + ≥2 PP; ≥3 PM;
  2 PM + ≥2 PP; PM + ≥4 PP.
- **Benign:** BA1 alone; or ≥2 BS.
- **Likely benign:** BS + BP; or ≥2 BP.
- **VUS:** everything else, including conflicting strong evidence on both
  sides (pathogenic points ≥ 6 with benign points ≥ 4).

## Limitations

- PVS1 is applied without the full ClinGen decision tree (no NMD/exon
  position refinement).
- No disease-specific frequency thresholds (BA1/BS1 use generic cutoffs).
- PP3 uses the internal ensemble rather than calibrated predictors
  (REVEL/CADD/SpliceAI).
- Treat output as prioritization support, never a standalone clinical call.
