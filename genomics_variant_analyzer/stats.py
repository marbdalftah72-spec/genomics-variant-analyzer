"""Cohort statistics: Ti/Tv, zygosity, burden, enrichment tests."""
from __future__ import annotations

import math
from collections import Counter

from .errors import ValidationError
from .models import VariantType, Zygosity


def transition_transversion_ratio(variants) -> dict:
    ti = sum(1 for v in variants if v.is_transition)
    tv = sum(1 for v in variants if v.is_transversion)
    return {"transitions": ti, "transversions": tv,
            "ratio": (ti / tv) if tv else None}


def variant_type_counts(variants) -> dict:
    counts = Counter(v.variant_type.value for v in variants)
    return {t.value: counts.get(t.value, 0) for t in VariantType}


def chromosome_counts(variants) -> dict:
    return dict(sorted(Counter(v.chrom for v in variants).items()))


def consequence_counts(annotations) -> dict:
    return dict(Counter(a.consequence.value for a in annotations).most_common())


def classification_counts(annotations) -> dict:
    return dict(Counter(a.classification.value for a in annotations).most_common())


def sample_stats(variants, samples) -> dict:
    """Per-sample het/hom counts and het:hom ratio."""
    result = {}
    for sample in samples:
        counts = Counter(v.zygosity(sample) for v in variants)
        het, hom = counts[Zygosity.HET], counts[Zygosity.HOM_ALT]
        result[sample] = {
            "het": het, "hom_alt": hom, "hom_ref": counts[Zygosity.HOM_REF],
            "no_call": counts[Zygosity.NO_CALL],
            "hemizygous": counts[Zygosity.HEMIZYGOUS],
            "het_hom_ratio": (het / hom) if hom else None,
            "call_rate": (1 - counts[Zygosity.NO_CALL] / len(variants)) if variants else 0.0,
        }
    return result


def qual_summary(variants) -> dict:
    quals = sorted(v.qual for v in variants if v.qual is not None)
    if not quals:
        return {"n": 0, "mean": None, "median": None, "min": None, "max": None}
    n = len(quals)
    median = quals[n // 2] if n % 2 else (quals[n // 2 - 1] + quals[n // 2]) / 2
    return {"n": n, "mean": sum(quals) / n, "median": median,
            "min": quals[0], "max": quals[-1]}


def af_spectrum(variants) -> dict:
    bins = {"singleton-ish (<0.001)": 0, "rare (0.001-0.01)": 0,
            "low (0.01-0.05)": 0, "common (>=0.05)": 0, "unknown": 0}
    for v in variants:
        af = v.allele_frequency()
        if af is None:
            bins["unknown"] += 1
        elif af < 0.001:
            bins["singleton-ish (<0.001)"] += 1
        elif af < 0.01:
            bins["rare (0.001-0.01)"] += 1
        elif af < 0.05:
            bins["low (0.01-0.05)"] += 1
        else:
            bins["common (>=0.05)"] += 1
    return bins


def gene_burden(annotations, variants=None) -> list[dict]:
    """Per-gene variant counts weighted by score."""
    burden: dict[str, dict] = {}
    for ann in annotations:
        gene = ann.gene or "(intergenic)"
        row = burden.setdefault(gene, {"gene": gene, "n_variants": 0,
                                       "score_sum": 0.0, "max_score": 0.0,
                                       "high_impact": 0})
        row["n_variants"] += 1
        row["score_sum"] += ann.score
        row["max_score"] = max(row["max_score"], ann.score)
        if ann.impact.value == "HIGH":
            row["high_impact"] += 1
    rows = sorted(burden.values(), key=lambda r: -r["score_sum"])
    for row in rows:
        row["score_sum"] = round(row["score_sum"], 4)
        row["mean_score"] = round(row["score_sum"] / row["n_variants"], 4)
    return rows


def fisher_exact(a: int, b: int, c: int, d: int) -> dict:
    """Two-sided Fisher exact test on [[a,b],[c,d]] via hypergeometric sums."""
    if min(a, b, c, d) < 0:
        raise ValidationError("counts must be >= 0")
    n = a + b + c + d
    row1, col1 = a + b, a + c

    def prob(x: int) -> float:
        # P(X=x) for hypergeometric: choose col1 from row1 etc.
        return (math.comb(row1, x) * math.comb(n - row1, col1 - x)) / math.comb(n, col1)

    lo = max(0, col1 - (n - row1))
    hi = min(row1, col1)
    p_obs = prob(a)
    p_value = sum(prob(x) for x in range(lo, hi + 1) if prob(x) <= p_obs * (1 + 1e-9))
    odds = (a * d) / (b * c) if b * c else (float("inf") if a * d else 1.0)
    return {"table": [[a, b], [c, d]], "odds_ratio": odds,
            "p_value": min(1.0, p_value)}


def chi_square_2x2(a: int, b: int, c: int, d: int) -> dict:
    n = a + b + c + d
    if n == 0:
        raise ValidationError("empty table")
    denom = (a + b) * (c + d) * (a + c) * (b + d)
    if denom == 0:
        raise ValidationError("degenerate table")
    chi2 = n * (a * d - b * c) ** 2 / denom
    return {"chi2": chi2, "p_value": math.erfc(math.sqrt(chi2 / 2))}


def case_control_enrichment(case_carriers: int, case_total: int,
                            control_carriers: int, control_total: int) -> dict:
    if not (0 <= case_carriers <= case_total and 0 <= control_carriers <= control_total):
        raise ValidationError("carrier counts outside totals")
    result = fisher_exact(case_carriers, case_total - case_carriers,
                          control_carriers, control_total - control_carriers)
    result["case_rate"] = case_carriers / case_total if case_total else 0.0
    result["control_rate"] = control_carriers / control_total if control_total else 0.0
    return result


def cohort_summary(variants, annotations=None, samples=None) -> dict:
    summary = {
        "n_variants": len(variants),
        "types": variant_type_counts(variants),
        "chromosomes": chromosome_counts(variants),
        "ti_tv": transition_transversion_ratio(variants),
        "qual": qual_summary(variants),
        "af_spectrum": af_spectrum(variants),
        "pass_rate": (sum(1 for v in variants if v.filter_status in ("PASS", "."))
                      / len(variants)) if variants else 0.0,
    }
    if annotations:
        summary["consequences"] = consequence_counts(annotations)
        summary["classifications"] = classification_counts(annotations)
        summary["gene_burden"] = gene_burden(annotations)
    if samples:
        summary["samples"] = sample_stats(variants, samples)
    return summary
