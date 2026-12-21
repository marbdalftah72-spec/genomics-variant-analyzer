"""Pathogenicity scoring and ACMG/AMP-style classification.

The composite score is a transparent heuristic ensemble (consequence,
Grantham distance, conservation, population frequency, quality). The
ACMG module implements the combining rules of Richards et al. 2015 in
simplified form: criteria are supplied/detected, then combined.
"""
from __future__ import annotations

import math

from .errors import ValidationError
from .models import Annotation, Classification, Consequence, Impact, Variant
from .utils import clamp
from .validation import validate_weights

CONSEQUENCE_WEIGHT = {
    Consequence.NONSENSE: 1.0, Consequence.FRAMESHIFT: 0.98,
    Consequence.SPLICE_DONOR: 0.95, Consequence.SPLICE_ACCEPTOR: 0.95,
    Consequence.START_LOST: 0.9, Consequence.STOP_LOST: 0.75,
    Consequence.MISSENSE: 0.55, Consequence.INFRAME_INS: 0.5,
    Consequence.INFRAME_DEL: 0.5, Consequence.SYNONYMOUS: 0.08,
    Consequence.UTR5: 0.2, Consequence.UTR3: 0.12,
    Consequence.INTRON: 0.05, Consequence.INTERGENIC: 0.02,
    Consequence.UNKNOWN: 0.3,
}

DEFAULT_WEIGHTS = {"consequence": 0.4, "grantham": 0.15, "conservation": 0.15,
                   "frequency": 0.2, "quality": 0.1}


def frequency_score(af: float | None) -> float:
    """Rare = suspicious; common = benign evidence. Log-scaled."""
    if af is None:
        return 0.6  # absent from population databases: mildly suspicious
    if af >= 0.05:
        return 0.0
    if af <= 0:
        return 0.7
    # af 1e-5 -> 1.0, 1e-3 -> 0.5, 1e-2 -> 0.25
    return clamp((-math.log10(af) - 1.0) / 4.0)


def quality_score(qual: float | None) -> float:
    if qual is None:
        return 0.5
    return clamp(qual / 60.0)


def grantham_score(grantham: int | None, consequence: Consequence) -> float:
    if grantham is not None:
        return clamp(grantham / 215.0)
    return CONSEQUENCE_WEIGHT.get(consequence, 0.3)


def score_annotation(ann: Annotation, variant: Variant, weights: dict | None = None) -> float:
    w = validate_weights(weights or DEFAULT_WEIGHTS)
    parts = {
        "consequence": CONSEQUENCE_WEIGHT.get(ann.consequence, 0.3),
        "grantham": grantham_score(ann.grantham, ann.consequence),
        "conservation": ann.conservation if ann.conservation is not None else 0.5,
        "frequency": frequency_score(ann.population_af),
        "quality": quality_score(variant.qual),
    }
    ann.score = clamp(sum(w.get(k, 0.0) * v for k, v in parts.items()))
    return ann.score


def score_all(annotations, variants, weights: dict | None = None) -> list:
    by_key = {v.key: v for v in variants}
    for ann in annotations:
        v = by_key.get(ann.variant_key)
        if v is not None:
            score_annotation(ann, v, weights)
    return annotations


# --- ACMG criteria -------------------------------------------------------
# Strength buckets. PVS = very strong pathogenic, PS strong, PM moderate,
# PP supporting; BA stand-alone benign, BS strong benign, BP supporting.
CRITERION_STRENGTH = {}
for _c in ["PVS1"]:
    CRITERION_STRENGTH[_c] = "PVS"
for _c in ["PS1", "PS2", "PS3", "PS4"]:
    CRITERION_STRENGTH[_c] = "PS"
for _c in ["PM1", "PM2", "PM3", "PM4", "PM5", "PM6"]:
    CRITERION_STRENGTH[_c] = "PM"
for _c in ["PP1", "PP2", "PP3", "PP4", "PP5"]:
    CRITERION_STRENGTH[_c] = "PP"
CRITERION_STRENGTH["BA1"] = "BA"
for _c in ["BS1", "BS2", "BS3", "BS4"]:
    CRITERION_STRENGTH[_c] = "BS"
for _c in ["BP1", "BP2", "BP3", "BP4", "BP5", "BP6", "BP7"]:
    CRITERION_STRENGTH[_c] = "BP"


def detect_criteria(ann: Annotation, variant: Variant,
                    de_novo: bool = False, in_trans: bool = False) -> list[str]:
    """Auto-detect criteria that follow from the annotation itself."""
    criteria: list[str] = []
    af = ann.population_af
    if af is not None and af > 0.05:
        criteria.append("BA1")
    elif af is not None and af > 0.01:
        criteria.append("BS1")
    if ann.impact is Impact.HIGH and ann.gene:
        criteria.append("PVS1")
    if af is None or (af is not None and af < 0.0001):
        if "BA1" not in criteria:
            criteria.append("PM2")
    if ann.consequence in (Consequence.INFRAME_INS, Consequence.INFRAME_DEL):
        criteria.append("PM4")
    if de_novo:
        criteria.append("PS2")
    if in_trans:
        criteria.append("PM3")
    if ann.score >= 0.8:
        criteria.append("PP3")
    elif ann.score <= 0.15 and ann.consequence is Consequence.SYNONYMOUS:
        criteria.append("BP7")
    if ann.consequence is Consequence.MISSENSE and ann.grantham is not None and ann.grantham >= 150:
        criteria.append("PP2")
    return criteria


def combine_criteria(criteria) -> Classification:
    """Richards et al. 2015 combining rules (simplified, deterministic)."""
    counts = {"PVS": 0, "PS": 0, "PM": 0, "PP": 0, "BA": 0, "BS": 0, "BP": 0}
    for c in criteria:
        strength = CRITERION_STRENGTH.get(c.upper())
        if strength is None:
            raise ValidationError(f"unknown ACMG criterion: {c!r}")
        counts[strength] += 1
    if counts["BA"] >= 1:
        return Classification.BENIGN
    pathogenic_points = (counts["PVS"] * 8 + counts["PS"] * 4
                         + counts["PM"] * 2 + counts["PP"] * 1)
    benign_points = counts["BS"] * 4 + counts["BP"] * 1
    # Classic rules first.
    pvs, ps, pm, pp = counts["PVS"], counts["PS"], counts["PM"], counts["PP"]
    if (pvs >= 1 and (ps >= 1 or pm >= 2 or (pm >= 1 and pp >= 1) or pp >= 2)) or ps >= 2:
        result = Classification.PATHOGENIC
    elif ((pvs >= 1 and pm >= 1) or (ps >= 1 and 1 <= pm <= 2)
          or (ps >= 1 and pp >= 2) or pm >= 3 or (pm >= 2 and pp >= 2)
          or (pm >= 1 and pp >= 4)):
        result = Classification.LIKELY_PATHOGENIC
    elif counts["BS"] >= 1 and counts["BP"] >= 1 or counts["BP"] >= 2:
        result = Classification.LIKELY_BENIGN
    elif counts["BS"] >= 2:
        result = Classification.BENIGN
    else:
        result = Classification.VUS
    # Conflicting strong evidence on both sides -> VUS.
    if pathogenic_points >= 6 and benign_points >= 4:
        return Classification.VUS
    if result is Classification.VUS and benign_points >= 2 and pathogenic_points == 0:
        return Classification.LIKELY_BENIGN
    return result


def classify(ann: Annotation, variant: Variant, extra_criteria=None, **flags) -> Classification:
    criteria = detect_criteria(ann, variant, **flags)
    for c in extra_criteria or []:
        if c.upper() not in criteria:
            criteria.append(c.upper())
    ann.acmg_criteria = criteria
    ann.classification = combine_criteria(criteria)
    return ann.classification


def classify_all(annotations, variants) -> list:
    by_key = {v.key: v for v in variants}
    for ann in annotations:
        v = by_key.get(ann.variant_key)
        if v is not None:
            classify(ann, v)
    return annotations


def rank_variants(annotations) -> list:
    """Most suspicious first: classification tier, then score."""
    tier = {Classification.PATHOGENIC: 0, Classification.LIKELY_PATHOGENIC: 1,
            Classification.VUS: 2, Classification.LIKELY_BENIGN: 3,
            Classification.BENIGN: 4}
    return sorted(annotations, key=lambda a: (tier[a.classification], -a.score))
