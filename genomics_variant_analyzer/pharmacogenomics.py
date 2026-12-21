"""Pharmacogenomics: star-allele diplotypes -> metabolizer phenotypes.

Activity-score model in the CPIC style for CYP2D6, CYP2C19, CYP2C9,
TPMT and DPYD, with illustrative drug guidance. Educational only;
clinical decisions need current CPIC/DPWG guidelines.
"""
from __future__ import annotations

from .errors import ValidationError

# allele -> activity value (1.0 = normal function)
STAR_ALLELES: dict[str, dict[str, float]] = {
    "CYP2D6": {"*1": 1.0, "*2": 1.0, "*4": 0.0, "*5": 0.0, "*6": 0.0,
               "*9": 0.5, "*10": 0.25, "*17": 0.5, "*29": 0.5, "*41": 0.5,
               "*1xN": 2.0, "*2xN": 2.0},
    "CYP2C19": {"*1": 1.0, "*2": 0.0, "*3": 0.0, "*17": 1.5},
    "CYP2C9": {"*1": 1.0, "*2": 0.5, "*3": 0.0, "*5": 0.5, "*6": 0.0},
    "TPMT": {"*1": 1.0, "*2": 0.0, "*3A": 0.0, "*3C": 0.0, "*4": 0.0},
    "DPYD": {"*1": 1.0, "*2A": 0.0, "c.2846A>T": 0.5, "c.1679T>G": 0.0,
             "c.1236G>A": 0.5},
    "VKORC1": {"G": 1.0, "A": 0.5},
}

DRUG_GUIDANCE: dict[str, dict[str, str]] = {
    "CYP2D6": {
        "codeine": "Poor metabolizers get little analgesia; ultrarapid risk toxicity.",
        "tramadol": "Similar CYP2D6 dependence to codeine.",
        "tamoxifen": "Reduced endoxifen formation in poor metabolizers.",
    },
    "CYP2C19": {
        "clopidogrel": "Poor/intermediate metabolizers: consider alternative antiplatelet.",
        "voriconazole": "Ultrarapid: subtherapeutic levels; poor: toxicity risk.",
        "omeprazole": "Poor metabolizers have higher exposure.",
    },
    "CYP2C9": {
        "warfarin": "Reduced-function alleles lower dose requirement (with VKORC1).",
        "phenytoin": "Reduced clearance; consider lower starting dose.",
    },
    "TPMT": {
        "azathioprine": "Poor metabolizers: drastic dose reduction or avoid thiopurines.",
        "mercaptopurine": "Same thiopurine guidance as azathioprine.",
    },
    "DPYD": {
        "fluorouracil": "DPD deficiency: severe toxicity risk; dose-reduce or avoid.",
        "capecitabine": "Same fluoropyrimidine guidance as fluorouracil.",
    },
}


def parse_diplotype(diplotype: str) -> tuple[str, str]:
    parts = diplotype.replace(" ", "").split("/")
    if len(parts) != 2 or not all(parts):
        raise ValidationError(f"diplotype must look like *1/*4, got {diplotype!r}")
    return parts[0], parts[1]


def activity_score(gene: str, diplotype: str) -> float:
    gene = gene.upper()
    if gene not in STAR_ALLELES:
        raise ValidationError(f"unsupported PGx gene: {gene} (have {sorted(STAR_ALLELES)})")
    a, b = parse_diplotype(diplotype)
    table = STAR_ALLELES[gene]
    for allele in (a, b):
        if allele not in table:
            raise ValidationError(f"unknown {gene} allele {allele!r}; known: {sorted(table)}")
    return table[a] + table[b]


def phenotype(gene: str, diplotype: str) -> dict:
    gene = gene.upper()
    score = activity_score(gene, diplotype)
    if gene == "CYP2D6":
        label = ("ultrarapid metabolizer" if score > 2.25 else
                 "normal metabolizer" if score >= 1.25 else
                 "intermediate metabolizer" if score >= 0.25 else
                 "poor metabolizer")
    elif gene == "CYP2C19":
        label = ("ultrarapid metabolizer" if score >= 2.5 else
                 "rapid metabolizer" if score > 2.0 else
                 "normal metabolizer" if score >= 2.0 else
                 "intermediate metabolizer" if score >= 1.0 else
                 "poor metabolizer")
    elif gene in ("TPMT", "DPYD"):
        label = ("normal metabolizer" if score >= 2.0 else
                 "intermediate metabolizer" if score >= 1.0 else
                 "poor metabolizer")
    else:  # CYP2C9, VKORC1
        label = ("normal metabolizer" if score >= 2.0 else
                 "intermediate metabolizer" if score >= 1.0 else
                 "poor metabolizer")
    return {"gene": gene, "diplotype": diplotype, "activity_score": score,
            "phenotype": label}


def drug_guidance(gene: str, diplotype: str, drug: str | None = None) -> dict:
    result = phenotype(gene, diplotype)
    guidance = DRUG_GUIDANCE.get(result["gene"], {})
    if drug:
        key = drug.lower()
        if key not in guidance:
            raise ValidationError(f"no {result['gene']} guidance for {drug!r}; have {sorted(guidance)}")
        result["drug"] = key
        result["guidance"] = guidance[key]
    else:
        result["guidance"] = dict(guidance)
    result["disclaimer"] = "Educational summary only; consult current CPIC/DPWG guidelines."
    return result


def pgx_panel(diplotypes: dict[str, str]) -> list[dict]:
    return [drug_guidance(gene, dip) for gene, dip in sorted(diplotypes.items())]


def supported_genes() -> list[str]:
    return sorted(STAR_ALLELES)
