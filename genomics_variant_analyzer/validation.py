"""Input validation for variants, genotypes, genes, and configuration."""
from __future__ import annotations

import re

from .errors import ConfigurationError, ValidationError
from .models import Gene, Variant
from .utils import normalize_chrom

VALID_CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}
_ALLELE_RE = re.compile(r"^[ACGTN]+$")
_GT_RE = re.compile(r"^(\.|\d+)([/|](\.|\d+))*$")


def validate_chrom(chrom: str, allow_contigs: bool = False) -> str:
    c = normalize_chrom(chrom)
    if c in VALID_CHROMS:
        return c
    if allow_contigs and re.fullmatch(r"[A-Za-z0-9_.\-]+", c):
        return c
    raise ValidationError(f"invalid chromosome: {chrom!r}")


def validate_allele(allele: str, field: str = "allele") -> str:
    a = str(allele).strip().upper()
    if not a or not _ALLELE_RE.match(a):
        raise ValidationError(f"invalid {field} allele: {allele!r} (expected A/C/G/T/N)")
    return a


def validate_genotype(gt: str, n_alts: int = 1) -> str:
    if not _GT_RE.match(gt):
        raise ValidationError(f"invalid genotype: {gt!r}")
    for part in re.split(r"[/|]", gt):
        if part != "." and int(part) > n_alts:
            raise ValidationError(f"genotype {gt!r} references allele {part} but only {n_alts} alt(s)")
    return gt


def validate_variant(v: Variant, allow_contigs: bool = False) -> Variant:
    """Return a normalized copy or raise ValidationError."""
    chrom = validate_chrom(v.chrom, allow_contigs)
    if not isinstance(v.pos, int) or v.pos < 1:
        raise ValidationError(f"position must be a positive integer, got {v.pos!r}")
    ref = validate_allele(v.ref, "REF")
    alt = validate_allele(v.alt, "ALT")
    if ref == alt:
        raise ValidationError(f"REF and ALT are identical at {chrom}:{v.pos}")
    if v.qual is not None and v.qual < 0:
        raise ValidationError(f"QUAL must be >= 0, got {v.qual}")
    for sample, gt in v.genotypes.items():
        validate_genotype(gt)
    af = v.info.get("AF")
    if af is not None and not (0.0 <= float(af) <= 1.0):
        raise ValidationError(f"INFO/AF out of [0,1]: {af}")
    from dataclasses import replace
    return replace(v, chrom=chrom, ref=ref, alt=alt)


def validate_gene(g: Gene) -> Gene:
    validate_chrom(g.chrom, allow_contigs=True)
    if not g.symbol.strip():
        raise ValidationError("gene symbol must not be empty")
    if g.start < 1 or g.end < g.start:
        raise ValidationError(f"gene {g.symbol}: invalid span {g.start}-{g.end}")
    if g.strand not in ("+", "-"):
        raise ValidationError(f"gene {g.symbol}: strand must be + or -")
    if len(g.exon_starts) != len(g.exon_ends):
        raise ValidationError(f"gene {g.symbol}: exon starts/ends length mismatch")
    for s, e in zip(g.exon_starts, g.exon_ends):
        if s > e or s < g.start or e > g.end:
            raise ValidationError(f"gene {g.symbol}: exon {s}-{e} outside gene span")
    if (g.cds_start is None) != (g.cds_end is None):
        raise ValidationError(f"gene {g.symbol}: CDS start/end must both be set")
    if g.cds_start is not None and not (g.start <= g.cds_start <= g.cds_end <= g.end):
        raise ValidationError(f"gene {g.symbol}: CDS outside gene span")
    return g


def validate_thresholds(**thresholds: float) -> dict:
    for name, value in thresholds.items():
        if not isinstance(value, (int, float)) or not (0.0 <= float(value) <= 1.0):
            raise ConfigurationError(f"threshold {name} must be in [0,1], got {value!r}")
    return {k: float(v) for k, v in thresholds.items()}


def validate_weights(weights: dict) -> dict:
    if not weights:
        raise ConfigurationError("weights must not be empty")
    for k, v in weights.items():
        if v < 0:
            raise ConfigurationError(f"weight {k} must be >= 0")
    total = sum(weights.values())
    if total <= 0:
        raise ConfigurationError("weights must sum to > 0")
    return {k: v / total for k, v in weights.items()}


def collect_errors(variants, allow_contigs: bool = False) -> list[dict]:
    """Validate many variants, returning per-variant error records."""
    errors = []
    for i, v in enumerate(variants):
        try:
            validate_variant(v, allow_contigs)
        except ValidationError as exc:
            errors.append({"index": i, "key": getattr(v, "key", "?"), "error": str(exc)})
    return errors
