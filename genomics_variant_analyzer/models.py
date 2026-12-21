"""Core domain models: variants, genes, samples, annotations.

Models are frozen dataclasses where practical; mutation happens by
constructing a replacement, which keeps pipeline stages honest.
"""
from __future__ import annotations

import hashlib
from dataclasses import dataclass, field, replace
from enum import Enum


class VariantType(str, Enum):
    SNV = "SNV"
    INSERTION = "INS"
    DELETION = "DEL"
    MNV = "MNV"
    INDEL = "INDEL"


class Consequence(str, Enum):
    SYNONYMOUS = "synonymous_variant"
    MISSENSE = "missense_variant"
    NONSENSE = "stop_gained"
    STOP_LOST = "stop_lost"
    START_LOST = "start_lost"
    FRAMESHIFT = "frameshift_variant"
    INFRAME_INS = "inframe_insertion"
    INFRAME_DEL = "inframe_deletion"
    SPLICE_DONOR = "splice_donor_variant"
    SPLICE_ACCEPTOR = "splice_acceptor_variant"
    INTRON = "intron_variant"
    UTR5 = "5_prime_UTR_variant"
    UTR3 = "3_prime_UTR_variant"
    INTERGENIC = "intergenic_variant"
    UNKNOWN = "unknown"


class Impact(str, Enum):
    HIGH = "HIGH"
    MODERATE = "MODERATE"
    LOW = "LOW"
    MODIFIER = "MODIFIER"


IMPACT_BY_CONSEQUENCE: dict[Consequence, Impact] = {
    Consequence.NONSENSE: Impact.HIGH,
    Consequence.FRAMESHIFT: Impact.HIGH,
    Consequence.SPLICE_DONOR: Impact.HIGH,
    Consequence.SPLICE_ACCEPTOR: Impact.HIGH,
    Consequence.START_LOST: Impact.HIGH,
    Consequence.STOP_LOST: Impact.HIGH,
    Consequence.MISSENSE: Impact.MODERATE,
    Consequence.INFRAME_INS: Impact.MODERATE,
    Consequence.INFRAME_DEL: Impact.MODERATE,
    Consequence.SYNONYMOUS: Impact.LOW,
    Consequence.UTR5: Impact.MODIFIER,
    Consequence.UTR3: Impact.MODIFIER,
    Consequence.INTRON: Impact.MODIFIER,
    Consequence.INTERGENIC: Impact.MODIFIER,
    Consequence.UNKNOWN: Impact.MODIFIER,
}


class Zygosity(str, Enum):
    HOM_REF = "hom_ref"
    HET = "het"
    HOM_ALT = "hom_alt"
    HEMIZYGOUS = "hemizygous"
    NO_CALL = "no_call"


class Classification(str, Enum):
    PATHOGENIC = "Pathogenic"
    LIKELY_PATHOGENIC = "Likely pathogenic"
    VUS = "Uncertain significance"
    LIKELY_BENIGN = "Likely benign"
    BENIGN = "Benign"


@dataclass(frozen=True)
class Variant:
    """One alternate allele at one genomic position (1-based)."""

    chrom: str
    pos: int
    ref: str
    alt: str
    vid: str = "."
    qual: float | None = None
    filter_status: str = "PASS"
    info: dict = field(default_factory=dict)
    genotypes: dict = field(default_factory=dict)  # sample -> "0/1"

    @property
    def end(self) -> int:
        return self.pos + len(self.ref) - 1

    @property
    def variant_type(self) -> VariantType:
        if len(self.ref) == 1 and len(self.alt) == 1:
            return VariantType.SNV
        if len(self.ref) == len(self.alt):
            return VariantType.MNV
        if len(self.alt) > len(self.ref) and self.alt.startswith(self.ref):
            return VariantType.INSERTION
        if len(self.ref) > len(self.alt) and self.ref.startswith(self.alt):
            return VariantType.DELETION
        return VariantType.INDEL

    @property
    def is_transition(self) -> bool:
        return {self.ref, self.alt} in ({"A", "G"}, {"C", "T"})

    @property
    def is_transversion(self) -> bool:
        return self.variant_type is VariantType.SNV and not self.is_transition

    @property
    def key(self) -> str:
        return f"{self.chrom}:{self.pos}:{self.ref}>{self.alt}"

    @property
    def digest(self) -> str:
        return hashlib.sha256(self.key.encode()).hexdigest()[:16]

    def zygosity(self, sample: str) -> Zygosity:
        gt = self.genotypes.get(sample)
        if gt is None:
            return Zygosity.NO_CALL
        alleles = gt.replace("|", "/").split("/")
        if any(a == "." for a in alleles):
            return Zygosity.NO_CALL
        if len(alleles) == 1:
            return Zygosity.HEMIZYGOUS if alleles[0] != "0" else Zygosity.HOM_REF
        alt_count = sum(1 for a in alleles if a != "0")
        if alt_count == 0:
            return Zygosity.HOM_REF
        if alt_count == len(alleles):
            return Zygosity.HOM_ALT
        return Zygosity.HET

    def alt_allele_count(self) -> int:
        total = 0
        for gt in self.genotypes.values():
            for a in gt.replace("|", "/").split("/"):
                if a not in (".", "0"):
                    total += 1
        return total

    def allele_number(self) -> int:
        total = 0
        for gt in self.genotypes.values():
            total += sum(1 for a in gt.replace("|", "/").split("/") if a != ".")
        return total

    def allele_frequency(self) -> float | None:
        an = self.allele_number()
        if an == 0:
            # Fall back to INFO/AF when no genotypes are present.
            af = self.info.get("AF")
            return float(af) if af is not None else None
        return self.alt_allele_count() / an

    def with_info(self, **extra) -> "Variant":
        merged = dict(self.info)
        merged.update(extra)
        return replace(self, info=merged)

    def to_dict(self) -> dict:
        return {
            "chrom": self.chrom, "pos": self.pos, "end": self.end,
            "ref": self.ref, "alt": self.alt, "id": self.vid,
            "qual": self.qual, "filter": self.filter_status,
            "type": self.variant_type.value, "key": self.key,
            "info": dict(self.info), "genotypes": dict(self.genotypes),
            "allele_frequency": self.allele_frequency(),
        }

    @classmethod
    def from_dict(cls, data: dict) -> "Variant":
        return cls(
            chrom=str(data["chrom"]), pos=int(data["pos"]),
            ref=str(data["ref"]).upper(), alt=str(data["alt"]).upper(),
            vid=str(data.get("id", ".")), qual=data.get("qual"),
            filter_status=str(data.get("filter", "PASS")),
            info=dict(data.get("info", {})), genotypes=dict(data.get("genotypes", {})),
        )


@dataclass(frozen=True)
class Gene:
    symbol: str
    chrom: str
    start: int
    end: int
    strand: str = "+"
    transcript: str = ""
    exon_starts: tuple = ()
    exon_ends: tuple = ()
    cds_start: int | None = None
    cds_end: int | None = None

    def contains(self, pos: int) -> bool:
        return self.start <= pos <= self.end

    def in_exon(self, pos: int) -> bool:
        if not self.exon_starts:
            return self.contains(pos)
        return any(s <= pos <= e for s, e in zip(self.exon_starts, self.exon_ends))

    def in_cds(self, pos: int) -> bool:
        if self.cds_start is None or self.cds_end is None:
            return self.in_exon(pos)
        return self.cds_start <= pos <= self.cds_end

    def splice_distance(self, pos: int) -> int | None:
        """Distance to nearest exon boundary, or None without exons."""
        if not self.exon_starts:
            return None
        bounds = list(self.exon_starts) + list(self.exon_ends)
        return min(abs(pos - b) for b in bounds)

    def to_dict(self) -> dict:
        return {"symbol": self.symbol, "chrom": self.chrom, "start": self.start,
                "end": self.end, "strand": self.strand, "transcript": self.transcript,
                "exon_starts": list(self.exon_starts), "exon_ends": list(self.exon_ends),
                "cds_start": self.cds_start, "cds_end": self.cds_end}

    @classmethod
    def from_dict(cls, d: dict) -> "Gene":
        return cls(symbol=d["symbol"], chrom=str(d["chrom"]), start=int(d["start"]),
                   end=int(d["end"]), strand=d.get("strand", "+"),
                   transcript=d.get("transcript", ""),
                   exon_starts=tuple(d.get("exon_starts", ())),
                   exon_ends=tuple(d.get("exon_ends", ())),
                   cds_start=d.get("cds_start"), cds_end=d.get("cds_end"))


@dataclass(frozen=True)
class Sample:
    name: str
    sex: str = "unknown"  # male | female | unknown
    affected: bool | None = None
    family_id: str = ""
    father: str = "0"
    mother: str = "0"

    def to_dict(self) -> dict:
        return {"name": self.name, "sex": self.sex, "affected": self.affected,
                "family_id": self.family_id, "father": self.father, "mother": self.mother}


@dataclass
class Annotation:
    variant_key: str
    gene: str = ""
    consequence: Consequence = Consequence.UNKNOWN
    hgvs_c: str = ""
    hgvs_p: str = ""
    codon_ref: str = ""
    codon_alt: str = ""
    aa_ref: str = ""
    aa_alt: str = ""
    population_af: float | None = None
    conservation: float | None = None
    grantham: int | None = None
    score: float = 0.0
    classification: Classification = Classification.VUS
    acmg_criteria: list = field(default_factory=list)
    notes: list = field(default_factory=list)

    @property
    def impact(self) -> Impact:
        return IMPACT_BY_CONSEQUENCE[self.consequence]

    def to_dict(self) -> dict:
        return {"variant_key": self.variant_key, "gene": self.gene,
                "consequence": self.consequence.value, "impact": self.impact.value,
                "hgvs_c": self.hgvs_c, "hgvs_p": self.hgvs_p,
                "codon_ref": self.codon_ref, "codon_alt": self.codon_alt,
                "aa_ref": self.aa_ref, "aa_alt": self.aa_alt,
                "population_af": self.population_af, "conservation": self.conservation,
                "grantham": self.grantham, "score": round(self.score, 4),
                "classification": self.classification.value,
                "acmg_criteria": list(self.acmg_criteria), "notes": list(self.notes)}
