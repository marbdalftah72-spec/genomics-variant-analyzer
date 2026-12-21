"""Functional annotation: gene overlap, consequence, HGVS-like notation.

Consequence calling works from a gene model plus, when available, the
coding sequence, so codon-level effects (synonymous / missense /
nonsense) are derived from the actual bases rather than guessed.
"""
from __future__ import annotations

import bisect
import json
from pathlib import Path

from .errors import ValidationError
from .models import Annotation, Consequence, Gene, Variant
from .utils import AA_NAMES, codon_to_aa, grantham_distance, normalize_chrom
from .validation import validate_gene


class GeneIndex:
    """Interval index over gene models, grouped by chromosome."""

    def __init__(self, genes) -> None:
        self.genes = [validate_gene(g) for g in genes]
        self._by_chrom: dict[str, list[Gene]] = {}
        for g in self.genes:
            self._by_chrom.setdefault(normalize_chrom(g.chrom), []).append(g)
        self._starts: dict[str, list[int]] = {}
        for chrom, gs in self._by_chrom.items():
            gs.sort(key=lambda g: g.start)
            self._starts[chrom] = [g.start for g in gs]

    @classmethod
    def from_json(cls, source) -> "GeneIndex":
        if isinstance(source, (str, Path)) and Path(str(source)).exists():
            data = json.loads(Path(str(source)).read_text())
        elif isinstance(source, str):
            data = json.loads(source)
        else:
            data = source
        rows = data["genes"] if isinstance(data, dict) else data
        return cls(Gene.from_dict(r) for r in rows)

    def overlapping(self, chrom: str, pos: int, end: int | None = None) -> list[Gene]:
        end = end or pos
        gs = self._by_chrom.get(normalize_chrom(chrom), [])
        idx = bisect.bisect_right(self._starts.get(normalize_chrom(chrom), []), end)
        return [g for g in gs[:idx] if g.end >= pos]

    def nearest(self, chrom: str, pos: int) -> tuple[Gene, int] | None:
        gs = self._by_chrom.get(normalize_chrom(chrom), [])
        if not gs:
            return None
        best = min(gs, key=lambda g: 0 if g.contains(pos) else min(abs(pos - g.start), abs(pos - g.end)))
        dist = 0 if best.contains(pos) else min(abs(pos - best.start), abs(pos - best.end))
        return best, dist

    def by_symbol(self, symbol: str) -> Gene | None:
        for g in self.genes:
            if g.symbol.upper() == symbol.upper():
                return g
        return None

    def __len__(self) -> int:
        return len(self.genes)


# A small built-in illustrative gene set (GRCh37-like coordinates) so the
# CLI demo and tests work with no external data. Real analyses should
# load a full gene model with GeneIndex.from_json.
BUILTIN_GENES = [
    Gene("BRCA1", "17", 41196312, 41277500, "-", "NM_007294",
         (41196312, 41209000, 41215000, 41243000), (41197819, 41209100, 41215800, 41277500),
         41197700, 41276000),
    Gene("BRCA2", "13", 32889617, 32973805, "+", "NM_000059",
         (32889617, 32900000, 32910000), (32890500, 32901000, 32973805),
         32890500, 32973000),
    Gene("TP53", "17", 7512444, 7531643, "-", "NM_000546",
         (7512444, 7517000, 7520000, 7530000), (7513000, 7518000, 7521000, 7531643),
         7513000, 7531000),
    Gene("CFTR", "7", 117120016, 117308718, "+", "NM_000492",
         (117120016, 117150000, 117200000), (117121000, 117151000, 117308718),
         117121000, 117300000),
    Gene("HBB", "11", 5246694, 5248301, "-", "NM_000518",
         (5246694, 5247800, 5248200), (5247000, 5247900, 5248301),
         5246800, 5248200),
    Gene("EGFR", "7", 55086714, 55279321, "+", "NM_005228",
         (55086714, 55100000, 55200000), (55088000, 55101000, 55279321),
         55088000, 55278000),
    Gene("CYP2D6", "22", 42522501, 42526883, "-", "NM_000106",
         (42522501, 42524000), (42523500, 42526883), 42523000, 42526000),
    Gene("CYP2C19", "10", 96522463, 96612671, "+", "NM_000769",
         (96522463, 96580000), (96523500, 96612671), 96523000, 96612000),
]


def builtin_gene_index() -> GeneIndex:
    return GeneIndex(BUILTIN_GENES)


def predict_consequence(variant: Variant, gene: Gene | None,
                        cds_sequence: str | None = None) -> Annotation:
    """Annotate one variant against one gene (or intergenic if None)."""
    ann = Annotation(variant_key=variant.key)
    if gene is None:
        ann.consequence = Consequence.INTERGENIC
        ann.notes.append("no overlapping gene")
        return ann
    ann.gene = gene.symbol
    pos = variant.pos
    splice_dist = gene.splice_distance(pos)
    in_exon = gene.in_exon(pos)
    # Canonical splice sites: first/last 2 intronic bases next to an exon.
    if not in_exon and splice_dist is not None and splice_dist <= 2 and gene.contains(pos):
        # Donor vs acceptor depends on strand and which side of the exon.
        near_start = any(abs(pos - s) <= 2 for s in gene.exon_starts)
        if gene.strand == "+":
            ann.consequence = Consequence.SPLICE_ACCEPTOR if near_start else Consequence.SPLICE_DONOR
        else:
            ann.consequence = Consequence.SPLICE_DONOR if near_start else Consequence.SPLICE_ACCEPTOR
        ann.notes.append(f"{splice_dist} bp from exon boundary")
        return ann
    if not in_exon:
        ann.consequence = Consequence.INTRON
        return ann
    if gene.cds_start is not None and pos < gene.cds_start:
        ann.consequence = Consequence.UTR5 if gene.strand == "+" else Consequence.UTR3
        return ann
    if gene.cds_end is not None and pos > gene.cds_end:
        ann.consequence = Consequence.UTR3 if gene.strand == "+" else Consequence.UTR5
        return ann
    # Coding: indel frame first.
    delta = len(variant.alt) - len(variant.ref)
    if delta != 0:
        if delta % 3 != 0:
            ann.consequence = Consequence.FRAMESHIFT
        elif delta > 0:
            ann.consequence = Consequence.INFRAME_INS
        else:
            ann.consequence = Consequence.INFRAME_DEL
        ann.hgvs_c = f"c.{_cds_offset(variant, gene)}{variant.ref}>{variant.alt}"
        return ann
    if cds_sequence:
        _annotate_codon(variant, gene, cds_sequence, ann)
    else:
        ann.consequence = Consequence.MISSENSE
        ann.notes.append("coding SNV; no CDS supplied, assumed missense")
    return ann


def _cds_offset(variant: Variant, gene: Gene) -> int:
    if gene.cds_start is None:
        return variant.pos - gene.start + 1
    if gene.strand == "+":
        return variant.pos - gene.cds_start + 1
    return gene.cds_end - variant.pos + 1


def _annotate_codon(variant: Variant, gene: Gene, cds: str, ann: Annotation) -> None:
    offset = _cds_offset(variant, gene)  # 1-based c. position
    if offset < 1 or offset > len(cds):
        ann.consequence = Consequence.UNKNOWN
        ann.notes.append("variant outside supplied CDS")
        return
    codon_index = (offset - 1) // 3
    codon_start = codon_index * 3
    codon_ref = cds[codon_start:codon_start + 3].upper()
    if len(codon_ref) != 3:
        ann.consequence = Consequence.UNKNOWN
        return
    within = (offset - 1) % 3
    ref_base = codon_ref[within]
    alt_base = variant.alt.upper() if gene.strand == "+" else _comp(variant.alt.upper())
    codon_alt = codon_ref[:within] + alt_base + codon_ref[within + 1:]
    aa_ref, aa_alt = codon_to_aa(codon_ref), codon_to_aa(codon_alt)
    ann.codon_ref, ann.codon_alt = codon_ref, codon_alt
    ann.aa_ref, ann.aa_alt = aa_ref, aa_alt
    ann.hgvs_c = f"c.{offset}{ref_base}>{alt_base}"
    aa_pos = codon_index + 1
    if aa_ref == aa_alt:
        ann.consequence = Consequence.SYNONYMOUS
        ann.hgvs_p = f"p.{AA_NAMES[aa_ref]}{aa_pos}="
    elif aa_alt == "*":
        ann.consequence = Consequence.NONSENSE
        ann.hgvs_p = f"p.{AA_NAMES[aa_ref]}{aa_pos}Ter"
    elif aa_ref == "*":
        ann.consequence = Consequence.STOP_LOST
        ann.hgvs_p = f"p.Ter{aa_pos}{AA_NAMES[aa_alt]}"
    elif aa_pos == 1 and aa_ref == "M":
        ann.consequence = Consequence.START_LOST
        ann.hgvs_p = f"p.Met1{AA_NAMES[aa_alt]}"
    else:
        ann.consequence = Consequence.MISSENSE
        ann.hgvs_p = f"p.{AA_NAMES[aa_ref]}{aa_pos}{AA_NAMES[aa_alt]}"
        ann.grantham = grantham_distance(aa_ref, aa_alt)


def _comp(base: str) -> str:
    return {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}.get(base, "N")


def annotate_variants(variants, gene_index: GeneIndex,
                      cds_by_gene: dict | None = None) -> list[Annotation]:
    cds_by_gene = cds_by_gene or {}
    annotations = []
    for v in variants:
        genes = gene_index.overlapping(v.chrom, v.pos, v.end)
        if not genes:
            annotations.append(predict_consequence(v, None))
            continue
        # Prefer a coding overlap; otherwise the first gene.
        chosen = next((g for g in genes if g.in_cds(v.pos)), genes[0])
        annotations.append(predict_consequence(v, chosen, cds_by_gene.get(chosen.symbol)))
    return annotations


def load_cds_fasta(source) -> dict[str, str]:
    from .fasta import parse_fasta
    records = parse_fasta(source)
    for name, seq in records.items():
        if len(seq) % 3 != 0:
            raise ValidationError(f"CDS {name} length {len(seq)} is not a multiple of 3")
    return records
