"""Pedigree parsing and Mendelian inheritance checking."""
from __future__ import annotations

from dataclasses import dataclass

from .errors import ParseError, ValidationError
from .models import Sample, Zygosity


@dataclass
class Pedigree:
    members: dict  # name -> Sample

    def founders(self) -> list[Sample]:
        return [s for s in self.members.values() if s.father in ("0", "") and s.mother in ("0", "")]

    def children_of(self, father: str, mother: str) -> list[Sample]:
        return [s for s in self.members.values() if s.father == father and s.mother == mother]

    def affected(self) -> list[Sample]:
        return [s for s in self.members.values() if s.affected]

    def validate(self) -> list[str]:
        problems = []
        for s in self.members.values():
            for parent, role in ((s.father, "father"), (s.mother, "mother")):
                if parent not in ("0", "") and parent not in self.members:
                    problems.append(f"{s.name}: {role} {parent} not in pedigree")
            if s.father == s.name or s.mother == s.name:
                problems.append(f"{s.name}: is own parent")
        return problems


def parse_ped(text: str) -> Pedigree:
    """Parse PED format: family id father mother sex phenotype."""
    members: dict[str, Sample] = {}
    for line_no, line in enumerate(text.splitlines(), start=1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        cols = line.split()
        if len(cols) < 6:
            raise ParseError(f"PED row needs 6 columns, got {len(cols)}", line_no)
        family, name, father, mother, sex_code, pheno = cols[:6]
        sex = {"1": "male", "2": "female"}.get(sex_code, "unknown")
        affected = {"2": True, "1": False}.get(pheno)
        if name in members:
            raise ParseError(f"duplicate pedigree member {name!r}", line_no)
        members[name] = Sample(name=name, sex=sex, affected=affected,
                               family_id=family, father=father, mother=mother)
    if not members:
        raise ParseError("empty pedigree")
    return Pedigree(members)


def _carries(variant, sample: str) -> bool | None:
    z = variant.zygosity(sample)
    if z is Zygosity.NO_CALL:
        return None
    return z in (Zygosity.HET, Zygosity.HOM_ALT, Zygosity.HEMIZYGOUS)


def mendelian_errors(variants, pedigree: Pedigree) -> list[dict]:
    """Flag child genotypes impossible given both parents."""
    errors = []
    for v in variants:
        for child in pedigree.members.values():
            if child.father in ("0", "") or child.mother in ("0", ""):
                continue
            if child.father not in pedigree.members or child.mother not in pedigree.members:
                continue
            child_gt = v.genotypes.get(child.name)
            father_gt = v.genotypes.get(child.father)
            mother_gt = v.genotypes.get(child.mother)
            if not child_gt or not father_gt or not mother_gt:
                continue
            def alleles(gt):
                return [a for a in gt.replace("|", "/").split("/") if a != "."]
            child_a, father_a, mother_a = alleles(child_gt), alleles(father_gt), alleles(mother_gt)
            if len(child_a) != 2 or not father_a or not mother_a:
                continue
            possible = any(
                sorted([f, m]) == sorted(child_a) for f in father_a for m in mother_a)
            if not possible:
                errors.append({"variant": v.key, "child": child.name,
                               "child_gt": child_gt, "father_gt": father_gt,
                               "mother_gt": mother_gt})
    return errors


def inheritance_pattern(variant, pedigree: Pedigree) -> dict:
    """Score AD / AR / X-linked / de-novo consistency for one variant."""
    affected = [s.name for s in pedigree.affected()]
    unaffected = [s.name for s in pedigree.members.values() if s.affected is False]
    if not affected:
        raise ValidationError("pedigree has no affected members")
    aff_carriers = [n for n in affected if _carries(variant, n)]
    unaff_carriers = [n for n in unaffected if _carries(variant, n)]
    aff_hom = [n for n in affected if variant.zygosity(n) is Zygosity.HOM_ALT]
    parents_unaffected_carriers = []
    de_novo_candidates = []
    for name in affected:
        member = pedigree.members[name]
        if member.father in pedigree.members and member.mother in pedigree.members:
            f_carries = _carries(variant, member.father)
            m_carries = _carries(variant, member.mother)
            if f_carries and m_carries:
                parents_unaffected_carriers.append(name)
            if f_carries is False and m_carries is False and _carries(variant, name):
                de_novo_candidates.append(name)
    is_x = variant.chrom == "X"
    scores = {
        "autosomal_dominant": (
            len(aff_carriers) / len(affected)
            - 0.5 * (len(unaff_carriers) / max(1, len(unaffected)))),
        "autosomal_recessive": (
            len(aff_hom) / len(affected)
            + (0.3 if parents_unaffected_carriers else 0.0)),
        "x_linked": (
            (len(aff_carriers) / len(affected)) if is_x else 0.0),
        "de_novo": 1.0 if de_novo_candidates else 0.0,
    }
    # Tie-break toward the more specific explanation (de novo first).
    priority = {"de_novo": 3, "autosomal_recessive": 2,
                "x_linked": 1, "autosomal_dominant": 0}
    best = max(scores, key=lambda k: (scores[k], priority[k]))
    return {"variant": variant.key, "affected_carriers": aff_carriers,
            "unaffected_carriers": unaff_carriers, "affected_hom_alt": aff_hom,
            "de_novo_candidates": de_novo_candidates,
            "scores": {k: round(v, 3) for k, v in scores.items()},
            "best_pattern": best if scores[best] > 0 else "none"}


def recurrence_risk(pattern: str, mother_carrier: bool = True,
                    father_carrier: bool = True) -> dict:
    pattern = pattern.lower()
    if pattern in ("autosomal_dominant", "ad"):
        risk = 0.5 if (mother_carrier or father_carrier) else 0.0
        return {"pattern": pattern, "affected_child": risk, "carrier_child": risk}
    if pattern in ("autosomal_recessive", "ar"):
        if mother_carrier and father_carrier:
            return {"pattern": pattern, "affected_child": 0.25, "carrier_child": 0.5}
        if mother_carrier or father_carrier:
            return {"pattern": pattern, "affected_child": 0.0, "carrier_child": 0.5}
        return {"pattern": pattern, "affected_child": 0.0, "carrier_child": 0.0}
    if pattern in ("x_linked_recessive", "xlr"):
        return {"pattern": pattern,
                "affected_son": 0.5 if mother_carrier else 0.0,
                "carrier_daughter": 0.5 if mother_carrier else 0.0}
    raise ValidationError(f"unknown inheritance pattern: {pattern!r}")
