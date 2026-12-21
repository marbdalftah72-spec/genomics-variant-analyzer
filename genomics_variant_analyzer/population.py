"""Population genetics: allele frequencies, Hardy-Weinberg, Fst, LD."""
from __future__ import annotations

import math
from dataclasses import dataclass

from .errors import ValidationError


@dataclass
class PopulationFrequency:
    population: str
    allele_count: int
    allele_number: int

    @property
    def af(self) -> float:
        return self.allele_count / self.allele_number if self.allele_number else 0.0

    def wilson_ci(self, z: float = 1.96) -> tuple[float, float]:
        n = self.allele_number
        if n == 0:
            return (0.0, 0.0)
        p = self.af
        denom = 1 + z * z / n
        centre = (p + z * z / (2 * n)) / denom
        half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
        return (max(0.0, centre - half), min(1.0, centre + half))


class PopulationDatabase:
    """In-memory gnomAD-like frequency table keyed by variant key."""

    def __init__(self) -> None:
        self._data: dict[str, dict[str, PopulationFrequency]] = {}

    def add(self, variant_key: str, population: str, ac: int, an: int) -> None:
        if ac < 0 or an < 0 or ac > an:
            raise ValidationError(f"invalid counts AC={ac} AN={an}")
        self._data.setdefault(variant_key, {})[population] = PopulationFrequency(population, ac, an)

    def load_rows(self, rows) -> int:
        count = 0
        for row in rows:
            key = row.get("key") or f"{row['chrom']}:{row['pos']}:{row['ref']}>{row['alt']}"
            self.add(key, row.get("population", "global"),
                     int(row["ac"]), int(row["an"]))
            count += 1
        return count

    def af(self, variant_key: str, population: str = "global") -> float | None:
        pops = self._data.get(variant_key, {})
        if population in pops:
            return pops[population].af
        if pops:
            ac = sum(p.allele_count for p in pops.values())
            an = sum(p.allele_number for p in pops.values())
            return ac / an if an else None
        return None

    def max_pop_af(self, variant_key: str) -> float | None:
        pops = self._data.get(variant_key, {})
        return max((p.af for p in pops.values()), default=None)

    def populations(self, variant_key: str) -> dict:
        return {name: {"ac": p.allele_count, "an": p.allele_number, "af": p.af,
                       "ci95": p.wilson_ci()}
                for name, p in self._data.get(variant_key, {}).items()}

    def __len__(self) -> int:
        return len(self._data)


def hardy_weinberg(n_hom_ref: int, n_het: int, n_hom_alt: int) -> dict:
    """Chi-square HW equilibrium test (1 df) plus exact-ish p via erfc."""
    n = n_hom_ref + n_het + n_hom_alt
    if n == 0:
        raise ValidationError("no genotypes supplied")
    p = (2 * n_hom_alt + n_het) / (2 * n)  # alt allele frequency
    q = 1 - p
    expected = {"hom_ref": q * q * n, "het": 2 * p * q * n, "hom_alt": p * p * n}
    observed = {"hom_ref": n_hom_ref, "het": n_het, "hom_alt": n_hom_alt}
    chi2 = sum((observed[k] - expected[k]) ** 2 / expected[k]
               for k in expected if expected[k] > 0)
    p_value = math.erfc(math.sqrt(chi2 / 2)) if chi2 > 0 else 1.0
    inbreeding = 0.0
    if expected["het"] > 0:
        inbreeding = 1 - n_het / expected["het"]
    return {"n": n, "alt_af": p, "expected": expected, "observed": observed,
            "chi2": chi2, "p_value": p_value, "inbreeding_f": inbreeding,
            "in_equilibrium": p_value > 0.001}


def fst(af1: float, af2: float) -> float:
    """Hudson-style Fst for two populations from allele frequencies."""
    for af in (af1, af2):
        if not 0.0 <= af <= 1.0:
            raise ValidationError(f"allele frequency out of [0,1]: {af}")
    p_bar = (af1 + af2) / 2
    ht = 2 * p_bar * (1 - p_bar)
    hs = (2 * af1 * (1 - af1) + 2 * af2 * (1 - af2)) / 2
    if ht == 0:
        return 0.0
    return max(0.0, (ht - hs) / ht)


def linkage_disequilibrium(counts: dict) -> dict:
    """D, D-prime and r^2 from haplotype counts AB, Ab, aB, ab."""
    try:
        ab, a_b, aB, ab_low = (counts["AB"], counts["Ab"], counts["aB"], counts["ab"])
    except KeyError as exc:
        raise ValidationError(f"missing haplotype count {exc}") from None
    n = ab + a_b + aB + ab_low
    if n == 0:
        raise ValidationError("no haplotypes supplied")
    p_a = (ab + a_b) / n
    p_b = (ab + aB) / n
    d = ab / n - p_a * p_b
    if d >= 0:
        d_max = min(p_a * (1 - p_b), (1 - p_a) * p_b)
    else:
        d_max = min(p_a * p_b, (1 - p_a) * (1 - p_b))
    d_prime = d / d_max if d_max > 0 else 0.0
    denom = p_a * (1 - p_a) * p_b * (1 - p_b)
    r2 = (d * d / denom) if denom > 0 else 0.0
    return {"n": n, "p_A": p_a, "p_B": p_b, "D": d, "D_prime": d_prime, "r2": r2}


def expected_carrier_frequency(af: float) -> dict:
    if not 0.0 <= af <= 1.0:
        raise ValidationError("af out of [0,1]")
    return {"carrier_het": 2 * af * (1 - af), "hom_alt": af * af,
            "one_in_carrier": (1 / (2 * af * (1 - af))) if 0 < af < 1 else None}


def annotate_population(annotations, variants, pop_db: PopulationDatabase) -> list:
    by_key = {v.key: v for v in variants}
    for ann in annotations:
        af = pop_db.af(ann.variant_key)
        if af is None and ann.variant_key in by_key:
            af = by_key[ann.variant_key].info.get("AF")
            af = float(af) if af is not None else None
        ann.population_af = af
    return annotations
