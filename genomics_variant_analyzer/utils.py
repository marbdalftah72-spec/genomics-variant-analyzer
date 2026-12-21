"""Sequence utilities: complement, translation, codon table, GC content."""
from __future__ import annotations

from .errors import ValidationError

BASES = set("ACGTN")
_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

CODON_TABLE: dict[str, str] = {}
_AA_ORDER = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_BASE_ORDER = "TCAG"
_i = 0
for _a in _BASE_ORDER:
    for _b in _BASE_ORDER:
        for _c in _BASE_ORDER:
            CODON_TABLE[_a + _b + _c] = _AA_ORDER[_i]
            _i += 1

AA_NAMES = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
    "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
    "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val", "*": "Ter", "X": "Xaa",
}

# Grantham (1974) physicochemical distances for common substitutions.
# Symmetric; unlisted pairs fall back to a property-based estimate.
_GRANTHAM_PAIRS = {
    ("S", "R"): 110, ("S", "L"): 145, ("S", "P"): 74, ("S", "T"): 58,
    ("S", "A"): 99, ("S", "V"): 124, ("S", "G"): 56, ("S", "I"): 142,
    ("S", "F"): 155, ("S", "Y"): 194, ("S", "C"): 112, ("S", "H"): 89,
    ("S", "Q"): 68, ("S", "N"): 46, ("S", "K"): 121, ("S", "D"): 99,
    ("S", "E"): 80, ("S", "M"): 135, ("S", "W"): 177,
    ("R", "L"): 102, ("R", "P"): 103, ("R", "T"): 71, ("R", "A"): 112,
    ("R", "V"): 96, ("R", "G"): 125, ("R", "I"): 97, ("R", "F"): 97,
    ("R", "Y"): 77, ("R", "C"): 180, ("R", "H"): 29, ("R", "Q"): 43,
    ("R", "N"): 86, ("R", "K"): 26, ("R", "D"): 96, ("R", "E"): 54,
    ("R", "M"): 91, ("R", "W"): 101,
    ("L", "P"): 98, ("L", "T"): 92, ("L", "A"): 96, ("L", "V"): 32,
    ("L", "G"): 138, ("L", "I"): 5, ("L", "F"): 22, ("L", "Y"): 36,
    ("L", "C"): 198, ("L", "H"): 99, ("L", "Q"): 113, ("L", "N"): 153,
    ("L", "K"): 114, ("L", "D"): 172, ("L", "E"): 138, ("L", "M"): 67,
    ("L", "W"): 61,
    ("P", "T"): 38, ("P", "A"): 27, ("P", "V"): 68, ("P", "G"): 42,
    ("P", "I"): 95, ("P", "F"): 114, ("P", "Y"): 110, ("P", "C"): 169,
    ("P", "H"): 77, ("P", "Q"): 76, ("P", "N"): 91, ("P", "K"): 103,
    ("P", "D"): 108, ("P", "E"): 93, ("P", "M"): 87, ("P", "W"): 147,
    ("T", "A"): 58, ("T", "V"): 69, ("T", "G"): 59, ("T", "I"): 89,
    ("T", "F"): 128, ("T", "Y"): 130, ("T", "C"): 149, ("T", "H"): 47,
    ("T", "Q"): 42, ("T", "N"): 65, ("T", "K"): 78, ("T", "D"): 85,
    ("T", "E"): 65, ("T", "M"): 81, ("T", "W"): 128,
    ("A", "V"): 64, ("A", "G"): 60, ("A", "I"): 94, ("A", "F"): 113,
    ("A", "Y"): 112, ("A", "C"): 195, ("A", "H"): 86, ("A", "Q"): 91,
    ("A", "N"): 111, ("A", "K"): 106, ("A", "D"): 126, ("A", "E"): 107,
    ("A", "M"): 84, ("A", "W"): 148,
    ("V", "G"): 109, ("V", "I"): 29, ("V", "F"): 50, ("V", "Y"): 55,
    ("V", "C"): 192, ("V", "H"): 84, ("V", "Q"): 96, ("V", "N"): 133,
    ("V", "K"): 97, ("V", "D"): 152, ("V", "E"): 121, ("V", "M"): 21,
    ("V", "W"): 88,
    ("G", "I"): 135, ("G", "F"): 153, ("G", "Y"): 147, ("G", "C"): 159,
    ("G", "H"): 98, ("G", "Q"): 113, ("G", "N"): 80, ("G", "K"): 127,
    ("G", "D"): 94, ("G", "E"): 98, ("G", "M"): 127, ("G", "W"): 184,
    ("I", "F"): 21, ("I", "Y"): 33, ("I", "C"): 198, ("I", "H"): 94,
    ("I", "Q"): 109, ("I", "N"): 149, ("I", "K"): 102, ("I", "D"): 168,
    ("I", "E"): 134, ("I", "M"): 10, ("I", "W"): 61,
    ("F", "Y"): 22, ("F", "C"): 205, ("F", "H"): 100, ("F", "Q"): 116,
    ("F", "N"): 158, ("F", "K"): 102, ("F", "D"): 177, ("F", "E"): 140,
    ("F", "M"): 28, ("F", "W"): 40,
    ("Y", "C"): 194, ("Y", "H"): 83, ("Y", "Q"): 99, ("Y", "N"): 143,
    ("Y", "K"): 85, ("Y", "D"): 160, ("Y", "E"): 122, ("Y", "M"): 36,
    ("Y", "W"): 37,
    ("C", "H"): 174, ("C", "Q"): 154, ("C", "N"): 139, ("C", "K"): 202,
    ("C", "D"): 154, ("C", "E"): 170, ("C", "M"): 196, ("C", "W"): 215,
    ("H", "Q"): 24, ("H", "N"): 68, ("H", "K"): 32, ("H", "D"): 81,
    ("H", "E"): 40, ("H", "M"): 87, ("H", "W"): 115,
    ("Q", "N"): 46, ("Q", "K"): 53, ("Q", "D"): 61, ("Q", "E"): 29,
    ("Q", "M"): 101, ("Q", "W"): 130,
    ("N", "K"): 94, ("N", "D"): 23, ("N", "E"): 42, ("N", "M"): 142,
    ("N", "W"): 174,
    ("K", "D"): 101, ("K", "E"): 56, ("K", "M"): 95, ("K", "W"): 110,
    ("D", "E"): 45, ("D", "M"): 160, ("D", "W"): 181,
    ("E", "M"): 126, ("E", "W"): 152,
    ("M", "W"): 67,
}
GRANTHAM: dict[tuple[str, str], int] = {}
for (_x, _y), _v in _GRANTHAM_PAIRS.items():
    GRANTHAM[(_x, _y)] = _v
    GRANTHAM[(_y, _x)] = _v


def grantham_distance(aa_ref: str, aa_alt: str) -> int | None:
    if aa_ref == aa_alt:
        return 0
    if aa_ref == "*" or aa_alt == "*":
        return None
    return GRANTHAM.get((aa_ref, aa_alt))


def normalize_chrom(chrom: str) -> str:
    c = str(chrom).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    if c.upper() in ("MT", "M"):
        return "MT"
    if c.upper() in ("X", "Y"):
        return c.upper()
    return c


def chrom_sort_key(chrom: str) -> tuple:
    c = normalize_chrom(chrom)
    if c.isdigit():
        return (0, int(c), "")
    order = {"X": 23, "Y": 24, "MT": 25}
    return (0, order.get(c, 99), c)


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1].upper()


def complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT).upper()


def gc_content(seq: str) -> float:
    s = [b for b in seq.upper() if b in "ACGT"]
    if not s:
        return 0.0
    return sum(1 for b in s if b in "GC") / len(s)


def translate(seq: str, frame: int = 0, stop_at_stop: bool = False) -> str:
    seq = seq.upper()[frame:]
    protein = []
    for i in range(0, len(seq) - 2, 3):
        aa = CODON_TABLE.get(seq[i:i + 3], "X")
        protein.append(aa)
        if stop_at_stop and aa == "*":
            break
    return "".join(protein)


def codon_to_aa(codon: str) -> str:
    codon = codon.upper()
    if len(codon) != 3 or any(b not in "ACGT" for b in codon):
        raise ValidationError(f"invalid codon: {codon!r}")
    return CODON_TABLE[codon]


def find_orfs(seq: str, min_length: int = 30) -> list[dict]:
    """Find open reading frames (ATG .. stop) on both strands."""
    seq = seq.upper()
    orfs = []
    for strand, s in (("+", seq), ("-", reverse_complement(seq))):
        for frame in range(3):
            i = frame
            while i + 3 <= len(s):
                if s[i:i + 3] == "ATG":
                    j = i
                    while j + 3 <= len(s):
                        if CODON_TABLE.get(s[j:j + 3]) == "*":
                            length = j + 3 - i
                            if length >= min_length:
                                start, end = (i + 1, j + 3) if strand == "+" else (len(seq) - (j + 3) + 1, len(seq) - i)
                                orfs.append({"strand": strand, "frame": frame,
                                             "start": start, "end": end,
                                             "length": length,
                                             "protein": translate(s[i:j + 3])})
                            i = j + 3
                            break
                        j += 3
                    else:
                        break
                else:
                    i += 3
    return sorted(orfs, key=lambda o: -o["length"])


def hamming(a: str, b: str) -> int:
    if len(a) != len(b):
        raise ValidationError("hamming distance needs equal-length strings")
    return sum(1 for x, y in zip(a, b) if x != y)


def clamp(value: float, lo: float = 0.0, hi: float = 1.0) -> float:
    return max(lo, min(hi, value))
