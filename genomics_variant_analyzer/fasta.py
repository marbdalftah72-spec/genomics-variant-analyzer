"""FASTA parsing and an in-memory reference genome with region fetching."""
from __future__ import annotations

import gzip
import io
from pathlib import Path

from .errors import ParseError, ValidationError
from .utils import gc_content, normalize_chrom, reverse_complement, translate


def parse_fasta(source) -> dict[str, str]:
    """Parse FASTA from a path (.fa/.fasta, optionally .gz) or text."""
    if isinstance(source, (str, Path)) and "\n" not in str(source) and Path(str(source)).exists():
        p = Path(str(source))
        handle = gzip.open(p, "rt") if p.suffix == ".gz" else p.open()
        text = handle.read()
        handle.close()
    else:
        text = str(source)
    records: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []
    for line_no, line in enumerate(text.splitlines(), start=1):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records[name] = "".join(chunks).upper()
            header = line[1:].strip()
            if not header:
                raise ParseError("empty FASTA header", line_no)
            name = header.split()[0]
            if name in records:
                raise ParseError(f"duplicate FASTA record {name!r}", line_no)
            chunks = []
        elif name is None:
            raise ParseError("sequence data before first FASTA header", line_no)
        else:
            seq = line.upper().replace(" ", "")
            bad = set(seq) - set("ACGTNRYWSKMBDHV")
            if bad:
                raise ParseError(f"invalid sequence characters {sorted(bad)}", line_no)
            chunks.append(seq)
    if name is not None:
        records[name] = "".join(chunks).upper()
    if not records:
        raise ParseError("no FASTA records found")
    return records


class ReferenceGenome:
    """Chromosome sequences with 1-based inclusive region access."""

    def __init__(self, sequences: dict[str, str], build: str = "custom") -> None:
        self.build = build
        self.sequences = {normalize_chrom(k): v.upper() for k, v in sequences.items()}

    @classmethod
    def from_fasta(cls, source, build: str = "custom") -> "ReferenceGenome":
        return cls(parse_fasta(source), build=build)

    def chromosomes(self) -> list[str]:
        return sorted(self.sequences)

    def length(self, chrom: str) -> int:
        return len(self._seq(chrom))

    def _seq(self, chrom: str) -> str:
        c = normalize_chrom(chrom)
        if c not in self.sequences:
            raise ValidationError(f"chromosome {chrom!r} not in reference {self.build}")
        return self.sequences[c]

    def fetch(self, chrom: str, start: int, end: int, strand: str = "+") -> str:
        seq = self._seq(chrom)
        if start < 1 or end < start or end > len(seq):
            raise ValidationError(
                f"region {chrom}:{start}-{end} outside chromosome length {len(seq)}")
        region = seq[start - 1:end]
        return reverse_complement(region) if strand == "-" else region

    def base_at(self, chrom: str, pos: int) -> str:
        return self.fetch(chrom, pos, pos)

    def check_ref(self, variant) -> bool:
        """True when the variant REF allele matches the reference."""
        try:
            observed = self.fetch(variant.chrom, variant.pos,
                                  variant.pos + len(variant.ref) - 1)
        except ValidationError:
            return False
        return observed == variant.ref.upper()

    def context(self, chrom: str, pos: int, flank: int = 10) -> str:
        seq = self._seq(chrom)
        start = max(1, pos - flank)
        end = min(len(seq), pos + flank)
        return self.fetch(chrom, start, end)

    def stats(self) -> dict:
        return {
            "build": self.build,
            "chromosomes": {c: {"length": len(s), "gc": round(gc_content(s), 4)}
                            for c, s in sorted(self.sequences.items())},
            "total_length": sum(len(s) for s in self.sequences.values()),
        }

    def translate_region(self, chrom: str, start: int, end: int, strand: str = "+") -> str:
        return translate(self.fetch(chrom, start, end, strand))
