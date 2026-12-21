"""VCF v4.x parser and writer (plain text and gzip, multi-allelic aware)."""
from __future__ import annotations

import gzip
import io
from dataclasses import dataclass, field
from pathlib import Path

from .errors import ParseError
from .models import Variant
from .validation import validate_variant


@dataclass
class VcfFile:
    meta: dict = field(default_factory=dict)
    samples: list = field(default_factory=list)
    variants: list = field(default_factory=list)
    header_lines: list = field(default_factory=list)

    def summary(self) -> dict:
        return {"samples": list(self.samples), "n_variants": len(self.variants),
                "meta_keys": sorted(self.meta)}


def _open_text(path_or_text):
    if isinstance(path_or_text, (str, Path)) and "\n" not in str(path_or_text) and Path(str(path_or_text)).exists():
        p = Path(str(path_or_text))
        if p.suffix == ".gz":
            return gzip.open(p, "rt", encoding="utf-8")
        return p.open(encoding="utf-8")
    return io.StringIO(str(path_or_text))


def parse_info(field_text: str) -> dict:
    info: dict = {}
    if field_text in (".", ""):
        return info
    for item in field_text.split(";"):
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = _coerce(value)
        else:
            info[item] = True
    return info


def _coerce(value: str):
    if "," in value:
        return [_coerce(v) for v in value.split(",")]
    try:
        return int(value)
    except ValueError:
        pass
    try:
        return float(value)
    except ValueError:
        return value


def format_info(info: dict) -> str:
    if not info:
        return "."
    parts = []
    for key in sorted(info):
        value = info[key]
        if value is True:
            parts.append(key)
        elif isinstance(value, (list, tuple)):
            parts.append(f"{key}=" + ",".join(str(v) for v in value))
        else:
            parts.append(f"{key}={value}")
    return ";".join(parts)


def parse_vcf(source, validate: bool = True, split_multiallelic: bool = True) -> VcfFile:
    """Parse VCF from a path or a text string."""
    vcf = VcfFile()
    samples: list[str] = []
    with _open_text(source) as handle:
        for line_no, raw in enumerate(handle, start=1):
            line = raw.rstrip("\n\r")
            if not line.strip():
                continue
            if line.startswith("##"):
                vcf.header_lines.append(line)
                body = line[2:]
                if "=" in body:
                    key, value = body.split("=", 1)
                    vcf.meta.setdefault(key, []).append(value.strip("<>"))
                continue
            if line.startswith("#"):
                cols = line.lstrip("#").split("\t")
                if cols[:2] != ["CHROM", "POS"]:
                    raise ParseError(f"malformed #CHROM header: {line[:60]}", line_no)
                samples = cols[9:] if len(cols) > 9 else []
                vcf.samples = samples
                continue
            cols = line.split("\t")
            if len(cols) < 8:
                # Tolerate whitespace-separated files from simple exporters.
                cols = line.split()
            if len(cols) < 8:
                raise ParseError(f"expected >=8 columns, got {len(cols)}", line_no)
            chrom, pos_s, vid, ref, alt_s, qual_s, filt, info_s = cols[:8]
            try:
                pos = int(pos_s)
            except ValueError:
                raise ParseError(f"POS is not an integer: {pos_s!r}", line_no) from None
            try:
                qual = None if qual_s == "." else float(qual_s)
            except ValueError:
                raise ParseError(f"QUAL is not numeric: {qual_s!r}", line_no) from None
            info = parse_info(info_s)
            genotypes: dict[str, str] = {}
            if len(cols) > 9 and samples:
                fmt = cols[8].split(":")
                gt_idx = fmt.index("GT") if "GT" in fmt else 0
                for sample, cell in zip(samples, cols[9:]):
                    parts = cell.split(":")
                    genotypes[sample] = parts[gt_idx] if gt_idx < len(parts) else "./."
            alts = alt_s.split(",")
            if split_multiallelic and len(alts) > 1:
                for idx, alt in enumerate(alts, start=1):
                    remapped = {}
                    for sample, gt in genotypes.items():
                        sep = "|" if "|" in gt else "/"
                        alleles = []
                        for a in gt.replace("|", "/").split("/"):
                            if a == ".":
                                alleles.append(".")
                            elif int(a) == idx:
                                alleles.append("1")
                            elif int(a) == 0:
                                alleles.append("0")
                            else:
                                alleles.append(".")
                        remapped[sample] = sep.join(alleles)
                    v = Variant(chrom, pos, ref.upper(), alt.upper(), vid, qual, filt,
                                dict(info), remapped)
                    vcf.variants.append(validate_variant(v) if validate else v)
            else:
                v = Variant(chrom, pos, ref.upper(), alts[0].upper(), vid, qual, filt,
                            info, genotypes)
                vcf.variants.append(validate_variant(v) if validate else v)
    return vcf


def write_vcf(variants, samples=None, meta=None) -> str:
    samples = list(samples or [])
    lines = ["##fileformat=VCFv4.2", "##source=genomics-variant-analyzer"]
    for key, values in (meta or {}).items():
        for value in values if isinstance(values, list) else [values]:
            lines.append(f"##{key}={value}")
    header = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
    if samples:
        header += ["FORMAT"] + samples
    lines.append("\t".join(header))
    for v in variants:
        qual = "." if v.qual is None else (f"{v.qual:g}")
        row = [v.chrom, str(v.pos), v.vid, v.ref, v.alt, qual, v.filter_status,
               format_info(v.info)]
        if samples:
            row.append("GT")
            row += [v.genotypes.get(s, "./.") for s in samples]
        lines.append("\t".join(row))
    return "\n".join(lines) + "\n"


def variants_to_tsv(variants, annotations=None) -> str:
    ann = {a.variant_key: a for a in (annotations or [])}
    header = ["chrom", "pos", "ref", "alt", "type", "qual", "filter",
              "allele_frequency", "gene", "consequence", "impact",
              "classification", "score"]
    lines = ["\t".join(header)]
    for v in variants:
        a = ann.get(v.key)
        af = v.allele_frequency()
        lines.append("\t".join(str(x) for x in [
            v.chrom, v.pos, v.ref, v.alt, v.variant_type.value,
            "" if v.qual is None else v.qual, v.filter_status,
            "" if af is None else round(af, 6),
            a.gene if a else "", a.consequence.value if a else "",
            a.impact.value if a else "", a.classification.value if a else "",
            round(a.score, 4) if a else "",
        ]))
    return "\n".join(lines) + "\n"
