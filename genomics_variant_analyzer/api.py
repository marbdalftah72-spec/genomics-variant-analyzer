"""High-level API facade: one object wiring every subsystem together.

Example:
    analyzer = VariantAnalyzer()
    result = analyzer.analyze_vcf("sample.vcf")
    print(result["summary"])
    analyzer.export_report(result, "report.html")
"""
from __future__ import annotations

from pathlib import Path

from .annotation import GeneIndex, annotate_variants, builtin_gene_index
from .errors import ValidationError
from .filtering import filter_variants
from .models import Variant
from .pedigree import Pedigree, inheritance_pattern, mendelian_errors, parse_ped
from .persistence import VariantStore
from .pharmacogenomics import drug_guidance, pgx_panel
from .population import PopulationDatabase, annotate_population, hardy_weinberg
from .report import build_report, render_report
from .scoring import classify_all, rank_variants, score_all
from .stats import cohort_summary
from .validation import collect_errors, validate_variant
from .vcf_parser import parse_vcf, variants_to_tsv, write_vcf


class VariantAnalyzer:
    """Stateful facade over parsing, annotation, scoring, and storage."""

    def __init__(self, gene_index: GeneIndex | None = None,
                 pop_db: PopulationDatabase | None = None,
                 store: VariantStore | None = None,
                 cds_by_gene: dict | None = None) -> None:
        self.gene_index = gene_index or builtin_gene_index()
        self.pop_db = pop_db or PopulationDatabase()
        self.store = store
        self.cds_by_gene = cds_by_gene or {}

    # -- pipeline -----------------------------------------------------------
    def annotate(self, variants):
        annotations = annotate_variants(variants, self.gene_index, self.cds_by_gene)
        annotate_population(annotations, variants, self.pop_db)
        score_all(annotations, variants)
        classify_all(annotations, variants)
        return annotations

    def analyze_variants(self, variants, samples=None, title="Variant Analysis Report") -> dict:
        variants = [validate_variant(v) for v in variants]
        annotations = self.annotate(variants)
        report = build_report(variants, annotations, samples, title=title)
        return {"variants": variants, "annotations": annotations,
                "samples": list(samples or []), "report": report,
                "summary": report["summary"],
                "ranked": rank_variants(annotations)}

    def analyze_vcf(self, source, title="Variant Analysis Report") -> dict:
        vcf = parse_vcf(source)
        result = self.analyze_variants(vcf.variants, vcf.samples, title=title)
        result["vcf"] = vcf
        return result

    def analyze_text(self, vcf_text: str, **kwargs) -> dict:
        return self.analyze_vcf(vcf_text, **kwargs)

    # -- filtering / export ---------------------------------------------------
    def filter(self, result: dict, **kwargs) -> list[Variant]:
        return filter_variants(result["variants"], result["annotations"], **kwargs)

    def export_report(self, result: dict, path: str | Path, fmt: str | None = None) -> Path:
        path = Path(path)
        fmt = fmt or path.suffix.lstrip(".") or "json"
        if fmt == "tsv":
            text = variants_to_tsv(result["variants"], result["annotations"])
        elif fmt == "vcf":
            text = write_vcf(result["variants"], result.get("samples"))
        else:
            text = render_report(result["report"], fmt)
        path.write_text(text, encoding="utf-8")
        return path

    def render(self, result: dict, fmt: str = "md") -> str:
        if fmt == "tsv":
            return variants_to_tsv(result["variants"], result["annotations"])
        if fmt == "vcf":
            return write_vcf(result["variants"], result.get("samples"))
        return render_report(result["report"], fmt)

    # -- persistence ------------------------------------------------------------
    def save(self, result: dict, label: str = "analysis") -> dict:
        if self.store is None:
            raise ValidationError("no VariantStore configured; pass store= to VariantAnalyzer")
        self.store.save_variants(result["variants"])
        self.store.save_annotations(result["annotations"])
        run_id = self.store.record_run(label, len(result["variants"]), result["summary"])
        return {"run_id": run_id, "store": self.store.stats()}

    # -- family / population / pgx ----------------------------------------------
    def check_pedigree(self, result: dict, ped_text: str) -> dict:
        pedigree: Pedigree = parse_ped(ped_text)
        patterns = []
        for v in result["variants"]:
            try:
                patterns.append(inheritance_pattern(v, pedigree))
            except ValidationError:
                break
        return {"problems": pedigree.validate(),
                "mendelian_errors": mendelian_errors(result["variants"], pedigree),
                "inheritance": patterns}

    @staticmethod
    def hardy_weinberg(n_hom_ref: int, n_het: int, n_hom_alt: int) -> dict:
        return hardy_weinberg(n_hom_ref, n_het, n_hom_alt)

    @staticmethod
    def pgx(gene: str, diplotype: str, drug: str | None = None) -> dict:
        return drug_guidance(gene, diplotype, drug)

    @staticmethod
    def pgx_panel(diplotypes: dict) -> list[dict]:
        return pgx_panel(diplotypes)

    @staticmethod
    def validate_many(variants) -> list[dict]:
        return collect_errors(variants)

    @staticmethod
    def summary(variants, annotations=None, samples=None) -> dict:
        return cohort_summary(variants, annotations, samples)


def analyze_vcf(source, **analyzer_kwargs) -> dict:
    """One-shot convenience wrapper."""
    return VariantAnalyzer(**analyzer_kwargs).analyze_vcf(source)
