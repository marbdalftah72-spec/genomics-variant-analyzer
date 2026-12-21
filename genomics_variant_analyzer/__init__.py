"""Genomics Variant Analyzer.

Annotate, score, classify (ACMG-style), filter, and report genomic
variants from VCF files. Pure Python standard library.

Quick start:
    >>> from genomics_variant_analyzer import VariantAnalyzer
    >>> from genomics_variant_analyzer.demo import DEMO_VCF
    >>> result = VariantAnalyzer().analyze_text(DEMO_VCF)
    >>> result["summary"]["n_variants"] > 0
    True
"""
from .api import VariantAnalyzer, analyze_vcf
from .annotation import GeneIndex, annotate_variants, builtin_gene_index
from .errors import (ConfigurationError, DuplicateError, FilterSyntaxError,
                     GenomicsError, NotFoundError, ParseError, PersistenceError,
                     ValidationError)
from .fasta import ReferenceGenome, parse_fasta
from .filtering import FilterExpression, filter_variants
from .models import (Annotation, Classification, Consequence, Gene, Impact,
                     Sample, Variant, VariantType, Zygosity)
from .pedigree import Pedigree, parse_ped
from .persistence import VariantStore
from .pharmacogenomics import drug_guidance, phenotype, pgx_panel
from .population import PopulationDatabase, hardy_weinberg
from .scoring import classify, combine_criteria, score_annotation
from .vcf_parser import parse_vcf, write_vcf

__version__ = "1.0.0"
__all__ = [
    "VariantAnalyzer", "analyze_vcf", "GeneIndex", "annotate_variants",
    "builtin_gene_index", "GenomicsError", "ValidationError", "ParseError",
    "NotFoundError", "DuplicateError", "ConfigurationError",
    "FilterSyntaxError", "PersistenceError", "ReferenceGenome", "parse_fasta",
    "FilterExpression", "filter_variants", "Annotation", "Classification",
    "Consequence", "Gene", "Impact", "Sample", "Variant", "VariantType",
    "Zygosity", "Pedigree", "parse_ped", "VariantStore", "drug_guidance",
    "phenotype", "pgx_panel", "PopulationDatabase", "hardy_weinberg",
    "classify", "combine_criteria", "score_annotation", "parse_vcf",
    "write_vcf", "__version__",
]
