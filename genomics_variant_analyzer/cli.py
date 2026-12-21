"""Command-line interface.

Subcommands: analyze, stats, filter, annotate, pgx, hw, pedigree,
init-db, query, export, demo, genes.
Run ``python -m genomics_variant_analyzer --help`` for details.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .annotation import GeneIndex, builtin_gene_index
from .api import VariantAnalyzer
from .demo import DEMO_PED, DEMO_VCF
from .errors import GenomicsError
from .persistence import VariantStore
from .pharmacogenomics import drug_guidance, supported_genes
from .population import hardy_weinberg
from .vcf_parser import parse_vcf


def _analyzer(args) -> VariantAnalyzer:
    gene_index = None
    if getattr(args, "genes", None):
        gene_index = GeneIndex.from_json(args.genes)
    store = VariantStore(args.db) if getattr(args, "db", None) else None
    return VariantAnalyzer(gene_index=gene_index, store=store)


def _load_result(args):
    analyzer = _analyzer(args)
    if getattr(args, "demo", False) or not getattr(args, "vcf", None):
        return analyzer, analyzer.analyze_text(DEMO_VCF)
    return analyzer, analyzer.analyze_vcf(args.vcf)


def _print_json(data) -> None:
    print(json.dumps(data, indent=2, default=str))


def cmd_analyze(args) -> int:
    analyzer, result = _load_result(args)
    if args.filter_expr:
        kept = analyzer.filter(result, expression=args.filter_expr)
        keys = {v.key for v in kept}
        result = analyzer.analyze_variants(
            kept, result["samples"])
        print(f"# filter kept {len(kept)} variants", file=sys.stderr)
    if args.out:
        path = analyzer.export_report(result, args.out, args.format)
        print(f"wrote {path} ({len(result['variants'])} variants)")
    elif args.format in ("json",):
        _print_json(result["report"])
    else:
        print(analyzer.render(result, args.format))
    if args.db:
        saved = analyzer.save(result, label=args.label)
        print(f"saved run {saved['run_id']} to {args.db}", file=sys.stderr)
    return 0


def cmd_stats(args) -> int:
    _, result = _load_result(args)
    _print_json(result["summary"])
    return 0


def cmd_filter(args) -> int:
    analyzer, result = _load_result(args)
    kept = analyzer.filter(
        result, expression=args.expression, min_qual=args.min_qual,
        max_af=args.max_af, pass_only=args.pass_only,
        genes=args.gene or None,
        impacts=args.impact or None)
    ann = {a.variant_key: a for a in result["annotations"]}
    for v in kept:
        a = ann.get(v.key)
        print(f"{v.key}\t{a.gene if a else ''}\t{a.consequence.value if a else ''}"
              f"\t{a.classification.value if a else ''}\t{a.score:.3f}" if a else v.key)
    print(f"# {len(kept)}/{len(result['variants'])} variants kept", file=sys.stderr)
    return 0


def cmd_annotate(args) -> int:
    _, result = _load_result(args)
    _print_json([a.to_dict() for a in result["ranked"]])
    return 0


def cmd_pgx(args) -> int:
    _print_json(drug_guidance(args.gene, args.diplotype, args.drug))
    return 0


def cmd_hw(args) -> int:
    _print_json(hardy_weinberg(args.hom_ref, args.het, args.hom_alt))
    return 0


def cmd_pedigree(args) -> int:
    analyzer, result = _load_result(args)
    ped_text = Path(args.ped).read_text() if args.ped else DEMO_PED
    _print_json(analyzer.check_pedigree(result, ped_text))
    return 0


def cmd_init_db(args) -> int:
    analyzer, result = _load_result(args)
    if analyzer.store is None:
        analyzer.store = VariantStore(args.db or "variants.db")
    saved = analyzer.save(result, label=args.label)
    _print_json(saved)
    return 0


def cmd_query(args) -> int:
    store = VariantStore(args.db)
    if args.gene:
        _print_json(store.annotations_for_gene(args.gene))
    elif args.classification:
        _print_json(store.annotations_by_classification(args.classification))
    elif args.region:
        chrom, span = args.region.split(":")
        start, end = span.split("-")
        _print_json([v.to_dict() for v in store.query_region(chrom, int(start), int(end))])
    else:
        _print_json(store.top_scored(args.limit))
    return 0


def cmd_genes(args) -> int:
    index = GeneIndex.from_json(args.genes) if args.genes else builtin_gene_index()
    _print_json([g.to_dict() for g in index.genes])
    return 0


def cmd_demo(args) -> int:
    analyzer = VariantAnalyzer()
    result = analyzer.analyze_text(DEMO_VCF)
    print(analyzer.render(result, args.format))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="genomics-variant-analyzer",
        description="Annotate, score, classify, filter and report genomic variants.")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    def add_input(p, db=False):
        p.add_argument("vcf", nargs="?", help="input VCF (omit or use --demo for demo data)")
        p.add_argument("--demo", action="store_true", help="use built-in demo VCF")
        p.add_argument("--genes", help="gene model JSON file")
        if db:
            p.add_argument("--db", help="SQLite database path")
            p.add_argument("--label", default="analysis")

    p = sub.add_parser("analyze", help="full pipeline + report")
    add_input(p, db=True)
    p.add_argument("--format", default="md", choices=["md", "json", "html", "tsv", "vcf"])
    p.add_argument("--out", help="write report to this file")
    p.add_argument("--filter", dest="filter_expr", help="filter expression")
    p.set_defaults(func=cmd_analyze)

    p = sub.add_parser("stats", help="cohort statistics as JSON")
    add_input(p); p.set_defaults(func=cmd_stats)

    p = sub.add_parser("filter", help="filter variants")
    add_input(p)
    p.add_argument("--expression", help="e.g. 'qual >= 30 and af < 0.01'")
    p.add_argument("--min-qual", type=float)
    p.add_argument("--max-af", type=float)
    p.add_argument("--pass-only", action="store_true")
    p.add_argument("--gene", action="append")
    p.add_argument("--impact", action="append", choices=["HIGH", "MODERATE", "LOW", "MODIFIER"])
    p.set_defaults(func=cmd_filter)

    p = sub.add_parser("annotate", help="ranked annotations as JSON")
    add_input(p); p.set_defaults(func=cmd_annotate)

    p = sub.add_parser("pgx", help="pharmacogenomic phenotype")
    p.add_argument("gene", help=f"one of {supported_genes()}")
    p.add_argument("diplotype", help="e.g. *1/*4")
    p.add_argument("--drug")
    p.set_defaults(func=cmd_pgx)

    p = sub.add_parser("hw", help="Hardy-Weinberg equilibrium test")
    p.add_argument("hom_ref", type=int); p.add_argument("het", type=int)
    p.add_argument("hom_alt", type=int)
    p.set_defaults(func=cmd_hw)

    p = sub.add_parser("pedigree", help="Mendelian / inheritance checks")
    add_input(p); p.add_argument("--ped", help="PED file (default: demo pedigree)")
    p.set_defaults(func=cmd_pedigree)

    p = sub.add_parser("init-db", help="analyze and persist to SQLite")
    add_input(p, db=True); p.set_defaults(func=cmd_init_db)

    p = sub.add_parser("query", help="query a SQLite store")
    p.add_argument("--db", required=True)
    p.add_argument("--gene"); p.add_argument("--classification")
    p.add_argument("--region", help="e.g. 17:41000000-41300000")
    p.add_argument("--limit", type=int, default=20)
    p.set_defaults(func=cmd_query)

    p = sub.add_parser("genes", help="list gene models")
    p.add_argument("--genes"); p.set_defaults(func=cmd_genes)

    p = sub.add_parser("demo", help="run the built-in demo")
    p.add_argument("--format", default="md", choices=["md", "json", "html", "tsv"])
    p.set_defaults(func=cmd_demo)
    return parser


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except GenomicsError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    except FileNotFoundError as exc:
        print(f"error: file not found: {exc.filename}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
