"""Variant filtering: programmatic predicates plus a small expression DSL.

DSL examples:
    qual >= 30 and af < 0.01
    consequence == missense_variant or impact == HIGH
    gene in (BRCA1, BRCA2) and not classification == Benign
Fields: chrom pos qual af score gene consequence impact classification
        type filter aa_ref aa_alt grantham
"""
from __future__ import annotations

import re

from .errors import FilterSyntaxError
from .models import Annotation, Variant

FIELDS = {"chrom", "pos", "qual", "af", "score", "gene", "consequence",
          "impact", "classification", "type", "filter", "grantham",
          "aa_ref", "aa_alt"}
_TOKEN_RE = re.compile(
    r"\s*(?:(?P<op>>=|<=|==|!=|>|<)|(?P<lp>\()|(?P<rp>\))|(?P<comma>,)"
    r"|(?P<string>'[^']*'|\"[^\"]*\")|(?P<number>-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)"
    r"|(?P<word>[A-Za-z_][A-Za-z0-9_\-]*))")


def _tokenize(expr: str) -> list[tuple[str, str]]:
    tokens, pos = [], 0
    while pos < len(expr):
        if expr[pos].isspace():
            pos += 1
            continue
        m = _TOKEN_RE.match(expr, pos)
        if not m or m.end() == pos:
            raise FilterSyntaxError(f"unexpected character {expr[pos]!r} at {pos}")
        pos = m.end()
        kind = m.lastgroup
        tokens.append((kind, m.group(kind)))
    tokens.append(("eof", ""))
    return tokens


class _Parser:
    def __init__(self, tokens):
        self.tokens, self.i = tokens, 0

    def peek(self):
        return self.tokens[self.i]

    def next(self):
        tok = self.tokens[self.i]
        self.i += 1
        return tok

    def expect(self, kind, value=None):
        tok = self.next()
        if tok[0] != kind or (value is not None and tok[1].lower() != value):
            raise FilterSyntaxError(f"expected {value or kind}, got {tok[1]!r}")
        return tok

    def parse(self):
        node = self.parse_or()
        if self.peek()[0] != "eof":
            raise FilterSyntaxError(f"trailing tokens: {self.peek()[1]!r}")
        return node

    def parse_or(self):
        node = self.parse_and()
        while self.peek()[0] == "word" and self.peek()[1].lower() == "or":
            self.next()
            node = ("or", node, self.parse_and())
        return node

    def parse_and(self):
        node = self.parse_unary()
        while self.peek()[0] == "word" and self.peek()[1].lower() == "and":
            self.next()
            node = ("and", node, self.parse_unary())
        return node

    def parse_unary(self):
        if self.peek()[0] == "word" and self.peek()[1].lower() == "not":
            self.next()
            return ("not", self.parse_unary())
        if self.peek()[0] == "lp":
            self.next()
            node = self.parse_or()
            self.expect("rp")
            return node
        return self.parse_comparison()

    def parse_comparison(self):
        kind, value = self.next()
        if kind != "word" or value.lower() not in FIELDS:
            raise FilterSyntaxError(f"expected a field name {sorted(FIELDS)}, got {value!r}")
        field_name = value.lower()
        kind, value = self.next()
        if kind == "word" and value.lower() == "in":
            self.expect("lp")
            items = [self.parse_value()]
            while self.peek()[0] == "comma":
                self.next()
                items.append(self.parse_value())
            self.expect("rp")
            return ("in", field_name, items)
        if kind != "op":
            raise FilterSyntaxError(f"expected comparison operator, got {value!r}")
        return ("cmp", field_name, value, self.parse_value())

    def parse_value(self):
        kind, value = self.next()
        if kind == "number":
            return float(value) if "." in value or "e" in value.lower() else int(value)
        if kind == "string":
            return value[1:-1]
        if kind == "word":
            return value
        raise FilterSyntaxError(f"expected a value, got {value!r}")


def _field_value(field_name: str, variant: Variant, ann: Annotation | None):
    if field_name == "chrom":
        return variant.chrom
    if field_name == "pos":
        return variant.pos
    if field_name == "qual":
        return variant.qual
    if field_name == "af":
        if ann is not None and ann.population_af is not None:
            return ann.population_af
        return variant.allele_frequency()
    if field_name == "type":
        return variant.variant_type.value
    if field_name == "filter":
        return variant.filter_status
    if ann is None:
        return None
    return {
        "score": ann.score, "gene": ann.gene,
        "consequence": ann.consequence.value, "impact": ann.impact.value,
        "classification": ann.classification.value, "grantham": ann.grantham,
        "aa_ref": ann.aa_ref, "aa_alt": ann.aa_alt,
    }.get(field_name)


def _evaluate(node, variant, ann) -> bool:
    kind = node[0]
    if kind == "and":
        return _evaluate(node[1], variant, ann) and _evaluate(node[2], variant, ann)
    if kind == "or":
        return _evaluate(node[1], variant, ann) or _evaluate(node[2], variant, ann)
    if kind == "not":
        return not _evaluate(node[1], variant, ann)
    if kind == "in":
        actual = _field_value(node[1], variant, ann)
        return actual is not None and any(
            str(actual).lower() == str(item).lower() for item in node[2])
    _, field_name, op, expected = node
    actual = _field_value(field_name, variant, ann)
    if actual is None:
        return False
    if isinstance(expected, (int, float)) and isinstance(actual, (int, float)):
        left, right = float(actual), float(expected)
    else:
        left, right = str(actual).lower(), str(expected).lower()
    return {"==": left == right, "!=": left != right, ">": left > right,
            "<": left < right, ">=": left >= right, "<=": left <= right}[op]


class FilterExpression:
    """Compiled filter expression, reusable across variant sets."""

    def __init__(self, expression: str) -> None:
        if not expression or not expression.strip():
            raise FilterSyntaxError("empty filter expression")
        self.expression = expression
        self._ast = _Parser(_tokenize(expression)).parse()

    def matches(self, variant: Variant, ann: Annotation | None = None) -> bool:
        return _evaluate(self._ast, variant, ann)

    def apply(self, variants, annotations=None) -> list:
        ann_by_key = {a.variant_key: a for a in (annotations or [])}
        return [v for v in variants if self.matches(v, ann_by_key.get(v.key))]

    def __repr__(self) -> str:
        return f"FilterExpression({self.expression!r})"


def filter_variants(variants, annotations=None, min_qual=None, max_af=None,
                    consequences=None, impacts=None, genes=None,
                    classifications=None, pass_only=False, expression=None) -> list:
    ann_by_key = {a.variant_key: a for a in (annotations or [])}
    compiled = FilterExpression(expression) if expression else None
    kept = []
    for v in variants:
        ann = ann_by_key.get(v.key)
        if pass_only and v.filter_status not in ("PASS", "."):
            continue
        if min_qual is not None and (v.qual is None or v.qual < min_qual):
            continue
        if max_af is not None:
            af = ann.population_af if ann and ann.population_af is not None else v.allele_frequency()
            if af is not None and af > max_af:
                continue
        if consequences and (ann is None or ann.consequence.value not in consequences):
            continue
        if impacts and (ann is None or ann.impact.value not in impacts):
            continue
        if genes and (ann is None or ann.gene.upper() not in {g.upper() for g in genes}):
            continue
        if classifications and (ann is None or ann.classification.value not in classifications):
            continue
        if compiled and not compiled.matches(v, ann):
            continue
        kept.append(v)
    return kept


def deduplicate(variants) -> list:
    seen, out = set(), []
    for v in variants:
        if v.key not in seen:
            seen.add(v.key)
            out.append(v)
    return out


def intersect(left, right) -> list:
    right_keys = {v.key for v in right}
    return [v for v in left if v.key in right_keys]


def difference(left, right) -> list:
    right_keys = {v.key for v in right}
    return [v for v in left if v.key not in right_keys]


def union(left, right) -> list:
    return deduplicate(list(left) + list(right))
