"""Report generation: JSON, Markdown, HTML, and TSV renderings."""
from __future__ import annotations

import html
import json
from datetime import datetime, timezone

from .scoring import rank_variants
from .stats import cohort_summary


def build_report(variants, annotations, samples=None, title="Variant Analysis Report",
                 extra: dict | None = None) -> dict:
    ranked = rank_variants(annotations)
    ann_by_key = {a.variant_key: a for a in annotations}
    rows = []
    for ann in ranked:
        v = next((x for x in variants if x.key == ann.variant_key), None)
        row = ann.to_dict()
        if v is not None:
            row.update({"chrom": v.chrom, "pos": v.pos, "ref": v.ref, "alt": v.alt,
                        "qual": v.qual, "filter": v.filter_status,
                        "genotypes": dict(v.genotypes)})
        rows.append(row)
    report = {
        "title": title,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "summary": cohort_summary(variants, annotations, samples),
        "variants": rows,
        "disclaimer": ("Research/education tool. Classifications are heuristic "
                       "and are not a clinical diagnosis."),
    }
    if extra:
        report["extra"] = extra
    return report


def report_to_json(report: dict, indent: int = 2) -> str:
    return json.dumps(report, indent=indent, default=str)


def report_to_markdown(report: dict) -> str:
    s = report["summary"]
    lines = [f"# {report['title']}", "",
             f"Generated: {report['generated_at']}", "",
             f"Variants: **{s['n_variants']}**  |  PASS rate: {s['pass_rate']:.1%}  |  "
             f"Ti/Tv: {s['ti_tv']['ratio'] if s['ti_tv']['ratio'] is None else round(s['ti_tv']['ratio'], 2)}",
             "", "## Classifications", ""]
    for name, count in s.get("classifications", {}).items():
        lines.append(f"- {name}: {count}")
    lines += ["", "## Top variants", "",
              "| Variant | Gene | Consequence | HGVS p | AF | Score | Classification | Criteria |",
              "|---|---|---|---|---|---|---|---|"]
    for row in report["variants"][:50]:
        af = row.get("population_af")
        lines.append(
            f"| {row['variant_key']} | {row['gene'] or '-'} | {row['consequence']} "
            f"| {row['hgvs_p'] or '-'} | {'-' if af is None else f'{af:.2g}'} "
            f"| {row['score']:.3f} | {row['classification']} "
            f"| {', '.join(row['acmg_criteria']) or '-'} |")
    lines += ["", f"_{report['disclaimer']}_", ""]
    return "\n".join(lines)


def report_to_html(report: dict) -> str:
    s = report["summary"]
    esc = html.escape
    class_rows = "".join(
        f"<tr><td>{esc(str(k))}</td><td>{v}</td></tr>"
        for k, v in s.get("classifications", {}).items())
    variant_rows = []
    for row in report["variants"][:200]:
        af = row.get("population_af")
        variant_rows.append(
            "<tr>"
            f"<td>{esc(row['variant_key'])}</td><td>{esc(row['gene'] or '-')}</td>"
            f"<td>{esc(row['consequence'])}</td><td>{esc(row['impact'])}</td>"
            f"<td>{esc(row['hgvs_p'] or '-')}</td>"
            f"<td>{'-' if af is None else format(af, '.2g')}</td>"
            f"<td>{row['score']:.3f}</td><td>{esc(row['classification'])}</td>"
            f"<td>{esc(', '.join(row['acmg_criteria']) or '-')}</td></tr>")
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>{esc(report['title'])}</title>
<style>
body{{font-family:system-ui,sans-serif;margin:2rem;color:#1a1a2e}}
table{{border-collapse:collapse;margin:1rem 0}}
th,td{{border:1px solid #ccc;padding:.35rem .6rem;text-align:left;font-size:.9rem}}
th{{background:#eef}}
</style></head><body>
<h1>{esc(report['title'])}</h1>
<p>Generated: {esc(report['generated_at'])} &middot; Variants: {s['n_variants']}
&middot; PASS rate: {s['pass_rate']:.1%}</p>
<h2>Classifications</h2>
<table><tr><th>Classification</th><th>Count</th></tr>{class_rows}</table>
<h2>Variants (ranked)</h2>
<table><tr><th>Variant</th><th>Gene</th><th>Consequence</th><th>Impact</th>
<th>HGVS p</th><th>Pop AF</th><th>Score</th><th>Classification</th><th>ACMG</th></tr>
{''.join(variant_rows)}</table>
<p><em>{esc(report['disclaimer'])}</em></p>
</body></html>
"""


def render_report(report: dict, fmt: str) -> str:
    fmt = fmt.lower()
    if fmt == "json":
        return report_to_json(report)
    if fmt in ("md", "markdown"):
        return report_to_markdown(report)
    if fmt == "html":
        return report_to_html(report)
    raise ValueError(f"unknown report format: {fmt!r} (use json, md, html)")
