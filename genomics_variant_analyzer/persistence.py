"""SQLite persistence for variants, annotations, samples, and runs."""
from __future__ import annotations

import json
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

from .errors import NotFoundError, PersistenceError
from .models import Annotation, Classification, Consequence, Sample, Variant

_SCHEMA = """
CREATE TABLE IF NOT EXISTS variants (
    key TEXT PRIMARY KEY, chrom TEXT NOT NULL, pos INTEGER NOT NULL,
    ref TEXT NOT NULL, alt TEXT NOT NULL, vid TEXT, qual REAL,
    filter_status TEXT, info_json TEXT, genotypes_json TEXT
);
CREATE INDEX IF NOT EXISTS idx_variants_region ON variants(chrom, pos);
CREATE TABLE IF NOT EXISTS annotations (
    variant_key TEXT PRIMARY KEY REFERENCES variants(key),
    gene TEXT, consequence TEXT, impact TEXT, hgvs_c TEXT, hgvs_p TEXT,
    population_af REAL, score REAL, classification TEXT,
    criteria_json TEXT, payload_json TEXT
);
CREATE INDEX IF NOT EXISTS idx_ann_gene ON annotations(gene);
CREATE INDEX IF NOT EXISTS idx_ann_class ON annotations(classification);
CREATE TABLE IF NOT EXISTS samples (
    name TEXT PRIMARY KEY, sex TEXT, affected INTEGER,
    family_id TEXT, father TEXT, mother TEXT
);
CREATE TABLE IF NOT EXISTS runs (
    id INTEGER PRIMARY KEY AUTOINCREMENT, started_at TEXT, label TEXT,
    n_variants INTEGER, summary_json TEXT
);
"""


class VariantStore:
    def __init__(self, path: str | Path = ":memory:") -> None:
        self.path = str(path)
        try:
            self.conn = sqlite3.connect(self.path)
            self.conn.row_factory = sqlite3.Row
            self.conn.executescript(_SCHEMA)
            self.conn.commit()
        except sqlite3.Error as exc:
            raise PersistenceError(str(exc)) from exc

    def close(self) -> None:
        self.conn.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    # -- variants ---------------------------------------------------------
    def save_variants(self, variants, replace: bool = True) -> int:
        verb = "INSERT OR REPLACE" if replace else "INSERT OR IGNORE"
        rows = [(v.key, v.chrom, v.pos, v.ref, v.alt, v.vid, v.qual,
                 v.filter_status, json.dumps(v.info), json.dumps(v.genotypes))
                for v in variants]
        try:
            with self.conn:
                self.conn.executemany(
                    f"{verb} INTO variants VALUES (?,?,?,?,?,?,?,?,?,?)", rows)
        except sqlite3.Error as exc:
            raise PersistenceError(str(exc)) from exc
        return len(rows)

    def _row_to_variant(self, row) -> Variant:
        return Variant(chrom=row["chrom"], pos=row["pos"], ref=row["ref"],
                       alt=row["alt"], vid=row["vid"] or ".", qual=row["qual"],
                       filter_status=row["filter_status"] or "PASS",
                       info=json.loads(row["info_json"] or "{}"),
                       genotypes=json.loads(row["genotypes_json"] or "{}"))

    def get_variant(self, key: str) -> Variant:
        row = self.conn.execute("SELECT * FROM variants WHERE key=?", (key,)).fetchone()
        if row is None:
            raise NotFoundError(f"variant not found: {key}")
        return self._row_to_variant(row)

    def query_region(self, chrom: str, start: int, end: int) -> list[Variant]:
        rows = self.conn.execute(
            "SELECT * FROM variants WHERE chrom=? AND pos BETWEEN ? AND ? ORDER BY pos",
            (str(chrom), start, end)).fetchall()
        return [self._row_to_variant(r) for r in rows]

    def all_variants(self, limit: int | None = None) -> list[Variant]:
        sql = "SELECT * FROM variants ORDER BY chrom, pos"
        if limit:
            sql += f" LIMIT {int(limit)}"
        return [self._row_to_variant(r) for r in self.conn.execute(sql)]

    def delete_variant(self, key: str) -> bool:
        with self.conn:
            self.conn.execute("DELETE FROM annotations WHERE variant_key=?", (key,))
            cur = self.conn.execute("DELETE FROM variants WHERE key=?", (key,))
        return cur.rowcount > 0

    def count_variants(self) -> int:
        return self.conn.execute("SELECT COUNT(*) FROM variants").fetchone()[0]

    # -- annotations --------------------------------------------------------
    def save_annotations(self, annotations) -> int:
        rows = []
        for a in annotations:
            rows.append((a.variant_key, a.gene, a.consequence.value, a.impact.value,
                         a.hgvs_c, a.hgvs_p, a.population_af, a.score,
                         a.classification.value, json.dumps(a.acmg_criteria),
                         json.dumps(a.to_dict())))
        try:
            with self.conn:
                self.conn.executemany(
                    "INSERT OR REPLACE INTO annotations VALUES (?,?,?,?,?,?,?,?,?,?,?)", rows)
        except sqlite3.Error as exc:
            raise PersistenceError(str(exc)) from exc
        return len(rows)

    def annotations_for_gene(self, gene: str) -> list[dict]:
        rows = self.conn.execute(
            "SELECT payload_json FROM annotations WHERE gene=? ORDER BY score DESC",
            (gene,)).fetchall()
        return [json.loads(r[0]) for r in rows]

    def annotations_by_classification(self, classification: str) -> list[dict]:
        rows = self.conn.execute(
            "SELECT payload_json FROM annotations WHERE classification=? ORDER BY score DESC",
            (classification,)).fetchall()
        return [json.loads(r[0]) for r in rows]

    def top_scored(self, limit: int = 20) -> list[dict]:
        rows = self.conn.execute(
            "SELECT payload_json FROM annotations ORDER BY score DESC LIMIT ?",
            (int(limit),)).fetchall()
        return [json.loads(r[0]) for r in rows]

    # -- samples & runs -------------------------------------------------------
    def save_samples(self, samples) -> int:
        rows = [(s.name, s.sex, None if s.affected is None else int(s.affected),
                 s.family_id, s.father, s.mother) for s in samples]
        with self.conn:
            self.conn.executemany("INSERT OR REPLACE INTO samples VALUES (?,?,?,?,?,?)", rows)
        return len(rows)

    def all_samples(self) -> list[Sample]:
        out = []
        for r in self.conn.execute("SELECT * FROM samples ORDER BY name"):
            out.append(Sample(name=r["name"], sex=r["sex"] or "unknown",
                              affected=None if r["affected"] is None else bool(r["affected"]),
                              family_id=r["family_id"] or "", father=r["father"] or "0",
                              mother=r["mother"] or "0"))
        return out

    def record_run(self, label: str, n_variants: int, summary: dict) -> int:
        with self.conn:
            cur = self.conn.execute(
                "INSERT INTO runs (started_at, label, n_variants, summary_json) VALUES (?,?,?,?)",
                (datetime.now(timezone.utc).isoformat(), label, n_variants,
                 json.dumps(summary, default=str)))
        return cur.lastrowid

    def list_runs(self) -> list[dict]:
        return [{"id": r["id"], "started_at": r["started_at"], "label": r["label"],
                 "n_variants": r["n_variants"]}
                for r in self.conn.execute("SELECT * FROM runs ORDER BY id")]

    def stats(self) -> dict:
        return {
            "variants": self.count_variants(),
            "annotations": self.conn.execute("SELECT COUNT(*) FROM annotations").fetchone()[0],
            "samples": self.conn.execute("SELECT COUNT(*) FROM samples").fetchone()[0],
            "runs": self.conn.execute("SELECT COUNT(*) FROM runs").fetchone()[0],
            "path": self.path,
        }
