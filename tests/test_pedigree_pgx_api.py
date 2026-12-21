import json
import tempfile
import unittest
from pathlib import Path

from genomics_variant_analyzer import VariantAnalyzer, __version__
from genomics_variant_analyzer.cli import main as cli_main
from genomics_variant_analyzer.demo import DEMO_PED, DEMO_VCF
from genomics_variant_analyzer.errors import NotFoundError, ValidationError
from genomics_variant_analyzer.models import Variant
from genomics_variant_analyzer.pedigree import (
    inheritance_pattern, mendelian_errors, parse_ped, recurrence_risk)
from genomics_variant_analyzer.persistence import VariantStore
from genomics_variant_analyzer.pharmacogenomics import (
    activity_score, drug_guidance, phenotype, pgx_panel)
from genomics_variant_analyzer.report import build_report, render_report


class TestPedigree(unittest.TestCase):
    def test_parse_ped(self):
        ped = parse_ped(DEMO_PED)
        self.assertEqual(len(ped.members), 3)
        self.assertEqual(ped.members["PROBAND"].sex, "male")
        self.assertTrue(ped.members["PROBAND"].affected)
        self.assertEqual(len(ped.founders()), 2)
        self.assertEqual(ped.validate(), [])

    def test_mendelian_error_detected(self):
        ped = parse_ped(DEMO_PED)
        # Child hom-alt but neither parent carries the alt.
        v = Variant("1", 100, "A", "G",
                    genotypes={"PROBAND": "1/1", "MOTHER": "0/0", "FATHER": "0/0"})
        errors = mendelian_errors([v], ped)
        self.assertEqual(len(errors), 1)
        ok = Variant("1", 100, "A", "G",
                     genotypes={"PROBAND": "0/1", "MOTHER": "0/1", "FATHER": "0/0"})
        self.assertEqual(mendelian_errors([ok], ped), [])

    def test_de_novo_pattern(self):
        ped = parse_ped(DEMO_PED)
        v = Variant("17", 100, "A", "G",
                    genotypes={"PROBAND": "0/1", "MOTHER": "0/0", "FATHER": "0/0"})
        result = inheritance_pattern(v, ped)
        self.assertEqual(result["de_novo_candidates"], ["PROBAND"])
        self.assertEqual(result["best_pattern"], "de_novo")

    def test_recurrence_risk(self):
        self.assertEqual(recurrence_risk("AR")["affected_child"], 0.25)
        self.assertEqual(recurrence_risk("AD")["affected_child"], 0.5)
        with self.assertRaises(ValidationError):
            recurrence_risk("mitochondrial-ish")


class TestPgx(unittest.TestCase):
    def test_cyp2d6_phenotypes(self):
        self.assertEqual(phenotype("CYP2D6", "*1/*1")["phenotype"], "normal metabolizer")
        self.assertEqual(phenotype("CYP2D6", "*4/*4")["phenotype"], "poor metabolizer")
        self.assertEqual(phenotype("CYP2D6", "*1xN/*1")["phenotype"],
                         "ultrarapid metabolizer")
        self.assertAlmostEqual(activity_score("CYP2D6", "*1/*10"), 1.25)

    def test_cyp2c19_and_tpmt(self):
        self.assertEqual(phenotype("CYP2C19", "*2/*2")["phenotype"], "poor metabolizer")
        self.assertEqual(phenotype("CYP2C19", "*17/*17")["phenotype"],
                         "ultrarapid metabolizer")
        self.assertEqual(phenotype("TPMT", "*1/*3A")["phenotype"],
                         "intermediate metabolizer")

    def test_drug_guidance_and_panel(self):
        result = drug_guidance("CYP2C19", "*2/*2", "clopidogrel")
        self.assertIn("clopidogrel", result["drug"])
        panel = pgx_panel({"CYP2D6": "*1/*4", "DPYD": "*1/*1"})
        self.assertEqual(len(panel), 2)
        with self.assertRaises(ValidationError):
            drug_guidance("CYP2D6", "*99/*1")
        with self.assertRaises(ValidationError):
            phenotype("CYP2D6", "not-a-diplotype")


class TestPersistence(unittest.TestCase):
    def setUp(self):
        self.result = VariantAnalyzer().analyze_text(DEMO_VCF)

    def test_store_roundtrip(self):
        store = VariantStore(":memory:")
        store.save_variants(self.result["variants"])
        store.save_annotations(self.result["annotations"])
        self.assertEqual(store.count_variants(), 12)
        region = store.query_region("17", 41000000, 42000000)
        self.assertEqual(len(region), 3)
        self.assertTrue(store.annotations_for_gene("BRCA1"))
        self.assertTrue(store.top_scored(3))
        run_id = store.record_run("test", 12, self.result["summary"])
        self.assertEqual(store.list_runs()[0]["id"], run_id)
        store.close()

    def test_store_not_found_and_delete(self):
        store = VariantStore(":memory:")
        store.save_variants(self.result["variants"])
        key = self.result["variants"][0].key
        self.assertEqual(store.get_variant(key).key, key)
        self.assertTrue(store.delete_variant(key))
        with self.assertRaises(NotFoundError):
            store.get_variant(key)
        store.close()

    def test_store_file_persists(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "v.db"
            analyzer = VariantAnalyzer(store=VariantStore(path))
            result = analyzer.analyze_text(DEMO_VCF)
            saved = analyzer.save(result, label="file-test")
            self.assertEqual(saved["store"]["variants"], 12)
            reopened = VariantStore(path)
            self.assertEqual(reopened.count_variants(), 12)
            reopened.close()


class TestApiAndReport(unittest.TestCase):
    def test_full_pipeline(self):
        analyzer = VariantAnalyzer()
        result = analyzer.analyze_text(DEMO_VCF)
        self.assertEqual(len(result["variants"]), 12)
        # BRCA2 frameshift, AF 1e-5: PVS1 + PM2 + PP3 -> Pathogenic
        self.assertEqual(result["ranked"][0].classification.value, "Pathogenic")
        kept = analyzer.filter(result, expression="impact == HIGH")
        self.assertEqual(len(kept), 1)

    def test_report_formats(self):
        result = VariantAnalyzer().analyze_text(DEMO_VCF)
        report = result["report"]
        parsed = json.loads(render_report(report, "json"))
        self.assertEqual(parsed["summary"]["n_variants"], 12)
        md = render_report(report, "md")
        self.assertIn("# Variant Analysis Report", md)
        self.assertIn("BRCA2", md)
        html_text = render_report(report, "html")
        self.assertIn("<table>", html_text)
        self.assertIn("disclaimer", report)

    def test_html_escapes_title(self):
        result = VariantAnalyzer().analyze_text(DEMO_VCF)
        report = build_report(result["variants"], result["annotations"],
                              title="<script>alert(1)</script>")
        self.assertNotIn("<script>alert", render_report(report, "html"))

    def test_export_files(self):
        analyzer = VariantAnalyzer()
        result = analyzer.analyze_text(DEMO_VCF)
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("r.json", "r.md", "r.html", "r.tsv", "r.vcf"):
                path = analyzer.export_report(result, Path(tmp) / name)
                self.assertTrue(path.exists() and path.stat().st_size > 0, name)

    def test_pedigree_via_api(self):
        analyzer = VariantAnalyzer()
        result = analyzer.analyze_text(DEMO_VCF)
        check = analyzer.check_pedigree(result, DEMO_PED)
        self.assertEqual(check["problems"], [])
        self.assertIn("mendelian_errors", check)

    def test_version(self):
        self.assertEqual(__version__, "1.0.0")


class TestCli(unittest.TestCase):
    def test_cli_demo_and_pgx_and_hw(self):
        self.assertEqual(cli_main(["demo", "--format", "json"]), 0)
        self.assertEqual(cli_main(["pgx", "CYP2D6", "*1/*1"]), 0)
        self.assertEqual(cli_main(["hw", "81", "18", "1"]), 0)

    def test_cli_analyze_export_and_query(self):
        with tempfile.TemporaryDirectory() as tmp:
            vcf_path = Path(tmp) / "in.vcf"
            vcf_path.write_text(DEMO_VCF)
            out = Path(tmp) / "report.md"
            db = Path(tmp) / "v.db"
            self.assertEqual(cli_main(
                ["analyze", str(vcf_path), "--out", str(out), "--db", str(db)]), 0)
            self.assertTrue(out.exists())
            self.assertEqual(cli_main(["query", "--db", str(db), "--gene", "BRCA1"]), 0)
            self.assertEqual(cli_main(
                ["filter", str(vcf_path), "--expression", "qual >= 90"]), 0)

    def test_cli_error_code(self):
        self.assertEqual(cli_main(["pgx", "NOPE", "*1/*1"]), 2)


if __name__ == "__main__":
    unittest.main()
