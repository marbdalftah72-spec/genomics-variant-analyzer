import unittest

from genomics_variant_analyzer.api import VariantAnalyzer
from genomics_variant_analyzer.demo import DEMO_VCF
from genomics_variant_analyzer.fasta import ReferenceGenome, parse_fasta
from genomics_variant_analyzer.filtering import (
    FilterExpression, deduplicate, difference, filter_variants, intersect, union)
from genomics_variant_analyzer.errors import FilterSyntaxError
from genomics_variant_analyzer.models import Variant
from genomics_variant_analyzer.population import (
    PopulationDatabase, expected_carrier_frequency, fst, hardy_weinberg,
    linkage_disequilibrium)
from genomics_variant_analyzer.stats import (
    case_control_enrichment, cohort_summary, fisher_exact, gene_burden,
    sample_stats, transition_transversion_ratio)


class TestPopulation(unittest.TestCase):
    def test_hw_equilibrium(self):
        result = hardy_weinberg(81, 18, 1)  # p=0.1 exactly in equilibrium
        self.assertAlmostEqual(result["alt_af"], 0.1)
        self.assertAlmostEqual(result["chi2"], 0.0, places=6)
        self.assertTrue(result["in_equilibrium"])

    def test_hw_disequilibrium(self):
        result = hardy_weinberg(50, 0, 50)
        self.assertFalse(result["in_equilibrium"])
        self.assertGreater(result["inbreeding_f"], 0.9)

    def test_population_database(self):
        db = PopulationDatabase()
        db.add("1:100:A>G", "global", 10, 1000)
        db.add("1:100:A>G", "EUR", 20, 1000)
        self.assertAlmostEqual(db.af("1:100:A>G"), 0.01)
        self.assertAlmostEqual(db.max_pop_af("1:100:A>G"), 0.02)
        self.assertIsNone(db.af("9:9:A>G"))
        pops = db.populations("1:100:A>G")
        lo, hi = pops["global"]["ci95"]
        self.assertLess(lo, 0.01)
        self.assertGreater(hi, 0.01)

    def test_fst(self):
        self.assertAlmostEqual(fst(0.5, 0.5), 0.0)
        self.assertGreater(fst(0.1, 0.9), 0.5)

    def test_ld_perfect(self):
        result = linkage_disequilibrium({"AB": 50, "Ab": 0, "aB": 0, "ab": 50})
        self.assertAlmostEqual(result["r2"], 1.0)
        self.assertAlmostEqual(abs(result["D_prime"]), 1.0)

    def test_carrier_frequency(self):
        result = expected_carrier_frequency(0.01)
        self.assertAlmostEqual(result["carrier_het"], 0.0198)
        self.assertAlmostEqual(result["hom_alt"], 0.0001)


class TestStats(unittest.TestCase):
    def setUp(self):
        self.result = VariantAnalyzer().analyze_text(DEMO_VCF)

    def test_ti_tv(self):
        variants = [Variant("1", 1, "A", "G"), Variant("1", 2, "C", "T"),
                    Variant("1", 3, "A", "C")]
        result = transition_transversion_ratio(variants)
        self.assertEqual((result["transitions"], result["transversions"]), (2, 1))
        self.assertAlmostEqual(result["ratio"], 2.0)

    def test_cohort_summary(self):
        s = self.result["summary"]
        self.assertEqual(s["n_variants"], 12)
        self.assertIn("classifications", s)
        self.assertIn("PROBAND", s["samples"])

    def test_sample_stats(self):
        stats = sample_stats(self.result["variants"], ["PROBAND"])
        self.assertEqual(stats["PROBAND"]["het"] + stats["PROBAND"]["hom_alt"]
                         + stats["PROBAND"]["hom_ref"], 12)

    def test_fisher_exact_strong_association(self):
        result = fisher_exact(20, 80, 2, 98)
        self.assertLess(result["p_value"], 0.001)
        self.assertGreater(result["odds_ratio"], 5)

    def test_fisher_exact_null(self):
        result = fisher_exact(10, 90, 10, 90)
        self.assertGreater(result["p_value"], 0.9)

    def test_case_control(self):
        result = case_control_enrichment(30, 100, 5, 100)
        self.assertAlmostEqual(result["case_rate"], 0.3)
        self.assertLess(result["p_value"], 0.01)

    def test_gene_burden_sorted(self):
        rows = gene_burden(self.result["annotations"])
        scores = [r["score_sum"] for r in rows]
        self.assertEqual(scores, sorted(scores, reverse=True))


class TestFiltering(unittest.TestCase):
    def setUp(self):
        self.result = VariantAnalyzer().analyze_text(DEMO_VCF)
        self.variants = self.result["variants"]
        self.anns = self.result["annotations"]

    def test_expression_basic(self):
        kept = FilterExpression("qual >= 90 and af < 0.01").apply(self.variants, self.anns)
        self.assertTrue(kept)
        self.assertTrue(all(v.qual >= 90 for v in kept))

    def test_expression_or_not_parens(self):
        expr = FilterExpression("(gene == BRCA1 or gene == BRCA2) and not impact == MODIFIER")
        kept = expr.apply(self.variants, self.anns)
        ann = {a.variant_key: a for a in self.anns}
        self.assertTrue(all(ann[v.key].gene in ("BRCA1", "BRCA2") for v in kept))

    def test_expression_in_list(self):
        kept = FilterExpression("chrom in (17, 13)").apply(self.variants, self.anns)
        self.assertTrue(all(v.chrom in ("17", "13") for v in kept))
        self.assertGreater(len(kept), 0)

    def test_expression_syntax_errors(self):
        for bad in ["qual >> 3", "nonsense == 1", "qual >=", "", "(qual > 3"]:
            with self.assertRaises(FilterSyntaxError, msg=bad):
                FilterExpression(bad)

    def test_programmatic_filters(self):
        kept = filter_variants(self.variants, self.anns, pass_only=True, min_qual=90)
        self.assertTrue(all(v.qual >= 90 and v.filter_status == "PASS" for v in kept))
        by_gene = filter_variants(self.variants, self.anns, genes=["brca1"])
        self.assertEqual(len(by_gene), 3)

    def test_set_operations(self):
        a = [Variant("1", 1, "A", "G"), Variant("1", 2, "A", "G")]
        b = [Variant("1", 2, "A", "G"), Variant("1", 3, "A", "G")]
        self.assertEqual(len(intersect(a, b)), 1)
        self.assertEqual(len(difference(a, b)), 1)
        self.assertEqual(len(union(a, b)), 3)
        self.assertEqual(len(deduplicate(a + a)), 2)


class TestFasta(unittest.TestCase):
    def test_parse_and_fetch(self):
        genome = ReferenceGenome.from_fasta(">1 desc\nACGTACGT\nACGT\n>X\nTTTT\n")
        self.assertEqual(genome.length("1"), 12)
        self.assertEqual(genome.fetch("1", 2, 5), "CGTA")
        self.assertEqual(genome.fetch("chrX", 1, 4, strand="-"), "AAAA")
        self.assertTrue(genome.check_ref(Variant("1", 1, "ACG", "A")))
        self.assertFalse(genome.check_ref(Variant("1", 1, "TTT", "A")))

    def test_parse_errors(self):
        with self.assertRaises(Exception):
            parse_fasta("ACGT without header")
        with self.assertRaises(Exception):
            parse_fasta(">1\nACGT\n>1\nTTTT\n")

    def test_stats(self):
        genome = ReferenceGenome({"1": "GGCC", "2": "AATT"})
        stats = genome.stats()
        self.assertEqual(stats["total_length"], 8)
        self.assertAlmostEqual(stats["chromosomes"]["1"]["gc"], 1.0)


if __name__ == "__main__":
    unittest.main()
