import unittest

from genomics_variant_analyzer.annotation import (
    GeneIndex, annotate_variants, builtin_gene_index, predict_consequence)
from genomics_variant_analyzer.models import (
    Classification, Consequence, Gene, Impact, Variant)
from genomics_variant_analyzer.scoring import (
    combine_criteria, detect_criteria, frequency_score, rank_variants,
    score_annotation)
from genomics_variant_analyzer.utils import (
    codon_to_aa, gc_content, grantham_distance, reverse_complement, translate,
    find_orfs)

GENE = Gene("TEST1", "1", 1000, 2000, "+", "NM_TEST",
            exon_starts=(1000, 1500), exon_ends=(1200, 2000),
            cds_start=1000, cds_end=2000)
# CDS: ATG GCT TTT GGT ... (M A F G) then Ala codons
CDS = "ATGGCTTTTGGT" + "GCT" * 40


class TestUtils(unittest.TestCase):
    def test_reverse_complement(self):
        self.assertEqual(reverse_complement("ACGT"), "ACGT")
        self.assertEqual(reverse_complement("AAAAC"), "GTTTT")

    def test_gc_and_translate(self):
        self.assertAlmostEqual(gc_content("GGCCAT"), 4 / 6)
        self.assertEqual(translate("ATGGCTTAA"), "MA*")
        self.assertEqual(codon_to_aa("TGG"), "W")

    def test_grantham(self):
        self.assertEqual(grantham_distance("L", "I"), 5)
        self.assertEqual(grantham_distance("C", "W"), 215)
        self.assertEqual(grantham_distance("A", "A"), 0)
        self.assertIsNone(grantham_distance("A", "*"))

    def test_find_orfs(self):
        seq = "GGG" + "ATG" + "GCT" * 12 + "TAA" + "GGG"
        orfs = find_orfs(seq, min_length=30)
        self.assertTrue(any(o["strand"] == "+" for o in orfs))


class TestAnnotation(unittest.TestCase):
    def test_intergenic(self):
        ann = predict_consequence(Variant("1", 50, "A", "G"), None)
        self.assertEqual(ann.consequence, Consequence.INTERGENIC)
        self.assertEqual(ann.impact, Impact.MODIFIER)

    def test_intron_and_splice(self):
        intron = predict_consequence(Variant("1", 1350, "A", "G"), GENE)
        self.assertEqual(intron.consequence, Consequence.INTRON)
        splice = predict_consequence(Variant("1", 1201, "A", "G"), GENE)
        self.assertEqual(splice.consequence, Consequence.SPLICE_DONOR)
        self.assertEqual(splice.impact, Impact.HIGH)

    def test_missense_with_cds(self):
        # c.4 G>A: GCT(Ala) -> ACT(Thr)
        ann = predict_consequence(Variant("1", 1003, "G", "A"), GENE, CDS)
        self.assertEqual(ann.consequence, Consequence.MISSENSE)
        self.assertEqual(ann.hgvs_c, "c.4G>A")
        self.assertEqual(ann.hgvs_p, "p.Ala2Thr")
        self.assertEqual(ann.grantham, 58)

    def test_synonymous_with_cds(self):
        # c.6 T>C: GCT -> GCC, both Ala
        ann = predict_consequence(Variant("1", 1005, "T", "C"), GENE, CDS)
        self.assertEqual(ann.consequence, Consequence.SYNONYMOUS)
        self.assertEqual(ann.hgvs_p, "p.Ala2=")

    def test_nonsense_with_cds(self):
        # c.8 T>A: TTT(Phe) -> TAT is Tyr; use c.7 T>A? TTT->ATT Ile.
        # Codon 4 GGT(Gly): c.10 G>T -> TGT Cys. Instead craft stop:
        # codon 3 TTT, change c.9 T>A -> TTA Leu. Use CDS2 with CAG.
        cds = "ATGCAG" + "GCT" * 20
        ann = predict_consequence(Variant("1", 1003, "C", "T"), GENE, cds)
        self.assertEqual(ann.consequence, Consequence.NONSENSE)
        self.assertEqual(ann.hgvs_p, "p.Gln2Ter")

    def test_frameshift_and_inframe(self):
        fs = predict_consequence(Variant("1", 1100, "AT", "A"), GENE)
        self.assertEqual(fs.consequence, Consequence.FRAMESHIFT)
        inframe = predict_consequence(Variant("1", 1100, "ATCT", "A"), GENE)
        self.assertEqual(inframe.consequence, Consequence.INFRAME_DEL)

    def test_gene_index_overlap_and_nearest(self):
        index = GeneIndex([GENE])
        self.assertEqual(len(index.overlapping("1", 1100)), 1)
        self.assertEqual(len(index.overlapping("1", 500)), 0)
        gene, dist = index.nearest("1", 500)
        self.assertEqual((gene.symbol, dist), ("TEST1", 500))
        self.assertEqual(index.by_symbol("test1").symbol, "TEST1")

    def test_builtin_genes_and_annotate(self):
        index = builtin_gene_index()
        self.assertIsNotNone(index.by_symbol("BRCA1"))
        anns = annotate_variants([Variant("17", 41209050, "C", "T")], index)
        self.assertEqual(anns[0].gene, "BRCA1")


class TestScoring(unittest.TestCase):
    def test_frequency_score_ordering(self):
        self.assertGreater(frequency_score(0.00001), frequency_score(0.01))
        self.assertEqual(frequency_score(0.2), 0.0)
        self.assertGreater(frequency_score(None), 0.5)

    def test_score_high_impact_rare_beats_common_synonymous(self):
        rare = predict_consequence(Variant("1", 1100, "AT", "A", qual=90), GENE)
        rare.population_af = 0.00001
        common = predict_consequence(Variant("1", 1005, "T", "C", qual=90), GENE, CDS)
        common.population_af = 0.3
        s_rare = score_annotation(rare, Variant("1", 1100, "AT", "A", qual=90))
        s_common = score_annotation(common, Variant("1", 1005, "T", "C", qual=90))
        self.assertGreater(s_rare, s_common)
        self.assertTrue(0 <= s_common <= 1 and 0 <= s_rare <= 1)

    def test_acmg_combinations(self):
        self.assertEqual(combine_criteria(["BA1"]), Classification.BENIGN)
        self.assertEqual(combine_criteria(["PVS1", "PS2"]), Classification.PATHOGENIC)
        self.assertEqual(combine_criteria(["PS1", "PS2"]), Classification.PATHOGENIC)
        self.assertEqual(combine_criteria(["PVS1", "PM2"]),
                         Classification.LIKELY_PATHOGENIC)
        self.assertEqual(combine_criteria(["PM1", "PM2", "PM3"]),
                         Classification.LIKELY_PATHOGENIC)
        self.assertEqual(combine_criteria(["BP4", "BP7"]),
                         Classification.LIKELY_BENIGN)
        self.assertEqual(combine_criteria(["PM2"]), Classification.VUS)
        # conflicting strong evidence
        self.assertEqual(combine_criteria(["PVS1", "PS1", "BS1", "BP1"]),
                         Classification.VUS)

    def test_acmg_unknown_criterion(self):
        with self.assertRaises(Exception):
            combine_criteria(["XX9"])

    def test_detect_criteria_common_is_ba1(self):
        ann = predict_consequence(Variant("1", 1100, "A", "G"), GENE)
        ann.population_af = 0.2
        self.assertIn("BA1", detect_criteria(ann, Variant("1", 1100, "A", "G")))

    def test_ranking(self):
        from genomics_variant_analyzer.models import Annotation
        a = Annotation("1:1:A>G", score=0.9, classification=Classification.VUS)
        b = Annotation("1:2:A>G", score=0.1, classification=Classification.PATHOGENIC)
        self.assertEqual(rank_variants([a, b])[0].variant_key, "1:2:A>G")


if __name__ == "__main__":
    unittest.main()
