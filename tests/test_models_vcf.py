import gzip
import tempfile
import unittest
from pathlib import Path

from genomics_variant_analyzer.errors import ParseError, ValidationError
from genomics_variant_analyzer.models import Variant, VariantType, Zygosity
from genomics_variant_analyzer.validation import validate_variant, validate_genotype
from genomics_variant_analyzer.vcf_parser import parse_vcf, write_vcf, variants_to_tsv
from genomics_variant_analyzer.demo import DEMO_VCF

VCF = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t100\trs1\tA\tG\t50\tPASS\tAF=0.1;DP=30\tGT:DP\t0/1:30\t1/1:28
1\t200\t.\tAT\tA\t40\tPASS\t.\tGT\t0/1\t0/0
1\t300\t.\tA\tAT\t40\tPASS\t.\tGT\t0/1\t./.
1\t400\t.\tA\tG,T\t40\tPASS\t.\tGT\t1/2\t0/2
"""


class TestModels(unittest.TestCase):
    def test_snv_type_and_transition(self):
        v = Variant("1", 10, "A", "G")
        self.assertEqual(v.variant_type, VariantType.SNV)
        self.assertTrue(v.is_transition)
        self.assertFalse(v.is_transversion)

    def test_transversion(self):
        self.assertTrue(Variant("1", 10, "A", "C").is_transversion)

    def test_indel_types(self):
        self.assertEqual(Variant("1", 10, "A", "AT").variant_type, VariantType.INSERTION)
        self.assertEqual(Variant("1", 10, "AT", "A").variant_type, VariantType.DELETION)
        self.assertEqual(Variant("1", 10, "AT", "GC").variant_type, VariantType.MNV)

    def test_zygosity(self):
        v = Variant("1", 10, "A", "G", genotypes={"a": "0/1", "b": "1/1", "c": "0/0", "d": "./.", "e": "1"})
        self.assertEqual(v.zygosity("a"), Zygosity.HET)
        self.assertEqual(v.zygosity("b"), Zygosity.HOM_ALT)
        self.assertEqual(v.zygosity("c"), Zygosity.HOM_REF)
        self.assertEqual(v.zygosity("d"), Zygosity.NO_CALL)
        self.assertEqual(v.zygosity("e"), Zygosity.HEMIZYGOUS)
        self.assertEqual(v.zygosity("missing"), Zygosity.NO_CALL)

    def test_allele_frequency_from_genotypes(self):
        v = Variant("1", 10, "A", "G", genotypes={"a": "0/1", "b": "1/1"})
        self.assertAlmostEqual(v.allele_frequency(), 0.75)

    def test_allele_frequency_fallback_info(self):
        v = Variant("1", 10, "A", "G", info={"AF": 0.05})
        self.assertAlmostEqual(v.allele_frequency(), 0.05)

    def test_key_and_roundtrip(self):
        v = Variant("17", 100, "C", "T", qual=9.5)
        self.assertEqual(v.key, "17:100:C>T")
        self.assertEqual(Variant.from_dict(v.to_dict()).key, v.key)


class TestValidation(unittest.TestCase):
    def test_normalizes_chrom_and_case(self):
        v = validate_variant(Variant("chrX", 5, "a", "g"))
        self.assertEqual((v.chrom, v.ref, v.alt), ("X", "A", "G"))

    def test_rejects_bad_chrom(self):
        with self.assertRaises(ValidationError):
            validate_variant(Variant("chrZ", 5, "A", "G"))

    def test_rejects_ref_equals_alt(self):
        with self.assertRaises(ValidationError):
            validate_variant(Variant("1", 5, "A", "A"))

    def test_rejects_bad_position_and_allele(self):
        with self.assertRaises(ValidationError):
            validate_variant(Variant("1", 0, "A", "G"))
        with self.assertRaises(ValidationError):
            validate_variant(Variant("1", 5, "A", "Z"))

    def test_genotype_validation(self):
        self.assertEqual(validate_genotype("0|1"), "0|1")
        with self.assertRaises(ValidationError):
            validate_genotype("0/2", n_alts=1)
        with self.assertRaises(ValidationError):
            validate_genotype("het")


class TestVcfParser(unittest.TestCase):
    def test_parse_basic(self):
        vcf = parse_vcf(VCF)
        self.assertEqual(vcf.samples, ["S1", "S2"])
        # multi-allelic row splits into two
        self.assertEqual(len(vcf.variants), 5)
        first = vcf.variants[0]
        self.assertEqual(first.chrom, "1")
        self.assertEqual(first.info["DP"], 30)
        self.assertEqual(first.genotypes["S1"], "0/1")

    def test_multiallelic_genotype_remap(self):
        vcf = parse_vcf(VCF)
        split = [v for v in vcf.variants if v.pos == 400]
        self.assertEqual(len(split), 2)
        self.assertEqual(split[0].genotypes["S1"], "1/.")
        self.assertEqual(split[1].genotypes["S1"], "./1")
        self.assertEqual(split[1].genotypes["S2"], "0/1")

    def test_demo_vcf_parses(self):
        vcf = parse_vcf(DEMO_VCF)
        self.assertEqual(len(vcf.variants), 12)
        self.assertEqual(vcf.samples, ["PROBAND", "MOTHER", "FATHER"])

    def test_parse_error_line_number(self):
        bad = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\tnotanint\t.\tA\tG\t.\tPASS\t.\n"
        with self.assertRaises(ParseError) as ctx:
            parse_vcf(bad)
        self.assertEqual(ctx.exception.line_no, 2)

    def test_write_and_reparse_roundtrip(self):
        vcf = parse_vcf(DEMO_VCF)
        text = write_vcf(vcf.variants, vcf.samples)
        again = parse_vcf(text)
        self.assertEqual([v.key for v in again.variants], [v.key for v in vcf.variants])
        self.assertEqual(again.samples, vcf.samples)

    def test_gzip_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x.vcf.gz"
            with gzip.open(path, "wt") as fh:
                fh.write(DEMO_VCF)
            self.assertEqual(len(parse_vcf(path).variants), 12)

    def test_tsv_export(self):
        vcf = parse_vcf(DEMO_VCF)
        tsv = variants_to_tsv(vcf.variants)
        self.assertEqual(len(tsv.strip().splitlines()), 13)
        self.assertIn("chrom\tpos", tsv)


if __name__ == "__main__":
    unittest.main()
