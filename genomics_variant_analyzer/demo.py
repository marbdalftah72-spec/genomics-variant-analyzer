"""Built-in demo dataset so every command works with zero setup."""
from __future__ import annotations

DEMO_VCF = """##fileformat=VCFv4.2
##reference=GRCh37
##INFO=<ID=AF,Number=A,Type=Float,Description="Population allele frequency">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\tMOTHER\tFATHER
17\t41209050\trs80357906\tC\tT\t99\tPASS\tAF=0.00002\tGT\t0/1\t0/0\t0/0
17\t41215050\t.\tG\tA\t88\tPASS\tAF=0.0001\tGT\t0/1\t0/1\t0/0
13\t32900100\t.\tA\tG\t75\tPASS\tAF=0.002\tGT\t0/1\t0/0\t0/1
13\t32900200\t.\tAT\tA\t92\tPASS\tAF=0.00001\tGT\t0/1\t0/1\t0/1
17\t7517500\t.\tC\tT\t95\tPASS\tAF=0.0003\tGT\t0/1\t0/0\t0/1
7\t117150100\t.\tATCT\tA\t97\tPASS\tAF=0.004\tGT\t0/1\t0/1\t0/0
11\t5247850\trs334\tT\tA\t99\tPASS\tAF=0.02\tGT\t0/1\t0/1\t0/1
7\t55100100\t.\tC\tT\t60\tPASS\tAF=0.11\tGT\t1/1\t0/1\t1/1
22\t42524050\t.\tG\tA\t70\tPASS\tAF=0.19\tGT\t0/1\t0/1\t0/0
1\t1234567\t.\tA\tG\t45\tPASS\tAF=0.31\tGT\t0/1\t0/0\t0/1
2\t2345678\t.\tC\tA\t30\tLowQual\tAF=0.45\tGT\t1/1\t1/1\t0/1
17\t41209500\t.\tG\tC\t82\tPASS\tAF=0.00005\tGT\t0/1\t0/0\t0/0
"""

DEMO_PED = """FAM1 PROBAND FATHER MOTHER 1 2
FAM1 FATHER 0 0 1 1
FAM1 MOTHER 0 0 2 1
"""

DEMO_FASTA = """>17 demo chromosome fragment
ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
TTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGGCCCC
>MT demo mitochondrial fragment
ATGACGTACGTAGCTAGCTAGCTACGATCGATCGATCGATCGATCGATCGATCGATCGA
"""


def demo_vcf_text() -> str:
    return DEMO_VCF


def demo_ped_text() -> str:
    return DEMO_PED
