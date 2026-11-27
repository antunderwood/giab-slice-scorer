"""Rebuild the synthetic fixtures in tests/test-files/ (stdlib only, fixed seed).

The reference is a random 300 bp contig named chr20 (NOT GRCh38). Variants are
placed by design (see README.md); REF/ALT come from the reference text, and
the neighbourhood of each indel is overwritten so it cannot be shifted.
"""

import random
from pathlib import Path

OUT = Path(__file__).parent / "test-files"
LEN = 300
rnd = random.Random(1)
ref = [rnd.choice("ACGT") for _ in range(LEN + 1)]  # index = 1-based position; ref[0] unused
ref[0] = ""


def put(pos: int, seq: str) -> None:
    for i, b in enumerate(seq):
        ref[pos + i] = b


put(80, "CGTA")  # anchor 80=C, deleted 81-82=GT, next 83=A
put(99, "CAAAAAAG")  # T5: anchor C at 99, homopolymer A at 100-105, G at 106
put(130, "CG")  # T6: insertion TT after anchor C at 130, next base G
put(200, "ACG")  # Q2: anchor A at 200, deleted C at 201, next G at 202
seq = "".join(ref[1:])

OUT.mkdir(exist_ok=True)
(OUT / "ref.fa").write_text(">chr20\n" + "\n".join(seq[i : i + 60] for i in range(0, LEN, 60)) + "\n")
(OUT / "ref.fa.fai").write_text(f"chr20\t{LEN}\t7\t60\t61\n")
(OUT / "confident.bed").write_text("chr20\t0\t250\n")  # positions 1-250; 280 is outside


def alt(pos: int) -> str:
    return next(b for b in "ACGT" if b != ref[pos])


def snv(pos):
    return pos, ref[pos], alt(pos)


def dele(pos, k):  # delete k bases after anchor at pos
    return pos, seq[pos - 1 : pos + k], seq[pos - 1]


def ins(pos, s):
    return pos, ref[pos], ref[pos] + s


HEAD = (
    '##fileformat=VCFv4.2\n##FILTER=<ID=LowQual,Description="low">\n'
    f"##contig=<ID=chr20,length={LEN}>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n"
)


def write(name, sample, rows):
    lines = [HEAD.format(sample)]
    for (pos, r, a), gt, flt in sorted(rows):
        lines.append(f"chr20\t{pos}\t.\t{r}\t{a}\t50\t{flt}\t.\tGT\t{gt}\n")
    (OUT / name).write_text("".join(lines))


truth = [
    (snv(20), "0/1", "PASS"),  # T1 TP
    (snv(40), "1/1", "PASS"),  # T2 query het: genotype mismatch
    (snv(60), "0/1", "PASS"),  # T3 missing from query: FN
    (dele(80, 2), "0/1", "PASS"),  # T4 TP indel
    (ins(99, "A"), "0/1", "PASS"),  # T5 left-aligned insertion in A-run
    (ins(130, "TT"), "0/1", "PASS"),  # T6 missing from query: FN indel
    (snv(280), "0/1", "PASS"),  # T7 outside BED, in both files
]
query = [
    (snv(5), "0/1", "PASS"),  # Q5 before the truth window: unassessed (UNK), not an FP
    (snv(20), "0/1", "PASS"),  # T1
    (snv(40), "0/1", "PASS"),  # T2 het vs truth hom
    ((105, "A", "AA"), "0/1", "PASS"),  # T5 right-shifted: same haplotype
    (dele(80, 2), "0/1", "PASS"),  # T4
    (snv(170), "0/1", "PASS"),  # Q1 FP SNV
    (dele(200, 1), "0/1", "PASS"),  # Q2 FP indel
    (snv(220), "0/1", "LowQual"),  # Q3 non-PASS, excluded
    (snv(240), "0/1", "PASS"),  # Q4 FP SNV (makes SNP precision differ from recall)
    (snv(280), "0/1", "PASS"),  # T7
]
write("truth.vcf", "TRUTH", truth)
write("query.vcf", "QUERY", query)
# Edge inputs (ticket 05): header-only query, and SNV-only truth/query (no indels at all)
write("empty_query.vcf", "QUERY", [])
write("snv_truth.vcf", "TRUTH", [(snv(20), "0/1", "PASS"), (snv(60), "0/1", "PASS")])
write("snv_query.vcf", "QUERY", [(snv(20), "0/1", "PASS"), (snv(40), "0/1", "PASS")])
write("allfp_query.vcf", "QUERY", [(snv(40), "0/1", "PASS")])  # with snv_truth: every call wrong
write("indel_fp_query.vcf", "QUERY", [(dele(40, 1), "0/1", "PASS")])  # with snv_truth: an indel FP, no indel truth
(OUT / "expected_counts.tsv").write_text(
    "type\ttruth_tp\ttruth_fn\tquery_tp\tquery_fp\tquery_unk\tfp_gt\nSNP\t1\t2\t1\t3\t2\t1\nINDEL\t2\t1\t2\t1\t0\t0\n"
)
