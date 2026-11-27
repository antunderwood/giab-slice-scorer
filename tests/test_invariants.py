"""Rules that must always hold (spec section 3, rules 1 and 2). Expected values are hand-worked.

Inline VCFs are tiny and hand-written (any data policy).
"""

import math
from pathlib import Path

import pytest

from truth_compare import HappyError, Row, format_summary
from truth_compare.invariants import TruthCounts, check_rule1, check_summary_tsv, count_truth_records
from truth_compare.region import Interval

NAN = math.nan


def vcf(path: Path, records: list[tuple], contigs=("chr1",)) -> Path:
    """records: (POS, REF, ALT, FILTER) or (POS, REF, ALT, FILTER, GT) on chr1 (GT defaults to 0/1)."""
    lines = ["##fileformat=VCFv4.2", '##FILTER=<ID=LowQual,Description="x">']
    lines += [f"##contig=<ID={c},length=1000>" for c in contigs]
    lines += ['##FORMAT=<ID=GT,Number=1,Type=String,Description="g">']
    lines += ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]
    for rec in records:
        p, r, a, f, *gt = rec
        lines.append(f"chr1\t{p}\t.\t{r}\t{a}\t50\t{f}\t.\tGT\t{gt[0] if gt else '0/1'}")
    path.write_text("\n".join(lines) + "\n")
    return path


REGION50 = [Interval("chr1", 0, 50)]


def test_count_truth_records_by_type(tmp_path):
    # Hand-worked (exact rule signed off 2026-11-27), region chr1 [0, 50), all GT 0/1:
    # POS 10 A>C, POS 40 A>C,G (called allele C only) and POS 45 AT>CG (MNP, same length as REF), POS 50 A>C
    # (0-based start 49, inside) -> snp 4; POS 20 AT>A and POS 30 A>AT -> indel 2.
    # Not counted: POS 51 (start 50, outside), POS 60, POS 15 (LowQual).
    t = vcf(
        tmp_path / "t.vcf",
        [
            (10, "A", "C", "PASS"),
            (15, "A", "C", "LowQual"),
            (20, "AT", "A", "PASS"),
            (30, "A", "AT", "PASS"),
            (40, "A", "C,G", "PASS"),
            (45, "AT", "CG", "PASS"),
            (50, "A", "C", "PASS"),
            (51, "A", "C", "PASS"),
            (60, "A", "C", "PASS"),
        ],
    )
    assert count_truth_records(t, REGION50) == TruthCounts(snp=4, indel=2)


def test_count_types_a_multi_allelic_record_by_its_called_alleles(tmp_path):
    # Hand-worked: ALT C,AT at POS 10 GT 1/2 (both called, one changes length) -> indel; at POS 20 GT 0/1 (only C called)
    # -> snp; at POS 30 GT 0/2 (only AT called) -> indel. Each record counts once.
    t = vcf(
        tmp_path / "t.vcf",
        [(10, "A", "C,AT", "PASS", "1/2"), (20, "A", "C,AT", "PASS", "0/1"), (30, "A", "C,AT", "PASS", "0/2")],
    )
    assert count_truth_records(t, REGION50) == TruthCounts(snp=1, indel=2)


def test_count_needs_a_called_non_reference_allele(tmp_path):
    # Hand-worked: 0/0 and ./. are not counted; 1/1 and haploid 1 are; ALT equal to REF is not a non-reference allele.
    t = vcf(
        tmp_path / "t.vcf",
        [
            (10, "A", "C", "PASS", "0/0"),
            (20, "A", "C", "PASS", "./."),
            (30, "A", "C", "PASS", "1/1"),
            (40, "A", "C", "PASS", "1"),
            (45, "A", "A", "PASS", "0/1"),
        ],
    )
    assert count_truth_records(t, REGION50) == TruthCounts(snp=2, indel=0, uncalled=3)  # 0/0, ./. and ALT equal to REF


def test_count_uses_ref_span_overlap_not_the_start(tmp_path):
    # Hand-worked, region chr1 [10, 20): deletion POS 8 REF 4 bases (0-based 7 to 11) overlaps -> yes, anchor outside;
    # deletion POS 19 REF 4 bases (18 to 22) crosses the end -> yes; deletion POS 3 REF 4 bases (2 to 6) -> no;
    # SNV POS 21 (20 to 21) -> no. So indel 2, snp 0.
    t = vcf(
        tmp_path / "t.vcf",
        [(3, "ACGT", "A", "PASS"), (8, "ACGT", "A", "PASS"), (19, "ACGT", "A", "PASS"), (21, "A", "C", "PASS")],
    )
    assert count_truth_records(t, [Interval("chr1", 10, 20)]) == TruthCounts(snp=0, indel=2)


def test_count_merges_overlapping_region_intervals(tmp_path):
    # Hand-worked: region [10, 100) and [20, 30) overlap; an SNV at POS 51 (start 50) is inside and must be counted once.
    t = vcf(tmp_path / "t.vcf", [(51, "A", "C", "PASS")])
    region = [Interval("chr1", 10, 100), Interval("chr1", 20, 30)]
    assert count_truth_records(t, region) == TruthCounts(snp=1, indel=0)


def test_count_record_spanning_two_intervals_counts_once(tmp_path):
    # Hand-worked: a 20-base deletion at POS 15 (0-based 14 to 34) overlaps both [10, 20) and [30, 40): one record.
    t = vcf(tmp_path / "t.vcf", [(15, "A" * 20, "A", "PASS")])
    region = [Interval("chr1", 10, 20), Interval("chr1", 30, 40)]
    assert count_truth_records(t, region) == TruthCounts(snp=0, indel=1)


def test_count_interval_lookup_boundaries(tmp_path):
    # Hand-worked, region chr1 [10, 20) and [30, 40): POS 5 (before) no; POS 11 (start 10 = interval start) yes;
    # POS 25 (gap) no; POS 40 (start 39) yes; POS 41 (start 40 = interval end) no; chr2 record (no interval) no.
    t = tmp_path / "t.vcf"
    t.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##contig=<ID=chr2,length=1000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        + "".join(f"{c}\t{p}\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n" for c, p in
                  [("chr1", 5), ("chr1", 11), ("chr1", 25), ("chr1", 40), ("chr1", 41), ("chr2", 10)])
    )  # fmt: skip
    region = [Interval("chr1", 30, 40), Interval("chr1", 10, 20)]  # unsorted on purpose
    assert count_truth_records(t, region) == TruthCounts(snp=2, indel=0)


def row(tp: int, fn: int) -> Row:
    return Row(tp, fn, 0, 0, 0, 0, NAN, NAN, NAN)


def summary(snp: tuple[int, int], indel: tuple[int, int]) -> dict[str, Row]:
    return {"SNP": row(*snp), "INDEL": row(*indel)}


def test_rule1_exact_and_result_for_provenance():
    result = check_rule1(summary((1, 2), (2, 1)), TruthCounts(snp=3, indel=3, uncalled=2))
    assert result["SNP"] == {"observed": 3, "expected": 3} and result["INDEL"] == {"observed": 3, "expected": 3}
    assert result["uncalled_in_region"] == 2
    assert result["definition"].startswith("ref-span overlap") and "ticket 09" in result["definition"]


@pytest.mark.parametrize("snp", [(1, 3), (1, 1)])  # tampered by +1 and -1
def test_rule1_tampered_count_raises(snp):
    with pytest.raises(HappyError, match="SNP"):
        check_rule1(summary(snp, (2, 1)), TruthCounts(snp=3, indel=3))


def test_rule1_zero_filled_type_row_raises():
    with pytest.raises(HappyError, match="INDEL"):
        check_rule1(summary((1, 2), (0, 0)), TruthCounts(snp=3, indel=3))


def tsv(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


HEAD = "type\ttruth_tp\ttruth_fn\tquery_tp\tquery_fp\tquery_unk\tfp_gt\trecall\tprecision\tf1\n"


OK_INDEL = "INDEL\t0\t0\t0\t0\t0\t0\tNA\tNA\tNA\n"


def test_rule2_valid_file_passes(tmp_path):
    # Hand-worked: SNP 1,2,1,3: recall 1/3, precision 1/4, F1 2/7; INDEL 0,0,0,0: all NA
    s = HEAD + f"SNP\t1\t2\t1\t3\t2\t1\t{1 / 3!r}\t0.25\t{2 / 7!r}\nINDEL\t0\t0\t0\t0\t0\t0\tNA\tNA\tNA\n"
    check_summary_tsv(tsv(tmp_path / "s.tsv", s))


def test_rule2_empty_query_case_passes(tmp_path):
    # recall 0/3 = 0.0, precision NA (no assessed calls), F1 0.0 (exactly one NA)
    check_summary_tsv(
        tsv(tmp_path / "s.tsv", HEAD + "SNP\t0\t3\t0\t0\t0\t0\t0.0\tNA\t0.0\nINDEL\t0\t3\t0\t0\t0\t0\t0.0\tNA\t0.0\n")
    )


@pytest.mark.parametrize(
    "line",
    [
        "SNP\t1\t2\t1\t3\t2\t1\t0.5\t0.25\t0.2857142857142857",  # recall tampered (should be 1/3)
        "SNP\t1\t2\t1\t3\t2\t1\tNA\t0.25\t0.2857142857142857",  # NA where the denominator is not zero
        "SNP\t0\t0\t0\t0\t0\t0\t0.0\tNA\tNA",  # a number where the denominator is zero
        "SNP\t0\t3\t0\t0\t0\t0\t0.0\tNA\tNA",  # F1 NA although exactly one rate is NA (should be 0.0)
    ],
)
def test_rule2_tampered_file_raises(tmp_path, line):
    with pytest.raises(HappyError, match="SNP"):
        check_summary_tsv(tsv(tmp_path / "s.tsv", HEAD + line + "\n" + OK_INDEL))


def test_rule2_accepts_what_format_summary_writes(tmp_path):
    rows = {
        "SNP": Row(1, 2, 1, 3, 2, 1, 1 / 3, 1 / 4, 2 / 7),
        "INDEL": Row(0, 0, 0, 0, 0, 0, NAN, NAN, NAN),
    }
    path = tsv(tmp_path / "s.tsv", format_summary(rows))
    check_summary_tsv(path)  # the written file passes
