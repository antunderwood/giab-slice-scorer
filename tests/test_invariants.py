"""Rules that must always hold (spec section 3, rules 1 and 2). Expected values are hand-worked.

Inline VCFs are tiny and hand-written (any data policy).
"""

import logging
import math
from pathlib import Path

import pytest

from truth_compare import HappyError, Row, format_summary
from truth_compare.invariants import TruthCounts, check_rule1, check_summary_tsv, count_truth_records
from truth_compare.region import Interval

NAN = math.nan


def vcf(path: Path, records: list[tuple[int, str, str, str]]) -> Path:
    """records: (POS, REF, ALT, FILTER) on chr1."""
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=1000>", '##FILTER=<ID=LowQual,Description="x">']
    lines += ['##FORMAT=<ID=GT,Number=1,Type=String,Description="g">']
    lines += ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]
    lines += [f"chr1\t{p}\t.\t{r}\t{a}\t50\t{f}\t.\tGT\t0/1" for p, r, a, f in records]
    path.write_text("\n".join(lines) + "\n")
    return path


def test_count_truth_records_by_type(tmp_path):
    # Hand-worked, region chr1 [0, 50): POS 10 SNV and POS 50 SNV (0-based start 49, inside) -> snp 2;
    # POS 20 AT>A and POS 30 A>AT -> indel 2; POS 40 A>C,G (multi-allelic) and POS 45 AT>CG (MNP) -> other 2.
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
    assert count_truth_records(t, [Interval("chr1", 0, 50)]) == TruthCounts(snp=2, indel=2, other=2)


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
    assert count_truth_records(t, region) == TruthCounts(snp=2, indel=0, other=0)


def test_count_star_alt_is_other(tmp_path):
    t = vcf(tmp_path / "t.vcf", [(10, "A", "*", "PASS")])
    assert count_truth_records(t, [Interval("chr1", 0, 50)]) == TruthCounts(snp=0, indel=0, other=1)


def test_count_ref_equal_alt_is_not_a_snv(tmp_path):
    # a degenerate record (ALT equal to REF) is not a variant: counted as other, never as a SNV
    t = vcf(tmp_path / "t.vcf", [(10, "A", "A", "PASS")])
    assert count_truth_records(t, [Interval("chr1", 0, 50)]) == TruthCounts(snp=0, indel=0, other=1)


def row(tp: int, fn: int) -> Row:
    return Row(tp, fn, 0, 0, 0, 0, NAN, NAN, NAN)


def summary(snp: tuple[int, int], indel: tuple[int, int]) -> dict[str, Row]:
    return {"SNP": row(*snp), "INDEL": row(*indel)}


def test_rule1_exact_when_all_records_simple():
    result = check_rule1(summary((1, 2), (2, 1)), TruthCounts(snp=3, indel=3, other=0))
    assert result["mode"] == "exact" and result["SNP"] == {"observed": 3, "simple": 3}


def test_rule1_result_reports_bounds_mode():
    result = check_rule1(summary((3, 2), (2, 3)), TruthCounts(snp=3, indel=3, other=2))
    assert result["mode"] == "bounds" and result["other"] == 2 and result["above_upper"] == []
    result = check_rule1(summary((4, 2), (2, 1)), TruthCounts(snp=3, indel=3, other=2))
    assert result["above_upper"] == ["SNP"]


@pytest.mark.parametrize("snp", [(1, 3), (1, 1)])  # tampered by +1 and -1
def test_rule1_tampered_count_raises(snp):
    with pytest.raises(HappyError, match="SNP"):
        check_rule1(summary(snp, (2, 1)), TruthCounts(snp=3, indel=3, other=0))


def test_rule1_zero_filled_type_row_raises():
    with pytest.raises(HappyError, match="INDEL"):
        check_rule1(summary((1, 2), (0, 0)), TruthCounts(snp=3, indel=3, other=0))


def test_rule1_bounds_when_non_simple_records_present():
    counts = TruthCounts(snp=3, indel=3, other=2)
    check_rule1(summary((1, 2), (2, 1)), counts)  # lower bound met exactly
    check_rule1(summary((3, 2), (2, 3)), counts)  # at upper bound 3 + 2
    with pytest.raises(HappyError, match="SNP"):
        check_rule1(summary((1, 1), (2, 1)), counts)  # below the lower bound: dropped records


def test_rule1_above_upper_bound_only_warns(caplog):
    with caplog.at_level(logging.WARNING, logger="truth_compare"):
        check_rule1(summary((4, 2), (2, 1)), TruthCounts(snp=3, indel=3, other=2))  # 6 > 3 + 2
    assert "SNP" in caplog.text and "above" in caplog.text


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
