"""Edge inputs (ticket 05). Expected values are hand-worked and signed off (tests/test-files/README.md)."""

import math
from pathlib import Path

import pysam
import pytest

from truth_compare import HappyError, compare, format_summary, parse_summary
from truth_compare.region import derive_region

FILES = Path(__file__).parent / "test-files"
NAN = math.nan
HEAD = "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,METRIC.Recall,METRIC.Precision,METRIC.F1_Score,FP.gt"


def write_csv(path: Path, rows: list[str]) -> Path:
    path.write_text("\n".join([HEAD, *[r + ",0" for r in rows]]) + "\n")
    return path


def same(a: float, b: float) -> bool:
    return (math.isnan(a) and math.isnan(b)) or a == pytest.approx(b, abs=1e-12)


def check_row(row, counts: tuple[int, int, int, int], rates: tuple[float, float, float]) -> None:
    assert (row.truth_tp, row.truth_fn, row.query_tp, row.query_fp) == counts
    assert all(same(a, b) for a, b in zip((row.recall, row.precision, row.f1), rates)), (row, rates)


def test_parse_missing_type_row_is_zero_counts_with_na(tmp_path):
    p = write_csv(tmp_path / "s.csv", ["SNP,PASS,2,1,1,2,1,0,0.5,0.5,0.5"])
    s = parse_summary(p)
    check_row(s["SNP"], (1, 1, 1, 1), (0.5, 0.5, 0.5))
    check_row(s["INDEL"], (0, 0, 0, 0), (NAN, NAN, NAN))


def test_parse_no_pass_rows_raises(tmp_path):
    with pytest.raises(HappyError, match="PASS"):
        parse_summary(write_csv(tmp_path / "s.csv", ["SNP,ALL,2,1,1,2,1,0,0.5,0.5,0.5"]))


def test_parse_empty_query_rows_give_na_precision_and_zero_f1(tmp_path):
    # hap.py reports precision 0.0 and an empty F1 for 0/0; our rule: precision NA, F1 0 (exactly one rate NA).
    rows = ["SNP,PASS,3,0,3,0,0,0,0.0,0.0,", "INDEL,PASS,3,0,3,0,0,0,0.0,0.0,"]
    s = parse_summary(write_csv(tmp_path / "s.csv", rows))
    for t in ("SNP", "INDEL"):
        check_row(s[t], (0, 3, 0, 0), (0.0, NAN, 0.0))


def test_parse_present_all_zero_row_is_na(tmp_path):
    rows = ["SNP,PASS,0,0,0,0,0,0,,,", "INDEL,PASS,0,0,0,0,0,0,,,"]
    s = parse_summary(write_csv(tmp_path / "s.csv", rows))
    check_row(s["SNP"], (0, 0, 0, 0), (NAN, NAN, NAN))


def test_parse_recall_na_with_fp_gives_precision_zero_and_f1_zero(tmp_path):
    # Hand-worked: no truth variants, 2 query FPs -> recall NA, precision 0/2 = 0, F1 0. hap.py reports recall 0.0.
    rows = ["SNP,PASS,0,0,0,2,2,0,0.0,0.0,", "INDEL,PASS,3,2,1,3,1,0,0.666667,0.666667,0.666667"]
    check_row(parse_summary(write_csv(tmp_path / "s.csv", rows))["SNP"], (0, 0, 0, 2), (NAN, 0.0, 0.0))


def test_parse_all_wrong_calls_accepts_empty_hap_py_f1(tmp_path):
    # observed: with recall = precision = 0 hap.py leaves F1 empty; ours is 0.0
    rows = ["SNP,PASS,2,0,2,1,1,0,0.0,0.0,", "INDEL,PASS,3,2,1,3,1,0,0.666667,0.666667,0.666667"]
    check_row(parse_summary(write_csv(tmp_path / "s.csv", rows))["SNP"], (0, 2, 0, 1), (0.0, 0.0, 0.0))


def test_parse_undefined_rate_with_nonzero_hap_py_value_raises(tmp_path):
    rows = ["SNP,PASS,3,0,3,0,0,0,0.0,0.7,", "INDEL,PASS,3,2,1,3,1,0,0.666667,0.666667,0.666667"]
    with pytest.raises(HappyError, match="SNP"):
        parse_summary(write_csv(tmp_path / "s.csv", rows))


def test_parse_defined_nonzero_rate_with_empty_hap_py_value_raises(tmp_path):
    rows = ["SNP,PASS,2,1,1,2,1,0,0.5,0.5,", "INDEL,PASS,3,2,1,3,1,0,0.666667,0.666667,0.666667"]
    with pytest.raises(HappyError, match="SNP"):
        parse_summary(write_csv(tmp_path / "s.csv", rows))


def test_parse_type_with_only_non_pass_row_raises(tmp_path):
    rows = ["SNP,PASS,2,1,1,2,1,0,0.5,0.5,0.5", "INDEL,ALL,3,2,1,3,1,0,0.666667,0.666667,0.666667"]
    with pytest.raises(HappyError, match="INDEL.*PASS"):
        parse_summary(write_csv(tmp_path / "s.csv", rows))


def test_parse_truncated_row_raises_happy_error(tmp_path):
    p = tmp_path / "s.csv"
    p.write_text(HEAD + "\nSNP,PASS,3,1\n")
    with pytest.raises(HappyError, match="SNP"):
        parse_summary(p)


def test_format_summary_writes_na(tmp_path):
    s = parse_summary(write_csv(tmp_path / "s.csv", ["SNP,PASS,2,1,1,2,1,0,0.5,0.5,0.5"]))
    line = format_summary(s).splitlines()[2].split("\t")
    assert line == ["INDEL", "0", "0", "0", "0", "0", "0", "NA", "NA", "NA"]


def test_parse_defined_rate_that_disagrees_with_hap_py_still_raises(tmp_path):
    with pytest.raises(HappyError, match="SNP"):
        parse_summary(write_csv(tmp_path / "s.csv", ["SNP,PASS,2,1,1,2,1,0,0.9,0.5,0.5"]))


def bgzip(src: Path, dst_dir: Path) -> Path:
    dst = dst_dir / (src.name + ".gz")
    pysam.tabix_compress(str(src), str(dst), force=True)  # no index on purpose: hap.py does not need one
    return dst


def vcf_with(tmp_path: Path, record: str) -> Path:
    p = tmp_path / "t.vcf"
    p.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        '##FILTER=<ID=LowQual,Description="x">\n##ALT=<ID=DEL,Description="d">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n" + record + "\n"
    )
    return p


def test_info_end_on_plain_truth_record_is_rejected(tmp_path):
    t = vcf_with(tmp_path, "chr1\t10\t.\tA\tC\t50\tPASS\tEND=500\tGT\t0/1")
    bed = tmp_path / "b.bed"
    bed.write_text("chr1\t0\t1000\n")
    with pytest.raises(HappyError, match=r"END.*chr1:10"):
        derive_region(t, bed)


def test_symbolic_non_pass_truth_record_is_ignored(tmp_path):
    # a non-PASS record never defines the window, so a symbolic one is harmless
    t = vcf_with(tmp_path, "chr1\t10\t.\tA\t<DEL>\t50\tLowQual\tEND=500\tGT\t0/1")
    t.write_text(t.read_text() + "chr1\t20\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n")
    bed = tmp_path / "b.bed"
    bed.write_text("chr1\t0\t1000\n")
    assert [(i.start, i.end) for i in derive_region(t, bed)] == [(19, 20)]


def test_symbolic_alt_in_truth_is_rejected(tmp_path):
    vcf = tmp_path / "t.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        '##ALT=<ID=DEL,Description="d">\n##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "chr1\t10\t.\tA\t<DEL>\t50\tPASS\tEND=500\tGT\t0/1\n"
    )
    bed = tmp_path / "b.bed"
    bed.write_text("chr1\t0\t100\n")
    with pytest.raises(HappyError, match=r"symbolic.*chr1:10"):
        derive_region(vcf, bed)


@pytest.mark.docker
def test_bgzip_inputs_without_index_match_plain_counts(tmp_path):
    t, q = bgzip(FILES / "truth.vcf", tmp_path), bgzip(FILES / "query.vcf", tmp_path)
    s = compare(t, q, FILES / "confident.bed", FILES / "ref.fa", tmp_path / "out")
    check_row(s["SNP"], (1, 2, 1, 3), (1 / 3, 1 / 4, 2 / 7))
    check_row(s["INDEL"], (2, 1, 2, 1), (2 / 3, 2 / 3, 2 / 3))


@pytest.mark.docker
def test_empty_query(tmp_path, caplog):
    caplog.set_level("WARNING", logger="truth_compare")
    s = compare(FILES / "truth.vcf", FILES / "empty_query.vcf", FILES / "confident.bed", FILES / "ref.fa", tmp_path)
    for t in ("SNP", "INDEL"):
        check_row(s[t], (0, 3, 0, 0), (0.0, NAN, 0.0))
    lines = (tmp_path / "summary.tsv").read_text().splitlines()
    assert lines[1:] == ["SNP\t0\t3\t0\t0\t0\t0\t0.0\tNA\t0.0", "INDEL\t0\t3\t0\t0\t0\t0\t0.0\tNA\t0.0"]
    assert "no assessed query calls" in caplog.text


@pytest.mark.docker
def test_snv_only_has_na_indel_row(tmp_path):
    s = compare(FILES / "snv_truth.vcf", FILES / "snv_query.vcf", FILES / "confident.bed", FILES / "ref.fa", tmp_path)
    check_row(s["SNP"], (1, 1, 1, 1), (0.5, 0.5, 0.5))
    check_row(s["INDEL"], (0, 0, 0, 0), (NAN, NAN, NAN))


@pytest.mark.docker
def test_all_wrong_calls(tmp_path):
    s = compare(FILES / "snv_truth.vcf", FILES / "allfp_query.vcf", FILES / "confident.bed", FILES / "ref.fa", tmp_path)
    check_row(s["SNP"], (0, 2, 0, 1), (0.0, 0.0, 0.0))
    check_row(s["INDEL"], (0, 0, 0, 0), (NAN, NAN, NAN))


@pytest.mark.docker
def test_indel_fp_without_indel_truth(tmp_path):
    s = compare(
        FILES / "snv_truth.vcf", FILES / "indel_fp_query.vcf", FILES / "confident.bed", FILES / "ref.fa", tmp_path
    )
    check_row(s["INDEL"], (0, 0, 0, 1), (NAN, 0.0, 0.0))
    check_row(s["SNP"], (0, 2, 0, 0), (0.0, NAN, 0.0))


def test_parse_reads_query_unk_and_fp_gt(tmp_path):
    p = tmp_path / "s.csv"
    p.write_text(
        HEAD + "\nSNP,PASS,3,1,2,6,3,2,0.333333,0.25,0.285714,2\nINDEL,PASS,3,2,1,3,1,0,0.666667,0.666667,0.666667,0\n"
    )
    s = parse_summary(p)
    assert (s["SNP"].query_unk, s["SNP"].fp_gt) == (2, 2)
    assert (s["INDEL"].query_unk, s["INDEL"].fp_gt) == (0, 0)


def test_parse_truth_total_must_equal_tp_plus_fn(tmp_path):
    rows = ["SNP,PASS,4,1,2,6,3,2,0.333333,0.25,0.285714", "INDEL,PASS,3,2,1,3,1,0,0.666667,0.666667,0.666667"]
    with pytest.raises(HappyError, match=r"SNP.*TRUTH\.TOTAL"):
        parse_summary(write_csv(tmp_path / "s.csv", rows))


def test_parse_warns_when_f1_is_zero_but_a_rate_is_positive(tmp_path, caplog):
    # truth TP 2 FN 1 -> recall 2/3, but no assessed query calls -> precision NA, F1 0: inconsistent typing
    rows = ["SNP,PASS,3,2,1,0,0,0,0.666667,,", "INDEL,PASS,3,2,1,3,1,0,0.666667,0.666667,0.666667"]
    with caplog.at_level("WARNING", logger="truth_compare"):
        s = parse_summary(write_csv(tmp_path / "s.csv", rows))
    assert s["SNP"].f1 == 0.0
    assert "SNP" in caplog.text and "F1" in caplog.text
