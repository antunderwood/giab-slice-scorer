"""Fail-fast VCF checks (ticket 09): truth half-calls, `*` alleles and duplicates; query duplicates and extra samples;
and the truth window ignoring records without a called non-reference allele. Inline VCFs, hand-written."""

from pathlib import Path

import pytest

from truth_compare import HappyError
from truth_compare.region import derive_region, truth_windows
from truth_compare.vcfchecks import check_query_vcf


def vcf(path: Path, rows: list[tuple], samples=("S",), contigs=("chr1",)) -> Path:
    """rows: (POS, REF, ALT, FILTER, GT...) one GT per sample (default 0/1), all on chr1 unless a contig is
    given as the first element of a longer tuple through `vcf_on`."""
    lines = ["##fileformat=VCFv4.2", '##FILTER=<ID=LowQual,Description="x">']
    lines += [f"##contig=<ID={c},length=1000>" for c in contigs]
    lines += ['##FORMAT=<ID=GT,Number=1,Type=String,Description="g">']
    lines += ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)]
    for pos, ref, alt, flt, *gts in rows:
        lines.append(f"chr1\t{pos}\t.\t{ref}\t{alt}\t50\t{flt}\t.\tGT\t" + "\t".join(gts or ["0/1"] * len(samples)))
    path.write_text("\n".join(lines) + "\n")
    return path


def bed(path: Path) -> Path:
    path.write_text("chr1\t0\t1000\n")
    return path


def test_truth_half_call_is_rejected(tmp_path):
    t = vcf(tmp_path / "t.vcf", [(10, "A", "C", "PASS"), (50, "A", "C", "PASS", "./1")])
    with pytest.raises(HappyError, match=r"chr1:50.*half-call"):
        truth_windows(t)


def test_fully_missing_truth_genotype_is_not_a_half_call(tmp_path):
    t = vcf(tmp_path / "t.vcf", [(10, "A", "C", "PASS"), (50, "A", "C", "PASS", "./.")])
    assert truth_windows(t) == {"chr1": (9, 10)}  # and the ./. record does not extend the window


def test_truth_without_a_sample_column_is_rejected(tmp_path):
    t = tmp_path / "t.vcf"
    t.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t10\t.\tA\tC\t50\tPASS\t.\n"
    )
    with pytest.raises(HappyError, match="no sample"):
        truth_windows(t)


def test_truth_star_allele_is_rejected(tmp_path):
    t = vcf(tmp_path / "t.vcf", [(10, "A", "C,*", "PASS", "1/2")])
    with pytest.raises(HappyError, match=r"'\*'.*chr1:10"):
        truth_windows(t)


def test_duplicate_truth_record_is_rejected(tmp_path):
    t = vcf(tmp_path / "t.vcf", [(10, "A", "C", "PASS"), (10, "A", "C", "PASS")])
    with pytest.raises(HappyError, match=r"duplicate.*chr1:10"):
        truth_windows(t)


def test_same_site_with_different_alleles_or_a_non_pass_copy_is_not_a_duplicate(tmp_path):
    t = vcf(tmp_path / "t.vcf", [(10, "A", "C", "PASS"), (10, "A", "G", "PASS"), (10, "A", "C", "LowQual")])
    assert truth_windows(t) == {"chr1": (9, 10)}


def test_truth_window_ignores_records_without_a_called_non_reference_allele(tmp_path):
    # Hand-worked: 0/1 at POS 10 defines the window start and end (9, 10); a trailing 0/0 at POS 90 must not widen it.
    t = vcf(tmp_path / "t.vcf", [(10, "A", "C", "PASS"), (90, "A", "C", "PASS", "0/0")])
    assert truth_windows(t) == {"chr1": (9, 10)}
    assert [(i.start, i.end) for i in derive_region(t, bed(tmp_path / "b.bed"))] == [(9, 10)]


def test_query_duplicate_is_rejected(tmp_path):
    q = vcf(tmp_path / "q.vcf", [(10, "A", "C", "PASS"), (10, "A", "C", "PASS")])
    with pytest.raises(HappyError, match=r"duplicate.*chr1:10"):
        check_query_vcf(q)


def test_query_non_pass_copy_is_not_a_duplicate(tmp_path):
    check_query_vcf(vcf(tmp_path / "q.vcf", [(10, "A", "C", "PASS"), (10, "A", "C", "LowQual")]))


def test_query_with_more_than_one_sample_is_rejected(tmp_path):
    q = vcf(tmp_path / "q.vcf", [(10, "A", "C", "PASS")], samples=("S1", "S2"))
    with pytest.raises(HappyError, match=r"2 samples \(first: S1\)"):
        check_query_vcf(q)


def test_query_with_one_sample_passes(tmp_path):
    check_query_vcf(vcf(tmp_path / "q.vcf", [(10, "A", "C", "PASS")]))


def test_query_unreadable_names_the_file(tmp_path):
    q = tmp_path / "q.vcf"
    q.write_text("not a vcf\n")
    with pytest.raises(HappyError, match=r"q\.vcf"):
        check_query_vcf(q)


def test_truth_half_call_message_is_vcf_style(tmp_path):
    t = vcf(tmp_path / "t.vcf", [(50, "A", "C", "PASS", "./1")])
    with pytest.raises(HappyError, match=r"\./1.*half-call or invalid allele index"):
        truth_windows(t)


def test_truth_gt_index_out_of_range_is_rejected(tmp_path):
    t = vcf(tmp_path / "t.vcf", [(50, "A", "C", "PASS", "0/3")])
    with pytest.raises(HappyError, match="half-call or invalid allele index"):
        truth_windows(t)


def test_truth_without_a_gt_field_is_rejected(tmp_path):
    t = tmp_path / "t.vcf"
    t.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchr1\t10\t.\tA\tC\t50\tPASS\t.\tDP\t7\n"
    )
    with pytest.raises(HappyError, match=r"no GT.*chr1:10"):
        truth_windows(t)


def test_truth_with_more_than_one_sample_is_rejected(tmp_path):
    t = vcf(tmp_path / "t.vcf", [(10, "A", "C", "PASS")], samples=("S1", "S2"))
    with pytest.raises(HappyError, match=r"truth VCF has 2 samples"):
        truth_windows(t)


def test_query_with_no_sample_is_rejected(tmp_path):
    q = tmp_path / "q.vcf"
    q.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t10\t.\tA\tC\t50\tPASS\t.\n"
    )
    with pytest.raises(HappyError, match=r"no sample"):
        check_query_vcf(q)


def test_query_sample_list_in_the_message_is_bounded(tmp_path):
    names = tuple(f"sample{i:04d}" for i in range(500))
    q = vcf(tmp_path / "q.vcf", [(10, "A", "C", "PASS")], samples=names)
    with pytest.raises(HappyError, match=r"500 samples") as e:
        check_query_vcf(q)
    assert len(str(e.value)) < 400 and "sample0499" not in str(e.value)


@pytest.mark.parametrize("which", ["truth", "query"])
def test_unsorted_input_is_rejected(tmp_path, which):
    f = vcf(tmp_path / "x.vcf", [(50, "A", "C", "PASS"), (10, "A", "C", "PASS")])
    check = truth_windows if which == "truth" else check_query_vcf
    with pytest.raises(HappyError, match=r"unsorted.*chr1:10.*chr1:50"):
        check(f)


def test_a_contig_that_reappears_is_unsorted(tmp_path):
    t = tmp_path / "t.vcf"
    t.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##contig=<ID=chr2,length=1000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        + "".join(f"{c}\t{p}\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n" for c, p in [("chr1", 10), ("chr2", 10), ("chr1", 20)])
    )  # fmt: skip
    with pytest.raises(HappyError, match=r"unsorted.*chr1"):
        truth_windows(t)


def test_duplicates_are_found_among_records_at_one_position_in_any_order(tmp_path):
    t = vcf(tmp_path / "t.vcf", [(10, "A", "C", "PASS"), (10, "A", "G", "PASS"), (10, "A", "C", "PASS")])
    with pytest.raises(HappyError, match=r"duplicate.*chr1:10"):
        truth_windows(t)
