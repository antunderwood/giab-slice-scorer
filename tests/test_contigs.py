"""Contig checks (ticket 03): errors are raised by compare() before any Docker call.

Cases A to J are hand-written and signed off (ticket 03 table). Inline fixtures are tiny, any data policy.
"""

import logging
from pathlib import Path

import pytest

from truth_compare import HappyError, compare
from truth_compare.contigs import check_contigs
from truth_compare.region import derive_region

FASTA_CONTIGS = {"chr1": 100, "chr2": 100}


def fasta(tmp_path: Path, contigs: dict[str, int]) -> Path:
    fa = tmp_path / "ref.fa"
    fa.write_text("".join(f">{c}\n{'A' * n}\n" for c, n in contigs.items()))
    offset, lines = 0, []
    for c, n in contigs.items():
        offset += len(c) + 2
        lines.append(f"{c}\t{n}\t{offset}\t{n}\t{n + 1}")
        offset += n + 1
    (tmp_path / "ref.fa.fai").write_text("\n".join(lines) + "\n")
    return fa


def vcf(path: Path, header: dict[str, int | None], records: list[tuple[str, int]] = ()) -> Path:
    lines = ["##fileformat=VCFv4.2"]
    lines += [f"##contig=<ID={c},length={n}>" if n else f"##contig=<ID={c}>" for c, n in header.items()]
    lines += ['##FORMAT=<ID=GT,Number=1,Type=String,Description="g">']
    lines += ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]
    lines += [f"{c}\t{p}\t.\tA\tC\t50\tPASS\t.\tGT\t0/1" for c, p in records]
    path.write_text("\n".join(lines) + "\n")
    return path


def bed(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def run(
    tmp_path,
    truth_header,
    query_header,
    bed_text="chr1\t0\t100\nchr2\t0\t100\n",
    contigs=None,
    records=None,
    query_records=(),
):
    records = records or [("chr1", 10)]
    truth = vcf(tmp_path / "t.vcf", truth_header, records)
    query = vcf(tmp_path / "q.vcf", query_header, list(query_records))
    return compare(
        truth, query, bed(tmp_path / "b.bed", bed_text), fasta(tmp_path, contigs or FASTA_CONTIGS), tmp_path / "out"
    )


def test_a_query_records_on_contig_not_in_fasta(tmp_path):
    # changed by the ticket 10 decision: a header-only extra contig is a warning; records on it are the error
    with pytest.raises(HappyError, match=r"query.*records use contig\(s\) \b1\b.*not in the FASTA.*chr"):
        run(tmp_path, {"chr1": 100}, {"chr1": 100, "1": 100}, query_records=[("1", 5)])


def test_b_truth_records_on_contig_not_in_fasta(tmp_path):
    with pytest.raises(HappyError, match=r"truth.*records use contig\(s\) \b1\b.*not in the FASTA.*chr"):
        run(tmp_path, {"1": 100}, {"chr1": 100}, records=[("1", 10)])


def test_c_truth_length_mismatch(tmp_path):
    with pytest.raises(HappyError, match=r"truth.*chr1.*101.*100"):
        run(tmp_path, {"chr1": 101}, {"chr1": 100})


def test_d_query_length_mismatch(tmp_path):
    with pytest.raises(HappyError, match=r"query.*chr1.*99.*100"):
        run(tmp_path, {"chr1": 100}, {"chr1": 99})


def test_e_no_query_record_on_an_evaluation_region_contig(tmp_path):
    # replaces the nearly vacuous header share check (ticket 10)
    with pytest.raises(HappyError, match="no query record on an evaluation region contig"):
        run(tmp_path, {"chr1": 100, "chr2": 100}, {"chr1": 100, "chr2": 100}, query_records=[("chr2", 5)])


def test_f_bed_and_truth_share_no_contig_names(tmp_path):
    # BED names are valid FASTA contigs (chr2) but none has truth records (chr1)
    with pytest.raises(HappyError, match="BED and truth share no contig"):
        run(tmp_path, {"chr1": 100, "chr2": 100}, {"chr1": 100}, bed_text="chr2\t0\t100\n")


def test_f2_bed_contigs_not_in_fasta(tmp_path):
    # changed by the human decision (2026-11-26): BED contigs absent from the FASTA are an error
    with pytest.raises(HappyError, match=r"BED.*\b1\b.*not in the FASTA.*chr"):
        run(tmp_path, {"chr1": 100}, {"chr1": 100}, bed_text="1\t0\t100\n")


def test_g_bed_interval_beyond_contig_length(tmp_path):
    with pytest.raises(HappyError, match=r"b\.bed.*chr1:0-400.*length 100"):
        run(tmp_path, {"chr1": 100}, {"chr1": 100}, bed_text="chr1\t0\t400\n")


def test_g2_bed_interval_ending_exactly_at_contig_length_passes(tmp_path):
    fa = fasta(tmp_path, FASTA_CONTIGS)
    t = vcf(tmp_path / "t.vcf", {"chr1": 100}, [("chr1", 10)])
    q = vcf(tmp_path / "q.vcf", {"chr1": 100})
    fai = fa.with_name(fa.name + ".fai")
    check_contigs(t, q, bed(tmp_path / "b.bed", "chr1\t0\t100\n"), fai)  # end == length: valid
    with pytest.raises(HappyError, match=r"chr1:0-101.*length 100"):
        check_contigs(t, q, bed(tmp_path / "b.bed", "chr1\t0\t101\n"), fai)  # one base beyond


def test_h_truth_contig_without_bed_interval_warns_once(tmp_path, caplog):
    truth = vcf(tmp_path / "t.vcf", {"chr1": 100, "chr2": 100, "chr3": 100}, [("chr1", 10), ("chr2", 20), ("chr3", 5)])
    b = bed(tmp_path / "b.bed", "chr1\t0\t100\n")
    with caplog.at_level(logging.WARNING, logger="truth_compare"):
        region = derive_region(truth, b)
    assert [(i.contig, i.start, i.end) for i in region] == [("chr1", 9, 10)]
    warnings = [r.getMessage() for r in caplog.records if "evaluation region" in r.getMessage()]
    assert len(warnings) == 1 and "chr2" in warnings[0] and "chr3" in warnings[0]


def test_h2_bed_contigs_without_truth_records_warn_once(tmp_path, caplog):
    truth = vcf(tmp_path / "t.vcf", {"chr1": 100, "chr2": 100}, [("chr1", 10)])
    b = bed(tmp_path / "b.bed", "chr1\t0\t100\nchr2\t0\t50\n")
    with caplog.at_level(logging.WARNING, logger="truth_compare"):
        derive_region(truth, b)
    warnings = [r.getMessage() for r in caplog.records if "no truth records" in r.getMessage()]
    assert len(warnings) == 1 and "chr2" in warnings[0]


def check(tmp_path, truth_header, query_header):
    """Positive cases call check_contigs directly so no container is started."""
    fa = fasta(tmp_path, FASTA_CONTIGS)
    truth = vcf(tmp_path / "t.vcf", truth_header, [("chr1", 10)])
    query = vcf(tmp_path / "q.vcf", query_header)
    check_contigs(truth, query, bed(tmp_path / "b.bed", "chr1\t0\t100\n"), fa.with_name(fa.name + ".fai"))


def test_i_headers_without_length_pass_with_warning(tmp_path, caplog):
    with caplog.at_level(logging.WARNING, logger="truth_compare"):
        check(tmp_path, {"chr1": None}, {"chr1": None})
    msgs = [r.getMessage() for r in caplog.records]
    assert any("truth" in m and "no length" in m for m in msgs)
    assert any("query" in m and "no length" in m for m in msgs)


def test_j_query_header_subset_of_fasta_passes(tmp_path):
    check(tmp_path, {"chr1": 100, "chr2": 100}, {"chr1": 100})


@pytest.mark.parametrize("role", ["truth", "query"])
def test_no_contig_lines_in_header_is_an_error(tmp_path, role):
    th = {} if role == "truth" else {"chr1": 100}
    qh = {} if role == "query" else {"chr1": 100}
    with pytest.raises(HappyError, match=rf"{role} VCF header declares no ##contig lines.*reheader"):
        run(tmp_path, th, qh)


def test_header_only_extra_contigs_in_the_query_header_only_warn(tmp_path, caplog):
    # decoy, alt and HLA contigs absent from this FASTA (ticket 10): a warning, not an error
    with caplog.at_level(logging.WARNING, logger="truth_compare"):
        check(tmp_path, {"chr1": 100}, {"chr1": 100, "chrUn_decoy": 50})
    assert "chrUn_decoy" in caplog.text and "decoy, alt or HLA" in caplog.text


def test_malformed_fai_names_file_and_line(tmp_path):
    fa = fasta(tmp_path, FASTA_CONTIGS)
    (tmp_path / "ref.fa.fai").write_text("chr1\t100\t6\t100\t101\nchr2\tx\n")
    t = vcf(tmp_path / "t.vcf", {"chr1": 100}, [("chr1", 10)])
    q = vcf(tmp_path / "q.vcf", {"chr1": 100})
    with pytest.raises(HappyError, match=r"ref\.fa\.fai:2"):
        check_contigs(t, q, bed(tmp_path / "b.bed", "chr1\t0\t100\n"), fa.with_name("ref.fa.fai"))


def test_duplicate_fai_contig_raises_and_blank_lines_are_fine(tmp_path):
    fasta(tmp_path, FASTA_CONTIGS)
    fai = tmp_path / "ref.fa.fai"
    t = vcf(tmp_path / "t.vcf", {"chr1": 100}, [("chr1", 10)])
    q = vcf(tmp_path / "q.vcf", {"chr1": 100})
    b = bed(tmp_path / "b.bed", "chr1\t0\t100\n")
    fai.write_text("chr1\t100\t6\t100\t101\n\n   \nchr2\t100\t110\t100\t101\n")
    check_contigs(t, q, b, fai)  # blank and whitespace-only lines are skipped
    fai.write_text("chr1\t100\t6\t100\t101\nchr1\t100\t110\t100\t101\n")
    with pytest.raises(HappyError, match=r"duplicate contig chr1"):
        check_contigs(t, q, b, fai)


def test_unreadable_vcf_header_names_role_and_file(tmp_path):
    fa = fasta(tmp_path, FASTA_CONTIGS)
    bad = tmp_path / "q.vcf"
    bad.write_text("not a vcf\n")
    t = vcf(tmp_path / "t.vcf", {"chr1": 100}, [("chr1", 10)])
    with pytest.raises(HappyError, match=r"query .*q\.vcf"):
        check_contigs(t, bad, bed(tmp_path / "b.bed", "chr1\t0\t100\n"), fa.with_name("ref.fa.fai"))


def test_contig_error_is_raised_before_any_docker_call(tmp_path, monkeypatch):
    def boom(*a, **k):
        raise AssertionError("docker must not be called before the contig checks")

    monkeypatch.setattr("truth_compare.happy._docker", boom)
    with pytest.raises(HappyError, match="not in the FASTA"):
        run(tmp_path, {"chr1": 100}, {"chr1": 100, "1": 100}, query_records=[("1", 5)])


def test_r2_query_record_on_a_contig_missing_from_its_own_header(tmp_path):
    # the motivating case of ticket 10: records on `1` while the header declares only chr1
    with pytest.raises(HappyError, match=r"query.*records use contig\(s\) \b1\b.*not in the FASTA"):
        run(tmp_path, {"chr1": 100}, {"chr1": 100}, query_records=[("1", 5)])


def test_r2_truth_record_on_a_contig_missing_from_its_own_header(tmp_path):
    with pytest.raises(HappyError, match=r"truth.*records use contig\(s\) \b1\b.*not in the FASTA"):
        run(tmp_path, {"chr1": 100}, {"chr1": 100}, records=[("1", 10)])


def test_truth_header_only_extra_contigs_also_only_warn(tmp_path, caplog):
    with caplog.at_level(logging.WARNING, logger="truth_compare"):
        check(tmp_path, {"chr1": 100, "chrUn_decoy": 50}, {"chr1": 100})
    assert "truth VCF header names 1 contig(s)" in caplog.text and "chrUn_decoy" in caplog.text


def test_missing_contig_message_gives_the_bcftools_fix(tmp_path):
    with pytest.raises(HappyError, match=r"bcftools view -t"):
        run(tmp_path, {"chr1": 100}, {"chr1": 100, "chrUn_decoy": 50}, query_records=[("chrUn_decoy", 5)])


def test_check_query_region_returns_counts_on_and_off_the_region_contigs():
    from truth_compare.contigs import check_query_region
    from truth_compare.region import Interval

    region = [Interval("chr1", 0, 50)]
    assert check_query_region({"chr1": 7, "chr2": 3, "chr3": 1}, region) == {
        "on_region_contigs": {"chr1": 7},
        "off_region_contigs": {"chr2": 3, "chr3": 1},
    }
    assert check_query_region({}, region) == {"on_region_contigs": {}, "off_region_contigs": {}}
