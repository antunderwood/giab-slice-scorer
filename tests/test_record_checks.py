"""Record-level contig and build checks (ticket 10). Cases R1 to R10 are hand-written and signed off (2026-11-27).

Case map (also in docs/issues/10-record-level-checks.md): R1 header-only extra contig warns
(tests/test_contigs.py::test_header_only_extra_contigs_in_the_query_header_only_warn), R2 record on a contig missing from
the FASTA (test_contigs.py::test_a_*, test_b_*, test_r2_*), R3 truth record on a missing contig (test_b_*), R4 no query
record on a region contig (test_contigs.py::test_e_*), R5 to R9 below, R10 in tests/test_failure_paths.py.

FASTA: chr1 and chr2, all `A` (inline, any data policy). Errors are raised before any Docker call.
"""

import logging
import subprocess
from pathlib import Path

import pytest

from truth_compare import HappyError, compare, happy
from truth_compare.refcheck import ref_spot_check
from truth_compare.region import Interval

FASTA = {"chr1": 2000, "chr2": 100}


def fasta(tmp_path: Path) -> Path:
    fa = tmp_path / "ref.fa"
    fa.write_text("".join(f">{c}\n{'A' * n}\n" for c, n in FASTA.items()))
    offset, lines = 0, []
    for c, n in FASTA.items():
        offset += len(c) + 2
        lines.append(f"{c}\t{n}\t{offset}\t{n}\t{n + 1}")
        offset += n + 1
    (tmp_path / "ref.fa.fai").write_text("\n".join(lines) + "\n")
    return fa


def vcf(path: Path, rows: list[tuple[str, int, str]], header=FASTA) -> Path:
    """rows: (contig, POS, REF); ALT is C unless REF is C."""
    lines = ["##fileformat=VCFv4.2"] + [f"##contig=<ID={c},length={n}>" for c, n in header.items()]
    lines += ['##FORMAT=<ID=GT,Number=1,Type=String,Description="g">']
    lines += ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]
    lines += [f"{c}\t{p}\t.\t{r}\t{'G' if r == 'C' else 'C'}\t50\tPASS\t.\tGT\t0/1" for c, p, r in rows]
    path.write_text("\n".join(lines) + "\n")
    return path


def bed(path: Path) -> Path:
    path.write_text("chr1\t0\t2000\nchr2\t0\t100\n")
    return path


def run(tmp_path, truth_rows, query_rows):
    return compare(
        vcf(tmp_path / "t.vcf", truth_rows),
        vcf(tmp_path / "q.vcf", query_rows),
        bed(tmp_path / "b.bed"),
        fasta(tmp_path),
        tmp_path / "out",
    )


def docker_unavailable(monkeypatch):
    """Let compare() pass every pre-Docker check, then stop at the image check."""
    monkeypatch.setattr(
        happy, "_docker", lambda args: subprocess.CompletedProcess(args, 1, stdout="", stderr="no docker here")
    )


def core(d: dict) -> dict:
    """The signed-off R8 to R10 values: records compared, mismatches, the sample size and the limit."""
    return {k: d[k] for k in ("checked", "mismatches", "n", "max_fraction")}


def test_r5_query_records_outside_the_region_contigs_warn_with_count(tmp_path, monkeypatch, caplog):
    docker_unavailable(monkeypatch)
    with (
        caplog.at_level(logging.WARNING, logger="truth_compare"),
        pytest.raises(HappyError, match="image not available"),
    ):
        run(tmp_path, [("chr1", 10, "A")], [("chr1", 10, "A"), ("chr2", 5, "A")])  # every earlier check passes
    assert "1 query record(s) on contig(s) outside the evaluation region: chr2" in caplog.text


def test_r6_empty_query_passes_the_record_checks(tmp_path, monkeypatch):
    docker_unavailable(monkeypatch)
    with pytest.raises(HappyError, match="image not available"):
        run(tmp_path, [("chr1", 10, "A")], [])


def test_r7_ref_mismatch_in_the_query_is_rejected(tmp_path):
    rows = [("chr1", p, "C") for p in range(1, 11)]
    with pytest.raises(HappyError, match=r"q\.vcf.*10 of 10"):
        # truth records at POS 1 and 10 make the evaluation region chr1 [0, 10), so all 10 query records are sampled
        run(tmp_path, [("chr1", 1, "A"), ("chr1", 10, "A")], rows)


def test_r7_ref_mismatch_in_the_truth_is_rejected(tmp_path):
    rows = [("chr1", p, "C") for p in range(1, 11)]
    with pytest.raises(HappyError, match=r"t\.vcf.*10 of 10"):
        run(tmp_path, rows, [("chr1", 10, "A")])


def test_r8_boundary_exactly_one_percent_passes_more_fails(tmp_path):
    fa = fasta(tmp_path)
    ok = vcf(tmp_path / "ok.vcf", [("chr1", p, "C" if p == 1 else "A") for p in range(1, 101)])  # 1 of 100
    bad = vcf(tmp_path / "bad.vcf", [("chr1", p, "C" if p <= 2 else "A") for p in range(1, 101)])  # 2 of 100
    assert core(ref_spot_check(ok, "query", fa)) == {"checked": 100, "mismatches": 1, "n": 1000, "max_fraction": 0.01}
    with pytest.raises(HappyError, match=r"2 of 100"):
        ref_spot_check(bad, "query", fa)


def test_r9_only_the_first_n_pass_records_are_checked(tmp_path):
    fa = fasta(tmp_path)
    rows = [("chr1", p, "A") for p in range(1, 1001)] + [("chr1", p, "C") for p in range(1001, 1006)]
    f = vcf(tmp_path / "x.vcf", rows)
    assert core(ref_spot_check(f, "truth", fa)) == {"checked": 1000, "mismatches": 0, "n": 1000, "max_fraction": 0.01}


def test_n_bases_and_non_pass_records_are_ignored(tmp_path):
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\nNNNNACGT\n")
    (tmp_path / "ref.fa.fai").write_text("chr1\t8\t6\t8\t9\n")
    f = tmp_path / "x.vcf"
    f.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=8>\n"
        '##FILTER=<ID=LowQual,Description="x">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "chr1\t1\t.\tC\tG\t50\tPASS\t.\tGT\t0/1\n"  # reference base N: ignored
        "chr1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"  # matches
        "chr1\t6\t.\tT\tG\t50\tLowQual\t.\tGT\t0/1\n"  # not PASS: ignored (would mismatch)
    )
    r = ref_spot_check(f, "truth", fa)
    assert core(r) == {"checked": 1, "mismatches": 0, "n": 1000, "max_fraction": 0.01}
    assert (r["examined"], r["skipped_n"]) == (2, 1)  # the LowQual record is not examined


def test_ref_spot_check_is_case_insensitive_and_checks_multibase_ref(tmp_path):
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\nacgtACGT\n")
    (tmp_path / "ref.fa.fai").write_text("chr1\t8\t6\t8\t9\n")
    f = tmp_path / "x.vcf"
    f.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=8>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "chr1\t2\t.\tCGTA\tC\t50\tPASS\t.\tGT\t0/1\n"
        "chr1\t6\t.\tcg\tc\t50\tPASS\t.\tGT\t0/1\n"  # lower-case REF against upper-case FASTA bases
    )
    assert core(ref_spot_check(f, "truth", fa)) == {"checked": 2, "mismatches": 0, "n": 1000, "max_fraction": 0.01}


def end_vcf(path: Path, rows: list[str], contigs=(("chr1", 2000), ("chr2", 100))) -> Path:
    lines = ["##fileformat=VCFv4.2"] + [f"##contig=<ID={c},length={n}>" for c, n in contigs]
    lines += ['##INFO=<ID=END,Number=1,Type=Integer,Description="e">', '##ALT=<ID=DEL,Description="d">']
    lines += ['##FORMAT=<ID=GT,Number=1,Type=String,Description="g">']
    lines += ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"] + rows
    path.write_text("\n".join(lines) + "\n")
    return path


def test_symbolic_and_star_records_are_skipped_not_mismatches(tmp_path):
    # a <DEL> with INFO/END must not be compared over [POS, END): it is skipped and counted as skipped_symbolic
    fa = fasta(tmp_path)
    f = end_vcf(
        tmp_path / "q.vcf",
        [
            "chr1\t10\t.\tA\t<DEL>\t50\tPASS\tEND=60\tGT\t0/1",
            "chr1\t100\t.\tA\tC,*\t50\tPASS\t.\tGT\t1/2",
            "chr1\t200\t.\tA\tC\t50\tPASS\t.\tGT\t0/1",
        ],
    )
    r = ref_spot_check(f, "query", fa)
    assert (r["examined"], r["skipped_symbolic"], r["checked"], r["mismatches"]) == (3, 2, 1, 0)


def test_records_on_a_contig_missing_from_the_fasta_are_skipped_not_a_key_error(tmp_path):
    fa = fasta(tmp_path)
    f = end_vcf(
        tmp_path / "q.vcf",
        ["chr1\t10\t.\tA\tC\t50\tPASS\t.\tGT\t0/1", "chrUn\t5\t.\tA\tC\t50\tPASS\t.\tGT\t0/1"],
        contigs=(("chr1", 2000), ("chrUn", 100)),
    )
    r = ref_spot_check(f, "query", fa)
    assert (r["examined"], r["checked"], r["skipped_contig"]) == (2, 1, 1)


def test_sampling_follows_the_region_contigs(tmp_path):
    # chr1 records all mismatch, chr2 records all match: a region on chr2 samples only chr2 and passes
    fa = fasta(tmp_path)
    rows = [("chr1", p, "C") for p in range(1, 21)] + [("chr2", p, "A") for p in range(1, 21)]
    f = vcf(tmp_path / "q.vcf", rows)
    r = ref_spot_check(f, "query", fa, region=[Interval("chr2", 0, 100)])
    assert (r["checked"], r["mismatches"], r["contigs"]) == (20, 0, {"chr2": [0, 19]})
    with pytest.raises(HappyError, match="20 of 40"):  # without a region every contig is sampled
        ref_spot_check(f, "query", fa)


def test_only_records_overlapping_the_region_are_sampled_and_n_applies_per_contig(tmp_path):
    fa = fasta(tmp_path)
    rows = [("chr1", p, "C") for p in range(1, 101)] + [("chr1", p, "A") for p in range(1000, 1010)]
    f = vcf(tmp_path / "q.vcf", rows)  # 100 bad records outside the region, 10 good ones inside
    r = ref_spot_check(f, "query", fa, region=[Interval("chr1", 999, 1009)])
    assert (r["checked"], r["mismatches"]) == (10, 0)
    r = ref_spot_check(f, "query", fa, region=[Interval("chr1", 999, 1009)], n=4)
    assert r["checked"] == 4  # first 4 in the region, per contig


def test_nothing_comparable_and_any_mismatch_warn(tmp_path, caplog):
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\nNNNNNNNN\n")
    (tmp_path / "ref.fa.fai").write_text("chr1\t8\t6\t8\t9\n")
    f = end_vcf(tmp_path / "q.vcf", ["chr1\t2\t.\tN\tC\t50\tPASS\t.\tGT\t0/1"], contigs=(("chr1", 8),))
    with caplog.at_level(logging.WARNING, logger="truth_compare"):
        r = ref_spot_check(f, "query", fa)
    assert r["checked"] == 0 and "no record could be compared" in caplog.text
    caplog.clear()
    fa2 = fasta(tmp_path)
    ok = vcf(tmp_path / "ok.vcf", [("chr1", p, "C" if p == 1 else "A") for p in range(1, 101)])
    with caplog.at_level(logging.WARNING, logger="truth_compare"):
        ref_spot_check(ok, "query", fa2)
    assert "1 of 100" in caplog.text  # a mismatch under the limit is still reported


def test_unreadable_reference_names_the_reference(tmp_path):
    f = vcf(tmp_path / "q.vcf", [("chr1", 1, "A")])
    with pytest.raises(HappyError, match=r"no-such\.fa"):
        ref_spot_check(f, "query", tmp_path / "no-such.fa")


def test_empty_vcf_is_a_silent_pass(tmp_path, caplog):
    fa = fasta(tmp_path)
    f = vcf(tmp_path / "q.vcf", [])
    with caplog.at_level(logging.WARNING, logger="truth_compare"):
        r = ref_spot_check(f, "query", fa)
    assert (r["examined"], r["checked"]) == (0, 0) and not caplog.records


def test_plain_alt_record_with_info_end_is_compared_over_ref_not_end(tmp_path):
    fa = fasta(tmp_path)
    f = end_vcf(tmp_path / "q.vcf", ["chr1\tp\t.\tA\tC\t50\tPASS\tEND=60\tGT\t0/1".replace("\tp\t", "\t10\t")])
    r = ref_spot_check(f, "query", fa)
    assert (r["checked"], r["mismatches"]) == (1, 0)  # REF is one base; END must not stretch the span


def test_mostly_uncomparable_records_warn(tmp_path, caplog):
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\nNNNNNNNNAAAAAAAA\n")
    (tmp_path / "ref.fa.fai").write_text("chr1\t16\t6\t16\t17\n")
    f = end_vcf(
        tmp_path / "q.vcf",
        [f"chr1\t{p}\t.\t{r}\tC\t50\tPASS\t.\tGT\t0/1" for p, r in [(1, "N"), (2, "N"), (3, "N"), (9, "A")]],
        contigs=(("chr1", 16),),
    )
    with caplog.at_level(logging.WARNING, logger="truth_compare"):
        r = ref_spot_check(f, "query", fa)
    assert (r["examined"], r["checked"]) == (4, 1) and "only 1 of 4 examined records" in caplog.text
