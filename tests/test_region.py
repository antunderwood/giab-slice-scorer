"""derive_region(): truth window (0-based half-open) intersected with the BED.

Expected intervals are hand-computed in the ticket 02 sign-off table (not from the code).
Inline fixtures are tiny, so they live here; provenance: hand-written, any data policy.
"""

from pathlib import Path

import pytest

from truth_compare import HappyError
from truth_compare.region import Interval, derive_region, read_bed, truth_windows, write_bed

DL = Path(__file__).parent.parent / "dl"


def vcf(path: Path, records: list[tuple[str, int, str, str]], contigs=("chr1", "chr2", "chr3")) -> Path:
    """records: (contig, POS, REF, FILTER); every record is an SNV or deletion-style REF with ALT = first base."""
    lines = ["##fileformat=VCFv4.2", '##FILTER=<ID=LowQual,Description="x">']
    lines += [f"##contig=<ID={c},length=1000>" for c in contigs]
    lines += [
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS",
    ]
    for c, pos, ref, flt in records:
        alt = ref[0] if len(ref) > 1 else ("C" if ref != "C" else "G")
        lines.append(f"{c}\t{pos}\t.\t{ref}\t{alt}\t50\t{flt}\t.\tGT\t0/1")
    path.write_text("\n".join(lines) + "\n")
    return path


def bed(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def iv(*t) -> list[Interval]:
    return [Interval(*x) for x in t]


def test_a_basic_and_deletion_at_window_end(tmp_path):
    truth = vcf(tmp_path / "t.vcf", [("chr1", 10, "A", "PASS"), ("chr1", 50, "CGT", "PASS")])
    b = bed(tmp_path / "b.bed", "track name=x\n# c\nchr1\t0\t30\nchr1\t40\t100\nchr1\t35\t35\n")
    region = derive_region(truth, b)
    assert region == iv(("chr1", 9, 30), ("chr1", 40, 52))
    assert sum(i.end - i.start for i in region) == 33


def test_b_pos_1_gives_start_0(tmp_path):
    truth = vcf(tmp_path / "t.vcf", [("chr1", 1, "A", "PASS"), ("chr1", 20, "A", "PASS")])
    assert derive_region(truth, bed(tmp_path / "b.bed", "chr1\t0\t100\n")) == iv(("chr1", 0, 20))


def test_c_bed_boundary(tmp_path):
    truth = vcf(tmp_path / "t.vcf", [("chr1", 250, "A", "PASS"), ("chr1", 251, "A", "PASS")])
    assert derive_region(truth, bed(tmp_path / "b.bed", "chr1\t0\t250\n")) == iv(("chr1", 249, 250))


def test_d_multi_contig(tmp_path):
    truth = vcf(tmp_path / "t.vcf", [("chr1", 10, "A", "PASS"), ("chr2", 5, "A", "PASS"), ("chr2", 8, "A", "PASS")])
    b = bed(tmp_path / "b.bed", "chr1\t0\t100\nchr2\t0\t6\nchr3\t0\t50\n")
    assert derive_region(truth, b) == iv(("chr1", 9, 10), ("chr2", 4, 6))


def test_e_overlapping_and_adjacent_bed_are_merged(tmp_path):
    truth = vcf(tmp_path / "t.vcf", [("chr1", 5, "A", "PASS"), ("chr1", 35, "A", "PASS")])
    b = bed(tmp_path / "b.bed", "chr1\t0\t20\nchr1\t10\t30\nchr1\t30\t40\n")
    assert derive_region(truth, b) == iv(("chr1", 4, 35))


def test_f_non_pass_truth_ignored_for_window(tmp_path):
    truth = vcf(tmp_path / "t.vcf", [("chr1", 10, "A", "PASS"), ("chr1", 90, "A", "LowQual")])
    assert derive_region(truth, bed(tmp_path / "b.bed", "chr1\t0\t100\n")) == iv(("chr1", 9, 10))


def test_g_no_overlap_raises(tmp_path):
    truth = vcf(tmp_path / "t.vcf", [("chr1", 10, "A", "PASS")])
    with pytest.raises(HappyError, match="overlap"):
        derive_region(truth, bed(tmp_path / "b.bed", "chr1\t50\t60\n"))


def test_h_bed_interval_touching_window_edge_is_dropped(tmp_path):
    # Hand-worked: truth POS 10 and 25 give window [9, 25); BED 0-9 only touches it, 20-30 clips to [20, 25).
    truth = vcf(tmp_path / "t.vcf", [("chr1", 10, "A", "PASS"), ("chr1", 25, "A", "PASS")])
    assert derive_region(truth, bed(tmp_path / "b.bed", "chr1\t0\t9\nchr1\t20\t30\n")) == iv(("chr1", 20, 25))


def test_i_window_end_is_max_stop_not_last_stop(tmp_path):
    # Hand-worked: POS 48 REF length 10 -> [47, 57); SNV at POS 50 -> [49, 50); window [47, 57), not [47, 50).
    truth = vcf(tmp_path / "t.vcf", [("chr1", 48, "ACGTACGTAC", "PASS"), ("chr1", 50, "A", "PASS")])
    assert derive_region(truth, bed(tmp_path / "b.bed", "chr1\t0\t100\n")) == iv(("chr1", 47, 57))


def test_filter_dot_truth_record_extends_window(tmp_path):
    # Pins the current choice (ticket 02): FILTER '.' counts. hap.py's treatment is unverified (ticket 09).
    truth = vcf(tmp_path / "t.vcf", [("chr1", 10, "A", "."), ("chr1", 20, "A", "PASS")])
    assert derive_region(truth, bed(tmp_path / "b.bed", "chr1\t0\t100\n")) == iv(("chr1", 9, 20))


def test_unsorted_truth_is_rejected(tmp_path):
    # changed by the human decision (2026-11-27): coordinate-sorted input is required
    truth = vcf(tmp_path / "t.vcf", [("chr1", 50, "A", "PASS"), ("chr1", 10, "A", "PASS")])
    with pytest.raises(HappyError, match="unsorted"):
        derive_region(truth, bed(tmp_path / "b.bed", "chr1\t0\t100\n"))


def test_malformed_bed_line_names_file_and_line(tmp_path):
    with pytest.raises(HappyError, match=r"b\.bed:2"):
        read_bed(bed(tmp_path / "b.bed", "chr1\t0\t5\nchr1\tx\t9\n"))


def test_inverted_bed_interval_raises(tmp_path):
    with pytest.raises(HappyError, match=r"b\.bed:1"):
        read_bed(bed(tmp_path / "b.bed", "chr1\t9\t5\n"))


def test_unreadable_truth_names_file(tmp_path):
    bad = tmp_path / "t.vcf"
    bad.write_text("not a vcf\n")
    with pytest.raises(HappyError, match=r"t\.vcf"):
        derive_region(bad, bed(tmp_path / "b.bed", "chr1\t0\t5\n"))


def test_bed_round_trip(tmp_path):
    region = iv(("chr1", 0, 5), ("chr1", 9, 30), ("chr2", 4, 6))
    write_bed(region, tmp_path / "r.bed")
    assert read_bed(tmp_path / "r.bed") == region


def test_interval_rejects_empty_and_negative():
    with pytest.raises(ValueError):
        Interval("chr1", 5, 5)
    with pytest.raises(ValueError):
        Interval("chr1", -1, 5)


DL_TRUTH = DL / "truth_chr20_slice.vcf"
DL_BED = DL / "HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"


@pytest.mark.skipif(not (DL_TRUTH.exists() and DL_BED.exists()), reason="dl/ data not present")
def test_real_truth_slice_window_and_region():
    # Independent values computed with awk on dl/ (aggregates only, no records printed): window [85258, 1995502),
    # intersection with the benchmark BED: 296 intervals, 1,792,121 bases.
    assert truth_windows(DL_TRUTH) == {"chr20": (85258, 1995502)}
    region = derive_region(DL_TRUTH, DL_BED)
    assert {i.contig for i in region} == {"chr20"}
    assert min(i.start for i in region) >= 85258 and max(i.end for i in region) <= 1995502
    assert (len(region), sum(i.end - i.start for i in region)) == (296, 1792121)
