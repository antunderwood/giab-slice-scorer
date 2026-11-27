"""Evaluation region (ADR 0003): truth window per contig intersected with the confident-region BED.

Internal convention: 0-based half-open intervals. VCF POS (1-based) is converted by pysam
(`start = POS - 1`, `stop = POS - 1 + len(REF)`); BED is already 0-based half-open.
"""

import logging
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple, cast

import pysam

from truth_compare.errors import HappyError, fmt_names
from truth_compare.siteorder import SiteOrder

log = logging.getLogger(__name__)


@dataclass(frozen=True)
class Interval:
    """0-based half-open interval [start, end) on a contig; non-empty."""

    contig: str
    start: int
    end: int

    def __post_init__(self) -> None:
        if self.start < 0 or self.end <= self.start:
            raise ValueError(f"invalid interval {self.contig}:{self.start}-{self.end} (0-based half-open, non-empty)")


def read_bed(path: Path) -> list[Interval]:
    """Read a BED (tab or space separated); skips header lines, comments and zero-length intervals."""
    out = []
    for n, line in enumerate(path.read_text().splitlines(), 1):
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        try:
            contig, start, end = line.split()[:3]
            lo, hi = int(start), int(end)
        except ValueError as e:
            raise HappyError(f"{path}:{n}: malformed BED line {line!r}") from e
        if hi < lo or lo < 0:
            raise HappyError(f"{path}:{n}: invalid BED interval {lo}-{hi}")
        if hi > lo:  # zero-length intervals are ignored
            out.append(Interval(contig, lo, hi))
    return out


def write_bed(region: list[Interval], path: Path) -> None:
    path.write_text("".join(f"{i.contig}\t{i.start}\t{i.end}\n" for i in region))


class TruthRecord(NamedTuple):
    """A counted truth record. start and stop are 0-based half-open (the REF span); called is the called
    non-reference alleles of the first sample (empty for 0/0 and ./.)."""

    contig: str
    start: int
    stop: int
    ref: str
    called: tuple[str, ...]


def passes_filter(rec: pysam.VariantRecord) -> bool:
    """FILTER is PASS or '.' (hap.py --pass-only keeps both)."""
    keys = list(rec.filter.keys())
    return not keys or keys == ["PASS"]


def _called(rec: pysam.VariantRecord, where: str) -> tuple[str, ...]:
    """Called non-reference alleles of the first sample. A half-call (some alleles called, some missing, or an
    allele index beyond the record's alleles) is rejected: hap.py never matches it. Phase is ignored."""
    try:
        gt: tuple[int | None, ...] = tuple(rec.samples[0]["GT"] or ())
    except KeyError:
        raise HappyError(f"{where}: no GT for the first sample at {rec.contig}:{rec.pos}") from None
    called: list[int] = [i for i in gt if i is not None]
    if called and len(called) != len(gt):
        shown = "/".join("." if i is None else str(i) for i in gt)
        raise HappyError(
            f"{where}: genotype {shown} at {rec.contig}:{rec.pos} is a half-call or invalid allele index, "
            "not a valid truth call"
        )
    alleles: tuple[str, ...] = tuple(rec.alleles or ())
    return tuple(alleles[i] for i in sorted(set(called)) if alleles[i] != rec.ref)


def iter_truth_records(truth: Path) -> Iterator[TruthRecord]:
    """Counted truth records (FILTER PASS or '.'), with their called alleles.

    Rejected with HappyError: a truth VCF without exactly one sample or without GT, symbolic ALT, records whose
    INFO/END differs from POS + len(REF) (they would widen the window), a `*` allele (hap.py drops the record and the
    matching query call becomes a false positive), truth half-calls, unsorted input and duplicate records.
    """
    order = SiteOrder(truth)
    try:
        with pysam.VariantFile(str(truth)) as vf:
            n = len(vf.header.samples)
            if n != 1:
                what = "no sample column, so it carries no genotypes" if n == 0 else f"{n} samples; use a single sample"
                raise HappyError(f"{truth}: truth VCF has {what}")
            for rec in vf:
                if not passes_filter(rec):
                    continue
                contig, start, stop = str(rec.contig), cast(int, rec.start), cast(int, rec.stop)
                ref, alts = rec.ref or "", tuple(rec.alts or ())
                if any(a.startswith("<") for a in alts):
                    raise HappyError(f"{truth}: symbolic ALT {alts} at {contig}:{rec.pos} is not supported")
                if "*" in alts:
                    raise HappyError(f"{truth}: allele '*' at {contig}:{rec.pos} is not supported in a truth set")
                if stop != start + len(ref):
                    raise HappyError(f"{truth}: INFO/END at {contig}:{rec.pos} widens the record, not supported")
                order.add(contig, start, ref, alts)
                yield TruthRecord(contig, start, stop, ref, _called(rec, str(truth)))
    except (ValueError, OSError) as e:
        raise HappyError(f"{truth}: cannot read truth VCF ({e})") from e


def truth_windows(truth: Path) -> dict[str, tuple[int, int]]:
    """[min start, max stop) per contig over the truth records that carry a called non-reference allele."""
    win: dict[str, tuple[int, int]] = {}
    for r in iter_truth_records(truth):
        if not r.called:
            continue
        lo, hi = win.get(r.contig, (r.start, r.stop))
        win[r.contig] = (min(lo, r.start), max(hi, r.stop))
    return win


def merge_intervals(intervals: list[Interval]) -> list[Interval]:
    """Merge overlapping and adjacent intervals on each contig."""
    out: list[Interval] = []
    for i in sorted(intervals, key=lambda x: (x.contig, x.start)):
        if out and out[-1].contig == i.contig and i.start <= out[-1].end:
            out[-1] = Interval(i.contig, out[-1].start, max(out[-1].end, i.end))
        else:
            out.append(i)
    return out


def derive_region(truth: Path, bed: Path, windows: dict[str, tuple[int, int]] | None = None) -> list[Interval]:
    """Truth window per contig intersected with the BED; raises HappyError if nothing is left."""
    win = windows if windows is not None else truth_windows(truth)
    intervals = merge_intervals(read_bed(bed))
    bed_contigs = {i.contig for i in intervals}
    if win and not set(win) & bed_contigs:
        raise HappyError(
            f"BED and truth share no contig names (BED: {fmt_names(bed_contigs)}; truth: {fmt_names(win)}); "
            "check contig naming (chr prefix?)"
        )
    region = []
    for i in intervals:
        if i.contig in win:
            start, end = max(i.start, win[i.contig][0]), min(i.end, win[i.contig][1])
            if end > start:
                region.append(Interval(i.contig, start, end))
    no_region = set(win) - {i.contig for i in region}
    if no_region:
        log.warning(
            "%d truth contig(s) have no evaluation region (no BED interval overlaps the truth window): %s",
            len(no_region),
            fmt_names(no_region),
        )
    no_truth = bed_contigs - set(win)
    if no_truth:
        log.warning("%d BED contig(s) have no truth records and are ignored: %s", len(no_truth), fmt_names(no_truth))
    if not region:
        raise HappyError(f"truth window and BED do not overlap: no evaluation region ({truth}, {bed})")
    return region
