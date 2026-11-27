"""Evaluation region (ADR 0003): truth window per contig intersected with the confident-region BED.

Internal convention: 0-based half-open intervals. VCF POS (1-based) is converted by pysam
(`start = POS - 1`, `stop = POS - 1 + len(REF)`); BED is already 0-based half-open.
"""

import logging
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import cast

import pysam

from truth_compare.errors import HappyError, fmt_names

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


def iter_truth_records(truth: Path) -> Iterator[tuple[str, int, int, str, tuple[str, ...]]]:
    """(contig, start, stop, REF, ALTs) of truth records that are PASS or have no filter set (FILTER '.').

    start and stop are 0-based half-open. Symbolic ALT records and records whose INFO/END differs from
    POS + len(REF) are rejected: they would widen the window beyond the REF allele.
    """
    try:
        with pysam.VariantFile(str(truth)) as vf:
            for rec in vf:
                keys = list(rec.filter.keys())
                if keys and keys != ["PASS"]:
                    continue
                contig, start, stop = str(rec.contig), cast(int, rec.start), cast(int, rec.stop)
                alts = tuple(rec.alts or ())
                if any(a.startswith("<") for a in alts):
                    raise HappyError(f"{truth}: symbolic ALT {alts} at {contig}:{rec.pos} is not supported")
                if stop != start + len(rec.ref or ""):
                    raise HappyError(f"{truth}: INFO/END at {contig}:{rec.pos} widens the record, not supported")
                yield contig, start, stop, rec.ref or "", alts
    except (ValueError, OSError) as e:
        raise HappyError(f"{truth}: cannot read truth VCF ({e})") from e


def truth_windows(truth: Path) -> dict[str, tuple[int, int]]:
    """[min start, max stop) per contig over the counted truth records (see iter_truth_records)."""
    win: dict[str, tuple[int, int]] = {}
    for contig, start, stop, _, _ in iter_truth_records(truth):
        lo, hi = win.get(contig, (start, stop))
        win[contig] = (min(lo, start), max(hi, stop))
    return win


def _merge(intervals: list[Interval]) -> list[Interval]:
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
    intervals = _merge(read_bed(bed))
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
