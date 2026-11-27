"""REF spot check: the REF alleles of the first PASS records of a VCF must match the FASTA (sequence-level build check)."""

import logging
from bisect import bisect_right
from pathlib import Path
from typing import TypedDict

import pysam

from truth_compare.errors import HappyError
from truth_compare.region import Interval, merge_intervals, passes_filter

log = logging.getLogger(__name__)


class RefCheck(TypedDict):
    checked: int  # records whose REF was compared with the FASTA
    mismatches: int
    examined: int  # sampled PASS records (before skips)
    skipped_n: int  # REF or reference bases contain N
    skipped_symbolic: int  # symbolic or `*` ALT (INFO/END would make the REF span meaningless)
    skipped_contig: int  # contig missing from the FASTA (the contig checks report it)
    n: int  # sample size per contig
    max_fraction: float
    contigs: dict[str, list[int]]  # first and last 0-based start sampled, per contig


def ref_spot_check(
    vcf: Path,
    role: str,
    reference: Path,
    region: list[Interval] | None = None,
    n: int = 1000,
    max_fraction: float = 0.01,
) -> RefCheck:
    """Compare REF with the FASTA for the first n PASS (or '.') records per contig; fail above max_fraction.

    With a region only records whose REF span overlaps it are sampled (the evaluated contigs), otherwise every
    contig is sampled. Case-insensitive; records whose REF or reference bases contain N are not compared. Verifies the
    coordinates actually used, not the header: same-length GRCh38 variants and reheadered VCFs pass every header check.
    """
    spans: dict[str, list[tuple[int, int]]] | None = None
    if region is not None:
        spans = {}
        for i in merge_intervals(region):
            spans.setdefault(i.contig, []).append((i.start, i.end))
    starts = {c: [s for s, _ in v] for c, v in (spans or {}).items()}
    per_contig: dict[str, int] = {}
    seen: dict[str, list[int]] = {}
    res: RefCheck = {
        "checked": 0,
        "mismatches": 0,
        "examined": 0,
        "skipped_n": 0,
        "skipped_symbolic": 0,
        "skipped_contig": 0,
        "n": n,
        "max_fraction": max_fraction,
        "contigs": seen,
    }
    try:
        with pysam.FastaFile(str(reference)) as fa, pysam.VariantFile(str(vcf)) as vf:
            names = set(fa.references)
            for rec in vf:
                if not passes_filter(rec):
                    continue
                contig, start, ref = str(rec.contig), int(rec.start or 0), rec.ref or ""
                stop = start + len(ref)  # not rec.stop: INFO/END would stretch it
                if spans is not None:
                    k = bisect_right(starts.get(contig, []), stop - 1) - 1
                    if k < 0 or spans[contig][k][1] <= start:
                        continue
                if per_contig.get(contig, 0) >= n:
                    if spans is not None and all(per_contig.get(c, 0) >= n for c in spans):
                        break
                    continue
                per_contig[contig] = per_contig.get(contig, 0) + 1
                res["examined"] += 1
                alts = tuple(rec.alts or ())
                if any(a.startswith("<") or a == "*" for a in alts):
                    res["skipped_symbolic"] += 1
                    continue
                if contig not in names:
                    res["skipped_contig"] += 1
                    continue
                want, have = fa.fetch(contig, start, stop).upper(), ref.upper()
                if "N" in want or "N" in have:
                    res["skipped_n"] += 1
                    continue
                res["checked"] += 1
                res["mismatches"] += want != have
                lo, hi = seen.get(contig, [start, start])
                seen[contig] = [min(lo, start), max(hi, start)]
    except (ValueError, OSError) as e:
        raise HappyError(f"{role} REF check: cannot read {vcf} or {reference} ({e})") from e
    checked, mismatches, examined = res["checked"], res["mismatches"], res["examined"]
    if checked and mismatches / checked > max_fraction:
        raise HappyError(
            f"{vcf}: {role} REF alleles disagree with the FASTA in {mismatches} of {checked} checked PASS records "
            f"(limit {max_fraction:.0%}); a different reference build or coordinates (0- versus 1-based)?"
        )
    if examined and checked == 0:
        log.warning(
            "%s REF check: no record could be compared (%d examined), the build is not verified by REF", role, examined
        )
    elif examined and checked < examined / 2:
        log.warning("%s REF check: only %d of %d examined records could be compared", role, checked, examined)
    if mismatches:
        log.warning(
            "%s REF check: %d of %d compared records disagree with the FASTA (under the limit)",
            role,
            mismatches,
            checked,
        )
    return res
