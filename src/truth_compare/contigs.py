"""Fail-fast contig checks before hap.py runs (spec rule 3): header, BED and record contigs against the FASTA `.fai`.

Record contigs come from the query pass (`vcfchecks`) and the truth windows (`region`).
"""

import logging
from pathlib import Path

import pysam

from truth_compare.errors import HappyError, fmt_names
from truth_compare.region import Interval, read_bed

log = logging.getLogger(__name__)


def read_fai(fai: Path) -> dict[str, int]:
    out: dict[str, int] = {}
    for n, line in enumerate(fai.read_text().splitlines(), 1):
        if not line.strip():
            continue
        try:
            name, length = line.split("\t")[:2]
            size = int(length)
        except ValueError as e:
            raise HappyError(f"{fai}:{n}: malformed FASTA index line {line!r}") from e
        if name in out:
            raise HappyError(f"{fai}:{n}: duplicate contig {name}")
        out[name] = size
    return out


def _vcf_contigs(path: Path, role: str) -> dict[str, int | None]:
    """##contig names and lengths from a VCF header (length None when absent)."""
    try:
        with pysam.VariantFile(str(path)) as vf:
            return {str(name): c.length for name, c in vf.header.contigs.items()}
    except (ValueError, OSError) as e:
        raise HappyError(f"{role} {path}: cannot read VCF header ({e})") from e


def check_contigs(truth: Path, query: Path, bed: Path, fai: Path) -> dict[str, int]:
    """Header and BED checks against the FASTA index; returns the FASTA contig lengths.

    A header contig missing from the FASTA is only a warning (decoy, alt and HLA contigs of a larger reference):
    records that use such a contig are the error (check_record_contigs).
    """
    ref = read_fai(fai)
    headers = {"truth": _vcf_contigs(truth, "truth"), "query": _vcf_contigs(query, "query")}
    for role, header in headers.items():
        if not header:
            raise HappyError(f"{role} VCF header declares no ##contig lines; add them (bcftools reheader --fai {fai})")
        extra = set(header) - set(ref)
        if extra:
            log.warning(
                "%s VCF header names %d contig(s) not in the FASTA (decoy, alt or HLA contigs of a larger reference, "
                "or a naming style such as a chr prefix?): %s; ignored unless records use them",
                role,
                len(extra),
                fmt_names(extra),
            )
        for contig, length in header.items():
            if contig in ref and length is not None and length != ref[contig]:
                raise HappyError(f"{role} VCF contig {contig} has length {length} but the FASTA has {ref[contig]}")
        no_length = [c for c, length in header.items() if length is None]
        if no_length:
            log.warning(
                "%s VCF header: %d of %d contigs have no length, the build is not verified for them",
                role,
                len(no_length),
                len(header),
            )
    intervals = read_bed(bed)
    missing = {i.contig for i in intervals} - set(ref)
    if missing:
        raise HappyError(
            f"BED {bed} names contig(s) {fmt_names(missing)} not in the FASTA (contig naming style such as a chr "
            "prefix, or a BED made for a different reference?)"
        )
    for i in intervals:
        if i.end > ref[i.contig]:
            raise HappyError(
                f"{bed}: interval {i.contig}:{i.start}-{i.end} ends beyond the FASTA contig length {ref[i.contig]}"
            )
    return ref


def check_record_contigs(role: str, record_contigs: set[str], ref: dict[str, int]) -> None:
    """Records must use contigs present in the FASTA (headers can disagree with records)."""
    missing = record_contigs - set(ref)
    if missing:
        raise HappyError(
            f"{role} VCF records use contig(s) {fmt_names(missing)} not in the FASTA (contig naming style such as a "
            "chr prefix, or decoy, alt or HLA records of a larger reference). hap.py would silently drop them; subset "
            "the VCF to the FASTA contigs first (bcftools view -t <contigs> or -T <region.bed>)"
        )


def check_query_region(query_counts: dict[str, int], region: list[Interval]) -> dict[str, dict[str, int]]:
    """The query must have records on an evaluation region contig (an empty query is valid); records on other
    contigs are unassessed and reported with their count."""
    if not query_counts:
        return {"on_region_contigs": {}, "off_region_contigs": {}}
    contigs = {i.contig for i in region}
    inside = set(query_counts) & contigs
    if not inside:
        raise HappyError(
            f"no query record on an evaluation region contig (query records: {fmt_names(query_counts)}; "
            f"region: {fmt_names(contigs)}); a different build or contig naming?"
        )
    outside = {c: n for c, n in query_counts.items() if c not in contigs}
    if outside:
        log.warning(
            "%d query record(s) on contig(s) outside the evaluation region: %s (not assessed)",
            sum(outside.values()),
            fmt_names(outside),
        )
    return {
        "on_region_contigs": {c: n for c, n in query_counts.items() if c in contigs},
        "off_region_contigs": outside,
    }
