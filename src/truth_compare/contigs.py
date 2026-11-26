"""Fail-fast contig checks before hap.py runs (spec rule 3): names and lengths across FASTA, truth, query, BED.

Header-based (no pass over the records): the truth and query `##contig` lines against the FASTA `.fai`.
Records that use a contig missing from their own header are not seen here (ticket 10).
"""

import logging
from pathlib import Path

import pysam

from truth_compare.errors import HappyError, fmt_names
from truth_compare.region import read_bed

log = logging.getLogger(__name__)


def _read_fai(fai: Path) -> dict[str, int]:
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


def check_contigs(truth: Path, query: Path, bed: Path, fai: Path) -> None:
    ref = _read_fai(fai)
    headers = {"truth": _vcf_contigs(truth, "truth"), "query": _vcf_contigs(query, "query")}
    for role, header in headers.items():
        if not header:
            raise HappyError(f"{role} VCF header declares no ##contig lines; add them (bcftools reheader --fai {fai})")
        missing = set(header) - set(ref)
        if missing:
            raise HappyError(
                f"{role} VCF header names contig(s) {fmt_names(missing)} not in the FASTA (contig naming style such "
                "as a chr prefix, decoy, alt or HLA contigs absent from this FASTA, or a different reference?)"
            )
        for contig, length in header.items():
            if length is not None and length != ref[contig]:
                raise HappyError(f"{role} VCF contig {contig} has length {length} but the FASTA has {ref[contig]}")
        no_length = [c for c, length in header.items() if length is None]
        if no_length:
            log.warning(
                "%s VCF header: %d of %d contigs have no length, the build is not verified for them",
                role,
                len(no_length),
                len(header),
            )
    if not set(headers["truth"]) & set(headers["query"]):
        raise HappyError(
            f"truth and query VCF headers share no contig (truth: {fmt_names(headers['truth'])}, "
            f"query: {fmt_names(headers['query'])})"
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
