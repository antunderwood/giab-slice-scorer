"""Fail-fast checks of the query VCF before hap.py runs (one streaming pass)."""

from pathlib import Path

import pysam

from truth_compare.errors import HappyError
from truth_compare.region import passes_filter
from truth_compare.siteorder import SiteOrder


def check_query_vcf(query: Path) -> dict[str, int]:
    """Reject a query without exactly one sample (hap.py silently uses the first), unsorted input, or duplicate
    records (hap.py merges them, a het becomes a hom-alt false positive). Only PASS or '.' records are compared, as
    hap.py --pass-only. Returns the number of such records per contig."""
    order = SiteOrder(query)
    counts: dict[str, int] = {}
    try:
        with pysam.VariantFile(str(query)) as vf:
            samples = list(vf.header.samples)
            if not samples:
                raise HappyError(f"{query}: query VCF has no sample column, so it carries no genotypes")
            if len(samples) > 1:
                raise HappyError(
                    f"{query}: query VCF has {len(samples)} samples (first: {samples[0]}); hap.py silently uses "
                    "the first one; subset a single sample first (bcftools view -s SAMPLE)"
                )
            for rec in vf:
                if passes_filter(rec):
                    order.add(str(rec.contig), int(rec.start or 0), rec.ref or "", tuple(rec.alts or ()))
                    counts[str(rec.contig)] = counts.get(str(rec.contig), 0) + 1
    except (ValueError, OSError) as e:
        raise HappyError(f"{query}: cannot read query VCF ({e})") from e
    return counts
