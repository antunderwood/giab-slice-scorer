"""Rules that must always hold (spec section 3): rule 1 (truth counts) and rule 2 (rates from counts)."""

import csv
import logging
import math
from bisect import bisect_right
from dataclasses import dataclass
from pathlib import Path

from truth_compare.errors import HappyError
from truth_compare.region import Interval, iter_truth_records
from truth_compare.summary import COLUMNS, TYPES, Summary, rates

log = logging.getLogger(__name__)
TOL = 1e-9


@dataclass(frozen=True)
class TruthCounts:
    """Truth records inside the evaluation region: simple SNVs, simple indels, and everything else (multi-allelic,
    MNP or complex), whose per-type contribution in hap.py is not pinned down yet (ticket 09)."""

    snp: int
    indel: int
    other: int


def _kind(ref: str, alts: tuple[str, ...]) -> str:
    if len(alts) != 1 or alts[0] == "*":
        return "other"
    alt = alts[0]
    if len(ref) == 1 and len(alt) == 1 and ref != alt:
        return "snp"
    if len(ref) != len(alt) and 1 in (len(ref), len(alt)) and ref[0] == alt[0]:
        return "indel"
    return "other"


def count_truth_records(truth: Path, region: list[Interval]) -> TruthCounts:
    """Count truth records whose 0-based start lies in the region (hap.py's rule for records straddling a region
    edge is unverified, ticket 09)."""
    spans: dict[str, list[tuple[int, int]]] = {}
    for i in region:
        spans.setdefault(i.contig, []).append((i.start, i.end))
    spans = {c: sorted(v) for c, v in spans.items()}  # lookups below need sorted, non-overlapping intervals
    starts = {c: [s for s, _ in v] for c, v in spans.items()}
    n = {"snp": 0, "indel": 0, "other": 0}
    for contig, start, _, ref, alts in iter_truth_records(truth):
        k = bisect_right(starts.get(contig, []), start) - 1
        if k >= 0 and start < spans[contig][k][1]:
            n[_kind(ref, alts)] += 1
    return TruthCounts(**n)


def check_rule1(summary: Summary, counts: TruthCounts) -> dict:
    """truth_tp + truth_fn equals the truth records of that type in the region. Exact when every region record is
    simple; otherwise the simple count is a lower bound (error) and simple + other an upper bound (warning).

    Returns what was checked (mode, observed and simple counts per type, types above the upper bound), for
    provenance: "passed" would not say whether the check was exact.
    """
    result: dict = {"mode": "exact" if counts.other == 0 else "bounds", "other": counts.other, "above_upper": []}
    for t, simple in (("SNP", counts.snp), ("INDEL", counts.indel)):
        observed = summary[t].truth_tp + summary[t].truth_fn
        result[t] = {"observed": observed, "simple": simple}
        if counts.other == 0 and observed != simple:
            raise HappyError(
                f"rule 1: {t} truth_tp + truth_fn = {observed} but the evaluation region holds {simple} {t} truth "
                "records (a dropped row or a region-edge counting difference, see ticket 09)"
            )
        if observed < simple:
            raise HappyError(
                f"rule 1: {t} truth_tp + truth_fn = {observed} is below the {simple} simple {t} truth records "
                "in the evaluation region"
            )
        if observed > simple + counts.other:
            result["above_upper"].append(t)
            log.warning(
                "rule 1: %s truth_tp + truth_fn = %d is above the upper bound %d (%d simple + %d other records)",
                t,
                observed,
                simple + counts.other,
                simple,
                counts.other,
            )
    return result


def _num(x: str) -> float:
    return math.nan if x == "NA" else float(x)


def check_summary_tsv(path: Path) -> None:
    """Rule 2: re-read summary.tsv and check each rate equals the recompute from its own counts (1e-9), with NA
    exactly where a denominator is zero."""
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        if tuple(reader.fieldnames or ()) != COLUMNS:
            raise HappyError(f"{path}: unexpected columns {reader.fieldnames}")
        rows = {r["type"]: r for r in reader}
    if set(rows) != set(TYPES):
        raise HappyError(f"{path}: expected rows {TYPES}, found {tuple(rows)}")
    for t, r in rows.items():
        try:
            expected = rates(int(r["truth_tp"]), int(r["truth_fn"]), int(r["query_tp"]), int(r["query_fp"]))
            written = (_num(r["recall"]), _num(r["precision"]), _num(r["f1"]))
        except ValueError as e:
            raise HappyError(f"{path}: {t}: unreadable value ({e})") from e
        for name, e, w in zip(("recall", "precision", "f1"), expected, written):
            ok = math.isnan(w) if math.isnan(e) else (not math.isnan(w) and abs(e - w) <= TOL)
            if not ok:
                raise HappyError(f"rule 2: {t} {name} is {r[name]} but the counts give {e}")
