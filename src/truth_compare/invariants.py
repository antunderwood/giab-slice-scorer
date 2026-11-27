"""Rules that must always hold (spec section 3): rule 1 (truth counts) and rule 2 (rates from counts)."""

import csv
import math
from bisect import bisect_right
from dataclasses import dataclass
from pathlib import Path

from truth_compare.errors import HappyError
from truth_compare.region import Interval, iter_truth_records, merge_intervals
from truth_compare.summary import COLUMNS, TYPES, Summary, rates

TOL = 1e-9


@dataclass(frozen=True)
class TruthCounts:
    """Truth records counted by hap.py in the evaluation region, typed by their called alleles."""

    snp: int
    indel: int
    uncalled: int = 0  # records overlapping the region with no called non-reference allele (not counted)


RULE1_DEFINITION = (
    "ref-span overlap, called non-reference allele of the first sample, once per record, SNP if every called ALT has "
    "REF's length else INDEL; PASS or '.' records; ticket 09, hap.py 0.3.15 xcmp"
)


def count_truth_records(truth: Path, region: list[Interval]) -> TruthCounts:
    """Independent count of the truth records hap.py assesses (rule 1, pinned by the ticket 09 observations): FILTER
    PASS or '.', REF span overlapping the region, at least one called non-reference allele in the first sample,
    counted once. SNP when every called ALT has the length of REF (SNV, hetalt SNV, MNP), INDEL otherwise (indel,
    mixed, complex)."""
    spans: dict[str, list[tuple[int, int]]] = {}
    for i in merge_intervals(region):  # the lookup below needs sorted, non-overlapping intervals
        spans.setdefault(i.contig, []).append((i.start, i.end))
    starts = {c: [s for s, _ in v] for c, v in spans.items()}
    n = {"snp": 0, "indel": 0, "uncalled": 0}
    for r in iter_truth_records(truth):
        # the last interval starting before the record's end is the only candidate for an overlap
        k = bisect_right(starts.get(r.contig, []), r.stop - 1) - 1
        if k < 0 or spans[r.contig][k][1] <= r.start:
            continue
        if not r.called:
            n["uncalled"] += 1
        else:
            n["snp" if all(len(a) == len(r.ref) for a in r.called) else "indel"] += 1
    return TruthCounts(**n)


def check_rule1(summary: Summary, counts: TruthCounts) -> dict:
    """truth_tp + truth_fn equals the independent count of that type's truth records in the region (exact).

    Returns the observed and expected counts per type, for provenance.
    """
    result: dict = {"definition": RULE1_DEFINITION, "uncalled_in_region": counts.uncalled}
    for t, expected in (("SNP", counts.snp), ("INDEL", counts.indel)):
        observed = summary[t].truth_tp + summary[t].truth_fn
        result[t] = {"observed": observed, "expected": expected}
        if observed != expected:
            raise HappyError(
                f"rule 1: {t} truth_tp + truth_fn = {observed} but the evaluation region holds {expected} {t} truth "
                "records (a dropped row, or a record hap.py counted differently)"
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
