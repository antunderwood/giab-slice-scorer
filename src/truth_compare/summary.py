"""Per-type summary rows: counts, rates (NaN when undefined, written as NA) and the summary.tsv format."""

import math
from dataclasses import dataclass

TYPES = ("SNP", "INDEL")
COLUMNS = (
    "type",
    "truth_tp",
    "truth_fn",
    "query_tp",
    "query_fp",
    "query_unk",
    "fp_gt",
    "recall",
    "precision",
    "f1",
)


@dataclass(frozen=True)
class Row:
    """Counts and rates for one type; undefined rates are NaN, so do not compare Rows with == (NaN != NaN).

    query_unk: query calls outside the evaluation region (not assessed). fp_gt: false positives caused by a
    genotype mismatch at a site that matches on alleles.
    """

    truth_tp: int
    truth_fn: int
    query_tp: int
    query_fp: int
    query_unk: int
    fp_gt: int
    recall: float
    precision: float
    f1: float


Summary = dict[str, Row]


def rates(tp: int, fn: int, query_tp: int, fp: int) -> tuple[float, float, float]:
    """(recall, precision, F1) from counts. Recall is NaN when truth has no variants of the type, precision when the
    query has no assessed calls of the type. F1 is 0 when exactly one of them is undefined (no true positive is
    possible) and NaN only when both are."""
    recall = tp / (tp + fn) if tp + fn else math.nan
    precision = query_tp / (query_tp + fp) if query_tp + fp else math.nan
    if math.isnan(recall) and math.isnan(precision):
        return recall, precision, math.nan
    if math.isnan(recall) or math.isnan(precision) or precision + recall == 0:
        return recall, precision, 0.0
    return recall, precision, 2 * precision * recall / (precision + recall)


def _fmt(x: float) -> str:
    return "NA" if math.isnan(x) else repr(x)


def format_summary(summary: Summary) -> str:
    lines = ["\t".join(COLUMNS)]
    for t, s in summary.items():
        counts = (s.truth_tp, s.truth_fn, s.query_tp, s.query_fp, s.query_unk, s.fp_gt)
        lines.append("\t".join([t, *map(str, counts), *map(_fmt, (s.recall, s.precision, s.f1))]))
    return "\n".join(lines) + "\n"
