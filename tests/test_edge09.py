"""Ticket 09: the edge09 fixtures. Expected values: tests/test-files/edge09/README.md (hand-worked, with the observed
hap.py values signed off by the human on 2026-11-27 for the cases listed in expected_signed_overrides.tsv)."""

import csv
from pathlib import Path

import pytest

from truth_compare import HappyError, compare, happy
from truth_compare.invariants import count_truth_records
from truth_compare.region import derive_region

FILES = Path(__file__).parent / "test-files"
EDGE = FILES / "edge09"
REJECTED = {  # the pattern also pins which file was rejected
    "c05b_half_call": r"truth\.vcf.*half-call",
    "c07a_dup_truth": r"truth\.vcf.*duplicate",
    "c07b_dup_query": r"query\.vcf.*duplicate",
    "c08_star": r"truth\.vcf.*\*",
    "c08c_star_truth_only": r"truth\.vcf.*\*",
    "c09_multisample_query": r"query\.vcf.*samples",
    "c09b_multisample_query_swapped": r"query\.vcf.*samples",
}
COUNT_COLUMNS = ("TRUTH.TOTAL", "TRUTH.TP", "TRUTH.FN", "QUERY.TOTAL", "QUERY.FP", "QUERY.UNK", "FP.gt")
CASES = sorted(d.name for d in EDGE.iterdir() if d.is_dir() and d.name not in REJECTED)


def read(path: Path) -> dict[tuple[str, str], dict[str, int]]:
    with open(path) as f:
        return {
            (r["case"], r["type"]): {k: int(r[k]) for k in COUNT_COLUMNS} for r in csv.DictReader(f, delimiter="\t")
        }


def expected() -> dict[tuple[str, str], dict[str, int]]:
    return {**read(EDGE / "expected_hand.tsv"), **read(EDGE / "expected_signed_overrides.tsv")}


def args(case: str) -> dict[str, Path]:
    d = EDGE / case
    return {
        "truth": d / "truth.vcf",
        "query": d / "query.vcf",
        "bed": d / "confident.bed",
        "reference": FILES / "ref.fa",
    }


def test_every_case_is_either_rejected_or_has_expected_values():
    exp = expected()
    assert set(REJECTED) <= {d.name for d in EDGE.iterdir() if d.is_dir()}
    for case in CASES:
        assert (case, "SNP") in exp and (case, "INDEL") in exp, case


@pytest.mark.parametrize("case", CASES)
def test_rule1_count_equals_the_signed_off_truth_totals(case):
    a = args(case)
    counts = count_truth_records(a["truth"], derive_region(a["truth"], a["bed"]))
    exp = expected()
    assert (counts.snp, counts.indel) == (exp[(case, "SNP")]["TRUTH.TOTAL"], exp[(case, "INDEL")]["TRUTH.TOTAL"])


@pytest.mark.parametrize("case", sorted(REJECTED))
def test_rejected_before_any_docker_call(case, tmp_path, monkeypatch):
    def boom(*a, **k):
        raise AssertionError("docker must not be called")

    monkeypatch.setattr(happy, "_docker", boom)
    with pytest.raises(HappyError, match=REJECTED[case]):
        compare(out_dir=tmp_path, **args(case))


@pytest.mark.docker
@pytest.mark.parametrize("case", CASES)
def test_hap_py_counts_equal_the_signed_off_values(case, tmp_path):
    summary = compare(out_dir=tmp_path, **args(case))  # also runs rules 1 and 2
    exp = expected()
    for typ in ("SNP", "INDEL"):
        e, row = exp[(case, typ)], summary[typ]
        got = (row.truth_tp, row.truth_fn, row.query_tp, row.query_fp, row.query_unk, row.fp_gt)
        want = (
            e["TRUTH.TP"],
            e["TRUTH.FN"],
            e["QUERY.TOTAL"] - e["QUERY.FP"] - e["QUERY.UNK"],
            e["QUERY.FP"],
            e["QUERY.UNK"],
            e["FP.gt"],
        )
        assert got == want, (case, typ)
