"""Boundary tests: compare() and the CLI on the hand-designed fixtures in tests/test-files/.

Expected values come from tests/test-files/expected_counts.tsv and the rates in
README.md there (hand-worked and signed off), never from hap.py output.
"""

import csv
from pathlib import Path

import pytest

from truth_compare import HappyError, compare, format_summary, parse_summary
from truth_compare.cli import main

FILES = Path(__file__).parent / "test-files"
COLUMNS = ["type", "truth_tp", "truth_fn", "query_tp", "query_fp", "recall", "precision", "f1"]
# Hand-derived from the counts (README.md): recall = tp/(tp+fn), precision = query_tp/(query_tp+fp), F1 = harmonic mean.
RATES = {"SNP": (1 / 3, 1 / 4, 2 / 7), "INDEL": (2 / 3, 2 / 3, 2 / 3)}
HEADER = "\t".join(COLUMNS)


def expected() -> dict[str, dict[str, int]]:
    with open(FILES / "expected_counts.tsv") as f:
        return {r["type"]: {k: int(v) for k, v in r.items() if k != "type"} for r in csv.DictReader(f, delimiter="\t")}


def check(summary) -> None:
    assert list(summary) == ["SNP", "INDEL"]
    for typ, counts in expected().items():
        for key, value in counts.items():
            assert getattr(summary[typ], key) == value, (typ, key)
        row = summary[typ]
        assert (row.recall, row.precision, row.f1) == pytest.approx(RATES[typ], abs=1e-12)


def test_parse_recorded_summary_matches_hand_counts():
    check(parse_summary(FILES / "recorded" / "happy.summary.csv"))


def test_format_summary_has_spec_columns():
    lines = format_summary(parse_summary(FILES / "recorded" / "happy.summary.csv")).splitlines()
    assert lines[0] == HEADER
    assert [line.split("\t")[0] for line in lines[1:]] == ["SNP", "INDEL"]
    assert lines[1].split("\t")[1:5] == ["1", "2", "1", "3"]


def write_csv(path: Path, rows: list[str]) -> Path:
    head = "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.FP,QUERY.UNK,METRIC.Recall,METRIC.Precision,METRIC.F1_Score"
    path.write_text("\n".join([head, *rows]) + "\n")
    return path


def test_parse_missing_type_row_raises(tmp_path):
    p = write_csv(tmp_path / "s.csv", ["SNP,PASS,3,1,2,4,2,1,0.333333,0.333333,0.333333"])
    with pytest.raises(HappyError, match="INDEL"):
        parse_summary(p)


def test_parse_metric_disagreeing_with_counts_raises(tmp_path):
    rows = ["SNP,PASS,3,1,2,4,2,1,0.9,0.9,0.9", "INDEL,PASS,3,2,1,3,1,0,0.666667,0.666667,0.666667"]
    with pytest.raises(HappyError, match="SNP"):
        parse_summary(write_csv(tmp_path / "s.csv", rows))


def test_parse_query_tp_differs_from_truth_tp(tmp_path):
    # Hand-worked: truth TP 2 FN 1 -> recall 2/3; QUERY.TOTAL 6 - FP 2 - UNK 1 = query_tp 3 -> precision 3/5; F1 = 12/19.
    rows = ["SNP,PASS,3,2,1,6,2,1,0.666667,0.6,0.631579", "INDEL,PASS,3,2,1,3,1,0,0.666667,0.666667,0.666667"]
    snp = parse_summary(write_csv(tmp_path / "s.csv", rows))["SNP"]
    assert (snp.truth_tp, snp.query_tp, snp.query_fp) == (2, 3, 2)
    assert (snp.recall, snp.precision, snp.f1) == pytest.approx((2 / 3, 3 / 5, 12 / 19), abs=1e-12)


def test_parse_zero_denominator_raises(tmp_path):
    rows = ["SNP,PASS,0,0,0,0,0,0,,,", "INDEL,PASS,3,2,1,3,1,0,0.666667,0.666667,0.666667"]
    with pytest.raises(HappyError, match="SNP"):
        parse_summary(write_csv(tmp_path / "s.csv", rows))


def args(out: Path, **over: Path) -> dict[str, Path]:
    a = {
        "truth": FILES / "truth.vcf",
        "query": FILES / "query.vcf",
        "bed": FILES / "confident.bed",
        "reference": FILES / "ref.fa",
    }
    return {**a, **over}


def test_compare_missing_input_raises(tmp_path):
    with pytest.raises(HappyError, match="nope.vcf"):
        compare(out_dir=tmp_path, **args(tmp_path, query=tmp_path / "nope.vcf"))


def test_compare_missing_fai_raises(tmp_path):
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr20\nACGT\n")
    with pytest.raises(HappyError, match="faidx"):
        compare(out_dir=tmp_path / "out", **args(tmp_path, reference=fa))


def test_cli_missing_file_exits_1(tmp_path, capsys):
    argv = ["--truth", "nope.vcf", "--query", "q", "--bed", "b", "--reference", "r", "--out", str(tmp_path)]
    assert main(argv) == 1
    assert "nope.vcf" in capsys.readouterr().err


@pytest.mark.docker
def test_compare_matches_hand_counts(tmp_path, caplog):
    caplog.set_level("INFO", logger="truth_compare")
    summary = compare(out_dir=tmp_path, **args(tmp_path))
    check(summary)
    with open(tmp_path / "summary.tsv") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert list(rows[0]) == COLUMNS
    assert [r["type"] for r in rows] == ["SNP", "INDEL"]
    for r in rows:
        assert {k: int(r[k]) for k in COLUMNS[1:5]} == expected()[r["type"]]
        assert (float(r["recall"]), float(r["precision"]), float(r["f1"])) == pytest.approx(RATES[r["type"]], abs=1e-12)
    # evaluation region = truth window [19, 280) intersected with the BED [0, 250); Q5 at POS 5 is outside it
    assert (tmp_path / "region.bed").read_text() == "chr20\t19\t250\n"
    # no per-variant records are left behind (restricted data policy)
    assert not list(tmp_path.glob("*.vcf.gz*"))
    assert (tmp_path / "happy.runinfo.json").exists()
    assert "evaluation region: 1 interval(s), 231 bases (chr20)" in caplog.text


@pytest.mark.docker
def test_cli_smoke(tmp_path, capsys, caplog):
    caplog.set_level("INFO", logger="truth_compare")
    a = args(tmp_path)
    rc = main(
        ["--truth", str(a["truth"]), "--query", str(a["query"]), "--bed", str(a["bed"]),
         "--reference", str(a["reference"]), "--out", str(tmp_path)]
    )  # fmt: skip
    cap = capsys.readouterr()
    assert rc == 0
    assert cap.out == (tmp_path / "summary.tsv").read_text()
    assert "evaluation region: 1 interval(s), 231 bases" in caplog.text  # basicConfig is a no-op under pytest
