"""Run hap.py (pinned image, Docker) and parse its summary into per-type counts."""

import csv
import logging
import math
import os
import subprocess
from dataclasses import dataclass
from pathlib import Path

from truth_compare.contigs import check_contigs
from truth_compare.errors import HappyError
from truth_compare.region import derive_region, write_bed

# BioContainers hap.py 0.3.15, linux/amd64 (emulated on arm64). Re-record tests/test-files/recorded/ if changed.
IMAGE = "quay.io/biocontainers/hap.py@sha256:d63b963a6cb01b4830393b22369e7b91d298e4156dde353739e74e4cfa4f96d0"
ENGINE = "xcmp"  # ADR 0002: vcfeval is not usable in this image (no rtg)
TYPES = ("SNP", "INDEL")
COLUMNS = ("type", "truth_tp", "truth_fn", "query_tp", "query_fp", "recall", "precision", "f1")
TOL = 1e-6  # hap.py rounds METRIC.* to 6 decimals
log = logging.getLogger(__name__)


@dataclass(frozen=True)
class Row:
    """Counts and rates for one type; undefined rates are NaN, so do not compare Rows with == (NaN != NaN)."""

    truth_tp: int
    truth_fn: int
    query_tp: int
    query_fp: int
    recall: float
    precision: float
    f1: float


Summary = dict[str, Row]


def _num(x: str | None) -> float:
    x = (x or "").strip()
    return float(x) if x else math.nan


def _agrees(ours: float, hap: float) -> bool:
    """Our rate against hap.py's. Undefined (NaN) ours: hap.py must say NaN or 0.0. Defined ours: equal within TOL,
    or ours is 0.0 and hap.py left it empty (observed when recall = precision = 0, or exactly one rate is undefined)."""
    if math.isnan(ours):
        return math.isnan(hap) or hap == 0.0
    if math.isnan(hap):
        return ours == 0.0
    return abs(ours - hap) <= TOL


def _row(r: dict[str, str | None], path: Path) -> Row:
    """Counts from hap.py; rates recomputed from the counts and cross-checked against hap.py's METRIC.* values.

    hap.py has no QUERY.TP column: query_tp = QUERY.TOTAL - QUERY.FP - QUERY.UNK.
    Undefined rates are NaN (written as NA): recall when truth has no variants of the type, precision when the
    query has no assessed calls of the type. F1 is 0 when exactly one of them is undefined (no true positive is
    possible) and NaN only when both are.
    """
    where = f"{path}: {r.get('Type')}"
    try:
        tp, fn, fp = int(r["TRUTH.TP"] or ""), int(r["TRUTH.FN"] or ""), int(r["QUERY.FP"] or "")
        qtp = int(r["QUERY.TOTAL"] or "") - fp - int(r["QUERY.UNK"] or "")
        if qtp < 0:
            raise HappyError(f"{where}: QUERY.TOTAL < QUERY.FP + QUERY.UNK, hap.py output format changed?")
        recall = tp / (tp + fn) if tp + fn else math.nan
        precision = qtp / (qtp + fp) if qtp + fp else math.nan
        if math.isnan(recall) and math.isnan(precision):
            f1 = math.nan
        elif math.isnan(recall) or math.isnan(precision) or precision + recall == 0:
            f1 = 0.0
        else:
            f1 = 2 * precision * recall / (precision + recall)
        reported = (_num(r["METRIC.Recall"]), _num(r["METRIC.Precision"]), _num(r["METRIC.F1_Score"]))
    except (KeyError, ValueError, TypeError) as e:
        raise HappyError(f"{where}: cannot read summary row ({e!r})") from e
    ours = (recall, precision, f1)
    if not all(_agrees(a, b) for a, b in zip(ours, reported)):
        raise HappyError(f"{where}: rates from counts {ours} disagree with hap.py {reported}")
    return Row(tp, fn, qtp, fp, recall, precision, f1)


def parse_summary(path: Path) -> Summary:
    """Parse happy.summary.csv (Filter == PASS rows) into {"SNP": Row, "INDEL": Row}.

    hap.py omits the rows of a type with no records at all: that becomes zero counts with NA rates. A type that
    has rows but no PASS row, or a file with no PASS row at all, is an error (truncated or unexpected file).
    """
    with open(path) as f:
        all_rows = [r for r in csv.DictReader(f) if r.get("Type") in TYPES]
    rows = {r["Type"]: r for r in all_rows if r.get("Filter") == "PASS"}
    if not rows:
        raise HappyError(f"{path}: no PASS row for {', '.join(TYPES)}")
    empty = Row(0, 0, 0, 0, math.nan, math.nan, math.nan)
    out = {}
    for t in TYPES:
        if t in rows:
            out[t] = _row(rows[t], path)
        elif any(r["Type"] == t for r in all_rows):
            raise HappyError(f"{path}: {t} has rows but no PASS row")
        else:
            out[t] = empty
    return out


def _fmt(x: float) -> str:
    return "NA" if math.isnan(x) else repr(x)


def format_summary(summary: Summary) -> str:
    lines = ["\t".join(COLUMNS)]
    for t, s in summary.items():
        lines.append(
            "\t".join(
                [
                    t,
                    *map(str, (s.truth_tp, s.truth_fn, s.query_tp, s.query_fp)),
                    *map(_fmt, (s.recall, s.precision, s.f1)),
                ]
            )
        )
    return "\n".join(lines) + "\n"


def _docker(args: list[str]) -> subprocess.CompletedProcess[str]:
    try:
        return subprocess.run(["docker", *args], check=False, capture_output=True, text=True)
    except FileNotFoundError as e:
        raise HappyError("docker not found on PATH; hap.py runs in a Docker container") from e


def compare(truth: Path, query: Path, bed: Path, reference: Path, out_dir: Path) -> Summary:
    """Compare query to truth within bed (genotype-aware, PASS only); write summary.tsv and aggregate hap.py files.

    The evaluation region is the truth window intersected with bed (ADR 0003), written to out_dir/region.bed and
    passed to hap.py as the confident region. Per-variant output (happy.vcf.gz*) is deleted after parsing
    (restricted data policy, ADR 0002).
    """
    fai = reference.with_name(reference.name + ".fai")
    for p in (truth, query, bed, reference):
        if not p.is_file():
            raise HappyError(f"input file not found: {p}")
    if not fai.is_file():
        raise HappyError(f"{fai} missing; run: samtools faidx {reference}")
    check_contigs(truth, query, bed, fai)
    region = derive_region(truth, bed)
    if _docker(["image", "inspect", IMAGE]).returncode != 0:
        raise HappyError(
            f"hap.py image not available (is Docker running?); run: docker pull --platform linux/amd64 {IMAGE}"
        )

    out_dir = out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    write_bed(region, out_dir / "region.bed")
    log.info(
        "evaluation region: %d interval(s), %d bases (%s)",
        len(region),
        sum(i.end - i.start for i in region),
        ", ".join(sorted({i.contig for i in region})),
    )
    inputs = {"truth": truth, "query": query, "ref": reference}
    paths = {role: f"/in/{role}_{p.name}" for role, p in inputs.items()}
    paths["bed"] = "/out/region.bed"
    mounts = [x for role, p in inputs.items() for x in ("-v", f"{p.resolve()}:{paths[role]}:ro")]
    mounts += ["-v", f"{fai.resolve()}:{paths['ref']}.fai:ro"]  # hap.py cannot write the index into a read-only mount
    r = _docker(
        ["run", "--rm", "--platform", "linux/amd64", "--user", f"{os.getuid()}:{os.getgid()}", *mounts]
        + ["-v", f"{out_dir}:/out", IMAGE, "hap.py", paths["truth"], paths["query"]]
        + ["-r", paths["ref"], "-f", paths["bed"], "-o", "/out/happy", "--pass-only", "--no-fixchr", "--engine", ENGINE]
    )
    if r.returncode != 0:
        raise HappyError(f"hap.py failed (exit {r.returncode}):\n{r.stderr[-2000:]}")
    for f in out_dir.glob("happy.vcf.gz*"):
        f.unlink()
    summary = parse_summary(out_dir / "happy.summary.csv")
    if all(s.query_tp + s.query_fp == 0 for s in summary.values()):
        log.warning("no assessed query calls in the evaluation region (empty query, or a failed upstream caller?)")
    (out_dir / "summary.tsv").write_text(format_summary(summary))
    return summary
