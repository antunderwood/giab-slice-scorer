"""Run hap.py (pinned image, Docker) and parse its summary into per-type counts."""

import csv
import logging
import os
import subprocess
from dataclasses import dataclass
from pathlib import Path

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
    truth_tp: int
    truth_fn: int
    query_tp: int
    query_fp: int
    recall: float
    precision: float
    f1: float


Summary = dict[str, Row]


def _row(r: dict[str, str], path: Path) -> Row:
    """Counts from hap.py; rates recomputed from the counts and cross-checked against hap.py's METRIC.* values.

    hap.py has no QUERY.TP column: query_tp = QUERY.TOTAL - QUERY.FP - QUERY.UNK.
    """
    where = f"{path}: {r['Type']}"
    try:
        tp, fn, fp = int(r["TRUTH.TP"]), int(r["TRUTH.FN"]), int(r["QUERY.FP"])
        qtp = int(r["QUERY.TOTAL"]) - fp - int(r["QUERY.UNK"])
        if qtp < 0:
            raise HappyError(f"{where}: QUERY.TOTAL < QUERY.FP + QUERY.UNK, hap.py output format changed?")
        if tp + fn == 0 or qtp + fp == 0:
            # TODO(ticket 05): decide how a type with no variants is reported
            raise HappyError(f"{where}: no variants in the evaluation region, cannot compute rates")
        recall, precision = tp / (tp + fn), qtp / (qtp + fp)
        f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
        reported = (float(r["METRIC.Recall"]), float(r["METRIC.Precision"]), float(r["METRIC.F1_Score"]))
    except (KeyError, ValueError) as e:
        raise HappyError(f"{where}: cannot read summary row ({e!r})") from e
    if any(abs(a - b) > TOL for a, b in zip((recall, precision, f1), reported)):
        raise HappyError(f"{where}: rates from counts {(recall, precision, f1)} disagree with hap.py {reported}")
    return Row(tp, fn, qtp, fp, recall, precision, f1)


def parse_summary(path: Path) -> Summary:
    """Parse happy.summary.csv (Filter == PASS rows) into {"SNP": Row, "INDEL": Row}."""
    with open(path) as f:
        rows = {r["Type"]: r for r in csv.DictReader(f) if r.get("Filter") == "PASS" and r.get("Type") in TYPES}
    missing = [t for t in TYPES if t not in rows]
    if missing:
        raise HappyError(f"{path}: no PASS row for {', '.join(missing)}")
    return {t: _row(rows[t], path) for t in TYPES}


def format_summary(summary: Summary) -> str:
    lines = ["\t".join(COLUMNS)]
    for t, s in summary.items():
        lines.append(
            "\t".join(
                [
                    t,
                    *map(str, (s.truth_tp, s.truth_fn, s.query_tp, s.query_fp)),
                    *map(repr, (s.recall, s.precision, s.f1)),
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
    if _docker(["image", "inspect", IMAGE]).returncode != 0:
        raise HappyError(
            f"hap.py image not available (is Docker running?); run: docker pull --platform linux/amd64 {IMAGE}"
        )

    region = derive_region(truth, bed)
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
        + ["-r", paths["ref"], "-f", paths["bed"], "-o", "/out/happy", "--pass-only", "--engine", ENGINE]
    )
    if r.returncode != 0:
        raise HappyError(f"hap.py failed (exit {r.returncode}):\n{r.stderr[-2000:]}")
    for f in out_dir.glob("happy.vcf.gz*"):
        f.unlink()
    summary = parse_summary(out_dir / "happy.summary.csv")
    (out_dir / "summary.tsv").write_text(format_summary(summary))
    return summary
