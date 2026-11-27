"""Run hap.py (pinned image, Docker) and parse its summary into per-type counts."""

import csv
import json
import logging
import math
import os
import subprocess
from pathlib import Path

from truth_compare.contigs import check_contigs, check_query_region, check_record_contigs
from truth_compare.errors import HappyError
from truth_compare.invariants import check_rule1, check_summary_tsv, count_truth_records
from truth_compare.provenance import build_provenance, source_root, write_provenance
from truth_compare.refcheck import ref_spot_check
from truth_compare.region import derive_region, truth_windows, write_bed
from truth_compare.summary import TYPES, Row, Summary, format_summary, rates
from truth_compare.vcfchecks import check_query_vcf

# BioContainers hap.py 0.3.15, linux/amd64 (emulated on arm64). Re-record tests/test-files/recorded/ if changed.
IMAGE = "quay.io/biocontainers/hap.py@sha256:d63b963a6cb01b4830393b22369e7b91d298e4156dde353739e74e4cfa4f96d0"
PLATFORM = "linux/amd64"
ENGINE = "xcmp"  # ADR 0002: vcfeval is not usable in this image (no rtg)
TOL = 1e-6  # hap.py rounds METRIC.* to 6 decimals
log = logging.getLogger(__name__)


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
        unk, fp_gt = int(r["QUERY.UNK"] or ""), int(r["FP.gt"] or "")
        total = int(r["TRUTH.TOTAL"] or "")
        if total != tp + fn:
            raise HappyError(f"{where}: TRUTH.TOTAL {total} != TRUTH.TP + TRUTH.FN {tp + fn}, hap.py output changed?")
        qtp = int(r["QUERY.TOTAL"] or "") - fp - unk
        if qtp < 0:
            raise HappyError(f"{where}: QUERY.TOTAL < QUERY.FP + QUERY.UNK, hap.py output format changed?")
        recall, precision, f1 = rates(tp, fn, qtp, fp)
        if f1 == 0.0 and math.isnan(recall) != math.isnan(precision) and max(recall, precision) > 0:
            log.warning(
                "%s: F1 is 0 because one rate is undefined while the other is positive (truth and query typed "
                "differently by hap.py?)",
                where,
            )
        reported = (_num(r["METRIC.Recall"]), _num(r["METRIC.Precision"]), _num(r["METRIC.F1_Score"]))
    except (KeyError, ValueError, TypeError) as e:
        raise HappyError(f"{where}: cannot read summary row ({e!r})") from e
    ours = (recall, precision, f1)
    if not all(_agrees(a, b) for a, b in zip(ours, reported)):
        raise HappyError(f"{where}: rates from counts {ours} disagree with hap.py {reported}")
    return Row(tp, fn, qtp, fp, unk, fp_gt, recall, precision, f1)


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
    empty = Row(0, 0, 0, 0, 0, 0, math.nan, math.nan, math.nan)
    out = {}
    for t in TYPES:
        if t in rows:
            out[t] = _row(rows[t], path)
        elif any(r["Type"] == t for r in all_rows):
            raise HappyError(f"{path}: {t} has rows but no PASS row")
        else:
            out[t] = empty
    return out


def _docker(args: list[str]) -> subprocess.CompletedProcess[str]:
    try:
        return subprocess.run(["docker", *args], check=False, capture_output=True, text=True)
    except FileNotFoundError as e:
        raise HappyError("docker not found on PATH; hap.py runs in a Docker container") from e


def _scrub(msg: str, out_dir: Path) -> str:
    """No absolute output paths in provenance."""
    return msg.replace(f"{out_dir}/", "").replace(str(out_dir), "<out>")


def compare(truth: Path, query: Path, bed: Path, reference: Path, out_dir: Path) -> Summary:
    """Compare query to truth within bed (genotype-aware, PASS only); write summary.tsv and aggregate hap.py files.

    The evaluation region is the truth window intersected with bed (ADR 0003), written to out_dir/region.bed and
    passed to hap.py as the confident region. Per-variant output (happy.vcf.gz*) is always deleted (restricted data
    policy, ADR 0002). Outputs of an earlier run in out_dir (summary.tsv, provenance.json, region.bed, happy.*) are
    removed first. After hap.py starts, provenance.json is written on success and on failure; summary.tsv only when
    parsing and rules 1 and 2 pass.
    """
    fai = reference.with_name(reference.name + ".fai")
    for p in (truth, query, bed, reference):
        if not p.is_file():
            raise HappyError(f"input file not found: {p}")
    if not fai.is_file():
        raise HappyError(f"{fai} missing; run: samtools faidx {reference}")
    ref = check_contigs(truth, query, bed, fai)
    query_counts = check_query_vcf(query)
    check_record_contigs("query", set(query_counts), ref)
    windows = truth_windows(truth)
    check_record_contigs("truth", set(windows), ref)
    region = derive_region(truth, bed, windows)
    query_records = check_query_region(query_counts, region)
    ref_check = {
        "truth": ref_spot_check(truth, "truth", reference, region),
        "query": ref_spot_check(query, "query", reference, region),
    }
    inspect = _docker(["image", "inspect", IMAGE, "--format", "{{json .RepoDigests}}|{{.Id}}"])
    if inspect.returncode != 0:
        raise HappyError(
            f"hap.py image not available (is Docker running?); run: docker pull --platform {PLATFORM} {IMAGE}"
        )
    digests_json, _, image_id = inspect.stdout.strip().partition("|")
    repo_digests = json.loads(digests_json or "[]")

    out_dir = out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    for name in ("summary.tsv", "summary.tsv.tmp", "provenance.json", "region.bed"):
        (out_dir / name).unlink(missing_ok=True)
    for f in out_dir.glob("happy.*"):
        f.unlink()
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
    hap_args = ["hap.py", paths["truth"], paths["query"], "-r", paths["ref"], "-f", paths["bed"]]
    hap_args += ["-o", "/out/happy", "--pass-only", "--no-fixchr", "--engine", ENGINE]

    checks: dict[str, object] = {"ref_check": ref_check, "query_records": query_records}
    status, rule = "failed", "hap_py"
    try:
        try:
            r = _docker(
                ["run", "--rm", "--platform", PLATFORM, "--user", f"{os.getuid()}:{os.getgid()}", *mounts]
                + ["-v", f"{out_dir}:/out", IMAGE, *hap_args]
            )
        finally:
            for f in out_dir.glob("happy.vcf.gz*"):
                f.unlink()
        if r.returncode != 0:
            raise HappyError(f"hap.py failed (exit {r.returncode}):\n{r.stderr[-2000:]}")
        rule = "summary"
        summary = parse_summary(out_dir / "happy.summary.csv")
        checks["summary"] = "parsed"
        checks["rates_vs_happy"] = (
            "rates from counts agree with hap.py METRIC.* within 1e-6 (NA where hap.py gives 0.0 or empty)"
        )
        if all(s.query_tp + s.query_fp == 0 for s in summary.values()):
            log.warning("no assessed query calls in the evaluation region (empty query, or a failed upstream caller?)")
        rule = "rule1"
        checks["rule1"] = check_rule1(summary, count_truth_records(truth, region))
        rule = "rule2"
        tmp = out_dir / "summary.tsv.tmp"
        try:
            tmp.write_text(format_summary(summary))
            check_summary_tsv(tmp)
            tmp.replace(out_dir / "summary.tsv")
        finally:
            tmp.unlink(missing_ok=True)
        checks["rule2"] = "passed"
        status = "ok"
    except Exception as e:
        checks[rule] = _scrub(f"{type(e).__name__}: {e}" if not isinstance(e, HappyError) else str(e), out_dir)
        raise
    finally:
        try:
            write_provenance(
                out_dir,
                build_provenance(
                    inputs={"truth": truth, "query": query, "bed": bed, "reference": reference, "fai": fai},
                    image=IMAGE,
                    repo_digests=repo_digests,
                    image_id=image_id or None,
                    platform_flag=PLATFORM,
                    hap_py_args=hap_args,
                    runinfo=out_dir / "happy.runinfo.json",
                    region=region,
                    windows=windows,
                    status=status,
                    checks=checks,
                    repo_root=source_root(),
                ),
            )
        except Exception:
            log.exception("could not write provenance.json")
    return summary
