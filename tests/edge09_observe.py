"""Observe hap.py on the CANDIDATE ticket 09 fixtures (tests/test-files/edge09/) and compare with the hand values.

Not a test (no test_ prefix, so pytest does not collect it). Needs Docker and the pinned hap.py image.

    uv run python tests/edge09_observe.py OUT_DIR [CASE ...]

For each case: derive the evaluation region exactly as compare() does (truth window intersected with the BED),
run hap.py with the same image, platform and arguments as truth_compare.happy.compare(), then parse the summary
with parse_summary() and apply rule 1 (count_truth_records + check_rule1). Unlike compare(), the per-variant
happy.vcf.gz is kept, because these fixtures are synthetic (any data policy); its per-record annotations are
written to OUT_DIR/<case>/records.tsv for diagnosis. OUT_DIR/observed.tsv holds the observed counts next to the
hand-worked ones from expected_hand.tsv; expected values are never taken from this output.
"""

import csv
import logging
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pysam

from truth_compare.contigs import check_contigs
from truth_compare.errors import HappyError
from truth_compare.happy import ENGINE, IMAGE, PLATFORM, parse_summary
from truth_compare.invariants import check_rule1, count_truth_records
from truth_compare.region import derive_region, truth_windows, write_bed

FIX = Path(__file__).parent / "test-files"
EDGE = FIX / "edge09"
REF = FIX / "ref.fa"
COLS = ["TRUTH.TOTAL", "TRUTH.TP", "TRUTH.FN", "QUERY.TOTAL", "QUERY.FP", "QUERY.UNK", "FP.gt"]


class _Collect(logging.Handler):
    def __init__(self) -> None:
        super().__init__(logging.WARNING)
        self.messages: list[str] = []

    def emit(self, record: logging.LogRecord) -> None:
        self.messages.append(record.getMessage())


def run_happy(case_dir: Path, out: Path) -> subprocess.CompletedProcess[str]:
    """Same mounts and hap.py arguments as compare() (src/truth_compare/happy.py)."""
    truth, query = case_dir / "truth.vcf", case_dir / "query.vcf"
    inputs = {"truth": truth, "query": query, "ref": REF}
    paths = {role: f"/in/{role}_{p.name}" for role, p in inputs.items()}
    mounts = [x for role, p in inputs.items() for x in ("-v", f"{p.resolve()}:{paths[role]}:ro")]
    mounts += ["-v", f"{REF.with_name('ref.fa.fai').resolve()}:{paths['ref']}.fai:ro"]
    hap_args = ["hap.py", paths["truth"], paths["query"], "-r", paths["ref"], "-f", "/out/region.bed"]
    hap_args += ["-o", "/out/happy", "--pass-only", "--no-fixchr", "--engine", ENGINE]
    cmd = ["docker", "run", "--rm", "--platform", PLATFORM, "--user", f"{os.getuid()}:{os.getgid()}", *mounts]
    cmd += ["-v", f"{out.resolve()}:/out", IMAGE, *hap_args]
    return subprocess.run(cmd, check=False, capture_output=True, text=True)


def dump_records(out: Path) -> None:
    """Per-record hap.py annotations (synthetic data only) for diagnosis."""
    vcf = out / "happy.vcf.gz"
    if not vcf.exists():
        return
    lines = ["pos\tref\talts\tsample\tGT\tBD\tBK\tBVT\tBLT\tBI\n"]
    with pysam.VariantFile(str(vcf)) as vf:
        for rec in vf:
            for s in rec.samples:
                fmt = rec.samples[s]
                gt = "/".join("." if a is None else str(a) for a in (fmt.get("GT") or ()))
                vals = [str(fmt.get(k, ".")) for k in ("BD", "BK", "BVT", "BLT", "BI")]
                lines.append(f"{rec.pos}\t{rec.ref}\t{','.join(rec.alts or ())}\t{s}\t{gt}\t" + "\t".join(vals) + "\n")
    (out / "records.tsv").write_text("".join(lines))


def observe(name: str, root: Path) -> dict:
    case_dir, out = EDGE / name, root / name
    out.mkdir(parents=True, exist_ok=True)
    for f in out.glob("happy.*"):
        f.unlink()
    truth, query, bed = case_dir / "truth.vcf", case_dir / "query.vcf", case_dir / "confident.bed"
    check_contigs(truth, query, bed, REF.with_name("ref.fa.fai"))
    region = derive_region(truth, bed, truth_windows(truth))
    write_bed(region, out / "region.bed")
    r = run_happy(case_dir, out)
    (out / "happy.stderr.txt").write_text(r.stderr)
    res: dict = {"case": name, "exit": r.returncode, "region": [(i.start, i.end) for i in region], "rows": {}}
    dump_records(out)
    if r.returncode != 0:
        res["rule1"] = f"hap.py failed (exit {r.returncode})"
        return res
    with open(out / "happy.summary.csv") as f:
        for row in csv.DictReader(f):
            if row["Filter"] == "PASS" and row["Type"] in ("SNP", "INDEL"):
                res["rows"][row["Type"]] = tuple(int(row[c]) for c in COLS)
    counts = count_truth_records(truth, region)
    res["counts"] = (counts.snp, counts.indel, counts.other)
    handler = _Collect()
    logging.getLogger("truth_compare").addHandler(handler)
    try:
        summary = parse_summary(out / "happy.summary.csv")
        checked = check_rule1(summary, counts)
        res["rule1"] = f"pass ({checked['mode']})" + (
            f" warning above upper {checked['above_upper']}" if checked["above_upper"] else ""
        )
    except HappyError as e:
        res["rule1"] = f"error: {e}"
    finally:
        logging.getLogger("truth_compare").removeHandler(handler)
    res["warnings"] = handler.messages
    return res


def main() -> None:
    root = Path(sys.argv[1])
    hand: dict[tuple[str, str], dict[str, str]] = {}
    with open(EDGE / "expected_hand.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            hand[(row["case"], row["type"])] = row
    names = sys.argv[2:] or sorted({c for c, _ in hand})
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(lambda n: observe(n, root), names))
    lines = ["case\ttype\tsource\t" + "\t".join(COLS) + "\trule1_counts\trule1\n"]
    for res in results:
        for t in ("SNP", "INDEL"):
            h = hand[(res["case"], t)]
            hv = "\t".join(h[c] for c in COLS)
            hc = f"{h['rule1_snp']},{h['rule1_indel']},{h['rule1_other']}"
            lines.append(f"{res['case']}\t{t}\thand\t{hv}\t{hc}\t{h['rule1_outcome']}\n")
            ov = res["rows"].get(t)
            ovs = "\t".join(map(str, ov)) if ov else "\t".join(["absent"] * len(COLS))
            oc = ",".join(map(str, res.get("counts", ())))
            agree = (
                "agree"
                if ov == tuple(int(h[c]) for c in COLS) or (ov is None and all(h[c] == "0" for c in COLS))
                else "DIFFER"
            )
            lines.append(f"{res['case']}\t{t}\tobserved:{agree}\t{ovs}\t{oc}\t{res['rule1']}\n")
        for w in res.get("warnings", []):
            lines.append(f"{res['case']}\t-\twarning\t{w}\n")
    (root / "observed.tsv").write_text("".join(lines))
    sys.stdout.write("".join(lines))


if __name__ == "__main__":
    main()
