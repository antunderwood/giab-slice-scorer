"""compare() orchestration without Docker: a fake `_docker` copies the recorded hap.py output into place.

Covers fail-closed behaviour (no summary.tsv on a failed check, stale outputs removed, provenance on every failure
after the region is derived), no personal paths in provenance, and errors that must not be masked.
"""

import json
import subprocess
from pathlib import Path

import pytest

from truth_compare import HappyError, compare, happy

FILES = Path(__file__).parent / "test-files"
REC = FILES / "recorded"


def fake_docker(monkeypatch, *, run_rc=0, runinfo_text=None, make_vcf=True, summary_text=None):
    def fake(args):
        if args[:2] == ["image", "inspect"]:
            return subprocess.CompletedProcess(args, 0, stdout=json.dumps([happy.IMAGE]) + "|sha256:cafe", stderr="")
        out = Path(next(a for a in args if a.endswith(":/out")).split(":")[0])
        (out / "happy.summary.csv").write_text(summary_text or (REC / "happy.summary.csv").read_text())
        (out / "happy.runinfo.json").write_text(runinfo_text or (REC / "happy.runinfo.json").read_text())
        if make_vcf:
            (out / "happy.vcf.gz").write_bytes(b"per-variant records")
            (out / "happy.vcf.gz.tbi").write_bytes(b"idx")
        return subprocess.CompletedProcess(args, run_rc, stdout="", stderr="boom" if run_rc else "")

    monkeypatch.setattr(happy, "_docker", fake)


def run(out: Path):
    return compare(FILES / "truth.vcf", FILES / "query.vcf", FILES / "confident.bed", FILES / "ref.fa", out)


def prov(out: Path) -> dict:
    return json.loads((out / "provenance.json").read_text())


def test_success_with_fake_docker(tmp_path, monkeypatch):
    fake_docker(monkeypatch)
    run(tmp_path)
    p = prov(tmp_path)
    assert p["status"] == "ok"
    assert p["checks"]["rule1"]["SNP"] == {"observed": 3, "expected": 3}
    assert p["checks"]["rule1"]["uncalled_in_region"] == 0
    assert p["checks"]["rule2"] == "passed" and "rates_vs_happy" in p["checks"]
    assert p["region"]["contigs"] == ["chr20"]
    # R10: the REF spot check is recorded (hand-counted: 7 PASS truth records of which 6 overlap the region [19, 250),
    # 9 PASS query records of which 7 overlap it; all REF alleles match the synthetic reference)
    for role, n in (("truth", 6), ("query", 7)):
        ref_check = p["checks"]["ref_check"][role]
        assert (ref_check["checked"], ref_check["mismatches"], ref_check["n"], ref_check["max_fraction"]) == (
            n,
            0,
            1000,
            0.01,
        )
        assert ref_check["contigs"] == {"chr20": ref_check["contigs"]["chr20"]}
    assert p["checks"]["query_records"] == {"on_region_contigs": {"chr20": 9}, "off_region_contigs": {}}
    assert p["docker"] == {"platform": "linux/amd64", "image_id": "sha256:cafe"}
    assert not list(tmp_path.glob("*.vcf.gz*"))  # per-variant output removed
    assert (tmp_path / "summary.tsv").exists()


def test_rule2_failure_does_not_leave_summary_tsv(tmp_path, monkeypatch):
    fake_docker(monkeypatch)
    real = happy.format_summary
    monkeypatch.setattr(happy, "format_summary", lambda s: real(s).replace("0.25", "0.5", 1))
    with pytest.raises(HappyError, match="rule 2"):
        run(tmp_path)
    assert not (tmp_path / "summary.tsv").exists() and not (tmp_path / "summary.tsv.tmp").exists()
    p = prov(tmp_path)
    assert p["status"] == "failed" and "rule 2" in p["checks"]["rule2"]


def test_rule1_failure_does_not_write_summary(tmp_path, monkeypatch):
    fake_docker(monkeypatch)
    real = happy.parse_summary

    def tampered(path):
        s = real(path)
        r = s["SNP"]
        s["SNP"] = type(r)(
            r.truth_tp, r.truth_fn + 1, r.query_tp, r.query_fp, r.query_unk, r.fp_gt, r.recall, r.precision, r.f1
        )
        return s

    monkeypatch.setattr(happy, "parse_summary", tampered)
    with pytest.raises(HappyError, match="rule 1"):
        run(tmp_path)
    assert not (tmp_path / "summary.tsv").exists()
    assert "SNP" in prov(tmp_path)["checks"]["rule1"]


def test_stale_outputs_from_an_earlier_run_are_removed_when_the_rerun_fails(tmp_path, monkeypatch):
    fake_docker(monkeypatch)
    run(tmp_path)
    assert (tmp_path / "summary.tsv").exists() and prov(tmp_path)["status"] == "ok"
    fake_docker(monkeypatch, run_rc=1)
    with pytest.raises(HappyError, match="hap.py failed"):
        run(tmp_path)
    assert not (tmp_path / "summary.tsv").exists()
    p = prov(tmp_path)
    assert p["status"] == "failed" and "boom" in p["checks"]["hap_py"]


def test_hap_py_failure_removes_per_variant_output_and_writes_failed_provenance(tmp_path, monkeypatch):
    fake_docker(monkeypatch, run_rc=1)
    with pytest.raises(HappyError):
        run(tmp_path)
    assert not list(tmp_path.glob("*.vcf.gz*"))
    assert prov(tmp_path)["status"] == "failed"


def test_no_absolute_paths_in_failed_provenance(tmp_path, monkeypatch):
    fake_docker(monkeypatch)
    real = happy.format_summary
    monkeypatch.setattr(happy, "format_summary", lambda s: real(s).replace("0.25", "0.5", 1))
    out = tmp_path / "private-out-dir"
    with pytest.raises(HappyError):
        run(out)
    text = (out / "provenance.json").read_text()
    assert str(out) not in text and "private-out-dir" not in text and str(FILES) not in text


def test_malformed_runinfo_does_not_mask_the_real_error(tmp_path, monkeypatch):
    fake_docker(monkeypatch, runinfo_text='{"final_args": ')  # truncated JSON
    real = happy.format_summary
    monkeypatch.setattr(happy, "format_summary", lambda s: real(s).replace("0.25", "0.5", 1))
    with pytest.raises(HappyError, match="rule 2"):
        run(tmp_path)
    assert prov(tmp_path)["hap_py"]["settings"] == {"unreadable": "happy.runinfo.json"}


def test_provenance_write_failure_does_not_mask_the_real_error(tmp_path, monkeypatch, caplog):
    fake_docker(monkeypatch, run_rc=1)

    def boom(*a, **k):
        raise OSError("disk full")

    monkeypatch.setattr(happy, "write_provenance", boom)
    with pytest.raises(HappyError, match="hap.py failed"):
        run(tmp_path)
    assert "provenance" in caplog.text


def test_unparseable_summary_error_names_no_absolute_path_in_provenance(tmp_path, monkeypatch):
    # parse_summary's error starts with the absolute path of happy.summary.csv; provenance must scrub it
    fake_docker(monkeypatch, summary_text="Type,Filter\nSNP,ALL\n")
    out = tmp_path / "private-out-dir"
    with pytest.raises(HappyError, match="no PASS row"):
        run(out)
    p = prov(out)
    assert "no PASS row" in p["checks"]["summary"]
    assert str(out) not in json.dumps(p) and "private-out-dir" not in json.dumps(p)


def test_other_happy_files_from_an_earlier_run_are_removed(tmp_path, monkeypatch):
    tmp_path.mkdir(exist_ok=True)
    (tmp_path / "happy.old-run.csv").write_text("stale")
    fake_docker(monkeypatch)
    run(tmp_path)
    assert not (tmp_path / "happy.old-run.csv").exists()
