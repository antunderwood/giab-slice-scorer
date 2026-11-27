"""provenance.json (bio-repro): inputs checksummed by basename, environment, region, checks, no personal paths."""

import hashlib
import json
import subprocess
from pathlib import Path

import pytest

from truth_compare import HappyError, compare
from truth_compare.provenance import build_provenance, git_info, lock_sha256, sha256_file
from truth_compare.region import Interval

FILES = Path(__file__).parent / "test-files"


def test_sha256_known_vector(tmp_path):
    p = tmp_path / "abc.txt"
    p.write_bytes(b"abc")
    assert sha256_file(p) == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"


def test_sha256_streams_large_files(tmp_path):
    p = tmp_path / "big.bin"
    data = b"x" * (3 * 1024 * 1024 + 17)
    p.write_bytes(data)
    assert sha256_file(p) == hashlib.sha256(data).hexdigest()


def git(cwd: Path, *a: str) -> str:
    out = subprocess.run(
        ["git", "-c", "user.name=t", "-c", "user.email=t@example.org", *a],
        check=False,
        cwd=cwd,
        capture_output=True,
        text=True,
    )
    return out.stdout.strip()


def test_git_info_commit_and_dirty_flag(tmp_path):
    git(tmp_path, "init", "-q")
    (tmp_path / "f.txt").write_text("a")
    git(tmp_path, "add", "f.txt")
    git(tmp_path, "commit", "-q", "-m", "x")
    info = git_info(tmp_path)
    assert info == {"commit": git(tmp_path, "rev-parse", "HEAD"), "dirty": False}
    (tmp_path / "f.txt").write_text("b")
    assert git_info(tmp_path)["dirty"] is True


def test_git_info_untracked_files_do_not_make_it_dirty(tmp_path):
    git(tmp_path, "init", "-q")
    (tmp_path / "f.txt").write_text("a")
    git(tmp_path, "add", "f.txt")
    git(tmp_path, "commit", "-q", "-m", "x")
    (tmp_path / "stray-output.txt").write_text("untracked")
    assert git_info(tmp_path)["dirty"] is False


def test_git_info_outside_a_repo_is_none(tmp_path):
    assert git_info(tmp_path) == {"commit": None, "dirty": None}


def test_lock_sha256(tmp_path):
    assert lock_sha256(tmp_path) is None
    (tmp_path / "uv.lock").write_bytes(b"abc")
    assert lock_sha256(tmp_path) == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"


def make_inputs(tmp_path: Path) -> dict[str, Path]:
    d = tmp_path / "secret-user-dir"
    d.mkdir()
    inputs = {}
    for role, content in {"truth": b"t", "query": b"q", "bed": b"b", "reference": b"r", "fai": b"i"}.items():
        inputs[role] = d / f"{role}.dat"
        inputs[role].write_bytes(content)
    return inputs


def test_build_provenance_content_and_no_personal_paths(tmp_path):
    inputs = make_inputs(tmp_path)
    region = [Interval("chr1", 9, 30), Interval("chr1", 40, 52), Interval("chr2", 4, 6)]
    prov = build_provenance(
        inputs=inputs,
        image="img@sha256:abc",
        repo_digests=["img@sha256:abc"],
        hap_py_args=["hap.py", "/in/truth_truth.vcf"],
        runinfo=None,
        region=region,
        windows={"chr1": (9, 52), "chr2": (4, 8)},
        status="ok",
        checks={"rule1": "passed"},
        repo_root=tmp_path,
    )
    text = json.dumps(prov)
    assert str(tmp_path) not in text and "secret-user-dir" not in text  # basenames only
    assert prov["inputs"]["truth"] == {
        "name": "truth.dat",
        "sha256": hashlib.sha256(b"t").hexdigest(),
        "bytes": 1,
        "sample": None,  # not a VCF: no sample
    }
    assert "sample" not in prov["inputs"]["bed"]
    assert prov["region"] == {
        "coordinates": "0-based half-open",
        "contigs": ["chr1", "chr2"],
        "intervals": 3,
        "bases": 21 + 12 + 2,
        "windows": {"chr1": [9, 52], "chr2": [4, 8]},
    }
    assert prov["image"] == {"reference": "img@sha256:abc", "repo_digests": ["img@sha256:abc"]}
    assert prov["status"] == "ok" and prov["checks"] == {"rule1": "passed"}
    assert "NA" in prov["notes"]["summary_tsv"]
    for key in ("tool", "date_utc", "python", "git", "hap_py"):
        assert key in prov


def test_build_provenance_reads_preprocessing_from_runinfo(tmp_path):
    runinfo = tmp_path / "happy.runinfo.json"
    runinfo.write_text(
        json.dumps({"final_args": {"engine": "xcmp", "pass_only": True, "fixchr": False, "preprocessing_leftshift": True,
                                   "window": 50, "ignored_key": 1}})
    )  # fmt: skip
    prov = build_provenance(
        inputs=make_inputs(tmp_path), image="i", repo_digests=[], hap_py_args=[], runinfo=runinfo,
        region=[Interval("chr1", 0, 5)], windows={"chr1": (0, 5)}, status="ok", checks={}, repo_root=tmp_path,
    )  # fmt: skip
    assert prov["hap_py"]["settings"] == {
        "engine": "xcmp", "pass_only": True, "fixchr": False, "preprocessing_leftshift": True, "window": 50,
    }  # fmt: skip


def test_pinned_image_matches_the_recorded_fixture():
    from truth_compare.happy import IMAGE

    recorded = (FILES / "recorded" / "image.txt").read_text().strip()
    assert IMAGE == recorded, "image changed: re-record tests/test-files/recorded/ and update image.txt"


@pytest.mark.docker
def test_provenance_end_to_end(tmp_path):
    compare(FILES / "truth.vcf", FILES / "query.vcf", FILES / "confident.bed", FILES / "ref.fa", tmp_path)
    prov = json.loads((tmp_path / "provenance.json").read_text())
    assert prov["status"] == "ok"
    assert prov["checks"]["rule1"]["SNP"]["observed"] == 3 and prov["checks"]["rule2"] == "passed"
    assert any("sha256:d63b963a" in d for d in prov["image"]["repo_digests"])
    assert prov["docker"]["platform"] == "linux/amd64" and prov["docker"]["image_id"].startswith("sha256:")
    assert prov["inputs"]["truth"]["sample"] == "TRUTH" and prov["inputs"]["query"]["sample"] == "QUERY"
    assert prov["region"]["contigs"] == ["chr20"] and prov["pysam"]["version"]
    assert prov["hap_py"]["settings"]["engine"] == "xcmp" and prov["hap_py"]["settings"]["pass_only"] is True
    assert prov["region"] == {
        "coordinates": "0-based half-open",
        "contigs": ["chr20"],
        "intervals": 1,
        "bases": 231,
        "windows": {"chr20": [19, 280]},
    }
    assert prov["inputs"]["truth"]["sha256"] == hashlib.sha256((FILES / "truth.vcf").read_bytes()).hexdigest()
    assert "--no-fixchr" in prov["hap_py"]["args"]
    assert not list(tmp_path.glob("*.vcf.gz*"))  # no per-variant records
    assert str(FILES) not in json.dumps(prov)


@pytest.mark.docker
def test_invariant_failure_keeps_provenance_but_not_summary(tmp_path, monkeypatch):
    from truth_compare import happy

    real = happy.parse_summary

    def tampered(path):
        s = real(path)
        r = s["SNP"]
        s["SNP"] = type(r)(
            r.truth_tp,
            r.truth_fn + 1,
            *[getattr(r, f) for f in ("query_tp", "query_fp", "query_unk", "fp_gt", "recall", "precision", "f1")],
        )
        return s

    monkeypatch.setattr(happy, "parse_summary", tampered)
    with pytest.raises(HappyError, match="SNP"):
        compare(FILES / "truth.vcf", FILES / "query.vcf", FILES / "confident.bed", FILES / "ref.fa", tmp_path)
    assert not (tmp_path / "summary.tsv").exists()
    prov = json.loads((tmp_path / "provenance.json").read_text())
    assert prov["status"] == "failed" and "SNP" in prov["checks"]["rule1"]
    assert (tmp_path / "happy.summary.csv").exists()
