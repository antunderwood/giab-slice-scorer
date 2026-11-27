"""provenance.json: how a result was made (bio-repro). Inputs by basename and checksum, never personal paths."""

import hashlib
import json
import platform
import subprocess
import sys
from datetime import UTC, datetime
from importlib import metadata
from pathlib import Path

import pysam

from truth_compare.region import Interval

HAPPY_VERSION = "0.3.15"  # the pinned image; its digest is the real identity (the run record has no version)
SETTINGS = (
    "engine",
    "pass_only",
    "fixchr",
    "preprocessing_leftshift",
    "preprocessing_decompose",
    "preprocessing_norm",
    "preprocessing_truth",
    "preprocess_window",
    "gender",
    "preprocessing_truth_confregions",
    "window",
    "usefiltered_truth",
    "filter_nonref",
    "hb_expand",
    "max_enum",
)
NOTE_NA = (
    "summary.tsv reports undefined rates as NA (recall with no truth variants of the type, precision with no "
    "assessed query calls, F1 only when both are NA); happy.summary.csv keeps hap.py's raw values (0.0 or empty)."
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _git(root: Path, *args: str) -> str | None:
    try:
        r = subprocess.run(["git", "-C", str(root), *args], capture_output=True, text=True, check=False)
    except FileNotFoundError:
        return None
    return r.stdout.strip() if r.returncode == 0 else None


def git_info(root: Path | None) -> dict[str, str | bool | None]:
    """Commit and dirty flag of the tool's own checkout (tracked files only); data identity comes from checksums."""
    if root is None:
        return {"commit": None, "dirty": None}
    commit = _git(root, "rev-parse", "HEAD")
    if commit is None:
        return {"commit": None, "dirty": None}
    return {"commit": commit, "dirty": bool(_git(root, "status", "--porcelain", "--untracked-files=no"))}


def lock_sha256(root: Path | None) -> str | None:
    lock = root / "uv.lock" if root else None
    return sha256_file(lock) if lock and lock.is_file() else None


def source_root() -> Path | None:
    """The repository holding this package, when running from a checkout."""
    root = Path(__file__).resolve().parents[2]
    return root if (root / "pyproject.toml").is_file() else None


def _first_sample(path: Path) -> str | None:
    """Sample hap.py uses from a VCF (the first one, silently)."""
    try:
        with pysam.VariantFile(str(path)) as vf:
            return next(iter(vf.header.samples), None)
    except (ValueError, OSError):
        return None


def build_provenance(
    *,
    inputs: dict[str, Path],
    image: str,
    repo_digests: list[str],
    image_id: str | None = None,
    platform_flag: str | None = None,
    hap_py_args: list[str],
    runinfo: Path | None,
    region: list[Interval],
    windows: dict[str, tuple[int, int]],
    status: str,
    checks: dict[str, object],
    repo_root: Path | None,
) -> dict:
    settings: dict = {}
    if runinfo and runinfo.is_file():
        try:
            final = json.loads(runinfo.read_text()).get("final_args", {})
            settings = {k: final[k] for k in SETTINGS if k in final}
        except (OSError, ValueError, AttributeError):
            settings = {"unreadable": runinfo.name}
    try:
        version = metadata.version("truth-compare")
    except metadata.PackageNotFoundError:
        version = None
    return {
        "tool": {"name": "truth-compare", "version": version},
        "date_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "status": status,
        "checks": checks,
        "inputs": {
            role: {"name": p.name, "sha256": sha256_file(p), "bytes": p.stat().st_size}
            | ({"sample": _first_sample(p)} if role in ("truth", "query") else {})
            for role, p in inputs.items()
        },
        "image": {"reference": image, "repo_digests": repo_digests},
        "docker": {"platform": platform_flag, "image_id": image_id},
        "hap_py": {"version": HAPPY_VERSION, "args": hap_py_args, "settings": settings},
        "region": {
            "coordinates": "0-based half-open",
            "contigs": sorted({i.contig for i in region}),
            "intervals": len(region),
            "bases": sum(i.end - i.start for i in region),
            "windows": {c: list(w) for c, w in sorted(windows.items())},
        },
        "git": git_info(repo_root),
        "environment": {"uv_lock_sha256": lock_sha256(repo_root)},
        "python": sys.version.split()[0],
        "pysam": {"version": pysam.__version__, "bundled_samtools_htslib": pysam.__samtools_version__},
        "platform": platform.platform(),
        "notes": {"summary_tsv": NOTE_NA},
    }


def write_provenance(out_dir: Path, prov: dict) -> None:
    (out_dir / "provenance.json").write_text(json.dumps(prov, indent=2, sort_keys=True) + "\n")
