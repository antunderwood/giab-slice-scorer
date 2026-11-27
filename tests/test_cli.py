"""CLI entry point tests (fast, no Docker)."""

import pysam
import pytest

from truth_compare import happy, provenance
from truth_compare.cli import main


def test_help_exits_zero(capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as e:
        main(["--help"])
    assert e.value.code == 0
    assert "--truth" in capsys.readouterr().out


def test_version_prints_package_and_dependency_versions(capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as e:
        main(["--version"])
    assert e.value.code == 0
    out = capsys.readouterr().out
    assert "truth-compare" in out
    assert f"pysam {pysam.__version__}" in out
    assert f"hap.py {provenance.HAPPY_VERSION}" in out
    assert happy.IMAGE in out


def test_missing_arguments_is_a_usage_error() -> None:
    with pytest.raises(SystemExit) as e:
        main([])
    assert e.value.code == 2
