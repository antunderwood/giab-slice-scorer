import argparse
import logging
import sys
from importlib import metadata
from pathlib import Path

import pysam

from truth_compare import HappyError, compare, format_summary
from truth_compare.happy import IMAGE
from truth_compare.provenance import HAPPY_VERSION


def version_string() -> str:
    tool = metadata.version("truth-compare")
    return f"truth-compare {tool}\npysam {pysam.__version__}\nhap.py {HAPPY_VERSION}\nimage {IMAGE}"


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        prog="truth-compare",
        description="Compare a query VCF to a truth VCF with hap.py (Docker).",
        formatter_class=argparse.RawDescriptionHelpFormatter,  # keeps --version on separate lines
    )
    p.add_argument("--version", action="version", version=version_string())
    p.add_argument("--truth", type=Path, required=True)
    p.add_argument("--query", type=Path, required=True)
    p.add_argument(
        "--bed",
        type=Path,
        required=True,
        help="confident-region BED; the evaluation region is the truth window intersected with it",
    )
    p.add_argument("--reference", type=Path, required=True, help="reference FASTA with .fai")
    p.add_argument("--out", type=Path, required=True, help="output directory")
    a = p.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    try:
        summary = compare(a.truth, a.query, a.bed, a.reference, a.out)
    except HappyError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    print(format_summary(summary), end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
