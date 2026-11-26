import argparse
import sys
from pathlib import Path

from truth_compare import HappyError, compare, format_summary


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(
        prog="truth-compare", description="Compare a query VCF to a truth VCF with hap.py (Docker)."
    )
    p.add_argument("--truth", type=Path, required=True)
    p.add_argument("--query", type=Path, required=True)
    p.add_argument(
        "--bed",
        type=Path,
        required=True,
        help="confident-region BED; used as the whole evaluation region until the truth window is derived (ticket 02)",
    )
    p.add_argument("--reference", type=Path, required=True, help="reference FASTA with .fai")
    p.add_argument("--out", type=Path, required=True, help="output directory")
    a = p.parse_args(argv)
    print(
        "warning: the whole BED is the evaluation region; metrics are for the BED, not for the truth window",
        file=sys.stderr,
    )
    try:
        summary = compare(a.truth, a.query, a.bed, a.reference, a.out)
    except HappyError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    print(format_summary(summary), end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
