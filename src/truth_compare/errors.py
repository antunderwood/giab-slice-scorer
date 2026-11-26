from collections.abc import Iterable


class HappyError(Exception):
    """Expected failure (bad input, missing Docker, unreadable hap.py output); the CLI reports it in one line."""


def fmt_names(names: Iterable[str], n: int = 5) -> str:
    """Sorted, comma separated, at most n names (keeps error and warning messages bounded)."""
    names = sorted(names)
    return ", ".join(names[:n]) + (f" (and {len(names) - n} more)" if len(names) > n else "")
