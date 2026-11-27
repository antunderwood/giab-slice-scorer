"""Sortedness and duplicate detection for a VCF record stream in constant memory.

Duplicate records share (contig, start), so only the keys of the current position are kept.
"""

from pathlib import Path

from truth_compare.errors import HappyError


class SiteOrder:
    def __init__(self, path: Path) -> None:
        self.path = path
        self._contig: str | None = None
        self._start = -1
        self._keys: set[tuple[str, tuple[str, ...]]] = set()
        self._done: set[str] = set()

    def add(self, contig: str, start: int, ref: str, alts: tuple[str, ...]) -> None:
        """Feed records in file order; raises HappyError for unsorted input or a duplicate record."""
        pos = start + 1
        if contig != self._contig:
            if contig in self._done:
                raise HappyError(f"{self.path}: unsorted: contig {contig} reappears at {contig}:{pos}")
            if self._contig is not None:
                self._done.add(self._contig)
            self._contig, self._start, self._keys = contig, start, set()
        elif start < self._start:
            raise HappyError(
                f"{self.path}: unsorted: {contig}:{pos} comes after {contig}:{self._start + 1} "
                "(sort and index the VCF, e.g. bcftools sort)"
            )
        elif start > self._start:
            self._start, self._keys = start, set()
        key = (ref, alts)
        if key in self._keys:
            raise HappyError(f"{self.path}: duplicate record {contig}:{pos} {ref}>{','.join(alts)}")
        self._keys.add(key)
