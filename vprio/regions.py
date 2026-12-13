"""Intervals from a BED file, for asking whether a variant lies where a database has data.

vprio-data builds fastVEP's gnomAD frequencies only for exons +/- PAD bp (data/fastvep/sources/targets.bed).
Outside those regions a missing frequency means "not looked up", not "absent from gnomAD", so PM2 there
is not evidence.
"""

from __future__ import annotations

from bisect import bisect_right
from pathlib import Path

from .util import PipelineError, open_text
from .vcf import chrom_norm


class Regions:
    def __init__(self, intervals: dict[str, list[tuple[int, int]]]):
        # merged, sorted, 0-based half-open
        self._starts: dict[str, list[int]] = {}
        self._ends: dict[str, list[int]] = {}
        for chrom, ivs in intervals.items():
            merged: list[list[int]] = []
            for s, e in sorted(ivs):
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            self._starts[chrom] = [s for s, _ in merged]
            self._ends[chrom] = [e for _, e in merged]

    @classmethod
    def from_bed(cls, path: Path) -> "Regions":
        intervals: dict[str, list[tuple[int, int]]] = {}
        try:
            with open_text(path) as fh:
                for line in fh:
                    if not line.strip() or line.startswith(("#", "track", "browser")):
                        continue
                    f = line.split("\t")
                    if len(f) < 3:
                        raise PipelineError(f"{path}: not a BED file (fewer than 3 columns): {line[:60]!r}")
                    intervals.setdefault(chrom_norm(f[0]), []).append((int(f[1]), int(f[2])))
        except (OSError, ValueError) as exc:
            raise PipelineError(f"cannot read regions {path}: {exc}") from exc
        return cls(intervals)

    def __len__(self) -> int:
        return sum(len(v) for v in self._starts.values())

    def overlaps(self, chrom: str, pos: int, end: int | None = None) -> bool:
        """Whether 1-based positions pos..end (end defaults to pos) touch any interval."""
        end = pos if end is None else end
        starts = self._starts.get(chrom_norm(chrom))
        if not starts:
            return False
        i = bisect_right(starts, end - 1) - 1  # last interval starting at or before end (0-based end - 1)
        return i >= 0 and self._ends[chrom_norm(chrom)][i] > pos - 1
