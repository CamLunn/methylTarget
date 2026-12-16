"""Shared helpers: logging, files, hashing and chromosome names."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import sys
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import Iterable, Sequence

CHROM_PRESETS = {
    "human": [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"],
    "mouse": [f"chr{i}" for i in range(1, 20)] + ["chrX", "chrY"],
}

# Keys pack (chromosome rank, 1-based position) into one sortable int64.
# 2**32 leaves room for any chromosome shorter than 4.29 Gb.
_POS_SPAN = 1 << 32


def log(message: str) -> None:
    print(message, file=sys.stderr, flush=True)


def open_text(path: str | Path, mode: str = "rt"):
    path = str(path)
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)


def sha256_file(path: str | Path, block: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(block), b""):
            digest.update(chunk)
    return digest.hexdigest()


@contextmanager
def atomic_write(final_path: str | Path, mode: str = "wt"):
    """Write to a temporary file next to final_path and rename it when done."""
    final_path = Path(final_path)
    final_path.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(prefix=f".{final_path.name}.", dir=final_path.parent)
    os.close(fd)
    tmp = Path(name)
    try:
        yield tmp
        os.replace(tmp, final_path)
    finally:
        tmp.unlink(missing_ok=True)


def write_json(obj: dict, path: str | Path) -> None:
    with atomic_write(path) as tmp:
        with open(tmp, "wt") as handle:
            json.dump(obj, handle, indent=2, allow_nan=False)
            handle.write("\n")


def write_tsv(rows: Sequence[dict], path: str | Path) -> None:
    if not rows:
        raise ValueError(f"Cannot write empty table: {path}")
    keys: list[str] = []
    for row in rows:
        keys.extend(k for k in row if k not in keys)
    with atomic_write(path) as tmp:
        with open(tmp, "wt", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=keys, delimiter="\t",
                                    extrasaction="ignore", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


class ChromSet:
    """Chromosomes to keep, in order.

    Names match with or without the chr prefix (1 -> chr1, X -> chrX,
    MT -> chrM). Anything else is treated as off-target.
    """

    def __init__(self, names: Iterable[str]):
        self.names = list(names)
        if not self.names:
            raise ValueError("Chromosome list is empty")
        if len(set(self.names)) != len(self.names):
            raise ValueError("Chromosome list has duplicates")
        self.rank = {name: i for i, name in enumerate(self.names)}
        self._cache: dict[str, str] = {}

    @classmethod
    def from_spec(cls, spec: str | Sequence[str]) -> "ChromSet":
        """'human', 'mouse', or a comma-separated list such as 'chr1,chr2'."""
        if isinstance(spec, str):
            key = spec.strip().lower()
            if key in CHROM_PRESETS:
                return cls(CHROM_PRESETS[key])
            spec = [x.strip() for x in spec.split(",") if x.strip()]
        return cls(spec)

    def normalize(self, raw: str) -> str:
        """Kept chromosome name for raw, or raw unchanged."""
        hit = self._cache.get(raw)
        if hit is not None:
            return hit
        value = raw.strip()
        result = value
        if value not in self.rank:
            bare = value[3:] if value.lower().startswith("chr") else value
            if bare.isdigit():
                bare = str(int(bare))
            elif bare.upper() in {"M", "MT"}:
                bare = "M"
            elif bare.upper() in {"X", "Y"}:
                bare = bare.upper()
            candidate = f"chr{bare}"
            if candidate in self.rank:
                result = candidate
        self._cache[raw] = result
        return result

    def rank_of(self, raw: str) -> int:
        """Rank of a chromosome name, or -1 if it is not kept."""
        return self.rank.get(self.normalize(raw), -1)

    def key(self, rank: int, pos1: int) -> int:
        if pos1 >= _POS_SPAN:
            raise ValueError(f"Position {pos1} exceeds the supported maximum")
        return (rank + 1) * _POS_SPAN + pos1


def coordinate_keys(ranks, positions):
    """ChromSet.key for numpy arrays (ranks must be >= 0)."""
    import numpy as np
    return (ranks.astype(np.int64) + 1) * _POS_SPAN + positions.astype(np.int64)
