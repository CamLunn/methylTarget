"""Report parsing. Records are returned in numpy chunks so the target lookup
can be done for many lines at once.

Cytosine reports (Bismark, DRAGEN): CG context only; + keeps pos, - maps to
pos - 1, so both strands land on the plus-strand C.
Bismark coverage files have no strand column and put minus-strand calls on
the G, so extract.py tries pos and then pos - 1 against the target CpGs.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterator, Sequence

import numpy as np

from .common import ChromSet, open_text

FORMATS = ("auto", "bismark-cytosine", "dragen-cytosine", "bismark-coverage")
CYTOSINE_FORMATS = {"bismark-cytosine", "dragen-cytosine"}
CHUNK_LINES = 1_000_000


def detect_format(fields: Sequence[str]) -> str:
    if len(fields) >= 7 and fields[2] in {"+", "-"}:
        return "bismark-cytosine"
    if len(fields) >= 6:
        try:
            int(fields[1]); int(fields[2]); float(fields[3]); int(fields[4]); int(fields[5])
            return "bismark-coverage"
        except ValueError:
            pass
    raise ValueError("Could not recognize the report format from its first data line")


@dataclass
class Chunk:
    rank: np.ndarray      # int64; -1 = contig not in the chromosome list
    pos: np.ndarray       # int64; canonical plus-strand C position (cytosine reports)
    meth: np.ndarray      # int64
    unmeth: np.ndarray    # int64
    alt_pos: np.ndarray | None = None  # bismark-coverage: position - 1 fallback


@dataclass
class ReadStats:
    format: str = "auto"
    n_lines: int = 0
    n_parsed_cpg_records: int = 0
    n_zero_coverage_records: int = 0
    extra: dict = field(default_factory=dict)


def iter_report_chunks(path: str, fmt: str, chroms: ChromSet, stats: ReadStats,
                       chunk_lines: int = CHUNK_LINES) -> Iterator[Chunk]:
    """Yield chunks of positive-coverage CpG records from path.

    stats is updated in place (lines, CpG records parsed, zero-coverage records).
    """
    if fmt not in FORMATS:
        raise ValueError(f"Unsupported input format {fmt!r}; choose from {', '.join(FORMATS)}")
    ranks: list[int] = []
    poss: list[int] = []
    meths: list[int] = []
    unmeths: list[int] = []
    rank_cache: dict[str, int] = {}

    def flush() -> Chunk:
        pos = np.asarray(poss, dtype=np.int64)
        chunk = Chunk(rank=np.asarray(ranks, dtype=np.int64), pos=pos,
                      meth=np.asarray(meths, dtype=np.int64),
                      unmeth=np.asarray(unmeths, dtype=np.int64),
                      alt_pos=(pos - 1) if fmt == "bismark-coverage" else None)
        ranks.clear(); poss.clear(); meths.clear(); unmeths.clear()
        return chunk

    with open_text(path) as handle:
        for line_number, line in enumerate(handle, 1):
            stats.n_lines += 1
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if fmt == "auto":
                fmt = detect_format(fields)
            try:
                if fmt in CYTOSINE_FORMATS:
                    if len(fields) < 7:
                        raise ValueError("expected at least 7 columns")
                    context = fields[5]
                    if context != "CG" and context.upper() not in {"CG", "CPG"}:
                        continue
                    pos, strand = int(fields[1]), fields[2]
                    if strand == "+":
                        site = pos
                    elif strand == "-" and pos > 1:
                        site = pos - 1
                    else:
                        continue
                    meth, unmeth = int(fields[3]), int(fields[4])
                else:
                    if len(fields) < 6:
                        raise ValueError("expected at least 6 columns")
                    site, meth, unmeth = int(fields[1]), int(fields[4]), int(fields[5])
            except (ValueError, IndexError) as exc:
                raise ValueError(f"{path}:{line_number}: {exc}") from exc
            stats.n_parsed_cpg_records += 1
            if meth < 0 or unmeth < 0:
                raise ValueError(f"{path}:{line_number}: negative count")
            if meth + unmeth == 0:
                stats.n_zero_coverage_records += 1
                continue
            raw_chrom = fields[0]
            rank = rank_cache.get(raw_chrom)
            if rank is None:
                rank = rank_cache[raw_chrom] = chroms.rank_of(raw_chrom)
            ranks.append(rank); poss.append(site); meths.append(meth); unmeths.append(unmeth)
            if len(poss) >= chunk_lines:
                yield flush()
    if fmt == "auto":
        raise ValueError(f"No data records found in {path}")
    stats.format = fmt
    if poss:
        yield flush()
