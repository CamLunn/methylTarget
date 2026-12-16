"""Target CpG universe: every reference CpG inside the target BED.

It fixes the matrix rows (cpg_index 0..n-1). Its sha256 is recorded with every
sample intermediate so results built against another universe are not reused.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import re
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterator

import numpy as np

from . import __version__
from .common import ChromSet, atomic_write, coordinate_keys, log, open_text, sha256_file, write_json

UNIVERSE_TSV = "target_cpgs.tsv.gz"
UNIVERSE_JSON = "target_cpgs.json"
UNIVERSE_BY_CHROM = "target_cpgs.by_chrom.tsv"
OVERLAP_MODES = ("c", "any")


def load_bed(path: str | Path, chroms: ChromSet) -> dict[str, list[tuple[int, int]]]:
    """Read a BED file (0-based, half-open), merging overlapping intervals."""
    intervals: dict[str, list[tuple[int, int]]] = {}
    n_skipped = 0
    with open_text(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                raise ValueError(f"{path}:{line_number}: expected at least 3 tab-separated BED columns")
            chrom = chroms.normalize(fields[0])
            if chrom not in chroms.rank:
                n_skipped += 1
                continue
            try:
                start0, end0 = int(fields[1]), int(fields[2])
            except ValueError as exc:
                raise ValueError(f"{path}:{line_number}: invalid BED coordinates") from exc
            if start0 < 0 or end0 <= start0:
                raise ValueError(f"{path}:{line_number}: invalid interval {start0}-{end0}")
            intervals.setdefault(chrom, []).append((start0, end0))
    if n_skipped:
        log(f"BED: skipped {n_skipped:,} interval(s) on contigs outside the chromosome list")
    merged: dict[str, list[tuple[int, int]]] = {}
    for chrom, values in intervals.items():
        values.sort()
        out = [values[0]]
        for start0, end0 in values[1:]:
            old_start, old_end = out[-1]
            if start0 <= old_end:
                out[-1] = (old_start, max(old_end, end0))
            else:
                out.append((start0, end0))
        merged[chrom] = out
    if not merged:
        raise ValueError(f"No intervals on the selected chromosomes in {path}")
    return merged


def iter_fasta(path: str | Path, digest=None) -> Iterator[tuple[str, str]]:
    """Yield (name, upper-case sequence), feeding each raw line to digest."""
    name: str | None = None
    chunks: list[str] = []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rb") as handle:
        for raw in handle:
            if digest is not None:
                digest.update(raw)
            line = raw.decode("ascii").strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks).upper()


def build_universe(
    fasta: str | Path,
    bed: str | Path,
    outdir: str | Path,
    chroms: ChromSet,
    overlap: str = "c",
) -> Path:
    """Write target_cpgs.tsv.gz, target_cpgs.json and per-chromosome counts.

    overlap "c": the CpG's C must be inside a BED interval; "any": C or G.
    pos is the 1-based plus-strand C and end == pos.
    """
    if overlap not in OVERLAP_MODES:
        raise ValueError(f"overlap must be one of {OVERLAP_MODES}")
    outdir = Path(outdir)
    targets = load_bed(bed, chroms)
    counts = {chrom: 0 for chrom in chroms.names}
    seen: set[str] = set()
    fasta_digest = hashlib.sha256()
    tsv_digest = hashlib.sha256()
    index = 0
    out_tsv = outdir / UNIVERSE_TSV
    with atomic_write(out_tsv) as tmp:
        with gzip.open(tmp, "wb") as gz:
            out = io.TextIOWrapper(gz, encoding="ascii", newline="\n")

            def emit(text: str) -> None:
                out.write(text)
                tsv_digest.update(text.encode("ascii"))

            emit("cpg_index\tchr\tpos\tend\n")
            for raw_chrom, sequence in iter_fasta(fasta, fasta_digest):
                chrom = chroms.normalize(raw_chrom)
                if chrom not in chroms.rank:
                    continue
                if chrom in seen:
                    raise ValueError(f"FASTA has two sequences that both map to {chrom}")
                seen.add(chrom)
                if chrom not in targets:
                    continue
                intervals, i = targets[chrom], 0
                lines = []
                for match in re.finditer("CG", sequence):
                    pos0 = match.start()
                    while i < len(intervals) and intervals[i][1] <= pos0:
                        i += 1
                    if i == len(intervals):
                        break
                    start0, end0 = intervals[i]
                    inside = start0 <= pos0 < end0
                    if not inside and overlap == "any":
                        inside = start0 == pos0 + 1  # only the G is inside
                    if inside:
                        lines.append(f"{index}\t{chrom}\t{pos0 + 1}\t{pos0 + 1}\n")
                        index += 1
                emit("".join(lines))
                counts[chrom] = len(lines)
                log(f"[{chrom}] {counts[chrom]:,} target CpGs")
            out.flush()
            out.detach()
    if index == 0:
        out_tsv.unlink(missing_ok=True)
        raise ValueError("Target universe has zero CpGs; check that FASTA and BED use the same assembly")
    missing = sorted(set(targets) - seen, key=lambda c: chroms.rank[c])
    if missing:
        log(f"WARNING: BED chromosomes absent from FASTA: {', '.join(missing)}")

    with atomic_write(outdir / "qc" / UNIVERSE_BY_CHROM) as tmp:
        with open(tmp, "wt") as handle:
            handle.write("chr\tn_target_cpg\n")
            for chrom in chroms.names:
                handle.write(f"{chrom}\t{counts[chrom]}\n")
    write_json({
        "universe_sha256": tsv_digest.hexdigest(),
        "n_cpg": index,
        "chromosomes": chroms.names,
        "overlap": overlap,
        "coordinate_system": "1-based position of the plus-strand C of each reference CpG",
        "reference_fasta": str(Path(fasta).resolve()),
        "reference_fasta_sha256_uncompressed": fasta_digest.hexdigest(),
        "targets_bed": str(Path(bed).resolve()),
        "targets_bed_sha256": sha256_file(bed),
        "n_bed_intervals_merged": sum(len(v) for v in targets.values()),
        "created_by": f"methyltarget {__version__}",
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }, outdir / UNIVERSE_JSON)
    return out_tsv


@dataclass
class Universe:
    path: Path
    sha256: str
    chroms: ChromSet
    chrom: list[str]            # per cpg_index
    pos: np.ndarray             # int32, per cpg_index
    keys: np.ndarray = field(repr=False)   # sorted coordinate keys
    idxs: np.ndarray = field(repr=False)   # cpg_index for each sorted key

    @property
    def n(self) -> int:
        return len(self.pos)

    def lookup(self, keys: np.ndarray) -> np.ndarray:
        """cpg_index for each key, -1 where it is not a target CpG."""
        where = np.searchsorted(self.keys, keys)
        where_clipped = np.minimum(where, self.n - 1)
        hit = (where < self.n) & (self.keys[where_clipped] == keys)
        return np.where(hit, self.idxs[where_clipped], -1).astype(np.int64)


def load_universe(path: str | Path) -> Universe:
    """Read a universe TSV. Its fingerprint is the sha256 of the uncompressed text."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Target universe not found: {path} (run `methyltarget prepare` first)")
    digest = hashlib.sha256()
    chrom_list: list[str] = []
    pos_list: list[int] = []
    with gzip.open(path, "rb") if str(path).endswith(".gz") else open(path, "rb") as handle:
        header = handle.readline()
        digest.update(header)
        fields = header.decode().rstrip("\r\n").split("\t")
        need = ["cpg_index", "chr", "pos"]
        if not set(need).issubset(fields):
            raise ValueError(f"{path} must have columns: {', '.join(need)}")
        ci, cc, cp = (fields.index(x) for x in need)
        for expected, raw in enumerate(handle):
            digest.update(raw)
            row = raw.decode().rstrip("\r\n").split("\t")
            if int(row[ci]) != expected:
                raise ValueError(f"{path}: cpg_index must be 0, 1, 2, ... in file order")
            chrom_list.append(row[cc])
            pos_list.append(int(row[cp]))
    if not pos_list:
        raise ValueError(f"Target universe is empty: {path}")
    chroms = ChromSet(dict.fromkeys(chrom_list))  # distinct, in file order
    ranks = np.fromiter((chroms.rank[c] for c in chrom_list), dtype=np.int64, count=len(chrom_list))
    pos = np.asarray(pos_list, dtype=np.int64)
    keys = coordinate_keys(ranks, pos)
    order = np.argsort(keys, kind="stable")
    sorted_keys = keys[order]
    if np.any(sorted_keys[1:] == sorted_keys[:-1]):
        raise ValueError(f"Target universe has duplicate coordinates: {path}")
    return Universe(path=path, sha256=digest.hexdigest(), chroms=chroms, chrom=chrom_list,
                    pos=pos.astype(np.int32), keys=sorted_keys, idxs=order.astype(np.int64))
